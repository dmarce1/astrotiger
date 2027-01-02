#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <numeric>
#include <span>
#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>

#include "grrad_transport.hpp"

namespace {

using Metric = fo_ccz4::State;
using Gas = valencia::Conserved;
using Radiation = grrad::State;
using Vec = std::array<double, 3>;
using Tensor = std::array<std::array<double, 4>, 4>;
using namespace fo_ccz4;
constexpr std::size_t size = 5;
constexpr double dt = 0.02;
constexpr double dx = 0.25;
constexpr double gasGamma = 1.4;
constexpr double absorption = 3.0;
constexpr double scattering = 1.2;
constexpr double radiationConstant = 1.0;
constexpr double geometryTolerance = 5e-13;
constexpr double balanceTolerance = 5e-12;
constexpr double residualTolerance = 2e-11;
constexpr Vec curvature{0.28, -0.10, -0.18};

double norm2(Vec const &x) {
    return std::inner_product(x.begin(), x.end(), x.begin(), 0.0);
}

Tensor radiationTensor(double energy, Vec const &flux) {
    double const reducedSquared = norm2(flux) / (energy * energy);
    double const root = std::sqrt(4 - 3 * reducedSquared);
    Tensor tensor{};
    tensor[0][0] = energy;
    for (int i = 0; i < 3; ++i) {
        tensor[0][i + 1] = tensor[i + 1][0] = flux[i];
        for (int j = 0; j < 3; ++j) {
            tensor[i + 1][j + 1] = 3 * flux[i] * flux[j] / ((2 + root) * energy);
        }
        tensor[i + 1][i + 1] += energy * (root - 1) / 3;
    }
    return tensor;
}

Tensor gasTensor(double density, double pressure, Vec const &velocity) {
    double const enthalpyDensity = density + gasGamma * pressure / (gasGamma - 1);
    double const inertia = enthalpyDensity / (1 - norm2(velocity));
    Tensor tensor{};
    tensor[0][0] = inertia - pressure;
    for (int i = 0; i < 3; ++i) {
        tensor[0][i + 1] = tensor[i + 1][0] = inertia * velocity[i];
        for (int j = 0; j < 3; ++j) {
            tensor[i + 1][j + 1] = inertia * velocity[i] * velocity[j];
        }
        tensor[i + 1][i + 1] += pressure;
    }
    return tensor;
}

// Homogeneous diagonal trace-free K_ij, K=0, alpha=phi=1, and zero
// spatial derivatives, shift and Z4 fields. All metric face jumps vanish.
Metric homogeneousVacuumRate() {
    Metric rate{};
    for (int i = 0; i < 3; ++i) {
        rate[metric(i, i)] = -2 * curvature[i];
        rate[at(i, i)] = -2 * curvature[i] * curvature[i];
    }
    rate[theta] = -0.5 * norm2(curvature);
    return rate;
}

Metric matterRate(Tensor const &tensor) {
    double constexpr eightPi = 8 * std::numbers::pi;
    double const energy = tensor[0][0];
    double const trace = tensor[1][1] + tensor[2][2] + tensor[3][3];
    Metric rate{};
    rate[K] = 0.5 * eightPi * (trace - 3 * energy);
    rate[theta] = -eightPi * energy;
    for (int i = 0; i < 3; ++i) {
        rate[gammaHat + i] = rate[driver + i] = -2 * eightPi * tensor[0][i + 1];
        for (int j = i; j < 3; ++j) {
            rate[at(i, j)] = -eightPi * (tensor[i + 1][j + 1] - (i == j ? trace / 3 : 0));
        }
    }
    return rate;
}

Metric predictGeometry(Metric const &old, Metric const &gas, Metric const &radiation,
    double gasWeight, double radiationWeight, bool projectTrace) {
    auto const vacuum = homogeneousVacuumRate();
    Metric next{};
    for (std::size_t i = 0; i < next.size(); ++i) {
        next[i] = old[i] + dt * (vacuum[i] + gasWeight * gas[i] + radiationWeight * radiation[i]);
    }
    if (projectTrace) {
        Vec diagonal{};
        for (int i = 0; i < 3; ++i) diagonal[i] = next[metric(i, i)];
        double const scale = 1 / std::cbrt(diagonal[0] * diagonal[1] * diagonal[2]);
        for (int const block : {at(0, 0), D(0, 0, 0), D(1, 0, 0), D(2, 0, 0)}) {
            double trace = 0;
            for (int i = 0; i < 3; ++i) trace += next[block + metric(i, i)] / diagonal[i];
            for (int i = 0; i < 3; ++i) next[block + metric(i, i)] -= trace * diagonal[i] / 3;
        }
        for (int i = 0; i < 3; ++i) next[metric(i, i)] *= scale;
    }
    return next;
}

double curvatureWork(Tensor const &tensor) {
    double work = 0;
    for (int i = 0; i < 3; ++i) work += curvature[i] * tensor[i + 1][i + 1];
    return work;
}

// Three-point periodic flux difference with the characteristic bound for
// alpha=phi=1, zero shift, harmonic slicing, e=f=1, and the live driver.
template<std::size_t width>
std::array<double, width> predictor(
    std::array<std::array<double, width>, size> const &values,
    std::array<std::array<double, width>, size> const &flux,
    std::size_t cell, std::size_t energy, double work) {
    auto const l = (cell + size - 1) % size;
    auto const r = (cell + 1) % size;
    double const viscosity = std::sqrt(4.0 / 3);
    std::array<double, width> next = values[cell];
    for (std::size_t k = 0; k < width; ++k) {
        next[k] += dt / (2 * dx) * (flux[l][k] - flux[r][k] +
            viscosity * (values[l][k] + values[r][k] - 2 * values[cell][k]));
    }
    next[energy] += dt * work;
    return next;
}

// Standard Lorentz matrix acting on contravariant orthonormal components.
Tensor boostMatrix(Vec const &velocity) {
    double const w = 1 / std::sqrt(1 - norm2(velocity));
    Tensor matrix{};
    matrix[0][0] = w;
    for (int i = 0; i < 3; ++i) {
        matrix[0][i + 1] = matrix[i + 1][0] = w * velocity[i];
        for (int j = 0; j < 3; ++j) {
            matrix[i + 1][j + 1] = (i == j ? 1.0 : 0.0) +
                w * w * velocity[i] * velocity[j] / (w + 1);
        }
    }
    return matrix;
}

// The first metric remains diagonal. Recover pressure independently from
// (E+p)(1-v²) = D sqrt(1-v²) + Gamma*p/(Gamma-1).
Radiation exchangeRate(Metric const &geometry, Gas const &gas, Radiation const &radiation) {
    Vec length{};
    double volume = 1;
    double const phi = std::exp(geometry[logPhi]);
    for (int i = 0; i < 3; ++i) {
        length[i] = std::sqrt(geometry[metric(i, i)]) / phi;
        volume *= length[i];
    }

    double const densityLab = gas[valencia::mass] / volume;
    double const energy = (gas[valencia::tau] + gas[valencia::mass]) / volume;
    Vec momentum{}, flux{};
    for (int i = 0; i < 3; ++i) {
        momentum[i] = gas[i] / (volume * length[i]);
        flux[i] = radiation[i + 1] / (volume * length[i]);
    }
    double const momentumSquared = norm2(momentum);
    auto const residual = [&](double pressure) {
        double const inertia = energy + pressure;
        double const inverseW2 = 1 - momentumSquared / (inertia * inertia);
        return inertia * inverseW2 - densityLab * std::sqrt(inverseW2)
            - gasGamma / (gasGamma - 1) * pressure;
    };
    double lower = 0, upper = energy;
    if (!(densityLab > 0 && energy > std::sqrt(momentumSquared) &&
            residual(lower) > 0 && residual(upper) < 0)) {
        throw std::domain_error("Ill-conditioned pressure bracket in live-metric control");
    }
    for (int i = 0; i < 60; ++i) {
        double const mid = std::midpoint(lower, upper);
        if (residual(mid) > 0) lower = mid;
        else upper = mid;
    }
    double const pressure = std::midpoint(lower, upper);
    Vec velocity{}, restVelocity{};
    for (int i = 0; i < 3; ++i) {
        velocity[i] = momentum[i] / (energy + pressure);
        restVelocity[i] = -velocity[i];
    }
    double const density = densityLab * std::sqrt(1 - norm2(velocity));
    double const radiationEnergy = radiation[0] / volume;
    if (!(pressure > 0 && density > 0 && norm2(velocity) < 0.25 &&
            radiationEnergy > 0 && norm2(flux) < 0.64 * radiationEnergy * radiationEnergy)) {
        throw std::domain_error("State outside conditioned live-metric control");
    }

    auto const lab = radiationTensor(radiationEnergy, flux);
    auto const toRest = boostMatrix(restVelocity);
    Radiation restRow{};
    for (int a = 0; a < 4; ++a) {
        for (int i = 0; i < 4; ++i) {
            for (int j = 0; j < 4; ++j) {
                restRow[a] += toRest[0][i] * lab[i][j] * toRest[a][j];
            }
        }
    }
    double const temperatureSquared = (pressure / density) * (pressure / density);
    Radiation const restForce{
        absorption * (radiationConstant * temperatureSquared * temperatureSquared - restRow[0]),
        -(absorption + scattering) * restRow[1],
        -(absorption + scattering) * restRow[2],
        -(absorption + scattering) * restRow[3]};
    auto const fromRest = boostMatrix(velocity);
    Radiation rate{};
    double const weight = std::exp(geometry[logAlpha]) * volume;
    for (int a = 0; a < 4; ++a) {
        rate[a] = weight * (a == 0 ? 1.0 : length[a - 1]) *
            std::inner_product(fromRest[a].begin(), fromRest[a].end(), restForce.begin(), 0.0);
    }
    return rate;
}

double difference(Radiation const &x, Radiation const &y) {
    double maxDifference = 0;
    for (int i = 0; i < 4; ++i) maxDifference = std::max(maxDifference, std::abs(x[i] - y[i]));
    return maxDifference;
}

TEST(GrRad, LiveMetricFirstGrayStep) {
    Metric initial{};
    for (int i = 0; i < 3; ++i) {
        initial[metric(i, i)] = 1;
        initial[at(i, i)] = curvature[i];
    }
    Parameters options;
    options.frozenShift = false;
    std::array<grrad::Cell, size> old{}, next{};
    std::array<Gas, size> gas{}, gasFlux{};
    std::array<Radiation, size> radiation{}, radiationFlux{};
    std::array<Tensor, size> gasStress{}, radiationStress{};
    std::vector<double> packed(4 * size), advanced(4 * size);
    for (std::size_t i = 0; i < size; ++i) {
        double const q = static_cast<double>(i) / static_cast<double>(size);
        double const density = 0.8 + 0.1 * q;
        double const pressure = 0.11 + 0.025 * q;
        Vec const velocity{0.21 + 0.04 * q, 0.08, -0.06};
        double const energy = 0.10 + (i == 2 ? 0.07 : 0.012 * q);
        Vec const flux{0.28 * energy, -0.11 * energy, 0.055 * energy};
        gasStress[i] = gasTensor(density, pressure, velocity);
        radiationStress[i] = radiationTensor(energy, flux);
        auto &u = gas[i];
        u[valencia::mass] = density / std::sqrt(1 - norm2(velocity));
        u[valencia::tau] = gasStress[i][0][0] - u[valencia::mass];
        for (int k = 0; k < 3; ++k) u[k] = gasStress[i][0][k + 1];
        for (std::size_t k = 0; k < u.size(); ++k) gasFlux[i][k] = velocity[0] * u[k];
        gasFlux[i][0] += pressure;
        gasFlux[i][valencia::tau] += pressure * velocity[0];
        radiation[i] = {energy, flux[0], flux[1], flux[2]};
        for (int k = 0; k < 4; ++k) radiationFlux[i][k] = radiationStress[i][1][k];
        old[i] = {initial, u};
        std::copy(radiation[i].begin(), radiation[i].end(), packed.begin() + 4 * i);
    }

    auto const accepted = old;
    auto const acceptedPacked = packed;
    grrad::Transport transport(1, false);
    grrad::Opacity const opacity{absorption, scattering, radiationConstant, gasGamma};
    grrad::Shape const shape{size, 1, 1};
    grrad::Vec const spacing{dx, 0, 0};
    ASSERT_NO_THROW(grrad::advanceCoupled(transport, shape, spacing, dt,
        old, packed, next, advanced, opacity, false, options));

    std::array<double, 5> before{}, after{};
    double work = 0, moved = 0, recoiled = 0, wrongOldFrame = 0, wrongRawFrame = 0;
    for (std::size_t i = 0; i < size; ++i) {
        SCOPED_TRACE(i);
        auto const gasRate = matterRate(gasStress[i]);
        auto const radRate = matterRate(radiationStress[i]);
        auto const predicted = predictGeometry(initial, gasRate, radRate, 1, 1, true);
        auto const unprojected = predictGeometry(initial, gasRate, radRate, 1, 1, false);
        ASSERT_GT(std::abs(predicted[at(0, 0)] - unprojected[at(0, 0)]), 100 * geometryTolerance);
        for (int const k : {K, theta, gammaHat, driver, at(0, 1)}) {
            for (double const weight : {0., 2.}) {
                auto const wrongGas = predictGeometry(initial, gasRate, radRate, weight, 1, true);
                auto const wrongRadiation = predictGeometry(initial, gasRate, radRate, 1, weight, true);
                EXPECT_GT(std::abs(predicted[k] - wrongGas[k]), 100 * geometryTolerance);
                EXPECT_GT(std::abs(predicted[k] - wrongRadiation[k]), 100 * geometryTolerance);
            }
        }
        auto const &g = next[i].geometry;
        for (std::size_t k = 0; k < g.size(); ++k) {
            ASSERT_TRUE(std::isfinite(g[k]));
            EXPECT_NEAR(g[k], predicted[k], geometryTolerance);
        }
        EXPECT_GT(std::exp(g[logAlpha]), 0.0);
        double determinant = 1;
        for (int j = 0; j < 3; ++j) {
            ASSERT_GT(g[metric(j, j)], 0.0);
            determinant *= g[metric(j, j)];
        }
        EXPECT_NEAR(determinant, 1.0, geometryTolerance);
        for (int const block : {at(0, 0), D(0, 0, 0), D(1, 0, 0), D(2, 0, 0)}) {
            double trace = 0;
            for (int j = 0; j < 3; ++j) trace += g[block + metric(j, j)] / g[metric(j, j)];
            EXPECT_NEAR(trace, 0.0, geometryTolerance);
        }

        double const gasWork = curvatureWork(gasStress[i]);
        double const radiationWork = curvatureWork(radiationStress[i]);
        work += gasWork + radiationWork;
        auto const gs = predictor(gas, gasFlux, i, valencia::tau, gasWork);
        auto const rs = predictor(radiation, radiationFlux, i, 0, radiationWork);
        Radiation final{};
        std::copy_n(advanced.begin() + 4 * i, 4, final.begin());
        auto const &u = next[i].gas;
        ASSERT_NO_THROW((void)exchangeRate(g, u, final));
        auto const rate = exchangeRate(g, u, final);
        auto const rateOld = exchangeRate(initial, u, final);
        auto const rateRaw = exchangeRate(unprojected, u, final);

        auto const l = (i + size - 1) % size;
        auto const r = (i + 1) % size;
        moved = std::max(moved, std::abs(dt / (2 * dx) *
            (radiationFlux[l][0] - radiationFlux[r][0] + std::sqrt(4.0 / 3) *
             (radiation[l][0] + radiation[r][0] - 2 * radiation[i][0]))));
        recoiled = std::max(recoiled, difference(final, rs));
        for (int k = 0; k < 4; ++k) {
            double const change = final[k] - rs[k];
            EXPECT_NEAR(change, dt * rate[k], residualTolerance);
            wrongOldFrame = std::max(wrongOldFrame, std::abs(change - dt * rateOld[k]));
            wrongRawFrame = std::max(wrongRawFrame, std::abs(change - dt * rateRaw[k]));
            auto const gasIndex = k == 0 ? valencia::tau : k - 1;
            EXPECT_NEAR(u[gasIndex] - gs[gasIndex], -change, balanceTolerance);
            before[gasIndex] += gas[i][gasIndex] + radiation[i][k];
            after[gasIndex] += u[gasIndex] + final[k];
        }
        EXPECT_NEAR(u[valencia::mass], gs[valencia::mass], balanceTolerance);
        before[valencia::mass] += gas[i][valencia::mass];
        after[valencia::mass] += u[valencia::mass];
    }
    EXPECT_GT(std::abs(dt * work), 1e-5);
    EXPECT_GT(moved, 1e-5);
    EXPECT_GT(recoiled, 1e-5);
    EXPECT_GT(wrongOldFrame, 20 * residualTolerance);
    EXPECT_GT(wrongRawFrame, 20 * residualTolerance);
    for (std::size_t k = 0; k < before.size(); ++k) {
        EXPECT_NEAR(after[k] - before[k], k == valencia::tau ? dt * work : 0, balanceTolerance);
    }
    EXPECT_EQ(packed, acceptedPacked);
    for (std::size_t i = 0; i < size; ++i) {
        EXPECT_EQ(old[i].gas, accepted[i].gas);
        EXPECT_EQ(old[i].geometry, accepted[i].geometry);
    }

    // Check public rejected inputs last. Failed scratch outputs are unspecified.
    EXPECT_THROW(grrad::advanceCoupled(transport, shape, spacing, -dt,
        old, packed, next, advanced, opacity, false, options), std::invalid_argument);
    EXPECT_THROW(grrad::advanceCoupled(transport, shape, spacing, dt,
        old, packed, old, advanced, opacity, false, options), std::invalid_argument);
    EXPECT_EQ(packed, acceptedPacked);
    for (std::size_t i = 0; i < size; ++i) {
        EXPECT_EQ(old[i].gas, accepted[i].gas);
        EXPECT_EQ(old[i].geometry, accepted[i].geometry);
    }
}

} // namespace
