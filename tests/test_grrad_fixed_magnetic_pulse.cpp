#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numeric>
#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>

#include "grmhd_coupled.hpp"
#include "grrad_transport.hpp"

namespace {

using Gas = grmhd::Conserved;
using Radiation = grrad::State;
using Vec = grrad::Vec;
constexpr std::size_t cells = 5;
constexpr double dx = 0.25;
constexpr double dt = 0.01;
constexpr double gammaGas = 1.4;
constexpr double normalField = 0.375;
constexpr double damping = 0.7;
constexpr double detailTolerance = 2e-12;
constexpr double balanceTolerance = 5e-12;
constexpr double residualTolerance = 2e-11;
constexpr double activityFloor = 1e-5;
constexpr grrad::Shape shape{cells, 1, 1};
constexpr grrad::Vec spacing{dx, 0, 0};
constexpr grrad::Opacity transparent{0, 0, 1, gammaGas};
constexpr grrad::Opacity absorbing{2.0, 0.8, 1, gammaGas};

std::size_t left(std::size_t i) { return (i + cells - 1) % cells; }
std::size_t right(std::size_t i) { return (i + 1) % cells; }

double periodicUpdate(double old, double before, double after, double leftFlux, double rightFlux) {
    // Same unit light-speed finite-volume stencil as the fixed-metric gray
    // Valencia path. No changes to the native GRMHD physical flux.
    return old + (dt / (2 * dx)) * (leftFlux - rightFlux + before + after - 2 * old);
}

double dot(Vec const &a, Vec const &b) {
    return std::inner_product(a.begin(), a.end(), b.begin(), 0.0);
}

void checkRecovered(Gas const &u, grmhd::Primitive const &p) {
    for (double const q : u) EXPECT_TRUE(std::isfinite(q));
    ASSERT_TRUE(std::isfinite(p.rho) && p.rho > 0);
    ASSERT_TRUE(std::isfinite(p.pressure) && p.pressure > 0);
    double const v2 = dot(p.velocity, p.velocity);
    ASSERT_GE(v2, 0.0);
    ASSERT_LT(v2, 0.36);
    double const w = 1 / std::sqrt(1 - v2);
    double const b2 = dot(p.magnetic, p.magnetic);
    double const bv = dot(p.magnetic, p.velocity);
    double const inertia = (p.rho + p.pressure * gammaGas / (gammaGas - 1)) * w * w;
    double const energy = inertia - p.pressure + 0.5 * (b2 * (1 + v2) - bv * bv);
    EXPECT_NEAR(u[grmhd::mass], p.rho * w, detailTolerance);
    EXPECT_NEAR(u[grmhd::tau] + u[grmhd::mass], energy, detailTolerance);
    for (int k = 0; k < 3; ++k) {
        EXPECT_NEAR(u[k], (inertia + b2) * p.velocity[k] - bv * p.magnetic[k], detailTolerance);
        EXPECT_EQ(u[grmhd::magnetic + k], p.magnetic[k]);
    }
    EXPECT_EQ(u[grmhd::cleaning], p.cleaning);
}

Radiation sourceReference(Radiation const &u, grmhd::Primitive const &p) {
    // Flat unit-volume slice. Contract the Levermore pressure tensor and
    // construct the four-force without calling the production interaction.
    Vec const flux{u[1], u[2], u[3]};
    double const energy = u[0];
    double const reduced2 = dot(flux, flux) / (energy * energy);
    double const root = std::sqrt(4 - 3 * reduced2);
    double const vf = dot(p.velocity, flux);
    Vec pv{};
    for (int i = 0; i < 3; ++i) {
        pv[i] = (3 / (2 + root)) * flux[i] * vf / energy
            + (energy * (root - 1) / 3) * p.velocity[i];
    }
    double const v2 = dot(p.velocity, p.velocity);
    double const w = 1 / std::sqrt(1 - v2);
    double const j = w * w * (energy - 2 * vf + dot(p.velocity, pv));
    double const temperature = p.pressure / p.rho;
    double const equilibrium = temperature * temperature * temperature * temperature;
    double const emissivity = absorbing.absorption * equilibrium + absorbing.scattering * j;
    double const extinction = absorbing.absorption + absorbing.scattering;
    Radiation rate{};
    rate[0] = w * (emissivity - extinction * (energy - vf));
    for (int i = 0; i < 3; ++i) {
        rate[i + 1] = w * (emissivity * p.velocity[i] - extinction * (flux[i] - pv[i]));
    }
    return rate;
}

void checkCone(Radiation const &u) {
    for (double const q : u) EXPECT_TRUE(std::isfinite(q));
    ASSERT_GT(u[0], 0.0);
    EXPECT_LT(std::hypot(u[1], u[2], u[3]), 0.8 * u[0]);
}

Radiation unpack(std::vector<double> const &u, std::size_t i) {
    Radiation r{};
    std::copy_n(u.begin() + 4 * i, 4, r.begin());
    return r;
}

TEST(GrRad, FixedMagneticPulseComposition) {
    auto const geometry = fo_ccz4::minkowski();
    std::array<fo_ccz4::State, cells> geometries{};
    geometries.fill(geometry);
    for (bool const magnetic : {false, true}) {
        SCOPED_TRACE(magnetic ? "nonzero field" : "zero field comparator");
        double const bx = magnetic ? normalField : 0.0;
        std::array<Gas, cells> old{}, flux{}, transported{};
        std::array<grrad::Cell, cells> hd{}, hdNext{};
        std::array<grmhd::Primitive, cells> primitive{};
        std::vector<double> initialRadiation(4 * cells), streamedRadiation(4 * cells), hdRadiation(4 * cells);
        grrad::Transport radiationTransport(1, false);
        grrad::Frame const initialFrame(geometry);
        for (std::size_t i = 0; i < cells; ++i) {
            double const x = static_cast<double>(i) / static_cast<double>(cells);
            auto &p = primitive[i];
            p = {0.8 + 0.12 * x, {0.16 + 0.05 * x, 0.07 - 0.15 * x, 0.04},
                0.12 + 0.025 * x, {bx, magnetic ? 0.09 + 0.28 * x : 0.0,
                    magnetic ? -0.075 : 0.0}, 0.0};
            old[i] = grmhd::fromPrimitive(geometry, p, gammaGas);
            hd[i] = {geometry, valencia::fromPrimitive(geometry, {p.rho, p.velocity, p.pressure}, gammaGas)};
            double const e = 0.14 + (i == 2 ? 0.06 : 0.02 * x);
            auto const packed = initialFrame.pack(e, {0.28 * e, -0.07 * e, 0.05 * e});
            std::copy(packed.begin(), packed.end(), initialRadiation.begin() + 4 * i);

            grmhd::Point const point(geometry, old[i], gammaGas);
            ASSERT_NO_FATAL_FAILURE(checkRecovered(old[i], point.primitive));
            flux[i] = point.flux(geometry, old[i], 0);
            ASSERT_EQ(old[i][grmhd::magnetic], bx);
            EXPECT_EQ(flux[i][grmhd::magnetic], 0.0);
            EXPECT_EQ(flux[i][grmhd::cleaning], bx);
            EXPECT_NEAR(flux[i][grmhd::magnetic + 1],
                p.velocity[0] * p.magnetic[1] - p.velocity[1] * bx, detailTolerance);
            auto const sources = grmhd::sources(geometry, point, damping);
            for (double const q : sources) EXPECT_EQ(q, 0.0);
            if (!magnetic) {
                for (std::size_t k = 0; k < hd[i].gas.size(); ++k) {
                    EXPECT_NEAR(hd[i].gas[k], old[i][k], detailTolerance);
                }
            }
        }
        auto const acceptedGas = old;
        auto const acceptedRadiation = initialRadiation;
        ASSERT_NO_THROW(radiationTransport.advance(
            shape, spacing, dt, geometries, initialRadiation, streamedRadiation));
        double inductionDifference = 0, gasMotion = 0, radiationMotion = 0;
        for (std::size_t i = 0; i < cells; ++i) {
            SCOPED_TRACE(i);
            auto const l = left(i), r = right(i);
            for (std::size_t k = 0; k < old[i].size(); ++k) {
                transported[i][k] = periodicUpdate(old[i][k], old[l][k], old[r][k], flux[l][k], flux[r][k]);
            }
            ASSERT_EQ(transported[i][grmhd::magnetic], bx);
            EXPECT_EQ(transported[i][grmhd::cleaning], 0.0);
            double const inductionLeft =
                primitive[l].velocity[0] * primitive[l].magnetic[1] - primitive[l].velocity[1] * bx;
            double const inductionRight =
                primitive[r].velocity[0] * primitive[r].magnetic[1] - primitive[r].velocity[1] * bx;
            auto const transverse = grmhd::magnetic + 1;
            EXPECT_NEAR(transported[i][transverse],
                periodicUpdate(old[i][transverse], old[l][transverse], old[r][transverse],
                    inductionLeft, inductionRight), detailTolerance);
            double const passive = periodicUpdate(old[i][transverse], old[l][transverse], old[r][transverse],
                primitive[l].velocity[0] * primitive[l].magnetic[1],
                primitive[r].velocity[0] * primitive[r].magnetic[1]);
            inductionDifference = std::max(inductionDifference, std::abs(transported[i][transverse] - passive));
            gasMotion = std::max(gasMotion, std::abs(transported[i][grmhd::mass] - old[i][grmhd::mass]));
            radiationMotion = std::max(radiationMotion, std::abs(streamedRadiation[4 * i] - initialRadiation[4 * i]));
        }
        for (std::size_t i = 0; i < cells; ++i) {
            double const divB =
                (transported[right(i)][grmhd::magnetic] - transported[left(i)][grmhd::magnetic]) / (2 * dx);
            EXPECT_EQ(divB, 0.0);
        }
        EXPECT_GT(gasMotion, activityFloor);
        EXPECT_GT(radiationMotion, activityFloor);
        if (magnetic) EXPECT_GT(inductionDifference, activityFloor);

        // A separate point control detects removing the cleaning flux or
        // damping even though the divergence-free pulse keeps Phi zero.
        auto cleaningProbe = primitive[0];
        cleaningProbe.cleaning = 0.0625;
        auto const cleaningGas = grmhd::fromPrimitive(geometry, cleaningProbe, gammaGas);
        grmhd::Point const cleaningPoint(geometry, cleaningGas, gammaGas);
        EXPECT_EQ(cleaningPoint.flux(geometry, cleaningGas, 0)[grmhd::magnetic], cleaningProbe.cleaning);
        EXPECT_EQ(cleaningPoint.flux(geometry, cleaningGas, 0)[grmhd::cleaning], bx);
        EXPECT_NEAR(grmhd::sources(geometry, cleaningPoint, damping)[grmhd::cleaning],
            -damping * cleaningProbe.cleaning, detailTolerance);

        for (auto const op : {transparent, absorbing}) {
            SCOPED_TRACE(op.absorption);
            auto nextGas = transported;
            auto nextRadiation = streamedRadiation;
            if (!magnetic) {
                ASSERT_NO_THROW(grrad::advanceCoupled(radiationTransport, shape, spacing, dt,
                    hd, initialRadiation, hdNext, hdRadiation, op, true));
            }
            std::array<double, 5> initialBudget{}, finalBudget{};
            double recoilEnergy = 0, recoilMomentum = 0;
            for (std::size_t i = 0; i < cells; ++i) {
                SCOPED_TRACE(i);
                auto const prior = unpack(streamedRadiation, i);
                auto out = prior;
                int iterations = -1;
                ASSERT_NO_THROW(iterations = grrad::exchange(geometry, out, nextGas[i], op, dt));
                if (op.absorption == 0) {
                    EXPECT_EQ(iterations, 0);
                    EXPECT_EQ(nextGas[i], transported[i]);
                    EXPECT_EQ(out, prior);
                } else {
                    EXPECT_GT(iterations, 0);
                    recoilEnergy = std::max(recoilEnergy, std::abs(out[0] - prior[0]));
                    for (int k = 1; k < 4; ++k) {
                        recoilMomentum = std::max(recoilMomentum, std::abs(out[k] - prior[k]));
                    }
                }
                ASSERT_NO_FATAL_FAILURE(checkCone(out));
                grmhd::Point const recovered(geometry, nextGas[i], gammaGas);
                ASSERT_NO_FATAL_FAILURE(checkRecovered(nextGas[i], recovered.primitive));
                EXPECT_EQ(nextGas[i][grmhd::mass], transported[i][grmhd::mass]);
                for (std::size_t k = grmhd::magnetic; k < nextGas[i].size(); ++k) {
                    EXPECT_EQ(nextGas[i][k], transported[i][k]);
                }

                auto const rate = sourceReference(out, recovered.primitive);
                for (int k = 0; k < 4; ++k) {
                    int const gi = k == 0 ? grmhd::tau : k - 1;
                    if (op.absorption > 0) {
                        EXPECT_NEAR(out[k] - prior[k], dt * rate[k], residualTolerance);
                    }
                    EXPECT_NEAR(nextGas[i][gi] + out[k],
                        transported[i][gi] + prior[k], balanceTolerance);
                    initialBudget[gi] += old[i][gi] + initialRadiation[4 * i + k];
                    finalBudget[gi] += nextGas[i][gi] + out[k];
                    if (!magnetic) {
                        EXPECT_NEAR(nextGas[i][gi], hdNext[i].gas[gi], detailTolerance);
                        EXPECT_NEAR(out[k], hdRadiation[4 * i + k], detailTolerance);
                    }
                }
                initialBudget[grmhd::mass] += old[i][grmhd::mass];
                finalBudget[grmhd::mass] += nextGas[i][grmhd::mass];
                if (!magnetic) {
                    EXPECT_EQ(hdNext[i].geometry, geometry);
                    EXPECT_NEAR(nextGas[i][grmhd::mass], hdNext[i].gas[valencia::mass], detailTolerance);
                }
                std::copy(out.begin(), out.end(), nextRadiation.begin() + 4 * i);
            }
            for (std::size_t k = 0; k < initialBudget.size(); ++k) {
                EXPECT_NEAR(finalBudget[k], initialBudget[k], balanceTolerance);
            }
            if (op.absorption > 0) {
                EXPECT_GT(recoilEnergy, activityFloor);
                EXPECT_GT(recoilMomentum, activityFloor);
            }

            // Invalid calls happen after successful checks. Each fixture call
            // is scalar, so it must preserve the two supplied endpoint buffers.
            auto failedGas = nextGas[2];
            auto failedRadiation = unpack(nextRadiation, 2);
            auto const savedGas = failedGas;
            auto const savedRadiation = failedRadiation;
            EXPECT_THROW(grrad::exchange(geometry, failedRadiation, failedGas, op, -dt), std::invalid_argument);
            EXPECT_EQ(failedGas, savedGas);
            EXPECT_EQ(failedRadiation, savedRadiation);
            failedRadiation[1] = 2 * failedRadiation[0];
            failedRadiation[2] = failedRadiation[3] = 0;
            auto const malformed = failedRadiation;
            EXPECT_THROW(grrad::exchange(geometry, failedRadiation, failedGas, op, dt), std::domain_error);
            EXPECT_EQ(failedGas, savedGas);
            EXPECT_EQ(failedRadiation, malformed);
        }
        EXPECT_EQ(old, acceptedGas);
        EXPECT_EQ(initialRadiation, acceptedRadiation);
    }
}

} // namespace
