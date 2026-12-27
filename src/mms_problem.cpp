#include <array>
#include <cmath>

#include "constants.hpp"
#include "mms_problem.hpp"
#include "radiation.hpp"

namespace mms {

ImplicitExchange::ImplicitExchange() {
    auto const cons = getCodeConstants();
    // Match the MMS equilibrium energy (e/rho)^4 in the solver's code units.
    mu_ = std::sqrt(std::sqrt(kEmission / cons.aR)) * cons.kB / ((kGamma - 1) * cons.amu);
}

void ImplicitExchange::operator()(Fields& u, double const dt, double* tau) const {
    std::array<double, 4> uR{u[5], u[6], u[7], u[8]};
    std::array<double, 4> uG{u[0], u[1], u[2], u[4]};
    solveImplicitRadiation(uR, uG, u[3], mu_, kKappa, kChi, kGamma, dt, tau);
    u = {uG[0], uG[1], uG[2], u[3], uG[3], uR[0], uR[1], uR[2], uR[3]};
}

Fields ImplicitExchange::stageRate(
    Fields const& u, double const dt, double const tau, double& tauRate) const {
    if (dt == 0) {
        return exchange(u, &tau, &tauRate);
    }
    std::array<double, 4> rad{u[5], u[6], u[7], u[8]};
    std::array<double, 4> gas{u[0], u[1], u[2], u[4]};
    double thermal;
    solveImplicitRadiationStage(rad, gas, u[3], mu_, {kKappa, kChi, 0}, kGamma, dt, &tau, thermal);
    Fields const stage{gas[0], gas[1], gas[2], u[3], gas[3], rad[0], rad[1], rad[2], rad[3]};
    return radiationExchange(stage, kKappa, kChi, kEmission, &thermal, &tauRate, kGamma);
}

Fields conserved(Sample const& sample) {
    return conservedValues(sample.value);
}

Fields conservedValues(Fields const& u) {
    double const kinetic = 0.5 * u[0] * (sqr(u[1]) + sqr(u[2]) + sqr(u[3]));
    return {u[0] * u[1], u[0] * u[2], u[0] * u[3], u[0], u[4] + kinetic, u[5], u[6], u[7], u[8]};
}

namespace {

double gasResidual(Sample const& sample, auto& result) {
    auto const& u = sample.value;
    auto const& d = sample.derivative;
    auto const material = [&](int const field) {
        return d[0][field] + u[1] * d[1][field] + u[2] * d[2][field] + u[3] * d[3][field];
    };

    // Euler residual from the primitive material derivatives, with gamma = 5/3.
    double const divV = d[1][1] + d[2][2] + d[3][3];
    result[3] = material(0) + u[0] * divV;
    double const thermal = material(4) + kGamma * u[4] * divV;
    result[4] = thermal;
    for (int i = 0; i < 3; ++i) {
        double const v = u[1 + i];
        result[i] = v * result[3] + u[0] * material(1 + i) + (2.0 / 3.0) * d[1 + i][4];
        result[4] += v * (result[i] - 0.5 * v * result[3]);
    }

    return thermal;
}

double tracerSource(double internal, double thermal) {
    return std::pow(internal, 1 / kGamma - 1) * thermal / kGamma;
}

}    // namespace

std::array<double, 6> hydroForcing(Sample const& sample) {
    std::array<double, 6> result;
    double const thermal = gasResidual(sample, result);
    result[5] = tracerSource(sample.value[4], thermal);
    return result;
}

Fields forcing(Sample const& sample, bool const coupled, double* tauSource,
    double const radiationScale) {
    auto const& u = sample.value;
    auto const& d = sample.derivative;
    Fields result{};
    double thermal = gasResidual(sample, result);

    // Differentiate the M1 pressure P_ij = p delta_ij + F_i F_j / (E + p).
    double const energy = u[8];
    double const flux2 = sqr(u[5]) + sqr(u[6]) + sqr(u[7]);
    double const root = std::sqrt(4 * sqr(energy) - 3 * flux2);
    double const p = (root - energy) / 3;
    double const invH = 1 / (energy + p);
    for (int j = 0; j < 3; ++j) {
        auto const& dx = d[1 + j];
        double const fluxDotDx = u[5] * dx[5] + u[6] * dx[6] + u[7] * dx[7];
        double const dp = ((4 * energy * dx[8] - 3 * fluxDotDx) / root - dx[8]) / 3;
        double const beta = u[5 + j] * invH;
        double const dBeta = (dx[5 + j] - beta * (dx[8] + dp)) * invH;
        result[8] += dx[5 + j];
        result[5 + j] += dp;
        for (int i = 0; i < 3; ++i) {
            result[5 + i] += dx[5 + i] * beta + u[5 + i] * dBeta;
        }
    }

    if (coupled) {
        // Subtract the physical source directly from the exact primitive state.
        double const speed2 = sqr(u[1]) + sqr(u[2]) + sqr(u[3]);
        double const velocityDotFlux = u[1] * u[5] + u[2] * u[6] + u[3] * u[7];
        double const gamma = 1 + 0.5 * speed2;
        double const t = 1 - velocityDotFlux * invH;
        double const shift = (1 + speed2) * t * (velocityDotFlux - (energy + p) * speed2);
        double const equilibrium = kEmission * sqr(sqr(u[4] / u[0]));
        double const power = gamma
            * (kKappa * (energy - equilibrium - velocityDotFlux) + (kChi - kKappa) * shift);
        double const drag = gamma * kChi * t;
        double const advect = power - drag * (energy + p);
        for (int i = 0; i < 3; ++i) {
            double const force = drag * u[5 + i] + advect * u[1 + i];
            result[i] -= force;
            result[5 + i] += force;
            thermal += u[1 + i] * force;
        }
        result[4] -= power;
        result[8] += power;
        thermal -= power;
    }
    // The prescribed profile uses physical time. RSLA scales only the
    // radiation flux divergence and radiation side of the four-force.
    for (int f = 5; f < 9; ++f) {
        result[f] = d[0][f] + radiationScale * result[f];
    }
    if (tauSource) {
        *tauSource = tracerSource(u[4], thermal);
    }
    return result;
}

}    // namespace mms
