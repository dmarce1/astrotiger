#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <numbers>

#include "fo_ccz4_wave.hpp"
#include "grmhd_coupled.hpp"
#include "spacetime.hpp"
#include "valencia_coupled.hpp"

namespace manufactured {
namespace {

    namespace gr = fo_ccz4;
    constexpr double gasGamma = 5.0 / 3;

    template <class Fields>
    Fields loadFields(In in) {
        Fields result;
        assert(in.size() == result.size());
        std::copy_n(in.begin(), result.size(), result.begin());
        return result;
    }

    void storeFields(Out out, auto const& fields) {
        assert(out.size() == fields.size());
        std::copy(fields.begin(), fields.end(), out.begin());
    }

    // The same HLL split as the Valencia and GRMHD DG face operators. Here
    // the entire conservative flux belongs to the face, with no volume term.
    template <class System>
    void fluidFace(gr::State const& left, In gasL, gr::State const& right, In gasR, double invDx,
        Out dgasL, Out dgasR) {
        auto const ul = loadFields<typename System::Flux>(gasL);
        auto const ur = loadFields<typename System::Flux>(gasR);
        typename System::Point const pl(left, ul, gasGamma), pr(right, ur, gasGamma);
        auto const a = System::bounds(left, pl, 0), b = System::bounds(right, pr, 0);
        auto const flux = valencia::hll(ul, ur, pl.flux(left, ul, 0), pr.flux(right, ur, 0),
            std::min(a.lower, b.lower), std::max(a.upper, b.upper));
        for (std::size_t i = 0; i < flux.size(); ++i) {
            dgasL[i] -= invDx * flux[i];
            dgasR[i] += invDx * flux[i];
        }
    }

    GrGas recovered(auto const& point, double density) {
        auto const& v = point.primitive;
        GrGas result{v.rho, v.pressure, point.lapse, 1, v.velocity[0], {}};
        if (v.rho > 0) {
            result.lorentz = density / (point.volume * v.rho);
            // With magnetic stresses S_i is no longer proportional to v_i.
            double const inversePhi2 = 1 / point.phi2;
            for (int i = 0; i < 3; ++i) {
                for (int j = 0; j < 3; ++j) {
                    result.lowerVelocity[i] += point.metric.g[i][j] * v.velocity[j];
                }
                result.lowerVelocity[i] *= inversePhi2;
            }
        }
        return result;
    }

}    // namespace

void exactGr(
    double phase, double rho, double pressure, Out g, Out gas, Out fg, Out fgas, Out sg, Out sgas) {
    // Dumbser et al., arXiv:1707.09910, Eqs. (52)-(53). On this particular
    // profile the vacuum operator equals -d_x g, so F_g = g is exact even
    // when the manufactured wave travels at a different speed.
    auto const wave = gr::gaugeWave({phase, 0, 0}, 0, 0.04);
    storeFields(g, wave);
    storeFields(fg, wave);
    std::fill(sg.begin(), sg.end(), 0.0);
    if (gas.empty()) {
        return;
    }

    // Resting gas in gamma_ij = diag(H,1,1), alpha = sqrt(gamma) = sqrt(H).
    // Evaluate the projections directly, independently of the numerical RHS.
    double const alpha = std::exp(wave[gr::logAlpha]);
    double const h = alpha * alpha;
    double const thermal = pressure / (gasGamma - 1);
    double magneticPressure = 0;
    if (gas.size() == grmhd::Conserved{}.size()) {
        // Transverse B^y in the orthonormal y direction. B^x and Phi vanish,
        // so the divergence constraint holds and the cleaning sources vanish.
        double const by =
            std::sqrt(0.2 * pressure) * (1 + 0.2 * std::cos(2 * std::numbers::pi * phase));
        magneticPressure = 0.5 * by * by;
        storeFields(gas.subspan(grmhd::magnetic), std::array{0., alpha * by, 0., 0.});
        std::fill(fgas.begin() + grmhd::magnetic, fgas.end(), 0.);
        std::fill(sgas.begin() + grmhd::magnetic, sgas.end(), 0.);

        // The mixed spatial stress is diag(p+p_B, p-p_B, p+p_B).
        // Project its trace-free part onto the conformal metric.
        double const factor = 8 * std::numbers::pi * alpha * by * by / 3;
        for (int i = 0; i < 3; ++i) {
            sg[gr::at(i, i)] = factor * wave[gr::metric(i, i)] * (i == 1 ? 2 : -1);
        }
    }

    double const normalPressure = pressure + magneticPressure;
    double const excess = thermal + magneticPressure;
    double const energy = rho + excess;
    storeFields(gas.first(5), valencia::Conserved{0, 0, 0, alpha * rho, alpha * excess});
    storeFields(fgas.first(5), valencia::Conserved{h * normalPressure, 0, 0, 0, 0});
    storeFields(sgas.first(5),
        valencia::Conserved{h * (normalPressure - energy) * wave[gr::A], 0, 0, 0,
            h * normalPressure * wave[gr::K]});

    // Zero momentum, trace S = 3p + p_B and unit cleaning speed.
    sg[gr::K] = 4 * std::numbers::pi * alpha * (3 * (pressure - energy) + magneticPressure);
    sg[gr::theta] = -8 * std::numbers::pi * alpha * energy;
}

void volumeGr(In g, In gas, In slopeG, Out dg, Out dgas) {
    auto const geometry = loadFields<gr::State>(g);
    gr::Gradient gradient{};
    gradient[0] = loadFields<gr::State>(slopeG);
    auto rate = gr::rhs(geometry, gradient);
    if (gas.size() == grmhd::Conserved{}.size()) {
        grmhd::Point const point(geometry, loadFields<grmhd::Conserved>(gas), gasGamma);
        grmhd::addMatter(rate, point, {});
        storeFields(dgas, grmhd::sources(geometry, point, grmhd::Parameters{}.damping));
    } else if (!gas.empty()) {
        valencia::Point const point(geometry, loadFields<valencia::Conserved>(gas), gasGamma);
        valencia::addMatter(rate, point, {});
        storeFields(dgas, valencia::sources(geometry, point));
    }
    storeFields(dg, rate);
}

void faceGr(In gL, In gasL, In gR, In gasR, double invDx, Out dgL, Out dgasL, Out dgR, Out dgasR) {
    auto const left = loadFields<gr::State>(gL);
    auto const right = loadFields<gr::State>(gR);
    auto const jump = gr::fluctuations(left, right, 0);
    for (std::size_t i = gr::firstPde; i < left.size(); ++i) {
        dgL[i] -= invDx * jump.left[i];
        dgR[i] -= invDx * jump.right[i];
    }
    if (gasL.size() == grmhd::Conserved{}.size()) {
        fluidFace<grmhd::Coupled>(left, gasL, right, gasR, invDx, dgasL, dgasR);
    } else if (!gasL.empty()) {
        fluidFace<valencia::Coupled>(left, gasL, right, gasR, invDx, dgasL, dgasR);
    }
}

void projectGr(Out g) {
    auto geometry = loadFields<gr::State>(g);
    gr::project(geometry);
    storeFields(g, geometry);
}

GrGas recoverGr(In g, In gas) {
    if (gas.empty()) {
        return {0, 0, std::exp(g[gr::logAlpha]), 1, 0, {}};
    }
    auto const geometry = loadFields<gr::State>(g);
    if (gas.size() == grmhd::Conserved{}.size()) {
        auto const fluid = loadFields<grmhd::Conserved>(gas);
        return recovered(grmhd::Point(geometry, fluid, gasGamma), fluid[grmhd::mass]);
    }
    auto const fluid = loadFields<valencia::Conserved>(gas);
    return recovered(valencia::Point(geometry, fluid, gasGamma), fluid[valencia::mass]);
}

}    // namespace manufactured
