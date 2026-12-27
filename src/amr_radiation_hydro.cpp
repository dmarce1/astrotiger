#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <stdexcept>

#include "amr_radiation_hydro.hpp"
#include "amr_transfer.hpp"
#include "dg/dg_transforms.hpp"
#include "radiation.hpp"
#include "simd.hpp"

namespace amr {
namespace {

    void checkLight(RadiationState<double> const& u) {
        if (!std::isfinite(u[3]) || !u.sanityCheck()) {
            throw std::runtime_error("Invalid M1 state in AMR radiation hydrodynamics");
        }
    }

    int offset(int width, int base) {
        if (width % base || !std::has_single_bit(unsigned(width / base))) {
            throw std::invalid_argument("Hydro and radiation base widths must have a dyadic ratio");
        }
        return std::countr_zero(unsigned(width / base));
    }

}    // namespace

template <class Gas>
RadiationHydro<Gas>::RadiationHydro(
    Gas& gas, M1Mesh& light, double mu, Opacities opacity, double ratio)
  : gas_(gas)
  , light_(light)
  , mu_(mu)
  , opacity_(opacity)
  , ratio_(ratio)
  , base_(std::min(gas.baseWidth(), light.width_))
  , gasOffset_(offset(gas.baseWidth(), base_))
  , lightOffset_(offset(light.width_, base_)) {
    if (gas.partitioned() || light.partition_ || !light.size() || gas.omega().rotating() ||
        gas.scale().enabled() || gas.reacting()) {
        throw std::invalid_argument("Expected synchronized stationary Euler and M1 meshes");
    }
    if (!(mu > 0 && std::isfinite(mu) && ratio >= 1 && std::isfinite(ratio) && opacity.kappa >= 0 &&
            std::isfinite(opacity.kappa) && opacity.scattering >= 0 &&
            opacity.chi >= opacity.scattering && std::isfinite(opacity.chi)) ||
        opacity.marshak) {
        throw std::invalid_argument("Invalid AMR radiation exchange parameters");
    }
}

// One source solve at each volume node of the finer cell. Project the
// actual gas and radiation changes returned by the same implicit solve.
// Deriving either one by subtracting the other medium's large energies
// can erase the entire change in the smaller reservoir.
template <class Gas>
auto RadiationHydro<Gas>::solve(Polynomial const& gas, Light const& light, double dt) const
    -> Result {
    constexpr int order = Gas::order;
    using Nodes = std::array<double, kNodeSize<3, order, kSolverQuadrature>>;
    std::array<Nodes, 6> nodes;
    std::array<Nodes, 4> radiation;
    for (int f = 0; f < 6; ++f) {
        nodes[f] = dgSynthesize<double, 3, order, kSolverQuadrature>(gas[f]);
    }
    for (size_t q = 0; q < nodes[0].size(); ++q) {
        std::array<double, 4> u{nodes[0][q], nodes[1][q], nodes[2][q], nodes[4][q]};
        auto rad = light;
        double tau = nodes[5][q];
        solveImplicitRadiation(
            rad, u, nodes[3][q], mu_, opacity_, Gas::State::kGamma, dt, &tau, ratio_);
        for (int f = 0; f < 4; ++f) {
            int const field = f == 3 ? 4 : f;
            nodes[field][q] = u[f] - nodes[field][q];
            radiation[f][q] = rad[f];
        }
        nodes[5][q] = tau - nodes[5][q];
    }
    Result result;
    for (int f = 0; f < 5; ++f) {
        int const field = f < 3 ? f : f + 1;
        result.delta[f] = dgAnalyze<double, 3, order, kSolverQuadrature>(nodes[field]);
    }
    for (int f = 0; f < 4; ++f) {
        result.light[f] = dgAnalyze<double, 3, order, kSolverQuadrature>(radiation[f])[0];
    }
    return result;
}

// Only descend while at least one side is still refined. A resolved gas
// polynomial is prolonged, while a resolved FV moment is piecewise constant.
// A leaf receives exactly one write, even across several levels of mismatch.
template <class Gas>
auto RadiationHydro<Gas>::visit(
    int level, PointD<3> x, Polynomial const* gas, Light const* light, double dt) -> Result {
    constexpr int order = Gas::order;
    Cell g{-1, 0}, r{-1, 0};
    Polynomial local;
    if (!gas && level >= gasOffset_) {
        int const l = level - gasOffset_;
        auto const c = gas_.exchange_.locate(gas_.layout(), l, x);
        if (gas_.region(c.patch).level == l) {
            g = c;
            for (int f = 0; f < 6; ++f) {
                local[f] = cell_simd::load<double>(gas_.state(g.patch)[f], g.index);
            }
            gas = &local;
        }
    }
    if (!light && level >= lightOffset_) {
        int const l = level - lightOffset_;
        auto const c = light_.plan_.locate(light_.layout(), l, x);
        if (light_.region(c.patch).level == l) {
            r = c;
            light = &light_.state(r.patch)[r.index];
        }
    }
    Result result;
    if (gas && light) {
        result = solve(*gas, *light, dt);
    } else {
        for (int child = 0; child < 8; ++child) {
            Polynomial fine;
            if (gas) {
                for (int f = 0; f < 6; ++f) {
                    fine[f] = prolong<3, order>((*gas)[f], child);
                }
            }
            auto const part =
                visit(level + 1, childPoint(x, child), gas ? &fine : nullptr, light, dt);
            if (gas) {
                // The mass adjoint includes the subcell volume 1/8.
                for (int f = 0; f < 5; ++f) {
                    auto const contribution = restrictChild<3, order>(part.delta[f], child);
                    for (size_t m = 0; m < contribution.size(); ++m) {
                        result.delta[f][m] += contribution[m];
                    }
                }
            } else if (light) {
                for (int f = 0; f < 4; ++f) {
                    result.light[f] += 0.125 * part.light[f];
                }
            }
        }
    }
    if (g.patch >= 0) {
        auto& out = gas_.sourceScratch(g.patch);
        for (int f = 0; f < 5; ++f) {
            int const field = f < 3 ? f : f + 1;
            auto& u = local[field];
            for (size_t m = 0; m < u.size(); ++m) {
                u[m] += result.delta[f][m];
                if (!std::isfinite(u[m])) {
                    throw std::runtime_error("Nonfinite AMR gas source projection");
                }
            }
            if (field >= 4) {
                if (!(u[0] > 0)) {
                    throw std::runtime_error("Nonpositive AMR gas energy or tracer");
                }
                double const theta =
                    Gas::State::positiveTheta(u[0], dgBernsteinMinimum<double, 3, order>(u));
                for (size_t m = 1; m < u.size(); ++m) {
                    u[m] *= theta;
                }
            }
            cell_simd::store(out[field], g.index, u);
        }
    }
    if (r.patch >= 0) {
        checkLight(result.light);
        light_.pending_[r.patch][r.index] = result.light;
    }
    return result;
}

template <class Gas>
void RadiationHydro<Gas>::exchange(double dt) {
    if (!(dt >= 0 && std::isfinite(dt))) {
        throw std::invalid_argument("Invalid radiation exchange interval");
    }
    if (!dt || (!opacity_.kappa && !opacity_.chi)) {
        return;
    }
    for (size_t p = 0; p < light_.size(); ++p) {
        light_.pending_[p].resize(light_.state(p).size());
    }
    // A base cell owns all its descendants on both meshes. No two workers
    // write the same leaf, including when a patch crosses a slab boundary.
    forPatches(base_, [&](size_t i) {
        for (int j = 0; j < base_; ++j) {
            for (int k = 0; k < base_; ++k) {
                visit(0, {int(i), j, k}, nullptr, nullptr, dt);
            }
        }
    });

    // Publish only after all implicit solves and positivity checks succeeded.
    // Density is unchanged, including all nonconstant modes.
    for (size_t p = 0; p < gas_.size(); ++p) {
        auto& scratch = gas_.sourceScratch(p);
        for (int field : {0, 1, 2, 4, 5}) {
            gas_.state(p)[field].swap(scratch[field]);
        }
    }
    light_.current_.swap(light_.pending_);
}

template <class Gas>
double RadiationHydro<Gas>::advance(double time, double finalTime, TimeStepping method) {
    if (!(finalTime > time)) {
        throw std::invalid_argument("Expected an increasing radiation hydro interval");
    }
    double const dt = gas_.advance(time, finalTime, method);
    cycles_ = 0;
    double elapsed = 0;
    while (elapsed < dt) {
        // Both media see the same physical unit cube. Scattering belongs
        // to the mixed-frame source, not the stationary transport damping.
        double const step =
            light_.advance(dt - elapsed, method, 0, ratio_, false, checkLight, elapsed, 1.);
        exchange(step);
        elapsed += step;
        ++cycles_;
    }
    return dt;
}

template class RadiationHydro<Hydro3D>;
template class RadiationHydro<AderHydro3D>;

}    // namespace amr
