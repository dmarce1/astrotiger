#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>

#include "amr_apex.hpp"
#include "amr_radiation_hydro.hpp"
#include "amr_ratio.hpp"
#include "amr_transfer.hpp"
#include "dg/dg_transforms.hpp"
#include "radiation_node.hpp"
#include "simd.hpp"

namespace amr {
namespace {

    void checkLight(RadiationState<double> const& u) {
        if (!std::isfinite(u[3]) || !u.sanityCheck()) {
            throw std::runtime_error("Invalid M1 state in AMR radiation hydrodynamics");
        }
    }

    int offset(int width, int base) {
        int const r = refinementRatio();
        int levels = 0;
        while (width > base && width % r == 0) {
            width /= r;
            ++levels;
        }
        if (width != base) {
            throw std::invalid_argument(
                "Hydro and radiation base widths must differ by a power of the AMR ratio");
        }
        return levels;
    }

}    // namespace

template <class Gas>
RadiationHydro<Gas>::RadiationHydro(
    Gas& gas, M1Mesh& light, double mu, Opacities opacity, double ratio)
  : RadiationHydro(gas, light, mu, opacity, ratio, false) {}

template <class Gas>
RadiationHydro<Gas>::RadiationHydro(
    Gas& gas, M1Mesh& light, double mu, Opacities opacity, double ratio, bool distributed)
  : gas_(gas)
  , light_(light)
  , mu_(mu)
  , opacity_(opacity)
  , ratio_(ratio)
  , base_(std::min(gas.baseWidth(), light.width_))
  , gasOffset_(offset(gas.baseWidth(), base_))
  , lightOffset_(offset(light.width_, base_)) {
    if (gas.partitioned() != distributed || bool(light.partition_) != distributed ||
        !light.size() || gas.omega().rotating() || gas.scale().enabled() || gas.reacting()) {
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
// updated fields directly. Forming an increment and adding it back
// loses the residual heat when a stiff source cools the gas almost
// completely. Never reconstruct one reservoir from the other's change.
template <class Gas>
auto RadiationHydro<Gas>::solve(Polynomial const& gas, Light const& light, double dt) const
    -> Result {
    constexpr int order = Gas::order;
    static_assert(Gas::State::kGamma > 1 && std::isfinite(Gas::State::kGamma));
    using QuadratureGrid =
        DgNodal<double, 3, kNodeSize<1, order, kSolverQuadrature>, kSolverQuadrature>;
    using Nodes = QuadratureGrid::Volume;
    std::array<Nodes, 6> nodes;
    std::array<Nodes, 4> radiation;
    for (int f = 0; f < 6; ++f) {
        nodes[f] = dgSynthesize<double, 3, order, kSolverQuadrature>(gas[f]);
    }
    for (size_t q = 0; q < nodes[0].size(); ++q) {
        std::array<double, 4> u{nodes[0][q], nodes[1][q], nodes[2][q], nodes[4][q]};
        auto rad = light;
        double tau = nodes[5][q];
        ::radiation::detail::solveImplicitNode(
            rad, u, nodes[3][q], mu_, opacity_, Gas::State::kGamma, dt, &tau, ratio_);
        for (int f = 0; f < 4; ++f) {
            int const field = f == 3 ? 4 : f;
            nodes[field][q] = u[f];
            radiation[f][q] = rad[f];
        }
        nodes[5][q] = tau;
    }
    Result result;
    for (int f = 0; f < 5; ++f) {
        int const field = f < 3 ? f : f + 1;
        result.gas[f] = dgAnalyze<double, 3, order, kSolverQuadrature>(nodes[field]);
    }
    for (int f = 0; f < 4; ++f) {
        result.light[f] = QuadratureGrid::mean(radiation[f]);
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
        int const children = refinementPower(3);
        double const weight = 1. / children;
        for (int child = 0; child < children; ++child) {
            Polynomial fine;
            if (gas) {
                for (int f = 0; f < 6; ++f) {
                    fine[f] = prolong<3, order>((*gas)[f], child);
                }
            }
            auto const part =
                visit(level + 1, childPoint(x, child), gas ? &fine : nullptr, light, dt);
            if (gas) {
                // The mass adjoint includes the subcell volume fraction r^-3.
                for (int f = 0; f < 5; ++f) {
                    auto const contribution = restrictChild<3, order>(part.gas[f], child);
                    for (size_t m = 0; m < contribution.size(); ++m) {
                        result.gas[f][m] += contribution[m];
                    }
                }
            } else if (light) {
                for (int f = 0; f < 4; ++f) {
                    result.light[f] += weight * part.light[f];
                }
            }
        }
    }
    if (g.patch >= 0) storeGas(g, result.gas);
    if (r.patch >= 0) storeLight(r, result.light);
    return result;
}

template <class Gas>
void RadiationHydro<Gas>::storeGas(Cell g, std::array<Modes, 5>& fields) {
    constexpr int order = Gas::order;
    auto& out = gas_.sourceScratch(g.patch);
    for (int f = 0; f < 5; ++f) {
        int const field = f < 3 ? f : f + 1;
        auto& u = fields[f];
#ifndef NDEBUG
        for (double value : u) {
            if (!std::isfinite(value)) {
                throw std::runtime_error("Nonfinite AMR gas source projection");
            }
        }
#endif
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

template <class Gas>
void RadiationHydro<Gas>::storeLight(Cell r, std::array<double, 4> const& values) {
    checkLight(values);
    light_.pending_[r.patch][r.index] = values;
}

template <class Gas>
void RadiationHydro<Gas>::exchange(double dt) {
    if (!(dt >= 0 && std::isfinite(dt))) {
        throw std::invalid_argument("Invalid radiation exchange interval");
    }
    if (!dt || (!opacity_.kappa && !opacity_.chi)) {
        return;
    }
    OCTOII_APEX_PHASE(exchangeTime, "radiation.exchange");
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
    OCTOII_APEX_PHASE(coupledTime, "radiation.coupled");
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
