// Element-parallel Q3 SSPRK(10,4) with isolated, self-consistent gravity.
#pragma once

#include <array>
#include <cstddef>
#include <experimental/simd>
#include <utility>

#include "nodal_gravity_predict.hpp"
#include "nodal_simd.hpp"
#include "nodal_stellar.hpp"
#include "nodal_surface_predict.hpp"
#include "nodal_surface_transport.hpp"

namespace nodal {

template <>
struct SimdHydro<3, 4>::SelfGravity
  : stellar::Evolution<stellar::IsolatedMesh, SimdHydro<3, 4>::SelfGravity> {
    using Base = stellar::Evolution<stellar::IsolatedMesh, SelfGravity>;
    using Base::Base;
    using Pack = std::experimental::native_simd<double>;
    static constexpr std::size_t width = Pack::size();
    static_assert(nodes % width == 0);

private:
    friend Base;
    static bool predictSurface(Base &run, stellar::State const &s, stellar::State &out,
        int cell, double dt, double hi, stellar::V &miss, stellar::Impulse &boundary,
        stellar::Impulse &torque) {
        return stellar::surface_simd::predict<Pack>(run, s, out, cell, dt, hi, miss, boundary, torque);
    }

    static void capacity(Base const &run, stellar::State const &s, stellar::State const &out,
        stellar::Surface &q) {
        stellar::surface_simd::capacity<Pack>(run, s, out, q);
    }

    static void transfer(Base &run, stellar::State const &s, stellar::State const &out,
        int base, stellar::V const &factor, std::array<stellar::U, nodes> &change) {
        stellar::surface_simd::transfer<Pack>(run, s, out, base, factor, change);
    }

    // Patches have already been compacted by the vacuum classifier. Keep
    // open boundary elements on the scalar path, including their escape
    // ledgers. Never fill lanes with a dry state or a duplicate element.
    static void batches(Base &run, auto const &packed, auto const &boundary) {
        std::size_t first = 0;
        while (first < run.patches.size()) {
            if (!run.patches[first].packed) {
                boundary(run.patches[first++]);
                continue;
            }
            auto end = first + 1;
            while (end < run.patches.size() && run.patches[end].packed)
                ++end;
            for (; first + width <= end; first += width)
                packed.template operator()<Pack>(first);
            for (; first < end; ++first)
                packed.template operator()<std::experimental::fixed_size_simd<double, 1>>(first);
        }
    }

    static void predict(Base &run, stellar::State const &s, stellar::State &out, double dt,
        stellar::TransportBudget &sum, stellar::HeatExchange &heat) {
        auto const packed = [&]<typename P>(std::size_t first) {
            if (run.hllc)
                detail::predictGravityPack<P, RiemannSolver::hllc>(run, s, out, first, dt, sum);
            else
                detail::predictGravityPack<P, RiemannSolver::llf>(run, s, out, first, dt, sum);
            if constexpr (P::size() > 1)
                run.stats.simdElements += P::size();
            for (std::size_t lane = 0; lane < P::size(); ++lane)
                run.finishPredictor(out, run.patches[first + lane].base, heat);
        };
        // Scalar predictors were evaluated during classification.
        batches(run, packed, [](stellar::Patch const &) {});
    }

    template <typename P>
    struct Transfer {
        double dt;
        long long &active;
        stellar::Patch const *patch;
        std::array<P, nodes> phi;
#ifdef ASTROTIGER_STELLAR_LIMITER_AUDIT
        Base const *owner = nullptr;
        void audit(int edge, int i, int step, int j, P &theta) const {
            if (owner->densityAudit)
                for (std::size_t lane = 0; lane < P::size(); ++lane)
                    if (theta[lane] < 1)
                        theta[lane] =
                            owner->densityAudit(patch[lane], edge, i, step, j, dt, theta[lane]);
        }
#endif
        P mass(int edge) const {
            return P([&](auto lane) { return patch[lane].anti[edge][stellar::rho]; });
        }
        Gas<P> operator()(int edge) const {
            Gas<P> f;
            for (int k = 0; k < fields; ++k)
                f[k] = P([&](auto lane) { return patch[lane].anti[edge][k]; });
            return f;
        }
        Gas<P> scatter(Gas<P> flux, int j) const {
            flux[stellar::E] -= phi[j] * flux[stellar::rho];
            return flux;
        }
    };

    static void correct(Base &run, stellar::State const &s, stellar::State &out, double dt,
        stellar::TransportBudget &sum) {
        auto const packed = [&]<typename P>(std::size_t first) {
            auto const base = [&](auto lane) { return run.patches[first + lane].base; };
            auto const load = [&](stellar::Gas const &gas, int j) {
                Gas<P> u;
                for (int f = 0; f < fields; ++f)
                    u[f] = P([&](auto lane) { return gas[base(lane) + j][f]; });
                return u;
            };
            // With stored differences the sensor needs only the input density.
            std::array<P, nodes> density;
            Element<P> low, delta{};
            Transfer<P> transfer{dt, run.stats.active, &run.patches[first], {}};
#ifdef ASTROTIGER_STELLAR_LIMITER_AUDIT
            transfer.owner = &run;
#endif
            for (int j = 0; j < nodes; ++j) {
                density[j] = P([&](auto lane) { return s.u[base(lane) + j][stellar::rho]; });
                low[j] = load(out.u, j);
                transfer.phi[j] = P([&](auto lane) { return s.phi[base(lane) + j]; });
            }
            auto const bounds = [&](int j, P const &density) {
                P lo = density, hi = density;
                for (int a = 0; a < 3; ++a) {
                    int const step = stellar::stride[a];
                    for (int sign : {-1, 1}) {
                        int const offset = j / step % 4 == (sign > 0 ? 3 : 0) ?
                            sign * (nodes * run.m.step[a] - 3 * step) :
                            sign * step;
                        P const neighbor(
                            [&](auto lane) { return run.predicted[base(lane) + j + offset]; });
                        lo = detail::sx::min(lo, neighbor);
                        hi = detail::sx::max(hi, neighbor);
                    }
                }
                return std::pair{lo, hi};
            };
            auto const input = [&](int i) {
                Gas<P> q;
                q[stellar::rho] = density[i];
                return q;
            };
            Statistics trial;
            P const factor = Correction::apply<true>(
                input, [&](int i) -> auto const & { return low[i]; }, bounds, run.invWidth, delta,
                trial, 0., transfer);
            run.stats.limited += trial.limited;
            run.stats.cuts += trial.rescales;
            // Retain scalar reduction order for the first-moment constraint.
            if (run.gravityTransport())
                for (std::size_t lane = 0; lane < P::size(); ++lane)
                    for (int j = 0; j < nodes; ++j) {
                        auto const &geo = run.m.geo[base(lane) + j];
                        for (int d = 0; d < 3; ++d)
                            sum.dg[d] -=
                                factor[lane] * geo.w * geo.x[d] * delta[j][stellar::rho][lane];
                    }
            for (int j = 0; j < nodes; ++j) {
                auto const u = low[j] + factor * delta[j];
                for (std::size_t lane = 0; lane < P::size(); ++lane)
                    for (int f = 0; f < fields; ++f)
                        out.u[base(lane) + j][f] = u[f][lane];
            }
        };
        batches(run, packed, [&](auto const &p) { run.correct(s, out, p, dt, sum); });
    }

    // After the global field solve we can run across consecutive nodes,
    // including the surface. The thermal budget is still per element.
    static void work(stellar::State const &s, stellar::State &out, int base, auto const &apply) {
        for (int j = 0; j < nodes; j += width) {
            int const i = base + j;
            Pack const dr(
                [&](auto k) { return out.u[i + k][stellar::rho] - s.u[i + k][stellar::rho]; });
            Pack const dp = Pack(&out.phi[i], detail::sx::element_aligned) -
                Pack(&s.phi[i], detail::sx::element_aligned);
            Pack const c = -0.5 * dr * dp;
            for (std::size_t k = 0; k < width; ++k)
                apply(j + k, c[k]);
        }
    }

    static void mixFields(stellar::State const &a, stellar::State const &b, double t,
        stellar::State &out, int base, auto const &apply) {
        for (int j = 0; j < nodes; j += width) {
            int const i = base + j;
            // Capture each input before storing the possibly aliased result.
            auto const mix = [&](auto const &field) {
                Pack const x([&](auto k) { return field(a, i + k); });
                Pack const dx = Pack([&](auto k) { return field(b, i + k); }) - x;
                Pack const y = x + t * dx;
                for (std::size_t k = 0; k < width; ++k)
                    field(out, i + k) = y[k];
                return dx;
            };
            Pack dr;
            for (int f = 0; f < fields; ++f) {
                Pack const du = mix([&](auto &q, int l) -> auto & { return q.u[l][f]; });
                if (f == stellar::rho)
                    dr = du;
            }
            Pack const dp = mix([](auto &q, int l) -> auto & { return q.phi[l]; });
            for (int d = 0; d < 3; ++d)
                mix([&](auto &q, int l) -> auto & { return q.g[l][d]; });
            Pack const c = 0.5 * t * (1 - t) * dr * dp;
            for (std::size_t k = 0; k < width; ++k)
                apply(j + k, c[k]);
        }
    }
};

}    // namespace nodal
