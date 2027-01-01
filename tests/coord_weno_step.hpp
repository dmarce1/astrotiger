// Shared synchronized CPU finite-volume checks for fixed and changing forests.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <vector>

#include "coord/weno.hpp"
#include "coord_modal_common.hpp"

namespace check_weno {

using check_modal::require;
using coord::forest::Index;

struct Norm {
    long double volume = 0, l1 = 0, l2 = 0;
    void add(double dv, double e) {
        volume += dv;
        l1 += dv * std::abs(e);
        l2 += dv * e * e;
    }
    double one() const { return l1 / volume; }
    double two() const { return std::sqrt(l2 / volume); }
};

struct Errors {
    Norm global, seam;
    void report(Errors const &previous, double threshold) const {
        std::cout << " L1=" << global.one() << " L2=" << global.two()
                  << " seamL1=" << seam.one() << " seamL2=" << seam.two() << std::endl;
        if (!previous.global.volume) return;
        std::array const rates{std::log2(previous.global.one() / global.one()),
            std::log2(previous.global.two() / global.two()),
            std::log2(previous.seam.one() / seam.one()), std::log2(previous.seam.two() / seam.two())};
        std::cout << "  rates";
        for (double p : rates) std::cout << ' ' << p;
        std::cout << std::endl;
        for (double p : rates) require(p > threshold, "mapped convergence");
    }
};

template <class Op>
struct Ledger {
    std::array<long double, Op::fields> outward{};
    double theta = 1;
    int steps = 0, limited = 0, seamLimited = 0;
};

// Only the weak constant test contributes to the mean update. All modes are
// regenerated at each stage. No borrowed data or scratch survives this interval.
template <class Op, class Accepted = coord::modal::NoAudit, class Audit = coord::modal::NoAudit>
void advance(Op const &op, typename Op::Field &u, std::vector<bool> const &seam,
    double t, double end, auto const &exact, Ledger<Op> &ledger, Accepted const &accepted = {},
    Audit const &audit = {}) {
    using RK = Rk3Stage3<double>;
    auto &[outward, theta, steps, limited, seamLimited] = ledger;
    typename Op::Field stage(op.size());
    typename Op::Modal::Field modes(op.size()), weak;
    auto const boundary = [&](auto, auto const &p, double time, auto const &) {
        return exact(p.x, time);
    };
    while (t < end) {
        double dt = end - t;
        for (int s = 0; s < RK::stageCount(); ++s) {
            auto const &v = s ? stage : u;
            for (Index i = 0; i < op.size(); ++i) {
                double const a = op.reconstruct(i, v, modes[i]);
                require(a >= 0, "inadmissible stage");
                theta = std::min(theta, a);
                limited += a < 1;
                seamLimited += a < 1 && seam[i];
            }
            auto const balance = op.transport().residual(modes, weak, t + RK::c(s) * dt, boundary,
                coord::modal::NoSource{}, [&](auto const &m, auto const &, auto const &flux) {
                    audit(s, m, flux);
                });
            double const rate = balance.rate / (2 * Op::order - 1);
            if (!s) dt = std::min(dt, 0.35 / rate);
            require(dt * rate <= 0.65 && t + dt > t, "FV CFL");
            for (int f = 0; f < Op::fields; ++f)
                outward[f] += RK::b(s) * dt * balance.boundary[f];
            double const alpha = !s ? 1 : s == 1 ? 0.25 : RK::b(2);
            for (Index i = 0; i < op.size(); ++i) {
                double const ratio = dt / op.cell(i).volume();
                for (int f = 0; f < Op::fields; ++f) {
                    double const base = u[i][f];
                    stage[i][f] = base + alpha * (v[i][f] - base + ratio * weak[i][0][f]);
                }
            }
        }
        double const next = dt == end - t ? end : t + dt;
        stage.swap(u);
        accepted(t, next);
        t = next;
        require(++steps < 1000, "step limit");
    }
}

}    // namespace check_weno
