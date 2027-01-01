// Shared native Cartesian gas conversion and implicit radiation exchange.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstring>
#include <optional>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include "amr_fv_shocks.hpp"
#include "euler_state.hpp"
#include "gray_exchange_step.hpp"
#include "m2_transport.hpp"
#include "m3_transport.hpp"
#include "m4_transport.hpp"
#include "radiation.hpp"
#include "volume_radiation.hpp"

namespace problems::volume {

using Gas = EulerState<double, 3, RiemannSolver::hllc>;

inline Gas fluid(State const& s) {
    Gas gas;
    gas[3] = s.rho;
    gas[4] = s.heat;
    for (int d = 0; d < 3; ++d) {
        gas[d] = s.rho * s.velocity[d];
        gas[4] += .5 * gas[d] * s.velocity[d];
    }
    gas[5] = Gas::entropyTracer(s.heat);
    return gas;
}

using radiation::detail::GrayStage;

template <class U>
using ExchangeStep = std::conditional_t<std::is_same_v<U, M1>, radiation::detail::M1Step,
    radiation::detail::MomentStep>;

template <class U>
void exchange(U& u, Gas& g, Setup const& p, ExchangeStep<U> const& step) {
    std::array<double, 4> gas{g[0], g[1], g[2], g[4]};
    if constexpr (std::is_same_v<U, M1>) {
        std::array<double, 4> v{u[1], u[2], u[3], u[0]};
        step.solve(v, gas, &g[5]);
        u = {v[3], v[0], v[1], v[2]};
    } else {
        step.solve(u, gas, &g[5], !p.radial);
    }
    std::copy_n(gas.begin(), 3, g.begin());
    g[4] = gas[3];
}

template <class U>
void exchange(U& u, Gas& g, Setup const& p, Opacities opacity, GrayStage const& stage) {
    exchange(u, g, p, ExchangeStep<U>(g[3], opacity, stage));
}

namespace adaptive_m1 {

// Each owner co-locates gas and radiation. Only Material::hydro
// exchanges gas across faces, in the same packets as the moments.
template <class U>
class MovingGas {
    struct Entry {
        U input;
        Gas inputGas;
        U const* solved;
        Gas const* result = nullptr;
    };
    std::vector<Entry> columns_;
    std::vector<std::size_t> offset_;
    std::vector<Gas> state_, trial_, ghosts_;
    amr::PatchShocks<3> shocks_;

    std::size_t key(int p, int i, bool owned) const {
        return offset_[p] + i + (owned ? 0 : state_.size());
    }

    static bool same(auto const& a, auto const& b) {
        return std::memcmp(a.data(), b.data(), sizeof(double) * a.size()) == 0;
    }

public:
    Setup const setup;

    explicit MovingGas(Setup&& base, auto const& mesh, auto const& local, auto const& imports)
      : columns_(3 * base.width)
      , offset_(mesh.size())
      , setup(std::move(base)) {
        std::size_t count = 0, remote = 0;
        for (int p = 0; p < int(mesh.size()); ++p) {
            offset_[p] = local(p) ? count : remote;
            if (local(p)) count += mesh[p].box.volume();
            else if (setup.material == Material::hydro) remote += imports(p);
        }
        ghosts_.resize(remote);
        state_.resize(count);
        trial_.resize(count);
    }

    static bool physical(Gas const& g) {
        // This fixed-density problem has constant opacities. Require
        // positive thermal energy, a valid entropy tracer and |v| < c.
        return g[3] == 1 && g[5] > 0 && std::isfinite(g[5]) && std::isfinite(g[4]) &&
            g.energyResidual(1.) > 0 && g[0] * g[0] + g[1] * g[1] + g[2] * g[2] < 1;
    }

    Gas const& at(int p, std::size_t i) const { return state_[offset_[p] + i]; }

    bool valid(Gas const& g) const {
        if (setup.material != Material::hydro) return physical(g);
        return g[3] > 0 && g[5] > 0 && std::ranges::all_of(g, [](double x) { return std::isfinite(x); }) &&
            g.energyResidual(1 / g[3]) > 0 && g.getPressure() > 0;
    }

    // Join the existing trial vote for CFL and halo selection. Do
    // not publish either decision until all owners accept the step.
    double speed(bool& transverse) const {
        double result = 0;
        for (auto const& g : trial_) {
            transverse |= g[1] != 0 || g[2] != 0 || std::signbit(g[1]) || std::signbit(g[2]);
            double const v = std::max({std::abs(g[0]), std::abs(g[1]), std::abs(g[2])}) / g[3];
            result = std::max(result, v + std::sqrt(setup.gamma * g.getPressure() / g[3]));
        }
        return result;
    }

    void halo(int p, int i, bool owned, bool compact, auto const& transfer) {
        auto& g = (owned ? state_ : ghosts_)[offset_[p] + i];
        if (!compact) {
            for (auto& v : g) transfer(v);
        } else {
            if (!owned) g[1] = g[2] = 0;
            for (int f : {0, 3, 4, 5}) transfer(g[f]);
        }
    }

    void detectInterior(auto const &layout, amr::distributed::Partition<3> const *part) {
        shocks_.interiors(state_.size() + ghosts_.size(), layout, part,
            [&](amr::Cell c) { return key(c.patch, c.index, true); },
            [&](amr::Cell c) -> Gas const & { return at(c.patch, c.index); });
    }

    void detectInterfaces(auto const &faces, amr::distributed::Partition<3> *part, bool veto) {
        auto const owns = [&](int p) { return !part || part->owns(p); };
        // Equal gas means skip the entire face solve below. No need to
        // send flags for those faces, including replicated planar layers.
        shocks_.interfaces(faces, part, [&](amr::Cell c) { return key(c.patch, c.index, owns(c.patch)); },
            [&](amr::Cell c) -> Gas const & {
                return (owns(c.patch) ? state_ : ghosts_)[offset_[c.patch] + c.index];
            }, veto, true);
    }

    bool validGhosts() const {
        return std::ranges::all_of(ghosts_, [&](auto const& g) { return valid(g); });
    }

    // Both owners use the same oriented Riemann problem. Subtracting
    // each side's own flux cancels over its closed surface, and leaves
    // a constant state unchanged even at a split face.
    double face(int p, int i, int q, int j, int axis, double left, double right, double spacing) {
        auto const& a = (left ? state_ : ghosts_)[offset_[p] + i];
        auto const& b = (right ? state_ : ghosts_)[offset_[q] + j];
        if (a != b) {
            auto const flux = solveRiemannProblem(a, b, axis,
                shocks_.face(key(p, i, left != 0), key(q, j, right != 0), axis));
            if (left) {
                auto const f = a.flux(axis);
                auto& u = trial_[offset_[p] + i];
                for (int k = 0; k < Gas::kFields; ++k) u[k] -= left * (flux[k] - f[k]);
            }
            if (right) {
                auto const f = b.flux(axis);
                auto& u = trial_[offset_[q] + j];
                for (int k = 0; k < Gas::kFields; ++k) u[k] += right * (flux[k] - f[k]);
            }
        }
        return spacing * std::min(setup.opacity(a[3]).chi, setup.opacity(b[3]).chi);
    }

    void boundary(int p, std::size_t i, double signedStep, auto const& flux) {
        auto const local = at(p, i).flux(0);
        auto& next = trial_[offset_[p] + i];
        for (int k = 0; k < Gas::kFields; ++k) next[k] -= signedStep * (flux[k] - local[k]);
    }

    bool initialize(int p, std::size_t i, Gas const& g) {
        trial_[offset_[p] + i] = g;
        return valid(g);
    }

    void begin() {
        if (setup.material == Material::hydro) trial_ = state_;
        for (auto& entry : columns_) entry.result = nullptr;
    }

    // The native uniform update reuses equal transverse solves. Here a
    // cache hit requires the same level, x and exact inputs in this trial.
    // The first solved cell remains in the trial buffers until the vote.
    void apply(int p, std::size_t i, int key, U& u, GrayStage const& stage,
        std::optional<ExchangeStep<U>> const& fixed) {
        auto& entry = columns_[key];
        auto& g = trial_[offset_[p] + i];
        if (setup.material != Material::hydro) g = at(p, i);
        if (entry.result && same(entry.inputGas, g) && same(entry.input, u)) {
            g = *entry.result;
            u = *entry.solved;
            return;
        }
        entry.input = u;
        if (!valid(g)) throw std::domain_error("Invalid transported gas");
        entry.inputGas = g;
        if (fixed) exchange(u, g, setup, *fixed);
        else exchange(u, g, setup, setup.opacity(g[3]), stage);
        if (!valid(g)) throw std::domain_error("Invalid gas after Cartesian radiation exchange");
        entry.result = &g;
        entry.solved = &u;
    }

    void commit() { state_.swap(trial_); }
};

}    // namespace adaptive_m1
}    // namespace problems::volume
