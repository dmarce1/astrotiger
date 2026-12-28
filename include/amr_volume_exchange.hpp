// Shared native Cartesian gas conversion and implicit radiation exchange.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstring>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include "euler_state.hpp"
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

template <class U>
void exchange(U& u, Gas& g, Setup const& p, Opacities opacity, double dt, double ratio) {
    std::array<double, 4> gas{g[0], g[1], g[2], g[4]};
    if constexpr (std::is_same_v<U, M1>) {
        std::array<double, 4> v{u[1], u[2], u[3], u[0]};
        solveImplicitRadiation(v, gas, g[3], p.mu, opacity, p.gamma, dt, &g[5], ratio);
        u = {v[3], v[0], v[1], v[2]};
    } else if constexpr (std::is_same_v<U, M2>) {
        radiation::solveImplicitM2(u, gas, g[3], p.mu, opacity, p.gamma, dt, &g[5], ratio, !p.radial);
    } else if constexpr (std::is_same_v<U, M4>) {
        radiation::solveImplicitM4(u, gas, g[3], p.mu, opacity, p.gamma, dt, &g[5], ratio, !p.radial);
    } else {
        radiation::solveImplicitM3(u, gas, g[3], p.mu, opacity, p.gamma, dt, &g[5], ratio, !p.radial);
    }
    std::copy_n(gas.begin(), 3, g.begin());
    g[4] = gas[3];
}

namespace adaptive_m1 {

// No gas fluxes in Material::exchange. Keep both material buffers local
// and co-locate each gas solve with the transported radiation state.
template <class U>
class MovingGas {
    struct Entry {
        U input;
        Gas const* prior = nullptr;
        U const* solved;
        Gas const* result;
    };
    std::vector<Entry> columns_;
    std::vector<std::size_t> offset_;
    std::vector<Gas> state_, trial_;

    static bool same(auto const& a, auto const& b) {
        return std::memcmp(a.data(), b.data(), sizeof(double) * a.size()) == 0;
    }

public:
    Setup const setup;

    explicit MovingGas(Setup&& base, auto const& mesh, auto const& local)
      : columns_(3 * base.width)
      , offset_(mesh.size())
      , setup(std::move(base)) {
        std::size_t count = 0;
        for (int p = 0; p < int(mesh.size()); ++p) {
            offset_[p] = count;
            if (local(p)) count += mesh[p].box.volume();
        }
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

    bool initialize(int p, std::size_t i, Gas const& g) {
        trial_[offset_[p] + i] = g;
        return physical(g);
    }

    void begin() {
        for (auto& entry : columns_) entry.prior = nullptr;
    }

    // The native uniform update reuses equal transverse solves. Here a
    // cache hit requires the same level, x and exact inputs in this trial.
    // The first solved cell remains in the trial buffers until the vote.
    void apply(int p, std::size_t i, int key, U& u, double dt, double ratio) {
        auto& entry = columns_[key];
        auto const& prior = at(p, i);
        auto& g = trial_[offset_[p] + i];
        if (entry.prior && same(*entry.prior, prior) && same(entry.input, u)) {
            g = *entry.result;
            u = *entry.solved;
            return;
        }
        entry.input = u;
        g = prior;
        exchange(u, g, setup, setup.opacity(g[3]), dt, ratio);
        if (!physical(g)) throw std::domain_error("Invalid gas after Cartesian radiation exchange");
        entry.prior = &prior;
        entry.result = &g;
        entry.solved = &u;
    }

    void commit() { state_.swap(trial_); }
};

}    // namespace adaptive_m1
}    // namespace problems::volume
