// Local FV1 physics shared by the owner-local M1, M2 and M3 shell updates.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <string_view>
#include <type_traits>

#include "amr_volume_exchange.hpp"
#include "util.hpp"
#include "volume_radiation.hpp"
#include "volume_radiation_setup.hpp"

namespace problems::volume::shell {

template <class U>
class Physics {
    static_assert(std::is_same_v<U, M1> || std::is_same_v<U, M2> || std::is_same_v<U, M3>);
    static constexpr int rank = std::is_same_v<U, M1> ? 1 : std::is_same_v<U, M2> ? 2 : 3;

    // The job has already checked the base width and the single 2:1 level.
    // Each Setup owns only 1D profiles. The normalized Gaussian is integrated
    // on the leaf's own lattice, including when the source is subcell.
    std::array<Setup, 2> levels_;
    double ratio_;
    bool vacuum_;

public:
    Physics(std::string_view key, int width, double ratio)
      : levels_{Setup(key, rank, width), Setup(key, rank, 2 * width)}
      , ratio_(ratio)
      , vacuum_(levels_[0].boundary(0, 1) == Boundary::vacuum) {
        if (key != "dusty_shell" && key != "radiating_blast")
            throw std::invalid_argument("Expected a Cartesian dusty shell or radiating blast");
    }

    Setup const& setup(int level) const { return levels_[level]; }

    // Index is global on this level. The blast already includes its single
    // thermal deposit in s.heat. Only dust returns continuing luminosity
    // (Skinner & Ostriker 2013, section 4.3.6, equation 98).
    double initial(Index const& x, int level, U& u, Gas& g) const {
        auto const s = setup(level).initial(x[0], x[1], x[2]);
        std::copy_n(s.radiation.begin(), u.size(), u.begin());
        g = fluid(s);
        return s.source;
    }

    double speed(Gas const& g) const {
        double const v = std::max({std::abs(g[0]), std::abs(g[1]), std::abs(g[2])}) / g[3];
        return v + std::sqrt(setup(0).gamma * g.getPressure() / g[3]);
    }

    // Both faces return outward flux. Subtract dt * face area * flux for
    // signed inward budgets. The light-speed ratio in R*E cancels 1/R
    // from radiation transport. f is the positive-axis physical flux.
    U radiationFace(U const& u, U const& f, int axis, int sign) const {
        if (!vacuum_ && sign * u[axis + 1] >= 0) {
            U result{};
            add(result, sign, f);
            return result;
        }
        U packet = u;
        add(packet, sign, f);
        if (!vacuum_) {
            // Reject incoming blast radiation by reflecting the entire
            // packet, including off-diagonal second and third moments.
            auto const reverse = mirror(packet, axis);
            add(packet, -1, reverse);
        }
        for (double& v : packet) v *= .5;
        return packet;
    }

    Gas gasFace(Gas const& g, int axis, int sign) const {
        Gas ghost = g;
        if (vacuum_ && sign * g[axis] < 0) ghost[axis] *= -1;
        if (sign > 0) return solveRiemannProblem(g, ghost, axis);
        auto f = solveRiemannProblem(ghost, g, axis);
        for (double& v : f) v = -v;
        return f;
    }

    GrayStage stage(double dt) const {
        return {setup(0).mu, setup(0).gamma, dt, ratio_};
    }

    // Apply to the transported trial state only. Return density increments
    // in code units for {R * injected radiation, floor mass, floor energy}.
    std::array<double, 3> apply(U& u, Gas& g, double source, double time, GrayStage const& step) const {
        auto const& p = setup(0);
        double const deposited = source * std::clamp(p.sourceEnd - time, 0., step.dt);
        isotropic(u, deposited / ratio_);
        double mass = 0, energy = 0;
        if (p.rhoFloor > 0) {
            if (!(g[3] > 0)) throw std::runtime_error("Nonpositive shell gas density");
            if (g[3] < p.rhoFloor) {
                mass = p.rhoFloor - g[3];
                g[3] = p.rhoFloor;
            }
            double const minimum = p.heatFloor + .5 * (sqr(g[0]) + sqr(g[1]) + sqr(g[2])) / g[3];
            if (g[4] < minimum) {
                energy = minimum - g[4];
                g[4] = minimum;
                g[5] = Gas::entropyTracer(p.heatFloor);
            }
        }
        // Opacity depends on the post-transport, floored density. The
        // material law and units are common to both levels.
        exchange(u, g, p, p.opacity(g[3]), step);
        return {deposited, mass, energy};
    }
};

}    // namespace problems::volume::shell
