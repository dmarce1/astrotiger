// Marcello, Shiber et al. (2021), section 4.2.1, equations (55)-(61).
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <optional>
#include <span>
#include <stdexcept>
#include <vector>

namespace binary_components {

using Vec = std::array<double, 3>;
enum class Component : unsigned char { neither, accretor, donor };

inline Component majority(double donorFraction) {
    return donorFraction < 0.5 ? Component::accretor :
        donorFraction > 0.5    ? Component::donor :
                                 Component::neither;
}

// Upwind the passive donor fraction with the accepted mass fluxes.
// Subtracting X_old times continuity from the partial mass update
// leaves only incoming fluxes times (X_upstream - X_old). The outer
// boundary never admits inflow.
// The caller supplies the density at a given fraction of the step remaining.
inline void advectOrigin(auto const &mesh, std::span<Vec const> transport,
    std::vector<double> &donorFraction, std::vector<double> &scratch, auto &&density) {
    int const n = mesh.n;
    double remaining = 1, step = 1;
    while (remaining > 0) {
        bool admissible = true;
        mesh.each([&](std::size_t p, int i, int j, int k) {
            double const x = donorFraction[p];
            double delta = 0;
            auto const incoming = [&](int index, int axis, int stride) {
                if (index > 0 && transport[p - stride][axis] > 0)
                    delta += transport[p - stride][axis] * (donorFraction[p - stride] - x);
                if (index + 1 < n && transport[p][axis] < 0)
                    delta -= transport[p][axis] * (donorFraction[p + stride] - x);
            };
            incoming(i, 0, n * n);
            incoming(j, 1, n);
            incoming(k, 2, 1);
            double const rho = density(p, remaining - step);
            double const fraction = x + step * delta / rho;
            constexpr double tolerance = 32 * std::numeric_limits<double>::epsilon();
            if (fraction < -tolerance || fraction > 1 + tolerance)
                admissible = false;
            scratch[p] = std::clamp(fraction, 0., 1.);
        });
        // A cell can lose more than its old mass and refill within
        // one step. Subcycle only the tracer on the same fluxes.
        if (!admissible) {
            step *= 0.5;
            if (remaining - step == remaining)
                throw std::runtime_error("Binary origin transport stalled");
            continue;
        }
        donorFraction.swap(scratch);
        remaining -= step;
        step = remaining;
    }
}

// Use cell-integrated mass and inertial momentum. A coarse cell and a
// fine cell need not have the same volume.
struct Moments {
    double mass = 0;
    Vec first{}, momentum{};

    void add(double m, Vec const &x, Vec const &p) {
        mass += m;
        for (int d = 0; d < 3; ++d) {
            first[d] += m * x[d];
            momentum[d] += p[d];
        }
    }
};

using Pair = std::array<Moments, 2>;

inline Vec displacement(Vec const &a, Vec const &b) {
    return {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
}

inline double dot(Vec const &a, Vec const &b) {
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

inline double crossZ(Vec const &a, Vec const &b) {
    return a[0] * b[1] - a[1] * b[0];
}

struct Orbit {
    std::array<Vec, 2> center{}, velocity{};
    double separation = 0, omega = 0;

    explicit Orbit(Pair const &stars) {
        for (int s = 0; s < 2; ++s) {
            if (!(stars[s].mass > 0))
                return;
            double const inv = 1 / stars[s].mass;
            for (int d = 0; d < 3; ++d) {
                center[s][d] = inv * stars[s].first[d];
                velocity[s][d] = inv * stars[s].momentum[d];
            }
        }
        Vec const r = displacement(center[1], center[0]);
        double const a2 = dot(r, r);
        if (a2 > 0) {
            separation = std::sqrt(a2);
            omega = crossZ(r, displacement(velocity[1], velocity[0])) / a2;
        }
    }
};

// The rotation axis passes through the grid barycenter. Stellar radii
// are measured from the individual centers in the same coordinates.
class Partition {
    std::array<Vec, 2> center_{};
    Vec axis_{};
    double omega2_ = 0;
    std::array<double, 2> core2_{};

public:
    Partition() = default;

    Partition(Orbit const &orbit, Pair const &stars, Vec const &axis)
      : center_(orbit.center)
      , axis_(axis)
      , omega2_(orbit.omega * orbit.omega) {
        if (!orbit.separation)
            return;
        // One quarter of the volume-equivalent lobe radius (Eggleton 1983).
        double q = std::cbrt(stars[0].mass / stars[1].mass);
        for (double &r2 : core2_) {
            double const radius =
                (0.25 * 0.49 * orbit.separation) * q * q / (0.6 * q * q + std::log1p(q));
            r2 = radius * radius;
            q = 1 / q;
        }
    }

    Component operator()(Vec const &x, Vec g) const {
        if (!core2_[0])
            return Component::neither;
        Vec const a = displacement(x, center_[0]), b = displacement(x, center_[1]);
        double const ra2 = dot(a, a), rb2 = dot(b, b);
        if (ra2 < core2_[0])
            return Component::accretor;
        if (rb2 < core2_[1])
            return Component::donor;
        g[0] += omega2_ * (x[0] - axis_[0]);
        g[1] += omega2_ * (x[1] - axis_[1]);
        double const pa = dot(g, a), pb = dot(g, b);
        if (pa >= 0)
            return pb < 0 ? Component::donor : Component::neither;
        if (pb >= 0)
            return Component::accretor;
        // Both inward. Compare the normalized projections, resolving a
        // negative tie in favor of the donor as in OctoTiger.
        return pa / std::sqrt(ra2) < pb / std::sqrt(rb2) ? Component::accretor : Component::donor;
    }
};

struct Identification {
    Pair stars;
    Orbit orbit;
    Partition partition;
    std::array<double, 2> angular{};
    double outsideMass = 0, outsideAngular = 0;
};

// Pass one is the caller's majority-tracer reduction. Revisit the same
// cells with (position, gravity, mass, inertial momentum) on each pass.
// Retain the partition that actually produced the final sums, so callers
// can recover cell labels without storing a label array or doing pass six.
inline std::optional<Identification> identify(Pair const &seed, Vec const &axis, auto &&each) {
    Identification result{seed, Orbit(seed), {}};
    if (!result.orbit.separation)
        return std::nullopt;
    for (int pass = 2; pass <= 5; ++pass) {
        result.partition = Partition(result.orbit, result.stars, axis);
        result.stars = {};
        each([&](Vec const &x, Vec const &g, double m, Vec const &p) {
            Component const owner = result.partition(x, g);
            if (owner == Component::neither) {
                if (pass == 5) {
                    result.outsideMass += m;
                    result.outsideAngular += crossZ(x, p);
                }
                return;
            }
            int const s = owner == Component::donor;
            result.stars[s].add(m, x, p);
            if (pass == 5)
                result.angular[s] += crossZ(x, p);
        });
        result.orbit = Orbit(result.stars);
        if (!result.orbit.separation)
            return std::nullopt;
    }
    return result;
}

}    // namespace binary_components
