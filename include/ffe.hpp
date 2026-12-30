// Flat-space force-free electrodynamics. Orthonormal components, c = 1,
// fields divided by sqrt(4 pi) as in grmhd.hpp.
#pragma once

#include <cassert>
#include <cmath>
#include <cstddef>
#include <functional>
#include <span>
#include <stdexcept>

namespace ffe {

struct Vector {
    double x{}, y{}, z{};

    constexpr Vector operator+(Vector b) const {
        return {x + b.x, y + b.y, z + b.z};
    }

    constexpr Vector operator-(Vector b) const {
        return {x - b.x, y - b.y, z - b.z};
    }

    friend constexpr Vector operator*(double a, Vector v) {
        return {a * v.x, a * v.y, a * v.z};
    }
};

constexpr double dot(Vector a, Vector b) {
    return a.x * b.x + a.y * b.y + a.z * b.z;
}

constexpr Vector cross(Vector a, Vector b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}

struct Fields {
    Vector e, b;
};

constexpr double energy(Fields f) {
    return 0.5 * (dot(f.e, f.e) + dot(f.b, f.b));
}

namespace detail {

    inline Vector forceFreeCurrent(
        Fields f, double q, Vector curlE, Vector curlH, auto electric) {
        double b2 = dot(f.b, f.b);
        if (b2 < 0x1p-512 || b2 > 0x1p512) [[unlikely]] {
            if (b2 == 0) {
                return {};
            }
            // With comparable fields and gradients the numerator is cubic.
            // Outside |B| in [2^-256, 2^256], normalize just the fields.
            // Both numerator and denominator then acquire the same factor.
            double const scale = std::scalbn(1., -(std::ilogb(b2) / 2));
            f = {scale * f.e, scale * f.b};
            b2 = dot(f.b, f.b);
        }
        double const parallel = dot(f.b, curlH) - dot(f.e, curlE);
        return (1 / b2) * (q * cross(electric(f), f.b) + parallel * f.b);
    }

}    // namespace detail

// q = div E. The parallel term cancels d(E.B)/dt and is needed even at q=0.
// No force-free closure exists at a magnetic null. Use a zero current there
// and remove any electric field in the stage repair.
inline Vector current(Fields f, double q, Vector curlE, Vector curlB) {
    return detail::forceFreeCurrent(f, q, curlE, curlB, [](Fields const &u) { return u.e; });
}

struct Corrections {
    double parallel{}, dominance{}, nullField{};
    std::size_t caps{}, nulls{};

    double removed() const {
        return parallel + dominance + nullField;
    }
};

// Leave a small strictly magnetic margin. Weight includes the cell volume
// and the attenuation of this stage in the remaining SSPRK convex blends.
inline constexpr double maxDrift2 = 1 - 1.e-10;

template <bool Track>
inline void constrain(Vector &e, Vector b, Corrections &loss, double weight) {
    double const b2 = dot(b, b);
    assert(std::isfinite(b2) && std::isfinite(dot(e, e)));
    if (b2 == 0) {
        if constexpr (Track) {
            ++loss.nulls;
            loss.nullField += 0.5 * weight * dot(e, e);
        }
        e = {};
        return;
    }
    double const eb = dot(e, b);
    double const a = eb / b2;
    e = e - a * b;
    if constexpr (Track) {
        loss.parallel += 0.5 * weight * a * eb;
    }
    double const e2 = dot(e, e);
    double const limit = maxDrift2 * b2;
    if (e2 > limit) {
        if constexpr (Track) {
            ++loss.caps;
            loss.dominance += 0.5 * weight * (e2 - limit);
        }
        e = std::sqrt(limit / e2) * e;
    }
}

namespace detail {

    // SSPRK(3,3). Stage 2 overwrites its input after the neighbors have read it.
    // Stage 3 writes directly to the old state. Only one full scratch grid.
    template <int Stage>
    inline Fields advance(Fields old, Fields u, Vector de, Vector db, double dt) {
        constexpr double w = Stage == 1 ? 1 : (Stage == 2 ? 0.25 : 2. / 3);
        return {(1 - w) * old.e + w * (u.e + dt * de), (1 - w) * old.b + w * (u.b + dt * db)};
    }

    template <int Stage>
    inline constexpr double lossWeight = Stage == 1 ? 1. / 6 : (Stage == 2 ? 2. / 3 : 1.);

}    // namespace detail

// Periodic Cartesian line with unit transverse area. Supply distinct state
// and work arrays of equal length. Initial data must be admissible, Bx constant.
template <bool Track = false>
inline Corrections periodicStep(
    std::span<Fields> state, std::span<Fields> work, double dx, double dt) {
    std::less<Fields const *> before;
    if (state.size() < 3 || state.size() != work.size() ||
        (before(state.data(), work.data() + work.size()) &&
            before(work.data(), state.data() + state.size())) ||
        !(dx > 0 && dt > 0 && dt <= 0.5 * dx && std::isfinite(dx))) {
        throw std::invalid_argument("Invalid FFE line buffers, spacing or time step");
    }
    Corrections loss;
    double const scale = 0.5 / dx;
    auto stage = [&]<int Stage>() {
        auto const input = Stage == 1 ? state : work;
        auto output = Stage == 3 ? state : work;
        Fields left = input.back();
        Fields const first = input.front();
        for (std::size_t i = 0; i < input.size(); ++i) {
            Fields const u = input[i];
            Fields const right = i + 1 == input.size() ? first : input[i + 1];
            Vector const de = scale * (right.e - left.e);
            Vector const db = scale * (right.b - left.b);
            Vector const curlE{0, -de.z, de.y}, curlB{0, -db.z, db.y};
            Vector const j = current(u, de.x, curlE, curlB);
            Fields out = detail::advance<Stage>(state[i], u, curlB - j, -1 * curlE, dt);
            constrain<Track>(out.e, out.b, loss, dx * detail::lossWeight<Stage>);
            output[i] = out;
            left = u;
        }
    };
    stage.template operator()<1>();
    stage.template operator()<2>();
    stage.template operator()<3>();
    return loss;
}

}    // namespace ffe
