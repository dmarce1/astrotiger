// Adapted from CosmicTiger src/particles/drift_cpu.cpp.
// Copyright (C) 2021, 2026 Dominic C. Marcello. Distributed under BSL-1.0.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>

#include "lightcone.hpp"
#include "pending_output.hpp"

namespace lightcone {
namespace {

    auto dot(auto const &a, auto const &b) {
        return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    }

    // A tiny endpoint can lose its squared norm or the entire discriminant
    // even in a unit box. Scaling the endpoint and inner radius by s scales
    // the time back from the endpoint by s, leaving the direction unchanged.
    template <class Real>
    void addNearApex(Map &map, Real length, Real inner, Real travel, Real a, Real mass,
        std::array<Real, 3> end, std::array<Real, 3> const &delta) {
        Real const size = std::max({inner, std::abs(end[0]), std::abs(end[1]), std::abs(end[2])});
        if (size == 0)
            return;
        int const shift = -std::ilogb(size);
        for (auto &x : end)
            x = std::scalbn(x, shift);
        inner = std::scalbn(inner, shift);
        Real const e = dot(end, end) - inner * inner;
        if (e < 0)
            return;
        if (e > 0) {
            Real const h = inner * travel + dot(end, delta);
            Real const root = std::sqrt(std::fma(a, e, h * h));
            Real const back = h < 0 ? (root - h) / a : e / (h + root);
            for (int d = 0; d < 3; ++d)
                end[d] = std::fma(-back, delta[d], end[d]);
        }
        Real const r2 = dot(end, end);
        if (r2 > 0 && std::scalbn(r2, -2 * shift) <= length * length) {
            Real const weight = std::scalbn(std::scalbn(mass, shift) / r2, shift);
            map.add({double(end[0]), double(end[1]), double(end[2])}, double(weight));
        }
    }

}    // namespace

Shell::Shell(Map &map, double length, double outer, double inner)
  : map_(map), length_(length), outer_(outer), inner_(inner) {
    if (!(length > 0 && std::isfinite(length) && std::isfinite(outer) &&
            outer > inner && inner >= 0 && inner <= length))
        throw std::invalid_argument("Invalid light-cone shell");
}

template<class Real>
static void observeParticle(Map &map, Real length, Real outer, Real inner,
    std::array<Real, 3> const &position, std::array<Real, 3> const &delta, Real mass,
    std::array<Real, 3> const &wrapped) {
    Real const travel = outer - inner;
    Real const a = travel * travel - dot(delta, delta);
    if (!(a > 0))
        throw std::domain_error("Light-cone drift must be subluminal");
    // An ordinary wrapped start needs images -1 and 0. At a box crossing
    // another image can enter the unit-radius aperture during this drift.
    // KDK bounds each component of the displacement to less than one box.
    std::array<int, 3> lo{}, hi{}, shift{};
    for (int d = 0; d < 3; ++d) {
        shift[d] = delta[d] < 0 ? -int(wrapped[d] > position[d]) : int(wrapped[d] < position[d]);
        lo[d] = shift[d] > 0 ? -2 : -1;
        hi[d] = shift[d] < 0 || position[d] == 0 || (shift[d] == 0 && wrapped[d] == 0) ? 1 : 0;
    }
    for (int i = lo[0]; i <= hi[0]; ++i) {
        Real const x = position[0] + i * length;
        if (x * x >= outer * outer)
            continue;
        for (int j = lo[1]; j <= hi[1]; ++j) {
            Real const y = position[1] + j * length;
            Real const xy = x * x + y * y;
            if (xy >= outer * outer)
                continue;
            for (int k = lo[2]; k <= hi[2]; ++k) {
                std::array<Real, 3> p{x, y, position[2] + k * length};
                // Include only (start,end]. Both radii are nonnegative.
                Real const c = outer * outer - dot(p, p);
                if (c <= 0)
                    continue;
                // The closed end must use the same image as the next open start.
                // Adding delta after translating p can lose or duplicate a crossing.
                // At the apex there is no next shell. Keep the unwrapped offset
                // there so a tiny negative coordinate is not rounded to the origin.
                std::array<Real, 3> const end = inner == 0 ?
                    std::array{p[0] + delta[0], p[1] + delta[1], p[2] + delta[2]} :
                    std::array{wrapped[0] + (i + shift[0]) * length,
                        wrapped[1] + (j + shift[1]) * length,
                        wrapped[2] + (k + shift[2]) * length};
                Real const e = dot(end, end) - inner * inner;
                if (e < 0)
                    continue;
                // Near the apex the quadratic coefficient can be as small as 2^-453.
                // Check before treating a rounded zero as the exact apex.
                if constexpr (std::numeric_limits<Real>::max_exponent <= 1024) {
                    if (e < 0x1p-500 && inner < 0x1p-250) [[unlikely]] {
                        addNearApex(map, length, inner, travel, a, mass, end, delta);
                        continue;
                    }
                }
                if (inner == 0 && e == 0)
                    continue;
                // |p + f delta| = outer - f travel. Rationalizing the
                // smaller root avoids cancellation for f close to zero.
                Real const b = outer * travel + dot(p, delta);
                // Use the equivalent end-point discriminant, a sum of
                // nonnegative terms even for crossings near the apex.
                Real const h = inner * travel + dot(end, delta);
                Real const root = std::sqrt(std::fma(a, e, h * h));
                if (c <= 0.5 * (b + root)) {
                    Real const f = c / (b + root);
                    for (int d = 0; d < 3; ++d)
                        p[d] = std::fma(f, delta[d], p[d]);
                } else {
                    Real const back = h < 0 ? (root - h) / a : e / (h + root);
                    for (int d = 0; d < 3; ++d)
                        p[d] = std::fma(-back, delta[d], end[d]);
                }
                Real const r2 = dot(p, p);
                // The apex has no direction. The outer aperture is one
                // comoving box length, as in CosmicTiger.
                if (r2 > 0 && r2 <= length * length)
                    map.add({double(p[0]), double(p[1]), double(p[2])}, double(mass / r2));
            }
        }
    }
}

void Shell::observe(Vector const &position, Vector const &delta, double mass) const {
    // A drift spans less than one box in each coordinate.
    Vector wrapped;
    for (int d = 0; d < 3; ++d) {
        double x = position[d];
        // Translate first only when an unwrapped sum could overflow.
        constexpr double max = std::numeric_limits<double>::max();
        if (length_ > max / 2 && delta[d] >= max - x)
            x -= length_;
        x += delta[d];
        if (x < 0)
            x += length_;
        if (x >= length_)
            x -= length_;
        wrapped[d] = x;
    }
    observe(position, delta, mass, wrapped);
}

void Shell::observe(Vector const &position, Vector const &delta, double mass,
    Vector const &wrapped) const {
    // h*h and a*e have units of length to the fourth power. Reserve headroom
    // for periodic offsets and for small differences near a shell boundary.
    if (std::min(length_, outer_) >= 0x1p-200 && std::max(length_, outer_) <= 0x1p250) {
        observeParticle(map_, length_, outer_, inner_, position, delta, mass, wrapped);
        return;
    }
    // Widen before forming images or products. On targets with a narrow
    // long double exponent range, change length units by an exact power
    // of two. Scaling mass by its square leaves m/r^2 unchanged.
    int const shift = std::numeric_limits<long double>::max_exponent >= 8192 ?
        0 : -std::ilogb(outer_);
    auto const scale = [shift](double x) { return std::scalbn(static_cast<long double>(x), shift); };
    observeParticle<long double>(map_, scale(length_), scale(outer_), scale(inner_),
        {scale(position[0]), scale(position[1]), scale(position[2])},
        {scale(delta[0]), scale(delta[1]), scale(delta[2])},
        std::scalbn(static_cast<long double>(mass), 2 * shift),
        {scale(wrapped[0]), scale(wrapped[1]), scale(wrapped[2])});
}

View::View(Parameters const &settings, cosmology::ScaleFactor const &scale, double length,
    double end, std::size_t count, int cycle, double time, cosmology::State state, std::size_t rank)
  : settings_(settings), scale_(scale), length_(length), end_(end)
  , observer_(settings.observerTime ? settings.observerTime : end), time_(time)
  , radius_(scale.advance(state, observer_ - time).conformal)
  , epoch_(cycle), rank_(rank), map_(resolution(settings.mapSize, count)) {
    if (!(observer_ >= end && end >= time && length > 0 && std::isfinite(length)) ||
        settings.interval < 0 || settings.directory.empty())
        throw std::invalid_argument("Invalid light-cone observer, directory or interval");
}

std::optional<Shell> View::begin(cosmology::Interval const &step) {
    double const outer = radius_;
    time_ = step.physical == end_ - time_ ? end_ : time_ + step.physical;
    // c = 1. While the entire cone is far outside the aperture, use
    // the existing kick integral. Re-anchor before entering the box.
    if (outer - step.conformal > 2 * length_) {
        radius_ = outer - step.conformal;
        return std::nullopt;
    }
    // Each active endpoint is reproducible from its signed checkpoint state.
    radius_ = scale_.advance(step.end, observer_ - time_).conformal;
    if (radius_ > length_)
        return std::nullopt;
    // A single long step can enter from beyond the re-anchoring range.
    double const start = outer > 2 * length_ ? radius_ + step.conformal : outer;
    return Shell(map_, length_, start, radius_);
}

bool View::due(int cycle, bool checkpoint) const {
    return time_ == end_ || checkpoint || (settings_.interval && cycle % settings_.interval == 0);
}

void View::finish(int cycle, bool checkpoint) {
    if (!due(cycle, checkpoint))
        return;
    // Use the starting cycle as the epoch ID. A checkpoint therefore
    // needs no unfinished map, even when the owner count changes.
    std::filesystem::path const directory(settings_.directory);
    std::filesystem::create_directories(directory);
    auto const name = (directory / ("lc.healpix." + std::to_string(epoch_) + "." +
        std::to_string(rank_))).string();
    output_detail::PendingOutput pending(name + ".tmp");
    std::ofstream out;
    out.exceptions(std::ios::badbit | std::ios::failbit);
    out.open(pending.path, std::ios::binary | std::ios::noreplace);
    pending.owned = true;
    map_.write(out);
    out.close();
    pending.publish(name);
    map_.clear();
    epoch_ = cycle;
}

}    // namespace lightcone
