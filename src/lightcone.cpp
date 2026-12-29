// Adapted from CosmicTiger src/particles/drift_cpu.cpp.
// Copyright (C) 2021, 2026 Dominic C. Marcello. Distributed under BSL-1.0.

#include <array>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <optional>
#include <stdexcept>
#include <string>

#include "lightcone.hpp"
#include "pending_output.hpp"

namespace lightcone {
namespace {

    double dot(Vector const &a, Vector const &b) {
        return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    }

}    // namespace

Shell::Shell(Map &map, double length, double outer, double inner)
  : map_(map), length_(length), outer_(outer), inner_(inner) {
    if (!(length > 0 && std::isfinite(length) && std::isfinite(outer) &&
            outer > inner && inner >= 0 && inner <= length))
        throw std::invalid_argument("Invalid light-cone shell");
}

void Shell::observe(Vector const &position, Vector const &delta, double mass) const {
    double const travel = outer_ - inner_;
    double const a = travel * travel - dot(delta, delta);
    if (!(a > 0))
        throw std::domain_error("Light-cone drift must be subluminal");
    // An ordinary wrapped start needs images -1 and 0. At a box crossing
    // another image can enter the unit-radius aperture during this drift.
    // KDK bounds each component of the displacement to less than one box.
    std::array<int, 3> lo{}, hi{};
    for (int d = 0; d < 3; ++d) {
        double const end = position[d] + delta[d];
        lo[d] = end >= length_ ? -2 : -1;
        hi[d] = end <= 0 || position[d] == 0 ? 1 : 0;
    }
    for (int i = lo[0]; i <= hi[0]; ++i) {
        double const x = position[0] + i * length_;
        if (x * x >= outer_ * outer_)
            continue;
        for (int j = lo[1]; j <= hi[1]; ++j) {
            double const y = position[1] + j * length_;
            double const xy = x * x + y * y;
            if (xy >= outer_ * outer_)
                continue;
            for (int k = lo[2]; k <= hi[2]; ++k) {
                Vector p{x, y, position[2] + k * length_};
                // Include only (start,end]. Both radii are nonnegative.
                double const c = outer_ * outer_ - dot(p, p);
                if (c <= 0)
                    continue;
                Vector const end{p[0] + delta[0], p[1] + delta[1], p[2] + delta[2]};
                double const e = dot(end, end) - inner_ * inner_;
                if (e < 0 || (inner_ == 0 && e == 0))
                    continue;
                // |p + f delta| = outer - f travel. Rationalizing the
                // smaller root avoids cancellation for f close to zero.
                double const b = outer_ * travel + dot(p, delta);
                // Use the equivalent end-point discriminant, a sum of
                // nonnegative terms even for crossings near the apex.
                double const h = inner_ * travel + dot(end, delta);
                double const root = std::sqrt(std::fma(a, e, h * h));
                if (c <= 0.5 * (b + root)) {
                    double const f = c / (b + root);
                    for (int d = 0; d < 3; ++d)
                        p[d] = std::fma(f, delta[d], p[d]);
                } else {
                    double const back = h < 0 ? (root - h) / a : e / (h + root);
                    for (int d = 0; d < 3; ++d)
                        p[d] = std::fma(-back, delta[d], end[d]);
                }
                double const r2 = dot(p, p);
                // The apex has no direction. The outer aperture is one
                // comoving box length, as in CosmicTiger.
                if (r2 > 0 && r2 <= length_ * length_)
                    map_.add(p, mass / r2);
            }
        }
    }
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
