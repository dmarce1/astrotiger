// Adapted from CosmicTiger src/analysis/lightcone.cpp and cosmictiger/analysis/lightcone_map.hpp.
// Copyright (C) 2021, 2026 Dominic C. Marcello. Distributed under BSL-1.0.

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numbers>
#include <stdexcept>

#include "lightcone.hpp"

namespace lightcone {

int resolution(int requested, std::size_t particles) {
    if (requested == -1) {
        // Match CosmicTiger's automatic Nside, using the global particle count.
        double const target = std::sqrt(std::numbers::pi * particles / 480000.);
        requested = 1;
        while (requested < target && requested <= 8192)
            requested *= 2;
    }
    if (requested < 1 || requested > 8192 || !std::has_single_bit(unsigned(requested)))
        throw std::invalid_argument("lightcone.mapSize must be -1 or a power of two in [1,8192]");
    return requested;
}

namespace {
    // Interleave the two face coordinates, x in the even bits.
    unsigned spread(unsigned x) {
        x = (x | (x << 8)) & 0x00ff00ffu;
        x = (x | (x << 4)) & 0x0f0f0f0fu;
        x = (x | (x << 2)) & 0x33333333u;
        return (x | (x << 1)) & 0x55555555u;
    }
}

// HEALPix equal-area projection and NESTED numbering (Gorski et al. 2005,
// sections 4 and 5). Longitude is measured in quarter turns from +x.
static int project(int nside, Vector const &direction) {
    auto [x, y, z] = direction;
    // Only the direction matters. Leave room for the squared norm and
    // the products in the polar projection, even for subnormal vectors.
    double const size = std::max({std::abs(x), std::abs(y), std::abs(z)});
    if (size < 0x1p-500 || size > 0x1p500) {
        if (!(size > 0 && std::isfinite(size)))
            throw std::domain_error("Invalid light-cone direction");
        int const shift = -std::ilogb(size);
        x = std::scalbn(x, shift);
        y = std::scalbn(y, shift);
        z = std::scalbn(z, shift);
    }
    double const r = std::sqrt(x * x + y * y + z * z);
    if (
#ifndef NDEBUG
        !std::isfinite(r) ||
#endif
        !(r > 0))
        throw std::domain_error("Invalid light-cone direction");
    double const mu = z / r;
    // Scaling by the polar component can erase both horizontal components.
    double const u = direction[0], v = direction[1];
    double t = u == 0 && v == 0 ? 0 : std::atan2(v, u) * (2 / std::numbers::pi);
    if (t < 0 || v < 0)
        t += 4;
    // Keep a ray just west of a meridian on its original side even if
    // atan2, wrapping or the belt's half-quadrant offset rounds it east.
    double const meridian = 0.5 + t;
    if ((meridian == 1.5 && u > 0) || (meridian == 2.5 && v > 0) ||
        (meridian == 3.5 && u < 0) || meridian == 4.5) [[unlikely]]
        t = std::nextafter(meridian, 0.) - 0.5;
    int face, i, j;
    if (std::abs(mu) <= 2. / 3.) {
        // Ascending and descending diagonal grid lines on the equal-area belt.
        double const mid = nside * (0.5 + t);
        double const offset = nside * (0.75 * mu);
        int const a = int(mid - offset), b = int(mid + offset);
        int const north = a / nside, south = b / nside;
        face = north == south ? 4 + (north & 3) : north < south ? north : 8 + south;
        i = b & (nside - 1);
        j = nside - 1 - (a & (nside - 1));
    } else {
        int const quadrant = int(t);
        double const f = t - quadrant;
        // sin(theta) / sqrt(1 + |cos(theta)|) avoids loss near a pole.
        double const width = nside * std::sqrt(3 * (x * x + y * y) / (r * (r + std::abs(z))));
        int const a = std::min(nside - 1, int(width * f));
        int const b = std::min(nside - 1, int(width * (1 - f)));
        face = quadrant + (mu < 0 ? 8 : 0);
        i = mu < 0 ? a : nside - 1 - b;
        j = mu < 0 ? b : nside - 1 - a;
    }
    return face * nside * nside + int(spread(i) | (spread(j) << 1));
}

int nestedPixel(int nside, Vector const &direction) {
    if (nside <= 0)
        throw std::invalid_argument("HEALPix Nside must be positive");
    return project(resolution(nside, 0), direction);
}

Map::Map(int nside) : nside_(resolution(nside, 0)) {}

void Map::add(Vector const &direction, double weight) {
    if (!(weight > 0 && std::isfinite(weight)))
        throw std::domain_error("Invalid light-cone weight");
    int const pixel = project(nside_, direction);
    first_ = last_ < 0 ? pixel : std::min(first_, pixel);
    last_ = std::max(last_, pixel);
    if (dense_.empty()) {
        // A sparse node costs several doubles. Switch only when the contiguous
        // representation saves memory, and never reserve an empty full sky.
        int const count = 12 * nside_ * nside_;
        if (sparse_.size() < std::size_t(count / 6)) {
            sparse_[pixel] += weight;
            return;
        }
        dense_.resize(count);
        for (auto const &[id, value] : sparse_)
            dense_[id] = value;
        sparse_.clear();
    }
    dense_[pixel] += weight;
}

void Map::clear() {
    sparse_.clear();
    if (!dense_.empty() && last_ >= 0)
        std::fill(dense_.begin() + first_, dense_.begin() + last_ + 1, 0.);
    first_ = 0;
    last_ = -1;
}

void Map::write(std::ostream &out) const {
    static_assert(sizeof(float) == 4);
    std::int32_t const header[]{nside_, first_, last_};
    out.write(reinterpret_cast<char const *>(header), sizeof(header));
    std::array<float, 4096> block;
    auto it = sparse_.begin();
    for (int start = first_; start <= last_;) {
        int const count = std::min(int(block.size()), last_ - start + 1);
        for (int i = 0; i < count; ++i) {
            double value = 0;
            if (!dense_.empty())
                value = dense_[start + i];
            else if (it != sparse_.end() && it->first == start + i)
                value = (it++)->second;
            if (value > std::numeric_limits<float>::max())
                throw std::overflow_error("Light-cone pixel exceeds float32 range");
            block[i] = float(value);
        }
        out.write(reinterpret_cast<char const *>(block.data()), count * sizeof(float));
        start += count;
    }
    if (!out)
        throw std::runtime_error("Unable to write light-cone map");
}

}    // namespace lightcone
