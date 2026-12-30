#pragma once

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <stdexcept>
#include <vector>

namespace amr::distributed {

inline std::size_t particleId(double value) {
    if (!(value >= 0 && value < 0x1p53 && value == std::floor(value)))
        throw std::runtime_error("Invalid distributed AMR particle ID");
    return std::size_t(value);
}

// In ID-ordered streams a negative tag carries a uint32 first ID and
// a positive gap of 1..2^21. These integers fit exactly in a double.
// Keep a normal 53-bit ID for wide, distant or unmatched rows.
class ParticleIds {
    static constexpr std::size_t none = std::numeric_limits<std::size_t>::max();
    static constexpr std::size_t gap = std::size_t{1} << 21;
    std::size_t pending_ = none;

    static bool pair(std::size_t first, std::size_t id) {
        return id <= UINT32_MAX && id > first && id - first <= gap;
    }

public:
    struct Size {
        std::size_t first = none, words = 0;

        void add(std::size_t id, std::size_t fields) {
            bool const grouped = pair(first, id);
            words += fields + !grouped;
            first = grouped ? none : id;
        }
    };

    void append(std::vector<double> &out, std::size_t id) {
        if (id >= (std::size_t{1} << 53))
            throw std::overflow_error("Distributed particle ID exceeds packet precision");
        if (pending_ != none && id <= UINT32_MAX) {
            auto const first = std::size_t(out[pending_]);
            if (pair(first, id)) {
                out[pending_] = -double(first * gap + (id - first));
                pending_ = none;
                return;
            }
        }
        pending_ = out.size();
        out.push_back(double(id));
    }

    // Decode directly from the packet. A counted stream may be followed
    // by another particle stream with a different payload size.
    static void visit(std::span<double const> &in, std::size_t fields,
        auto const &apply, std::size_t count = none) {
        visitVariable(in, [fields](std::size_t) { return fields; }, apply, count);
    }

    // A compressed pair can straddle the cold/stellar ID boundary.
    static void visitVariable(std::span<double const> &in, auto const &width,
        auto const &apply, std::size_t count = none) {
        auto const row = [&](std::size_t id) {
            auto const fields = width(id);
            if (count == 0 || in.size() < fields)
                throw std::runtime_error("Truncated distributed particle row");
            apply(id, in.first(fields));
            in = in.subspan(fields);
            if (count != none)
                --count;
        };
        while (!in.empty() && count) {
            double const tag = in.front();
            in = in.subspan(1);
            if (tag < 0) {
                auto const bits = particleId(-tag) - 1;
                auto const first = bits / gap;
                auto const second = first + bits % gap + 1;
                if (second > UINT32_MAX)
                    throw std::runtime_error("Invalid packed particle ID");
                row(first);
                row(second);
            } else {
                row(particleId(tag));
            }
        }
        if (count != none && count)
            throw std::runtime_error("Short distributed particle stream");
    }
};

}    // namespace amr::distributed
