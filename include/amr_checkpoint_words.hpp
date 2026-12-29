// HPX restart metadata for the 1D and corner FV drivers. The HDF5 layout
// is unchanged. Send state and counters bit-for-bit in the same packet.
#pragma once

#include <bit>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace amr::checkpoint_words {

using Buffer = std::vector<std::uint32_t>;

inline void append(Buffer &buffer, auto value) {
    auto const bits = std::bit_cast<std::uint64_t>(value);
    buffer.push_back(std::uint32_t(bits));
    buffer.push_back(std::uint32_t(bits >> 32));
}

template <typename T>
T take(Buffer const &buffer, std::size_t &i) {
    auto const lo = std::uint64_t(buffer.at(i++));
    auto const hi = std::uint64_t(buffer.at(i++));
    return std::bit_cast<T>(lo | (hi << 32));
}

// Both readers validate even endpoints in [0,32768] and a level < 16
// before sharing any data. Encode the inclusive last two-cell block.
constexpr std::uint32_t interval(int level, int lo, int hi) {
    return (std::uint32_t(level) << 28) | (std::uint32_t(lo / 2) << 14) |
        std::uint32_t(hi / 2 - 1);
}

constexpr int level(std::uint32_t word) { return int(word >> 28); }
constexpr int lower(std::uint32_t word) { return 2 * int((word >> 14) & 16383); }
constexpr int upper(std::uint32_t word) { return 2 * (1 + int(word & 16383)); }

}    // namespace amr::checkpoint_words
