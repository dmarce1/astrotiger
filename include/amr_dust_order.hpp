// Shared packet slots identify physical grains, independently of where
// each locality stores them. Equal definitions match by occurrence.
#pragma once

#include <algorithm>
#include <array>
#include <bit>
#include <compare>
#include <cstddef>
#include <cstdint>
#include <numeric>
#include <span>
#include <type_traits>
#include <utility>
#include <vector>

#include "dust_drag.hpp"

namespace dust::grain_order {

// Positive finite doubles sort by their bit patterns. Keep the comparison
// total even on malformed inputs until all owners reach the validation vote.
inline auto indices(std::size_t count, auto const &key) {
    auto const bits = [&](auto k) {
        auto const [r, density] = key(k);
        return std::pair{std::bit_cast<std::uint64_t>(r), std::bit_cast<std::uint64_t>(density)};
    };
    auto const before = [&](auto a, auto b) {
        auto const x = bits(a), y = bits(b);
        return x == y ? a < b : x > y;
    };
    std::vector<std::size_t> slots(count);
    std::iota(slots.begin(), slots.end(), std::size_t{0});
    std::sort(slots.begin(), slots.end(), before);
    return slots;
}

class Slots {
    std::vector<std::size_t> local_;

public:
    Slots() = default;

    explicit Slots(std::span<Grain const> grains) {
        auto const key = [&](std::size_t k) {
            return std::pair{grains[k].radius, grains[k].materialDensity};
        };
        for (std::size_t i = 1; i < grains.size(); ++i)
            if (key(i - 1) < key(i)) {
                local_ = indices(grains.size(), key);
                break;
            }
    }

    std::size_t operator[](std::size_t wire) const {
        return local_.empty() ? wire : local_[wire];
    }

    drag_detail::Rates rates(std::span<Grain const> grains) const {
        if (local_.empty()) return drag_detail::Rates(grains);
        std::vector<Grain> sorted;
        sorted.reserve(local_.size());
        for (auto k : local_) sorted.push_back(grains[k]);
        return drag_detail::Rates(sorted);
    }
};

// Same FNV-1a agreement word as the owner reductions. Hash raw inputs
// once, while even temperature-independent optical triples are available.
struct Fingerprint {
    std::uint64_t value = 14695981039346656037ull;

    void add(std::uint64_t word) {
        for (unsigned i = 0; i != 64; i += 8)
            value = (value ^ ((word >> i) & 255u)) * 1099511628211ull;
    }
    void real(double x) { add(std::bit_cast<std::uint64_t>(x)); }
};

// Equal sizes may carry different heat laws or optics. Compare the
// actual records, never their hashes. Break exact ties by occurrence.
class Materials {
    std::vector<std::size_t> local_;
    Fingerprint signature_;

    static auto bits(double x) { return std::bit_cast<std::uint64_t>(x); }

    static auto compare(auto a, auto b, auto const &key) {
        if (auto c = a.size() <=> b.size(); c != 0) return c;
        for (std::size_t i = 0; i < a.size(); ++i)
            if (auto c = key(a[i]) <=> key(b[i]); c != 0) return c;
        return std::strong_ordering::equal;
    }

public:
    template <class Laws = std::nullptr_t>
    void bind(std::span<Grain const> grains, auto const &rows, Laws const &laws = nullptr) {
        auto const size = [&](auto k) {
            return std::pair{grains[k].radius, grains[k].materialDensity};
        };
        auto const optics = [](auto const &o) {
            return std::array{bits(o.absorption), bits(o.scattering), bits(o.asymmetry)};
        };
        auto const before = [&](auto a, auto b) {
            if (size(a) != size(b)) return size(a) > size(b);
            if constexpr (!std::is_null_pointer_v<Laws>) {
                auto const key = [](auto const &x) { return std::pair{bits(x.temperature), bits(x.cv)}; };
                if (auto c = compare(laws[a].knots(), laws[b].knots(), key); c != 0) return c > 0;
            }
            if (auto c = compare(rows(a), rows(b), optics); c != 0) return c > 0;
            return a < b;
        };
        for (std::size_t i = 1; i < grains.size(); ++i)
            if (before(i, i - 1)) {
                local_.resize(grains.size());
                std::iota(local_.begin(), local_.end(), std::size_t{0});
                std::sort(local_.begin(), local_.end(), before);
                break;
            }
        signature_.add(grains.size());
        for (std::size_t j = 0; j < grains.size(); ++j) {
            auto const k = (*this)[j];
            signature_.real(grains[k].radius);
            signature_.real(grains[k].materialDensity);
            if constexpr (!std::is_null_pointer_v<Laws>) {
                auto const knots = laws[k].knots();
                signature_.add(knots.size());
                for (auto const &x : knots) {
                    signature_.real(x.temperature);
                    signature_.real(x.cv);
                }
            }
            auto const table = rows(k);
            signature_.add(table.size());
            for (auto const &o : table)
                for (auto word : optics(o)) signature_.add(word);
        }
    }

    Fingerprint signature() const { return signature_; }
    std::span<std::size_t const> slots() const { return local_; }
    std::size_t operator[](std::size_t i) const { return local_.empty() ? i : local_[i]; }
};

} // namespace dust::grain_order
