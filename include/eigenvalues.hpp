#pragma once

#include <array>
#include <cassert>
#include <cstddef>

// Speeds are nondecreasing. All interior waves share one speed.
template <typename T, size_t count>
class Eigenvalues {
    static_assert(count >= 2);
    std::array<T, count == 2 ? 2 : 3> const values_;

public:
    constexpr Eigenvalues(T const& minus, T const& middle, T const& plus)
        requires(count > 2)
      : values_{minus, middle, plus} {}

    constexpr Eigenvalues(T const& minus, T const&, T const& plus)
        requires(count == 2)
      : values_{minus, plus} {}

    static constexpr size_t size() {
        return count;
    }

    constexpr T const& lower() const {
        return values_.front();
    }

    constexpr T const& upper() const {
        return values_.back();
    }

    constexpr T const& operator[](size_t const i) const {
        assert(i < count);
        return i == 0 ? lower() : i == count - 1 ? upper() : values_[1];
    }

    constexpr T const& front() const {
        return lower();
    }

    constexpr T const& back() const {
        return upper();
    }
};
