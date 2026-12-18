// Enumerate total-degree modes in graded lexicographic order.
#pragma once

#include <numeric>
#include <ostream>

#include "util.hpp"

template <int order, int dimensions>
struct TriIndex {
    constexpr TriIndex() = default;
    constexpr TriIndex(TriIndex const&) = default;
    constexpr TriIndex(TriIndex&&) = default;
    constexpr TriIndex& operator=(TriIndex const&) = default;
    constexpr TriIndex& operator=(TriIndex&&) = default;
    constexpr TriIndex(std::array<int, dimensions> const& I)
      : powers_(I) {}
    constexpr TriIndex& operator++() {
        for (int d = dimensions - 1; d > 0; --d) {
            if (powers_[d] > 0) {
                ++powers_[d - 1];
                int const remaining = powers_[d] - 1;
                powers_[d] = 0;
                powers_.back() = remaining;
                return *this;
            }
        }
        *this = begin(powers_[0] + 1);
        return *this;
    }
    constexpr TriIndex operator++(int) {
        auto const rc = *this;
        ++*this;
        return rc;
    }
    constexpr TriIndex inc(int d) const {
        TriIndex rc = *this;
        rc.powers_[d]++;
        return rc;
    }
    constexpr TriIndex dec(int d) const {
        TriIndex rc = *this;
        rc.powers_[d]--;
        return rc;
    }
    constexpr operator int() const {
        int remaining = degree();
        int i = binco(remaining + dimensions, dimensions) - 1;
        for (int d = 1; d < dimensions; ++d) {
            remaining -= powers_[d - 1];
            i -= binco(remaining + dimensions - d - 1, dimensions - d);
        }
        return i;
    }
    constexpr int degree() const {
        return std::accumulate(powers_.begin(), powers_.end(), 0);
    }
    constexpr bool operator==(TriIndex const& other) const {
        return powers_ == other.powers_;
    }
    constexpr int& operator[](int i) {
        return powers_[i];
    }
    constexpr int operator[](int i) const {
        return powers_[i];
    }
    static constexpr auto begin(int deg) {
        TriIndex I;
        I.powers_.fill(0);
        I.powers_.back() = deg;
        return I;
    }
    static constexpr auto end(int deg) {
        return begin(deg + 1);
    }
    static constexpr auto begin() {
        return TriIndex(repeat<dimensions>(0));
    }
    static constexpr auto end() {
        return begin(order);
    }
    static constexpr int count() {
        return binco(order + dimensions - 1, dimensions);
    }
    static constexpr auto size() {
        return dimensions;
    }

private:
    std::array<int, dimensions> powers_{};
};

template <int dimensions, int order, int degree = -1>
static constexpr auto createTriIndexMap() {
    static_assert(degree < order);
    using IndexType = TriIndex<order, dimensions>;
    constexpr int kSize =
        degree < 0 ? IndexType::count() : binco(degree + dimensions - 1, dimensions - 1);
    std::array<IndexType, kSize> map;
    auto I = degree < 0 ? IndexType::begin() : IndexType::begin(degree);
    for (auto& entry : map) {
        entry = I++;
    }
    return map;
}

template <int order, int dimensions>
std::ostream& operator<<(std::ostream& os, TriIndex<order, dimensions> const& I) {
    os << std::to_string(I.degree());
    os << ":(";
    for (int i = 0; i < dimensions; i++) {
        os << std::to_string(I[i]);
        if (i + 1 < dimensions) {
            os << ", ";
        }
    }
    os << ")";
    return os;
}
