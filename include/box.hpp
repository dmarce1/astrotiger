// Half-open boxes and row-major traversal, adapted from dmarce1/astrolib math/Box.hpp.
#pragma once

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <compare>
#include <concepts>
#include <cstddef>
#if __has_include(<experimental/simd>)
#include <experimental/simd>
#endif
#include <iterator>
#include <limits>
#include <numeric>
#include <ostream>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

template <int D, typename T = std::ptrdiff_t>
struct Box {
    static constexpr int kDimensionCount = D;
    using Point = std::array<T, D>;
    // Linear offsets can be much larger than any individual coordinate.
    using Offset = std::conditional_t<std::integral<T>, std::common_type_t<T, std::ptrdiff_t>, T>;
    using Extents = std::array<Offset, D>;

    constexpr Box() = default;
    constexpr Box(Point lower, Point upper)
      : lower_(lower)
      , upper_(upper) {}
    constexpr explicit Box(Point upper)
      : upper_(upper) {}
    constexpr Box(T lower, T upper) {
        lower_.fill(lower);
        upper_.fill(upper);
    }
    constexpr explicit Box(T upper)
      : Box(T{}, upper) {}

    constexpr auto operator<=>(Box const&) const = default;

    constexpr T lowerBound(size_t d) const {
        return lower_[d];
    }
    constexpr T upperBound(size_t d) const {
        return upper_[d];
    }

    // A difference of two ordered signed bounds fits the corresponding
    // unsigned type, even if the public linear offset cannot hold it.
    constexpr auto axisLength(int d) const {
        if constexpr (std::signed_integral<T> && sizeof(T) == sizeof(Offset)) {
            using U = std::make_unsigned_t<Offset>;
            return lower_[d] < upper_[d] ? U(upper_[d]) - U(lower_[d]) : U{};
        } else {
            return lower_[d] < upper_[d] ? Offset(upper_[d]) - lower_[d] : Offset{};
        }
    }

    constexpr Offset span(int d) const {
        auto const width = axisLength(d);
        if constexpr (std::signed_integral<T> && sizeof(T) == sizeof(Offset)) {
            if (width > std::numeric_limits<Offset>::max())
                throw std::overflow_error("Box span exceeds the offset type");
        }
        return static_cast<Offset>(width);
    }
    constexpr Extents span() const {
        Extents result;
        for (int d = 0; d < D; ++d) {
            result[d] = span(d);
        }
        return result;
    }
    constexpr bool empty() const {
        for (int d = 0; d < D; ++d) {
            if (lower_[d] >= upper_[d]) {
                return true;
            }
        }
        return false;
    }
    constexpr Offset volume() const {
        // A later empty axis can make the result zero even when the
        // product of preceding spans would overflow.
        if (empty()) {
            return 0;
        }
        Offset result = 1;
        for (int d = 0; d < D; ++d) {
            result = extentProduct(result, d);
        }
        return result;
    }
    constexpr Extents strides() const {
        Extents result;
        Offset stride = 1;
        for (int d = D - 1; d >= 0; --d) {
            result[d] = stride;
            if (d > 0) {
                stride = extentProduct(stride, d);
            }
        }
        return result;
    }
    constexpr Offset flatten(Point const& index) const {
        Offset offset = 0;
        for (int d = 0; d < D; ++d) {
            auto const base = extentProduct(offset, d);
            if constexpr (std::integral<T>) {
                Offset delta;
                if (__builtin_sub_overflow(index[d], lower_[d], &delta) ||
                    __builtin_add_overflow(base, delta, &offset)) {
                    throw std::overflow_error("Box offset exceeds the offset type");
                }
            } else {
                offset = base + (index[d] - lower_[d]);
            }
        }
        return offset;
    }
    // Copy row-major data into a separate buffer with the first axis varying fastest.
    template <typename InputIt, typename OutputIt>
    constexpr void copyWithReversedAxes(
        InputIt first, InputIt last, OutputIt output) const {
        constexpr auto mismatch = "Input length does not match box volume";
        auto const cells = volume();
        if constexpr (std::sized_sentinel_for<InputIt, InputIt>) {
            if (!std::cmp_equal(last - first, cells)) {
                throw std::invalid_argument(mismatch);
            }
        } else if (cells == 0 && first != last) {
            throw std::invalid_argument(mismatch);
        }
        if (cells == 0) {
            return;
        }
        auto const extents = span();
        forEach(*this, [&](Point const& index) {
            Offset offset = 0;
            for (int d = D - 1; d >= 0; --d) {
                offset = offset * extents[d] + (Offset(index[d]) - lower_[d]);
            }
            if constexpr (!std::sized_sentinel_for<InputIt, InputIt>) {
                if (first == last) {
                    throw std::invalid_argument(mismatch);
                }
            }
            output[offset] = *first++;
        });
        if constexpr (!std::sized_sentinel_for<InputIt, InputIt>) {
            if (first != last) {
                throw std::invalid_argument(mismatch);
            }
        }
    }
    template <typename U = T>
    constexpr bool contains(std::array<U, D> const& point) const {
        for (int d = 0; d < D; ++d) {
            if (!atMost(lower_[d], point[d]) || !less(point[d], upper_[d])) {
                return false;
            }
        }
        return true;
    }
    template <typename U>
    constexpr bool contains(Box<D, U> const& other) const {
        for (int d = 0; d < D; ++d) {
            if (!atMost(lower_[d], other.lower_[d]) || !atMost(other.upper_[d], upper_[d])) {
                return false;
            }
        }
        return true;
    }
    friend constexpr Box intersection(Box a, Box const& b) {
        for (int d = 0; d < D; ++d) {
            a.lower_[d] = std::max(a.lower_[d], b.lower_[d]);
            a.upper_[d] = std::min(a.upper_[d], b.upper_[d]);
        }
        return a;
    }
    constexpr bool intersects(Box const& other) const {
        return !intersection(*this, other).empty();
    }
    friend constexpr Box bounding(Box a, Box const& b) {
        if (a.empty()) {
            return b;
        }
        if (b.empty()) {
            return a;
        }
        for (int d = 0; d < D; ++d) {
            a.lower_[d] = std::min(a.lower_[d], b.lower_[d]);
            a.upper_[d] = std::max(a.upper_[d], b.upper_[d]);
        }
        return a;
    }
    constexpr Point center() const {
        Point result;
        for (int d = 0; d < D; ++d) {
            result[d] = std::midpoint(lower_[d], upper_[d]);
        }
        return result;
    }
    constexpr int longestDimension() const
        requires(D > 0)
    {
        int longest = 0;
        for (int d = 1; d < D; ++d) {
            if (axisLength(d) > axisLength(longest)) {
                longest = d;
            }
        }
        return longest;
    }
    constexpr auto split(int d, T position) const {
        Box left = *this;
        Box right = *this;
        left.upper_[d] = right.lower_[d] = position;
        return std::pair{left, right};
    }
    constexpr auto split(int d) const {
        return split(d, std::midpoint(lower_[d], upper_[d]));
    }

    constexpr Box pad(int d, std::pair<T, T> amount) const {
        Box result = *this;
        result.lower_[d] = adjust(lower_[d], amount.first, true);
        result.upper_[d] = adjust(upper_[d], amount.second);
        return result;
    }
    constexpr Box pad(int d, T amount) const {
        return pad(d, {amount, amount});
    }
    constexpr Box pad(std::pair<T, T> amount) const {
        Box result = *this;
        for (int d = 0; d < D; ++d) {
            result.lower_[d] = adjust(lower_[d], amount.first, true);
            result.upper_[d] = adjust(upper_[d], amount.second);
        }
        return result;
    }
    constexpr Box pad(T amount) const {
        return pad({amount, amount});
    }
    constexpr Box shrink(std::pair<T, T> amount) const {
        Box result = *this;
        for (int d = 0; d < D; ++d) {
            result.shrinkAxis(d, amount);
        }
        return result;
    }
    constexpr Box shrink(T amount) const {
        return shrink({amount, amount});
    }
    constexpr Box shrink(int d, std::pair<T, T> amount) const {
        Box result = *this;
        result.shrinkAxis(d, amount);
        return result;
    }
    constexpr Box shift(int d, T amount) const {
        Box result = *this;
        result.lower_[d] = adjust(lower_[d], amount);
        result.upper_[d] = adjust(upper_[d], amount);
        return result;
    }
    constexpr Box shift(Point const& amount) const {
        Box result = *this;
        for (int d = 0; d < D; ++d) {
            result.lower_[d] = adjust(lower_[d], amount[d]);
            result.upper_[d] = adjust(upper_[d], amount[d]);
        }
        return result;
    }
    constexpr Box transpose(int a, int b) const {
        Box result = *this;
        std::swap(result.lower_[a], result.lower_[b]);
        std::swap(result.upper_[a], result.upper_[b]);
        return result;
    }
    constexpr Box slice(int d, T position) const {
        Box result = *this;
        result.lower_[d] = position;
        result.upper_[d] = adjust(position, T(1));
        return result;
    }

    // Replace one dimension by the axes of a sub-box, or remove it with a point.
    template <int N>
    constexpr auto prolong(int d, Box<N, T> const& sub) const
        requires(D > 0)
    {
        Box<D - 1 + N, T> result;
        for (int i = 0; i < d; ++i) {
            result.lower_[i] = lower_[i];
            result.upper_[i] = upper_[i];
        }
        for (int i = 0; i < N; ++i) {
            result.lower_[d + i] = sub.lower_[i];
            result.upper_[d + i] = sub.upper_[i];
        }
        for (int i = d + 1; i < D; ++i) {
            result.lower_[i + N - 1] = lower_[i];
            result.upper_[i + N - 1] = upper_[i];
        }
        return result;
    }
    constexpr auto slice(int d) const
        requires(D > 0)
    {
        return prolong(d, Box<0, T>{});
    }
    template <int N>
    constexpr auto collapse(int first) const
        requires(N > 0 && N <= D)
    {
        Box<D - N + 1, T> result;
        for (int i = 0; i < first; ++i) {
            result.lower_[i] = lower_[i];
            result.upper_[i] = upper_[i];
        }
        // A collapsed axis is itself a coordinate. Reject a shape that
        // cannot be returned in T instead of wrapping its upper bound.
        T length = 1;
        for (int i = first; i < first + N; ++i) {
            if (!(lower_[i] < upper_[i])) {
                length = 0;
                break;
            }
        }
        for (int i = first; i < first + N && length != 0; ++i) {
            if constexpr (std::integral<T>) {
                if (span(i) > std::numeric_limits<T>::max() / length) {
                    throw std::overflow_error("Collapsed extent exceeds the coordinate type");
                }
            }
            length *= span(i);
        }
        result.upper_[first] = length;
        for (int i = first + N; i < D; ++i) {
            result.lower_[i - N + 1] = lower_[i];
            result.upper_[i - N + 1] = upper_[i];
        }
        return result;
    }
    template <int width>
    constexpr Box packCompress(int d) const {
        static_assert(width > 0);
        Box result = *this;
        result.lower_[d] = 0;
        auto const length = axisLength(d);
        auto const packs = length / width + (length % width != 0);
        if (packs > std::numeric_limits<T>::max()) {
            throw std::overflow_error("Packed extent exceeds the coordinate type");
        }
        result.upper_[d] = T(packs);
        return result;
    }

    std::vector<Box> decompose(size_t count) const
        requires(D > 0)
    {
        if (count == 0) {
            throw std::invalid_argument("decompose requires at least one box");
        }
        std::vector<Box> result;
        result.reserve(count);
        auto const divide = [&](auto const& self, Box const& box, size_t n) -> void {
            if (n == 1) {
                result.push_back(box);
            } else {
                auto const [left, right] = box.split(box.longestDimension());
                // On odd spans the left half may run out of cells before
                // the right. Transfer only as many pieces as the right can use.
                size_t leftCount = n / 2;
                if constexpr (std::integral<T>) {
                    // Only counts up to n matter. The full volume need not fit in T.
                    auto const capacity = [n](Box const& part) {
                        size_t cells = 1;
                        for (int d = 0; d < D; ++d) {
                            auto const width = part.axisLength(d);
                            cells = width && cells > n / width ? n : cells * width;
                        }
                        return cells;
                    };
                    size_t const available = capacity(left);
                    if (leftCount > available) {
                        leftCount = std::min(leftCount, std::max(available, n - capacity(right)));
                    }
                }
                self(self, left, leftCount);
                self(self, right, n - leftCount);
            }
        };
        divide(divide, *this, count);
        return result;
    }
    void serialize(auto& archive, unsigned) {
        archive & lower_;
        archive & upper_;
    }
    friend std::ostream& operator<<(std::ostream& out, Box const& box) {
        out << "Box<" << D << ">{ ";
        for (int d = 0; d < D; ++d) {
            out << (d ? ", " : "") << '[' << box.lower_[d] << ',' << box.upper_[d] << ')';
        }
        return out << " }";
    }

private:
    template <int, typename>
    friend struct Box;

    constexpr Offset extentProduct(Offset a, int d) const {
        // A zero stride or leading offset needs no span. Even an axis
        // wider than the offset type contributes exactly zero here.
        if constexpr (std::signed_integral<T> && sizeof(T) == sizeof(Offset)) {
            if (a == 0) {
                return 0;
            }
        }
        auto const b = span(d);
        if constexpr (std::integral<T>) {
            Offset product;
            if (__builtin_mul_overflow(a, b, &product)) {
                throw std::overflow_error("Box extent product exceeds the offset type");
            }
            return product;
        } else {
            return a * b;
        }
    }

    // Check in the coordinate type, including narrow and unsigned bounds.
    // Subtract directly so the minimum signed displacement is usable.
    static constexpr T adjust(T x, T delta, bool subtract = false) {
        if constexpr (std::integral<T>) {
            T result;
            if (subtract ? __builtin_sub_overflow(x, delta, &result) :
                           __builtin_add_overflow(x, delta, &result))
                throw std::overflow_error("Box bound exceeds the coordinate type");
            return result;
        } else {
            return subtract ? x - delta : x + delta;
        }
    }

    constexpr void shrinkAxis(int d, std::pair<T, T> amount) {
        if constexpr (std::integral<T>) {
            // A halo consuming the whole axis leaves an empty range.
            auto const width = axisLength(d);
            if (amount.first >= 0 && amount.second >= 0 &&
                (std::cmp_greater_equal(+amount.first, width) ||
                    std::cmp_greater_equal(+amount.second, width))) {
                lower_[d] = upper_[d];
                return;
            }
        }
        lower_[d] = adjust(lower_[d], amount.first);
        upper_[d] = adjust(upper_[d], amount.second, true);
    }

    // Compare the whole parts first if rounding the integer to F could
    // move a half-open face. Check the range before converting back.
    template <std::integral I, std::floating_point F>
    static constexpr std::partial_ordering compareCoordinate(I i, F f) {
        if (std::isnan(f))
            return std::partial_ordering::unordered;
        if constexpr (std::numeric_limits<I>::digits > std::numeric_limits<F>::digits) {
            constexpr F limit = F(__uint128_t(1) << std::numeric_limits<I>::digits);
            if (f >= limit)
                return std::partial_ordering::less;
            if (f < F(std::numeric_limits<I>::lowest()))
                return std::partial_ordering::greater;
            I const whole = static_cast<I>(f);
            if (i != whole)
                return i <=> whole;
        }
        return F(i) <=> f;
    }

    template <typename A, typename B>
    static constexpr bool less(A a, B b) {
        if constexpr (std::integral<A> && std::integral<B>) {
            return std::cmp_less(+a, +b);
        } else if constexpr (std::integral<A> && std::floating_point<B>) {
            return compareCoordinate(a, b) < 0;
        } else if constexpr (std::floating_point<A> && std::integral<B>) {
            return compareCoordinate(b, a) > 0;
        } else {
            return a < b;
        }
    }

    template <typename A, typename B>
    static constexpr bool atMost(A a, B b) {
        if constexpr (std::integral<A> && std::floating_point<B>) {
            return compareCoordinate(a, b) <= 0;
        } else if constexpr (std::floating_point<A> && std::integral<B>) {
            return compareCoordinate(b, a) >= 0;
        } else if constexpr (std::floating_point<A> && std::floating_point<B>) {
            return a <= b;
        } else {
            return !less(b, a);
        }
    }

    Point lower_{};
    Point upper_{};
};

namespace box_detail {

// Stop one axis early for SIMD so every contiguous row has its own remainder.
template <int axes, bool reverse, int axis = 0, int D, typename T, typename F>
constexpr void visit(Box<D, T> const& box, typename Box<D, T>::Point& index, F& body) {
    if constexpr (axis == axes) {
        if constexpr (axes == D) {
            body(std::as_const(index));
        } else {
            body(index);
        }
    } else {
        auto& i = index[axis];
        if constexpr (reverse) {
            for (i = box.upperBound(axis); i > box.lowerBound(axis);) {
                --i;
                visit<axes, reverse, axis + 1>(box, index, body);
            }
        } else {
            for (i = box.lowerBound(axis); i < box.upperBound(axis); ++i) {
                visit<axes, reverse, axis + 1>(box, index, body);
            }
        }
    }
}

template <int width, typename Point, typename T, typename F>
constexpr void tail(Point& index, T remaining, F& body) {
    if constexpr (width > 0) {
        if (remaining & width) {
            body.template operator()<width>(std::as_const(index));
            index.back() += width;
        }
        tail<width / 2>(index, remaining, body);
    }
}

template <int maxWidth, bool scalarTail, int D, std::integral T, typename F>
constexpr void visitPacks(Box<D, T> const& box, F&& body) {
    if constexpr (D == 0) {
        body.template operator()<1>(typename Box<D, T>::Point{});
    } else if (!box.empty()) {
        int const remainder = int(box.axisLength(D - 1) % maxWidth);
        auto const stop = box.upperBound(D - 1) - remainder;
        auto const row = [&](auto& index) {
            auto& i = index.back();
            for (i = box.lowerBound(D - 1); i < stop; i += maxWidth) {
                body.template operator()<maxWidth>(std::as_const(index));
            }
            if constexpr (scalarTail) {
                for (; i < box.upperBound(D - 1); ++i) {
                    body.template operator()<1>(std::as_const(index));
                }
            } else {
                tail<maxWidth / 2>(index, remainder, body);
            }
        };
        typename Box<D, T>::Point index{};
        visit<D - 1, false>(box, index, row);
    }
}

}    // namespace box_detail

template <int D, std::integral T, typename F>
constexpr void forEach(Box<D, T> const& box, F&& body) {
    if (!box.empty()) {
        typename Box<D, T>::Point index{};
        box_detail::visit<D, false>(box, index, body);
    }
}

template <int D, std::integral T, typename F>
constexpr void revForEach(Box<D, T> const& box, F&& body) {
    if (!box.empty()) {
        typename Box<D, T>::Point index{};
        box_detail::visit<D, true>(box, index, body);
    }
}

template <int D, std::integral T, typename F>
constexpr void forEach(Box<D, T> const& a, Box<D, T> const& b, F&& body) {
    for (int d = 0; d < D; ++d) {
        if (a.axisLength(d) != b.axisLength(d))
            throw std::invalid_argument("forEach requires matching box shapes");
    }
    forEach(a, [&](auto const& index) {
        // The paired coordinate fits T, but the distance from its origin
        // can exceed the signed offset range.
        using U = std::make_unsigned_t<typename Box<D, T>::Offset>;
        typename Box<D, T>::Point other;
        for (int d = 0; d < D; ++d) {
            other[d] = T(U(b.lowerBound(d)) + (U(index[d]) - U(a.lowerBound(d))));
        }
        body(index, other);
    });
}

// Call body.operator()<width>(firstLane) in decreasing powers of two per row.
template <int maxWidth, int D, std::integral T, typename F>
constexpr void forEachSimd(Box<D, T> const& box, F&& body) {
    static_assert(maxWidth > 0 && std::has_single_bit(unsigned(maxWidth)));
    box_detail::visitPacks<maxWidth, false>(box, body);
}

#if __has_include(<experimental/simd>)
// Visit full native packs followed by scalar cells at the end of each row.
template <typename Scalar, int D, std::integral T, typename F>
constexpr void forEachSimd(Box<D, T> const& box, F&& body) {
    namespace stdx = std::experimental;
    using Native = stdx::native_simd<Scalar>;
    box_detail::visitPacks<Native::size(), true>(box, [&]<int width>(auto const& index) {
        if constexpr (width == 1) {
            body.template operator()<Scalar>(index);
        } else {
            body.template operator()<Native>(index);
        }
    });
}
#endif
