// Static root maps. Integer connectivity and solution components live outside the chart.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numbers>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <type_traits>
#include <variant>

namespace coord {

using RootId = std::uint32_t;

template <int D>
using Point = std::array<double, static_cast<std::size_t>(D)>;

template <int D>
using Matrix = std::array<Point<D>, D>;

enum class Chart : std::uint8_t { affine, stretch, warp, annulus, wedge, shell };
enum class Boundary : std::uint8_t { regular, axis, pole, infinity };

// Reject named degeneracies at configuration time. No limiting operator exists in v1.
inline void requireRegular(Boundary entity) {
    if (entity != Boundary::regular) {
        throw std::invalid_argument("Mapped geometry v1 requires a regular boundary");
    }
}

namespace geometry_detail {

    inline constexpr double pi = std::numbers::pi;
    inline constexpr double tolerance = 64 * std::numeric_limits<double>::epsilon();

    inline void require(bool valid, char const* message) {
        if (!valid) {
            throw std::invalid_argument(message);
        }
    }

    struct Interval {
        double center;
        double half;

        bool operator==(Interval const& other) const = default;

        double map(double t) const {
            return center + half * t;
        }
        double unmap(double x) const {
            return (x - center) / half;
        }
    };

    inline Interval interval(double lower, double upper) {
        require(std::isfinite(lower) && std::isfinite(upper) && lower < upper,
            "Expected finite increasing bounds");
        double const center = std::midpoint(lower, upper);
        double const half = 0.5 * upper - 0.5 * lower;
        require(lower < center && center < upper && half > 0, "Unresolvable interval");
        return {center, half};
    }

    template <int D>
    struct Sample {
        Point<D> x;
        Matrix<D> A{};
    };

    template <int D>
    struct Affine {
        std::array<Interval, D> axes;
        static constexpr Chart kind = Chart::affine;

        bool operator==(Affine const& other) const = default;

        Sample<D> map(Point<D> const& q) const {
            Sample<D> result;
            for (int i = 0; i < D; ++i) {
                result.x[i] = axes[i].map(q[i]);
                result.A[i][i] = axes[i].half;
            }
            return result;
        }

        Point<D> unmap(Point<D> const& x) const {
            Point<D> q;
            for (int i = 0; i < D; ++i) {
                q[i] = axes[i].unmap(x[i]);
            }
            return q;
        }
    };

    struct Stretch {
        Interval axis;
        double bend;
        static constexpr Chart kind = Chart::stretch;

        bool operator==(Stretch const& other) const = default;

        Sample<1> map(Point<1> const& q) const {
            double const t = q[0];
            return {{axis.map(t + bend * (1 - t * t))}, {{{axis.half * (1 - 2 * bend * t)}}}};
        }

        Point<1> unmap(Point<1> const& x) const {
            double const y = axis.unmap(x[0]);
            if (std::abs(y) >= 1) {
                return {y};
            }
            // Rationalized quadratic root, including the affine limit.
            double const z = y - bend;
            return {2 * z / (1 + std::sqrt(1 - 4 * bend * z))};
        }
    };

    // Logical angle -1 and +1 represent the same ray. Preserve the seam exactly.
    inline double sine(double t) {
        return std::abs(t) == 1 ? 0 : -std::sin(pi * t);
    }

    struct Warp {
        double amplitude;
        static constexpr Chart kind = Chart::warp;

        bool operator==(Warp const& other) const = default;

        Sample<2> map(Point<2> const& q) const {
            double const sx = sine(q[0]);
            double const sy = sine(q[1]);
            Sample<2> result;
            result.x = {0.5 * (q[0] + 1) + amplitude * sx * sy, 0.5 * (q[1] + 1)};
            result.A[0][0] = 0.5 - pi * amplitude * std::cos(pi * q[0]) * sy;
            result.A[0][1] = -pi * amplitude * sx * std::cos(pi * q[1]);
            result.A[1][1] = 0.5;
            return result;
        }

        Point<2> unmap(Point<2> const& x) const {
            double const target = 2 * x[0] - 1;
            double const v = 2 * x[1] - 1;
            double const scale = 2 * amplitude * sine(v);
            if (std::abs(target) >= 1 || scale == 0) {
                return {target, v};
            }
            // The first coordinate is strictly increasing for every fixed v.
            double lo = -1;
            double hi = 1;
            for (int k = 0; k < 56; ++k) {
                double const mid = (lo + hi) * 0.5;
                double const mapped = mid + scale * sine(mid);
                if (mapped == target || mid == lo || mid == hi) {
                    return {mid, v};
                }
                (mapped < target ? lo : hi) = mid;
            }
            return {(lo + hi) * 0.5, v};
        }
    };

    template <int D>
    struct Annulus {
        double inner;
        double radialHalf;
        Interval z;
        static constexpr Chart kind = Chart::annulus;

        bool operator==(Annulus const& other) const = default;

        Sample<D> map(Point<D> const& q) const {
            // Anchor at the supplied inner radius to avoid cancellation at the hole.
            double const r = inner + radialHalf * (1 + q[0]);
            double const c = -std::cos(pi * q[1]);
            double const s = sine(q[1]);
            Sample<D> result;
            result.x[0] = r * c;
            result.x[1] = r * s;
            result.A[0][0] = radialHalf * c;
            result.A[1][0] = radialHalf * s;
            result.A[0][1] = -pi * result.x[1];
            result.A[1][1] = pi * result.x[0];
            if constexpr (D == 3) {
                result.x[2] = z.map(q[2]);
                result.A[2][2] = z.half;
            }
            return result;
        }

        std::optional<Point<D>> unmap(Point<D> const& x) const {
            // An absolute tolerance in q can span a small central hole. Check the
            // physical inner radius before the angle is evaluated on the axis.
            double const r = std::hypot(x[0], x[1]);
            if (r < inner * (1 - tolerance)) {
                return std::nullopt;
            }
            Point<D> q;
            q[0] = (r - inner) / radialHalf - 1;
            q[1] = std::atan2(-x[1], -x[0]) / pi;
            if constexpr (D == 3) {
                q[2] = z.unmap(x[2]);
            }
            return q;
        }
    };

    // Physical axes of (normal, tangent 1, tangent 2), signed and one-based.
    // In 2D and in an extrusion only the first four frames occur.
    inline constexpr std::int8_t frames[6][3] = {
        {1, 2, 3}, {-1, -2, 3}, {2, -1, 3}, {-2, 1, 3}, {3, 1, 2}, {-3, 1, -2}};

    template <int D>
    struct Wedge {
        double inner;
        double outer;
        Interval z;
        std::uint8_t orientation;
        int radialDimension;
        Chart kind;

        bool operator==(Wedge const& other) const = default;

        Sample<D> map(Point<D> const& q) const {
            auto const& frame = frames[orientation];
            double const s = (1 + q[0]) * 0.5;
            double norm2 = 1 + q[1] * q[1];
            if constexpr (D == 3) {
                if (radialDimension == 3) {
                    norm2 += q[2] * q[2];
                }
            }
            double const invNorm = 1 / std::sqrt(norm2);
            double const lo = kind == Chart::shell ? inner * invNorm : inner;
            double const hi = outer * invNorm;
            double const b = (1 - s) * lo + s * hi;
            double const curvature = -(kind == Chart::shell ? b : s * hi) / norm2;
            Sample<D> result;
            for (int j = 0; j < radialDimension; ++j) {
                int const a = std::abs(frame[j]) - 1;
                double const sign = frame[j] > 0 ? 1 : -1;
                double const ray = j == 0 ? sign : sign * q[j];
                result.x[a] = b * ray;
                result.A[a][0] = 0.5 * (hi - lo) * ray;
                for (int i = 1; i < radialDimension; ++i) {
                    result.A[a][i] = curvature * q[i] * ray + (i == j ? sign * b : 0);
                }
            }
            if constexpr (D == 3) {
                if (radialDimension == 2) {
                    result.x[2] = z.map(q[2]);
                    result.A[2][2] = z.half;
                }
            }
            return result;
        }

        std::optional<Point<D>> unmap(Point<D> const& x) const {
            auto const& frame = frames[orientation];
            auto const component = [&](int j) {
                return frame[j] > 0 ? x[frame[j] - 1] : -x[-frame[j] - 1];
            };
            double const b = component(0);
            if (b <= 0) {
                return std::nullopt;
            }
            Point<D> q;
            double norm2 = 1;
            for (int i = 1; i < radialDimension; ++i) {
                q[i] = component(i) / b;
                if (std::abs(q[i]) > 1 + tolerance) {
                    return std::nullopt;
                }
                norm2 += q[i] * q[i];
            }
            double const invNorm = 1 / std::sqrt(norm2);
            double const lo = kind == Chart::shell ? inner * invNorm : inner;
            // Logical tolerance alone can admit points inside a small core or shell hole.
            if (b < lo * (1 - tolerance)) {
                return std::nullopt;
            }
            q[0] = 2 * ((b - lo) / (outer * invNorm - lo)) - 1;
            if constexpr (D == 3) {
                if (radialDimension == 2) {
                    q[2] = z.unmap(x[2]);
                }
            }
            return q;
        }
    };

    template <int D>
    using Charts = std::conditional_t<D == 1, std::variant<Affine<1>, Stretch>,
        std::conditional_t<D == 2, std::variant<Affine<2>, Warp, Annulus<2>, Wedge<2>>,
            std::variant<Affine<3>, Annulus<3>, Wedge<3>>>>;

}    // namespace geometry_detail

// One immutable specification per root. A shell may reuse any frame with a new root ID.
template <int D>
class Root {
    static_assert(D >= 1 && D <= 3);
    using Interval = geometry_detail::Interval;

public:
    static constexpr unsigned version = 1;

    bool operator==(Root const& other) const = default;

    static Root affine(RootId id, Point<D> const& lower, Point<D> const& upper) {
        geometry_detail::Affine<D> map;
        for (int i = 0; i < D; ++i) {
            map.axes[i] = geometry_detail::interval(lower[i], upper[i]);
            checkScale(map.axes[i].half);
        }
        return {id, map};
    }

    static Root stretch(RootId id, double lo, double hi, double bend)
        requires(D == 1)
    {
        auto const axis = geometry_detail::interval(lo, hi);
        geometry_detail::require(std::abs(bend) < 0.5, "Nonmonotone line stretch");
        checkScale(axis.half * (1 - 2 * std::abs(bend)));
        return {id, geometry_detail::Stretch{axis, bend}};
    }

    static Root warp(RootId id, double amplitude = 0.05)
        requires(D == 2)
    {
        geometry_detail::require(2 * geometry_detail::pi * std::abs(amplitude) < 1,
            "Warp would have a singular or folded Jacobian");
        return {id, geometry_detail::Warp{amplitude}};
    }

    static Root annulus(RootId id, double inner, double outer)
        requires(D == 2)
    {
        return polar(id, inner, outer, {});
    }

    static Root annulus(RootId id, double inner, double outer, double zLow, double zHigh)
        requires(D == 3)
    {
        return polar(id, inner, outer, geometry_detail::interval(zLow, zHigh));
    }

    static Root disk(RootId id, double a, double radius)
        requires(D == 2)
    {
        return coreWedge(id, a, radius, 2, {});
    }

    static Root cylinder(RootId id, double a, double radius, double zLow, double zHigh)
        requires(D == 3)
    {
        return coreWedge(id, a, radius, 2, geometry_detail::interval(zLow, zHigh));
    }

    static Root ball(RootId id, double a, double radius)
        requires(D == 3)
    {
        return coreWedge(id, a, radius, 3, {});
    }

    static Root shell(RootId id, double inner, double outer, int wedge)
        requires(D == 3)
    {
        geometry_detail::require(wedge >= 1 && wedge <= 6, "Invalid shell orientation");
        checkScale(inner);
        checkScale(outer);
        geometry_detail::require(outer - inner > geometry_detail::tolerance * outer,
            "Shell requires separated positive radii");
        return {id,
            geometry_detail::Wedge<D>{
                inner, outer, {}, static_cast<std::uint8_t>(wedge - 1), 3, Chart::shell}};
    }

    RootId id() const {
        return id_;
    }

    Chart kind() const {
        return std::visit([](auto const& chart) { return chart.kind; }, chart_);
    }

    geometry_detail::Sample<D> map(Point<D> const& q) const {
        return std::visit([&](auto const& chart) { return chart.map(q); }, chart_);
    }

    std::optional<Point<D>> unmap(Point<D> const& x) const {
        return std::visit(
            [&](auto const& chart) -> std::optional<Point<D>> { return chart.unmap(x); }, chart_);
    }

private:
    RootId id_;
    geometry_detail::Charts<D> chart_;

    Root(RootId id, geometry_detail::Charts<D> chart)
      : id_(id)
      , chart_(chart) {}

    // Leave exponent headroom for products of D derivatives and subsequent leaf scaling.
    static void checkScale(double scale) {
        constexpr int exponent = std::numeric_limits<double>::max_exponent / D - 64;
        geometry_detail::require(
            scale >= std::ldexp(1., -exponent) && scale <= std::ldexp(1., exponent),
            "Geometry scale out of range");
    }

    static Root polar(RootId id, double inner, double outer, Interval z) {
        auto const radius = geometry_detail::interval(inner, outer);
        checkScale(inner);
        checkScale(outer);
        checkScale(radius.half);
        if constexpr (D == 3) {
            checkScale(z.half);
        }
        return {id, geometry_detail::Annulus<D>{inner, radius.half, z}};
    }

    static Root coreWedge(RootId id, double a, double radius, int axes, Interval z) {
        checkScale(a);
        checkScale(radius);
        if (axes == 2 && D == 3) {
            checkScale(z.half);
        }
        geometry_detail::require(id <= static_cast<RootId>(2 * axes), "Invalid core/wedge ID");
        double const gap = radius / std::sqrt(double(axes)) - a;
        geometry_detail::require(
            gap > geometry_detail::tolerance * radius, "Wedge must clear all core corners");
        if (id == 0) {
            geometry_detail::Affine<D> core;
            core.axes.fill({0, a});
            if (axes == 2 && D == 3) {
                core.axes[2] = z;
            }
            return {id, core};
        }
        return {id,
            geometry_detail::Wedge<D>{
                a, radius, z, static_cast<std::uint8_t>(id - 1), axes, Chart::wedge}};
    }
};

}    // namespace coord
