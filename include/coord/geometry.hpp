// Analytical geometry on a leaf. These are not discrete DG or finite-volume metrics.
#pragma once

#include <algorithm>
#include <cassert>
#include <cmath>
#include <numeric>
#include <optional>

#include "coord/geometry_charts.hpp"

namespace coord {

template <int D>
struct Bounds {
    static_assert(D >= 1 && D <= 3);
    Point<D> const lower;
    Point<D> const upper;

    Bounds()
      : lower(filled(-1))
      , upper(filled(1)) {}

    Bounds(Point<D> const& lo, Point<D> const& hi)
      : lower(lo)
      , upper(hi) {
        for (int i = 0; i < D; ++i) {
            geometry_detail::require(lo[i] >= -1 && hi[i] <= 1 && hi[i] - lo[i] >= 0x1p-52,
                "Expected resolvable leaf bounds inside [-1,1]");
        }
    }

    double half(int i) const {
        return 0.5 * (upper[i] - lower[i]);
    }

    Point<D> logical(Point<D> const& t) const {
        Point<D> q;
        for (int i = 0; i < D; ++i) {
            assert(std::abs(t[i]) <= 1);
            q[i] = std::midpoint(lower[i], upper[i]) + half(i) * t[i];
        }
        return q;
    }

private:
    static constexpr Point<D> filled(double x) {
        Point<D> p;
        p.fill(x);
        return p;
    }
};

namespace geometry_detail {

    // Row i of J A^-1. Cyclic cross products include the orientation of the reference box.
    template <int D>
    Point<D> cofactor(Matrix<D> const& A, int i) {
        if constexpr (D == 1) {
            return {1};
        } else if constexpr (D == 2) {
            return i == 0 ? Point<2>{A[1][1], -A[0][1]} : Point<2>{-A[1][0], A[0][0]};
        } else {
            int const j = (i + 1) % 3;
            int const k = (i + 2) % 3;
            return {A[1][j] * A[2][k] - A[2][j] * A[1][k], A[2][j] * A[0][k] - A[0][j] * A[2][k],
                A[0][j] * A[1][k] - A[1][j] * A[0][k]};
        }
    }

    template <int D>
    Sample<D> sample(Root<D> const& root, Bounds<D> const& bounds, Point<D> const& t) {
        auto result = root.map(bounds.logical(t));
        for (int i = 0; i < D; ++i) {
            double const h = bounds.half(i);
            for (int a = 0; a < D; ++a) {
                result.A[a][i] *= h;
            }
        }
        return result;
    }

    template <int D>
    double magnitude(Point<D> const& p) {
        if constexpr (D == 1) {
            return std::abs(p[0]);
        } else if constexpr (D == 2) {
            return std::hypot(p[0], p[1]);
        } else {
            return std::hypot(p[0], p[1], p[2]);
        }
    }

}    // namespace geometry_detail

template <int D>
struct Metric {
    Point<D> x;
    Matrix<D> A;    // A[a][i] = dx_a/dt_i, with t local to this leaf
    double J;
    Matrix<D> G;    // G[i][a] = J dt_i/dx_a

    Point<D> gradient(Point<D> const& logicalGradient) const {
        Point<D> result{};
        double const invJ = 1 / J;
        for (int i = 0; i < D; ++i) {
            double const factor = invJ * logicalGradient[i];
            for (int a = 0; a < D; ++a) {
                result[a] += factor * G[i][a];
            }
        }
        return result;
    }

    // Multiply a physical normal speed by this factor to obtain a reference speed.
    double inverseNormalScale(int i) const {
        assert(i >= 0 && i < D);
        return geometry_detail::magnitude<D>(G[i]) / J;
    }

    Matrix<D> pullback(Matrix<D> const& gamma) const {
        Matrix<D> result{};
        for (int i = 0; i < D; ++i) {
            Point<D> column{};
            for (int a = 0; a < D; ++a) {
                for (int b = 0; b < D; ++b) {
                    column[a] += gamma[a][b] * A[b][i];
                }
            }
            for (int j = 0; j < D; ++j) {
                for (int a = 0; a < D; ++a) {
                    result[j][i] += A[a][j] * column[a];
                }
            }
        }
        return result;
    }

    double properVolumeDensity(double physicalSqrtDetGamma) const {
        return J * physicalSqrtDetGamma;
    }
};

template <int D>
struct FacePoint {
    Point<D> x;
    Point<D> area;    // Outward, per unit local tangential reference measure.

    double measure() const {
        return geometry_detail::magnitude<D>(area);
    }

    Point<D> unitNormal() const {
        double const scale = 1 / measure();
        auto n = area;
        for (double& component : n) {
            component *= scale;
        }
        return n;
    }
};

template <int D>
Point<D> position(Root<D> const& root, Bounds<D> const& bounds, Point<D> const& t) {
    return root.map(bounds.logical(t)).x;
}

template <int D>
Metric<D> evaluate(Root<D> const& root, Bounds<D> const& bounds, Point<D> const& t) {
    auto const p = geometry_detail::sample(root, bounds, t);
    Metric<D> result{p.x, p.A, 0, {}};
    for (int i = 0; i < D; ++i) {
        result.G[i] = geometry_detail::cofactor<D>(p.A, i);
        result.J += p.A[i][0] * result.G[0][i];
    }
    assert(result.J > 0 && std::isfinite(result.J));
    return result;
}

template <int D>
FacePoint<D> facePoint(
    Root<D> const& root, Bounds<D> const& bounds, int face, Point<D - 1> const& u) {
    assert(face >= 0 && face < 2 * D);
    int const axis = face / 2;
    Point<D> t;
    for (int i = 0, j = 0; i < D; ++i) {
        t[i] = i == axis ? (face & 1 ? 1 : -1) : u[j++];
    }
    auto const p = geometry_detail::sample(root, bounds, t);
    auto area = geometry_detail::cofactor<D>(p.A, axis);
    if (!(face & 1)) {
        for (double& a : area) {
            a = -a;
        }
    }
    return {p.x, area};
}

template <int D>
std::optional<Point<D>> inverse(Root<D> const& root, Bounds<D> const& bounds, Point<D> const& x) {
    for (double a : x) {
        if (!std::isfinite(a)) {
            return std::nullopt;
        }
    }
    auto q = root.unmap(x);
    if (!q) {
        return std::nullopt;
    }
    if constexpr (D > 1) {
        if (root.kind() == Chart::annulus && std::abs((*q)[1]) == 1) {
            (*q)[1] = bounds.lower[1] == -1 ? -1 : 1;
        }
    }
    Point<D> t;
    for (int i = 0; i < D; ++i) {
        if (!((*q)[i] >= bounds.lower[i] - geometry_detail::tolerance &&
                (*q)[i] <= bounds.upper[i] + geometry_detail::tolerance)) {
            return std::nullopt;
        }
        double const center = std::midpoint(bounds.lower[i], bounds.upper[i]);
        t[i] = std::clamp(((*q)[i] - center) / bounds.half(i), -1., 1.);
    }
    return t;
}

}    // namespace coord
