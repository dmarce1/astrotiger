// Static regular 3D charts, with FO-CCZ4 and Valencia fields in the physical basis.
#pragma once

#include <cmath>
#include <cstddef>
#include <stdexcept>

#include "coord/geometry.hpp"
#include "fo_ccz4_metric.hpp"

namespace coord::relativity {

// Only the leading (derivative) index transforms. No second 3 x 58 buffer.
inline void physicalGradient(Metric<3> const &map, fo_ccz4::Gradient &du) {
    for (std::size_t f = 0; f < du[0].size(); ++f) {
        auto const d = map.gradient({du[0][f], du[1][f], du[2][f]});
        for (int a = 0; a < 3; ++a) du[a][f] = d[a];
    }
}

// Spatial contravariant components in the leaf chart, including shift.
inline Point<3> chartVector(Metric<3> const &map, Point<3> const &v) {
    Point<3> result{};
    double const invJ = 1 / map.J;
    for (int i = 0; i < 3; ++i) {
        for (int a = 0; a < 3; ++a) result[i] += map.G[i][a] * v[a];
        result[i] *= invJ;
    }
    return result;
}

// For all five conserved Valencia components, which already contain sqrt(det gamma).
inline double densitizedWeight(Metric<3> const &map, double weight) {
    return weight * map.J;
}

struct Surface {
    Point<3> normal;    // Outward unit covector, still in the physical basis.
    double area;        // Proper area per unit tangential reference measure.
};

class Slice {
    fo_ccz4::Metric conformal_;
    double phi2_;
    double volume_;

public:
    double const lapse;
    Point<3> const shift;

    explicit Slice(fo_ccz4::State const &u)
      : conformal_(u)
      , lapse(std::exp(u[fo_ccz4::logAlpha]))
      , shift{u[fo_ccz4::beta], u[fo_ccz4::beta + 1], u[fo_ccz4::beta + 2]} {
        for (double component : shift)
            if (!std::isfinite(component)) throw std::domain_error("Nonfinite shift");
        // As in valencia::Point, predictors need not have det(tilde gamma) = 1.
        double const phi = std::exp(u[fo_ccz4::logPhi]);
        phi2_ = phi * phi;
        volume_ = std::sqrt(conformal_.det) / (phi2_ * phi);
        if (!(lapse > 0 && std::isfinite(lapse) && volume_ > 0 && std::isfinite(volume_))) {
            throw std::domain_error("Invalid physical lapse or spatial volume");
        }
    }

    // For undensitized spatial scalars. Multiply by lapse for spacetime measure per dt.
    double properWeight(Metric<3> const &map, double weight) const {
        return weight * map.properVolumeDensity(volume_);
    }

    Surface surface(FacePoint<3> const &face) const {
        auto n = face.area;
        double norm2 = 0;
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) norm2 += n[i] * conformal_.inv[i][j] * n[j];
        }
        double const norm = std::sqrt(phi2_ * norm2);
        double const area = volume_ * norm;
        if (!(area > 0 && std::isfinite(area))) throw std::domain_error("Invalid proper face area");
        double const invNorm = 1 / norm;
        for (double &v : n) v *= invNorm;
        return {n, area};
    }

    // Covariant spacetime components with time first and signature (-,+,+,+).
    Matrix<4> spacetime(Metric<3> const &map) const {
        auto const spatial = map.pullback(conformal_.g);
        auto const beta = chartVector(map, shift);
        double const scale = 1 / phi2_;
        Matrix<4> g{};
        g[0][0] = -lapse * lapse;
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                g[i + 1][j + 1] = scale * spatial[i][j];
                g[0][i + 1] += g[i + 1][j + 1] * beta[j];
            }
            g[i + 1][0] = g[0][i + 1];
            g[0][0] += g[0][i + 1] * beta[i];
        }
        return g;
    }
};

}    // namespace coord::relativity
