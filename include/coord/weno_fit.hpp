// Physical, conservative CWENO reconstruction on a compact donor stencil.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <span>
#include <stdexcept>
#include <vector>

#include "coord/modal.hpp"
#include <weno.hpp>

namespace coord::weno {

using forest::Index;

// Store centered moments, avoiding subtraction of large global second moments.
template <int D>
struct Moments {
    static_assert(1 <= D && D <= 3);
    static constexpr int pairs = D * (D + 1) / 2;
    static constexpr int count = D + pairs;
    using Row = std::array<double, count>;
    Point<D> center;
    std::array<double, pairs> covariance;
    double volume;

    // sample(t) returns physical x and the full positive leaf Jacobian J.
    static Moments integrate(modal::detail::Rule rule, auto const &sample) {
        auto const origin = sample(Point<D>{}).x;
        std::array<long double, count> sums{};
        long double v = 0;
        modal::detail::integrate<D>(rule, [&](Point<D> const &t, double w) {
            auto const g = sample(t);
            double const dv = w * g.J;
            v += dv;
            for (int a = 0, k = D; a < D; ++a) {
                double const dx = dv * (g.x[a] - origin[a]);
                sums[a] += dx;
                for (int b = 0; b <= a; ++b) sums[k++] += dx * (g.x[b] - origin[b]);
            }
        });
        if (!(v > 0)) throw std::domain_error("Nonpositive WENO volume");
        Moments m;
        m.volume = static_cast<double>(v);
        for (int a = 0, k = 0; a < D; ++a) {
            double const dx = static_cast<double>(sums[a] / v);
            m.center[a] = origin[a] + dx;
            for (int b = 0; b <= a; ++b, ++k)
                m.covariance[k] = static_cast<double>((sums[D + k] - dx * sums[b]) / v);
        }
        return m;
    }

    static Moments cell(Root<D> const &root, forest::Leaf<D> const &leaf) {
        auto const box = forest::bounds(leaf);
        return integrate(modal::detail::rule<3>(root.kind(), leaf.level),
            [&](Point<D> const &t) { return evaluate(root, box, t); });
    }

    double inverseWidth() const {
        if (!(volume > 0 && std::isfinite(volume)))
            throw std::invalid_argument("Invalid WENO target volume");
        if constexpr (D == 1) return 1 / volume;
        if constexpr (D == 2) return 1 / std::sqrt(volume);
        return 1 / std::cbrt(volume);
    }

    // Physical monomials about this centroid with their target means removed.
    // A point is the zero-covariance case of a donor average.
    Row basis(Moments const &donor, double inverse) const {
        Row r;
        for (int a = 0, k = 0; a < D; ++a) {
            r[a] = (donor.center[a] - center[a]) * inverse;
            for (int b = 0; b <= a; ++b, ++k)
                r[D + k] = r[a] * r[b] + (donor.covariance[k] - covariance[k]) * inverse * inverse;
        }
        return r;
    }
};

template <int D, class State>
struct Polynomial {
    using Geometry = Moments<D>;
    State mean;
    std::array<State, Geometry::count> coefficient{};
    double inverse;

    State average(Geometry const &target, Geometry const &part) const {
        auto const r = target.basis(part, inverse);
        State u = mean;
        for (int k = 0; k < Geometry::count; ++k) modal::detail::add(u, r[k], coefficient[k]);
        return u;
    }

    State value(Geometry const &target, Point<D> const &x) const {
        return average(target, Geometry{x, {}, 0});
    }
};

template <int D>
class Fit {
    using Geometry = Moments<D>;
    using Row = typename Geometry::Row;
    static constexpr int K = Geometry::count;

public:
    // Include one displaced peer per mortar tile and reachable edge/corner cells.
    struct Donor {
        Index index;
        Geometry moments;
        int face = -1;    // Direct face in the target frame or -1 for farther donors.
    };
    static constexpr int capacity = D == 1 ? 4 : D == 2 ? 16 : 40;

    Fit(Geometry const &target, std::span<Donor const> donors, double h)
      : inverse_(target.inverseWidth())
      , epsilon_(std::max(h * h, std::numeric_limits<double>::epsilon())) {
        if (!(h > 0 && std::isfinite(epsilon_))) throw std::invalid_argument("Invalid WENO width");
        if (donors.size() > capacity) throw std::invalid_argument("Oversized WENO stencil");
        std::array<int, 2 * D> face;
        face.fill(-1);
        rows_.reserve(donors.size());
        for (auto const &donor : donors) {
            auto r = target.basis(donor.moments, inverse_);
            double const d2 = normSquared(r);
            if (!(d2 > 0)) continue;
            // Localize the least-squares norm and keep the matrix dimensionless.
            double const weight = 1 / d2;
            int const f = donor.face;
            if (f >= 2 * D) throw std::invalid_argument("Invalid WENO donor face");
            if (f >= 0 && (face[f] < 0 || rows_[face[f]].weight < weight))
                face[f] = static_cast<int>(rows_.size());
            rows_.push_back({r, weight, donor.index});
        }
        int candidates = 1;
        for (int d = 0; d < D; ++d)
            candidates *= int(face[2 * d] >= 0) + int(face[2 * d + 1] >= 0);
        linear_.reserve(candidates);
        for (int bits = 0; bits < (1 << D); ++bits) addLinear(face, bits);
        for (auto &r : rows_)
            for (double &a : r.a) a *= r.weight;
        factor();
    }

    int rank() const { return rank_; }
    double condition() const { return condition_; }
    bool fallback() const {
        return rows_.size() <= K || !(condition_ <= maxCondition) || linear_.empty();
    }
    std::size_t donors() const { return rows_.size(); }

    template <class State>
    Polynomial<D, State> reconstruct(State const &mean, auto const &get) const {
        Polynomial<D, State> p{mean, {}, inverse_};
        if (fallback()) return p;
        int const n = static_cast<int>(rows_.size());
        for (std::size_t f = 0; f < mean.size(); ++f) {
            std::array<double, capacity> b;
            double scale = std::abs(mean[f]);
            bool constant = true;
            for (int i = 0; i < n; ++i) {
                b[i] = get(rows_[i].index)[f];
                scale = std::max(scale, std::abs(b[i]));
                constant &= b[i] == mean[f];
            }
            if (constant) continue;
            if (scale > std::numeric_limits<double>::max() / 2 ||
                scale < std::numeric_limits<double>::min()) {
                for (int i = 0; i < n; ++i) b[i] = b[i] / scale - mean[f] / scale;
            } else {
                double const inv = 1 / scale;
                for (int i = 0; i < n; ++i) b[i] = (b[i] - mean[f]) * inv;
            }
            std::array<Point<D>, 1 << D> slopes{};
            int j = 0;
            for (auto const &l : linear_) {
                for (int a = 0; a < D; ++a)
                    for (int d = 0; d < D; ++d) slopes[j][a] += l.inverse[a][d] * b[l.row[d]];
                ++j;
            }
            for (int i = 0; i < n; ++i) b[i] *= rows_[i].weight;
            Row c = solve(b);
            // The QR tail is zero for a compatible quadratic, including mixed terms.
            double tau = 0;
            for (int i = K; i < n; ++i) tau += b[i] * b[i];
            double beta = normSquared(c);
            for (int a = 0, k = D; a < D; ++a)
                for (int d = 0; d <= a; ++d, ++k) beta += (a == d ? 4 : 2) * c[k] * c[k];
            // CWENOZ with central linear weight 3/4, eliminating the auxiliary
            // polynomial exactly as in the Cartesian high-order reconstruction.
            double const z = ::weno::detail::zWeight(tau, beta, epsilon_);
            double sum = 4 * j * z;
            for (double &v : c) v *= sum;
            for (int l = 0; l < j; ++l) {
                double const delta = ::weno::detail::zWeight(tau, normSquared(slopes[l]), epsilon_) - z;
                sum += delta;
                for (int a = 0; a < D; ++a) c[a] += delta * slopes[l][a];
            }
            for (int k = 0; k < K; ++k) p.coefficient[k][f] = (c[k] / sum) * scale;
        }
        return p;
    }

private:
    struct Equation {
        Row a;
        double weight;
        Index index;
    };
    struct Linear {
        Matrix<D> inverse;
        std::array<int, D> row;
    };
    std::vector<Equation> rows_;
    std::vector<Linear> linear_;
    Row reflector_{};
    std::array<int, K> permutation_{};
    double inverse_, epsilon_;
    int rank_ = 0;
    double condition_ = std::numeric_limits<double>::infinity();
    static constexpr double maxCondition = 1.e6;

    static double normSquared(auto const &r) {
        double sum = 0;
        for (int a = 0; a < D; ++a) sum += r[a] * r[a];
        return sum;
    }

    static double infinityNorm(auto const &matrix) {
        double norm = 0;
        for (auto const &row : matrix) {
            double sum = 0;
            for (double x : row) sum += std::abs(x);
            norm = std::max(norm, sum);
        }
        return norm;
    }

    void addLinear(std::array<int, 2 * D> const &face, int bits) {
        Linear l;
        Matrix<D> a;
        for (int d = 0; d < D; ++d) {
            l.row[d] = face[2 * d + ((bits >> d) & 1)];
            if (l.row[d] < 0) return;
            std::copy_n(rows_[l.row[d]].a.begin(), D, a[d].begin());
        }
        for (int d = 0; d < D; ++d) l.inverse[d] = geometry_detail::cofactor<D>(a, d);
        double det = 0;
        for (int d = 0; d < D; ++d) det += a[d][0] * l.inverse[0][d];
        if (!(std::abs(det) * maxCondition > infinityNorm(a) * infinityNorm(l.inverse))) return;
        for (auto &row : l.inverse)
            for (double &x : row) x /= det;
        linear_.push_back(l);
    }

    // Column-pivoted Householder QR. R shares storage with the reflectors.
    // No normal equations or dense orthogonal matrix.
    void factor() {
        int const n = static_cast<int>(rows_.size());
        for (int k = 0; k < K; ++k) permutation_[k] = k;
        for (int k = 0; k < K; ++k) {
            int pivot = k;
            double best = 0;
            for (int j = k; j < K; ++j) {
                double norm = 0;
                for (int i = k; i < n; ++i) norm += rows_[i].a[j] * rows_[i].a[j];
                if (norm > best) {
                    best = norm;
                    pivot = j;
                }
            }
            double const length = std::sqrt(best);
            if (!(length > 0) || (k && length <= n * std::numeric_limits<double>::epsilon() *
                    std::abs(rows_[0].a[0]))) return;
            ++rank_;
            if (pivot != k) {
                for (auto &row : rows_) std::swap(row.a[k], row.a[pivot]);
                std::swap(permutation_[k], permutation_[pivot]);
            }
            double &diag = rows_[k].a[k];
            double const r = -std::copysign(length, diag);
            reflector_[k] = 1 - diag / r;
            for (int i = k + 1; i < n; ++i) rows_[i].a[k] /= diag - r;
            diag = r;
            for (int j = k + 1; j < K; ++j) {
                double dot = rows_[k].a[j];
                for (int i = k + 1; i < n; ++i) dot += rows_[i].a[k] * rows_[i].a[j];
                dot *= reflector_[k];
                rows_[k].a[j] -= dot;
                for (int i = k + 1; i < n; ++i) rows_[i].a[j] -= rows_[i].a[k] * dot;
            }
        }
        std::array<Row, K> inverse{};
        double norm = 0;
        for (int i = K - 1; i >= 0; --i) {
            double sum = 0;
            for (int j = i; j < K; ++j) {
                sum += std::abs(rows_[i].a[j]);
                double entry = i == j;
                for (int k = i + 1; k <= j; ++k) entry -= rows_[i].a[k] * inverse[k][j];
                inverse[i][j] = entry / rows_[i].a[i];
            }
            norm = std::max(norm, sum);
        }
        condition_ = norm * infinityNorm(inverse);
    }

    Row solve(std::array<double, capacity> &b) const {
        int const n = static_cast<int>(rows_.size());
        for (int k = 0; k < K; ++k) {
            double dot = b[k];
            for (int i = k + 1; i < n; ++i) dot += rows_[i].a[k] * b[i];
            dot *= reflector_[k];
            b[k] -= dot;
            for (int i = k + 1; i < n; ++i) b[i] -= rows_[i].a[k] * dot;
        }
        Row c;
        for (int k = K - 1; k >= 0; --k) {
            double v = b[k];
            for (int j = k + 1; j < K; ++j) v -= rows_[k].a[j] * c[permutation_[j]];
            c[permutation_[k]] = v / rows_[k].a[k];
        }
        return c;
    }
};

}    // namespace coord::weno
