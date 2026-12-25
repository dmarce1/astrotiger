#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include "gravity_boundary.hpp"

namespace gravity::detail {
namespace {

    using Point = std::array<double, 3>;
    using Moment = std::array<double, 2>;

    double radius2(Point const &x) {
        return x[0] * x[0] + x[1] * x[1] + x[2] * x[2];
    }

    // Real and imaginary parts of r^l P_l^m(cos theta) exp(i m phi).
    // Omit the Condon-Shortley phase on both sides of the addition theorem.
    void harmonics(Point const &x, int degree, auto &&visit) {
        double const r2 = radius2(x);
        double re = 1, im = 0;
        int index = 0;
        for (int m = 0; m <= degree; ++m) {
            double prev = 0, p = 1;
            for (int l = m; l <= degree; ++l) {
                visit(index++, p * re, p * im);
                double const next = ((2 * l + 1) * x[2] * p - (l + m) * r2 * prev) / (l + 1 - m);
                prev = p;
                p = next;
            }
            double const newRe = (2 * m + 1) * (x[0] * re - x[1] * im);
            im = (2 * m + 1) * (x[1] * re + x[0] * im);
            re = newRe;
        }
    }

    // Index in the m-major traversal of harmonics().
    int index(int degree, int l, int m) {
        return l + m * (2 * degree + 1 - m) / 2;
    }

    // For an irregular harmonic S(l,m) with the phase convention above,
    // (Dx+iDy) S = -S(l+1,m+1), Dz S = -(l-m+1) S(l+1,m).
    // (Dx-iDy) S = (l-m+1)(l-m+2) S(l+1,m-1) for m>0. For m=0
    // use the conjugate of the raising relation. A pair (a,b) multiplies
    // the harmonic as Re[(a-i b) S]. Visit high l first to shift in place.
    void differentiate(std::span<Moment> terms, int degree, int low, int high, int axis) {
        auto const at = [&](int l, int m) -> Moment & { return terms[index(degree, l, m)]; };
        for (int l = high; l >= low; --l) {
            for (int m = 0; m <= l; ++m) {
                auto const [a, b] = at(l, m);
                at(l, m) = {};
                double const k = l - m + 1;
                if (axis == 2) {
                    at(l + 1, m) = {-k * a, -k * b};
                    continue;
                }
                double const re = axis == 0 ? a : b;
                double const im = axis == 0 ? b : -a;
                double const factor = (axis == 0 ? -1. : 1.) * (m == 0 ? 1. : 0.5);
                auto &upper = at(l + 1, m + 1);
                upper[0] += factor * re;
                upper[1] += factor * im;
                if (m > 0) {
                    auto &lower = at(l + 1, m - 1);
                    double const weight = 0.5 * k * (k + 1);
                    lower[0] += weight * re;
                    if (m > 1)
                        lower[1] += weight * im;    // S(l,0) is real.
                }
            }
        }
    }

    double coordinate(int i, int n) {
        return (i + 0.5) / n - 0.5;
    }

    void fillGhosts(Mesh &mesh, std::span<Moment const> moments, int degree, bool edges) {
        int const n = mesh.n;
        for (int layer = 0; layer < mesh.layers; ++layer) {
            for (int f = 0; f < 6; ++f) {
                int const d = f / 2;
                Point x;
                x[d] = coordinate(f % 2 ? n + layer : -1 - layer, n);
                // Hermite cells need one complete ghost shell. Assign each
                // edge and corner to its lowest-numbered exterior axis.
                int const rows = edges && layer == 0 && d < 2;
                int const cols = edges && layer == 0 && d == 0;
                for (int i = -rows; i < n + rows; ++i) {
                    x[(d + 1) % 3] = coordinate(i, n);
                    for (int j = -cols; j < n + cols; ++j) {
                        x[(d + 2) % 3] = coordinate(j, n);
                        // Evaluating regular polynomials at x/r^2 gives r^-l.
                        double const inv = 1 / radius2(x);
                        Point const y{x[0] * inv, x[1] * inv, x[2] * inv};
                        double phi = 0;
                        harmonics(y, degree, [&](int a, double re, double im) {
                            phi += moments[a][0] * re + moments[a][1] * im;
                        });
                        mesh.phi[mesh.face(f, i, j, -layer)] = phi * std::sqrt(inv);
                    }
                }
            }
        }
    }

    MultipoleMoments gridMoments(int n, std::span<double const> source, int degree) {
        if (n < 1 || source.size() != std::size_t(n) * n * n)
            throw std::invalid_argument("Invalid multipole source extent");
        MultipoleMoments raw(degree);
        std::size_t cell = 0;
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
                for (int k = 0; k < n; ++k) {
                    double const b = source[cell++];
                    if (b != 0)
                        raw.add({coordinate(i, n), coordinate(j, n), coordinate(k, n)}, b);
                }
        return raw;
    }

}    // namespace
}    // namespace gravity::detail

namespace gravity {

MultipoleMoments::MultipoleMoments(int degree)
  : degree_(degree) {
    if (degree < 0 || degree > 16)
        throw std::invalid_argument("Gravity multipole degree must be in [0,16]");
    terms_.resize((degree + 1) * (degree + 2) / 2);
}

void MultipoleMoments::add(std::array<double, 3> const &x, double b) {
    if (b == 0)
        return;
    maxRadius2_ = std::max(maxRadius2_, detail::radius2(x));
    detail::harmonics(x, degree_, [&](int a, double re, double im) {
        terms_[a][0] += b * re;
        terms_[a][1] += b * im;
    });
}

namespace detail {

    Multipoles::Multipoles(int width, std::span<double const> source, int degree)
      : Multipoles(width, gridMoments(width, source, degree), degree, 1.) {}

    Multipoles::Multipoles(int n, MultipoleMoments &&raw, int degree, double scale)
      : width_(n)
      , degree_(degree)
      , moments_(std::move(raw.terms_)) {
        if (raw.degree_ != degree || moments_.empty())
            throw std::invalid_argument("Mismatched multipole moments");
        auto const coord = [n](int i) { return coordinate(i, n); };
        outside_ = raw.maxRadius2_ >= coord(n) * coord(n) + 2 * coord(n / 2) * coord(n / 2);

        // Fold (2-delta_m0) (l-m)!/(l+m)! into each moment only once.
        int a = 0;
        for (int m = 0; m <= degree; ++m) {
            // Absorb the factor of two into the denominator before scaling.
            double factor = scale / ((m ? 2.0 : 4.0) * std::numbers::pi * n);
            for (int k = 2; k <= 2 * m; ++k) {
                factor /= k;
            }
            for (int l = m; l <= degree; ++l) {
                moments_[a][0] *= factor;
                moments_[a++][1] *= factor;
                factor *= double(l + 1 - m) / (l + 1 + m);
            }
        }
    }

    void Multipoles::fill(Mesh &mesh, std::array<int, 3> derivative, double length) const {
        if (mesh.n != width_ || !(length > 0 && std::isfinite(length)))
            throw std::invalid_argument("Invalid multipole target mesh");
        int degree = degree_;
        for (int order : derivative) {
            if (order < 0 || order > 3)
                throw std::invalid_argument(
                    "Expected multipole derivative order 0 through 3 per axis");
            degree += order;
        }
        if (degree == degree_) {
            fillGhosts(mesh, moments_, degree_, true);
            return;
        }

        // One triangular buffer suffices for every intermediate derivative.
        std::vector<Moment> terms((degree + 1) * (degree + 2) / 2);
        int a = 0;
        for (int m = 0; m <= degree_; ++m)
            for (int l = m; l <= degree_; ++l)
                terms[index(degree, l, m)] = moments_[a++];
        int count = 0;
        double scale = 1;
        for (int axis = 0; axis < 3; ++axis) {
            for (int j = 0; j < derivative[axis]; ++j) {
                differentiate(terms, degree, count, degree_ + count, axis);
                ++count;
                scale /= length;
            }
        }
        for (auto &term : terms) {
            term[0] *= scale;
            term[1] *= scale;
        }
        fillGhosts(mesh, terms, degree, true);
    }

    bool multipole(Mesh &mesh, std::span<double const> source, int degree) {
        Multipoles const expansion(mesh.n, source, degree);
        fillGhosts(mesh, expansion.moments_, degree, false);
        return expansion.outside();
    }

}    // namespace detail
}    // namespace gravity
