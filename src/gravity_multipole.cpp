#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include "gravity_boundary.hpp"
#include "gravity_simd.hpp"

namespace gravity::detail {
namespace {

    using Moment = std::array<double, 2>;

    template <typename V>
    V radius2(std::array<V, 3> const &x) {
        return x[0] * x[0] + x[1] * x[1] + x[2] * x[2];
    }

    // Real and imaginary parts of r^l P_l^m(cos theta) exp(i m phi).
    // Omit the Condon-Shortley phase on both sides of the addition theorem.
    template <bool target = false, typename V>
    void harmonics(std::array<V, 3> const &x, int degree, auto &&visit) {
        V const r2 = radius2(x);
        V re = 1, im = 0;
        int index = 0;
        for (int m = 0; m <= degree; ++m) {
            V prev = 0, p = 1;
            int l = m;
            if constexpr (target) {
                // Ghost coordinates are bounded. Seed l=m+1 directly, avoiding
                // division by one. Keep a single accumulation site for sources.
                visit(index++, re, im);
                if (m == degree)
                    break;
                prev = 1;
                p = (2 * m + 1) * x[2];
                ++l;
            }
            for (; l <= degree; ++l) {
                visit(index++, p * re, p * im);
                if (l == degree)
                    break;
                V const next = ((2 * l + 1) * x[2] * p - (l + m) * r2 * prev) / (l + 1 - m);
                prev = p;
                p = next;
            }
            if (m == degree)
                break;
            // Both products must round before a complex component cancels.
            V const newRe = (2 * m + 1) * (x[0] * re - x[1] * im);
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

    template <typename V>
    V coordinates(int start, int n) {
        if constexpr (std::is_same_v<V, double>)
            return coordinate(start, n);
        else
            return V([&](auto lane) { return coordinate(start + int(lane), n); });
    }

    // Restrict each cyclic face to the targets owned by this x slab.
    void fillGhosts(auto &mesh, std::span<Moment const> moments, int degree, bool edges,
        int first = 0, int end = -1) {
        int const n = mesh.n;
        if (end < 0)
            end = n;
        if (first == end)
            return;
        for (int layer = 0; layer < mesh.layers; ++layer) {
            for (int f = 0; f < 6; ++f) {
                int const d = f / 2;
                if (d == 0 && (f == 0 ? first != 0 : end != n))
                    continue;
                double const normal = coordinate(f % 2 ? n + layer : -1 - layer, n);
                // Hermite cells need one complete ghost shell. Assign each
                // edge and corner to its lowest-numbered exterior axis.
                int const rows = edges && layer == 0 && d < 2;
                int const cols = edges && layer == 0 && d == 0;
                int const last = d == 2 ? end : n + rows;
                for (int i = d == 2 ? first : -rows; i < last; ++i) {
                    double const row = coordinate(i, n);
                    // All targets in the pack traverse the same coefficients.
                    // The last face index is contiguous only for x faces.
                    forRow(d == 1 ? first : -cols, d == 1 ? end : n + cols, [&]<typename V>(int j) {
                        using std::sqrt;
                        std::array<V, 3> x;
                        x[d] = normal;
                        x[(d + 1) % 3] = row;
                        x[(d + 2) % 3] = coordinates<V>(j, n);
                        // Evaluating regular polynomials at x/r^2 gives r^-l.
                        V const inv = 1 / radius2(x);
                        std::array<V, 3> const y{x[0] * inv, x[1] * inv, x[2] * inv};
                        V phi(0);
                        harmonics<true>(y, degree, [&](int a, V re, V im) {
                            phi += moments[a][0] * re + moments[a][1] * im;
                        });
                        V const value = phi * sqrt(inv);
                        auto *dst = [&] {
                            if constexpr (std::is_same_v<decltype(mesh), Mesh &>)
                                return mesh.phi.data() + mesh.face(f, i, j, -layer);
                            else
                                return mesh.face(f, i, j);
                        }();
                        if constexpr (!std::is_same_v<V, double>) {
                            auto const stride = mesh.stride[(d + 2) % 3];
                            for (std::size_t lane = 0; lane < V::size(); ++lane)
                                dst[lane * stride] = value[lane];
                        } else {
                            *dst = value;
                        }
                    });
                }
            }
        }
    }

}    // namespace

MultipoleMoments Multipoles::gridMoments(int n, std::span<double const> source, int degree) {
    if (n < 1 || source.size() != std::size_t(n) * n * n)
        throw std::invalid_argument("Invalid multipole source extent");
    MultipoleMoments raw(degree);
    accumulate(n, 0, source, raw);
    return raw;
}

void Multipoles::accumulate(int n, int first, std::span<double const> source, MultipoleMoments &raw) {
    int const degree = raw.degree_;
    int const count = int(source.size() / n / n);
    for (int i = first; i < first + count; ++i) {
        for (int j = 0; j < n; ++j) {
            auto const* row = source.data() + (std::size_t(i - first) * n + j) * n;
            forRow(0, n, [&]<typename V>(int k) {
                if constexpr (std::is_same_v<V, double>) {
                    raw.add({coordinate(i, n), coordinate(j, n), coordinate(k, n)}, row[k]);
                } else {
                    V const b = load<V>(row + k);
                    if (all_of(b == 0))
                        return;
                    std::array<V, 3> const x{coordinate(i, n), coordinate(j, n), coordinates<V>(k, n)};
                    V r2 = radius2(x);
                    where(b == 0, r2) = V(0);
                    raw.maxRadius2_ = std::max(raw.maxRadius2_, hmax(r2));
                    // Evaluate several recurrences at once, but accumulate
                    // each coefficient in the original source order.
                    harmonics(x, degree, [&](int a, V re, V im) {
                        re *= b;
                        im *= b;
                        auto &term = raw.terms_[a];
                        for (std::size_t lane = 0; lane < V::size(); ++lane) {
                            term[0] += re[lane];
                            term[1] += im[lane];
                        }
                    });
                }
            });
        }
    }
}

MultipoleMoments Multipoles::unpack(int degree, std::span<double const> wire) {
    MultipoleMoments raw(degree);
    if (wire.size() != 1 + std::size_t(degree + 1) * (degree + 1))
        throw std::invalid_argument("Invalid multipole packet size");
    raw.maxRadius2_ = wire.front();
    std::size_t next = 1;
    for (std::size_t a = 0; a < raw.terms_.size(); ++a) {
        raw.terms_[a][0] = wire[next++];
        if (a > std::size_t(degree))
            raw.terms_[a][1] = wire[next++];
    }
    return raw;
}

void Multipoles::appendSlab(int n, int first, std::span<double const> source, int degree,
    std::span<double> wire) {
    auto raw = unpack(degree, wire);
    accumulate(n, first, source, raw);
    wire.front() = raw.maxRadius2_;
    std::size_t next = 1;
    for (std::size_t a = 0; a < raw.terms_.size(); ++a) {
        wire[next++] = raw.terms_[a][0];
        if (a > std::size_t(degree))
            wire[next++] = raw.terms_[a][1];
    }
}

bool Multipoles::fillSlab(int n, int first, int count, int degree, std::span<double const> wire,
    std::span<double> phi, std::span<double> transverse) {
    struct Slab {
        int n, first, count;
        std::span<double> phi, sides;
        int layers = 1;
        std::array<std::size_t, 3> stride{std::size_t(n), 1, 1};

        double *face(int f, int i, int j) const {
            if (f < 2)
                return phi.data() + (std::size_t(f ? count + 1 : 0) * n + i) * n + j;
            auto *p = sides.data() + std::size_t(f - 2) * count * n;
            return f < 4 ? p + std::size_t(j - first) * n + i :
                           p + std::size_t(i - first) * n + j;
        }
    } slab{n, first, count, phi, transverse};
    Multipoles const expansion(n, unpack(degree, wire), degree, 1.);
    fillGhosts(slab, expansion.moments_, degree, false, first, first + count);
    return expansion.outside();
}

}    // namespace gravity::detail

namespace gravity {

MultipoleMoments::MultipoleMoments(int degree)
  : degree_(degree) {
    if (degree < 0 || degree > 16)
        throw std::invalid_argument("Gravity multipole degree must be in [0,16]");
    terms_.resize((degree + 1) * (degree + 2) / 2);
}

void MultipoleMoments::add(std::array<double, 3> const &x, double b) {
    // A solver can consume the previous quadrature by move.
    if (terms_.empty()) [[unlikely]]
        *this = MultipoleMoments(degree_);
    if (b == 0)
        return;
    maxRadius2_ = std::max(maxRadius2_, detail::radius2(x));
    detail::harmonics(x, degree_, [&](int a, double re, double im) {
        terms_[a][0] += b * re;
        terms_[a][1] += b * im;
    });
}

namespace detail {

    double Multipoles::peak(MultipoleMoments const &raw) {
        double peak = 0;
        for (auto const &term : raw.terms_) {
            for (double x : term) {
                if (!std::isfinite(x))
                    throw std::invalid_argument("Nonfinite multipole moment");
                peak = std::max(peak, std::abs(x));
            }
        }
        return peak;
    }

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
            double factor = 1. / ((m ? 2.0 : 4.0) * std::numbers::pi * n);
            for (int k = 2; k <= 2 * m; ++k) {
                factor /= k;
            }
            for (int l = m; l <= degree; ++l) {
                for (double &x : moments_[a++])
                    x = (x * scale) * factor;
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
