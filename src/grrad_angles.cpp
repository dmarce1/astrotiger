#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <limits>
#include <numbers>
#include <numeric>
#include <stdexcept>

#include "gray_closure.hpp"
#include "gray_simd.hpp"
#include "grrad_angles.hpp"

namespace grrad {

Angles::Angles(int degree, bool pn, int latitudes)
  : degree_(degree)
  , pn_(pn) {
    // Angular drift and gravitational redshift couple through degree N+2.
    // The product rule integrates polynomials through degree 2N+2 exactly.
    if (degree < 0 || (!pn && (degree < 1 || degree > 4)) ||
        (degree + 1.) * (degree + 1.) > std::numeric_limits<int>::max() || latitudes < degree + 2 ||
        latitudes > std::numeric_limits<int>::max() / 2) {
        throw std::invalid_argument("Invalid GR angular degree or insufficient angular resolution");
    }
    int const count = 2 * latitudes;
    half_ = std::size_t(latitudes) * latitudes;
    // Same midpoint azimuths as gray::angular::sphere. For an odd rule the
    // equator contributes half a ring here and half through its antipodes.
    ring_.reserve(count);
    for (int j = 0; j < count; ++j) {
        double const phi = (j + .5) * std::numbers::pi / latitudes;
        ring_.push_back({std::cos(phi), std::sin(phi)});
    }
    // The angular resolution is a runtime parameter. Use the DG Legendre
    // recurrence to compute the Gauss nodes once per rule.
    rows_.reserve((latitudes + 1) / 2);
    for (int i = 0; i < (latitudes + 1) / 2; ++i) {
        long double z = std::cos((i + .75L) * std::numbers::pi_v<long double> / (latitudes + .5L));
        for (int it = 0; it < 12; ++it) {
            auto const [p, dp] = dg_detail::legendrePair(latitudes, z);
            long double const delta = p / dp;
            z -= delta;
            if (std::abs(delta) < 4 * std::numeric_limits<long double>::epsilon()) {
                break;
            }
        }
        if (2 * i + 1 == latitudes) {
            z = 0;
        }
        long double const slope = dg_detail::legendreDerivative(latitudes, z);
        double const w = 1 / ((1 - z * z) * slope * slope * count);
        rows_.push_back({double(z), double(std::sqrt(1 - z * z)), w});
    }
    if (pn_) {
        // Coefficients for normalized real harmonics of order k, degree l.
        // Only the recurrence coefficients are stored, never a dense
        // (number of directions) x (number of fields) table.
        legendre_.reserve((degree + 1) * std::size_t(degree + 2) / 2 - 1);
        for (int k = 0; k <= degree; ++k) {
            if (k) {
                legendre_.push_back({k == 1 ? std::sqrt(3.) : std::sqrt(1. + .5 / k), 0.});
            }
            double previous = 0;
            for (int l = k + 1; l <= degree; ++l) {
                double const a = std::sqrt((4. * l * l - 1) / ((l - k) * (l + k)));
                legendre_.push_back({a, previous * a});
                previous = 1. / a;
            }
        }
    }
}

void Angles::basis(Vec const& n, std::span<double> m, std::span<Vec> g) const {
    if (m.size() != fields() || (!g.empty() && g.size() != fields())) {
        throw std::invalid_argument("Incorrect GR radiation basis length");
    }
    m[0] = 1;
    if (!g.empty()) {
        g[0] = {};
    }
    if (!pn_) {
        // GrayState independent tensor entries. At rank l the entries begin
        // with x times all entries of rank l-1, then y^l and y^(l-1) z.
        auto multiply = [&](int i, int j, int axis) {
            m[i] = n[axis] * m[j];
            if (!g.empty()) {
                for (int d = 0; d < 3; ++d) {
                    g[i][d] = n[axis] * g[j][d];
                }
                g[i][axis] += m[j];
            }
        };
        for (int l = 1; l <= degree_; ++l) {
            int const b = l * l;
            for (int k = 0; k < 2 * l - 1; ++k) {
                multiply(b + k, b + k - 2 * l + 1, 0);
            }
            int const yPower = l == 1 ? 0 : b - 2;
            multiply(b + 2 * l - 1, yPower, 1);
            multiply(b + 2 * l, yPower, 2);
        }
        return;
    }

    // PnCartesian real harmonics, no Condon-Shortley phase. Build the
    // sectoral pairs from (x+i y)^k, then use the normalized associated
    // Legendre recurrence. This extension is differentiable at both poles.
    auto coefficient = legendre_.begin();
    for (int k = 0; k <= degree_; ++k) {
        if (k) {
            double const w = (*coefficient++)[0];
            int const c = k * (k + 2), s = k * k;
            int const a = s - 1, b = (k - 1) * (k - 1);
            double const x = w * m[a], y = k == 1 ? 0. : w * m[b];
            m[c] = x * n[0] - y * n[1];
            m[s] = y * n[0] + x * n[1];
            if (!g.empty()) {
                g[c] = {k * x, -k * y, 0};
                g[s] = {k * y, k * x, 0};
            }
        }
        for (int l = k + 1; l <= degree_; ++l) {
            auto const [a, b] = *coefficient++;
            for (int t = -k; t <= k; t += std::max(1, 2 * k)) {
                int const i = l * (l + 1) + t;
                int const j = i - 2 * l;
                int const h = l == k + 1 ? j : j - 2 * (l - 1);
                m[i] = a * n[2] * m[j] - b * m[h];
                if (!g.empty()) {
                    for (int d = 0; d < 3; ++d) {
                        g[i][d] = a * n[2] * g[j][d] - b * g[h][d];
                    }
                    g[i][2] += a * m[j];
                }
            }
        }
    }
}

std::optional<Vec> Angles::beam(std::span<double const> u) const {
    if (u.size() != fields()) {
        throw std::invalid_argument("Incorrect GR radiation field count");
    }
    if (pn_ || u[0] == 0) {
        return {};
    }
    if (!(u[0] > 0 && std::isfinite(u[0]))) {
        throw std::domain_error("Invalid GR radiation energy");
    }
    Vec n{u[1] / u[0], u[2] / u[0], u[3] / u[0]};
    double const f = std::hypot(n[0], n[1], n[2]);
    constexpr double eps = radiation::kMomentRoundoff<double>;
    if (!(f <= 1 + eps)) {
        throw std::domain_error("Noncausal GR radiation flux");
    }
    if (f < 1 - eps) {
        return {};
    }
    for (auto& a : n) {
        a /= f;
    }
    std::array<double, 25> m;
    basis(n, std::span(m).first(fields()));
    for (std::size_t i = 4; i < fields(); ++i) {
        if (!(std::abs(u[i] / u[0] - m[i]) <= 8 * eps)) {
            throw std::domain_error("Inconsistent GR beam moments");
        }
    }
    return n;
}

namespace {
    // GrayState contains odd blocks of degrees one and three.
    constexpr bool odd(std::size_t i) {
        return (i >= 1 && i < 4) || (i >= 9 && i < 16);
    }

    // The standard gray closures return only the top tensor. Transport in
    // angle and frequency also needs the individual ordinates. Retain their
    // denominators in the caller's buffer while solving the same
    // photon dual (Monreal & Frank, 2008, Eqs. 14-15) on this runtime grid.
    template <std::size_t N>
    void recover(Angles const& grid, std::span<double const> u, std::span<double> intensity) {
        using Vector = std::array<double, N>;
        Vector target, residual, alpha{1};
        std::array<Vector, N> h;
        double oddScale = 0;
        for (std::size_t i = 0; i < N; ++i) {
            target[i] = u[i] / u[0];
            if (std::abs(target[i]) > 1 + radiation::kMomentRoundoff<double>) {
                throw std::domain_error("Invalid normalized GR radiation moment");
            }
            if (odd(i)) {
                oddScale = std::max(oddScale, std::abs(target[i]));
            }
        }
        if constexpr (N == 4) {
            // Levermore's boosted isotropic intensity, I/E = (alpha.m)^-4.
            // Only iterate if quadrature error spoils moment consistency.
            double const f2 =
                std::inner_product(target.begin() + 1, target.end(), target.begin() + 1, 0.);
            double const b = 3 / (2 + std::sqrt(4 - 3 * f2));
            double const b2 = b * b * f2;
            double const d = 1 - b2;
            alpha[0] = std::sqrt(std::sqrt((1 + b2 / 3) / (d * d * d)));
            for (int i = 1; i < 4; ++i) {
                alpha[i] = -alpha[0] * b * target[i];
            }
        }
        auto evaluate = [&](Vector const& a) {
            // Hessian and negative gradient of a.target + <1 / (3 (a.m)^3)>.
            residual.fill(0.);
            h = {};
            auto const half = grid.size() / 2;
            for (std::size_t q = 0; q < half; ++q) {
                Vector m;
                grid.basis(grid.direction(q), m);
                double evenPart = 0, oddPart = 0;
                for (std::size_t i = 0; i < N; ++i) {
                    (odd(i) ? oddPart : evenPart) += a[i] * m[i];
                }
                if (!(evenPart > std::abs(oddPart))) {
                    return std::numeric_limits<double>::infinity();
                }
                double const zp = evenPart + oddPart, zm = evenPart - oddPart;
                intensity[q] = zp;
                intensity[half + q] = zm;
                // Evaluate the antipodal difference without cancellation
                // in nearly isotropic fields, as in the gray SIMD closures.
                auto const pair =
                    radiation::gray::angular::massPair(evenPart, oddPart, grid.weight(q));
                for (std::size_t i = 0; i < N; ++i) {
                    residual[i] += (odd(i) ? pair.odd : pair.even) * m[i];
                    double const even = pair.hEven * m[i], cross = pair.hOdd * m[i];
                    for (std::size_t j = 0; j <= i; ++j) {
                        h[i][j] += (odd(i) == odd(j) ? even : cross) * m[j];
                    }
                }
            }
            double objective = 0;
            for (std::size_t i = 0; i < N; ++i) {
                objective += a[i] * (target[i] + residual[i] / 3);
                residual[i] -= target[i];
            }
            return objective;
        };

        double objective = evaluate(alpha);
        for (int iteration = 0; iteration < 80; ++iteration) {
            if (!(objective > 0 && std::isfinite(objective))) {
                break;
            }
            bool done = true;
            double scale = std::abs(objective);
            for (std::size_t i = 0; i < N; ++i) {
                done &= std::abs(residual[i]) <= 3e-13 * (odd(i) ? oddScale : 1.);
                scale += std::abs(alpha[i] * target[i]);
            }
            if (done) {
                for (double& z : intensity) {
                    double const t = 1 / (z * z);
                    z = u[0] * (t * t);
                }
                return;
            }
            Vector step = residual;
            if (!radiation::gray::solve(h, step)) {
                break;
            }
            double const descent =
                std::inner_product(residual.begin(), residual.end(), step.begin(), 0.);
            double const bound = objective + radiation::kMomentRoundoff<double> * scale;
            bool accepted = false;
            for (double fraction = 1; fraction > 1e-10; fraction *= .5) {
                Vector trial;
                for (std::size_t i = 0; i < N; ++i) {
                    trial[i] = alpha[i] + fraction * step[i];
                }
                double const next = evaluate(trial);
                if (next <= bound - 1e-4 * fraction * descent) {
                    objective = next;
                    alpha = trial;
                    accepted = true;
                    break;
                }
            }
            if (!accepted) {
                break;
            }
        }
        throw std::domain_error("GR gray entropy inversion failed on this angular grid");
    }
}    // namespace

void Angles::reconstruct(std::span<double const> u, std::span<double> intensity) const {
    std::less<double const*> const less;
    if (u.size() != fields() || intensity.size() != size() ||
        (less(u.data(), intensity.data() + intensity.size()) &&
            less(intensity.data(), u.data() + u.size()))) {
        throw std::invalid_argument("Invalid or overlapping GR angular reconstruction buffers");
    }
    if (!std::ranges::all_of(u, [](double v) { return std::isfinite(v); })) {
        throw std::domain_error("Nonfinite GR radiation moment");
    }
    if (pn_) {
        // The linear P_N expansion can have signed values even for a
        // physical moment vector. Clipping them would change its moments.
        std::array<double, 36> local;
        std::vector<double> extra;
        if (fields() > local.size()) {
            extra.resize(fields());
        }
        std::span<double> m(extra.empty() ? local.data() : extra.data(), fields());
        for (std::size_t q = 0; q < half_; ++q) {
            basis(direction(q), m);
            double even = 0, oddSum = 0;
            for (int l = 0; l <= degree_; ++l) {
                double& sum = l % 2 ? oddSum : even;
                for (int i = l * l; i < (l + 1) * (l + 1); ++i) {
                    sum = std::fma(m[i], u[i], sum);
                }
            }
            intensity[q] = even + oddSum;
            intensity[half_ + q] = even - oddSum;
        }
    } else if (u[0] == 0) {
        if (!std::ranges::all_of(u, [](double x) { return x == 0; })) {
            throw std::domain_error("Nonzero GR radiation moments at vacuum");
        }
        std::ranges::fill(intensity, 0.);
    } else if (auto const n = beam(u)) {
        for (std::size_t q = 0; q < size(); ++q) {
            Vec const a = direction(q);
            if (std::hypot(a[0] - (*n)[0], a[1] - (*n)[1], a[2] - (*n)[2]) <=
                radiation::kMomentRoundoff<double>) {
                std::ranges::fill(intensity, 0.);
                intensity[q] = u[0] / weight(q);
                return;
            }
        }
        throw std::domain_error("Off-grid GR beam must be integrated at its own direction");
    } else {
        switch (degree_) {
        case 1:
            return recover<4>(*this, u, intensity);
        case 2:
            return recover<9>(*this, u, intensity);
        case 3:
            return recover<16>(*this, u, intensity);
        case 4:
            return recover<25>(*this, u, intensity);
        }
    }
}

}    // namespace grrad
