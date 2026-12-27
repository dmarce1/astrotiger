#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <utility>

#include "dg/dg_matrices.hpp"
#include "pn_slab.hpp"

namespace radiation {

PnSlab::PnSlab(int degree) {
    if (degree < 0 || degree == std::numeric_limits<int>::max()) {
        throw std::invalid_argument("Invalid P_N angular degree");
    }
    int const n = degree + 1;
    // Nonzero characteristics come in pairs. Store one row per positive
    // Gauss point. A possible zero-speed wave contributes no interface flux.
    if (basis_.max_size() / n < std::size_t(n / 2)) {
        throw std::length_error("P_N angular matrix too large");
    }
    lower_.resize(n);
    for (int l = 0; l < n; ++l) {
        lower_[l] = l / (2. * l + 1);
    }
    weights_.resize(n / 2);
    basis_.resize(weights_.size() * n);
    for (int i = 0; i < n / 2; ++i) {
        // Roots of P_n are the eigenvalues of the flux recurrence. Runtime
        // degree, same Legendre evaluator as the compile-time DG quadrature.
        long double x = std::cos(std::numbers::pi_v<long double> * (i + .75L) / (n + .5L));
        for (int iter = 0;; ++iter) {
            auto const [p, dp] = dg_detail::legendrePair(n, x);
            long double const step = p / dp;
            x -= step;
            if (std::abs(step) <= 4 * std::numeric_limits<long double>::epsilon()) {
                break;
            }
            if (iter == 20) {
                throw std::runtime_error("P_N quadrature iteration failed");
            }
        }
        long double const dp = dg_detail::legendreDerivative(n, x);
        weights_[i] = double(2 * x / ((1 - x * x) * dp * dp));
        auto* row = basis_.data() + std::size_t(i) * n;
        row[0] = 1;
        row[1] = double(x);
        for (int l = 2; l < n; ++l) {
            row[l] = double(((2.L * l - 1) * x * row[l - 1] - (l - 1.L) * row[l - 2]) / l);
        }
    }
}

void PnSlab::flux(std::span<double const> u, std::span<double> out) const {
    if (u.size() != fields() || out.size() != fields()) {
        throw std::invalid_argument("Wrong P_N flux size");
    }
    for (std::size_t l = 0; l < fields(); ++l) {
        out[l] = component(u, l);
    }
}

void PnSlab::upwind(
    std::span<double const> left, std::span<double const> right, std::span<double> out) const {
    if (left.size() != fields() || right.size() != fields() || out.size() != fields()) {
        throw std::invalid_argument("Wrong P_N trace size");
    }
    // A(L+R)/2 + |A|(L-R)/2. Parity decouples the even and odd blocks
    // of |A|. The factor (2l+1)/2 converts integrals to series coefficients.
    for (std::size_t l = 0; l < fields(); ++l) {
        out[l] = .5 * component(left, l) + .5 * component(right, l);
    }
    for (std::size_t i = 0; i < weights_.size(); ++i) {
        auto const* row = basis_.data() + i * fields();
        double jump[2]{};
        for (std::size_t l = 0; l < fields(); ++l) {
            jump[l % 2] = std::fma((l + .5) * row[l], left[l] - right[l], jump[l % 2]);
        }
        for (std::size_t l = 0; l < fields(); ++l) {
            out[l] = std::fma(weights_[i] * row[l], jump[l % 2], out[l]);
        }
    }
}

void PnSlab::rawMoments(std::span<double const> u, std::span<double> out) const {
    if (u.size() != fields() || out.size() > (fields() == 1 ? 3 : fields() + 1)) {
        throw std::invalid_argument("Wrong P_N moment size");
    }
    if (fields() == 1) {
        std::array const raw{u[0], 0., u[0] / 3};
        std::copy_n(raw.begin(), out.size(), out.begin());
        return;
    }
    // The kth raw moment is the zeroth entry of A^k u. At k = N+1
    // the only missing term is exactly the discarded Legendre coefficient.
    std::vector<double> a(u.begin(), u.end()), b(fields());
    for (std::size_t k = 0; k < out.size(); ++k) {
        out[k] = a[0];
        if (k + 1 < out.size()) {
            flux(a, b);
            std::swap(a, b);
        }
    }
}

}    // namespace radiation
