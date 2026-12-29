#include <algorithm>
#include <cmath>
#include <functional>
#include <numbers>
#include <stdexcept>

#include "pn_cartesian.hpp"

namespace radiation {
namespace {

    bool overlaps(std::span<double const> a, std::span<double> b) {
        std::less<double const*> const less;
        return less(a.data(), b.data() + b.size()) && less(b.data(), a.data() + a.size());
    }

}    // namespace

PnCartesian::PnCartesian(int degree) {
    if (degree < 0) {
        throw std::invalid_argument("P_N requires a nonnegative angular degree");
    }
    if (degree == 0) {
        fields_ = 1;
        return;
    }
    std::size_t const n = degree;
    auto& [x, y, z] = links_;
    if (n > x.max_size() / 2 / n) {
        throw std::length_error("P_N Cartesian angular matrices too large");
    }
    fields_ = (n + 1) * (n + 1);
    x.reserve(2 * n * (n - 1) + 1);
    y.reserve(2 * n * (n - 1) + 1);
    z.reserve(n * n);

    // Seibold & Frank, StaRMAP §3 (arXiv:1211.2205), in a real basis.
    // Multiplication by a direction cosine is self-adjoint and couples
    // l only to l+-1, so store each l -> l+1 link exactly once.
    for (std::size_t l = 0; l < n; ++l) {
        std::size_t const i = l * (l + 1), j = (l + 1) * (l + 2);
        double const scale = 1 / ((2. * l + 1) * (2. * l + 3));
        for (std::size_t m = 0; m <= l; ++m) {
            double const a = l + 1 + m, b = l + 1 - m;
            double const axial = std::sqrt(a * b * scale);
            double const raise = .5 * std::sqrt(a * (a + 1) * scale);
            z.push_back({i + m, j + m, axial});
            if (!m) {
                // The zonal harmonic lacks the sqrt(2) cosine/sine factor.
                x.push_back({i, j + 1, std::numbers::sqrt2 * raise});
                y.push_back({i, j - 1, std::numbers::sqrt2 * raise});
                continue;
            }
            z.push_back({i - m, j - m, axial});
            x.push_back({i + m, j + m + 1, raise});
            x.push_back({i - m, j - m - 1, raise});
            y.push_back({i + m, j - m - 1, raise});
            y.push_back({i - m, j + m + 1, -raise});

            double const lower = -.5 * std::sqrt(b * (b + 1) * scale);
            if (m == 1) {
                x.push_back({i + m, j, std::numbers::sqrt2 * lower});
                y.push_back({i - m, j, std::numbers::sqrt2 * lower});
            } else {
                x.push_back({i + m, j + m - 1, lower});
                x.push_back({i - m, j - m + 1, lower});
                y.push_back({i + m, j - m + 1, -lower});
                y.push_back({i - m, j + m - 1, lower});
            }
        }
    }
}

void PnCartesian::flux(std::span<double const> u, std::span<double> out, int axis) const {
    if (axis < 0 || axis >= 3 || u.size() != fields_ || out.size() != fields_ || overlaps(u, out)) {
        throw std::invalid_argument("Invalid P_N Cartesian flux arguments");
    }
    std::ranges::fill(out, 0.);
    for (auto const& [i, j, weight] : links_[axis]) {
        out[i] = std::fma(weight, u[j], out[i]);
        out[j] = std::fma(weight, u[i], out[j]);
    }
}

void PnCartesian::transport(std::span<double const> input, std::span<double> output,
    std::array<std::size_t, 3> shape, double dx, double dt, double chi, double clight_rsla,
    double clight) const {
    std::size_t count = fields_;
    int axes = 0;
    for (auto const n : shape) {
        if (!n || n > input.size() / count) {
            throw std::invalid_argument("Invalid P_N Cartesian shape");
        }
        count *= n;
        axes += n > 1;
    }
    if (count != input.size() || count != output.size() || overlaps(input, output) ||
        !(dx > 0 && dt >= 0 && chi >= 0 && clight_rsla >= 1 && clight > 0)
#ifndef NDEBUG
        || !std::isfinite(dx) || !std::isfinite(dt) || !std::isfinite(chi) ||
        !std::isfinite(clight_rsla) || !std::isfinite(clight)
#endif
    ) {
        throw std::invalid_argument("Invalid P_N Cartesian transport arguments");
    }
    if (fields_ == 1) {
        // A light-speed Rusanov penalty would spuriously diffuse the monopole.
        std::ranges::copy(input, output.begin());
        return;
    }
    double const cdt = clight / clight_rsla * dt;
    double const courant = axes ? cdt / dx : 0;
    double const center = 1 - axes * courant;
    if (!(center >= 0 && std::isfinite(cdt))) {
        throw std::invalid_argument("P_N Cartesian step exceeds CFL limit");
    }
    double const damping = 1 / (1 + chi * cdt);
    double const halfCourant = .5 * courant;
    for (std::size_t offset = 0; offset < count; offset += fields_) {
        auto* out = output.data() + offset;
        for (std::size_t f = 0; f < fields_; ++f) {
            out[f] = center * input[offset + f];
        }
        // Gather just the two neighbors per active axis. Linearity lets us
        // apply the angular matrix once to the jump, without a flux buffer.
        std::size_t stride = fields_;
        for (int d = 0; d < 3; ++d) {
            auto const n = shape[d];
            if (n == 1 || !courant) {
                continue;
            }
            auto const pos = (offset / stride) % n;
            auto const wrap = (n - 1) * stride;
            auto const* left = input.data() + (pos ? offset - stride : offset + wrap);
            auto const* right = input.data() + (pos + 1 < n ? offset + stride : offset - wrap);
            for (std::size_t f = 0; f < fields_; ++f) {
                out[f] += halfCourant * left[f] + halfCourant * right[f];
            }
            if (left != right) {
                for (auto const& [i, j, weight] : links_[d]) {
                    double const a = halfCourant * weight;
                    out[i] = std::fma(a, left[j] - right[j], out[i]);
                    out[j] = std::fma(a, left[i] - right[i], out[j]);
                }
            }
            stride *= n;
        }
        if (chi > 0) {
            for (std::size_t f = 1; f < fields_; ++f) {
                out[f] *= damping;
            }
        }
    }
}

}    // namespace radiation
