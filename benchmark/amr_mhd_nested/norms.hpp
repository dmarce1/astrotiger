// Error diagnostics for the static concentric cube hierarchy in wave.cpp.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <stdexcept>

#include "amr_mhd.hpp"
#include "dg/dg_matrices.hpp"
#include "dg/dg_sweep.hpp"
#include "dg/dg_tables.hpp"
#include "mhd_problems.hpp"

namespace convergence {

using Grid = amr::MHD<3, 3>;
using Basis = amr::PotentialBasis<3, 3>;
constexpr int q = 5;
using Mat = dg_detail::QuadratureMatrices<4, q, Quadrature::gaussLegendre>;
using Samples = std::array<double, q * q * q>;

inline void synthesize(std::array<double, 64> const &modes, Samples &out) {
    dg_detail::sweep<Mat::synthesis>(1, 16, modes.data(), out.data());
    dg_detail::sweep<Mat::synthesis>(q, 4, out.data(), out.data());
    dg_detail::sweep<Mat::synthesis>(q * q, 1, out.data(), out.data());
}

// Cells sharing a face of positive area with a different level.
inline bool interfaceCell(amr::PointD<3> const &x, int n, int level, int depth) {
    int const lo = ((n << level) - n) / 2;
    int const a = lo + n / 4, b = a + n / 2;
    for (int d = 0; d < 3; ++d) {
        if (level && (x[d] == lo || x[d] == lo + n - 1))
            return true;
        if (level < depth && (x[d] == a - 1 || x[d] == b)) {
            auto const inside = [&](int j) { return x[j] >= a && x[j] < b; };
            if (inside((d + 1) % 3) && inside((d + 2) % 3))
                return true;
        }
    }
    return false;
}

inline void report(Grid const &g, double t) {
    double b2 = 0, m2 = 0, rho2 = 0, p2 = 0, minP = 1e30;
    double near2 = 0, volume = 0, correction2 = 0, mismatch = 0;
    constexpr auto &powers = dg_detail::gradedPowers<3, 3>;
    for (std::size_t patch = 0; patch < g.size(); ++patch) {
        auto const &[level, box] = g.region(patch);
        double const h = 1. / (g.baseWidth() << level);
        auto const &u = g.state(patch);
        forEach(box, [&](auto const &x) {
            int const c = box.flatten(x);
            std::array<Samples, 8> samples;
            auto a = g.potential(patch)[c];
            auto const b = Basis::curl(a, g.background(), h);
            for (int f = 0; f < 5; ++f) {
                std::array<double, 64> modes{};
                for (std::size_t i = 0; i < powers.size(); ++i) {
                    auto const &[j, k, l] = powers[i];
                    modes[(4 * j + k) * 4 + l] = u[f][i][c];
                }
                synthesize(modes, samples[f]);
            }
            // Apply the energy projection to a copy only. Measure its change
            // by the exact tensor Legendre mass matrix, even in control runs.
            Basis::minimizeInteriorEnergy(a, b, h);
            auto const projected = Basis::curl(a, g.background(), h);
            for (int d = 0; d < 3; ++d) {
                synthesize(b[d], samples[5 + d]);
                for (int i = 0; i < 64; ++i) {
                    double const diff = projected[d][i] - b[d][i];
                    int const mass = (2 * (i / 16) + 1) * (2 * (i / 4 % 4) + 1) * (2 * (i % 4) + 1);
                    correction2 += h * h * h * diff * diff / mass;
                }
                for (std::size_t i = 0; i < powers.size(); ++i) {
                    auto const &[j, k, l] = powers[i];
                    double const v = projected[d][(4 * j + k) * 4 + l];
                    mismatch = std::max(mismatch, std::abs(v - u[5 + d][i][c]));
                }
            }
            double cellB2 = 0;
            for (int i = 0; i < q * q * q; ++i) {
                std::array<double, 3> position;
                double w = 1;
                for (int d = 2, k = i; d >= 0; --d, k /= q) {
                    position[d] = h * (x[d] + 0.5 + 0.5 * double(Mat::Points::nodes[k % q]));
                    w *= 0.5 * h * double(Mat::Points::weights[k % q]);
                }
                auto const exact = mhd::alfvenTransverse(position, t);
                Grid::State state{};
                for (int f = 0; f < 8; ++f)
                    state[f] = samples[f][i];
                for (int d = 0; d < 3; ++d) {
                    double const db = state.getMagnetic(d) - mhd::alfvenBackground<3>[d] - exact[d];
                    double const dm = state.getMomentum(d) + exact[d];
                    cellB2 += w * db * db;
                    m2 += w * dm * dm;
                }
                double const dr = state.getDensity() - 1;
                double const p = state.getPressure();
                minP = std::min(minP, p);
                rho2 += w * dr * dr;
                p2 += w * (p - 0.1) * (p - 0.1);
            }
            b2 += cellB2;
            if (interfaceCell(x, g.baseWidth(), level, g.maxLevel())) {
                near2 += cellB2;
                volume += h * h * h;
            }
        });
    }
    std::printf("b_l2=%.13g m_l2=%.13g rho_l2=%.13g p_l2=%.13g min_gauss_p=%.13g "
                "interface_volume=%.13g interface_b_rms=%.13g correction=%.13g p2_change=%.13g ",
        std::sqrt(b2), std::sqrt(m2), std::sqrt(rho2), std::sqrt(p2), minP,
        volume, volume ? std::sqrt(near2 / volume) : 0., std::sqrt(correction2), mismatch);
}

}    // namespace convergence
