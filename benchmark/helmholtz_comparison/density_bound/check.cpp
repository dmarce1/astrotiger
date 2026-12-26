// Independent scalar reference for the periodic P2 density and common-factor limiters.
#include <algorithm>
#include <array>
#include <cmath>
#include <experimental/simd>
#include <stdexcept>
#include <valarray>

#include "density_limiter.hpp"

int main() {
    constexpr int n = density_test::width;
    using V = std::experimental::native_simd<double>;
    static_assert(n % V::size() == 0);
    std::array<std::array<std::valarray<double>, 6>, 4> grid;
    for (int f = 0; f < 4; ++f) {
        for (int m = 0; m < 6; ++m) {
            grid[f][m].resize(n * n);
            for (int k = 0; k < n * n; ++k) {
                grid[f][m][k] = (m == 0 ? f : 0) +
                    std::sin((m + 1.0) * (k + 0.5) + f - 2.0) * (m ? 0.4 : 1.0);
            }
        }
    }
    auto const before = grid;
    auto const &original = before[2];
    for (int k = 0; k < n * n; k += V::size()) {
        auto const synthesize = [&](int f) {
            return dgSynthesize<V, 2, 3, Quadrature::gaussLobatto>(cell_simd::load<V>(grid[f], k));
        };
        std::array<std::array<V, 16>, 4> nodes;
        for (int f = 0; f < 4; ++f) {
            nodes[f] = synthesize(f);
        }
        density_test::bound<V>(grid, k, nodes);
        for (int f = 0; f < 4; ++f) {
            auto const expected = synthesize(f);
            for (int q = 0; q < 16; ++q) {
                if (!std::experimental::all_of(nodes[f][q] == expected[q])) {
                    throw std::runtime_error("Stale EOS input");
                }
            }
        }
    }
    double const p = 1 / std::sqrt(5.0);
    for (int k = 0; k < n * n; ++k) {
        auto const mean = [&](int dx, int dy) {
            return original[0][((k / n + dx + n) % n) * n + (k % n + dy + n) % n];
        };
        double const avg = mean(0, 0);
        double lo = avg, hi = avg;
        for (int dx = -1; dx <= 1; ++dx) {
            for (int dy = -1; dy <= 1; ++dy) {
                if (!density_test::diagonals && dx && dy) {
                    continue;
                }
                lo = std::min(lo, mean(dx, dy));
                hi = std::max(hi, mean(dx, dy));
            }
        }
        double factor = 1;
        for (double const x : {-1., -p, p, 1.}) {
            for (double const y : {-1., -p, p, 1.}) {
                double const delta = x * original[2][k] + y * original[1][k] +
                    (1.5 * y * y - 0.5) * original[3][k] + x * y * original[4][k] +
                    (1.5 * x * x - 0.5) * original[5][k];
                if (delta != 0) {
                    factor = std::min(factor, ((delta > 0 ? hi : lo) - avg) / delta);
                }
            }
        }
        for (int f = 0; f < 4; ++f) {
            if (grid[f][0][k] != before[f][0][k]) {
                throw std::runtime_error("Changed mean");
            }
            double const scale = (f == 2 || density_test::common) ? factor : 1;
            for (int m = 1; m < 6; ++m) {
                if (!(std::abs(grid[f][m][k] - scale * before[f][m][k]) < 1.e-13)) {
                    throw std::runtime_error("Incorrect scale");
                }
            }
        }
    }
}
