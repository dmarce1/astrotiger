// Independent scalar reference for the periodic P2 density limiter variants.
#include <algorithm>
#include <array>
#include <cmath>
#include <experimental/simd>
#include <limits>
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
    // Isolated local maxima, with mixed-mode excursions ranging from
    // roundoff to strong variation. Preserve nonzero momentum and energy.
    if (density_test::smooth) {
        double const eps = std::numeric_limits<double>::epsilon();
        for (int j = 0; j < 5; ++j) {
            int const k = 4 * j;
            grid[2][0][k] = 4;
            for (int m = 1; m < 6; ++m) {
                grid[2][m][k] = 0;
            }
            grid[2][4][k] = std::array{0., 4 * eps, 40 * eps, 4 * density_test::transition, 2.0}[j];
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
        double factor = 1, amplitude = 0;
        for (double const x : {-1., -p, p, 1.}) {
            for (double const y : {-1., -p, p, 1.}) {
                double const delta = x * original[2][k] + y * original[1][k] +
                    (1.5 * y * y - 0.5) * original[3][k] + x * y * original[4][k] +
                    (1.5 * x * x - 0.5) * original[5][k];
                amplitude = std::max(amplitude, std::abs(delta));
                if (delta != 0) {
                    factor = std::min(factor, ((delta > 0 ? hi : lo) - avg) / delta);
                }
            }
        }
        for (int f = 0; f < 4; ++f) {
            if (grid[f][0][k] != before[f][0][k]) {
                throw std::runtime_error("Changed mean");
            }
            double scale = (f == 2 || density_test::common) ? factor : 1;
            if (density_test::smooth && f != 2) {
                double const x = amplitude / (density_test::transition * avg);
                scale = 1 - (1 - factor) * (x * x / (1 + x * x));
            }
            for (int m = 1; m < 6; ++m) {
                if (density_test::smooth && f != 2 && (k == 4 || k == 8) && grid[f][m][k] != before[f][m][k]) {
                    throw std::runtime_error("Roundoff erased a momentum or energy mode");
                }
                if (!(std::abs(grid[f][m][k] - scale * before[f][m][k]) < 1.e-13)) {
                    throw std::runtime_error("Incorrect scale");
                }
            }
        }
    }
}
