#include <algorithm>
#include <array>
#include <cstdio>
#include <cstdlib>
#include <numbers>
#include <vector>

#include "nodal_reciprocal.hpp"

int main(int argc, char **argv) {
    if (argc < 2) {
        return 2;
    }
    int const m = std::atoi(argv[1]);
    int const n = 2 * m;
    double const h = 3. / n;
    using Line = DgNodal<double, 1, 4, Quadrature::gaussLobatto>;
    using T = nodal::detail::HermiteTransfer;
    if (argc > 2) {
        for (int q = 0; q < 4; q++)
            std::printf("%.17g %.17g\n", Line::nodes[q], Line::weights[q]);
        for (int d = 2; d <= 3; d++)
            for (int j = 0; j <= d; ++j) {
                for (int e = 0; e < m / 2; ++e) {
                    int const base = m + 2 * e;
                    T const t(n, base, h, d, j);
                    for (int q = 0; q < 4; ++q)
                        for (int k = 0; k < t.count; ++k) {
                            std::printf("%d %d %d %d %d %.17g %.17g\n", d, j, e, q, t.first + k - m,
                                t.value[q][k], t.slope[q][k]);
                        }
                }
            }
        return 0;
    }
    gravity::Solver mg(n, 3.,
        {.boundary = gravity::Boundary::james,
            .order = 4,
            .gravitationalConstant = 1 / (4 * std::numbers::pi),
            .symmetricCycles = 24});
    auto rhs = mg.scalarSource();
    while (std::fread(rhs.data(), sizeof(double), rhs.size(), stdin) == rhs.size()) {
        auto const res = mg.solve(rhs);
        for (int i = m; i < n; ++i)
            for (int j = m; j < n; ++j)
                std::fwrite(mg.potentialRow(i, j).data() + m, sizeof(double), m, stdout);
        std::fwrite(&res.final.relativeResidual, sizeof(double), 1, stdout);
        std::fflush(stdout);
    }
}
