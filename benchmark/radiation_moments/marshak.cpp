// Independent equal-capacity Marshak reference. Isotropic incoming intensities
// 4 and 1e-12. Split the ordinate rule at zero to resolve grazing directions.
#include <array>
#include <cstdio>
#include <vector>

#include "dg/dg_matrices.hpp"

namespace {
template <int cells, int half>
void solve() {
    using Rule = dg_detail::Rule<half, Quadrature::gaussLegendre>;
    using Row = std::array<double, cells>;
    using State = std::vector<Row>;
    constexpr int rays = 2 * half;
    constexpr int steps = 2 * cells;
    constexpr double dt = 1. / steps, cold = 1.e-12;
    State u(rays + 1);
    for (auto& row : u)
        row.fill(cold);
    State a(u), b(u);
    auto const stage = [&](State const& in, State& out, double weight) {
        auto const& gas = in.back();
        Row mean{};
        for (int j = 0; j < rays; ++j) {
            bool const reverse = j >= half;
            auto index = [=](int i) { return reverse ? cells - 1 - i : i; };
            auto intensity = [&](int i) { return in[j][index(i)]; };
            double const mu = .5 * (1 + Rule::nodes[j % half]);
            double const w = .25 * Rule::weights[j % half];
            // Third-order upwind finite-volume reconstruction. Use the
            // inflow value and two cell averages at the first interior face.
            std::array<double, cells + 1> face;
            face[0] = reverse ? cold : 4.;
            face[1] = (5 * intensity(0) + intensity(1) - 2 * face[0]) / 4;
            for (int i = 2; i < cells; ++i)
                face[i] = (-intensity(i - 2) + 5 * intensity(i - 1) + 2 * intensity(i)) / 6;
            face[cells] = (11 * intensity(cells - 1) - 7 * intensity(cells - 2) +
                              2 * intensity(cells - 3)) / 6;
            for (int i = 0; i < cells; ++i) {
                int const k = index(i);
                double const value = in[j][k];
                mean[k] += w * value;
                double const rhs = cells * mu * (face[i] - face[i + 1]) + 100 * (gas[k] - value);
                out[j][k] = (1 - weight) * u[j][k] + weight * (value + dt * rhs);
            }
        }
        for (int i = 0; i < cells; ++i) {
            double const value = gas[i] + 100 * dt * (mean[i] - gas[i]);
            out.back()[i] = (1 - weight) * u.back()[i] + weight * value;
        }
    };
    for (int i = 0; i < steps; ++i) {
        stage(u, a, 1);
        stage(a, b, .25);
        stage(b, a, 2. / 3);
        u.swap(a);
    }
    constexpr int block = cells / 256;
    for (int i = 0; i < cells; i += block) {
        double e = 0, f = 0, m = 0;
        for (int k = i; k < i + block; ++k) {
            for (int j = 0; j < half; ++j) {
                double const w = .25 * Rule::weights[j];
                e += w * (u[j][k] + u[j + half][k]);
                f += w * .5 * (1 + Rule::nodes[j]) * (u[j][k] - u[j + half][k]);
            }
            m += u.back()[k];
        }
        std::printf("%.17g %.17g %.17g\n", e / block, f / block, m / block);
    }
}
}    // namespace

int main() {
    solve<1024, 16>();
    solve<2048, 32>();
}
