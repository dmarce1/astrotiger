#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <stdexcept>
#include <string_view>
#include <vector>

#include "nodal_gravity.hpp"

// Smooth sphere with 4 pi G = 1 and rho = max(1-r^2,0)^4.
// Inside the sphere grad(phi) = x f(r^2). Outside, f = f(1)/r^3.
namespace {
double core(double t) {
    return 1. / 3 + t * (-4. / 5 + t * (6. / 7 + t * (-4. / 9 + t / 11)));
}

void measure(int degree, bool independent, int side, bool rms = false, bool shifted = false) {
    using Line = DgNodal<double, 1, 4, Quadrature::gaussLobatto>;
    using Transfer = nodal::detail::HermiteTransfer;
    using V = std::array<double, 3>;
    constexpr double length = 3;

    int const n = side * 2;
    double const h = length / n;
    // Move the sphere by different fractions of a gravity spacing on each axis.
    V const shift = shifted ? V{.25, .5, .75} : V{};
    std::vector<double> phi(64 * side * side * side), rho(phi.size());
    std::vector<V> g(phi.size());
    auto const position = [&](int i) {
        V x;
        for (int a = 2, q = i % 64, e = i / 64; a >= 0; --a, q /= 4, e /= side)
            x[a] = h * (2 * (e % side) + 1 + Line::nodes[q % 4] - side - shift[a]);
        return x;
    };
    for (int i = 0; i < 64 * side * side * side; ++i) {
        auto const [x, y, z] = position(i);
        double const r = std::hypot(x, y, z);
        rho[i] = std::pow(std::max(0., 1 - r * r), 4);
    }
    auto const density = [&](std::size_t i) { return rho[i]; };
    constexpr double grav = 1 / (4 * std::numbers::pi);
    if (!degree) {
        // Keep both hierarchies warm and alternate the order within each pair.
        using Clock = std::chrono::steady_clock;
        for (int d : {1, 2, 3}) {
            nodal::IsolatedGravity single(
                side, length, grav, 24, true, {.degree = d, .james = true});
            nodal::IsolatedGravity jet(
                side, length, grav, 24, true, {.degree = d, .james = true, .independent = true});
            for (int trial = 0; trial <= 6; ++trial) {
                for (int step = 0; step < 2; ++step) {
                    bool const multi = (step + trial) % 2;
                    auto &field = multi ? jet : single;
                    auto const begin = Clock::now();
                    field.solve(density, phi, g);
                    auto const elapsed =
                        std::chrono::duration<double>(Clock::now() - begin).count();
                    if (trial)
                        std::cout << side << ',' << d << ',' << trial << ','
                                  << (multi ? "jet" : "james") << ',' << std::setprecision(12)
                                  << elapsed << std::endl;
                }
            }
        }
        return;
    }

    gravity::Solver solver(n, length,
        {.boundary = gravity::Boundary::james,
            .order = 4,
            .gravitationalConstant = grav,
            .symmetricCycles = 24});
    int const count = independent ? degree + 1 : 1;
    std::array<std::vector<Transfer>, 4> axis;
    std::array<double, 4> gain{};
    for (int j = 0; j < count; j++) {
        for (int e = 0; e < side; e++)
            axis[j].emplace_back(n, 2 * e, h, degree, independent ? j : -1);
        // Undo the normalization of the projected derivative after each solve.
        gain[j] = degree == 1 ? Transfer::projection<1>(j).gain :
            degree == 2       ? Transfer::projection<2>(j).gain :
                                Transfer::projection<3>(j).gain;
    }
    std::array<double, 5> errors{};
    for (int a = count - 1; a >= 0; --a)
        for (int b = count - 1; b >= 0; --b)
            for (int c = count - 1; c >= 0; --c) {
                nodal::detail::solveChannel(axis[a], axis[b], axis[c], n, solver, density, phi, g);
                // Selected center derivatives in CSV order z, zz, zzz, yz, xyz.
                int index;
                if (a == 0 && b == 0 && c > 0)
                    index = c - 1;
                else if (a <= 1 && b == 1 && c == 1)
                    index = 3 + a;
                else
                    continue;
                double const scale =
                    std::sqrt(gain[a] * gain[b] * gain[c]) / std::pow(h, a + b + c);
                for (int i = 0; i < n; i++)
                    for (int j = 0; j < n; j++)
                        for (int k = 0; k < n; k++) {
                            double const x = h * (i + .5 - side - shift[0]),
                                         y = h * (j + .5 - side - shift[1]),
                                         z = h * (k + .5 - side - shift[2]);
                            double const r = x * x + y * y + z * z, t = std::min(r, 1.);

                            double const f = r <= 1 ? core(t) : core(t) / std::pow(r, 1.5);
                            double const fp = r <= 1 ?
                                -4. / 5 + r * (12. / 7 + r * (-4. / 3 + 4 * r / 11)) :
                                -1.5 * f / r;
                            double const fpp =
                                r <= 1 ? 12. / 7 + r * (-8. / 3 + 12 * r / 11) : 3.75 * f / r / r;
                            double const exact[5] = {z * f, f + 2 * z * z * fp,
                                6 * z * fp + 4 * z * z * z * fpp, 2 * y * z * fp,
                                4 * x * y * z * fpp};
                            double const diff =
                                std::abs(scale * solver.potential(i, j, k) - exact[index]);
                            if (!std::isfinite(diff))
                                throw std::runtime_error("Nonfinite center derivative");
                            errors[index] = std::max(errors[index], diff);
                        }
            }
    double ep = 0, eg = 0, sum = 0;
    for (int i = 0; i < 64 * side * side * side; ++i) {
        auto const x = position(i);
        double const r = std::hypot(x[0], x[1], x[2]), t = std::min(1., r * r);

        double const f = r <= 1 ? core(t) : core(t) / (r * r * r);
        if (!std::isfinite(phi[i]) ||
            !std::ranges::all_of(g[i], [](double v) { return std::isfinite(v); }))
            throw std::runtime_error("Nonfinite field");
        ep = std::max(ep, std::abs(phi[i] + r * r * f + std::pow(1 - t, 5) / 10));
        for (int d = 0; d < 3; d++) {
            double const diff = g[i][d] + x[d] * f;
            eg = std::max(eg, std::abs(diff));
            if (rms)
                sum += diff * diff;
        }
    }
    std::cout << std::setprecision(12) << (independent ? "jet" : "james") << degree << "," << side
              << "," << ep << "," << eg;
    constexpr int required[5] = {1, 2, 3, 1, 1};
    for (int i = 0; i < 5; ++i) {
        std::cout << ",";
        if (independent && degree >= required[i])
            std::cout << errors[i];
    }
    if (rms)
        std::cout << "," << std::sqrt(sum / (3 * phi.size()));
    std::cout << std::endl;
}
}    // namespace

int main(int argc, char **argv) {
    bool const shifted = argc == 3 && std::string_view(argv[2]) == "--shifted";
    bool const rms = shifted || (argc == 3 && std::string_view(argv[2]) == "--rms");
    std::string_view const name = argc == 2 || rms ? argv[1] : "";
    if (!rms && name == "timing") {
        std::cout << "M,degree,repeat,method,gravity_s\n";
        for (int side : {8, 16})
            measure(0, false, side);
        return 0;
    }
    bool const independent = name.starts_with("jet");
    auto const number = name.substr(independent ? 3 : (name.starts_with("james") ? 5 : 0));
    if ((!independent && !name.starts_with("james")) || number.size() != 1 || number[0] < '1' ||
        number[0] > '3') {
        std::cerr << "Usage: nodal_hermite_fields {james1|james2|james3|jet1|jet2|jet3} "
                     "[--rms|--shifted] or "
                     "timing\n";
        return 2;
    }
    for (int side : {8, 16, 32})
        measure(number[0] - '0', independent, side, rms, shifted);
}
