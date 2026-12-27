// Matched periodic P_N scattering comparison. Both paths call the actual stepper.
// 'sample' writes native doubles to the analysis script. 'time' writes CSV.
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <iterator>
#include <numbers>
#include <span>
#include <stdexcept>
#include <string_view>
#include <vector>

#include "implicit_ader.hpp"
#include "pn.hpp"
#include "pn_dg.hpp"

namespace {

constexpr int cells = 128;
constexpr int stencil = 13;    // Six transport stages reach six cells on either side.
constexpr int repeats = 8;
constexpr double depths[] = {0, .01, .1, 1, 3, 10, 30, 100, 1000};

void emit(std::span<double const> a) {
    if (std::fwrite(a.data(), sizeof(double), a.size(), stdout) != a.size()) {
        throw std::runtime_error("Unable to write comparison data");
    }
}

template <int p, int n>
struct Endpoint {
    using Solver = implicit_ader::Step<p, experiment::Moments<n>>;
    std::vector<typename Solver::Cell> u;

    explicit Endpoint(int count)
      : u(count) {}

    double& value(int i, int q, int l) {
        return u[i][l][q];
    }

    void advance(double courant, double z, int steps) {
        Solver const step(courant, z);
        for (int s = 0; s < steps; ++s) {
            step.advance(u);
        }
    }
};

template <int p>
struct RungeKutta {
    radiation::PnDG<p> grid;
    double dx;

    RungeKutta(int count, int n)
      : grid(n, count, 1. / count)
      , dx(1. / count) {}

    double& value(int i, int q, int l) {
        return grid.point(i, q)[l];
    }

    void advance(double courant, double z, int steps) {
        double const dt = courant * dx;
        double const chi = z / dt;
        for (int s = 0; s < steps; ++s) {
            grid.scatter(dt, chi);
        }
    }
};

template <int p, int n>
struct Comparison {
    using DG = DgNodal<double, 1, p>;
    static constexpr int fields = n + 1;
    static constexpr int width = fields * p;
    static constexpr double courant = .6 / (2 * p - 1);
    static constexpr int steps = cells / 4 * (2 * p - 1);    // t = 0.15

    static void initialize(auto& grid, int count, bool withFlux) {
        for (int i = 0; i < count; ++i) {
            for (int q = 0; q < p; ++q) {
                double const phase =
                    2 * std::numbers::pi * (i + .5 * (1 + DG::nodes[q])) / count;
                grid.value(i, q, 0) = std::cos(phase);
                grid.value(i, q, 1) = withFlux ? std::sin(phase) / std::numbers::sqrt3 : 0;
                for (int l = 2; l <= n; ++l) {
                    grid.value(i, q, l) = 0;
                }
            }
        }
    }

    static void dump(auto& grid, int count) {
        for (int i = 0; i < count; ++i) {
            std::array<double, width> data;
            for (int j = 0; j < width; ++j) {
                data[j] = grid.value(i, j / fields, j % fields);
            }
            emit(data);
        }
    }

    // Extract the complete translation-invariant update, including all face lifts
    // and intermediate IMEX stages. Each column starts from a unit impulse.
    static void impulse(auto& grid, double z, double factor) {
        for (int column = 0; column < width; ++column) {
            for (int i = 0; i < stencil; ++i) {
                for (int j = 0; j < width; ++j) {
                    grid.value(i, j / fields, j % fields) = i == stencil / 2 && j == column;
                }
            }
            grid.advance(courant * factor, z * factor, 1);
            dump(grid, stencil);
        }
    }

    static void samples(double z, int method, auto& small, auto& base, auto& fine) {
        emit(std::array{double(n), double(p), double(method), z, courant, double(steps),
            double(cells)});
        std::array<double, p> nodes;
        for (int q = 0; q < p; ++q) {
            nodes[q] = DG::nodes[q];
        }
        emit(nodes);
        for (double const factor : {.5, 1., 1.25, 1.5, 2., 3., 4.}) {
            impulse(small, z, factor);
        }
        initialize(base, cells, true);
        base.advance(courant, z, 1);
        dump(base, cells);
        initialize(base, cells, false);
        base.advance(courant, z, steps);
        dump(base, cells);
        initialize(fine, 2 * cells, false);
        fine.advance(courant, .5 * z, 2 * steps);
        dump(fine, 2 * cells);
    }

    static void measure(double z, int method, int repeat, auto& grid) {
        initialize(grid, cells, false);
        auto const start = std::chrono::steady_clock::now();
        grid.advance(courant, z, steps);
        auto const stop = std::chrono::steady_clock::now();
        double const ns = std::chrono::duration<double, std::nano>(stop - start).count();
        double norm = 0;
        for (int i = 0; i < cells; ++i) {
            for (int j = 0; j < width; ++j) {
                double const v = grid.value(i, j / fields, j % fields);
                norm += v * v;
            }
        }
        if (!(std::isfinite(norm) && norm > 0 && ns > 0)) {
            throw std::runtime_error("Invalid timed solution");
        }
        if (repeat >= 0) {
            std::printf("%d,%d,%g,%s,%d,%d,%d,%.0f,%.17g\n", n, p, z,
                method ? "imex" : "ader", repeat, cells, steps, ns, norm);
        }
    }

    static void run(bool timing) {
        Endpoint<p, n> ader(cells);
        RungeKutta<p> imex(cells, n);
        if (timing) {
            // Warm both code paths, including lazy angular quadrature construction.
            measure(1, 0, -1, ader);
            measure(1, 1, -1, imex);
            for (int r = 0; r < repeats; ++r) {
                for (int k = 0; k < int(std::size(depths)); ++k) {
                    auto const index = (k + 2 * r) % std::size(depths);
                    double const z = depths[index];
                    if ((r + index) % 2 == 0) {
                        measure(z, 0, r, ader);
                        measure(z, 1, r, imex);
                    } else {
                        measure(z, 1, r, imex);
                        measure(z, 0, r, ader);
                    }
                }
            }
        } else {
            Endpoint<p, n> aSmall(stencil), aFine(2 * cells);
            RungeKutta<p> iSmall(stencil, n), iFine(2 * cells, n);
            for (double const z : depths) {
                samples(z, 0, aSmall, ader, aFine);
                samples(z, 1, iSmall, imex, iFine);
            }
        }
    }
};

template <int n>
void compare(bool timing) {
    Comparison<1, n>::run(timing);
    Comparison<2, n>::run(timing);
    Comparison<3, n>::run(timing);
    Comparison<4, n>::run(timing);
}

}    // namespace

int main(int argc, char** argv) {
    std::string_view const mode = argc == 2 ? argv[1] : "";
    if (mode != "sample" && mode != "time") {
        std::fprintf(stderr, "Usage: compare sample|time\n");
        return 1;
    }
    bool const timing = mode == "time";
    if (timing) {
        std::puts("degree,order,z,method,repeat,cells,steps,ns,norm_squared");
    }
    compare<1>(timing);
    compare<2>(timing);
    compare<3>(timing);
    compare<4>(timing);
    return std::fflush(stdout) == 0 ? 0 : 1;
}
