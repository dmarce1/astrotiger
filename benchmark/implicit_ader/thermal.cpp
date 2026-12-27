// Compare nonlinear endpoint CK with the production PN exchange integrator.
// 'sample' writes a native double stream to thermal.py, 'time' writes CSV.
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <exception>
#include <iterator>
#include <limits>
#include <numbers>
#include <span>
#include <stdexcept>
#include <string_view>
#include <vector>

#include "constants.hpp"
#include "pn_dg.hpp"
#include "thermal.hpp"

namespace {

using namespace experiment::thermal;
bool equilibrium = false;
constexpr int cells = 32;
constexpr int stencil = 13;
constexpr int repeats = 6;
constexpr double depths[] = {0, .01, .1, 1, 3, 10, 30, 100, 1000};

void emit(std::span<double const> values) {
    if (std::fwrite(values.data(), sizeof(double), values.size(), stdout) != values.size()) {
        throw std::runtime_error("Thermal sample write failed");
    }
}

// Choose rho and mu so rho*c^2=1 and a_R*T^4 = .01*(theta/.04)^4.
// Time in this driver is measured in light crossings of the unit interval.
struct Material {
    double const c, rho, mu;
    static constexpr double gamma = 5. / 3;

    Material()
      : c(getCodeConstants().c)
      , rho(1 / (c * c))
      , mu(std::pow(coefficient / getCodeConstants().aR, .25) * getCodeConstants().kB /
            ((gamma - 1) * getCodeConstants().amu * c * c)) {}
};

template <int p, int n>
struct Endpoint {
    using Solver = ThermalStep<p, n>;
    std::vector<typename Solver::Cell> u;

    explicit Endpoint(int count)
      : u(count) {}

    double get(int i, int q, int l) {
        return u[i][l][q];
    }

    void set(int i, int q, int l, double v) {
        u[i][l][q] = v;
    }

    auto step(double courant, double z, bool startup = true) {
        return [this, solver = Solver(courant, z), dx = startup ? 1. / u.size() : 0., index = 0]() mutable {
            solver.advance(u, dx, index++);
        };
    }
};

template <int p>
struct RungeKutta {
    Material units;
    radiation::PnDG<p> grid;
    std::vector<typename radiation::PnDG<p>::Gas> gas;
    double dx;
    int n;

    RungeKutta(int count, int degree)
      : grid(degree, count, 1. / count)
      , gas(count * p)
      , dx(1. / count)
      , n(degree) {}

    double get(int i, int q, int l) {
        auto& g = gas[i * p + q];
        return l <= n ? grid.point(i, q)[l] : l == n + 1 ? g[3] : g[0] * units.c;
    }

    void set(int i, int q, int l, double x) {
        if (l <= n) {
            grid.point(i, q)[l] = x;
        } else {
            auto& g = gas[i * p + q];
            if (l == n + 1) {
                g[3] = x;
            } else {
                g[0] = x / units.c;
            }
        }
    }

    auto step(double courant, double z, bool = true) {
        double const dt = courant * dx / units.c;
        double const chi = z / (courant * dx);
        return [this, dt, chi] {
            grid.exchange(dt, gas, units.rho, units.mu, {.kappa = chi, .chi = chi, .scattering = 0},
                Material::gamma);
        };
    }
};

template <int n>
void sourceCheck() {
    Material const units;
    for (double const b : {-.024, -.003, 0., .004, .027}) {
        std::array<double, n + 1> u, rate;
        Radiation<1, n> a;
        for (int l = 0; l <= n; ++l) {
            u[l] = .012 * std::pow(-.14, l);
            a[l][0] = u[l];
        }
        radiation::pnStageRate(u, rate, {b / units.c, 0, 0, .043}, units.rho, units.mu,
            {.kappa = 1, .chi = 1, .scattering = 0}, Material::gamma, 0, 1);
        auto const minus = loss<1, n>(a, .043, b);
        for (int l = 0; l <= n; ++l) {
            if (!(std::abs(rate[l] / units.c + minus[l][0]) < 5.e-16)) {
                throw std::runtime_error("Nonlinear source differs from pnStageRate");
            }
        }
    }
}

template <int p, int n>
struct Study {
    using DG = DgNodal<double, 1, p>;
    static constexpr int fields = n + 3;
    static constexpr int width = p * fields;
    static constexpr double courant = .6 / (2 * p - 1);
    static constexpr int steps = cells / 8 * (2 * p - 1);    // final t=.075

    static void initialize(auto& grid, int count, bool wave) {
        for (int i = 0; i < count; ++i) {
            for (int q = 0; q < p; ++q) {
                double const phase = 2 * std::numbers::pi * (i + .5 * (1 + DG::nodes[q])) / count;
                double const x = wave ? std::cos(phase) : 0;
                double const y = wave ? std::sin(phase) : 0;
                double const b = equilibrium ? 0 : .003 * y;
                grid.set(i, q, 0, light * (1 - .24 * x));
                grid.set(i, q, 1, .001 * y);
                for (int l = 2; l <= n; ++l) {
                    grid.set(i, q, l, .0002 * (l % 2 ? y : x));
                }
                grid.set(i, q, n + 1, heat * (1 + .06 * x + .03 * y) + .5 * b * b);
                grid.set(i, q, n + 2, b);
                if (equilibrium && wave) {
                    grid.set(i, q, 0, light * std::pow(1 + .06 * x + .03 * y, 4));
                    for (int l = 1; l <= n; ++l) {
                        grid.set(i, q, l, 0);
                    }
                }
            }
        }
    }

    static double dump(auto& grid, int count, bool write) {
        double norm = 0;
        for (int i = 0; i < count; ++i) {
            std::array<double, width> data;
            for (int j = 0; j < width; ++j) {
                double const v = grid.get(i, j / fields, j % fields);
                data[j] = v;
                norm += v * v;
            }
            if (write) {
                emit(data);
            }
        }
        return norm;
    }

    // Central differences about a homogeneous equilibrium. Each column
    // includes both materials and every spatial and angular component.
    static void impulses(auto& grid, int size, auto advance) {
        for (double const delta : {2.e-6, 1.e-6}) {
            for (int j = 0; j < width; ++j) {
                int const q = j / fields, l = j % fields;
                for (double const sign : {1., -1.}) {
                    initialize(grid, size, false);
                    double const x = grid.get(size / 2, q, l);
                    grid.set(size / 2, q, l, x + sign * delta);
                    advance();
                    dump(grid, size, true);
                }
            }
        }
    }

    static void samples(double z, int method, auto& small, auto& base, auto& fine) {
        emit(std::array{
            double(n), double(p), double(method), z, courant, double(steps), double(cells)});
        // Repeated-step stability uses the stationary map after startup.
        impulses(small, stencil, small.step(courant, z, false));
        for (int factor : {1, 2}) {
            int const count = cells * factor;
            auto& grid = factor == 1 ? base : fine;
            initialize(grid, count, true);
            auto advance = grid.step(courant, z / factor);
            for (int i = 1; i <= factor * steps; ++i) {
                try {
                    advance();
                } catch (std::exception const& e) {
                    std::fprintf(stderr, "P%d p=%d z=%g %s cells=%d step=%d: %s\n", n, p, z,
                        method ? "imex" : "ader", count, i, e.what());
                    std::array<double, width> missing;
                    missing.fill(std::numeric_limits<double>::quiet_NaN());
                    for (int j = 0; j < count * (factor * steps - i + 1); ++j) {
                        emit(missing);
                    }
                    break;
                }
                dump(grid, count, true);
            }
        }
    }

    static void measure(double z, int method, int repeat, auto& grid) {
        initialize(grid, cells, true);
        auto const start = std::chrono::steady_clock::now();
        auto advance = grid.step(courant, z);
        try {
            for (int s = 0; s < steps; ++s) {
                advance();
            }
        } catch (std::exception const&) {
            // The report requires missing runs to match rejected samples.
            if (repeat < 0) {
                throw;
            }
            return;
        }
        auto const stop = std::chrono::steady_clock::now();
        double const ns = std::chrono::duration<double, std::nano>(stop - start).count();
        double const norm = dump(grid, cells, false);
        if (!(std::isfinite(norm) && norm > 0 && ns > 0)) {
            throw std::runtime_error("Invalid timed solution");
        }
        if (repeat >= 0) {
            std::printf("%d,%d,%g,%s,%d,%d,%d,%.0f,%.17g\n", n, p, z, method ? "imex" : "ader",
                repeat, cells, steps, ns, norm);
        }
    }

    // Repeated DG slope at the cell-periodic wave number. Use the full
    // nonlinear solver for the replay, without any linearized operators.
    static void slope(auto& grid, int method, double z, int l) {
        initialize(grid, 1, false);
        for (int q = 0; q < p; ++q) {
            grid.set(0, q, l, (l == 0 ? light : 0.) + 1.e-9 * DG::nodes[q]);
        }
        auto advance = grid.step(courant, z, false);
        for (int s = 0; s <= 512; ++s) {
            if (s % 64 == 0) {
                std::printf("%d,%d,%g,%s,%d,%d,%.17g\n", n, p, z, method ? "imex" : "ader", l, s,
                    (grid.get(0, p - 1, l) - grid.get(0, 0, l)) / (2.e-9 * DG::nodes[p - 1]));
            }
            if (s != 512) {
                advance();
            }
        }
    }

    // An independently coded specialization must reduce to the existing
    // shifted free-wave CK map for chi=0. In a uniform cell the order-one
    // endpoint with a source must also be the production backward Euler stage.
    static void checks() {
        using Free = implicit_ader::Step<p, experiment::Moments<n>>;
        Endpoint<p, n> grid(5);
        initialize(grid, 5, true);
        std::array<typename Free::Cell, 5> reference;
        for (int i = 0; i < 5; ++i) {
            std::copy_n(grid.u[i].begin(), n + 1, reference[i].begin());
        }
        auto const old = grid.u;
        Free(courant, 0).advance(reference);
        grid.step(courant, 0)();
        for (int i = 0; i < 5; ++i) {
            for (int l = 0; l < fields; ++l) {
                for (int q = 0; q < p; ++q) {
                    double const expected = l <= n ? reference[i][l][q] : old[i][l][q];
                    if (!(std::abs(grid.get(i, q, l) - expected) < 1.e-15)) {
                        throw std::runtime_error("Free-wave CK mismatch");
                    }
                }
            }
        }
        if constexpr (p == 1) {
            Endpoint<p, n> one(1);
            RungeKutta<p> rk(1, n);
            for (double const z : depths) {
                for (int l = 0; l < fields; ++l) {
                    double const x = old[0][l][0];
                    one.set(0, 0, l, x);
                    rk.set(0, 0, l, x);
                }
                one.step(courant, z)();
                rk.step(courant, z)();
                for (int l = 0; l < fields; ++l) {
                    if (!(std::abs(one.get(0, 0, l) - rk.get(0, 0, l)) < 1.e-15)) {
                        throw std::runtime_error("Uniform backward Euler mismatch");
                    }
                }
            }
        }
    }

    // In the graded layer the map at fixed z depends only on the
    // subdivision count. Audit every distinct map used on the base grid.
    static void layer() {
        using Solver = ThermalStep<p, n>;
        // A predictor never reads another cell, so three periodic cells
        // distinguish all offsets (-1, 0, +1) of the one-step operator.
        Endpoint<p, n> grid(3);
        for (double z : depths) {
            Solver const solver(courant, z);
            int previous = 0;
            for (int i = 0; i < steps; ++i) {
                int const count = Solver::pieces(z, 1. / cells, i);
                if (count == 1) {
                    break;
                }
                if (count != previous) {
                    emit(std::array{double(n), double(p), z, double(i), double(count)});
                    impulses(grid, 3, [&] { solver.advance(grid.u, 1. / cells, i); });
                    previous = count;
                }
            }
        }
    }

    static void refine() {
        // Fix opacity and final time. Turn grading off in the same
        // executable, or halve the time step on an unchanged spatial grid.
        for (double z : {1., 3., 10., 30.}) {
            for (int factor : {1, 2, 4, 8}) {
                for (int variant : {0, 1, 2}) {
                    if (variant == 2 && factor > 2) {
                        continue;
                    }
                    int const count = cells * factor;
                    int const sub = variant == 2 ? 2 : 1;
                    double const depth = z / (factor * sub);
                    Endpoint<p, n> grid(count);
                    initialize(grid, count, true);
                    auto advance = grid.step(courant / sub, depth, variant != 0);
                    int extra = 0;
                    int const total = steps * factor * sub;
                    for (int i = 0; i < total; ++i) {
                        if (variant != 0) {
                            extra += ThermalStep<p, n>::pieces(depth, 1. / count, i) - 1;
                        }
                        advance();
                    }
                    emit(std::array{z, double(count), double(variant), double(total), double(extra)});
                    dump(grid, count, true);
                }
            }
        }
    }

    static void run(std::string_view mode) {
        if (mode == "layer") {
            layer();
            return;
        }
        if (mode == "refine") {
            if constexpr (n == 4 && p == 4) {
                refine();
            }
            return;
        }
        if (mode == "sample") {
            checks();
        }
        Endpoint<p, n> ader(cells);
        RungeKutta<p> imex(cells, n);
        if (mode == "time") {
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
        } else if (mode == "sample") {
            Endpoint<p, n> aSmall(stencil), aFine(2 * cells);
            RungeKutta<p> iSmall(stencil, n), iFine(2 * cells, n);
            for (double const z : depths) {
                try {
                    samples(z, 0, aSmall, ader, aFine);
                    samples(z, 1, iSmall, imex, iFine);
                } catch (std::exception const& error) {
                    std::fprintf(
                        stderr, "P%d p=%d z=%g sample failed: %s\n", n, p, z, error.what());
                    throw;
                }
            }
        } else if constexpr (p == 2) {
            Endpoint<p, n> a(1);
            RungeKutta<p> i(1, n);
            for (double const z : {10., 100., 1000.}) {
                for (int l : {0, 1}) {
                    slope(a, 0, z, l);
                    slope(i, 1, z, l);
                }
            }
        }
    }
};

template <int n>
void compare(std::string_view mode) {
    sourceCheck<n>();
    Study<1, n>::run(mode);
    Study<2, n>::run(mode);
    Study<3, n>::run(mode);
    Study<4, n>::run(mode);
}

}    // namespace

int main(int argc, char** argv) {
    equilibrium = argc == 3 && std::string_view(argv[2]) == "equilibrium";
    std::string_view const mode = argc == 2 || equilibrium ? argv[1] : "";
    if (mode == "time") {
        std::puts("degree,order,z,method,repeat,cells,steps,ns,norm_squared");
    } else if (mode == "slope") {
        std::puts("degree,order,z,method,moment,step,relative_slope");
    } else if (mode != "sample" && mode != "layer" && mode != "refine") {
        std::fprintf(stderr, "Usage: thermal sample|time|slope|layer|refine [equilibrium]\n");
        return 1;
    }
    compare<1>(mode);
    compare<2>(mode);
    compare<3>(mode);
    compare<4>(mode);
    return std::fflush(stdout) == 0 ? 0 : 1;
}
