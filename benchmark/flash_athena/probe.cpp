// A standalone matched-data check. Run --check on both trees before using --time.
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <iostream>
#include <span>
#include <stdexcept>
#include <string_view>
#include <utility>
#include <vector>

#include "gravity_boundary.hpp"
#include "mhd_volume_ct.hpp"

namespace {

using namespace mhd::volume;
using gravity::detail::Mesh;
using gravity::detail::Multipoles;

void require(bool ok) {
    if (!ok)
        throw std::runtime_error("Invalid probe result");
}

void save(std::span<double const> values) {
    for (double x : values)
        require(std::isfinite(x));
    std::cout.write(reinterpret_cast<char const *>(values.data()), values.size_bytes());
}

void save(double x) {
    save(std::span(&x, 1));
}

void measure(bool timing, char const *name, int count, auto const &work) {
    if (!timing) {
        for (int i = 0; i < count; ++i)
            save(work(i));
        return;
    }
    using namespace std::chrono;
    double sum = 0;
    auto const start = steady_clock::now();
    for (int i = 0; i < count; ++i)
        sum += work(i);
    auto const ns = duration_cast<nanoseconds>(steady_clock::now() - start).count();
    require(std::isfinite(sum));
    std::cout << name << ',' << count << ',' << ns << ',' << std::hexfloat << sum << '\n';
}

void volume(bool timing, char const *name, Shock kind, RiemannSolver solver, int n) {
    auto &hydro = globalOptions.hydro;
    hydro.mhdCleaning = MhdCleaning::ct;
    hydro.gamma = kind == Shock::brio ? 2. : kind == Shock::rotor ? 1.4 : 5. / 3;
    hydro.mhdSolver = solver;
    ConstrainedGrid grid(kind, n);
    if (!timing && n == 8) {
        // Exhaust the retry loop, then take a normal step on the same grid.
        bool rejected = false;
        try {
            grid.advance(0);
        } catch (std::runtime_error const &) {
            rejected = true;
        }
        require(rejected);
    }
    measure(timing, name, 5, [&](int step) {
        double const dt = grid.advance(step == 4 ? 1.e-6 : 1.);
        require(dt > 0 && (step != 4 || dt == 1.e-6));
        if (!timing) {
            for (int i = 0; i < grid.size(); ++i) {
                require(grid.state(i).sanityCheck());
                save(grid.state(i));
            }
            save(grid.totals());
            save(grid.expected());
            save(grid.maxDivergence());
        }
        return dt;
    });
    auto const total = grid.totals();
    for (int f = 0; f < State::kPsi; ++f)
        require(std::abs(total[f] - grid.expected()[f]) < 3.e-10);
    require(grid.maxDivergence() < 1.e-10);
}

std::vector<double> density(int n, bool sparse) {
    std::vector<double> rho(n * n * n);
    for (int i = 0; i < n * n * n; ++i)
        if (!sparse || i % 31 == 0)
            rho[i] = (1 + i % 19) / 32.;
    return rho;
}

void boundary(bool timing, char const *name, int n, int degree, bool sparse, int count) {
    Mesh mesh(n, 2);
    auto const rho = density(n, sparse);
    measure(timing, name, count, [&](int i) {
        bool const outside = gravity::detail::multipole(mesh, rho, degree);
        return mesh.phi[mesh.face(i % 6, 1, 2)] + outside;
    });
    if (timing)
        return;
    save(mesh.phi);
    gravity::MultipoleMoments raw(degree);
    raw.add({-0., .25, -.0}, 1.);
    raw.add({-.125, -.25, .0625}, -.25);
    save(Multipoles::peak(raw));
    Multipoles const points(n, std::move(raw), degree, 1.);
    Multipoles const cells(n, rho, degree);
    for (auto const *expansion : {&points, &cells}) {
        save(expansion->outside());
        for (auto derivative : {std::array{0, 0, 0}, std::array{1, 0, 2}, std::array{3, 3, 3}}) {
            expansion->fill(mesh, derivative, 1.75);
            save(mesh.phi);
        }
    }
}

void solve(bool timing, int n) {
    gravity::Solver solver(n, 1., {.order = 4, .degree = 8});
    auto const rho = density(n, false);
    measure(timing, "poisson8", 2, [&](int) {
        auto const result = solver.solve(rho);
        require(result.final.relativeResidual < 1.e-10);
        if (!timing) {
            save(result.final.cycles);
            save(result.outsideExpansion);
            for (int i = 0; i < n; ++i)
                for (int j = 0; j < n; ++j) {
                    save(solver.potentialRow(i, j));
                    for (int k = 0; k < n; ++k)
                        save(solver.acceleration(i, j, k));
                }
        }
        return result.final.relativeResidual;
    });
}

}    // namespace

int main(int argc, char **argv) {
    bool const timing = argc == 2 && std::string_view(argv[1]) == "--time";
    if (!timing && !(argc == 2 && std::string_view(argv[1]) == "--check"))
        return 2;
    std::cout.exceptions(std::ios::badbit | std::ios::failbit);
    if (!timing) {
        for (auto solver : {RiemannSolver::hll, RiemannSolver::hlld})
            for (auto kind : {Shock::brio, Shock::ryu, Shock::ot, Shock::rotor, Shock::blast,
                     Shock::axial, Shock::sheet})
                volume(false, "", kind, solver, 8);
        for (int degree : {0, 1, 2, 4, 8, 16})
            for (int n : {5, 9, 16})
                boundary(false, "", n, degree, n == 9, 1);
        gravity::MultipoleMoments bad(1);
        bad.add({1.e200, 0., 0.}, 1.);
        bool rejected = false;
        try {
            Multipoles::peak(bad);
        } catch (std::invalid_argument const &) {
            rejected = true;
        }
        require(rejected);
    }
    volume(timing, "ot_hll", Shock::ot, RiemannSolver::hll, 20);
    volume(timing, "ot_hlld", Shock::ot, RiemannSolver::hlld, 20);
    volume(timing, "brio_hlld", Shock::brio, RiemannSolver::hlld, 20);
    boundary(timing, "dense4", 32, 4, false, 10);
    boundary(timing, "dense8", 32, 8, false, 5);
    boundary(timing, "sparse8", 33, 8, true, 7);
    boundary(timing, "dense16", 32, 16, false, 2);
    solve(timing, 32);
}
