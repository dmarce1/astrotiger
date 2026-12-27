// Read a set of methods for one grid and rotate them across timed rounds.
#include <algorithm>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <exception>
#include <fstream>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "periodic_fft.hpp"
#include "problem.hpp"

namespace {
using namespace gravity_benchmark;
using Clock = std::chrono::steady_clock;

double ms(Clock::time_point start) {
    return std::chrono::duration<double, std::milli>(Clock::now() - start).count();
}

// Read in a fresh process per method during screening, before any other
// solver is constructed. Includes the executable, input, scratch and tables.
long peakKiB() {
    std::ifstream file("/proc/self/status");
    std::string key;
    while (file >> key) {
        if (key == "VmHWM:") {
            long peak = 0;
            file >> peak;
            return peak;
        }
        std::getline(file, key);
    }
    return 0;
}

struct Case {
    std::string name;
    int order;
    gravity::FmmOptions tune;
    std::unique_ptr<gravity::Solver> solver;
    std::unique_ptr<PeriodicFft> fft;
    bool checkOnly;
    double setup, phi, g;
    long peak;

    void prepare(Problem const& p) {
        if (name == "fft" || name == "fft2" || name == "fft4") {
            if (!p.periodic || order != (name == "fft2" ? 2 : 4))
                throw std::invalid_argument("Invalid FFT boundary or order");
            auto const start = checkOnly ? Clock::time_point{} : Clock::now();
            fft = std::make_unique<PeriodicFft>(p.n, name == "fft" ? 0 : order);
            setup = checkOnly ? 0 : ms(start);
            return;
        }
        bool const fmm = name.starts_with("fmm");
        if (!fmm && name != "mg" && name != "james")
            throw std::runtime_error("Unknown method");
        auto const boundary = p.periodic ? Boundary::periodic :
            name == "james"              ? Boundary::james :
                                           Boundary::multipole;
        gravity::Options const opts{.boundary = boundary,
            .order = order,
            .gravitationalConstant = G,
            .degree = 4,
            .tolerance = 1.e-10,
            .method = fmm ? Method::fmm : Method::multigrid,
            .fmm = fmm ? tune : gravity::FmmOptions{}};
        auto const start = checkOnly ? Clock::time_point{} : Clock::now();
        solver = std::make_unique<gravity::Solver>(p.n, length, opts);
        setup = checkOnly ? 0 : ms(start);
    }

    void check(Problem const& p, auto const& method) {
        Error potential, force;
        p.each([&](int i, int j, int k) {
            auto const ref = p.exact(i, j, k);
            potential.add(method.potential(i, j, k), ref.potential);
            auto const a = method.acceleration(i, j, k);
            for (int d = 0; d < 3; ++d)
                force.add(a[d], ref.acceleration[d]);
        });
        phi = potential.relative();
        g = force.relative();
        peak = peakKiB();
    }

    void measure(Problem const& p, int round, int batch, bool screen) {
        if (fft)
            run(*fft, p, round, batch, screen);
        else
            run(*solver, p, round, batch, screen);
    }

    void run(auto& method, Problem const& p, int round, int batch, bool screen) {
        double solve = 0, force = 0, checksum = 0;
        for (int b = 0; b < batch; ++b) {
            auto const start = checkOnly ? Clock::time_point{} : Clock::now();
            auto const stats = method.solve(p.rho);
            if (!checkOnly)
                solve += ms(start);
            if (stats.outsideExpansion || stats.final.relativeResidual > 1.e-10 ||
                stats.screening.relativeResidual > 1.e-10)
                throw std::runtime_error("Unconverged gravity solve");
            auto const ready = checkOnly ? Clock::time_point{} : Clock::now();
            p.each([&](int i, int j, int k) {
                auto const v = method.acceleration(i, j, k);
                checksum += v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
            });
            if (!checkOnly)
                force += ms(ready);
        }
        if (!std::isfinite(checksum) || checksum <= 0)
            throw std::runtime_error("Invalid force");
        if (round == 0)
            check(p, method);
        std::printf("%s,%d,%s,%d,%d,%d,%d,%d,%d,%d,%.9g,%.9g,%.9g,%ld,%.16g,%.16g,%.12g\n",
            p.periodic ? "periodic" : "isolated", p.n, name.c_str(), order, tune.degree,
            tune.separation2, tune.leaf, int(tune.smooth), round, batch, setup, solve / batch,
            force / batch, screen ? peak : 0, phi, g, checksum / batch);
        std::fflush(stdout);
    }
};
}    // namespace

int main(int argc, char** argv) {
    try {
        if (argc != 4)
            throw std::invalid_argument("Expected periodic|isolated N rounds (0 for screening, -1 for validation)");
        std::string const problem = argv[1];
        int const n = std::stoi(argv[2]), rounds = std::stoi(argv[3]);
        if ((problem != "periodic" && problem != "isolated") || n < 4 || n > 512 ||
            !std::has_single_bit(unsigned(n)) || rounds < -1)
            throw std::invalid_argument("Invalid problem or sweep size");
        Problem p(n, problem == "periodic");
        std::vector<Case> cases;
        std::string name;
        while (std::cin >> name) {
            Case c{};
            c.name = name;
            c.checkOnly = rounds < 0;
            auto& t = c.tune;
            if (!(std::cin >> c.order >> t.degree >> t.separation2 >> t.leaf >> t.smooth))
                throw std::invalid_argument("Invalid method row");
            if (name == "fmm_cut") {
                for (int& cut : t.degreeCuts2)
                    if (!(std::cin >> cut))
                        throw std::invalid_argument("Expected four squared degree cutoffs");
                for (int cut : t.degreeCuts2)
                    if (cut)
                        c.name += "_" + std::to_string(cut);
            }
            c.prepare(p);
            if (rounds > 0) {
                if (c.fft)
                    c.fft->solve(p.rho);
                else
                    c.solver->solve(p.rho);
            }
            cases.push_back(std::move(c));
        }
        int const count = int(cases.size());
        if (!count || (rounds <= 0 && count != 1))
            throw std::invalid_argument("Expected one case per screening process");
        int const batch = n == 8 ? 8 : n == 16 ? 2 : 1;
        for (int r = 0; r < std::max(1, rounds); ++r)
            for (int pos = 0; pos < count; ++pos)
                cases[(pos + r) % count].measure(p, r, batch, rounds <= 0);
    } catch (std::exception const& e) {
        std::fprintf(stderr, "%s\n", e.what());
        return 1;
    }
}
