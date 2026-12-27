// Single-core driver for the production gravity methods. One mesh and
// boundary per process. A zero round count performs untimed checks only.
#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <exception>
#include <fstream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "../problem.hpp"

namespace {
using namespace gravity_benchmark;
using Clock = std::chrono::steady_clock;
using gravity::Solver;

double elapsed(Clock::time_point start) {
    return std::chrono::duration<double, std::milli>(Clock::now() - start).count();
}

long peakKiB() {
    std::ifstream status("/proc/self/status");
    std::string key;
    while (status >> key) {
        if (key == "VmHWM:") {
            long value;
            if (status >> value)
                return value;
        }
        std::getline(status, key);
    }
    throw std::runtime_error("Missing peak RSS");
}

struct Mesh {
    int d, n;
    bool wave;
    std::vector<double> rho;

    Mesh(int dimensions, int width, bool periodic)
      : d(dimensions), n(width), wave(periodic), rho(std::size_t(n) * n * (d == 3 ? n : 1)) {
        std::size_t p = 0;
        each([&](int i, int j, int k) { rho[p++] = exact(i, j, k).density; });
    }

    void each(auto visit) const {
        int const depth = d == 3 ? n : 1;
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
                for (int k = 0; k < depth; ++k)
                    visit(i, j, k);
    }

    problems::GravitySample exact(int i, int j, int k) const {
        double const h = length / n;
        std::array<double, 3> const x{(i + .5 - n / 2) * h, (j + .5 - n / 2) * h,
            d == 3 ? (k + .5 - n / 2) * h : 0.};
        if (wave)
            return problems::gravityWave(x, length, mass, G, d);
        return d == 3 ? problems::gravitySphere(x, .375 * length, mass, G) :
                        problems::gravityDisk(x, length, .375 * length, mass, G);
    }
};

// Frozen before timing by the earlier matched MG4 study. The 2D solver
// has no multigrid reference and uses the standard degree-12 tree.
gravity::FmmOptions settings(Mesh const &p) {
    if (p.d == 2)
        return {};
    if (p.wave) {
        switch (p.n) {
        case 8: return {6, 13, 8, true};
        case 16: return {6, 11, 8, true};
        case 32: return {8, 8, 4, true, {36}};
        case 64: return {12, 9, 4, true, {11, 18, 29}};
        }
    } else {
        switch (p.n) {
        case 8: return {6, 4, 8, true};
        case 16: return {6, 4, 4, true};
        case 32: return {10, 4, 8, true, {6, 10}};
        case 64: return {14, 5, 8, true, {7, 10, 17, 26}};
        }
    }
    throw std::invalid_argument("No calibrated FMM for this width");
}

struct Trial {
    std::string name;
    std::unique_ptr<Solver> solver;
    double setup, phi = 0, g = 0;

    Trial(Mesh const &p, std::string const &label, bool timed) : name(label) {
        bool const fft = name == "fft2" || name == "fft4" || name == "fft6";
        bool const fmm = name == "fmm";
        if (!fft && !fmm && name != "mg4" && name != "mg2" && name != "james4" && name != "james2")
            throw std::invalid_argument("Invalid solver");
        auto const bc = p.wave ? Boundary::periodic :
            name.starts_with("james") ? Boundary::james : Boundary::multipole;
        gravity::Options const opts{.boundary = bc, .order = fmm ? 4 : name.back() - '0',
            .gravitationalConstant = G, .tolerance = 1.e-10,
            .method = fft ? Method::fft : fmm ? Method::fmm : Method::multigrid,
            .dimensions = p.d, .fmm = fmm ? settings(p) : gravity::FmmOptions{}};
        auto const start = timed ? Clock::now() : Clock::time_point{};
        solver = std::make_unique<Solver>(p.n, length, opts);
        setup = timed ? elapsed(start) : 0.;
        if (timed)
            solver->solve(p.rho);
    }

    void run(Mesh const &p, int round, bool timed) {
        int const batch = std::clamp(int(4096 / p.rho.size()), 1, 16);
        double solve = 0, force = 0, checksum = 0;
        for (int b = 0; b < batch; ++b) {
            auto const start = timed ? Clock::now() : Clock::time_point{};
            auto const stats = solver->solve(p.rho);
            if (timed)
                solve += elapsed(start);
            if (stats.outsideExpansion || stats.final.relativeResidual > 1.e-10 ||
                stats.screening.relativeResidual > 1.e-10)
                throw std::runtime_error("Invalid reference solve");
            auto const ready = timed ? Clock::now() : Clock::time_point{};
            p.each([&](int i, int j, int k) {
                auto const a = solver->acceleration(i, j, k);
                checksum += a[0] * a[0] + a[1] * a[1] + a[2] * a[2];
            });
            if (timed)
                force += elapsed(ready);
        }
        if (!std::isfinite(checksum) || checksum <= 0)
            throw std::runtime_error("Invalid field");
        if (!round) {
            Error potential, acceleration;
            p.each([&](int i, int j, int k) {
                auto const ref = p.exact(i, j, k);
                potential.add(solver->potential(i, j, k), ref.potential);
                auto const a = solver->acceleration(i, j, k);
                for (int axis = 0; axis < p.d; ++axis)
                    acceleration.add(a[axis], ref.acceleration[axis]);
            });
            phi = potential.relative();
            g = acceleration.relative();
        }
        std::printf("%d,%s,%d,%s,%d,%d,%.10g,%.10g,%.10g,%ld,%.17g,%.17g,%.17g\n", p.d,
            p.wave ? "periodic" : "isolated", p.n, name.c_str(), round, batch, setup, solve / batch,
            force / batch, timed ? 0L : peakKiB(), phi, g, checksum / batch);
        std::fflush(stdout);
    }
};
}    // namespace

int main(int argc, char **argv) {
    try {
        if (argc < 6)
            throw std::invalid_argument("Expected dimension boundary width rounds method...");
        int const d = std::stoi(argv[1]), n = std::stoi(argv[3]), rounds = std::stoi(argv[4]);
        std::string const bc = argv[2];
        if ((d != 2 && d != 3) || n < 8 || n > 256 || !std::has_single_bit(unsigned(n)) ||
            (bc != "periodic" && bc != "isolated") || rounds < 0 || (!rounds && argc != 6))
            throw std::invalid_argument("Invalid comparison");
        Mesh const p(d, n, bc == "periodic");
        std::vector<Trial> cases;
        for (int i = 5; i < argc; ++i)
            cases.emplace_back(p, argv[i], rounds != 0);
        for (int r = 0; r < std::max(rounds, 1); ++r)
            for (std::size_t i = 0; i < cases.size(); ++i)
                cases[(i + r) % cases.size()].run(p, r, rounds != 0);
    } catch (std::exception const &e) {
        std::fprintf(stderr, "%s\n", e.what());
        return 1;
    }
}
