// Dedicated CPU probe for signed periodic sources. Run through HPX.
#include <algorithm>
#include <array>
#include <cfenv>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include <fftw3-hpx-runtime.hpp>
#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>
#include <sys/resource.h>

#include "../../tests/signed_gravity_check.hpp"
#include "amr_collectives.hpp"
#include "amr_launch.hpp"
#include "amr_poisson.hpp"
#include "gravity.hpp"

namespace {
namespace d = amr::distributed;
namespace sg = signed_gravity;
using gravity::Method;

bool signedCase(Method method, bool local) {
    if (local)
        return sg::scalar(method);
    d::PeriodicPoisson field(sg::width, 1., sg::smallG, 0, false, method);
    d::PeriodicPoisson control(sg::width, 1., sg::referenceG, 0, false, method);
    return sg::compare(field, control, field.firstPlane(), [](auto &grid, auto) {
        d::Result result{};
        double const residual = grid.solve(result);
        return std::tuple{result.poissonCycles, residual, result.gravityBytes, result.gravityPackets};
    });
}

constexpr int n = 32;

void exercise(auto &solver, auto const &solve, char const *name, int batch, std::FILE *dump) {
    int first = 0;
    if constexpr (requires { solver.firstPlane(); })
        first = solver.firstPlane();
    std::vector<double> input(solver.scalarSource().size());
    for (std::size_t k = 0; k < input.size(); ++k) {
        auto const i = first * n * n + k;
        input[k] = 1. + .25 * std::sin(.017 * (i + 1)) + .125 * std::cos(.13 * i);
    }
    double elapsed = 0.;
    for (int pass = 0; pass <= batch; ++pass) {
        auto src = solver.scalarSource();
        std::copy(input.begin(), input.end(), src.begin());
        auto const start = std::chrono::steady_clock::now();
        auto const [cycles, residual, bytes, packets] = solve(solver, src);
        auto const stop = std::chrono::steady_clock::now();
        if (pass)
            elapsed += std::chrono::duration<double>(stop - start).count();
        if (dump) {
            std::fprintf(dump, "%s %zu %a %zu %zu\n", name, std::size_t(cycles), residual, bytes, packets);
            for (int i = first; i < first + int(src.size()) / (n * n); ++i)
                for (int j = 0; j < n; ++j)
                    for (int k = 0; k < n; ++k) {
                        auto const a = solver.acceleration(i, j, k);
                        std::array<double, 4> const values{solver.potential(i, j, k), a[0], a[1], a[2]};
                        for (double x : values)
                            if (!std::isfinite(x))
                                throw std::runtime_error("Nonfinite control");
                        if (std::fwrite(values.data(), sizeof(double), 4, dump) != 4)
                            throw std::runtime_error("Cannot save control");
                    }
        }
    }
    if (batch)
        std::printf("%s %.12g\n", name, 1.e6 * elapsed / batch);
}

void ordinary(int batch, std::FILE *dump) {
    for (auto const method : {Method::multigrid, Method::fft}) {
        bool const mg = method == Method::multigrid;
        if (!d::rank()) {
            gravity::Solver serial(n, 1., {.boundary = gravity::Boundary::periodic, .method = method});
            exercise(serial, [](auto &solver, auto source) {
                auto const result = solver.solve(source);
                return std::tuple{result.final.cycles, result.final.relativeResidual,
                                  std::size_t{}, std::size_t{}};
            }, mg ? "serial_mg" : "serial_fft", batch, dump);
        }
        d::PeriodicPoisson field(n, 1., 1., 0, false, method);
        exercise(field, [](auto &solver, auto) {
            d::Result result{};
            double const residual = solver.solve(result);
            return std::tuple{result.poissonCycles, residual, result.gravityBytes, result.gravityPackets};
        }, mg ? "slab_mg" : "slab_fft", batch, dump);
    }
}
}    // namespace

int run(hpx::program_options::variables_map &options) {
    int status = 0;
    try {
        int const batch = options["batch"].as<int>();
        if (int(d::sites()) != options["sites"].as<int>() || (batch > 0 && d::sites() != 1))
            throw std::runtime_error("Unexpected locality count");
        if (batch < 0) {
#if defined(__GLIBC__)
            if (std::getenv("CENTER_TRAPS"))
                feenableexcept(FE_OVERFLOW | FE_DIVBYZERO | FE_INVALID);
#endif
            for (auto const method : {Method::multigrid, Method::fft})
                for (bool const local : {true, false}) {
                    bool ok = false;
                    try {
                        ok = signedCase(method, local);
                    } catch (std::exception const &e) {
                        std::fprintf(stderr, "rejected %s\n", e.what());
                    }
                    bool const failed = d::maximum({double(!ok), 0, 0, 0})[0] != 0;
                    if (!d::rank())
                        std::printf("%s %s %s\n", local ? "serial" : "slab",
                            method == Method::multigrid ? "MG" : "FFT", failed ? "FAIL" : "PASS");
                    status |= failed;
                }
        } else {
            auto file = options["output"].as<std::string>();
            if (d::sites() > 1)
                file += "." + std::to_string(d::rank());
            std::FILE *dump = batch ? nullptr : std::fopen(file.c_str(), "wb");
            if (!batch && d::maximum({double(!dump), 0, 0, 0})[0])
                throw std::runtime_error("Missing output file");
            ordinary(batch, dump);
            if (!batch && d::maximum({double(std::fclose(dump) != 0), 0, 0, 0})[0])
                throw std::runtime_error("Cannot close control");
            rusage usage{};
            getrusage(RUSAGE_SELF, &usage);
            std::printf("rss_kib %ld\n", usage.ru_maxrss);
        }
    } catch (std::exception const &e) {
        std::fprintf(stderr, "Error %s\n", e.what());
        status = 1;
    }
    auto const failed = d::maximum({double(status), 0, 0, 0});
    if (!d::rank())
        hpx::finalize();
    return int(failed[0]);
}

int main(int argc, char **argv) {
    namespace po = hpx::program_options;
    po::options_description options;
    options.add_options()("sites", po::value<int>()->default_value(1), "HPX localities")
        ("batch", po::value<int>()->default_value(-1), "Negative for signed tests, zero for a control")
        ("output", po::value<std::string>()->default_value(""), "Control dump");
    hpx::init_params params;
    params.desc_cmdline = options;
    params.cfg = {"hpx.run_hpx_main!=1", "hpx.stacks.small_size=1048576"};
    fftw_hpx::configure_runtime(params);
    return hpx::init(run, argc, argv, params);
}
