// Strong scaling of cell-centered, second- and fourth-order forces with one driver per
// HPX locality. FFT_REPS=0 performs the accuracy checks without timing.
// FFT_TUNE=1 selects the two 3D fourth-order FFTs for a packet sweep.
// FFT_ISOLATED=1 compares 3D isolated FFTs with distributed and serial MG.
#include <algorithm>
#include <array>
#include <bit>
#include <charconv>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <stdexcept>
#include <string_view>
#include <system_error>
#include <type_traits>
#include <vector>

#include <fftw3-hpx-runtime.hpp>
#include <hpx/collectives/all_reduce.hpp>
#include <hpx/hpx_init.hpp>
#include <hpx/serialization/array.hpp>

#include "amr_collectives.hpp"
#include "amr_launch.hpp"
#include "amr_poisson.hpp"
#include "distributed_fft.hpp"
#include "problem.hpp"

namespace gravity_benchmark {
namespace dist = amr::distributed;
namespace c = hpx::collectives;
using Clock = std::chrono::steady_clock;
using Norms = std::array<long double, 4>;

struct AddNorms {
    Norms operator()(Norms a, Norms const &b) const {
        for (std::size_t i = 0; i < a.size(); ++i)
            a[i] += b[i];
        return a;
    }

    template <class Archive>
    void serialize(Archive &, unsigned) {}
};

Norms globalNorms(Norms const &local) {
    if (dist::sites() == 1)
        return local;
    static std::size_t generation = 0;
    return c::all_reduce("/octoII/benchmark/gravity/norms/", Norms(local), AddNorms{},
        c::num_sites_arg{dist::sites()}, c::this_site_arg{dist::rank()},
        c::generation_arg{++generation}).get();
}

struct Field {
    int n, dimensions, order;
    Boundary boundary;
    int reps;
    bool isolatedStudy = false;

    problems::GravitySample exact(int i, int j, int k) const {
        double const h = length / n;
        std::array<double, 3> const x{(i + .5 - n / 2) * h, (j + .5 - n / 2) * h,
            dimensions == 3 ? (k + .5 - n / 2) * h : 0};
        if (boundary == Boundary::periodic)
            return problems::gravityWave(x, length, mass, G, dimensions);
        constexpr double radius = .375 * length;
        return dimensions == 2 ? problems::gravityDisk(x, length, radius, mass, G) :
                                 problems::gravitySphere(x, radius, mass, G);
    }

    Clock::time_point start() const {
        if (!reps)
            return {};
        dist::maximum({});
        return Clock::now();
    }

    double finish(Clock::time_point begin, bool valid = true) const {
        double const ms = reps ?
            std::chrono::duration<double, std::milli>(Clock::now() - begin).count() : 0;
        auto const result = dist::maximum({ms, double(!valid), 0, 0});
        if (result[1])
            throw std::runtime_error("Nonfinite gravity result");
        return result[0];
    }

    template <class Solver, class... Args>
    void measure(char const *method, Args const &...args) const {
        auto const begin = start();
        Solver solver(n, length, args...);
        double const setup = finish(begin);
        int first = 0, end = n;
        if constexpr (!std::is_same_v<Solver, gravity::Solver>) {
            first = solver.firstPlane();
            end = first + solver.planeCount();
        }
        int const depth = dimensions == 2 ? 1 : n;
        auto const each = [&](auto const &visit) {
            for (int i = first; i < end; ++i)
                for (int j = 0; j < n; ++j)
                    for (int k = 0; k < depth; ++k)
                        visit(i, j, k);
        };

        std::size_t cycles = 0;
        double residual = 0, boundaryMs = 0;
        std::size_t bytes = 0, packets = 0;
        using Timings = gravity::DistributedFft::Timings;
        auto const run = [&](Timings &times) {
            // Each solver consumes its source. Refill only this site's
            // slab before the synchronization, outside the timed region.
            auto rho = solver.scalarSource();
            std::size_t p = 0;
            each([&](int i, int j, int k) { rho[p++] = exact(i, j, k).density; });
            auto const ready = start();
            if constexpr (std::is_same_v<Solver, gravity::Solver>) {
                auto const stats = solver.solve(rho);
                if (stats.outsideExpansion)
                    throw std::runtime_error("Mass outside the multipole expansion");
                cycles = stats.final.cycles;
                residual = stats.final.relativeResidual;
            } else if constexpr (std::is_same_v<Solver, dist::PeriodicPoisson> ||
                                 std::is_same_v<Solver, dist::IsolatedPoisson>) {
                dist::Result stats{};
                if constexpr (std::is_same_v<Solver, dist::IsolatedPoisson>) {
                    double seconds = 0;
                    residual = solver.solve(stats, reps ? &seconds : nullptr);
                    if (solver.outsideExpansion())
                        throw std::runtime_error("Mass outside the multipole expansion");
                    bytes = stats.poissonBytes;
                    packets = stats.poissonPackets;
                    boundaryMs = 1000 * seconds;
                } else {
                    residual = solver.solve(stats);
                }
                cycles = stats.poissonCycles;
            } else {
                solver.solve(reps ? &times : nullptr);
            }
            // Consume all force components without allocating a force grid.
            double norm = 0;
            each([&](int i, int j, int k) {
                auto const a = solver.acceleration(i, j, k);
                for (int d = 0; d < dimensions; ++d)
                    norm += a[d] * a[d];
            });
            double const elapsed = finish(ready, std::isfinite(norm) && std::isfinite(residual) &&
                std::isfinite(times.redistribute) && std::isfinite(times.transforms) &&
                std::isfinite(boundaryMs));
            if (reps) {
                auto const peak = dist::maximum({times.redistribute, times.transforms, boundaryMs, 0});
                times = {peak[0], peak[1]};
                boundaryMs = peak[2];
            }
            return elapsed;
        };

        Timings parts;
        double const cold = run(parts);
        std::vector<double> times(reps), exchanges(reps), transforms(reps);
        std::vector<double> boundaries(isolatedStudy ? reps : 0);
        for (int sample = 0; sample < reps; ++sample) {
            times[sample] = run(parts);
            exchanges[sample] = parts.redistribute;
            transforms[sample] = parts.transforms;
            if (isolatedStudy)
                boundaries[sample] = boundaryMs;
        }

        // Logical payloads in the final solve, excluding HPX collective internals.
        // Compute each maximum independently, outside the timed interval.
        if (isolatedStudy) {
            if constexpr (std::is_same_v<Solver, gravity::DistributedFft>) {
                bytes = solver.bytes();
                packets = solver.packets();
            }
            auto const peak = dist::maximum({double(bytes), double(packets), 0, 0});
            bytes = std::size_t(peak[0]);
            packets = std::size_t(peak[1]);
        }

        Error phi, g;
        each([&](int i, int j, int k) {
            auto const ref = exact(i, j, k);
            phi.add(solver.potential(i, j, k), ref.potential);
            auto const a = solver.acceleration(i, j, k);
            for (int d = 0; d < dimensions; ++d)
                g.add(a[d], ref.acceleration[d]);
        });
        auto const sum = globalNorms({phi.difference, phi.reference, g.difference, g.reference});
        double const ep = Error{sum[0], sum[1]}.relative();
        double const eg = Error{sum[2], sum[3]}.relative();
        if (dist::rank() == 0) {
            auto const median = [this](std::vector<double> &samples) {
                std::sort(samples.begin(), samples.end());
                return reps ? .5 * (samples[(reps - 1) / 2] + samples[reps / 2]) : 0.;
            };
            std::printf("%zu,%d,%s,%d,%d,%s,%d,%.9g,%.9g,%.9g,%.9g,%.9g,%.16g,%.16g,%zu,%.10g",
                dist::sites(), dimensions, boundary == Boundary::periodic ? "periodic" : "isolated",
                n, order, method, reps, setup, cold, median(times), median(exchanges),
                median(transforms), ep, eg, cycles, residual);
            if (isolatedStudy)
                std::printf(",%.9g,%zu,%zu", median(boundaries), bytes, packets);
            std::putchar('\n');
            std::fflush(stdout);
        }
    }
};

int parameter(char const *key, int fallback) {
    char const *value = std::getenv(key);
    if (!value)
        return fallback;
    auto const end = value + std::string_view(value).size();
    int result = 0;
    auto const parsed = std::from_chars(value, end, result);
    return parsed.ec == std::errc{} && parsed.ptr == end ? result : -1;
}

void benchmark() {
    // Read inputs once on the console so a missing environment variable
    // on a remote worker cannot desynchronize the solver collectives.
    std::array<double, 4> settings{};
    if (dist::rank() == 0) {
        int const n = parameter("FFT_N", 32), reps = parameter("FFT_REPS", 3);
        int const tune = parameter("FFT_TUNE", 0);
        int const isolated = parameter("FFT_ISOLATED", 0);
        bool const invalidMode = tune < 0 || tune > 1 || isolated < 0 || isolated > 1 ||
            (tune && isolated);
        settings = {double(n), double(reps), double(n < 4 || reps < 0 || invalidMode),
            isolated ? 2. : double(tune)};
    }
    settings = dist::maximum(settings);
    int const n = int(settings[0]), reps = int(settings[1]);
    if (settings[2] || !std::has_single_bit(unsigned(n)) ||
        std::size_t(n) > std::vector<double>().max_size() / n / n)
        throw std::invalid_argument("FFT_N must be a power of two >= 4 and FFT_REPS nonnegative, "
                                    "FFT_TUNE and FFT_ISOLATED are mutually exclusive 0/1 flags");
    bool const isolatedStudy = settings[3] == 2;
    if (dist::rank() == 0)
        std::printf("sites,dimensions,boundary,n,order,method,reps,setup_ms,first_ms,warm_ms,"
                    "redistribute_ms,transforms_ms,phi_l2,g_l2,cycles,residual%s\n",
            isolatedStudy ? ",boundary_ms,max_bytes,max_packets" : "");
    for (int d : {2, 3}) {
        for (Boundary b : {Boundary::periodic, Boundary::multipole}) {
            if (isolatedStudy && (d != 3 || b == Boundary::periodic))
                continue;
            if (settings[3] == 1) {
                if (d == 3)
                    Field{n, d, 4, b, reps}.measure<gravity::DistributedFft>("hpxfft", G, b, d, 4);
                continue;
            }
            Field const field{n, d, 2, b, reps, isolatedStudy};
            field.measure<gravity::DistributedFft>("hpxfft", G, b, d, 2);
            if (d != 3)
                continue;
            Field const higher{n, d, 4, b, reps, isolatedStudy};
            higher.measure<gravity::DistributedFft>("hpxfft", G, b, d, 4);
            if (b == Boundary::periodic) {
                field.measure<dist::PeriodicPoisson>("mg_distributed", G);
                continue;
            }
            if (isolatedStudy)
                field.measure<dist::IsolatedPoisson>("mg_distributed", G, 4);
            if (dist::sites() == 1) {
                gravity::Options const options{.boundary = b, .order = 2,
                    .gravitationalConstant = G, .degree = 4, .tolerance = 1.e-11};
                field.measure<gravity::Solver>("mg_multipole", options);
            }
        }
    }
}
}    // namespace gravity_benchmark

int hpx_main() {
    namespace dist = amr::distributed;
    int failed = 0;
    try {
        gravity_benchmark::benchmark();
    } catch (std::exception const &e) {
        std::fprintf(stderr, "Gravity benchmark on site %zu: %s\n", dist::rank(), e.what());
        failed = 1;
    }
    // All plans have left scope before the console requests shutdown.
    failed = int(dist::maximum({double(failed), 0, 0, 0})[0]);
    if (dist::rank() == 0)
        hpx::finalize();
    return failed;
}

int main(int argc, char **argv) {
    hpx::init_params params;
    params.cfg = {"hpx.run_hpx_main!=1", "hpx.stacks.small_size=1048576"};
    fftw_hpx::configure_runtime(params);
    return hpx::init(argc, argv, params);
}
