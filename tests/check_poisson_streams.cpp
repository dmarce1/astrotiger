// Repeated fixed V-cycles on the same channel communicator, including
// empty owners and a zero-source shortcut between distinct right sides.
#include <bit>
#include <charconv>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <stdexcept>
#include <string_view>
#include <system_error>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>

#include "amr_apex.hpp"
#include "amr_collectives.hpp"
#include "amr_launch.hpp"
#include "amr_poisson.hpp"

namespace poisson_streams {
namespace d = amr::distributed;

int option(char const *name, int fallback) {
    auto const *value = std::getenv(name);
    if (!value) return fallback;
    auto const *end = value + std::string_view(value).size();
    int result;
    auto const parsed = std::from_chars(value, end, result);
    if (parsed.ec != std::errc{} || parsed.ptr != end || result < 1)
        throw std::invalid_argument(name);
    return result;
}

int verify(int n, int solves, bool device, bool timed) {
    OCTOII_APEX_PHASE(verifyTime, "poisson.verify");
    d::PeriodicPoisson field(n, 1., .7, 24, device);
    auto source = field.scalarSource();
    size_t const offset = size_t(field.firstPlane()) * n * n;
    if (d::rank() == (d::sites() == 1 ? 0u : 1u))
        source.front() = std::numeric_limits<double>::quiet_NaN();
    d::Result rejected;
    int errors = 0;
    try {
        field.solve(rejected);
        ++errors;
    } catch (std::invalid_argument const &) {
    }

    std::uint64_t hash = 0;
    size_t packets = 0, bytes = 0;
    for (int pass = 0; pass <= solves; ++pass) {
        bool const zero = !timed && pass == 1;
        for (size_t i = 0; i < source.size(); ++i)
            source[i] = zero ? 1. : 1. + ((offset + i + 5 * size_t(pass)) % 13) * .015625;
        d::Result report;
        using Clock = std::chrono::steady_clock;
        if (timed) d::maximum({});
        auto const start = timed ? Clock::now() : Clock::time_point{};
        double const residual = field.solve(report);
        if (timed) {
            double const ms = std::chrono::duration<double, std::milli>(Clock::now() - start).count();
            double const worst = d::maximum({ms, 0, 0, 0})[0];
            if (!d::rank() && pass)
                std::printf("solve %d %d %.9g\n", n, pass, worst);
        }
        size_t const cells = zero ? 0 : source.size();
        errors += !(residual >= 0 && residual <= 1.e-11);
        errors += report.poissonCells != cells || report.gpuPoissonCells != (device ? cells : 0);
        errors += report.poissonCycles != (zero ? 0u : 24u);
        errors += report.poissonPackets != report.gravityPackets || report.poissonBytes != report.gravityBytes;
        if (source.empty() || d::sites() == 1)
            errors += report.poissonPackets != 0 || report.poissonBytes != 0;
        // At width two the last active site only sends faces. It owns one
        // plane, so each of the 32 colors per cycle sends two doubles once.
        if (n == 2 && d::rank() == 1) {
            size_t const faces = zero ? 0 : 24 * 32;
            errors += report.poissonPackets != faces || report.poissonBytes != 2 * sizeof(double) * faces;
        }
        errors += bool(field.deviceSlab()) != (device && !source.empty());
        packets += report.poissonPackets;
        bytes += report.poissonBytes;
        auto const mix = [&](double x) {
            hash = std::rotl(hash, 13) * 0x9e3779b97f4a7c15ULL + std::bit_cast<std::uint64_t>(x);
        };
        mix(residual);
        mix(field.background());
        for (double v : field.potentialSlab()) {
            errors += !std::isfinite(v) || (zero && v != 0.);
            mix(v);
        }
    }
    std::printf("field %zu %d %d %zu %zu %016llx %d\n", d::rank(), n, solves,
        bytes, packets, static_cast<unsigned long long>(hash), errors);
    return errors;
}

}    // namespace poisson_streams

HPX_PLAIN_ACTION(poisson_streams::verify, verifyPoissonStreams_action);

int hpx_main(int, char **) {
    bool const device = std::getenv("POISSON_DEVICE");
    bool const timed = std::getenv("POISSON_TIME");
    int const solves = poisson_streams::option("POISSON_REPEATS", 2);
    int const width = poisson_streams::option("POISSON_WIDTH", 0);
    if (width && (width < 2 || width > 64 || !std::has_single_bit(unsigned(width))))
        throw std::invalid_argument("POISSON_WIDTH must be a power of two from 2 to 64");
    if (solves == std::numeric_limits<int>::max())
        throw std::invalid_argument("Too many Poisson solves");
    auto const ids = hpx::find_all_localities();
    int errors = 0;
    for (int n : {2, 4, 8, 16, 32, 64}) {
        if (width ? n != width : n > 16)
            continue;
        std::vector<hpx::future<int>> checks;
        for (auto const &id : ids)
            checks.push_back(hpx::async<verifyPoissonStreams_action>(id, n, solves, device, timed));
        for (auto &check : checks)
            errors += check.get();
    }
    std::printf("Poisson streams on %zu sites, errors %d\n", ids.size(), errors);
    hpx::finalize();
    return errors ? 1 : 0;
}

int main(int argc, char **argv) {
    hpx::init_params params;
    params.cfg = {"hpx.stacks.small_size=1048576"};
    return hpx::init(argc, argv, params);
}
