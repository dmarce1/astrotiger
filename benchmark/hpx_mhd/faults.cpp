// Test-only driver linked to a fault-injected copy of the HPX launcher.
#include <algorithm>
#include <array>
#include <atomic>
#include <cstddef>
#include <cstdio>
#include <cstring>
#include <exception>
#include <iterator>
#include <source_location>
#include <span>
#include <stdexcept>
#include <vector>

#include <hpx/future.hpp>
#include <hpx/hpx_init.hpp>

#include "amr_collectives.hpp"
#include "amr_mhd.hpp"
#include "mhd_problems.hpp"
#include "options.hpp"

namespace fault {
bool attach = false, drained = false, truncate = false, reject = false;
int injected = 0;
}    // namespace fault

namespace {
using namespace amr::distributed;

void require(bool ok, std::source_location where = std::source_location::current()) {
    if (!ok) {
        std::fprintf(stderr, "fault test failed at line %u\n", where.line());
        throw std::runtime_error("Distributed MHD fault check failed");
    }
}

// Synthetic actions exercise the same launch, attachment, join and accounting code.
enum class Case { ok, idle, launch, attach, local, remote, unpack, reject };

void dispatch(Case kind) {
    size_t const n = sites();
    size_t const last = n - 1;
    std::atomic<size_t> mask{0}, first{0};
    MagneticTraffic traffic;
    bool local = false, accepted = false, threw = false;
    fault::attach = kind == Case::attach;
    fault::drained = false;
    try {
        accepted = magneticBatches(n + size_t(kind == Case::launch), traffic, [&](size_t i) {
            MagneticJob job{};
            if (kind != Case::idle || i != last) {
                job.dimensions = -1;
                job.width = int(i);
                job.order = i == last ? int(kind == Case::remote) + 2 * int(kind == Case::reject) : 0;
                job.shape.push_back(1);
            }
            return job;
        }, [&] {
            local = true;
            if (kind == Case::local) {
                throw std::runtime_error("local failure");
            }
        }, [&](size_t i, std::span<double const> data) {
            require(data.size() == 1 && data[0] == double(i));
            size_t empty = 0;
            first.compare_exchange_strong(empty, i);
            require(!(mask.fetch_or(size_t(1) << i) & (size_t(1) << i)));
            if (kind == Case::unpack && i == last) {
                throw std::runtime_error("unpack failure");
            }
        });
    } catch (std::exception const &) {
        threw = true;
    }
    auto const full = (size_t(1) << n) - 2;
    bool const missing = kind == Case::idle || kind == Case::attach ||
        kind == Case::remote || kind == Case::reject;
    require(mask == (missing ? full - (size_t(1) << last) : full));
    require(local == (kind != Case::launch && kind != Case::attach));
    require(threw == (kind != Case::ok && kind != Case::idle && kind != Case::reject));
    if (!threw) {
        require(accepted == (kind != Case::reject));
        auto const jobs = last - size_t(kind == Case::idle);
        require(traffic.buffers == 2 * jobs);
        require(traffic.bytes == jobs * (7 * sizeof(int) + 6 * sizeof(double)) -
            size_t(kind == Case::reject) * sizeof(double));
    }
    if (kind == Case::attach) {
        require(fault::drained);
    }
    if (kind == Case::ok && n > 2) {
        require(first != 1);
    }
    fault::attach = false;
}

using Grid = amr::MHD<2, 3>;

Grid initial() {
    Grid mesh(16, 1, amr::LayoutMode::octree, 2);
    mesh.initialize([](auto const &x) { return mhd::alfvenWave(x); },
        [](auto const &x) { return mhd::alfvenPotential(x); }, mhd::alfvenBackground<2>, false);
    std::vector<std::vector<amr::PointD<2>>> tags(1);
    tags[0].push_back({});
    require(mesh.regrid(amr::makeLayout<2>(16, tags, amr::LayoutMode::octree, 2)));
    return mesh;
}

void retry() {
    constexpr auto subcycle = amr::TimeStepping::subcycle;
    globalOptions.hydro.integrator = "ader";
    globalOptions.amr.distributed = true;
    auto mesh = initial();
    fault::truncate = true;
    bool detected = false;
    try {
        mesh.advance(0., 1e-5, subcycle);
    } catch (std::runtime_error const &error) {
        detected = std::strstr(error.what(), "residual size") != nullptr;
    }
    require(detected && !fault::truncate);
    fault::reject = true;
    double const dt = mesh.advance(0., 1e-5, subcycle);
    require(dt == 5e-6 && mesh.lastFineSteps() == 2 && fault::injected == 1);
    auto const retries = mesh.lastTraffic();
    require(retries.buffers == (sites() - 1) * 8);
    auto reference = initial();
    globalOptions.amr.distributed = false;
    require(reference.advance(0., dt, subcycle) == dt);
    require(mesh.size() == reference.size());
    for (size_t p = 0; p < mesh.size(); ++p) {
        for (int f = 0; f < 9; ++f) {
            auto const &a = mesh.state(p)[f];
            auto const &b = reference.state(p)[f];
            for (size_t m = 0; m < a.size(); ++m) {
                require(a[m].size() == b[m].size());
                if (a[m].size()) {
                    require(!std::memcmp(std::begin(a[m]), std::begin(b[m]), a[m].size() * sizeof(double)));
                }
            }
        }
        auto const &a = mesh.potential(p);
        auto const &b = reference.potential(p);
        require(a.size() == b.size() && !std::memcmp(a.data(), b.data(), a.size() * sizeof(Grid::Potential)));
    }
    std::printf("rollback exact dt=%.12g buffers=%zu bytes=%zu cells=%zu\n",
        dt, retries.buffers, retries.bytes, retries.cells);
}
}    // namespace

int hpx_main() {
    int status = 0;
    try {
        std::printf("handle double-vector=%zu size_t=%zu\n",
            sizeof(hpx::future<std::vector<double>>), sizeof(hpx::future<size_t>));
        require(sites() >= 2 && sites() <= 8);
        for (auto kind : {Case::ok, Case::idle, Case::launch, Case::attach, Case::local,
                 Case::remote, Case::unpack, Case::reject, Case::ok}) {
            dispatch(kind);
        }
        retry();
        std::printf("passed sites=%zu delayed, idle, launch, attach, local, remote, unpack, reject, malformed\n",
            sites());
    } catch (std::exception const &error) {
        std::fprintf(stderr, "%s\n", error.what());
        status = 1;
    }
    hpx::finalize();
    return status;
}

int main(int argc, char **argv) {
    hpx::init_params params;
    params.cfg = {"hpx.stacks.small_size=1048576"};
    return hpx::init(argc, argv, params);
}
