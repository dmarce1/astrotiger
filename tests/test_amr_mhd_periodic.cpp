// Compare the unrefined path to the actual periodic CT grid. On the mixed
// mesh additionally integrate the staggered flux across every base plane.
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <stdexcept>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>

#include "amr_volume_mhd_tube_mesh.hpp"
#include "mhd_volume_ct.hpp"

namespace {
namespace dist = amr::distributed;
namespace ref = mhd::volume;
using amr::volume_mhd_tube::Grid;
using ref::Shock;

constexpr int width = 12;

void require(bool ok, char const* what) {
    if (dist::maximum({0, 0, 0, double(!ok)})[3]) throw std::runtime_error(what);
}

void uniform(Shock kind, double end) {
    Grid g(kind, width, false);
    ref::ConstrainedGrid native(kind, width);
    int steps = 0;
    double t = 0;
    for (;;) {
        bool match = true;
        for (int i = 0; i < g.owned; ++i) {
            auto const& exact = native.state(g.local[i]);
            auto const& u = g.cells[i].u;
            for (int f = 0; f < ref::State::fieldCount(); ++f) {
                if (std::bit_cast<std::uint64_t>(u[f]) == std::bit_cast<std::uint64_t>(exact[f])) continue;
                if (match)
                    std::printf("Mismatch kind=%d step=%d cell=%d f=%d got=%.17g native=%.17g\n",
                        int(kind), steps, g.local[i], f, u[f], exact[f]);
                match = false;
            }
        }
        require(match, "periodic native field mismatch");
        if (t == end) break;
        // Match evolveVolumeFV's integer output times even with output off.
        double const target = kind == Shock::sheet ? std::min(end, std::floor(t) + 1.) : end;
        double const expected = native.advance(target - t);
        double const dt = g.advance(target - t);
        require(dt == expected && dt > 0, "periodic native time step mismatch");
        t = dt == target - t ? target : t + dt;
        ++steps;
    }
    require(g.divMax < 1.e-10 && native.maxDivergence() < 1.e-10, "uniform CT divergence");
    if (!dist::rank())
        std::printf("Uniform periodic kind=%d width=%d steps=%d t=%.17g all fields bitwise\n",
            int(kind), width, steps, t);
}

// On the periodic cube every axial section has the same signed flux.
// Area-restrict the fine traces at the same physical plane. No use of
// cell-centered magnetic fields or the solver's budget implementation.
// Balsara (2001), section V, https://arxiv.org/abs/astro-ph/0112150.
void sections(Grid const& g) {
    std::array<double, 3 * width> flux{}, area{};
    for (int i = 0; i < g.owned; ++i) {
        auto const& q = g.coords[i];
        auto const& layer = g.layers[q[0]];
        int const ratio = layer.n / width;
        double const a = 1. / (layer.n * layer.n);
        for (int d = 0; d < 3; ++d) {
            int const edge = 1 + (d == 0 ? layer.x : q[d]);
            if (edge % ratio) continue;
            int const section = d * width + edge / ratio - 1;
            area[section] += a;
            flux[section] += a * g.cells[i].b[d];
        }
    }
    std::vector<std::vector<double>> rows(dist::sites());
    if (dist::rank()) {
        rows[0].reserve(2 * area.size());
        rows[0].insert(rows[0].end(), area.begin(), area.end());
        rows[0].insert(rows[0].end(), flux.begin(), flux.end());
    }
    auto const incoming = dist::exchange(std::move(rows));
    bool ok = true;
    if (!dist::rank()) {
        for (std::size_t owner = 1; owner < incoming.size(); ++owner) {
            auto const& row = incoming[owner];
            if (row.size() != 2 * area.size()) {
                ok = false;
                continue;
            }
            for (std::size_t i = 0; i < area.size(); ++i) {
                area[i] += row[i];
                flux[i] += row[area.size() + i];
            }
        }
        for (int i = 0; i < 3 * width; ++i) {
            double const expected = g.kind == Shock::blast ? 1. / std::sqrt(3.) :
                double(g.kind == Shock::axial && i < width);
            ok &= std::abs(area[i] - 1) < 1.e-12 && std::abs(flux[i] - expected) < 1.e-11;
        }
    }
    require(ok, "periodic plane area or magnetic flux");
}

// Use the native fine grid as an independent reference. In the oblique
// blast a constant Bx can round differently in the coarse point sample
// and the 64-point fine quadrature. A plane integral misses that difference.
void initialBlastFaces(Grid const& g) {
    int constexpr n = 2 * width;
    ref::ConstrainedGrid const fine(Shock::blast, n);
    bool ok = true;
    int checked = 0;
    for (int p = 0; p < g.owned; ++p) {
        auto const q = g.coords[p];
        int const i = q[0];
        if (g.layers[i].n != width || i + 1 == int(g.layers.size()) || g.layers[i + 1].n != n) continue;
        int const x = 2 * (g.layers[i].x + 1);
        double expected = 0;
        for (int y = 2 * q[1]; y < 2 * q[1] + 2; ++y)
            for (int z = 2 * q[2]; z < 2 * q[2] + 2; ++z)
                expected += .25 * fine.state((x * n + y) * n + z)[5];
        ok &= std::bit_cast<std::uint64_t>(g.cells[p].b[0]) == std::bit_cast<std::uint64_t>(expected);
        ++checked;
    }
    require(ok && (dist::sites() > 1 || checked == width * width), "initial blast face restriction");
}

void mixed(Shock kind) {
    Grid g(kind, width, true);
    if (kind == Shock::blast) initialBlastFaces(g);
    sections(g);
    double t = 0;
    while (t < .02) {
        double const dt = g.advance(.02 - t);
        t = dt == .02 - t ? .02 : t + dt;
    }
    sections(g);
    auto const activity = dist::maximum({double(g.remote), double(g.mixed), double(g.transverse), g.divMax});
    require(activity[3] < 1.e-10 && (dist::sites() == 1 ||
        (activity[0] > 0 && activity[1] > 0 && activity[2] > 0)), "missing remote mixed CT work");
    if (!dist::rank()) std::printf("Mixed periodic kind=%d all %d planes verified\n", int(kind), 3 * width);
}
}    // namespace

void checkPeriodicMhd() {
    auto& a = globalOptions.amr;
    a.layout = "octree";
    a.ratio = 2;
    a.levels = 1;
    a.blockSize = 2;
    a.subcycle = false;
    a.regridInterval = 0;
    a.distributed = dist::sites() > 1;
    globalOptions.hydro.gamma = 5. / 3.;
    for (auto kind : {Shock::ot, Shock::blast, Shock::axial, Shock::sheet}) {
        uniform(kind, kind == Shock::ot ? .5 : kind == Shock::sheet ? 10. : .2);
        mixed(kind);
    }
}

HPX_PLAIN_ACTION(checkPeriodicMhd, checkPeriodicMhd_action);

int main(int argc, char** argv) {
    hpx::init_params params;
    namespace po = hpx::program_options;
    po::options_description options("Periodic CT");
    options.add_options()("sites", po::value<int>()->required(), "Required localities");
    params.desc_cmdline = options;
    return hpx::init([](po::variables_map& vm) {
        bool failed = vm["sites"].as<int>() != int(dist::sites());
        std::vector<hpx::future<void>> pending;
        for (auto const& id : hpx::find_remote_localities())
            pending.push_back(hpx::async<checkPeriodicMhd_action>(id));
        auto const run = [&](auto const& operation) {
            try {
                operation();
            } catch (std::exception const& e) {
                std::fprintf(stderr, "Periodic CT error %s\n", e.what());
                failed = true;
            }
        };
        run(checkPeriodicMhd);
        for (auto& f : pending) run([&] { f.get(); });
        hpx::finalize();
        return int(failed);
    }, argc, argv, params);
}
