#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <exception>
#include <filesystem>
#include <fstream>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <valarray>
#include <vector>

#include <helmholtz/eos.hpp>
#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>

#include "amr_exchange.hpp"
#include "distributed_tracers_hydro.hpp"
#include "helmholtz_state.hpp"
#include "nuclear_hydro.hpp"

namespace pilot {

namespace fs = std::filesystem;
namespace d = amr::distributed;
using namespace supernova;
constexpr Units units{1., 1., 2.};
constexpr unsigned config = 0x12345;
constexpr std::size_t count = 4;

void require(bool ok, char const *what) {
    if (!ok) throw std::runtime_error(what);
}

void all(bool ok, char const *what) {
    require(d::maximum({double(!ok), 0., 0., 0.})[0] == 0., what);
}

void rejects(auto const &work) {
    bool rejected = false;
    try {
        work();
    } catch (std::exception const &) {
        rejected = true;
    }
    all(rejected, "invalid tracer operation accepted");
}

void console(auto const &work) {
    tracer_detail::checked([&] { if (!d::rank()) work(); });
}

Vector point(std::size_t i) {
    return {i ? -.875 + .25 * (i - 1) : -.0625, double(i) / 8., 0.};
}

nuclear::Fractions mixture(std::size_t i) {
    nuclear::Fractions x{};
    x[0] = .125 * (i + 1);
    x[1] = 1. - x[0];
    return x;
}

struct Flow {
    int step;
    std::size_t owner(Vector const &x) const {
        if (!(x[0] >= -1. && x[0] < 1.)) throw std::out_of_range("physical boundary");
        return std::size_t((x[0] >= 0.) != (step >= 4)) % d::sites();
    }
    Vector velocity(Vector const &x) const {
        return {step == 1 && x[0] >= 0 ? -1. : 1., 0., 0.};
    }
    Sample sample(Vector const &x) const {
        return {velocity(x), (step == 5 ? 4.e6 : 1.e6) * (2. - x[0]), step == 5 ? 5.5e9 : 1.e8,
            1.e17 + x[1] * 1.e16, x[1] ? -2. : -.125};
    }
};

void reference(fs::path const &path) {
    Tracers serial(path, units);
    for (std::size_t i = 0; i < count; ++i) serial.seed(point(i), i + 1., mixture(i));
    for (int step = 0; step <= 8; ++step) {
        Flow const flow{step};
        serial.capture(step / 8., [&](auto x) { return flow.velocity(x); },
            [&](auto x) { return flow.sample(x); });
    }
}

void seed(DistributedTracers &h) {
    h.seed(count, [](auto emit) {
        for (std::size_t i = d::rank(); i < count; i += d::sites())
            emit(i, point(i), i + 1., mixture(i));
    });
}

void step(DistributedTracers &h, int index) {
    Flow const flow{index};
    auto const owner = [&](auto x) { return flow.owner(x); };
    auto const predict = [&](auto x) {
        require(owner(x) == d::rank(), "remote predictor");
        return flow.velocity(x);
    };
    auto const sample = [&](auto x) {
        require(owner(x) == d::rank(), "remote corrected sample");
        return flow.sample(x);
    };
    double const t = index / 8.;
    if (index == 2) {
        auto const before = h.checkpoint(t - .125);
        bool const ok = h.capture(t, owner, predict, sample, d::rank() + 1 != d::sites());
        all(!ok && h.checkpoint(t - .125) == before, "veto changed history");
        if (d::sites() > 1)
            rejects([&] { h.capture(t + d::rank(), owner, predict, sample); });
    }
    if (index == 4) {
        auto const before = h.checkpoint(t - .125);
        h.redistribute([](auto) { return 0; });
        all(h.local().size() == (d::rank() ? 0 : count), "empty ownership");
        h.redistribute(owner);
        all(h.checkpoint(t - .125) == before, "remap changed prefix");
    }
    require(h.capture(t, owner, predict, sample), "missing endpoint");
    bool local = true;
    for (auto const &p : h.local()) local &= owner(p.x) == d::rank();
    all(local, "wrong endpoint owner");
    if (index == 1 && d::sites() > 1)
        all(h.traffic().movers > 0, "missing predictor or corrector transfer");
}

// Persist the six checkpoint fields in an independent one-owner invocation.
// Reopen against the same hydro clock in the two-owner invocation.
using Saved = std::array<std::uint64_t, 6>;

void exportPrefix(fs::path const &root) {
    DistributedTracers h(root / "portable.bin", units, config);
    seed(h);
    for (int i = 0; i <= 4; ++i) step(h, i);
    auto const words = std::bit_cast<Saved>(h.checkpoint(.5));
    std::ofstream file(root / "portable.ckpt", std::ios::binary);
    file.exceptions(std::ios::badbit | std::ios::failbit);
    file.write(reinterpret_cast<char const *>(&words), sizeof(words));
    file.close();
}

void trajectory(fs::path const &root) {
    console([&] { reference(root / "reference.bin"); });
    TracerCheckpoint saved;
    auto const path = root / "restart.bin";
    {
        DistributedTracers direct(root / "direct.bin", units, config);
        seed(direct);
        for (int i = 0; i <= 8; ++i) step(direct, i);
        all(direct.checkpoint(1.).frames == 9, "endpoint count");
        rejects([&] { direct.checkpoint(.5); });
        rejects([&] { step(direct, 8); });
    }
    {
        DistributedTracers h(path, units, config);
        seed(h);
        for (int i = 0; i <= 4; ++i) step(h, i);
        saved = h.checkpoint(.5);
    }
    rejects([&] { DistributedTracers h(path, units, config + 1, saved, .5); });
    rejects([&] { DistributedTracers h(path, units, config, saved, .75); });
    rejects([&] { DistributedTracers h(path, units, config); });
    if (d::sites() > 1) {
        auto shifted = saved;
        shifted.seconds += d::rank();
        rejects([&] { DistributedTracers h(path, units, config, shifted, shifted.seconds); });
        rejects([&] { DistributedTracers h(d::rank() ? path : root / "wrong.bin", units, config); });
        all(!fs::exists(root / "wrong.bin"), "created mismatched output");
        DistributedTracers retry(root / "retry.bin", units, config);
        rejects([&] { retry.seed(count + d::rank(), [](auto) {}); });
        seed(retry);
        step(retry, 0);
        auto const cp = retry.checkpoint(0.);
        DistributedTracers read(root / "retry.bin", units, config, cp, 0.);
    }
    auto const bad = root / "damaged.bin";
    console([&] {
        fs::copy_file(path, bad);
        std::fstream file(bad, std::ios::in | std::ios::out | std::ios::binary);
        file.exceptions(std::ios::badbit | std::ios::failbit);
        file.seekp(saved.bytes - (8 + 80 * count) - 8);
        double const other = -4.;
        file.write(reinterpret_cast<char const *>(&other), sizeof(other));
    });
    rejects([&] { DistributedTracers h(bad, units, config, saved, .5); });
    console([&] { fs::resize_file(bad, saved.bytes - 1); });
    rejects([&] { DistributedTracers h(bad, units, config, saved, .5); });
    console([&] { fs::resize_file(bad, saved.bytes + 1); });
    rejects([&] { DistributedTracers h(bad, units, config, saved, .5); });
    DistributedTracers resumed(path, units, config, saved, .5);
    resumed.redistribute([](auto x) { return Flow{4}.owner(x); });
    all(resumed.checkpoint(.5) == saved, "restored prefix");
    for (int i = 5; i <= 8; ++i) step(resumed, i);
    auto const last = resumed.checkpoint(1.);
    if (d::sites() == 2) {
        Saved words;
        tracer_detail::checked([&] {
            std::ifstream file(root / "portable.ckpt", std::ios::binary);
            file.exceptions(std::ios::badbit | std::ios::failbit);
            file.read(reinterpret_cast<char *>(&words), sizeof(words));
        });
        auto const prefix = std::bit_cast<TracerCheckpoint>(words);
        all(prefix == saved, "checkpoint depends on locality count");
        DistributedTracers moved(root / "portable.bin", units, config, prefix, .5);
        for (int i = 5; i <= 8; ++i) step(moved, i);
        all(moved.checkpoint(1.) == last, "repartitioned restart");
    }
    std::printf("trajectory site=%zu frames=%llu bytes=%llu\n", d::rank(),
        static_cast<unsigned long long>(last.frames), static_cast<unsigned long long>(last.bytes));
}

void invalid(fs::path const &root) {
    for (int kind = 0; kind < 3; ++kind) {
        DistributedTracers h(root / ("bad" + std::to_string(kind)), units, config);
        rejects([&] {
            h.seed(2, [&](auto emit) {
                if (!d::rank()) emit(0, point(0), 1., mixture(0));
                if (d::rank() == d::sites() - 1 && kind != 1)
                    emit(kind == 0 ? 0 : 1, point(1), 1., kind == 0 ? mixture(1) : nuclear::Fractions{});
            });
        });
    }
    for (int kind = 0; kind < 2; ++kind) {
        auto const path = root / ("escape" + std::to_string(kind));
        DistributedTracers h(path, units, config);
        seed(h);
        step(h, 0);
        auto const saved = h.checkpoint(0.);
        rejects([&] {
            h.capture(kind ? .125 : 1.125, [](auto x) { return Flow{0}.owner(x); },
                [](auto x) { return Vector{x[0] > 0 ? 18. : 1., 0., 0.}; },
                [](auto x) { return Flow{0}.sample(x); });
        });
        all(fs::file_size(path) == saved.bytes, "escape appended a frame");
        rejects([&] { h.checkpoint(0.); });
    }
#ifndef NDEBUG
    DistributedTracers bad(root / "diagnostic.bin", units, config);
    seed(bad);
    rejects([&] {
        bad.capture(0., [](auto) { return 0; }, [](auto) { return Vector{}; },
            [](auto) { return Sample{{}, 1., -1., 0., -1.}; });
    });
#endif
}

// Real AMR leaf lookup and Helmholtz projection. The prescribed cell
// averages and potential are independent of the mesh partition.
struct Mesh {
    static constexpr int dimensions = 3;
    static constexpr bool isHelmholtz = true;
    using Plan = amr::ExchangePlanD<3>;
    using Fields = HelmholtzState<std::array<std::valarray<double>, 1>, 3>;
    struct Data {
        Fields gas;
        std::vector<double> partial;
    };
    Plan::Layout layout;
    Plan plan;
    std::array<Data, 2> data;
    bool parallel;
    int stage;
    bool partitioned() const { return parallel; }
    auto const &omega() const { return getOptions().grid.omega; }
    auto const &scale() const { return getOptions().grid.scale; }
    int speciesCount() const { return nuclear::count; }
    int baseWidth() const { return 4; }
    int maxLevel() const { return 1; }
    std::size_t size() const { return layout.size(); }
    std::size_t cells() const { return 64; }
    auto const &region(std::size_t p) const { return layout.at(p); }
    std::size_t owner(std::size_t p) const {
        return parallel ? (p + stage) % d::sites() : 0;
    }
    bool owns(std::size_t p) const { return owner(p) == d::rank(); }
    auto const &state(std::size_t p) const {
        require(owns(p), "nonresident gas");
        return data.at(p).gas;
    }
    std::span<double const> species(std::size_t p) const {
        require(owns(p), "nonresident composition");
        return data.at(p).partial;
    }
    amr::Cell locateCell(int level, amr::PointD<3> x) const {
        return plan.locate(layout, level, x);
    }
    double potential(std::size_t p, std::size_t i) const {
        require(owns(p), "nonresident potential");
        return -.25 - p - i / 1024.;
    }

    Mesh(bool distributed, int step) : parallel(distributed), stage(step) {
        auto const &o = getOptions();
        auto const u = hydroUnits();
        for (int p = 0; p < 2; ++p) {
            int const level = step == 1 && p;
            int const n = baseWidth() << level;
            layout.push_back({level, {{p * n / 2, 0, 0}, {(p + 1) * n / 2, n, n}}});
            if (!owns(p)) continue;
            auto &a = data[p];
            auto const cells = layout.back().box.volume();
            double const rho = p ? .75 : .5;
            nuclear::Fractions partial{};
            auto const native = mixture(p);
            a.partial.resize(cells * nuclear::count);
            for (std::size_t s = 0; s < native.size(); ++s) {
                auto const slot = o.burn.slot[s];
                partial[slot] = native[s] * rho;
                std::fill_n(a.partial.begin() + slot * cells, cells, partial[slot]);
            }
            auto const mix = o.hydro.composition.plasma(partial, 0);
            auto const eos = helmholtz::Eos{}.evaluate(
                {step == 1 ? 2.e9 : 1.e9, rho * u.density, mix.abar, mix.zbar});
            double const e = eos.total.energy.value / (u.velocity * u.velocity);
            double const v = p ? 0. : .5;
            std::array<double, 5> const fields{rho * v, 0., 0., rho, rho * (e + .5 * v * v)};
            for (int f = 0; f < 5; ++f) a.gas[f][0].resize(cells, fields[f]);
        }
        plan = Plan(layout, baseWidth());
    }
};

void hydro(fs::path const &root) {
    auto &o = globalOptions;
    o.hydro.eos = "helmholtz";
    o.hydro.densityUnit = 2.e7;
    o.hydro.velocityUnit = 2.e8;
    o.burn.hydro = o.gravity.isolated = true;
    o.burn.timeUnit = 1.e-6;
    nuclear::prepareHydro(o);
    std::string reversed;
    for (int i = o.hydro.species; i-- > 0;) {
        if (!reversed.empty()) reversed += ',';
        reversed += o.hydro.composition[i][0].particle.symbol();
    }
    o.hydro.composition = chemistry::Composition::parse(reversed);
    nuclear::prepareHydro(o);
    auto const original = hydroUnits();
    console([&] {
        Tracers reference(root / "local.bin", original);
        for (int i = 0; i <= 2; ++i) {
            Mesh const mesh(false, i);
            if (!i) seedLeaves(reference, mesh);
            captureHydro(reference, mesh, mesh, i * .25);
        }
    });
    {
        Mesh const mesh(true, 0);
        DistributedTracers selected(root / "selected.bin", original, config);
        double const omitted = seedLeaves(selected, mesh, 1.e7);
        all(omitted == 32. * 1.e7 * 125000. && selected.size() == 32,
            "physical mass excluded by seed cut");
        captureHydro(selected, mesh, mesh, 0.);
        captureHydro(selected, mesh, mesh, .25);
        selected.checkpoint(.25 * original.seconds);
    }
    TracerCheckpoint saved;
    {
        DistributedTracers h(root / "mesh.bin", original, config);
        for (int i = 0; i <= 2; ++i) {
            Mesh const mesh(true, i);
            if (!i) all(seedLeaves(h, mesh) == 0. && h.size() == 64, "leaf seed");
            captureHydro(h, mesh, mesh, i * .25);
        }
        saved = h.checkpoint(.5 * original.seconds);
    }
    o.burn.timeUnit *= 2;
    Mesh const larger(true, 3);
    DistributedTracers h(root / "mesh.bin", original, config, saved, .5 * original.seconds);
    rejects([&] { captureHydro(h, larger, larger, .375); });
    all(!captureHydro(h, larger, larger, .375, false, 1), "accepted vetoed remap step");
    all(h.checkpoint(.5 * original.seconds) == saved, "remap veto changed history");
    captureHydro(h, larger, larger, .375, 1);
    all(h.checkpoint(.75 * original.seconds).frames == 4, "enlarged endpoint");
}

void measure(fs::path const &root) {
    constexpr std::size_t n = 8192;
    DistributedTracers h(root / "measure.bin", units, config);
    auto const width = (n + d::sites() - 1) / d::sites();
    h.seed(n, [&](auto emit) {
        for (auto i = d::rank() * width; i < std::min(n, (d::rank() + 1) * width); ++i)
            emit(i, {double(i) / n - .5, 0., 0.}, 1., mixture(i % 4));
    }, width);
    auto const before = h.traffic();
    for (int i = 0; i <= 4; ++i) {
        Flow const flow{0};
        h.capture(i / 16., [&](auto x) { return flow.owner(x); },
            [&](auto x) { return flow.velocity(x); }, [&](auto x) { return flow.sample(x); });
    }
    auto const t = h.traffic();
    auto const cp = h.checkpoint(.25);
    std::printf("cost site=%zu resident=%zu moved=%zu packets=%zu payload=%zu exchanges=%zu "
        "votes=%zu writes=%zu written=%zu bytes=%zu\n",
        d::rank(), h.residentBytes(), t.movers, t.packets - before.packets, t.bytes - before.bytes,
        t.exchanges - before.exchanges, t.votes - before.votes, t.writes - before.writes,
        t.written - before.written, cp.bytes);
}

int run(std::string const &directory) {
    try {
        trajectory(directory);
        invalid(directory);
        hydro(directory);
        measure(directory);
        return 0;
    } catch (std::exception const &e) {
        std::fprintf(stderr, "tracer site %zu failed: %s\n", d::rank(), e.what());
        return 1;
    }
}

}    // namespace pilot

int runRemoteTracers(std::string directory) {
    OCTOII_APEX_SCOPE(timer, "actions.check_distributed_tracers");
    return pilot::run(directory);
}

HPX_PLAIN_ACTION(runRemoteTracers, runRemoteTracersAction);

int main(int argc, char **argv) {
    hpx::init_params params;
    params.cfg = {"hpx.stacks.small_size=2097152"};
    namespace po = hpx::program_options;
    po::options_description options("Distributed tracer controls");
    options.add_options()
        ("directory", po::value<std::string>()->required(), "Fresh shared directory")
        ("sites", po::value<int>()->required(), "Expected HPX localities")
        ("prefix", "Save a portable checkpoint only");
    params.desc_cmdline = options;
    return hpx::init([](po::variables_map &vm) {
        auto const path = vm["directory"].as<std::string>();
        int rc = 1;
        if (vm["sites"].as<int>() != int(amr::distributed::sites())) {
            std::fprintf(stderr, "Wrong number of tracer owners\n");
        } else if (vm.count("prefix")) {
            pilot::require(amr::distributed::sites() == 1, "prefix needs one locality");
            pilot::exportPrefix(path);
            rc = 0;
        } else {
            std::vector<hpx::future<int>> futures;
            for (auto const &peer : hpx::find_remote_localities())
                futures.push_back(hpx::async<runRemoteTracersAction>(peer, path));
            rc = pilot::run(path);
            for (auto &f : futures) rc |= f.get();
        }
        hpx::finalize();
        return rc;
    }, argc, argv, params);
}
