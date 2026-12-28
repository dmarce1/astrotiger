// Restore an independent, mixed-level M1 mesh and compare the next
// subcycled step with the existing serial finite-volume implementation.
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <limits>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>
#include <hpx/serialization/array.hpp>

#include "amr_light.hpp"
#include "amr_light_initial.hpp"

namespace {

namespace d = amr::distributed;
using Stream = d::ResidentLight;
using Light = RadiationState<double, 3>;
using Point = amr::PointD<3>;
constexpr auto mode = amr::LayoutMode::octree;
constexpr int n = 8;

void require(bool ok, char const *what) {
    if (!ok) throw std::runtime_error(what);
}

void rejects(auto const &work, char const *what) {
    try {
        work();
    } catch (std::exception const &) {
        return;
    }
    throw std::runtime_error(what);
}

void advance(d::LightMesh &mesh) {
    double const dt = mesh.advance(.02, amr::TimeStepping::subcycle, 0., 2., false,
        [](Light const &u) { require(u.sanityCheck(), "invalid M1 transport"); }, 0., 1.);
    require(dt == .02 && mesh.lastFineSteps() == 2, "wrong subcycle or clock");
}

}    // namespace

// Inspect only owner-local cells, never return coefficients from this action.
std::array<std::size_t, 3> stepLightOwner(d::MeshToken key) {
    auto &mesh = d::lightMesh(key);
    require(mesh.baseWidth() == n && mesh.maxLevel() == 1, "wrong M1 hierarchy");
    for (std::size_t p = 0; p < mesh.size(); ++p) {
        auto const &region = mesh.region(p);
        Point x{};
        for (int d = 0; d < 3; ++d) x[d] = region.box.lowerBound(d);
        require(mesh.spatialIndex().locate(mesh.layout(), region.level, x) == int(p),
            "lost resident M1 spatial index");
    }
    advance(mesh);
    std::array<std::size_t, 3> counts{0, 0, mesh.payloadBytes()};
    for (std::size_t p = 0; p < mesh.size(); ++p) {
        auto const &cells = mesh.state(p);
        if (mesh.owns(p)) {
            counts[mesh.region(p).level] += cells.size();
        }
    }
    return counts;
}

HPX_PLAIN_ACTION(stepLightOwner, stepLightOwner_action);

// The ratio belongs to each locality's run configuration.
void setLightRatio(int ratio) {
    globalOptions.amr.ratio = ratio;
}

HPX_PLAIN_ACTION(setLightRatio, setLightRatio_action);

std::array<std::size_t, 4> cycleOwner(d::MeshToken key, double dt) {
    require(d::advanceLight(key, dt, amr::TimeStepping::subcycle, 2., 0.) == dt,
        "wrong coupled interval");
    auto const s = d::lightStats(key);
    return {s.cells, s.updates, s.migrated, s.transferBytes};
}

HPX_PLAIN_ACTION(cycleOwner, cycleLightOwner_action);

void damageOwner(d::MeshToken key, std::size_t p, bool damage) {
    auto &mesh = d::lightMesh(key);
    require(mesh.owns(p), "incorrect M1 owner");
    auto &u = mesh.state(p).back();
    // The undisturbed pulse has zero transverse flux.
    u[2] = damage ? 1. : 0.;
}

HPX_PLAIN_ACTION(damageOwner, damageLightOwner_action);

namespace {

void checkFields(Stream const &, d::LightMesh const &);

void regrid(int ratio, amr::LayoutMode layout) {
    for (auto const &id : hpx::find_remote_localities())
        hpx::async<setLightRatio_action>(id, ratio).get();
    setLightRatio(ratio);
    constexpr int width = 6;
    Stream stream(width, 2, layout, 2, true);
    d::LightMesh oracle(width, 2, layout, 2);
    oracle.initialize([](Point x) { return amr::coupling::pulse(x, width); });
    stream.initialize();
    require(stream.cells() == width * width * width, "wrong pulse resolution");
    auto const start = stream.stamp();
    auto check = [&] {
        require(oracle.size() == stream.size(), "layout cardinality");
        checkFields(stream, oracle);
        std::array<double, 5> expected{.01, 0., 0., 1., .02};
        auto actual = expected;
        stream.addTotals(actual, 2., 3.);
        for (std::size_t p = 0; p < oracle.size(); ++p) {
            std::array<long double, 4> patch{};
            double const h = 1. / (width * amr::refinementPower(oracle.region(p).level));
            for (auto const &v : oracle.state(p))
                for (int f = 0; f < 4; ++f) patch[f] += v[f];
            for (int f = 0; f < 4; ++f)
                expected[f == 3 ? 4 : f] += 2. * h * h * h * patch[f] / (f == 3 ? 1 : 3.);
        }
        require(actual == expected, "changed ordered totals");
    };
    check();
    auto adapt = [&](double threshold) {
        bool const changed = oracle.adapt(threshold);
        require(stream.adapt(threshold) == changed, "tagging parity");
        check();
        return changed;
    };
    require(adapt(.1), "pulse did not refine");
    require(stream.stamp() == d::MeshStamp{start.id, 1}, "first layout clock");
    // Two levels then a single coarsening step. At ratio 3, groups
    // of 27 children span several independently owned blocks of 2³.
    if (layout == mode) {
        require(adapt(.1), "missing second refinement");
        require(stream.stamp().revision == 2, "second layout clock");
    }
    auto const saved = stream.stamp();
    auto const key = stream.key();
    auto const targets = hpx::find_all_localities();
    auto const p = stream.size() - 1;
    auto const id = targets.at(stream.owner(p));
    hpx::async<damageLightOwner_action>(id, key, p, true).get();
    rejects([&] { stream.adapt(4.); }, "accepted corrupt old subtree");
    require(key == stream.key() && saved == stream.stamp(), "failed remap published");
    hpx::async<damageLightOwner_action>(id, key, p, false).get();
    check();
    require(adapt(4.), "expected derefinement");
    auto const stable = stream.key();
    require(!adapt(4.) && stream.key() == stable, "redundant layout change");
    rejects([&] { d::lightMesh(key); }, "reused superseded M1 slot");
    require(adapt(.1), "second refinement");
    auto const dt = oracle.advance(.0005, amr::TimeStepping::subcycle, 0., 2., false,
        [](auto const &u) { require(u.sanityCheck(), "invalid pulse"); }, 0., 1.);
    std::vector<hpx::future<std::array<std::size_t, 4>>> pending;
    for (auto const &peer : hpx::find_remote_localities())
        pending.push_back(hpx::async<cycleLightOwner_action>(peer, stream.key(), dt));
    auto totals = cycleOwner(stream.key(), dt);
    std::size_t remote = 0;
    for (auto &task : pending) {
        auto const reply = task.get();
        remote += reply[1];
        for (int k = 0; k < 4; ++k) totals[k] += reply[k];
    }
    require(totals[0] == stream.cells() && totals[1] == oracle.lastCellUpdates(),
        "replicated work count");
    if (d::sites() > 1 && layout == mode)
        require(remote && totals[2] && totals[3], "no remote M1 migration or steps");
    check();
    std::printf("ratio=%d cells=%zu updates=%zu remote=%zu donors=%zu remap_bytes=%zu\n",
        ratio, totals[0], totals[1], remote, totals[2], totals[3]);
}

using Block = std::array<double, 12>;

// Split each 8-cell block into 3, 3 and 2. The reference field belongs
// to this small test only, and is never passed to an HPX action.
void transfer(Stream const &stream, d::LightMesh const &reference, auto const &visit) {
    for (std::size_t p = 0; p < reference.size(); ++p) {
        auto const &cells = reference.state(p);
        auto const &region = stream.region(p);
        require(region.level == reference.region(p).level && region.box == reference.region(p).box,
            "changed layout order");
        for (std::size_t i = 0; i < cells.size(); i += 3) {
            auto const count = std::min<std::size_t>(3, cells.size() - i);
            Block values;
            for (std::size_t j = 0; j < count; ++j)
                std::copy_n(cells[i + j].begin(), 4, values.begin() + 4 * j);
            visit(p, i, std::span(values).first(4 * count));
        }
    }
}

void checkFields(Stream const &stream, d::LightMesh const &reference) {
    transfer(stream, reference, [&](auto p, auto i, auto expected) {
        Block result{};
        auto out = std::span(result).first(expected.size());
        stream.fetchLight(p, i, out);
        require(std::memcmp(out.data(), expected.data(), out.size_bytes()) == 0,
            "M1 coefficients differ");
    });
}

void restore(Stream &stream, d::LightMesh const &reference) {
    stream.beginLightRead(reference.layout());
    transfer(stream, reference, [&](auto p, auto i, auto input) {
        stream.acceptLight(p, i, input);
    });
    stream.finishLightRead();
    checkFields(stream, reference);
}

void checkRejection(Stream &stream, d::LightMesh const &reference) {
    auto layout = reference.layout();
    layout.pop_back();
    rejects([&] { stream.beginLightRead(layout); }, "missing patch");
    layout = reference.layout();
    layout.back() = layout.front();
    rejects([&] { stream.beginLightRead(layout); }, "overlap");
    require(!stream.size(), "invalid topology became live");

    stream.beginLightRead(reference.layout());
    Block block{0., 0., 0., 1., 0., 0., 0., 1., 0., 0., 0., 1.};
    require(!stream.key() && stream.stamp() == d::MeshStamp{}, "published staged mesh");
    rejects([&] { stream.fetchLight(0, 0, block); }, "exposed unfinished fields");
    rejects([&] { stream.acceptLight(0, 1, block); }, "gap");
    rejects([&] { stream.acceptLight(0, 0, std::span(block).first(7)); }, "split moment");
    stream.acceptLight(0, 0, block);
    rejects([&] { stream.acceptLight(0, 0, block); }, "duplicate");
    rejects([&] { stream.finishLightRead(); }, "truncated input");
    stream.cancelLightRead();

    for (double energy : {-1., std::numeric_limits<double>::infinity(), 1.e-9}) {
        stream.beginLightRead(reference.layout());
        std::size_t target = stream.size() - 1;
        if (d::sites() > 1) {
            while (target && !stream.owner(target)) --target;
            require(stream.owner(target) != 0, "no remote M1 slab to corrupt");
        }
        bool injected = false;
        rejects([&] {
            transfer(stream, reference, [&](auto p, auto first, auto input) {
                if (p == target && first == 6) {
                    input.back() = energy;
                    injected = true;
                }
                stream.acceptLight(p, first, input);
            });
        }, "accepted corrupt owner slab");
        require(injected && !stream.key(), "bad input did not reach requested owner");
        rejects([&] { stream.finishLightRead(); }, "committed failed input");
        stream.cancelLightRead();
    }
}

void largePatch() {
    // A legal single patch can be larger than the transfer limit. Keep
    // just one slab in the reader and exercise the short final block.
    constexpr std::size_t count = 18 * 18 * 18;
    static_assert(count > Stream::maxCells);
    Stream stream(18, 0, amr::LayoutMode::patch, 2, false);
    stream.beginLightRead({{0, amr::Region<3>(18)}});
    std::vector<double> buffer(4 * (Stream::maxCells + 1), 0.);
    for (std::size_t i = 0; i <= Stream::maxCells; ++i)
        buffer[4 * i + 3] = 1 + i;
    rejects([&] { stream.acceptLight(0, 0, buffer); }, "unbounded input");
    for (std::size_t i = 0; i < count; i += Stream::maxCells) {
        auto slab = std::span(buffer).first(4 * std::min(count - i, Stream::maxCells));
        for (std::size_t j = 0; j < slab.size() / 4; ++j) slab[4 * j + 3] = 1 + i + j;
        stream.acceptLight(0, i, slab);
    }
    stream.finishLightRead();
    rejects([&] { stream.fetchLight(0, 0, buffer); }, "unbounded output");
    auto two = std::span(buffer).first(8);
    rejects([&] { stream.fetchLight(0, count - 1, two); }, "out-of-range read");
    stream.fetchLight(0, Stream::maxCells - 1, two);
    require(two[3] == Stream::maxCells && two[7] == Stream::maxCells + 1, "slab seam");
    stream.fetchLight(0, count - 2, two);
    require(two[7] == count, "truncated final slab");
}

// A valid restart can have a patch sum outside double's range. Weighting
// by the cell volume brings all four global moments back into range.
void largeMoments() {
    if constexpr (std::numeric_limits<long double>::max_exponent <=
        std::numeric_limits<double>::max_exponent) return;

    d::LightMesh reference(4, 0, mode, 2);
    reference.initialize([](Point) { return Light({0x1p1022, -0x1p1022, 0x1p1021, 0x1p1023}); });
    Stream stream(4, 0, mode, 2, false);
    restore(stream, reference);
    bool remote = false;
    for (std::size_t p = 0; p < stream.size(); ++p) remote |= stream.owner(p) != 0;
    require(d::sites() == 1 || remote, "no remote large-moment patch");
    std::array<double, 5> sum{};
    stream.addTotals(sum, 1., 1.);
    require(sum == std::array<double, 5>{0x1p1022, -0x1p1022, 0x1p1021, 0., 0x1p1023},
        "remote M1 patch sum overflowed before volume weighting");
}

void exercise() {
    if (auto const *expected = std::getenv("OCTOII_TEST_SITES"))
        require(d::sites() == std::stoul(expected), "wrong locality count");
    largeMoments();
    largePatch();
    regrid(2, mode);
    regrid(3, mode);
    regrid(3, amr::LayoutMode::patch);
    regrid(2, amr::LayoutMode::patch);
    d::LightMesh reference(n, 1, mode, 2);
    reference.initialize([](Point x) {
        return Light({1.e-5, 2.e-5, 3.e-5, x == Point{6, 4, 4} ? 2.e-4 : 1.e-4});
    });
    require(reference.adapt(.1), "expected refinement");
    Stream light(n, 1, mode, 2, true);
    checkRejection(light, reference);
    restore(light, reference);
    auto const old = light.key();
    require(old && light.stamp() == d::MeshStamp{old, 0}, "invalid initial stamp");
    rejects([&] { light.beginLightRead(reference.layout()); }, "nested restart");
    checkFields(light, reference);
    light.cancelLightRead();    // Simulate failure of gas validation after light finishes.
    light.cancelLightRead();
    restore(light, reference);
    require(old != light.key(), "recycled runtime key");
    rejects([&] { d::lightMesh(old); }, "stale owner access");

    std::size_t crossings = 0;
    if (d::sites() > 1) {
        amr::ExchangePlanD<3> const plan(reference.layout(), n);
        for (auto const &face : plan.interfaces) {
            auto const a = face.left.patch, b = face.right.patch;
            if (light.owner(a) != light.owner(b) && light.region(a).level != light.region(b).level)
                ++crossings;
        }
        require(crossings > 0, "missing remote coarse-fine face");
    }
    std::vector<hpx::future<std::array<std::size_t, 3>>> pending;
    for (auto const &peer : hpx::find_remote_localities())
        pending.push_back(hpx::async<stepLightOwner_action>(peer, light.key()));
    auto totals = stepLightOwner(light.key());
    require(totals[0] + totals[1] > 0, "console idle");
    for (auto &reply : pending) {
        auto const counts = reply.get();
        require(counts[0] + counts[1] > 0 && counts[2] > 0, "missing remote work");
        for (int k = 0; k < 3; ++k) totals[k] += counts[k];
    }
    advance(reference);
    checkFields(light, reference);
    require(totals[0] && totals[1] && totals[0] * 8 + totals[1] == n * n * n * 8,
        "invalid owner coverage");
    std::printf("light_sites=%zu coarse=%zu fine=%zu halo_bytes=%zu remote_subfaces=%zu\n",
        d::sites(), totals[0], totals[1], totals[2], crossings);
    light.cancelLightRead();

    // One patch forces idle sites, which must still open, seal and close.
    d::LightMesh single(2, 0, mode, 2);
    single.initialize([](Point) { return Light({0., 0., 0., 1.}); });
    Stream tiny(2, 0, mode, 2, false);
    restore(tiny, single);
    require(tiny.size() == 1, "expected idle owner fixture");
}

}    // namespace

int main(int argc, char **argv) {
    hpx::init_params params;
    params.cfg = {"hpx.stacks.small_size=1048576"};
    return hpx::init([](int, char **) {
        int status = 0;
        try {
            exercise();
        } catch (std::exception const &e) {
            std::fprintf(stderr, "Resident light test failed: %s\n", e.what());
            status = 1;
        }
        hpx::finalize();
        return status;
    }, argc, argv, params);
}
