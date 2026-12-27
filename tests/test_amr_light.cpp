// Restore an independent, mixed-level M1 mesh and compare the next
// subcycled step with the existing serial finite-volume implementation.
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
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

namespace {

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
        require(std::ranges::equal(out, expected), "M1 coefficients differ");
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

void exercise() {
    if (auto const *expected = std::getenv("OCTOII_TEST_SITES"))
        require(d::sites() == std::stoul(expected), "wrong locality count");
    largePatch();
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
