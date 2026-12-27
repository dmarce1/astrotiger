// Exercise the production M1 interior, halo, face and rollback paths on a fixed octree.
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstddef>
#include <cstdio>
#include <cstring>
#include <exception>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>
#include <hpx/serialization/vector.hpp>
#include <sys/resource.h>

#include "amr_collectives.hpp"
#include "amr_profile.hpp"
#include "amr_radiation.hpp"

namespace overlap {

using namespace amr::distributed;
using State = RadiationState<double, 3>;
using Mesh = amr::Radiation<State>;
using Clock = std::chrono::steady_clock;
Clock::time_point enteredMain;

enum class Trial { pairs, wait, overlap };

void requireAll(bool success) {
    if (maximum({success ? 0. : 1., 0, 0, 0})[0]) {
        throw std::runtime_error("Radiation overlap check failed");
    }
}

void generations() {
    // An exception on one site must not strand any peer. Follow it with
    // another generation, including self and empty source/destination pairs.
    for (int i = 0; i < 4; ++i) {
        std::vector<std::vector<double>> out(sites());
        out[rank()] = {double(rank())};
        if (sites() > 1) {
            out[(rank() + 1) % sites()] = {double(i)};
        }
        bool ran = false, threw = false, ok = true;
        auto const work = [&] {
            ran = true;
            if (i == 1 && rank() == 0) {
                throw std::range_error("interior failure");
            }
        };
        try {
            auto in = exchangeDuring(std::move(out), InteriorWork(work));
            for (size_t j = 0; j < sites(); ++j) {
                if (j == rank()) {
                    ok &= in.at(j) == std::vector<double>{double(rank())};
                } else if ((j + 1) % sites() == rank()) {
                    ok &= in.at(j) == std::vector<double>{double(i)};
                } else {
                    ok &= in.at(j).empty();
                }
            }
        } catch (std::range_error const &) {
            threw = true;
        } catch (...) {
            ok = false;
        }
        requireAll(ran && ok && threw == (i == 1 && rank() == 0));
    }
    // Three or more sites leave an owner idle on this two-patch slab.
    using Slab = amr::Radiation<RadiationState<double, 1>, 1>;
    Slab slab(4, 0, amr::makeLayout<1>(4, {}, amr::LayoutMode::octree, 2), true, false);
    for (size_t p = 0; p < slab.size(); ++p) {
        if (slab.owns(p)) {
            for (auto &cell : slab.state(p)) {
                cell[0] = 0.;
                cell[1] = 1.;
            }
        }
    }
    slab.advance(0.01, amr::TimeStepping::synchronized, 0., 1., true, [](auto &) {});
    requireAll(slab.lastCellUpdates() == 4);
}

bool equal(Mesh const &a, Mesh const &b) {
    for (size_t p = 0; p < a.size(); ++p) {
        if (a.owns(p) && (a.state(p).size() != b.state(p).size() ||
                std::memcmp(a.state(p).data(), b.state(p).data(), a.state(p).size() * sizeof(State)))) {
            return false;
        }
    }
    return true;
}

struct Sample {
    double wall, exchange, reductions;
    size_t bytes, buffers, calls, votes, updates;
    long peak;
    double setup = 0., first = 0., energy = 0.;

    void serialize(auto &ar, unsigned) {
        ar & wall & exchange & reductions & bytes & buffers & calls & votes & updates & peak & setup & first & energy;
    }
};

std::vector<Sample> run(int width, int block, int cycles, int repeats, bool local, Trial trial) {
    globalOptions.amr.parallel = true;
    if (trial == Trial::pairs) {
        generations();
    }
    auto const begin = Clock::now();
    std::vector<amr::PointD<3>> tags;
    forEach(amr::Region<3>(width / 2 - 1, width / 2 + 1), [&](auto x) { tags.push_back(x); });
    auto const layout = amr::makeLayout<3>(width, {tags}, amr::LayoutMode::octree, block);
    auto const method = local ? amr::TimeStepping::subcycle : amr::TimeStepping::synchronized;
    auto const make = [&](bool overlap) {
        Mesh mesh(width, 1, layout, false, local, overlap);
        for (size_t p = 0; p < mesh.size(); ++p) {
            if (mesh.owns(p)) {
                size_t j = 0;
                for (auto &v : mesh.state(p)) {
                    v[0] = .012;
                    v[1] = -.025;
                    v[2] = .005;
                    v[3] = 1. + .001 * ((p + 7 * j++) % 31);
                }
            }
        }
        return mesh;
    };
    auto const advance = [&](Mesh &mesh, auto const &check) {
        mesh.advance(1., method, .25, 1., false, check);
    };
    if (trial != Trial::pairs) {
        // No vote or exchange before the first advance. Include the cost
        // of creating the HPX communicators on demand in the first tick.
        auto mesh = make(trial == Trial::overlap);
        auto const ready = Clock::now();
        auto const accept = [](State &) {};
        advance(mesh, accept);
        auto const warm = Clock::now();
        for (int i = 0; i < cycles; ++i) {
            advance(mesh, accept);
        }
        auto const end = Clock::now();
        rusage usage{};
        getrusage(RUSAGE_SELF, &usage);
        double energy = 0.;
        for (size_t p = 0; p < mesh.size(); ++p) {
            if (mesh.owns(p)) {
                for (auto const &v : mesh.state(p)) {
                    energy += v[3];
                }
            }
        }
        using Seconds = std::chrono::duration<double>;
        return {{Seconds(end - warm).count(), 0., 0., mesh.payloadBytes(), mesh.packets(),
            profile::buffers.calls, profile::limits.calls, mesh.lastCellUpdates() * (size_t(cycles) + 1),
            usage.ru_maxrss, Seconds(ready - begin).count(), Seconds(warm - ready).count(), energy}};
    }
    {
        auto original = make(false);
        auto retry = make(true);
        size_t skip = 0;
        if (local) {
            for (size_t p = 0; p < layout.size(); ++p) {
                if (retry.owns(p) && layout[p].level == 1) {
                    skip += retry.state(p).size();
                }
            }
        }
        std::atomic<size_t> seen{0};
        bool failed = false;
        try {
            advance(retry, [&](State &) {
                if (!rank() && seen.fetch_add(1, std::memory_order_relaxed) == skip) {
                    throw std::runtime_error("reject final tick");
                }
            });
        } catch (std::runtime_error const &) {
            failed = true;
        }
        requireAll(failed && !retry.lastCellUpdates() && equal(original, retry));
        auto const accept = [](State &) {};
        advance(retry, accept);
        advance(original, accept);
        requireAll(equal(original, retry));
    }
    std::vector<Sample> samples;
    for (int r = 0; r < repeats; ++r) {
        auto a = make(r % 2 != 0);
        auto b = make(r % 2 == 0);
        for (Mesh *mesh : {&a, &b}) {
            requireAll(true);
            auto const buffers = profile::buffers, limits = profile::limits;
            auto const start = Clock::now();
            for (int i = 0; i < cycles; ++i) {
                advance(*mesh, [](State &) {});
            }
            double const wall = std::chrono::duration<double>(Clock::now() - start).count();
            rusage usage{};
            getrusage(RUSAGE_SELF, &usage);
            samples.push_back({wall, profile::buffers.seconds - buffers.seconds,
                profile::limits.seconds - limits.seconds, mesh->payloadBytes(), mesh->packets(),
                profile::buffers.calls - buffers.calls, profile::limits.calls - limits.calls,
                mesh->lastCellUpdates() * size_t(cycles), usage.ru_maxrss});
        }
        requireAll(equal(a, b) && a.payloadBytes() == b.payloadBytes() && a.packets() == b.packets());
    }
    return samples;
}

}    // namespace overlap

HPX_PLAIN_ACTION(overlap::run, radiationOverlap_action);

int runOverlap(hpx::program_options::variables_map &opts) {
    auto const startup = std::chrono::duration<double>(overlap::Clock::now() - overlap::enteredMain).count();
    int status = 0;
    try {
        int const n = opts["width"].as<int>(), block = opts["block"].as<int>();
        int const cycles = opts["cycles"].as<int>(), repeats = opts["repeats"].as<int>();
        bool const local = !opts.count("synchronized");
        if (block < 2 || block % 2 || n < 4 * block || n % (2 * block) || cycles < 1 || repeats < 1) {
            throw std::invalid_argument("Expected even blocks, at least four blocks per axis and positive counts");
        }
        using overlap::Trial;
        auto const cold = opts["cold"].as<std::string>();
        if (!cold.empty() && ((cold != "wait" && cold != "overlap") || repeats != 1)) {
            throw std::invalid_argument("Use --cold=wait or --cold=overlap with one trial per process");
        }
        Trial const trial = cold.empty() ? Trial::pairs : cold == "wait" ? Trial::wait : Trial::overlap;
        std::vector<hpx::future<std::vector<overlap::Sample>>> tasks;
        for (auto const &id : hpx::find_all_localities()) {
            tasks.push_back(hpx::async<radiationOverlap_action>(id, n, block, cycles, repeats, local, trial));
        }
        if (trial == Trial::pairs) {
            std::puts("width,block,subcycle,cycles,repeat,mode,site,wall,exchange,reduction,bytes,buffers,calls,votes,updates,peak_kib");
        } else {
            std::puts("width,block,subcycle,cycles,mode,site,startup,setup,first,warm,bytes,buffers,updates,peak_kib,energy");
        }
        hpx::wait_all(tasks);
        for (size_t j = 0; j < tasks.size(); ++j) {
            size_t i = 0;
            for (auto const &s : tasks[j].get()) {
                if (trial != Trial::pairs) {
                    std::printf("%d,%d,%d,%d,%s,%zu,%.9f,%.9f,%.9f,%.9f,%zu,%zu,%zu,%ld,%.17g\n",
                        n, block, int(local), cycles, cold.c_str(), j, startup, s.setup, s.first, s.wall,
                        s.bytes, s.buffers, s.updates, s.peak, s.energy);
                    continue;
                }
                std::printf("%d,%d,%d,%d,%zu,%s,%zu,%.9f,%.9f,%.9f,%zu,%zu,%zu,%zu,%zu,%ld\n",
                    n, block, int(local), cycles, 1 + i / 2, (i + i / 2) % 2 ? "overlap" : "wait",
                    j, s.wall, s.exchange, s.reductions, s.bytes, s.buffers, s.calls, s.votes,
                    s.updates, s.peak);
                ++i;
            }
        }
    } catch (std::exception const &error) {
        std::fprintf(stderr, "%s\n", error.what());
        status = 1;
    }
    hpx::finalize();
    return status;
}

int main(int argc, char *argv[]) {
    overlap::enteredMain = overlap::Clock::now();
    using namespace hpx::program_options;
    options_description options("Distributed radiation overlap");
    options.add_options()("width", value<int>()->default_value(16), "Base width")(
        "block", value<int>()->default_value(4), "Patch width")(
        "cycles", value<int>()->default_value(2), "Timesteps per trial")(
        "repeats", value<int>()->default_value(1), "Paired trials")(
        "cold", value<std::string>()->default_value(""), "Time first advance and subsequent cycles (wait or overlap)")(
        "synchronized", "Disable temporal subcycling");
    hpx::init_params params;
    params.cfg = {"hpx.stacks.small_size=1048576"};
    params.desc_cmdline = options;
    return hpx::init(runOverlap, argc, argv, params);
}
