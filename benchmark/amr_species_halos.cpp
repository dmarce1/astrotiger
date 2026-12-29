// Check the full and species stencils against the unpartitioned exchange
// plan. Optional paired trials isolate the two species correction exchanges.
#include <algorithm>
#include <chrono>
#include <cstddef>
#include <cstdio>
#include <exception>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>
#include <hpx/serialization/vector.hpp>
#include <sys/resource.h>

#include "amr_distribution.hpp"
#include "amr_partition.hpp"

namespace species_halos {

using namespace amr;
using namespace amr::distributed;

void requireAll(bool ok) {
    if (maximum({ok ? 0. : 1., 0., 0., 0.})[0]) {
        throw std::runtime_error("Incorrect species halo payload or mixed prediction");
    }
}

template <int D>
void check(int width, bool refine) {
    std::vector<std::vector<PointD<D>>> tags;
    if (refine) {
        tags.push_back({PointD<D>{}});
    }
    auto const layout = makeLayout<D>(width, tags, LayoutMode::octree, 4);
    ExchangePlanD<D> plan(layout, width);
    // One patch leaves all but one site idle. Four quadrants on four
    // sites include pairs that meet only at a periodic corner.
    std::vector<size_t> owners(layout.size());
    for (size_t p = 0; p < layout.size(); ++p) {
        owners[p] = p % sites();
    }
    struct Use {
        bool mixed = false, face = false;
    };
    using Cells = std::map<std::pair<int, int>, Use>;
    Cells receive;
    std::vector<Cells> send(sites());
    auto const add = [&](int dest, Cell c, bool face) {
        if (owners[dest] == owners[c.patch] || (owners[dest] != rank() && owners[c.patch] != rank())) {
            return;
        }
        auto &cells = owners[dest] == rank() ? receive : send[owners[dest]];
        auto &use = cells[{c.patch, c.index}];
        use.mixed |= layout[dest].level != layout[c.patch].level;
        use.face |= face;
    };
    for (int p = 0; p < int(layout.size()); ++p) {
        auto const ghosts = [&](auto const &list) {
            for (auto const &g : list) {
                for (int i = 0; i < g.count; ++i) {
                    add(p, plan.halos[p].donor(g, i), false);
                }
            }
        };
        for (auto const &list : plan.halos[p].faces) {
            ghosts(list);
        }
        ghosts(plan.halos[p].corners);
    }
    for (auto const &f : plan.interfaces) {
        add(f.left.patch, f.right, true);
        add(f.right.patch, f.left, true);
    }
    Partition<D> part(layout, plan, owners, true);
    auto const verify = [&]<HaloStencil stencil>(int start, size_t increments) {
        auto const wanted = [&](auto const &entry) {
            return (stencil == HaloStencil::full || entry.second.face) &&
                layout[entry.first.first].level >= start;
        };
        auto pending = receive;
        std::erase_if(pending, [&](auto const &entry) { return !wanted(entry); });
        size_t bytes = part.bytes, packets = part.packets;
        for (auto const &peer : send) {
            size_t values = 0;
            for (auto const &entry : peer) {
                if (wanted(entry)) {
                    values += 3 + (entry.second.mixed ? increments : 0);
                }
            }
            bytes += values * sizeof(double);
            packets += values != 0;
        }
        bool ok = true;
        part.template halos<stencil>(start, layout, 3, increments, [&](Cell c, bool mixed, auto transfer) {
            bool const local = part.owns(c.patch);
            int const index = local ? c.index : part.donorIndex(c);
            if (!local) {
                auto const it = pending.find({c.patch, index});
                ok &= it != pending.end() && it->second.mixed == mixed;
                if (it != pending.end()) {
                    pending.erase(it);
                }
            }
            for (size_t k = 0; k < 3 + (mixed ? increments : 0); ++k) {
                double const expected = (c.patch * 1000 + index) * 10 + k;
                double value = local ? expected : -1.;
                transfer(value);
                ok &= value == expected;
            }
        });
        requireAll(ok && pending.empty() && part.bytes == bytes && part.packets == packets);
    };
    verify.template operator()<HaloStencil::full>(0, 2);
    verify.template operator()<HaloStencil::interfaces>(0, 0);
    verify.template operator()<HaloStencil::full>(1, 2);
    verify.template operator()<HaloStencil::full>(0, 0);
}

struct Sample {
    double seconds;
    size_t bytes, buffers;
    long peakKiB;
    void serialize(auto &ar, unsigned) { ar & seconds & bytes & buffers & peakKiB; }
};

enum class Trial { paired, full, interfaces };

std::vector<Sample> run(int width, int species, int cycles, int repeats, Trial mode) {
    check<2>(4, false);
    check<2>(8, false);
    check<3>(8, true);
    if (!cycles) {
        return {};
    }
    std::vector<PointD<3>> tags;
    forEach(Region<3>(width / 4, 3 * width / 4), [&](auto x) { tags.push_back(x); });
    auto const layout = makeLayout<3>(width, {tags}, LayoutMode::octree, 4);
    ExchangePlanD<3> plan(layout, width);
    Partition<3> part(layout, plan, partition<3>(layout, 1, sites(), true, AmrPartition::level));
    std::vector<std::vector<double>> fields(layout.size());
    for (size_t p = 0; p < layout.size(); ++p) {
        size_t const cells = part.owns(p) ? layout[p].box.volume() : part.ghostCount(p);
        fields[p].resize(cells * species, double(p + 1));
    }
    auto const trial = [&]<HaloStencil stencil>(int count) {
        auto const bytes = part.bytes, buffers = part.packets;
        requireAll(true);
        auto const begin = std::chrono::steady_clock::now();
        for (int i = 0; i < count; ++i) {
            for (int phase = 0; phase < 2; ++phase) {
                part.halos<stencil>(0, layout, species, 0, [&](Cell c, bool, auto transfer) {
                    auto &v = fields[c.patch];
                    size_t const cells = v.size() / species;
                    for (size_t j = c.index; j < v.size(); j += cells) {
                        if (!phase && part.owns(c.patch)) {
                            double fraction = v[j] / v[c.index];
                            transfer(fraction);
                        } else {
                            transfer(v[j]);
                        }
                    }
                });
            }
        }
        double const wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - begin).count();
        rusage usage{};
        getrusage(RUSAGE_SELF, &usage);
        return Sample{wall, part.bytes - bytes, part.packets - buffers, usage.ru_maxrss};
    };
    // The peak RSS and hardware counters belong to the whole process.
    // Single-mode runs keep the other large payload out of that process.
    if (mode != Trial::interfaces) {
        trial.template operator()<HaloStencil::full>(1);
    }
    if (mode != Trial::full) {
        trial.template operator()<HaloStencil::interfaces>(1);
    }
    std::vector<Sample> samples;
    for (int r = 0; r < repeats; ++r) {
        for (int order : {0, 1}) {
            if ((r + order) % 2) {
                if (mode != Trial::full) {
                    samples.push_back(trial.template operator()<HaloStencil::interfaces>(cycles));
                }
            } else if (mode != Trial::interfaces) {
                samples.push_back(trial.template operator()<HaloStencil::full>(cycles));
            }
        }
    }
    return samples;
}

}    // namespace species_halos

HPX_PLAIN_ACTION(species_halos::run, speciesHalos_action);

int checkHalos(hpx::program_options::variables_map &args) {
    int status = 0;
    try {
        int const width = args["width"].as<int>(), species = args["species"].as<int>();
        int const cycles = args["cycles"].as<int>(), repeats = args["repeats"].as<int>();
        if (width < 16 || width % 16 || species < 1 || repeats < 1 || cycles < 0) {
            throw std::invalid_argument("Expected width divisible by 16 and positive counts or zero cycles");
        }
        using species_halos::Trial;
        auto const choice = args["mode"].as<std::string>();
        if (choice != "paired" && choice != "full" && choice != "interfaces") {
            throw std::invalid_argument("Choose paired, full or interfaces");
        }
        auto const mode = choice == "paired" ? Trial::paired : choice == "full" ? Trial::full : Trial::interfaces;
        std::vector<hpx::future<std::vector<species_halos::Sample>>> tasks;
        for (auto const &id : hpx::find_all_localities()) {
            tasks.push_back(hpx::async<speciesHalos_action>(id, width, species, cycles, repeats, mode));
        }
        hpx::wait_all(tasks);
        std::puts("sites,width,species,cycles,repeat,mode,site,seconds,bytes,buffers,peak_kib");
        for (size_t j = 0; j < tasks.size(); ++j) {
            size_t i = 0;
            for (auto const &s : tasks[j].get()) {
                size_t const r = mode == Trial::paired ? i / 2 : i;
                bool const faces = mode == Trial::paired ? (i + r) % 2 != 0 : mode == Trial::interfaces;
                std::printf("%zu,%d,%d,%d,%zu,%s,%zu,%.9f,%zu,%zu,%ld\n", tasks.size(), width, species,
                    cycles, 1 + r, faces ? "interfaces" : "full", j,
                    s.seconds, s.bytes, s.buffers, s.peakKiB);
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
    using namespace hpx::program_options;
    options_description options("HPX species halo checks");
    options.add_options()("width", value<int>()->default_value(32), "Base width")(
        "species", value<int>()->default_value(4), "Number of species")(
        "cycles", value<int>()->default_value(0), "Donor and budget pairs per trial, zero for checks only")(
        "mode", value<std::string>()->default_value("paired"), "paired, full or interfaces")(
        "repeats", value<int>()->default_value(1), "Samples per stencil");
    hpx::init_params params;
    params.cfg = {"hpx.stacks.small_size=1048576"};
    params.desc_cmdline = options;
    return hpx::init(checkHalos, argc, argv, params);
}
