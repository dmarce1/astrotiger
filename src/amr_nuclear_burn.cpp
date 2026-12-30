#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <fstream>
#include <iomanip>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/serialization/vector.hpp>

#include "amr_apex.hpp"
#include "amr_collectives.hpp"
#include "amr_layout.hpp"
#include "amr_nuclear_burn.hpp"
#include "amr_partition.hpp"
#include "amr_workers.hpp"
#include "chemistry.hpp"
#include "nuclear.hpp"
#include "options.hpp"
#include "problems.hpp"

namespace problems::parcel {

namespace d = amr::distributed;
using Patch = amr::PatchBox<1>;

// One fixed thermal peak on a unit slab. Leave the wings at the requested
// one-zone temperature and resolve the peak from the coarse cell centres.
double shape(double x) {
    return std::max(0., 1 - 4 * std::abs(x - .5));
}

double initialTemperature(double base, double x) {
    return base * (1 + .25 * shape(x));
}

std::vector<Patch> mesh(int width) {
    auto const &a = getOptions().amr;
    std::vector<std::vector<amr::PointD<1>>> tags(1);
    for (int i = 0; i < width; ++i)
        if (shape((i + .5) / width) >= a.threshold) tags[0].push_back({i});
    auto const mode = a.layout == "octree" ? amr::LayoutMode::octree : amr::LayoutMode::patch;
    auto leaves = amr::makeLayout<1>(width, std::move(tags), mode, a.blockSize);
    amr::validateLayout(leaves, width, 1);
    std::ranges::sort(leaves, {}, [](Patch const &p) {
        return p.box.lowerBound(0) * (p.level ? 1 : 2);
    });
    return leaves;
}

struct Job {
    int width;
    double seconds;
    bool output;
    std::vector<std::uint16_t> boxes;

    void serialize(auto &ar, unsigned) {
        ar & width & seconds & output & boxes;
    }
    std::size_t bytes() const {
        return sizeof(width) + sizeof(seconds) + sizeof(output) + boxes.size() * sizeof(std::uint16_t);
    }
};

struct Reply {
    std::uint32_t site = 0;
    int cells = 0;
    std::vector<double> values;

    void serialize(auto &ar, unsigned) {
        ar & site & cells & values;
    }
    std::size_t bytes() const {
        return sizeof(site) + sizeof(cells) + values.size() * sizeof(double);
    }
};

// Specific heat release, electrons per baryon, then the network abundances.
// Only the leaf profile carries the final temperature, which is not additive.
using Budget = std::array<double, 2 + nuclear::count>;
constexpr std::size_t fields = Budget{}.size();

void add(Budget &sum, std::span<double const> row) {
    for (std::size_t k = 0; k < fields; ++k) sum[k] += row[k];
}

// A parent and both of its children have the same density. Restrict the
// solved sources and species by mass, never the nonlinear inputs to burn().
// Even block sizes guarantee a sibling pair never straddles an owner cut.
Budget restrictPatch(Patch const &p, auto const &leaf, auto const &parent) {
    Budget sum{};
    int const stride = p.level ? 2 : 1;
    for (int i = p.box.lowerBound(0); i < p.box.upperBound(0); i += stride) {
        Budget row = leaf(i);
        if (p.level) {
            auto const sibling = leaf(i + 1);
            for (std::size_t k = 0; k < fields; ++k) row[k] = .5 * (row[k] + sibling[k]);
        }
        parent(i / stride, row);
        add(sum, row);
    }
    return sum;
}

Reply solve(Job job, nuclear::Fractions const &fuel) {
    auto const patches = d::unpackLayout<1>(std::move(job.boxes), 1);
    auto const &initial = getOptions().burn;
    nuclear::Network const network;
    Reply reply;
    reply.site = d::rank();
    auto &data = reply.values;
    std::size_t count = 0;
    for (auto const &[level, box] : patches) count += box.volume();
    data.reserve(job.output ? (fields + 1) * count : fields * patches.size());
    for (auto const &p : patches) {
        int const n = job.width * (p.level ? 2 : 1);
        auto const burn = [&](int i) {
            Budget row;
            std::ranges::copy(fuel, row.begin() + 2);
            double const t = initialTemperature(initial.temperature, (i + .5) / n);
            auto const result = network.burn(initial.density, t, job.seconds, std::span(row).subspan(2));
            ++reply.cells;
            row[0] = result.specificHeatRelease;
            row[1] = result.electronFraction;
            if (job.output) {
                data.push_back(result.temperature);
                data.insert(data.end(), row.begin(), row.end());
            }
            return row;
        };
        if (job.output) {
            // The console reconstructs parents from the requested leaves.
            // Do not send the same species twice.
            for (int i = p.box.lowerBound(0); i < p.box.upperBound(0); ++i) burn(i);
        } else {
            auto const sum = restrictPatch(p, burn, [](int, Budget const &) {});
            data.insert(data.end(), sum.begin(), sum.end());
        }
    }
    return reply;
}

Reply remote(Job job) {
    OCTOII_APEX_SCOPE(timer, "actions.amr_nuclear_burn");
    auto const fuel = nuclear::fuel(chemistry::Composition::parse(getOptions().burn.fuel));
    return solve(std::move(job), fuel);
}

}    // namespace problems::parcel

HPX_PLAIN_ACTION(problems::parcel::remote, amrNuclearBurn_action);

namespace problems::parcel {

struct Owner {
    int cells = 0, fine = 0;
    std::size_t patches = 0;
    double heat = 0;
    int parents() const { return cells - fine / 2; }
};

// There is no transport between independent parcels. Send one interval
// per nonempty peer and drain every result before opening either profile.
std::vector<Reply> launch(std::vector<Job> jobs, nuclear::Fractions const &fuel) {
    std::vector<Reply> replies(jobs.size());
    if (jobs.size() == 1) {
        replies.front() = solve(std::move(jobs.front()), fuel);
        return replies;
    }
    auto const &targets = d::workerTargets();
    std::vector<hpx::future<Reply>> pending(jobs.size() - 1);
    std::exception_ptr failed;
    try {
        for (std::size_t s = 1; s < jobs.size(); ++s)
            pending[s - 1] = hpx::async<amrNuclearBurn_action>(targets.at(s), std::move(jobs[s]));
        replies[0] = solve(std::move(jobs[0]), fuel);
    } catch (...) {
        failed = std::current_exception();
    }
    for (std::size_t i = 0; i < pending.size(); ++i) {
        if (!pending[i].valid()) continue;
        try {
            replies[i + 1] = pending[i].get();
        } catch (...) {
            if (!failed) failed = std::current_exception();
        }
    }
    if (failed) std::rethrow_exception(failed);
    return replies;
}

void open(std::ofstream &file, char const *path, char const *header) {
    file.exceptions(std::ios::badbit | std::ios::failbit);
    file.open(path);
    file << std::setprecision(17) << header << ",delta_e,Ye";
    for (std::size_t k = 0; k < nuclear::count; ++k) file << ",X" << k;
    file << '\n';
}

void write(std::ofstream &file, Budget const &row) {
    for (double v : row) file << ',' << v;
    file << '\n';
}

Budget profile(Run const &run, Patch const &p, std::span<double const> data,
    std::ofstream &leaves, std::ofstream &parents) {
    auto const &initial = getOptions().burn;
    int const n = run.width * (p.level ? 2 : 1);
    return restrictPatch(p, [&](int i) {
        double const x = (i + .5) / n;
        leaves << x << ',' << p.level << ',' << 1. / n << ',' << initial.density << ','
               << initialTemperature(initial.temperature, x) << ',' << data.front();
        Budget row;
        std::copy_n(data.begin() + 1, fields, row.begin());
        data = data.subspan(fields + 1);
        write(leaves, row);
        return row;
    }, [&](int i, Budget const &row) {
        parents << (i + .5) / run.width << ',' << 1. / run.width << ',' << initial.density;
        write(parents, row);
    });
}

void advance(Run const &run) {
    auto const &a = getOptions().amr;
    auto const &initial = getOptions().burn;
    auto const sites = d::sites();
    if (run.order != 1 || run.width < 8 || !amr::fitsHierarchy<1>(run.width, 1) ||
        a.levels != 1 || a.ratio != 2 || a.subcycle || a.regridByFineStep || a.regridInterval ||
        a.batchCycles || a.partition != AmrPartition::level || (sites > 1 && !a.distributed))
        throw std::invalid_argument("Nuclear AMR requires fixed synchronized 2:1 FV1 parcels");
    if (!(initial.temperature > 0 && initial.temperature < 1.e11 &&
            initial.density > 0 && std::isfinite(initial.density)))
        throw std::invalid_argument("Invalid nuclear AMR initial state");
    auto const fuel = nuclear::fuel(chemistry::Composition::parse(initial.fuel));
    auto const layout = mesh(run.width);
    auto const active = std::min(sites, layout.size());
    auto const owner = d::partition<1>(layout, 1, active, false);
    std::vector<Job> jobs(active, {run.width, run.finalTime, run.output, {}});
    std::vector<Owner> work(active);
    int cells = 0, fine = 0;
    for (std::size_t j = 0; j < layout.size(); ++j) {
        auto const &[level, box] = layout[j];
        auto const s = owner[j];
        if (level && (box.lowerBound(0) % 2 || box.upperBound(0) % 2))
            throw std::runtime_error("Split sibling pair in nuclear AMR");
        auto &boxes = jobs[s].boxes;
        boxes.push_back(level);
        boxes.push_back(box.lowerBound(0));
        boxes.push_back(box.upperBound(0));
        ++work[s].patches;
        work[s].cells += box.volume();
        cells += box.volume();
        if (level) {
            work[s].fine += box.volume();
            fine += box.volume();
        }
    }
    std::size_t bytes = 0;
    for (std::size_t s = 1; s < active; ++s) bytes += jobs[s].bytes();
    auto const replies = launch(std::move(jobs), fuel);
    std::vector<std::span<double const>> data(active);
    for (std::size_t s = 0; s < active; ++s) {
        auto const &r = replies[s];
        auto const &w = work[s];
        if (r.site != s || r.cells != w.cells ||
            r.values.size() != (run.output ? (fields + 1) * w.cells : fields * w.patches))
            throw std::runtime_error("Incomplete nuclear AMR owner response");
        data[s] = r.values;
        if (s) bytes += r.bytes();
    }

    std::ofstream leaves, parents;
    if (run.output) {
        open(leaves, "nuclear_burn.csv", "x,level,dx,density,initial_temperature,temperature");
        open(parents, "nuclear_burn.restricted.csv", "x,dx,density");
    }
    Budget total{};
    double const mass = initial.density / run.width;
    for (std::size_t j = 0; j < layout.size(); ++j) {
        auto const s = owner[j];
        auto &input = data[s];
        Budget patch;
        if (run.output) {
            patch = profile(run, layout[j], input, leaves, parents);
            input = input.subspan((fields + 1) * layout[j].box.volume());
        } else {
            std::copy_n(input.begin(), fields, patch.begin());
            input = input.subspan(fields);
        }
        add(total, patch);
        work[s].heat += mass * patch[0];
    }
    if (run.output) {
        leaves.close();
        parents.close();
    }

    auto const &isotopes = nuclear::isotopes();
    double ye = 0;
    for (std::size_t k = 0; k < nuclear::count; ++k)
        ye += fuel[k] * isotopes[k].Z / isotopes[k].A;
    if (a.distributed) {
        double remoteHeat = 0;
        for (std::size_t s = 0; s < sites; ++s) {
            auto const w = s < active ? work[s] : Owner{};
            std::printf("owner=%zu cells=%d fine_cells=%d restricted_cells=%d heat=%.17g\n",
                s, w.cells, w.fine, w.parents(), w.heat);
            if (s) remoteHeat += w.heat;
        }
        std::printf("localities=%zu halo_bytes=0 halo_buffers=0 transfer_bytes=%zu "
                    "transfer_buffers=%zu remote_cells=%d remote_fine_cells=%d "
                    "remote_restricted_cells=%d remote_heat=%.17g\n",
            sites, bytes, 2 * (active - 1), cells - work[0].cells, fine - work[0].fine,
            run.width - work[0].parents(), remoteHeat);
    }
    std::printf("amr dimensions=1 layout=%s patches=%zu cells=%d finest_level=%d "
                "layout_changes=0 stepping=synchronized fine_steps=1 cell_updates=%d\n",
        a.layout.c_str(), layout.size(), cells, int(fine > 0), cells);
    std::printf("steps=1 network=%s density=%.17g initial_mass=%.17g mass=%.17g "
                "initial_Ye=%.17g Ye=%.17g heat=%.17g restricted_cells=%d fine_cells=%d\n",
        nuclear::name.data(), initial.density, initial.density, mass * (cells - fine / 2),
        ye, total[1] / run.width, mass * total[0], run.width, fine);
    for (std::size_t k = 0; k < nuclear::count; ++k)
        std::printf("Z=%u A=%u initial_X=%.17g X=%.17g\n", isotopes[k].Z, isotopes[k].A,
            fuel[k], total[k + 2] / run.width);
}

}    // namespace problems::parcel

namespace problems {

void amrNuclearBurn(Run const &run) {
    parcel::advance(run);
}

}    // namespace problems
