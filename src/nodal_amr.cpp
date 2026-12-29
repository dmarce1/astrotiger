// Periodic Q3 Euler on the active patch or octree hierarchy.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "amr_collectives.hpp"
#include "amr_regrid.hpp"
#include "nodal_amr_io.hpp"
#include "nodal_amr_step.hpp"
#include "nodal_amr_workers.hpp"
#include "nodal_evolve.hpp"
#include "nodal_run.hpp"

namespace nodal::adaptive {
namespace {

using Tags = std::vector<std::vector<amr::Point>>;

Layout layout(int width, Tags tags) {
    auto const &a = getOptions().amr;
    auto const mode = a.layout == "octree" ? amr::LayoutMode::octree : amr::LayoutMode::patch;
    auto boxes = amr::makeLayout<2>(width, std::move(tags), mode, a.blockSize);
    if (mode == amr::LayoutMode::octree) return boxes;
    // Clustering can leave a whole uniform domain in a single patch.
    // Bound patch work independently of the number of HPX localities so
    // checkpoints and the order of corner contributions stay reproducible.
    int const span = a.blockSize * std::clamp(width / (2 * a.blockSize), 1, 4);
    Layout tiles;
    for (auto const &[level, box] : boxes) {
        int const nx = box.upperBound(0), ny = box.upperBound(1);
        for (int x = box.lowerBound(0); x < nx; x += span)
            for (int y = box.lowerBound(1); y < ny; y += span)
                tiles.push_back({level, amr::Region<2>({x, y}, {std::min(nx, x + span), std::min(ny, y + span)})});
    }
    return tiles;
}

Mesh initialize(problems::Run const &run) {
    Mesh mesh(run.width, layout(run.width, Tags(getOptions().amr.levels)));
    auto const &nodes = detail::Line<order>::nodes;
    problems::nodal_driver::InitialData const init(run);
    for (std::size_t p = 0; p < mesh.layout.size(); ++p) {
        auto const &box = mesh.layout[p].box;
        forEach(box, [&](amr::Point x) {
            auto &cell = mesh.state[mesh.offset[p] + box.flatten(x)];
            auto const coordinate = [&](int d, int k) {
                return (x[d] + 0.5 * (1 + nodes[k])) / run.width;
            };
            for (int i = 0; i < order; ++i)
                for (int j = 0; j < order; ++j)
                    cell[order * i + j] = init({coordinate(0, i), coordinate(1, j)}, x[0], x[1]);
        });
    }
    return mesh;
}

// Use the same jumps and half-threshold retention as modal Euler.
Layout taggedLayout(Mesh const &mesh, int width) {
    auto const &a = getOptions().amr;
    Tags tags(a.levels);
    auto const tag = [&](amr::Cell c, bool refine) {
        auto const &[level, box] = mesh.layout[c.patch];
        int const n = int(box.span(1));
        amr::Point const x{box.lowerBound(0) + c.index / n, box.lowerBound(1) + c.index % n};
        if (level) tags[level - 1].push_back(amr::parent(x));
        if (refine && level < a.levels) tags[level].push_back(x);
    };
    struct Values {
        double density, energy;
    };
    std::vector<Values> values;
    values.reserve(mesh.state.size());
    for (auto const &cell : mesh.state) {
        auto const u = mean(cell);
        values.push_back({u.getDensity(), u.getEnergy()});
    }
    faces(mesh, [&](amr::Interface f) {
        auto const &u = values[mesh.index(f.left)], &v = values[mesh.index(f.right)];
        auto const jump = [](double l, double r) { return std::abs(r - l) / std::max(l, r); };
        double const indicator = std::max(jump(u.density, v.density), jump(u.energy, v.energy));
        if (indicator >= 0.5 * a.threshold) {
            tag(f.left, indicator >= a.threshold);
            tag(f.right, indicator >= a.threshold);
        }
    });
    return layout(width, std::move(tags));
}

class Grid {
    int width_;
    bool ader_;
    Subcells policy_;
    Transfer transfer_;
    Statistics stats_;
    std::size_t batches_ = 0, fineSteps_ = 0, bytes_ = 0, packets_ = 0;
    std::size_t transferBytes_ = 0, transferPackets_ = 0;
    std::size_t changes_ = 0, updates_ = 0, mixed_ = 0, remoteMixed_ = 0;

    bool adapt() {
        auto boxes = taggedLayout(mesh, width_);
        if (std::equal(mesh.layout.begin(), mesh.layout.end(), boxes.begin(), boxes.end(),
                [](auto const &a, auto const &b) { return a.level == b.level && a.box == b.box; }))
            return false;
        Mesh next(width_, std::move(boxes));
        transfer_.remap(mesh, next);
        mesh = std::move(next);
        return true;
    }

public:
    using State = Gas;
    Mesh mesh;

    Grid(problems::Run const &run, checkpoint::Step &at, Subcells policy)
      : width_(run.width)
      , ader_(run.integrator == "ader")
      , policy_(policy)
      , transfer_(getOptions().amr.levels > 0, bounded(policy))
      , mesh(run.restart.empty() ? initialize(run) : restore(run, at, policy)) {
        if (run.restart.empty())
            for (int l = 0; l < getOptions().amr.levels; ++l)
                if (!adapt()) break;
    }

    int stageCount() const { return ader_ ? 1 : 10; }

    Statistics const &statistics() const { return stats_; }

    void interval(problems::Run const &run, checkpoint::Step &step, std::size_t &retries) {
        auto const &a = getOptions().amr;
        amr::RegridSchedule const schedule(a, a.subcycle ? mesh.last - mesh.first : 0, mesh.regridOffset);
        int const limit = amr::distributed::batchLimit(step.cycle, a, run, schedule);
        auto const batch = advanceOwners(mesh, width_, ader_, step.cycle, step.time, run.finalTime, limit, policy_);
        auto const &r = batch.result;
        step = {step.cycle + r.cycles, r.time};
        retries += batch.retries;
        remoteMixed_ += batch.remoteMixed * r.cycles;
        stats_.accept(batch.stats);
        ++batches_;
        updates_ += r.updates;
        fineSteps_ += r.fineSteps;
        bytes_ += r.bytes;
        packets_ += r.packets;
        transferBytes_ += r.transferBytes;
        transferPackets_ += r.transferPackets;
        for (auto const &f : mesh.plan.interfaces) {
            if (f.half < 0) continue;
            int const level = std::max(mesh.layout[f.left.patch].level, mesh.layout[f.right.patch].level);
            mixed_ += std::size_t(r.cycles) * mesh.steps(level, a.subcycle);
        }
        if (a.levels && schedule.due(step.cycle) && adapt()) {
            ++changes_;
            mesh.regridOffset = amr::RegridSchedule(a, a.subcycle ? mesh.last - mesh.first : 0, step.cycle).offset();
        }
    }

    Gas integral() const {
        Gas total;
        for (std::size_t p = 0; p < mesh.layout.size(); ++p) {
            double const h = 1. / (width_ * amr::refinementPower(mesh.layout[p].level));
            Gas sum;
            for (auto i = mesh.offset[p]; i < mesh.offset[p + 1]; ++i)
                sum += mean(mesh.state[i]);
            total += (h * h) * sum;
        }
        return total;
    }

    void report() const {
        auto const &a = getOptions().amr;
        std::printf("amr dimensions=2 layout=%s patches=%zu cells=%zu finest_level=%d ratio=%d "
                    "stepping=%s layout_changes=%zu cell_updates=%zu mixed_subfaces=%zu fine_steps=%zu "
                    "remote_mixed_subfaces=%zu localities=%zu batches=%zu bytes=%zu packets=%zu transfer_bytes=%zu transfer_packets=%zu\n",
            a.layout.c_str(), mesh.layout.size(), mesh.state.size(), mesh.last, amr::refinementRatio(),
            a.subcycle ? "subcycle" : "synchronized", changes_, updates_, mixed_, fineSteps_,
            remoteMixed_, amr::distributed::sites(), batches_, bytes_, packets_, transferBytes_, transferPackets_);
    }
};

}    // namespace
}    // namespace nodal::adaptive

namespace problems::nodal_driver {

void runAdaptive(Run const &run, std::string const &base, nodal::adaptive::Subcells policy) {
    if (bounded(policy) && run.name != "sod")
        throw std::invalid_argument("Bounded nodal AMR requires Sod initial data");
    static_assert(kNodalOrder == nodal::adaptive::order);
    auto const &a = getOptions().amr;
    if (!amr::fitsHierarchy<2>(run.width, a.levels) || a.blockSize < 2 || a.blockSize % 2 ||
        run.width % a.blockSize)
        throw std::invalid_argument("Invalid nodal AMR base width, block size or finest resolution");
    checkpoint::Step at{};
    nodal::adaptive::Grid grid(run, at, policy);
    evolve(grid, run, base, at,
        [&](checkpoint::Step step, bool resume) { output(grid.mesh, run, base, step, resume); },
        [&](std::string const &file, checkpoint::Step step) { write(grid.mesh, run, file, step, policy); }, policy);
    grid.report();
}

}    // namespace problems::nodal_driver
