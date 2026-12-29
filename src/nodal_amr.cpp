// Periodic Q3 Euler on the active patch or octree hierarchy.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "amr_regrid.hpp"
#include "nodal_amr_io.hpp"
#include "nodal_amr_step.hpp"
#include "nodal_evolve.hpp"
#include "nodal_run.hpp"

namespace nodal::adaptive {
namespace {

using Tags = std::vector<std::vector<amr::Point>>;

Layout layout(int width, Tags tags) {
    auto const &a = getOptions().amr;
    auto const mode = a.layout == "octree" ? amr::LayoutMode::octree : amr::LayoutMode::patch;
    return amr::makeLayout<2>(width, std::move(tags), mode, a.blockSize);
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

class Grid : public Stepper {
    int width_;
    bool ader_;
    Transfer transfer_;
    std::size_t changes_ = 0, updates_ = 0, mixed_ = 0;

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

    Grid(problems::Run const &run, checkpoint::Step &at)
      : width_(run.width)
      , ader_(run.integrator == "ader")
      , transfer_(getOptions().amr.levels > 0)
      , mesh(run.restart.empty() ? initialize(run) : restore(run, at)) {
        if (run.restart.empty())
            for (int l = 0; l < getOptions().amr.levels; ++l)
                if (!adapt()) break;
    }

    int stageCount() const { return ader_ ? 1 : 10; }

    void regrid(int cycle) {
        auto const &a = getOptions().amr;
        if (a.levels && amr::RegridSchedule(a, 0).due(cycle))
            changes_ += adapt();
    }

    double advance(double remaining, double cfl) {
        double const dt = step(mesh, transfer_, width_, ader_, remaining, cfl);
        updates_ += mesh.state.size();
        mixed_ += std::count_if(mesh.plan.interfaces.begin(), mesh.plan.interfaces.end(),
            [](auto const &f) { return f.half >= 0; });
        return dt;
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
        int finest = 0;
        for (auto const &p : mesh.layout) finest = std::max(finest, p.level);
        std::printf("amr dimensions=2 layout=%s patches=%zu cells=%zu finest_level=%d ratio=%d "
                    "stepping=synchronized layout_changes=%zu cell_updates=%zu mixed_subfaces=%zu\n",
            getOptions().amr.layout.c_str(), mesh.layout.size(), mesh.state.size(), finest,
            amr::refinementRatio(), changes_, updates_, mixed_);
    }
};

}    // namespace
}    // namespace nodal::adaptive

namespace problems::nodal_driver {

void runAdaptive(Run const &run, std::string const &base) {
    static_assert(kNodalOrder == nodal::adaptive::order);
    auto const &a = getOptions().amr;
    if (!amr::fitsHierarchy<2>(run.width, a.levels) || a.blockSize < 2 || a.blockSize % 2 ||
        run.width % a.blockSize)
        throw std::invalid_argument("Invalid nodal AMR base width, block size or finest resolution");
    checkpoint::Step at{};
    nodal::adaptive::Grid grid(run, at);
    evolve(grid, run, base, at,
        [&](checkpoint::Step step, bool resume) { output(grid.mesh, run, base, step, resume); },
        [&](std::string const &file, checkpoint::Step step) { write(grid.mesh, run, file, step); });
    grid.report();
}

}    // namespace problems::nodal_driver
