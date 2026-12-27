// Transfer cell averages only at synchronized endpoints of a periodic FLD solve.
#include <algorithm>
#include <bit>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

#include "amr_collectives.hpp"
#include "amr_exchange.hpp"
#include "fld_amr.hpp"
#include "options.hpp"

namespace fld {
namespace {

    using Point = amr::PointD<3>;
    using Tags = std::vector<std::vector<Point>>;

    void checkGrid(int width) {
        auto const &a = getOptions().amr;
        if (width < 4 || !std::has_single_bit(unsigned(width)) || a.levels < 0 ||
            a.levels > 14 || !amr::fitsHierarchy<3>(width, a.levels) ||
            a.blockSize < 2 || a.blockSize % 2 || width % a.blockSize ||
            (a.layout != "octree" && a.layout != "patch") ||
            !(a.threshold > 0 && std::isfinite(a.threshold)))
            throw std::invalid_argument("Invalid FLD refinement settings");
    }

    Layout makePatches(int width, Tags tags) {
        auto const &a = getOptions().amr;
        auto const mode = a.layout == "octree" ? amr::LayoutMode::octree : amr::LayoutMode::patch;
        auto layout = amr::makeLayout<3>(width, std::move(tags), mode, a.blockSize);
        // An unrefined or completely refined patch mesh can be a single cube.
        // A cut along x preserves the original order of every row.
        if (a.distributed && layout.size() == 1) {
            int const level = layout.front().level;
            int const n = width * amr::refinementPower(level);
            int const slabs = int(std::min<std::size_t>(n, amr::distributed::sites()));
            layout.clear();
            for (int i = 0; i < slabs; ++i) {
                Point const lo{i * n / slabs, 0, 0}, hi{(i + 1) * n / slabs, n, n};
                layout.push_back({level, amr::Region<3>(lo, hi)});
            }
        }
        return layout;
    }

    Tags tagJumps(Layout const &layout, amr::ExchangePlanD<3> const &plan,
        std::vector<std::size_t> const &offset, std::vector<double> const &values, std::size_t fields) {
        auto const &a = getOptions().amr;
        std::vector<unsigned char> marks(offset.back());
        auto const index = [&](amr::Cell c) { return offset[c.patch] + c.index; };
        auto const mark = [&](std::size_t i, std::size_t j) {
            if (marks[i] == 2 && marks[j] == 2) return;
            // A narrow spectral feature can be invisible in the gray sum.
            // The final field is material energy and does not drive refinement.
            for (std::size_t g = 0; g + 1 < fields; ++g) {
                double const x = values[i * fields + g], y = values[j * fields + g];
                if (x == y) continue;
                double const jump = std::abs(x - y) / std::max(x, y);
                if (jump >= a.threshold) {
                    marks[i] = marks[j] = 2;
                    return;
                }
                if (jump >= 0.5 * a.threshold) {
                    if (!marks[i]) marks[i] = 1;
                    if (!marks[j]) marks[j] = 1;
                }
            }
        };
        for (std::size_t p = 0; p < layout.size(); ++p) {
            auto const &box = layout[p].box;
            auto const stride = box.strides();
            for (int d = 0; d < 3; ++d)
                forEach(box.shrink(d, {0, 1}), [&](Point x) {
                    auto const i = offset[p] + box.flatten(x);
                    mark(i, i + stride[d]);
                });
        }
        for (auto const &face : plan.interfaces)
            mark(index(face.left), index(face.right));

        Tags tags(a.levels);
        for (std::size_t p = 0; p < layout.size(); ++p) {
            auto const &[level, box] = layout[p];
            forEach(box, [&](Point x) {
                auto const action = marks[offset[p] + box.flatten(x)];
                if (action && level > 0) tags[level - 1].push_back(amr::parent(x));
                if (action == 2 && level < a.levels) tags[level].push_back(x);
            });
        }
        return tags;
    }

}    // namespace

Layout initialLayout(int width) {
    checkGrid(width);
    return makePatches(width, {});
}

bool adapt(Layout &layout, std::vector<double> &values, int width, std::size_t fields) {
    checkGrid(width);
    int const levels = getOptions().amr.levels;
    if (!levels) return false;
    amr::ExchangePlanD<3> plan(layout, width, amr::validateLayout(layout, width, levels), false);
    std::vector<std::size_t> offset(layout.size() + 1);
    for (std::size_t p = 0; p < layout.size(); ++p)
        offset[p + 1] = offset[p] + layout[p].box.volume();
    if (fields < 2 || values.size() % fields || values.size() / fields != offset.back())
        throw std::invalid_argument("FLD remap needs all bands and the gas energy for each cell");

    auto tags = tagJumps(layout, plan, offset, values, fields);
    std::vector<amr::Interface>().swap(plan.interfaces);
    auto next = makePatches(width, std::move(tags));
    if (std::equal(layout.begin(), layout.end(), next.begin(), next.end(),
            [](auto const &x, auto const &y) { return x.level == y.level && x.box == y.box; }))
        return false;

    std::size_t count = 0;
    for (auto const &patch : next) {
        amr::layout_detail::checkPatchSize(patch.box);
        count += patch.box.volume();
    }
    if (count > values.max_size() / fields)
        throw std::length_error("Too many FLD fields on refined mesh");
    std::vector<double> remapped;
    remapped.reserve(count * fields);

    // A single regrid may collapse several levels. Visit all descendants of
    // a restricted cell together, sharing the donor search across bands and gas.
    int const children = amr::refinementPower(3);
    std::vector<long double> sum(fields);
    auto const source = [&](amr::Cell c) {
        return values.data() + fields * (offset[c.patch] + c.index);
    };
    auto const restrict = [&](auto const &self, int level, Point x, long double weight) -> void {
        weight /= children;
        for (int i = 0; i < children; ++i) {
            auto const y = amr::childPoint(x, i);
            auto const c = plan.locate(layout, level + 1, y);
            if (layout[c.patch].level > level + 1) {
                self(self, level + 1, y, weight);
            } else {
                auto const *u = source(c);
                for (std::size_t f = 0; f < fields; ++f)
                    sum[f] += weight * u[f];
            }
        }
    };
    for (auto const &[level, box] : next) {
        forEach(box, [&](Point x) {
            auto const c = plan.locate(layout, level, x);
            if (layout[c.patch].level <= level) {
                auto const *u = source(c);
                remapped.insert(remapped.end(), u, u + fields);
            } else {
                std::fill(sum.begin(), sum.end(), 0.L);
                restrict(restrict, level, x, 1.L);
                for (auto value : sum) remapped.push_back(double(value));
            }
        });
    }
    layout.swap(next);
    values.swap(remapped);
    return true;
}

}    // namespace fld
