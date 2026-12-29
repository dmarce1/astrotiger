// Tensor Q3 transfer for Lobatto elements and their one-dimensional mortars.
#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <stdexcept>
#include <vector>

#include "amr_transfer.hpp"
#include "nodal_amr.hpp"
#include "nodal_amr_policy.hpp"
#include "nodal_hydro.hpp"

namespace nodal::adaptive {

class Transfer {
    using Nodes = nodal::detail::Line<order>;
    using Matrix = std::array<std::array<double, order>, order>;
    struct Maps {
        Matrix down, up;
    };
    int const ratio_ = amr::refinementRatio();
    std::vector<Maps> maps_;
    bool const sod_;

    bool acceptable(Gas const &u) const {
        return admissible(u) && (!sod_ || meetsSodBounds(u));
    }

    bool acceptable(Cell const &cell) const {
        for (auto const &u : cell)
            if (!acceptable(u)) return false;
        return true;
    }

    // Prolong differences from the first point to preserve constant states
    // exactly. A single restricted face includes its own area Jacobian.
    template <bool up>
    Face line(Face const &input, int digit) const {
        auto const &m = up ? maps_[digit].up : maps_[digit].down;
        Face out;
        if constexpr (up) {
            for (int i = 0; i < order; ++i)
                out[i] = m[i][0] * input[0];
        } else {
            out.fill(input[0]);
        }
        for (int j = 1; j < order; ++j) {
            auto const &v = up ? input[j] : input[j] - input[0];
            for (int i = 0; i < order; ++i)
                out[i] += m[i][j] * v;
        }
        return out;
    }

    // Child digits are x-fastest while the nodal array is y-fastest.
    // Apply the 1D operator twice to retain all mixed tensor modes.
    template <bool up>
    Cell project(Cell cell, int child) const {
        for (int i = 0; i < order; ++i) {
            Face row;
            for (int j = 0; j < order; ++j)
                row[j] = cell[i * order + j];
            auto const out = line<up>(row, child / ratio_);
            for (int j = 0; j < order; ++j)
                cell[i * order + j] = out[j];
        }
        for (int j = 0; j < order; ++j) {
            Face column;
            for (int i = 0; i < order; ++i)
                column[i] = cell[i * order + j];
            auto const out = line<up>(column, child % ratio_);
            for (int i = 0; i < order; ++i)
                cell[i * order + j] = out[i];
        }
        return cell;
    }

    // Use a single reference for the whole restriction tree. Subtract it
    // before projection and restore it once, at the final coarse leaf.
    Cell gather(Mesh const &old, int level, amr::Point x, Gas const &reference) const {
        auto const src = old.plan.locate(old.layout, level, x);
        if (old.layout[src.patch].level == level) {
            Cell result = old.state[old.index(src)];
            for (auto &u : result)
                u -= reference;
            return result;
        }
        Cell result{};
        for (int c = 0; c < ratio_ * ratio_; ++c)
            result += project<true>(gather(old, level + 1, amr::childPoint(x, c), reference), c);
        return result;
    }

    double factor(Cell const &cell, Gas const &average) const {
        double theta = 1;
        for (auto const &u : cell)
            if (!admissible(u))
                theta = nodal::detail::positivityFactor(average, u - average, theta);
        if (!sod_) return theta;
        // The chord bounds pressure from below. Start at the positive
        // endpoint already selected above, including for projected vacuum.
        auto const a = detail::values(average), floor = sodBounds().lower;
        double cap = 1;
        auto const limit = [&](double center, double value, double lower) {
            if (value < lower)
                cap = center <= lower ? 0. : std::min(cap, (center - lower) / (center - value));
        };
        for (auto const &u : cell) {
            auto const b = detail::values(average + theta * (u - average));
            limit(a.rho, b.rho, floor.rho);
            limit(a.p, b.p, floor.p);
            limit(a.tau, b.tau, floor.tau);
        }
        return theta * cap;
    }

    void contract(Cell &cell, Gas const &average, double theta) const {
        for (auto &u : cell)
            u = average + theta * (u - average);
        if (!acceptable(cell))
            throw std::domain_error("Inadmissible nodal AMR transfer");
    }

    // Each admissible leaf mean is retained unless a sibling has a bad
    // mean. In that case contract all descendants about their old parent
    // with one common factor, including descendants on other patches.
    double scatter(Mesh &next, int level, amr::Point x, Cell const &input, Gas const &parent) const {
        auto const dst = next.plan.locate(next.layout, level, x);
        if (next.layout[dst.patch].level == level) {
            auto &cell = next.state[next.index(dst)];
            cell = input;
            if (!acceptable(cell)) {
                auto const local = mean(cell);
                if (!acceptable(local))
                    return factor(cell, parent);
                contract(cell, local, factor(cell, local));
            }
            return 1;
        }
        double theta = 1;
        for (int c = 0; c < ratio_ * ratio_; ++c)
            theta = std::min(theta, scatter(next, level + 1, amr::childPoint(x, c),
                project<false>(input, c), parent));
        return theta;
    }

    void repair(Mesh &next, int level, amr::Point x, Gas const &parent, double theta) const {
        auto const dst = next.plan.locate(next.layout, level, x);
        if (next.layout[dst.patch].level == level) {
            contract(next.state[next.index(dst)], parent, theta);
            return;
        }
        for (int c = 0; c < ratio_ * ratio_; ++c)
            repair(next, level + 1, amr::childPoint(x, c), parent, theta);
    }

public:
    // Compose the Lobatto and exact Legendre maps once per ratio. The
    // underlying AMR transfers use the runtime ratio outside constant evaluation.
    explicit Transfer(bool refined = true, bool sod = false) : maps_(refined ? ratio_ : 0), sod_(sod) {
        if (!refined) return;
        for (int c = 0; c < ratio_; ++c) {
            for (int j = 0; j < order; ++j) {
                Nodes::Volume unit{};
                unit[j] = 1;
                auto const modes = Nodes::toLegendre(unit);
                auto const down = Nodes::fromLegendre(amr::prolong<1, order>(modes, c));
                auto const up = Nodes::fromLegendre(amr::restrictChild<1, order>(modes, c));
                for (int i = 0; i < order; ++i) {
                    maps_[c].down[i][j] = down[i];
                    maps_[c].up[i][j] = up[i];
                }
            }
        }
    }

    Face prolong(Face const &face, int half) const {
        return line<false>(face, half);
    }

    Face restrictChild(Face const &face, int half) const {
        return line<true>(face, half);
    }

    void remap(Mesh const &old, Mesh &next) const {
        for (std::size_t p = 0; p < next.layout.size(); ++p) {
            auto const &[level, box] = next.layout[p];
            forEach(box, [&](amr::Point x) {
                auto const src = old.plan.locate(old.layout, level, x);
                int const source = old.layout[src.patch].level;
                auto const &input = old.state[old.index(src)];
                auto &output = next.state[next.offset[p] + box.flatten(x)];
                if (source == level) {
                    output = input;
                } else if (source > level) {
                    output = gather(old, level, x, input.front());
                    for (auto &u : output)
                        u += input.front();
                    if (!acceptable(output)) {
                        auto const average = mean(output);
                        if (!acceptable(average))
                            throw std::domain_error("Inadmissible coarsened nodal mean");
                        contract(output, average, factor(output, average));
                    }
                } else {
                    // Only the descendant containing the parent's lower
                    // corner initiates this refinement, even over many levels.
                    int const scale = amr::refinementPower(level - source);
                    if (x[0] % scale || x[1] % scale)
                        return;
                    amr::Point const origin{x[0] / scale, x[1] / scale};
                    auto const average = mean(input);
                    double const theta = scatter(next, source, origin, input, average);
                    if (theta < 1)
                        repair(next, source, origin, average, theta);
                }
            });
        }
    }
};

}    // namespace nodal::adaptive
