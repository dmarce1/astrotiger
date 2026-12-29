// Private terminal retry for the fixed binary sheet. No operation changes
// CT or density. Only the optional face transfer changes a cell mean.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <exception>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

#include "amr_mhd_projection_lp.hpp"
#include "amr_mhd_sheet.hpp"

namespace sheet_pressure {

constexpr double target = .125, required = .99 * target;

inline State extract(Grid const &grid, size_t p, int c, Fluid &u) {
    State mean{};
    for (int f = 0; f < 9; ++f)
        mean[f] = grid.state(p)[f][0][c];
    for (size_t f = 0; f < u.size(); ++f)
        for (size_t m = 0; m < u[f].size(); ++m)
            u[f][m] = grid.state(p)[f][m][c];
    return mean;
}

inline void require(bool ok, char const *message) {
    if (!ok)
        throw std::runtime_error(message);
}

struct Momentum {
    size_t patch;
    int cell;
    std::array<Modes, 3> modes;
};

struct Mean {
    size_t patch;
    int cell;
    double value;
    bool donor;
};

struct Correction {
    std::vector<Edit> edits;
    std::vector<Momentum> momenta;
    std::vector<Mean> means;
    size_t cold = 0, fixed = 0, donorsWithoutFit = 0, donors = 0, receivers = 0, pairs = 0;
    double volumeEnergy = 0, largest = 0, residual = 0, bound = 0, gap = 0;
    int pivots = 0;

    size_t bytes() const {
        return edits.capacity() * sizeof(Edit) + momenta.capacity() * sizeof(Momentum) +
            means.capacity() * sizeof(Mean);
    }

    void swap(Grid &grid) {
        for (auto &e : edits)
            e.exchange(grid);
        for (auto &v : momenta)
            for (int d = 0; d < 3; ++d)
                for (size_t m = 1; m < v.modes[d].size(); ++m)
                    std::swap(grid.state(v.patch)[d][m][v.cell], v.modes[d][m]);
        for (auto &e : means)
            std::swap(grid.state(e.patch)[4][0][e.cell], e.value);
    }

    // Check the LP candidate by the original transform and EOS. A failure
    // of the moment bound is a diagnostic error, never a license to move E.
    Optimum optimum(Fluid &u, Nodes &v, State const &mean) {
        auto const opt = fit(u, v, mean);
        auto const next = margin(u, v, mean);
        require(next.minimum > 0 && std::abs(opt.lower - next.pressureRatio) < 1.e-9,
            "LP disagrees with sheet pressure");
        pivots = std::max(pivots, opt.pivots);
        gap = std::max(gap, std::abs(opt.upper - opt.lower));
        return opt;
    }

    struct Patch {
        std::array<double, 8> shift{}, capacity{};
        std::array<bool, 8> fitted{};
    };

    bool prepare(Grid const &grid, size_t p, Report &attempt, bool transfer, Patch &state) {
        auto const &box = grid.region(p).box;
        for (int d = 0; d < 3; ++d)
            require(box.span(d) == 2, "unexpected sheet patch width");
        double const slope = State::adiabaticIndex() - 1;
        // Positive shift is energy needed by a receiver. Negative shift
        // accumulates donor debits. Never draw from another receiver.
        auto &[shift, capacity, fitted] = state;

        for (int c = 0; c < 8; ++c) {
            Fluid u;
            auto const mean = extract(grid, p, c, u);
            auto v = magnetic(curl(grid, p, c));
            auto const old = margin(u, v, mean);
            require(old.minimum > 0 && mean.sanityCheck(), "invalid saved sheet cell");
            double const thermal = mean.getPressure() / slope;
            if (old.pressureRatio > Margin::sheetThreshold) {
                capacity[c] = thermal * std::clamp(old.pressureRatio - target, 0., target);
                continue;
            }
            ++cold;
            Fluid fixedVelocity = u;
            auto const energy = optimum(u, v, mean);
            if (energy.lower >= required) {
                ++fixed;
            } else {
                // At fixed mean velocity w, m' = rho*w, E' = E+w.(m'-m).
                // This frees |m-rho*w|^2/(2 rho) as heat without adding E.
                // It attains the tangent upper envelope for any fluid modes
                // with these means at the same magnetic nodes.
                for (int d = 0; d < 3; ++d) {
                    double const w = mean[d] / mean[3];
                    for (size_t m = 1; m < u[d].size(); ++m) {
                        double const z = w * u[3][m];
                        fixedVelocity[4][m] += w * (z - u[d][m]);
                        fixedVelocity[d][m] = z;
                    }
                }
                require(margin(fixedVelocity, v, mean).minimum > 0, "invalid velocity anchor");
                auto const anchor = optimum(fixedVelocity, v, mean);
                require(anchor.upper + 1.e-8 >= energy.lower, "invalid tangent bound");
                if (!receivers && momenta.empty())
                    std::fprintf(stderr, "Bound patch=%zu cell=%d frozen=%.17g frozen_upper=%.17g "
                        "anchor=%.17g upper=%.17g residual=%.17g\n", p, c, energy.lower,
                        energy.upper, anchor.lower, anchor.upper, anchor.residual);
                if (anchor.lower >= required) {
                    u = fixedVelocity;
                    momenta.push_back({p, c, {u[0], u[1], u[2]}});
                } else {
                    if (!(anchor.upper + 1.e-8 < required))
                        return false;
                    bound = std::max(bound, anchor.upper);
                    ++receivers;
                    if (!transfer)
                        return false;
                    // Keep the original momentum. Solve for the smallest
                    // shift reaching target relative to the NEW mean.
                    shift[c] = thermal * (target - energy.lower) / (1 - target);
                    require(shift[c] > 0 && shift[c] <= thermal / 7, "receiver energy cap");
                }
            }
            State revised = mean;
            revised[4] += shift[c];
            u[4][0] = revised[4];
            auto const next = margin(u, v, revised);
            require(next.minimum > Margin::threshold && next.pressureRatio >= required &&
                next.pressureRatio > old.pressureRatio, "invalid energy fit");
            edits.push_back({p, c, u[4]});
            fitted[c] = true;
            if (shift[c] == 0)
                capacity[c] = thermal * std::clamp(next.pressureRatio - target, 0., target);
            attempt.minBefore = std::min(attempt.minBefore, old.minimum);
            attempt.minAfter = std::min(attempt.minAfter, next.minimum);
        }
        return true;
    }

    bool patch(Grid const &grid, size_t p, Report &attempt, bool transfer) {
        Patch state;
        if (!prepare(grid, p, attempt, transfer, state))
            return false;
        auto &[shift, capacity, fitted] = state;
        auto const &box = grid.region(p).box;
        double const slope = State::adiabaticIndex() - 1;
        for (int c = 0; c < 8; ++c) {
            if (shift[c] <= 0)
                continue;
            double need = shift[c];
            for (int d = 0; d < 3 && need > 0; ++d) {
                int const neighbor = c ^ box.strides()[d];
                // A neighbor with too little headroom may itself have
                // a feasible energy fit. Only edit a contributing donor.
                if (capacity[neighbor] < need && !fitted[neighbor] && shift[neighbor] == 0) {
                    Fluid u;
                    auto const mean = extract(grid, p, neighbor, u);
                    auto v = magnetic(curl(grid, p, neighbor));
                    margin(u, v, mean);
                    auto const opt = optimum(u, v, mean);
                    double const available = mean.getPressure() / slope *
                        std::clamp(opt.lower - target, 0., target);
                    if (available > capacity[neighbor]) {
                        edits.push_back({p, neighbor, u[4]});
                        capacity[neighbor] = available;
                        fitted[neighbor] = true;
                    }
                }
                double const take = std::min(need, capacity[neighbor]);
                if (take > 0) {
                    ++pairs;
                    shift[neighbor] -= take;
                    capacity[neighbor] -= take;
                    need -= take;
                }
            }
            if (need > 0) {
                std::fprintf(stderr, "NoSlack patch=%zu cell=%d unmet=%.17g\n", p, c, need);
                return false;
            }
            volumeEnergy += shift[c] / (16. * 16 * 16);
            largest = std::max(largest, shift[c]);
        }
        double balance = 0;
        for (int c = 0; c < 8; ++c) {
            if (shift[c] == 0)
                continue;
            double const old = grid.state(p)[4][0][c];
            double const next = old + shift[c];
            balance += next - old;
            donors += shift[c] < 0;
            donorsWithoutFit += shift[c] < 0 && !fitted[c];
            means.push_back({p, c, next, shift[c] < 0});
        }
        require(std::abs(balance) < 2.e-15, "unbalanced patch transfer");
        residual = std::max(residual, std::abs(balance));
        return true;
    }

    bool finish(Grid const &) const {
        return true;
    }

    void check(Grid const &grid, std::array<double, 8> const &start,
        double div, double jump) const {
        auto const totals = grid.totals();
        for (size_t i = 0; i < totals.size(); ++i)
            require(std::abs(totals[i] - start[i]) < 2.e-12, "energy transfer drift");
        require(grid.maxMagneticDivergence() == div && grid.maxNormalJump() == jump,
            "pressure retry changed CT");
        sheet_retry::inspect(grid);
        for (auto const &e : means) {
            Fluid u;
            auto const mean = extract(grid, e.patch, e.cell, u);
            auto v = magnetic(curl(grid, e.patch, e.cell));
            auto const m = margin(u, v, mean);
            require(m.minimum > Margin::threshold && m.pressureRatio >= required,
                "pressure transfer guard");
            if (e.donor) {
                auto original = mean;
                original[4] = e.value;
                require(e.value - mean[4] <= target * original.getPressure() /
                    (State::adiabaticIndex() - 1) + 2.e-15, "donor energy cap");
            }
        }
    }
};

inline void control() {
    // A pressure polynomial lying in the modal space can be flattened
    // exactly. Its constant coefficient is also a dual upper bound.
    Pressures p{};
    for (int i = 0; i < 64; ++i)
        p[i] = .05 + .049 * basis(i, 1);
    auto const opt = optimize(p, 18.);
    require(std::abs(opt.upper - .05) < 1.e-10 && std::abs(opt.lower - .05) < 1.e-10,
        "analytic pressure LP control");
}

template <class Plan = Correction>
inline double retry(Grid &grid, Report &report, Report const &failed, bool transfer,
    auto const &step, auto const &rollback) {
    auto attempt = report;
    Plan proposal;
    for (size_t p = 0; p < grid.size(); ++p)
        if (grid.region(p).level == grid.maxLevel() &&
                !proposal.patch(grid, p, attempt, transfer)) {
            std::fprintf(stderr, "Declined transfer=%d receivers=%zu upper=%.17g gap=%.17g\n",
                int(transfer), proposal.receivers, proposal.bound, proposal.gap);
            return 0;
        }
    if (!proposal.cold || !proposal.finish(grid))
        return 0;
    if constexpr (requires { proposal.collect(attempt); }) {
        proposal.collect(attempt);
    } else {
        sheet_retry::Proposal coarse{proposal.edits, attempt};
        sheet_retry::inspect(grid, &coarse);
    }
    attempt.coarseRetries += attempt.coarseCells != report.coarseCells;
    attempt.bytes += failed.bytes;
    attempt.buffers += failed.buffers;
    attempt.remote += failed.remote;
    attempt.faces += failed.faces;
    attempt.mixed += failed.mixed;
    attempt.vetoBytes += failed.bytes;
    attempt.vetoBuffers += failed.buffers;
    auto const totals = grid.totals();
    double const div = grid.maxMagneticDivergence(), jump = grid.maxNormalJump();
    std::fprintf(stderr, "Balance cold=%zu fixed=%zu velocity=%zu receivers=%zu donors=%zu "
        "pairs=%zu moved=%.17g max=%.17g residual=%.17g upper=%.17g gap=%.17g "
        "pivots=%d retained=%zu\n", proposal.cold, proposal.fixed, proposal.momenta.size(),
        proposal.receivers, proposal.donors, proposal.pairs, proposal.volumeEnergy,
        proposal.largest, proposal.residual, proposal.bound, proposal.gap,
        proposal.pivots, proposal.bytes());
    // Exercise the real abort path before running the extra solver call.
    // Restoring the serial proposal is checked against its untouched peer.
    auto const apply = [&](auto const &advance) {
        if constexpr (requires { proposal.stage(); })
            proposal.stage();
        proposal.swap(grid);
        std::exception_ptr error;
        double dt = 0;
        try {
            proposal.check(grid, totals, div, jump);
            dt = advance();
        } catch (...) {
            error = std::current_exception();
            proposal.swap(grid);
        }
        if constexpr (requires { proposal.resolve(!error); })
            proposal.resolve(!error);
        if (error)
            std::rethrow_exception(error);
        return dt;
    };
    struct Abort {};
    bool aborted = false;
    try {
        apply([]() -> double { throw Abort{}; });
    } catch (Abort const &) {
        aborted = true;
    }
    require(aborted && totals == grid.totals(), "proposal abort changed totals");
    rollback();
    try {
        double const dt = apply(step);
        ++attempt.retries;
        attempt.changed += proposal.edits.size() + proposal.donorsWithoutFit;
        attempt.peakEditBytes = std::max(attempt.peakEditBytes, proposal.bytes());
        report = attempt;
        return dt;
    } catch (std::runtime_error const &e) {
        if (e.what() != veto)
            throw;
    }
    return 0;
}

}    // namespace sheet_pressure
