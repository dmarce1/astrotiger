// Test-only recovery of a rolled-back 3D CT state. See benchmark/amr_mhd_retry.md.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <exception>
#include <stdexcept>
#include <string_view>
#include <utility>
#include <vector>

#include "amr_mhd.hpp"
#include "dg/dg_transforms.hpp"

namespace volume_retry {

using Grid = amr::MHD<3, 3>;
using State = Grid::State;
using Modes = std::array<double, kModeSize<3, 3>>;
using Fluid = std::array<Modes, 5>;
using Nodes = std::array<std::array<double, 64>, 8>;
constexpr auto lobatto = Quadrature::gaussLobatto;
constexpr std::string_view veto = "No admissible patch MHD timestep";

enum class Trigger { weakAnchor, sheetPressure };

struct Report {
    size_t retries = 0, changed = 0, vetoBytes = 0, vetoBuffers = 0;
    size_t bytes = 0, buffers = 0, remote = 0, faces = 0, mixed = 0;
    size_t peakEditBytes = 0;
    double minBefore = 1, minAfter = 1;

    void record(amr::distributed::MagneticTraffic const &t) {
        bytes += t.bytes;
        buffers += t.buffers;
        remote += t.cells;
        faces += t.faces;
        mixed += t.crossMixedEdges;
    }
};

struct Edit {
    size_t patch;
    int cell;
    Modes energy;

    // Apply and restore by swapping, without a second mesh snapshot.
    void exchange(Grid &grid) {
        auto &state = grid.state(patch);
        for (size_t m = 1; m < energy.size(); ++m)
            std::swap(state[4][m][cell], energy[m]);
    }
};

// Use the same 4^3 Lobatto values as the flux calculation, including
// the full tensor-product curl. The projected total-degree B lacks the
// highest normal and mixed modes.
inline Nodes magnetic(Grid const &grid, size_t p, int c) {
    double const h = 1. / (grid.baseWidth() * amr::refinementPower(grid.region(p).level));
    auto const b = amr::PotentialBasis<3, 3>::curl(grid.potential(p)[c], grid.background(), h);
    using Mat = dg_detail::QuadratureMatrices<4, 4, lobatto>;
    Nodes v{};
    for (int d = 0; d < 3; ++d) {
        v[d + 5] = b[d];
        auto *x = v[d + 5].data();
        for (int lines = 1; lines <= 16; lines *= 4)
            dg_detail::sweep<Mat::synthesis>(lines, 16 / lines, x, x);
    }
    return v;
}

struct Margin {
    // Diagnostic trigger relative to the local mean. Never clip a state.
    static constexpr double threshold = 1.e-4;
    static constexpr double sheetThreshold = 1. / 64;
    double minimum = 1;
    double pressureRatio = 1;
    bool weakAnchor = false;
};

inline Margin margin(Fluid const &u, Nodes &v, State const &mean) {
    for (int f = 0; f < 5; ++f)
        v[f] = dgSynthesize<double, 3, 3, lobatto>(u[f]);
    double const pressure = mean.getPressure();
    Margin result;
    for (int q = 0; q < 64; ++q) {
        State trial{}, anchor = mean;
        for (int f = 0; f < 8; ++f)
            trial[f] = v[f][q];
        for (int f = 5; f < 8; ++f)
            anchor[f] = trial[f];
        if (!anchor.sanityCheck() || anchor.getPressure() < Margin::threshold * pressure)
            result.weakAnchor = true;
        if (!trial.sanityCheck() || !(trial.getPressure() > 0) || !std::isfinite(trial.getPressure()))
            return {-1};
        double const ratio = trial.getPressure() / pressure;
        result.minimum = std::min({result.minimum, trial[3] / mean[3], ratio});
        result.pressureRatio = std::min(result.pressureRatio, ratio);
    }
    return result;
}

// At fixed rho, momentum and B, pressure is affine in the total energy.
// Project the nonconstant coefficients onto the most violated nodal
// half-space. Each projection is orthogonal in coefficient space.
inline bool project(Modes &energy, Nodes &v, State const &mean) {
    double const goal = mean.getPressure() * .125;
    for (int it = 0; it < 32; ++it) {
        v[4] = dgSynthesize<double, 3, 3, lobatto>(energy);
        double minimum = goal;
        int index = -1;
        for (int q = 0; q < 64; ++q) {
            State u{};
            for (int f = 0; f < 8; ++f)
                u[f] = v[f][q];
            double const pressure = u.getPressure();
            if (!std::isfinite(pressure))
                return false;
            if (pressure < minimum) {
                minimum = pressure;
                index = q;
            }
        }
        if (index < 0 || minimum >= .99 * goal)
            return true;
        // Evaluate the nine nonconstant Legendre products at this node.
        // Column zero is absent so the correction integrates to zero.
        using Mat = dg_detail::QuadratureMatrices<4, 4, lobatto>;
        auto const &basis = dg_detail::coefficients<double, Mat::synthesis>;
        Modes direction{};
        double norm = 0;
        for (size_t m = 1; m < direction.size(); ++m) {
            auto const powers = dg_detail::gradedPowers<3, 3>[m];
            direction[m] = basis[index / 16][powers[0]] * basis[index / 4 % 4][powers[1]] *
                basis[index % 4][powers[2]];
            norm += direction[m] * direction[m];
        }
        if (!(norm > 0))
            return false;
        double const scale = (goal - minimum) / ((State::adiabaticIndex() - 1) * norm);
        for (size_t m = 1; m < direction.size(); ++m)
            energy[m] += scale * direction[m];
    }
    return false;
}

inline std::vector<Edit> propose(Grid const &grid, Report &report, Trigger trigger) {
    std::vector<Edit> edits;
    if (!grid.useCT())
        return edits;
    for (size_t p = 0; p < grid.size(); ++p) {
        auto const &state = grid.state(p);
        for (int c = 0; c < grid.region(p).box.volume(); ++c) {
            State mean;
            for (int f = 0; f < 9; ++f)
                mean[f] = state[f][0][c];
            if (!mean.sanityCheck() || !(mean.getPressure() > 0) || !std::isfinite(mean.getPressure()))
                return {};
            // Coarse states can also be sampled on subfaces. Leave them
            // entirely alone, including when an adjacent leaf is finer.
            if (grid.region(p).level != grid.maxLevel())
                continue;
            Fluid u;
            for (size_t f = 0; f < u.size(); ++f)
                for (size_t m = 0; m < u[f].size(); ++m)
                    u[f][m] = state[f][m][c];
            auto values = magnetic(grid, p, c);
            auto const old = margin(u, values, mean);
            if (!(old.minimum > 0))
                return {};

            // With a cold sheet the anchor can still look safe at rollback
            // while the actual pressure is about to vanish. Only the private
            // sheet control selects on the nodal pressure ratio alone.
            if (trigger == Trigger::sheetPressure) {
                if (old.pressureRatio > Margin::sheetThreshold)
                    continue;
            } else if (!old.weakAnchor || old.minimum > Margin::threshold) {
                continue;
            }
            if (!project(u[4], values, mean))
                continue;
            auto const next = margin(u, values, mean);
            if (!(next.minimum > Margin::threshold) ||
                (trigger == Trigger::sheetPressure && !(next.pressureRatio > old.pressureRatio)))
                continue;
            edits.push_back({p, c, u[4]});
            report.minBefore = std::min(report.minBefore, old.minimum);
            report.minAfter = std::min(report.minAfter, next.minimum);
        }
    }
    return edits;
}

inline double advance(Grid &grid, Report &report, auto const &step,
    Trigger trigger = Trigger::weakAnchor) {
    std::exception_ptr rejection;
    try {
        return step();
    } catch (std::runtime_error const &failure) {
        if (failure.what() != veto)
            throw;
        rejection = std::current_exception();
    }
    // The solver has already restored the last synchronized state.
    Report attempt = report;
    auto const failed = grid.lastTraffic();
    attempt.record(failed);
    attempt.vetoBytes += failed.bytes;
    attempt.vetoBuffers += failed.buffers;
    auto edits = propose(grid, attempt, trigger);
    if (edits.empty())
        std::rethrow_exception(rejection);
    for (auto &edit : edits)
        edit.exchange(grid);
    try {
        double const dt = step();
        ++attempt.retries;
        attempt.changed += edits.size();
        attempt.peakEditBytes = std::max(attempt.peakEditBytes, edits.capacity() * sizeof(Edit));
        report = attempt;
        return dt;
    } catch (...) {
        for (auto &edit : edits)
            edit.exchange(grid);
        throw;
    }
}

}    // namespace volume_retry
