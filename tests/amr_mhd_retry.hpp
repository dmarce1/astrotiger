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
#include "amr_transfer.hpp"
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
    size_t peakEditBytes = 0, coarseRetries = 0, coarseCells = 0;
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
inline auto curl(Grid const &grid, size_t p, int c) {
    double const h = 1. / (grid.baseWidth() * amr::refinementPower(grid.region(p).level));
    return amr::PotentialBasis<3, 3>::curl(grid.potential(p)[c], grid.background(), h);
}

inline Nodes magnetic(amr::PotentialBasis<3, 3>::Magnetic const &b) {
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
    double density = 0, pressure = 0, anchor = 0;
    int node = -1;
};

inline Margin sampleMargin(Nodes const &v, State const &mean, int begin = 0, int end = 64) {
    double const pressure = mean.getPressure();
    Margin result;
    for (int q = begin; q < end; ++q) {
        State trial{}, anchor = mean;
        for (int f = 0; f < 8; ++f)
            trial[f] = v[f][q];
        for (int f = 5; f < 8; ++f)
            anchor[f] = trial[f];
        if (!anchor.sanityCheck() || anchor.getPressure() < Margin::threshold * pressure)
            result.weakAnchor = true;
        double const gas = trial.getPressure();
        if (!trial.sanityCheck() || !(gas > 0) || !std::isfinite(gas))
            return {-1};
        double const ratio = gas / pressure;
        result.minimum = std::min({result.minimum, trial[3] / mean[3], ratio});
        if (result.node < 0 || gas < result.pressure) {
            result.node = q;
            result.density = trial[3];
            result.pressure = gas;
            result.anchor = anchor.getPressure();
        }
        result.pressureRatio = std::min(result.pressureRatio, ratio);
    }
    return result;
}

inline Margin margin(Fluid const &u, Nodes &v, State const &mean) {
    for (int f = 0; f < 5; ++f)
        v[f] = dgSynthesize<double, 3, 3, lobatto>(u[f]);
    return sampleMargin(v, mean);
}

// Four binary subfaces on a coarse x face. The solver uses prolongation
// of the total-degree fluid trace, and mapped Lobatto points for the curl.
struct Subfaces {
    int side;
    Nodes values{};

    void fluid(int f, Modes const &modes) {
        auto const trace = dgTrace<double, 3, 3>(dg::toFace(0, side), modes);
        for (int half = 0; half < 4; ++half) {
            auto const child = amr::prolong<2, 3>(trace, half);
            auto const v = dgSynthesize<double, 2, 3, lobatto>(child);
            std::copy(v.begin(), v.end(), values[f].begin() + 16 * half);
        }
    }

    void field(amr::PotentialBasis<3, 3>::Magnetic const &b) {
        using Mat = dg_detail::QuadratureMatrices<4, 4, lobatto>;
        static constexpr auto child = [] {
            std::array<dg_detail::Matrix<4>, 2> matrix{};
            for (int h = 0; h < 2; ++h)
                for (int i = 0; i < 4; ++i)
                    for (int k = 0; k < 4; ++k)
                        matrix[h][i][k] =
                            dg_detail::legendre(k, (Mat::Points::nodes[i] + 2 * h - 1) / 2);
            return matrix;
        }();
        for (int d = 0; d < 3; ++d) {
            auto const trace = dgTrace<double, 3, 4, Degree::tensor>(dg::toFace(0, side), b[d]);
            for (int half = 0; half < 4; ++half) {
                auto *x = values[5 + d].data() + 16 * half;
                if (half & 1)
                    dg_detail::sweep<child[1]>(1, 4, trace.data(), x);
                else
                    dg_detail::sweep<child[0]>(1, 4, trace.data(), x);
                if (half & 2)
                    dg_detail::sweep<child[1]>(4, 1, x, x);
                else
                    dg_detail::sweep<child[0]>(4, 1, x, x);
            }
        }
    }
};

// At fixed rho, momentum and B, pressure is affine in the total energy.
// Project the nonconstant coefficients onto the most violated nodal
// half-space. Each projection is orthogonal in coefficient space.
inline bool project(Modes &energy, Nodes &v, State const &mean, Subfaces *face = nullptr) {
    double const goal = mean.getPressure() * .125;
    for (int it = 0; it < 32; ++it) {
        v[4] = dgSynthesize<double, 3, 3, lobatto>(energy);
        double minimum = goal;
        int index = -1;
        if (face)
            face->fluid(4, energy);
        for (int q = 0; q < (face ? 128 : 64); ++q) {
            auto const &samples = q < 64 ? v : face->values;
            State u{};
            for (int f = 0; f < 8; ++f)
                u[f] = samples[f][q % 64];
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
            if (index < 64) {
                auto const powers = dg_detail::gradedPowers<3, 3>[m];
                direction[m] = basis[index / 16][powers[0]] * basis[index / 4 % 4][powers[1]] *
                    basis[index % 4][powers[2]];
            } else {
                // Use exactly the same mapped trace as the pressure test.
                Modes unit{};
                unit[m] = 1;
                auto const trace = dgTrace<double, 3, 3>(dg::toFace(0, face->side), unit);
                auto const child = amr::prolong<2, 3>(trace, (index - 64) / 16);
                direction[m] = dgSynthesize<double, 2, 3, lobatto>(child)[index % 16];
            }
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
            // Fine-only controls stop here. The mixed experiment checks
            // coarse states and their additional subface nodes separately.
            if (grid.region(p).level != grid.maxLevel())
                continue;
            Fluid u;
            for (size_t f = 0; f < u.size(); ++f)
                for (size_t m = 0; m < u[f].size(); ++m)
                    u[f][m] = state[f][m][c];
            auto values = magnetic(curl(grid, p, c));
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

inline double applyEdits(Grid &grid, Report &report, Report attempt, std::vector<Edit> &edits,
    auto const &step) {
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
    return applyEdits(grid, report, attempt, edits, step);
}

}    // namespace volume_retry
