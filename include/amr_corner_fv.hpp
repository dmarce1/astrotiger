// Synchronized 2D planar FV on nonoverlapping leaves of the Cartesian quadrant.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

#include "amr_corner_mesh.hpp"
#include "literature_hydro_fv.hpp"
#include "problems.hpp"

namespace problems {
void runAmrCorner(Run const& run);
}

namespace amr::corner {

using Uniform = problems::literature_hydro::Grid<State>;

// One scratch record per owned patch perimeter cell and side. Physical
// edges have no exterior neighbor. At a refinement jump, width is the
// neighboring cell width and shift aligns a coarse mean to a fine line.
class Stepper {
    struct Edge {
        State outside, flux;
        double width = 0;
        double shift = 0;
    };
    struct Patch {
        int p, nx, ny;
        double h;
        int budget = -1;
        std::array<std::vector<Edge>, 4> edges{};

        int stride(int axis) const { return axis ? 1 : ny; }
        int length(int axis) const { return axis ? ny : nx; }
        int line(int i, int axis) const { return axis ? i / ny : i % ny; }
        int along(int i, int axis) const { return axis ? i % ny : i / ny; }
        Edge& edge(int i, int axis, int sign) {
            return edges[2 * axis + (sign > 0)][line(i, axis)];
        }
    };

    Mesh& mesh;
    int const order;
    Field stage, next;
    FieldShocks<2> shocks;
    std::vector<int> slot;
    std::vector<Patch> owned;
    std::vector<Budget> budgets;
    int const ratio = refinementRatio();

    // The half index increases in the positive tangential direction on
    // either side of the interface. Units are half a coarse cell.
    double offset(int half) const {
        return (2 * half + 1 - ratio) / double(ratio);
    }

    void gather(Field &field, bool energyOnly, bool slopes = true) {
        if (distributed::sites() > 1) {
            mesh.part.halos<distributed::HaloStencil::interfaces>(0, mesh.layout,
                energyOnly ? 1 : State::fieldCount(), 0, [&](Cell c, bool, auto const& transfer) {
                    auto& u = field[c.patch][c.index];
                    if (energyOnly) {
                        transfer(u[3]);
                    } else {
                        for (double& v : u) {
                            transfer(v);
                        }
                    }
                });
        }
        if (!slopes) return;
        // Average the strip of touching fine cells in conserved variables.
        // Entropy synchronization needs the maximum energy of that strip.
        auto const accumulate = [&](Cell c, Cell donor, int axis, int sign, int half) {
            if (slot[c.patch] < 0) {
                return;
            }
            auto& patch = owned[slot[c.patch]];
            auto& edge = patch.edge(c.index, axis, sign);
            auto const& u = field[donor.patch][donor.index];
            if (edge.width < patch.h) {
                if (energyOnly) {
                    edge.outside[3] = half ? std::max(edge.outside[3], u[3]) : u[3];
                } else {
                    edge.outside = half ? edge.outside + u : u;
                    if (half == ratio - 1) {
                        edge.outside = (1. / ratio) * edge.outside;
                    }
                }
            } else if (energyOnly) {
                edge.outside[3] = u[3];
            } else {
                edge.outside = u;
            }
        };
        for (auto const& [l, r, axis, half] : mesh.plan.interfaces) {
            accumulate(l, r, axis, 1, half);
            accumulate(r, l, axis, -1, half);
        }
    }

    // Componentwise MC half-slope on the current line. For a fine cell
    // beside a coarse one the line through the centers is oblique. Align
    // the coarse primitive to this line's tangential coordinate with the
    // fine-side transverse slope. The preliminary slope uses raw neighbors
    // to keep the stencil at one face layer, even at a refinement corner.
    template <bool align = true>
    State slope(Patch& patch, std::vector<State> const& u, int i, int axis, State const& q) const {
        int const k = patch.along(i, axis);
        int const stride = patch.stride(axis);
        auto const* lo = k == 0 ? &patch.edge(i, axis, -1) : nullptr;
        auto const* hi = k + 1 == patch.length(axis) ? &patch.edge(i, axis, 1) : nullptr;
        double const hl = lo ? lo->width : patch.h, hr = hi ? hi->width : patch.h;
        if (!hl || !hr) {
            return {};
        }
        State l = Uniform::primitives(lo ? lo->outside : u[i - stride]);
        State r = Uniform::primitives(hi ? hi->outside : u[i + stride]);
        if constexpr (align) {
            if (hl > patch.h || hr > patch.h) {
                auto const transverse = slope<false>(patch, u, i, 1 - axis, q);
                auto const alignMean = [&](State& neighbor, double shift) {
                    State const aligned = neighbor + shift * transverse;
                    if (aligned.sanityCheck()) {
                        neighbor = aligned;
                    }
                };
                if (hl > patch.h) {
                    alignMean(l, lo->shift);
                }
                if (hr > patch.h) {
                    alignMean(r, hi->shift);
                }
            }
        }
        // Zeng, arXiv:1301.0967, Table 4.1 (enhanced MC).
        double const centered = hl == patch.h && hr == patch.h ?
            0.25 : patch.h / (hl + 2 * patch.h + hr);
        return Uniform::halfSlope(l, q, r, 0, centered);
    }

    Uniform::Faces faces(Patch& patch, std::vector<State> const& u, int i,
        int axis, bool linear) const {
        if (!linear || (patch.along(i, axis) == 0 && !patch.edge(i, axis, -1).width) ||
            (patch.along(i, axis) + 1 == patch.length(axis) && !patch.edge(i, axis, 1).width)) {
            return {u[i], u[i]};
        }
        auto const q = Uniform::primitives(u[i]);
        auto const half = slope(patch, u, i, axis, q);
        return {Uniform::conserved(q - half), Uniform::conserved(q + half)};
    }

    State trace(Field const& field, Cell c, int axis, int sign, int half, bool linear) {
        auto& patch = owned[slot[c.patch]];
        auto const& u = field[c.patch];
        // A one-cell boundary strip has an interface opposite its physical
        // face. Preserve the raw endpoint there as in Uniform, since the
        // entropy switch makes a round trip through pressure irreversible.
        if (!linear || (patch.length(axis) == 1 && !patch.edge(c.index, axis, -sign).width)) {
            return u[c.index];
        }
        auto const q = Uniform::primitives(u[c.index]);
        auto const normal = slope(patch, u, c.index, axis, q);
        State face = sign < 0 ? q - normal : q + normal;
        if (half >= 0 && patch.edge(c.index, axis, sign).width < patch.h) {
            // Evaluate at the subface centroid, not the full coarse face
            // center (Springel 2010, arXiv:0901.4107, spatial term of Eq. 36).
            auto const tangent = slope(patch, u, c.index, 1 - axis, q);
            double theta = 1;
            for (int f : {2, 3, 4}) {
                // Both extreme subfaces must keep rho, pressure and tau
                // positive. Reduce only the tangential variation.
                double const range = offset(ratio - 1) * std::abs(tangent[f]);
                if (range >= face[f] && range > 0) {
                    theta = std::min(theta, 0.99 * face[f] / range);
                }
            }
            face = face + (theta * offset(half)) * tangent;
        }
        return Uniform::conserved(face);
    }

    void sweep(Field const& from, Field& to, int axis, double t, double dt, bool linear) {
        // One common +axis HLLC flux per subface. Aggregate subfaces in
        // plan order before updating a coarse cell (Berger & Colella 1989).
        interfaceFlux(mesh, axis,
            [&](Cell c, int sign, int half) {
                return linear ? trace(from, c, axis, sign, half, true) : from[c.patch][c.index];
            },
            [&](Cell c, int sign, int half, State const& flux, double weight) {
                auto& edge = owned[slot[c.patch]].edge(c.index, axis, sign);
                if (weight == 1) {
                    edge.flux = flux;
                } else {
                    edge.flux = half ? edge.flux + weight * flux : weight * flux;
                }
            }, shocks, !linear);
        for (auto& patch : owned) {
            int const p = patch.p;
            double const delta = dt / patch.h;
            auto const& u = from[p];
            int const stride = patch.stride(axis);
            int const n = patch.length(axis);
            for (int line = 0; line < patch.length(1 - axis); ++line) {
                int const start = patch.stride(1 - axis) * line;
                auto const outer = [&](int sign) {
                    int const i = sign < 0 ? start : start + (n - 1) * stride;
                    auto const& edge = patch.edge(i, axis, sign);
                    if (edge.width) {
                        return edge.flux;
                    }
                    auto const flux = boundary(mesh, {p, i}, u[i], axis, sign, t);
                    auto& b = budgets[patch.budget];
                    auto& sum = sign < 0 ? b.wall : b.inlet;
                    double const weight = (order == 2 ? 0.5 : 1.) * delta * (patch.h * patch.h);
                    for (size_t f = 0; f < sum.size(); ++f) {
                        sum[f] += weight * flux[f];
                    }
                    return flux;
                };
                State left = outer(-1);
                auto face = faces(patch, u, start, axis, linear);
                for (int k = 0, i = start; k < n; ++k, i += stride) {
                    State right;
                    if (k + 1 < n) {
                        auto const other = faces(patch, u, i + stride, axis, linear);
                        right = solveFVRiemannProblem(face.hi, other.lo, axis,
                            shocks.face({p, i}, {p, i + stride}, axis));
                        face = other;
                    } else {
                        right = outer(1);
                    }
                    auto& out = to[p][i];
                    for (int f = 0; f < State::fieldCount(); ++f) {
                        out[f] = std::fma(delta, left[f] - right[f], axis ? out[f] : u[i][f]);
                    }
                    left = right;
                }
            }
        }
    }

    bool advanceStage(Field& from, Field& to, double time, double dt, bool linear,
        bool finish, History& budget) {
        // FV1 and retries reuse the means halo directly for shared fluxes.
        gather(from, false, linear);
        shocks.detect(mesh, from);
        sweep(from, to, 0, time, dt, linear);
        sweep(from, to, 1, time, dt, linear);
        if (finish) {
            for (auto const& patch : owned) {
                auto& dest = to[patch.p];
                for (size_t i = 0; i < dest.size(); ++i) {
                    dest[i] = 0.5 * (dest[i] + mesh.cells[patch.p][i]);
                }
            }
        }
        gather(to, true);
        bool invalid = false;
        for (auto& patch : owned) {
            auto& cells = to[patch.p];
            for (int i = 0; i < int(cells.size()); ++i) {
                auto& u = cells[i];
                if (!u.sanityCheck()) {
                    invalid = true;
                    continue;
                }
                double energy = 0;
                for (int axis : {0, 1}) {
                    int const k = patch.along(i, axis);
                    for (int sign : {-1, 1}) {
                        int const j = k + sign;
                        if (j >= 0 && j < patch.length(axis)) {
                            energy = std::max(energy, cells[i + sign * patch.stride(axis)].getEnergy());
                        } else {
                            auto const& edge = patch.edge(i, axis, sign);
                            energy = std::max(energy, edge.width ? edge.outside[3] : u.getEnergy());
                        }
                    }
                }
                u.setTau(u.synchronizedTau(energy));
                double const heat = u.energyResidual(1 / u.getDensity());
                invalid |= !std::isfinite(heat) || !std::isfinite(u.getTau());
                budget.tauUses += u.useTau(heat);
            }
            budget.samples += cells.size();
        }
        return distributed::maximum({0, 0, 0, double(invalid)})[3] == 0;
    }

public:
    Stepper(Mesh& m, int requested)
      : mesh(m), order(requested), stage(order == 2 ? m.field() : Field{}),
        next(m.field()), slot(m.layout.size(), -1) {
        if (order != 1 && order != 2) {
            throw std::invalid_argument("Corner Noh FV requires order 1 or 2");
        }
        for (int p = 0; p < int(mesh.layout.size()); ++p) {
            if (!mesh.part.owns(p)) {
                continue;
            }
            auto const& [level, box] = mesh.layout[p];
            auto const& domain = mesh.domains[level];
            slot[p] = int(owned.size());
            auto& patch = owned.emplace_back(Patch{p, int(box.span(0)), int(box.span(1)), domain.dx});
            for (int axis : {0, 1}) {
                for (int side : {0, 1}) {
                    patch.edges[2 * axis + side].resize(patch.length(1 - axis));
                }
            }
            if (!box.lowerBound(0) || !box.lowerBound(1) ||
                box.upperBound(0) == domain.nx || box.upperBound(1) == domain.ny) {
                patch.budget = int(budgets.size());
                budgets.push_back({p});
            }
        }
        auto const link = [&](Cell c, Cell donor, int axis, int sign, int half) {
            if (slot[c.patch] >= 0) {
                auto& patch = owned[slot[c.patch]];
                auto& edge = patch.edge(c.index, axis, sign);
                edge.width = mesh.domains[mesh.layout[donor.patch].level].dx;
                if (edge.width > patch.h) {
                    edge.shift = ratio * offset(half);
                }
            }
        };
        for (auto const& [l, r, axis, half] : mesh.plan.interfaces) {
            link(l, r, axis, 1, half);
            link(r, l, axis, -1, half);
        }
    }

    double advance(History& history, double remaining) {
        double rate = 0;
        for (auto const& patch : owned) {
            double speed = 0;
            for (auto const& u : mesh.cells[patch.p]) {
                double const inv = 1 / u.getDensity();
                double const sound = std::sqrt(State::kGamma * inv * u.getPressure(inv));
                double const x = std::abs(u[0]) * inv + sound;
                speed = std::max(speed, x + std::abs(u[1]) * inv + sound);
            }
            rate = std::max(rate, speed * refinementPower(mesh.layout[patch.p].level));
        }
        rate = distributed::maximum({rate, 0, 0, 0})[0];
        double dt = std::min(remaining, 0.4 * mesh.domains[0].dx / rate);
        double const t = history.time;
        bool const rk = order == 2;
        for (int trial = 0; trial < 20 && t + dt > t; ++trial, dt *= 0.5) {
            for (auto& budget : budgets) {
                budget.wall = {};
                budget.inlet = {};
            }
            History local;
            bool const linear = rk && trial < 2;
            if (!advanceStage(mesh.cells, rk ? stage : next, t, dt, linear, false, local) ||
                (rk && !advanceStage(stage, next, t + dt, dt, linear, true, local))) {
                ++history.retries;
                continue;
            }
            local.updates = local.samples / order;
            mergeStep(mesh, history, local, budgets);
            mesh.cells.swap(next);
            ++history.cycle;
            history.time += dt;
            return dt;
        }
        throw std::runtime_error("Corner Noh could not advance with positive cell means");
    }
};

}    // namespace amr::corner
