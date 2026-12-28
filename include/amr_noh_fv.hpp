// Synchronized finite volumes on the active 1D leaves. Keep the uniform
// reference's two momenta (its HLLC shock control depends on State::dimCount).
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

#include "amr_noh_mesh.hpp"
#include "literature_hydro_fv.hpp"
#include "problems.hpp"

namespace problems {
void runAmrNoh(Run const& run);
void runAmrLeBlanc(Run const& run);
void runAmrTube(Run const& run);
void runAmrAcoustic(Run const& run);
}

namespace amr::noh {

namespace reference = problems::literature_hydro;
using Uniform = reference::Grid<State>;

template <class Gas>
void exchangeMeans(LineMesh<Gas>& mesh, typename LineMesh<Gas>::Field& field, bool energyOnly = false) {
    if (distributed::sites() == 1) {
        return;
    }
    mesh.part.template halos<distributed::HaloStencil::interfaces>(0, mesh.layout,
        energyOnly ? 1 : Gas::fieldCount(), 0, [&](Cell c, bool, auto const& transfer) {
            auto& u = field[c.patch][c.index];
            if (energyOnly) {
                transfer(u[Gas::fieldCount() - 2]);
            } else {
                for (double& v : u) {
                    transfer(v);
                }
            }
        });
}

// Rebuild after each regrid. No stage arrays for covered cells or remote
// interiors. One flux per interface suffices even across a refinement jump
// since all leaves advance together and the 1D face has unit area.
template <class Gas>
class LineStepper {
    using State = Gas;
    using Mesh = LineMesh<Gas>;
    using Field = typename Mesh::Field;
    using Uniform = reference::Grid<Gas>;
    struct Patch {
        int index;
        double dx;
        Cell left{-1, 0}, right{-1, 0};
        State lo{}, hi{};
    };
    Mesh& mesh;
    int const order;
    reference::Domain const domain;
    Field stage, next;
    std::vector<int> slot;
    std::vector<Patch> owned;

    static State const& at(Field const& field, Cell c) {
        return field[c.patch][c.index];
    }

    double width(int p) const {
        return mesh.dx(mesh.layout[p].level);
    }

    // Zeng, arXiv:1301.0967, Table 4.1. The nonuniform MC half-slope
    // minmods the two jumps with dx*(a+b)/(dx_left+2*dx+dx_right).
    // On equal cells retain the reference's exact 1/4 factor.
    double centered(Patch const& patch, int i, int last) const {
        double const h = patch.dx;
        double const l = i ? h : width(patch.left.patch);
        double const r = i == last ? width(patch.right.patch) : h;
        return l == h && r == h ? 0.25 : h / (l + 2 * h + r);
    }

    // Store the flux to the right of each interior cell in the output
    // scratch space. Only the two outer traces survive the patch sweep.
    void interior(Patch& patch, Field const& from, Field& to, bool linear) const {
        int const p = patch.index;
        auto const& u = from[p];
        int const last = int(u.size()) - 1;
        State prev, q;
        if (linear) {
            q = Uniform::primitives(u.front());
            if (patch.left.patch >= 0) {
                prev = Uniform::primitives(at(from, patch.left));
            }
        }
        for (int i = 0; i <= last; ++i) {
            typename Uniform::Faces face{u[i], u[i]};
            if (linear) {
                State after;
                if (i < last) {
                    after = Uniform::primitives(u[i + 1]);
                } else if (patch.right.patch >= 0) {
                    after = Uniform::primitives(at(from, patch.right));
                }
                // Only true domain endpoints are piecewise constant.
                if ((i || patch.left.patch >= 0) && (i < last || patch.right.patch >= 0)) {
                    face = Uniform::reconstruct(prev, q, after, 0, centered(patch, i, last));
                }
                prev = q;
                q = after;
            }
            if (i) {
                to[p][i - 1] = solveRiemannProblem(patch.hi, face.lo, 0);
            } else {
                patch.lo = face.lo;
            }
            patch.hi = face.hi;
        }
    }

    void interfaces() {
        // Both owners use identical +x argument order, as in AMR hydro.
        // Pack one trace per crossing in the shared plan order. No indices,
        // diagonal donors, or returned flux packets.
        size_t const sites = distributed::sites();
        std::vector<std::vector<double>> packet(sites > 1 ? sites : 0);
        for (auto const& [l, r, axis, half] : mesh.plan.interfaces) {
            int const a = slot[l.patch], b = slot[r.patch];
            if (a >= 0 && b >= 0) {
                auto& left = owned[a].hi;
                auto& right = owned[b].lo;
                left = right = solveRiemannProblem(left, right, 0);
            } else {
                auto const& trace = a >= 0 ? owned[a].hi : owned[b].lo;
                auto& out = packet[mesh.part.owner(a >= 0 ? r.patch : l.patch)];
                out.insert(out.end(), trace.begin(), trace.end());
            }
        }
        if (sites == 1) {
            return;
        }
        for (auto const& out : packet) {
            mesh.part.bytes += out.size() * sizeof(double);
            mesh.part.packets += !out.empty();
        }
        auto const remote = distributed::exchange(std::move(packet));
        std::vector<size_t> pos(sites);
        for (auto const& [l, r, axis, half] : mesh.plan.interfaces) {
            int const a = slot[l.patch], b = slot[r.patch];
            if (a >= 0 && b >= 0) {
                continue;
            }
            auto const peer = mesh.part.owner(a >= 0 ? r.patch : l.patch);
            State other;
            for (auto& value : other) {
                value = remote[peer].at(pos[peer]++);
            }
            auto& trace = a >= 0 ? owned[a].hi : owned[b].lo;
            trace = a >= 0 ? solveRiemannProblem(trace, other, 0) : solveRiemannProblem(other, trace, 0);
        }
    }

    bool advanceStage(Field& from, Field& to, double t, double dt, bool linear,
        bool finish, History& budget) {
        if (linear) {
            exchangeMeans(mesh, from);
        }
        for (auto& patch : owned) {
            interior(patch, from, to, linear);
        }
        interfaces();
        for (auto& patch : owned) {
            int const p = patch.index;
            double const delta = dt / patch.dx;
            // Use the same wall, imposed flux or outflow as the stock FV grid.
            mesh.plan.forEachPhysicalFace(mesh.layout, p, [&](Cell c, int axis, int side) {
                auto& flux = side < 0 ? patch.lo : patch.hi;
                flux = reference::boundaryFlux(domain, from[p][c.index], axis, side, 0, t);
                auto& integral = side < 0 ? budget.wall : budget.inlet;
                double const weight = (order == 2 ? 0.5 : 1.) * delta * patch.dx;
                for (size_t f = 0; f < integral.size(); ++f) {
                    integral[f] += weight * flux[f];
                }
            });
            State left = patch.lo;
            to[p].back() = patch.hi;
            for (size_t i = 0; i < to[p].size(); ++i) {
                auto& u = to[p][i];
                State const right = u;
                for (int f = 0; f < State::fieldCount(); ++f) {
                    u[f] = std::fma(delta, left[f] - right[f], from[p][i][f]);
                }
                if (finish) {
                    u = 0.5 * (u + mesh.cells[p][i]);
                }
                left = right;
            }
        }
        // Even a rejected stage participates in the energy exchange and
        // common vote. Never advance just one owner to the next RK stage.
        exchangeMeans(mesh, to, true);
        bool invalid = false;
        for (auto const& patch : owned) {
            auto& cells = to[patch.index];
            for (size_t i = 0; i < cells.size(); ++i) {
                auto& u = cells[i];
                if (!(u.getDensity() > 0 && u.getEnergy() > 0 && u.getTau() > 0)) {
                    invalid = true;
                    continue;
                }
                auto const& left = i ? cells[i - 1] : patch.left.patch < 0 ? u : at(to, patch.left);
                auto const& right = i + 1 < cells.size() ? cells[i + 1] :
                    patch.right.patch < 0 ? u : at(to, patch.right);
                u.setTau(u.synchronizedTau(std::max(left.getEnergy(), right.getEnergy())));
                double const heat = u.energyResidual(1 / u.getDensity());
                invalid |= !std::isfinite(heat) || !std::isfinite(u.getTau());
                budget.tauUses += u.useTau(heat);
            }
            budget.samples += cells.size();
        }
        return distributed::maximum({0, 0, 0, double(invalid)})[3] == 0;
    }

public:
    LineStepper(Mesh& m, int requestedOrder)
      : mesh(m), order(requestedOrder), domain(name(m.problem), m.width),
        stage(order == 2 ? m.field() : Field{}), next(m.field()), slot(m.layout.size(), -1) {
        if (order != 1 && order != 2) {
            throw std::invalid_argument("1D FV requires order 1 or 2");
        }
        for (int p = 0; p < int(mesh.layout.size()); ++p) {
            if (mesh.part.owns(p)) {
                slot[p] = int(owned.size());
                owned.push_back(Patch{p, width(p)});
            }
        }
        for (auto const& [l, r, axis, half] : mesh.plan.interfaces) {
            if (slot[l.patch] >= 0) {
                owned[slot[l.patch]].right = r;
            }
            if (slot[r.patch] >= 0) {
                owned[slot[r.patch]].left = l;
            }
        }
    }

    double advance(History& history, double remaining) {
        double rate = 0;
        for (auto const& patch : owned) {
            double speed = 0;
            for (auto const& u : mesh.cells[patch.index]) {
                double const inv = 1 / u.getDensity();
                double const sound = std::sqrt(State::kGamma * inv * u.getPressure(inv));
                speed = std::max(speed, std::abs(u[0]) * inv + sound);
            }
            rate = std::max(rate, speed * refinementPower(mesh.layout[patch.index].level));
        }
        rate = distributed::maximum({rate, 0, 0, 0})[0];
        double dt = std::min(remaining, 0.4 * domain.dx / rate);
        double const t = history.time;
        bool const rk = order == 2;
        for (int trial = 0; trial < 20 && t + dt > t; ++trial, dt *= 0.5) {
            History budget;
            bool const linear = rk && trial < 2;
            if (!advanceStage(mesh.cells, rk ? stage : next, t, dt, linear, false, budget) ||
                (rk && !advanceStage(stage, next, t + dt, dt, linear, true, budget))) {
                ++history.retries;
                continue;
            }
            budget.updates = budget.samples / order;
            mergeStep(history, budget);
            mesh.cells.swap(next);
            ++history.cycle;
            history.time += dt;
            return dt;
        }
        throw std::runtime_error("1D FV could not advance with positive cell means");
    }
};

using Stepper = LineStepper<State>;
using AirStepper = LineStepper<Air>;

}    // namespace amr::noh
