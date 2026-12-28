// First-order volume tubes. Each patch has a cubic block of FV means.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <exception>
#include <stdexcept>
#include <vector>

#include "amr_volume_tube_mesh.hpp"
#include "literature_hydro_fv.hpp"

namespace amr::volume_tube {

namespace ref = problems::literature_hydro;
using Integral = std::array<double, 5>;    // mx, my, mz, rho, E
using Domains = std::array<ref::Domain, 2>;

// Run only local work here. Idle sites also vote before any peer enters
// the next exchange. Transport failures remain the responsibility of HPX.
inline void localPhase(auto const& work) {
    std::exception_ptr failure;
    try {
        work();
    } catch (...) {
        failure = std::current_exception();
    }
    if (distributed::maximum({0, 0, 0, double(bool(failure))})[3]) {
        if (failure) std::rethrow_exception(failure);
        throw std::runtime_error("Another locality failed in a volume tube phase");
    }
}

struct Boundary {
    int patch, sign;
    Integral trial{}, total{};
};

template <class State>
class Stepper {
    using Field = typename Mesh<State>::Field;
    Mesh<State>& mesh;
    Domains const& domains;
    int const n, area;
    Field next;
    std::vector<int> slot, owned;
    std::vector<State> edges;
    std::vector<double> energy;

    int stride(int axis) const { return axis == 0 ? area : (axis == 1 ? n : 1); }
    int first(int line, int step) const { return line / step * (n * step) + line % step; }

    // One +axis flux per fine subface. Both owners use the same two
    // arguments in the same order. For a synchronized step, sum fine areas
    // on the coarse side (Matsumoto 2007, section 5.4, Eqs. 34-36).
    void interfaces(int axis, double time, double dt) {
        int const step = stride(axis);
        std::fill(edges.begin(), edges.end(), State{});
        auto const add = [&](Cell c, Cell donor, int side, State const& flux) {
            int const p = c.patch;
            if (slot[p] < 0) return;
            int const line = c.index / (n * step) * step + c.index % step;
            auto& edge = edges[(2 * slot[p] + side) * area + line];
            if (mesh.layout[p].level < mesh.layout[donor.patch].level) {
                for (int f = 0; f < State::fieldCount(); ++f) edge[f] += 0.25 * flux[f];
            } else {
                edge = flux;
            }
        };
        for (auto const& [a, b, d, half] : mesh.plan.interfaces) {
            if (d != axis) continue;
            auto const flux = solveRiemannProblem(mesh.cells[a.patch][a.index], mesh.cells[b.patch][b.index], axis);
            add(a, b, 1, flux);
            add(b, a, 0, flux);
        }
        if (axis) return;
        for (auto& side : boundaries) {
            int const p = side.patch;
            auto const& [level, box] = mesh.layout[p];
            auto const& d = domains[level];
            int const offset = side.sign < 0 ? 0 : area * (n - 1);
            side.trial = {};
            for (int line = 0; line < area; ++line) {
                auto const& u = mesh.cells[p][offset + line];
                auto const flux = ref::boundaryFlux(d, u, 0, side.sign, box.lowerBound(1) + line / n,
                    time, box.lowerBound(2) + line % n);
                edges[(2 * slot[p] + (side.sign > 0)) * area + line] = flux;
                for (int f = 0; f < 5; ++f)
                    side.trial[f] += (dt / d.dx * d.volume()) * flux[f];
            }
        }
    }

    // Preserve the native Grid::sweep arithmetic and x,y,z order. Each
    // direction reads the old time level, even after x has updated next.
    void sweep(int axis, double time, double dt) {
        interfaces(axis, time, dt);
        int const step = stride(axis);
        for (int p : owned) {
            auto const& from = mesh.cells[p];
            auto& to = next[p];
            double const delta = dt / domains[mesh.layout[p].level].dx;
            int const offset = 2 * area * slot[p];
            for (int line = 0; line < area; ++line) {
                int i = first(line, step);
                State left = edges[offset + line];
                for (int k = 0; k < n; ++k, i += step) {
                    State const right = k + 1 < n ? solveRiemannProblem(from[i], from[i + step], axis) :
                                                    edges[offset + area + line];
                    for (int f = 0; f < State::fieldCount(); ++f)
                        to[i][f] = std::fma(delta, left[f] - right[f], axis ? to[i][f] : from[i][f]);
                    left = right;
                }
            }
        }
    }

    // Synchronize tau against the largest incident neighbor energy. At a
    // refinement transition every fine neighbor participates in the maximum.
    bool synchronize(std::size_t& fallback) {
        mesh.exchangeEnergy(next);
        std::fill(energy.begin(), energy.end(), 0.);
        auto const record = [&](Cell c, Cell donor) {
            if (slot[c.patch] < 0) return;
            auto& e = energy[slot[c.patch] * n * area + c.index];
            e = std::max(e, next[donor.patch][donor.index].getEnergy());
        };
        for (auto const& face : mesh.plan.interfaces) {
            record(face.left, face.right);
            record(face.right, face.left);
        }
        bool bad = false;
        for (int p : owned) {
            auto& cells = next[p];
            auto const& [level, box] = mesh.layout[p];
            for (int i = 0; i < n * area; ++i) {
                State& u = cells[i];
                if (!u.sanityCheck()) {
                    bad = true;
                    continue;
                }
                double e = energy[slot[p] * n * area + i];
                for (int axis : {0, 1, 2}) {
                    int const step = stride(axis), k = (i / step) % n;
                    if (k) e = std::max(e, cells[i - step].getEnergy());
                    if (k + 1 < n) e = std::max(e, cells[i + step].getEnergy());
                }
                int const x = box.lowerBound(0) + i / area;
                if (!x || x + 1 == domains[level].nx) e = std::max(e, u.getEnergy());
                u.setTau(u.synchronizedTau(e));
                double const heat = u.energyResidual(1 / u.getDensity());
                double const pressure = u.getPressure();
                bad |= !(pressure > 0 && std::isfinite(pressure) && std::isfinite(heat) &&
                    std::isfinite(u.getTau()) && u.getTau() > 0);
                fallback += u.useTau(heat);
            }
        }
        return distributed::maximum({0, 0, 0, double(bad)})[3] == 0;
    }

public:
    std::vector<Boundary> boundaries;
    std::size_t tauUses = 0, retries = 0;

    Stepper(Mesh<State>& m, Domains const& d)
      : mesh(m), domains(d), n(getOptions().amr.blockSize), area(n * n), next(m.field()),
        slot(m.layout.size(), -1) {
        for (int p = 0; p < int(m.layout.size()); ++p) {
            if (!m.part.owns(p)) continue;
            auto const& [level, box] = m.layout[p];
            for (int axis : {0, 1, 2})
                if (box.span(axis) != n) throw std::logic_error("Expected cubic volume tube leaves");
            slot[p] = int(owned.size());
            owned.push_back(p);
            if (!box.lowerBound(0)) boundaries.push_back({p, -1});
            if (box.upperBound(0) == d[level].nx) boundaries.push_back({p, 1});
        }
        edges.resize(owned.size() * 2 * area);
        energy.resize(owned.size() * n * area);
    }

    double advance(double time, double remaining) {
        double rate = 0;
        for (int p : owned) {
            int const scale = 1 << mesh.layout[p].level;
            for (auto const& u : mesh.cells[p]) {
                double const inv = 1 / u.getDensity();
                double const sound = std::sqrt(State::kGamma * inv * u.getPressure(inv));
                double local = std::abs(u[0]) * inv + sound;
                local = local + std::abs(u[1]) * inv + sound;
                local += std::abs(u[2]) * inv + sound;
                rate = std::max(rate, scale * local);
            }
        }
        rate = distributed::maximum({rate, 0, 0, 0})[0];
        double dt = std::min(remaining, 0.4 * domains[0].dx / rate);
        mesh.exchange();
        for (int trial = 0; trial < 20 && time + dt > time; ++trial, dt *= 0.5) {
            for (int axis : {0, 1, 2}) sweep(axis, time, dt);
            std::size_t fallback = 0;
            if (!synchronize(fallback)) {
                ++retries;
                continue;
            }
            mesh.cells.swap(next);
            tauUses += fallback;
            for (auto& side : boundaries)
                for (int f = 0; f < 5; ++f) side.total[f] += side.trial[f];
            return dt;
        }
        throw std::runtime_error("Volume tube could not advance with positive cell means");
    }
};

}    // namespace amr::volume_tube
