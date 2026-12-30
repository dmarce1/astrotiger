// Synchronized physical FV1 blocks on the fixed two-level hierarchy.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <exception>
#include <stdexcept>
#include <utility>
#include <vector>

#include "amr_distribution.hpp"
#include "amr_fv_shocks.hpp"
#include "amr_partition.hpp"
#include "amr_planar_disk.hpp"
#include "literature_hydro_fv.hpp"

namespace amr::physical {

namespace ref = problems::literature_hydro;

template <int D>
inline constexpr Topology<D> topology = [] {
    Topology<D> t;
    t.physical.fill(true);
    return t;
}();

template <int D>
inline constexpr Topology<D> rtTopology = [] {
    Topology<D> t;
    t.physical[1] = true;
    return t;
}();

template <class State>
struct Mesh {
    static constexpr int D = State::kFields - 3;
    using Field = std::vector<std::vector<State>>;
    using Layout = std::vector<PatchBox<D>>;

    int width, aspect;
    Layout layout;
    Topology<D> faces;
    ExchangePlanD<D> plan;
    distributed::Partition<D> part;
    Field cells;

    Mesh(int n, Layout patches, Topology<D> boundaries = topology<D>, int aspectRatio = 1);
    Field field() const;
    PointD<D> point(Cell owned) const;
    void exchange();
    void exchangeEnergy(Field& field);
};

template <class State>
Mesh<State>::Mesh(int n, Layout patches, Topology<D> boundaries, int aspectRatio)
  : width(n)
  , aspect(aspectRatio)
  , layout(std::move(patches))
  , faces(boundaries)
  , plan(aspect == 4 ? machPlan(layout, n, faces) :
        ExchangePlanD<D>(layout, n, validateLayout(layout, n, getOptions().amr.levels, faces), false, false))
  , part(layout, plan, distributed::partition(layout, getOptions().amr.levels, distributed::sites(), false)) {
    // No adaptation or coordinate lookups after building the interface list.
    plan.index = {};
    plan.interfaces.shrink_to_fit();
    cells = field();
}

template <class State>
auto Mesh<State>::field() const -> Field {
    Field result(layout.size());
    for (std::size_t p = 0; p < layout.size(); ++p)
        result[p].resize(part.owns(p) ? layout[p].box.volume() : part.interfaceCount(p));
    return result;
}

template <class State>
auto Mesh<State>::point(Cell c) const -> PointD<D> {
    auto const& box = layout.at(c.patch).box;
    if (!part.owns(c.patch) || c.index < 0 || c.index >= int(box.volume()))
        throw std::out_of_range("Expected an owned physical FV cell");
    PointD<D> x;
    for (int a = D - 1; a >= 0; --a) {
        x[a] = box.lowerBound(a) + c.index % box.span(a);
        c.index /= box.span(a);
    }
    return x;
}

// Positive faces only. Partition deduplicates all subfaces and directions
// before packing a single contiguous buffer per peer in donor order.
template <class State>
void Mesh<State>::exchange() {
    if (distributed::sites() == 1) return;
    part.template halos<distributed::HaloStencil::interfaces>(0, layout, State::fieldCount(), 0,
        [&](Cell c, bool, auto const& transfer) {
            for (double& v : cells[c.patch][c.index]) transfer(v);
        });
}

template <class State>
void Mesh<State>::exchangeEnergy(Field& field) {
    if (distributed::sites() == 1) return;
    part.template halos<distributed::HaloStencil::interfaces>(0, layout, 1, 0,
        [&](Cell c, bool, auto const& transfer) { transfer(field[c.patch][c.index][D + 1]); });
}

using Domains = std::array<ref::Domain, 2>;

inline int extent(ref::Domain const& d, int axis) {
    return axis == 0 ? d.nx : axis == 1 ? d.ny : d.nz;
}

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
        throw std::runtime_error("Another locality failed in a physical FV phase");
    }
}

// Full-square cylindrical Noh inflow, Steinberg et al. (2016), sec. 5.3.
// Coordinate origin is shifted to (1/2,1/2) as in the native DG profile.
// Inflow flux is affine in time, so midpoint sampling integrates it exactly.
template <class State>
State faceFlux(ref::Domain const& d, State const& u, int axis, int sign, auto const& x,
    double time, double dt) {
    if constexpr (State::kFields == 5) {
        if (d.name == "noh") {
            int const i = x[1 - axis];
            return ref::average(i * d.dx, (i + 1) * d.dx, [&](double s) {
                double const a = 0.5 * sign;
                return ref::cornerNoh<State>(axis ? s - 0.5 : a, axis ? a : s - 0.5, time + 0.5 * dt)
                    .flux(axis);
            });
        }
    }
    int const plane = State::kFields == 5 ? 0 : x[axis == 2 ? 1 : 2];
    return ref::boundaryFlux(d, u, axis, sign, x[axis ? 0 : 1], time, plane);
}

template <class State>
State profile(ref::Domain const& d, auto const& x, double time = 0) {
    if constexpr (State::kFields == 5) {
        if (d.name == "rayleigh_taylor") {
            // Project the native unit-square variant of Springel (2010),
            // sec. 8.8, Eq. 125. The density jump is aligned with a face.
            return ref::average(x[0] * d.dx, (x[0] + 1) * d.dx, [&](double xx) {
                return ref::average(x[1] * d.dx, (x[1] + 1) * d.dx, [&](double yy) {
                    auto const q = problems::rayleighTaylor({xx, yy});
                    State u;
                    std::copy(q.begin(), q.end(), u.begin());
                    return u;
                });
            });
        }
        if (d.name == "noh") {
            return ref::average(x[0] * d.dx, (x[0] + 1) * d.dx, [&](double xx) {
                return ref::average(x[1] * d.dx, (x[1] + 1) * d.dx, [&](double yy) {
                    return ref::cornerNoh<State>(xx - 0.5, yy - 0.5, time);
                });
            });
        }
    }
    return ref::cellProfile<State>(d, x[0], x[1], State::kFields == 5 ? 0 : x[2], time);
}

template <int D>
struct Boundary {
    int patch, axis, sign;
    std::array<double, D + 2> trial{}, total{};
};

struct GravityBalance {
    double impulse = 0, work = 0, trialImpulse = 0, trialWork = 0;
    double impulseX = 0, trialX = 0;
};

// Tubes have physical x boundaries. Squares and cubes can also select
// reflecting y walls with periodic lateral directions for Rayleigh-Taylor.
template <class State, class Grid = Mesh<State>, int PhysicalAxes = State::kFields - 3>
class Stepper {
    static constexpr int D = State::kFields - 3;
    static_assert(PhysicalAxes == D || (D == 3 && PhysicalAxes == 1));
    using Field = typename Grid::Field;
    Grid& mesh;
    Domains const& domains;
    int const n, area;
    bool const gravity, disk;
    Field next;
    FieldShocks<D> shocks;
    std::vector<int> slot, owned;
    std::vector<State> edges;
    std::vector<double> energy, radial;

    int stride(int axis) const { return axis == 0 ? area : (axis == D - 1 ? 1 : n); }
    int first(int line, int step) const { return line / step * (n * step) + line % step; }

    bool wallAxis(int axis) const {
        if constexpr (PhysicalAxes == D) return mesh.faces.physical[axis];
        else return axis < PhysicalAxes;
    }

    // Hydrostatic pressure reconstruction, Käppeli & Mishra (2016), A&A
    // 587 A94, secs. 2.1 and 2.3, doi:10.1051/0004-6361/201527815.
    // As in native FV1 clamp |delta p| to 99% of the central pressure.
    // Each donor uses its own centre-to-face distance, including at a
    // coarse/fine y interface. HLLC then sees a stationary contact at rest.
    double heat(State const& u, int level) const {
        double const bound = 0.99 * u.getPressure(1 / u.getDensity());
        double const halfGdy = 0.5 * problems::kRayleighTaylorGravity * domains[level].dx;
        return std::clamp(halfGdy * u.getDensity(), -bound, bound) * State::kInverseGammaMinusOne;
    }

    static State shifted(State u, double du) {
        u.setEnergy(u.getEnergy() + du);
        return u;
    }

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
                for (int f = 0; f < State::fieldCount(); ++f) edge[f] += (D == 2 ? 0.5 : 0.25) * flux[f];
            } else {
                edge = flux;
            }
        };
        for (auto const& [a, b, d, half] : mesh.plan.interfaces) {
            if (d != axis) continue;
            auto const& left = mesh.cells[a.patch][a.index];
            auto const& right = mesh.cells[b.patch][b.index];
            bool const transverse = shocks.face(a, b, axis);
            auto const flux = gravity && axis == 1 ?
                solveFVRiemannProblem(shifted(left, heat(left, mesh.layout[a.patch].level)),
                    shifted(right, -heat(right, mesh.layout[b.patch].level)), axis, transverse) :
                solveFVRiemannProblem(left, right, axis, transverse);
            add(a, b, 1, flux);
            add(b, a, 0, flux);
        }
        if (!wallAxis(axis)) return;
        for (auto& side : boundaries) {
            if (axis != side.axis) continue;
            int const p = side.patch;
            auto const& d = domains[mesh.layout[p].level];
            int const offset = side.sign < 0 ? 0 : step * (n - 1);
            side.trial = {};
            for (int line = 0; line < area; ++line) {
                int const i = offset + first(line, step);
                auto const& u = mesh.cells[p][i];
                auto const flux = gravity ?
                    ref::boundaryFlux(d, shifted(u, side.sign * heat(u, mesh.layout[p].level)), axis, side.sign, 0, time) :
                    faceFlux(d, u, axis, side.sign, mesh.point({p, i}), time, dt);
                edges[(2 * slot[p] + (side.sign > 0)) * area + line] = flux;
                for (int f = 0; f < D + 2; ++f)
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
                bool const vertical = gravity && axis == 1;
                int const level = mesh.layout[p].level;
                double dh = vertical ? heat(from[i], level) : 0;
                for (int k = 0; k < n; ++k, i += step) {
                    State const right = [&] {
                        if (k + 1 == n) return edges[offset + area + line];
                        bool const transverse = shocks.face({p, i}, {p, i + step}, axis);
                        if (!vertical) return solveFVRiemannProblem(from[i], from[i + step], axis, transverse);
                        auto const hi = shifted(from[i], dh);
                        dh = heat(from[i + step], level);
                        return solveFVRiemannProblem(hi, shifted(from[i + step], -dh), axis, transverse);
                    }();
                    for (int f = 0; f < State::fieldCount(); ++f)
                        to[i][f] = std::fma(delta, left[f] - right[f], axis ? to[i][f] : from[i][f]);
                    left = right;
                }
            }
        }
    }

    // As in Grid::advanceStage, both source terms use old cell means.
    // Keep wall and gravity budgets provisional until all localities accept.
    void accelerate(double dt) {
        double const gy = dt * problems::kRayleighTaylorGravity;
        for (int p : owned) {
            auto& source = sources[slot[p]];
            source.trialImpulse = source.trialWork = 0;
            double const volume = domains[mesh.layout[p].level].volume();
            for (int i = 0; i < n * area; ++i) {
                auto const& old = mesh.cells[p][i];
                auto& u = next[p][i];
                double const impulse = gy * old.getDensity(), work = gy * old[1];
                u[1] += impulse;
                u.setEnergy(u.getEnergy() + work);
                source.trialImpulse += impulse * volume;
                source.trialWork += work * volume;
            }
        }
    }

    // Same softened force and explicit work as Grid::advanceStage.
    // Cache one -omega^2 per owned x,y column, sharing it along z.
    // A trial always uses old momenta, before the hydrodynamic sweep.
    void orbit(double dt) {
        for (int p : owned) {
            auto const& [level, box] = mesh.layout[p];
            auto const& d = domains[level];
            auto& s = sources[slot[p]];
            s.trialImpulse = s.trialX = s.trialWork = 0;
            int cell = 0, column = slot[p] * n * n;
            for (int i = box.lowerBound(0); i < box.upperBound(0); ++i) {
                for (int j = box.lowerBound(1); j < box.upperBound(1); ++j) {
                    double const g = dt * radial[column++];
                    double const gx = g * d.x(i), gy = g * d.y(j);
                    for (int k = 0; k < (D == 2 ? 1 : n); ++k, ++cell) {
                        auto const& old = mesh.cells[p][cell];
                        auto& u = next[p][cell];
                        double const x = gx * old.getDensity(), y = gy * old.getDensity();
                        double const work = gx * old[0] + gy * old[1];
                        u[0] += x;
                        u[1] += y;
                        u.setEnergy(u.getEnergy() + work);
                        s.trialX += x * d.volume();
                        s.trialImpulse += y * d.volume();
                        s.trialWork += work * d.volume();
                    }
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
                for (int axis = 0; axis < D; ++axis) {
                    int const step = stride(axis), k = (i / step) % n;
                    if (k) e = std::max(e, cells[i - step].getEnergy());
                    if (k + 1 < n) e = std::max(e, cells[i + step].getEnergy());
                    int const x = box.lowerBound(axis) + k;
                    if (wallAxis(axis) && (!x || x + 1 == extent(domains[level], axis)))
                        e = std::max(e, u.getEnergy());
                }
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
    std::vector<Boundary<D>> boundaries;
    std::vector<GravityBalance> sources;
    std::size_t tauUses = 0, retries = 0;

    Stepper(Grid& m, Domains const& d)
      : mesh(m), domains(d), n(getOptions().amr.blockSize), area(D == 2 ? n : n * n),
        gravity(PhysicalAxes == D && d[0].name == "rayleigh_taylor"),
        disk(PhysicalAxes == D && d[0].name == "keplerian_disk"), next(m.field()), slot(m.layout.size(), -1) {
        if constexpr (PhysicalAxes == D) {
            bool const mach = d[0].name == "double_mach";
            auto const expected = gravity ? rtTopology<D> : (mach || disk) ? machTopology<D> : topology<D>;
            if (m.faces.physical != expected.physical || m.aspect != (mach ? 4 : 1))
                throw std::invalid_argument("Mismatched FV boundary topology");
            // Complete horizontal layers keep the centres of all lateral
            // neighbors at the same height. Never silently apply the 1D
            // pressure correction to a tangential refinement transition.
            if (gravity)
                for (auto const& f : m.plan.interfaces)
                    if (f.axis != 1 && f.half >= 0)
                        throw std::invalid_argument("Rayleigh-Taylor requires horizontal refinement layers");
        }
        for (int p = 0; p < int(m.layout.size()); ++p) {
            if (!m.part.owns(p)) continue;
            auto const& [level, box] = m.layout[p];
            for (int axis = 0; axis < D; ++axis)
                if (box.span(axis) != n) throw std::logic_error("Expected square or cubic FV leaves");
            slot[p] = int(owned.size());
            owned.push_back(p);
            for (int a = 0; a < PhysicalAxes; ++a) {
                if (!wallAxis(a)) continue;
                if (!box.lowerBound(a)) boundaries.push_back({p, a, -1});
                if (box.upperBound(a) == extent(d[level], a)) boundaries.push_back({p, a, 1});
            }
        }
        if (gravity || disk) sources.resize(owned.size());
        if (disk) {
            radial.reserve(owned.size() * n * n);
            for (int p : owned) {
                auto const& [l, box] = m.layout[p];
                for (int i = box.lowerBound(0); i < box.upperBound(0); ++i)
                    for (int j = box.lowerBound(1); j < box.upperBound(1); ++j) {
                        double const w = ref::omega(d[l].x(i), d[l].y(j));
                        radial.push_back(-w * w);
                    }
            }
        }
        edges.resize(owned.size() * 2 * area);
        energy.resize(owned.size() * n * area);
    }

    // Terminal operation. Keep budgets and counters, but free the spare
    // solution, per-cell maxima and face buffers before gathering output.
    void releaseScratch() {
        Field{}.swap(next);
        shocks = {};
        std::vector<State>{}.swap(edges);
        std::vector<double>{}.swap(energy);
        std::vector<double>{}.swap(radial);
        std::vector<int>{}.swap(slot);
        std::vector<int>{}.swap(owned);
    }

    double advance(double time, double remaining) {
        if (next.empty()) throw std::logic_error("FV stepper has released its work arrays");
        double rate = 0;
        for (int p : owned) {
            int const scale = 1 << mesh.layout[p].level;
            for (auto const& u : mesh.cells[p]) {
                double const inv = 1 / u.getDensity();
                double const sound = std::sqrt(State::kGamma * inv * u.getPressure(inv));
                double local = std::abs(u[0]) * inv + sound;
                local = local + std::abs(u[1]) * inv + sound;
                if constexpr (D == 3) local += std::abs(u[2]) * inv + sound;
                rate = std::max(rate, scale * local);
            }
        }
        rate = distributed::maximum({rate, 0, 0, 0})[0];
        double dt = std::min(remaining, 0.4 * domains[0].dx / rate);
        mesh.exchange();
        shocks.detect(mesh, mesh.cells);
        for (int trial = 0; trial < 20 && time + dt > time; ++trial, dt *= 0.5) {
            for (int axis = 0; axis < D; ++axis) sweep(axis, time, dt);
            if (gravity) accelerate(dt);
            if (disk) orbit(dt);
            std::size_t fallback = 0;
            if (!synchronize(fallback)) {
                ++retries;
                continue;
            }
            mesh.cells.swap(next);
            tauUses += fallback;
            for (auto& source : sources) {
                source.impulseX += source.trialX;
                source.impulse += source.trialImpulse;
                source.work += source.trialWork;
            }
            for (auto& side : boundaries)
                for (int f = 0; f < D + 2; ++f) side.total[f] += side.trial[f];
            return dt;
        }
        throw std::runtime_error("Physical FV could not advance with positive cell means");
    }
};

}    // namespace amr::physical
