// Single-locality stationary Euler-Poisson. A batch owns both halves of
// the gravity split and the accepted fluxes of every intervening tick.
#pragma once

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <iterator>
#include <limits>
#include <memory>
#include <numeric>
#include <optional>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include "amr_binding_remap.hpp"
#include "amr_hydro.hpp"
#include "amr_launch.hpp"
#include "cuda_euler_field.hpp"
#include "cuda_euler_remap.hpp"
#include "cuda_euler_work.hpp"
#include "cuda_hydro.hpp"
#include "dark_matter.hpp"

namespace astro_cuda::hydro {

class EulerCycle {
    using Hydro = Batch<3, false>;
    using Layout = std::vector<amr::PatchBox<3>>;
    using Exchange = amr::ExchangePlanD<3>;
    using Particle = dark_matter::Particle;
    // Only the byte copies cross the C++23 host / C++17 CUDA boundary.
    static_assert(std::is_trivially_copyable_v<Particle> && sizeof(Particle) == sizeof(EulerParticle));
    static_assert(offsetof(Particle, position) == offsetof(EulerParticle, position));
    static_assert(offsetof(Particle, momentum) == offsetof(EulerParticle, momentum));
    static_assert(offsetof(Particle, mass) == offsetof(EulerParticle, mass));
    std::span<Particle> particles_;
    int count_, lowest_, finest_;
    std::size_t subcycledUpdates_ = 0;
    double length_;
    std::unique_ptr<Hydro> batch_;
    std::unique_ptr<EulerField> field_;
    EulerWork work_;
    mutable std::vector<double> phi_, acceleration_;

    EulerView view() const {
        auto const &all = batch_->prefix_[0];
        return batch_->device_->eulerView(count_, all.faces, all.rows);
    }

    // The device can walk the ordinary Cartesian neighbors directly. Store
    // a row only where a 3x3x3 entropy stencil straddles a level jump. A
    // coarse cell's maximum considers all eight siblings of a fine donor.
    void entropyStencil(Layout const &layout, Exchange const &plan) {
        std::vector<int> offsets, donors;
        if (lowest_ != finest_) {
            offsets.resize(std::size_t(count_) + 1);
            auto const &starts = batch_->offset_;
            std::vector<int> order(layout.size());
            std::iota(order.begin(), order.end(), 0);
            std::sort(order.begin(), order.end(), [&](int a, int b) { return starts[a] < starts[b]; });
            std::vector<amr::GhostD<3> const *> border;
            for (int p : order) {
                auto const &box = layout[p].box;
                auto const padded = box.pad(1);
                auto const &halo = plan.halos[p];
                border.assign(padded.volume(), nullptr);
                auto const mark = [&](auto const &face) {
                    for (auto const &g : face)
                        border[padded.flatten(g.point)] = &g;
                };
                for (auto const &face : halo.faces)
                    mark(face);
                mark(halo.corners);
                forEach(box, [&](auto const &x) {
                    int const cell = starts[p] + box.flatten(x);
                    auto &end = offsets[cell + 1];
                    end = int(donors.size());
                    bool exterior = false;
                    for (int d = 0; d < 3; ++d)
                        exterior |= x[d] == box.lowerBound(d) || x[d] + 1 == box.upperBound(d);
                    if (!exterior)
                        return;
                    std::array<int, 27 * 8> row;
                    int used = 0;
                    bool mixed = false;
                    for (int a = -1; a <= 1; ++a)
                        for (int b = -1; b <= 1; ++b)
                            for (int c = -1; c <= 1; ++c) {
                                amr::PointD<3> const y{x[0] + a, x[1] + b, x[2] + c};
                                if (auto const *g = border[padded.flatten(y)]) {
                                    mixed |= g->child >= 0 || g->count > 1;
                                    for (int j = 0; j < g->count; ++j) {
                                        auto const [q, i] = g->donors[j];
                                        row[used++] = starts[q] + i;
                                    }
                                } else {
                                    row[used++] = starts[p] + box.flatten(y);
                                }
                            }
                    if (mixed) {
                        std::sort(row.begin(), row.begin() + used);
                        auto const last = std::unique(row.begin(), row.begin() + used);
                        if (donors.size() + (last - row.begin()) > std::numeric_limits<int>::max())
                            throw std::length_error("CUDA entropy stencil exceeds index range");
                        donors.insert(donors.end(), row.begin(), last);
                        end = int(donors.size());
                    }
                });
            }
        }
        using B = Basis<3>;
        static auto const project = [] {
            std::array<double, B::nodes * B::modes> result;
            for (int q = 0; q < B::nodes; ++q) {
                std::array<double, B::nodes> unit{};
                unit[q] = 1;
                auto const values = dgAnalyze<double, 3, 3, kSolverQuadrature>(unit);
                for (int m = 0; m < B::modes; ++m)
                    result[m * B::nodes + q] = values[m];
            }
            return result;
        }();
        batch_->device_->eulerStencil(offsets.data(), count_, donors.data(), int(donors.size()),
            getOptions().hydro.dualEnergy.updateSwitch, project.data());
    }

    void full() {
        auto const &all = batch_->prefix_[0];
        batch_->step_ = {count_, count_, all.faces, -1, all.rows};
        batch_->boundaryCount_ = all.boundary;
        batch_->device_->select(batch_->step_);
    }

    template <bool ader>
    bool transport(int coarsest) {
        auto &h = *batch_;
        auto const *basis = ader ? &spaceTime<3>() : nullptr;
        if (coarsest < 0) {
            int const ghosts = h.prefix_[0].ghosts;
            return h.device_->eulerTick({ghosts, ghosts, h.boundaryCount_, h.boundaryCount_,
                ader, true}, basis);
        }
        // A level starts on ticks divisible by 2^(finest - level).
        auto const first = [&](unsigned tick) {
            return tick ? finest_ - std::countr_zero(tick) : coarsest;
        };
        for (unsigned i = 0; i < (1u << (finest_ - coarsest)); ++i) {
            int const start = first(i), finish = first(i + 1);
            h.select(start, finish);
            Tick const tick{h.prefix_[start].ghosts, h.prefix_[finish].ghosts,
                h.boundaryCount_, std::min(h.boundaryCount_, h.prefix_[finish].boundary),
                true, !i};
            if (!h.device_->eulerTick(tick, basis))
                return false;
        }
        return true;
    }

    template <class Mesh>
    EulerCycle(Mesh &mesh, Layout const &layout, Exchange const &plan, int width,
        double length, double constant, std::span<Particle> particles, EulerField const *prior,
        bool projectionOnly = false)
      : particles_(particles)
      , count_(0)
      , lowest_(mesh.maxLevel())
      , finest_(0)
      , length_(length) {
        if (particles.size() > std::numeric_limits<int>::max())
            throw std::length_error("Too many CUDA gravity particles");
        if (!prior && !particles.empty())
            dark_matter::validate(particles, length);
        if (!(length / width > 0 && constant > 0 && std::isfinite(length) &&
                std::isfinite(constant)))
            throw std::invalid_argument("Invalid periodic Euler gravity units");
        for (auto const &patch : layout) {
            if (patch.box.volume() > std::numeric_limits<int>::max() - count_)
                throw std::length_error("CUDA gravity mesh exceeds cell index range");
            count_ += int(patch.box.volume());
            lowest_ = std::min(lowest_, patch.level);
            finest_ = std::max(finest_, patch.level);
        }
        bool const split = lowest_ < finest_;
        // A single fine-first ordering serves both schedules. Select all
        // cells together and retime uniformly on a synchronized step.
        mesh.hostState();
        mesh.cudaBatch_.batch.reset();
        // A GPU remap must finish even if coarsening crosses the
        // automatic cutover. The new field has its own collective vote.
        std::optional<astro_cuda::ScopedMode> force;
        if (projectionOnly) force.emplace(astro_cuda::Mode::gpu);
        batch_ = std::make_unique<Hydro>(layout, plan.interfaces,
            split ? lowest_ : -1, mesh.baseWidth(), mesh.omega(), true,
            [](int) { return 0.; }, 0., nullptr, plan.halos, split, Mesh::kAder);
        force.reset();
        if (!*batch_)
            throw std::length_error("Cannot construct the local CUDA gravity batch");
        if (projectionOnly) {
            // Remapping uses the uploaded DG basis and mass scratch,
            // but never the hydro entropy stencil or predictor.
            full();
            return;
        }
        entropyStencil(layout, plan);
        std::vector<EulerPatch> patches(layout.size());
        for (std::size_t p = 0; p < layout.size(); ++p) {
            auto const &[level, box] = layout[p];
            subcycledUpdates_ += std::size_t(box.volume()) << (level - lowest_);
            auto &patch = patches[p];
            patch.start = batch_->offset_[p];
            patch.n = mesh.baseWidth() << level;
            for (int d = 0; d < 3; ++d) {
                patch.lo[d] = box.lowerBound(d);
                patch.hi[d] = box.upperBound(d);
            }
        }
        field_ = std::make_unique<EulerField>(width, length, constant, patches.data(),
            int(patches.size()), particles.data(), int(particles.size()), prior);
        full();
    }

    // The host owns box topology only. Build a compact list of intersecting
    // dyadic leaves per destination in the new fine-first device order.
    bool project(auto const &mesh, Layout const &layout, EulerCycle const &old,
        double const *oldPotential = nullptr) {
        std::vector<int> order(layout.size());
        std::iota(order.begin(), order.end(), 0);
        auto const &starts = batch_->offset_;
        std::sort(order.begin(), order.end(), [&](int a, int b) { return starts[a] < starts[b]; });
        std::vector<int> offsets;
        std::vector<EulerDonor> donors;
        offsets.reserve(std::size_t(count_) + 1);
        donors.reserve(std::max(old.count_, count_));
        offsets.push_back(0);
        for (int p : order) {
            auto const &[level, box] = layout[p];
            auto const append = [&](auto const &self, int l, amr::PointD<3> const &x) -> void {
                auto const [q, i] = mesh.exchange_.locate(mesh.layout(), l, x);
                int const source = mesh.region(q).level;
                if (source > l) {
                    for (int c = 0; c < 8; ++c)
                        self(self, l + 1, amr::childPoint(x, c));
                } else {
                    if (donors.size() == std::numeric_limits<int>::max())
                        throw std::length_error("CUDA regrid donor list exceeds index range");
                    donors.push_back({old.batch_->offset_[q] + i, level - source, x[0], x[1], x[2]});
                }
            };
            forEach(box, [&](auto const &x) {
                append(append, level, x);
                offsets.push_back(int(donors.size()));
            });
        }
        batch_->beginMassFluxes(true);
        auto const endpoint = view();
        auto *work = work_.beginRemap(endpoint);
        if (!eulerRemap(old.view(), endpoint, offsets.data(), donors.data(),
                oldPotential ? oldPotential : old.field_->potential(), work, oldPotential != nullptr))
            return false;
        if (oldPotential) return true;
        field_->solve(endpoint, false);
        eulerRemapBinding(endpoint, field_->potential(), work);
        if (!particles_.empty()) field_->particleRemap(*old.field_, work);
        work_.settleRemap(endpoint);
        return true;
    }

    void packPotential(auto const &mesh, amr::distributed::Endpoint const &end,
        std::vector<double> &phi) const {
        phi.resize(count_);
        for (std::size_t p = 0; p < mesh.size(); ++p) {
            auto const &column = end.phi.at(p);
            if (column.size() != std::size_t(mesh.region(p).box.volume()))
                throw std::runtime_error("Incomplete HPX remap potential");
            std::copy(column.begin(), column.end(), phi.begin() + batch_->offset_[p]);
        }
    }

public:
    template <class Mesh>
    EulerCycle(Mesh &mesh, int width, double length, double constant,
        std::span<Particle> particles = {})
      : EulerCycle(mesh, mesh.layout(), mesh.exchange_, width, length, constant, particles, nullptr) {
        upload(mesh);
        field_->solve(view(), false);
    }

    // Keep the accepted mesh and both endpoint fields intact until the
    // candidate satisfies the projection and thermal constraints.
    std::unique_ptr<EulerCycle> regrid(auto &mesh, Layout const &layout, int width,
        double constant) const {
        auto plan = mesh.planFor(layout);
        std::unique_ptr<EulerCycle> candidate(new EulerCycle(mesh, layout, plan, width,
            length_, constant, particles_, field_.get()));
        if (!candidate->project(mesh, layout, *this))
            return {};
        mesh.install(layout, std::move(plan));
        return candidate;
    }

    // A distributed ownership interval ends with the complete gas state
    // on the console. Project it there without allocating a global field.
    // The callback redistributes the candidate for a slab solve at fixed
    // time. Publish only after both binding and heat checks have succeeded.
    template <typename Mesh>
    static bool adaptOwners(Mesh &mesh, double threshold, double length,
        std::span<Particle const> particles, amr::distributed::Endpoint const &before,
        auto const &refresh) {
        if (!mesh.maxLevel()) return false;
        if (particles.size() > std::numeric_limits<int>::max())
            throw std::length_error("Too many HPX remap particles");
        Layout layout;
        std::unique_ptr<EulerCycle> pending;
        std::optional<Mesh> candidate;
        {
            EulerCycle old(mesh, mesh.layout(), mesh.exchange_, 1, length, 1., {}, nullptr, true);
            old.upload(mesh);
            layout = old.taggedLayout(mesh, threshold);
            if (layout.empty()) return false;
            auto &trial = candidate.emplace(mesh.baseWidth(), mesh.maxLevel(),
                mesh.layoutMode(), mesh.blockSize());
            trial.reset(layout);
            pending.reset(new EulerCycle(trial, layout, trial.exchange_, 1, length, 1.,
                {}, nullptr, true));
            std::vector<double> phi;
            old.packPotential(mesh, before, phi);
            if (!pending->project(mesh, layout, old, phi.data())) return false;
        }
        auto &next = *pending;
        auto &trial = *candidate;
        next.download(trial, false);
        amr::distributed::Endpoint after;
        refresh(trial, after);
        std::vector<double> phi;
        next.packPotential(trial, after, phi);
        if (before.particles.size() != particles.size() || after.particles.size() != particles.size())
            throw std::runtime_error("Incomplete HPX remap particle bindings");
        std::vector<RemapCharge> charges;
        charges.reserve(particles.size());
        for (std::size_t i = 0; i < particles.size(); ++i) {
            auto const [p, j] = amr::gravity_work::particleCell(trial, length, particles[i].position);
            double const h = length / (trial.baseWidth() << trial.region(p).level);
            charges.push_back({next.batch_->offset_[p] + int(j), h * h * h,
                before.particles[i], after.particles[i]});
        }
        std::stable_sort(charges.begin(), charges.end(),
            [](auto const &a, auto const &b) { return a.cell < b.cell; });
        auto const end = next.view();
        settleOwnerBinding(end, phi.data(), next.work_.data(), charges.data(), int(charges.size()));
        next.work_.settleRemap(end);
        // Settlement changed only the energy mean. Reuse the spent
        // potential buffer instead of downloading all 60 modes again.
        readOwnerEnergy(end, phi.data());
        for (std::size_t p = 0; p < trial.size(); ++p)
            std::copy_n(phi.data() + next.batch_->offset_[p], trial.region(p).box.volume(),
                std::begin(trial.state(p)[4][0]));
        mesh = std::move(trial);
        return true;
    }

    // Preserve the host's admissibility veto at the automatic GPU cutover.
    static bool tryHostRegrid(auto &mesh, Layout const &layout) {
        return mesh.tryRegrid(layout);
    }

    Layout taggedLayout(auto const &mesh, double threshold) {
        if (!mesh.maxLevel()) return {};
        full();
        batch_->beginMassFluxes(true);
        std::vector<unsigned char> marks(count_);
        work_.tag(view(), threshold, marks.data());
        std::vector<std::vector<amr::PointD<3>>> tags(mesh.maxLevel());
        for (std::size_t p = 0; p < mesh.size(); ++p) {
            auto const &[level, box] = mesh.region(p);
            forEach(box, [&](auto const &x) {
                auto const flag = marks[batch_->offset_[p] + box.flatten(x)];
                if (flag && level > 0) tags[level - 1].push_back(amr::parent(x));
                if (flag == 2 && level < mesh.maxLevel()) tags[level].push_back(x);
            });
        }
        auto next = amr::makeLayout<3>(mesh.baseWidth(), std::move(tags), mesh.layoutMode(),
            mesh.blockSize());
        if (std::equal(next.begin(), next.end(), mesh.layout().begin(), mesh.layout().end(),
                [](auto const &a, auto const &b) { return a.level == b.level && a.box == b.box; }))
            return {};
        return next;
    }

    void bindings(std::vector<double> &out) const {
        out.resize(particles_.size());
        if (!out.empty()) field_->readBindings(out.data());
    }

    void upload(auto &mesh) {
        full();
        batch_->pack(mesh.grids_, true);
    }

    double binding() const { return field_->binding(); }
    double residual() const { return field_->residual(); }

    // Materialize field columns only for an explicit diagnostic or remap.
    double const *potential(std::size_t p) const {
        if (phi_.empty()) {
            phi_.resize(count_);
            field_->read(phi_.data(), nullptr);
        }
        return phi_.data() + batch_->offset_[p];
    }

    std::array<double, 3> acceleration(std::size_t p, std::size_t i) const {
        if (acceleration_.empty()) {
            acceleration_.resize(3 * std::size_t(count_));
            field_->read(nullptr, acceleration_.data());
        }
        auto const *a = acceleration_.data() + 3 * (batch_->offset_[p] + i);
        return {a[0], a[1], a[2]};
    }

    template <class Mesh>
    double advance(Mesh &mesh, double time, double end, amr::TimeStepping stepping) {
        if (!std::isfinite(time) || !std::isfinite(end))
            throw std::invalid_argument("Invalid CUDA Euler-Poisson time");
        bool const local = stepping == amr::TimeStepping::subcycle && lowest_ < finest_;
        int const base = local ? lowest_ : finest_;
        int const schedule = local ? lowest_ : -1;
        auto &device = *batch_->device_;
        full();
        double const cfl = Mesh::kAder ? Ader::cfl() : Mesh::RK::cfl();
        double const order = 2 * Mesh::order - 1;
        double const rate = order * device.eulerRate(count_, schedule);
        double const beta = .5 * order * (mesh.baseWidth() << base) * length_ * field_->maximum();
        double const allowed = std::min(end - time, field_->particleLimit());
        double const limit = allowed / length_;
        double dt = std::min(limit, 2 * cfl / (rate + std::hypot(rate, std::sqrt(4 * cfl * beta))));
        device.eulerSave(count_);
        while (time + dt * length_ > time) {
            if (local)
                batch_->select(base, base);
            else
                full();
            device.refresh(dt, nullptr);
            batch_->beginMassFluxes(true);
            double const physical = dt == limit ? allowed : dt * length_;
            double const half = .5 * physical;
            bool solving = false;
            try {
                work_.first(view(), field_->acceleration(), half);
                bool const success = transport<Mesh::kAder>(schedule);
                full();
                if (!success) {
                    device.eulerRestore(count_);
                    dt *= .5;
                    continue;
                }
                auto const endpoint = view();
                solving = true;
                if (!particles_.empty()) field_->particleDrift(half, work_.data());
                field_->solve(endpoint, true);
                if (!particles_.empty()) field_->particleFinish(half, work_.data());
                work_.finish(endpoint, field_->acceleration(), half, field_->previous(),
                    field_->potential(), field_->residualWork());
            } catch (...) {
                full();
                device.eulerRestore(count_);
                if (solving) {
                    if (!particles_.empty()) field_->particleRollback();
                    field_->solve(view(), false);
                }
                throw;
            }
            phi_.clear();
            acceleration_.clear();
            mesh.lastFineSteps_ = 1 << (finest_ - base);
            mesh.lastCellUpdates_ = local ? subcycledUpdates_ : std::size_t(count_);
            return physical;
        }
        throw std::runtime_error("CUDA Euler-Poisson step stalled");
    }

    void download(auto &mesh, bool includeParticles = true) {
        if (includeParticles && !particles_.empty()) field_->readParticles(particles_.data());
        batch_->device_->eulerRead(batch_->packed_.get(), count_);
        batch_->unpack(mesh.grids_, [&](auto &g) -> auto & {
            return mesh.state(&g - mesh.grids_.data());
        });
    }
};

}    // namespace astro_cuda::hydro
