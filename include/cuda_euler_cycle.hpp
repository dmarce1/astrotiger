// Single-locality stationary Euler-Poisson. A batch owns both halves of
// the gravity split and the accepted fluxes of every intervening tick.
#pragma once

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <vector>

#include "amr_hydro.hpp"
#include "cuda_euler_field.hpp"
#include "cuda_euler_work.hpp"
#include "cuda_hydro.hpp"

namespace astro_cuda::hydro {

class EulerCycle {
    using Hydro = Batch<3, false>;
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
    void entropyStencil(auto const &mesh) {
        std::vector<int> offsets, donors;
        if (lowest_ != finest_) {
            offsets.resize(std::size_t(count_) + 1);
            auto const &starts = batch_->offset_;
            std::vector<int> order(mesh.size());
            std::iota(order.begin(), order.end(), 0);
            std::sort(order.begin(), order.end(), [&](int a, int b) { return starts[a] < starts[b]; });
            std::vector<amr::GhostD<3> const *> border;
            for (int p : order) {
                auto const &box = mesh.region(p).box;
                auto const padded = box.pad(1);
                auto const &halo = mesh.exchange_.halos[p];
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

public:
    template <class Mesh>
    EulerCycle(Mesh &mesh, int width, double length, double constant)
      : count_(int(mesh.cells())), lowest_(mesh.maxLevel()), finest_(0), length_(length) {
        if (!(length / width > 0 && constant > 0 && std::isfinite(length) &&
                std::isfinite(constant)))
            throw std::invalid_argument("Invalid periodic Euler gravity units");
        for (auto const &patch : mesh.layout()) {
            lowest_ = std::min(lowest_, patch.level);
            finest_ = std::max(finest_, patch.level);
        }
        bool const split = lowest_ < finest_;
        // A single fine-first ordering serves both schedules. Select all
        // cells together and retime uniformly on a synchronized step.
        mesh.cudaBatch_.batch.reset();
        batch_ = std::make_unique<Hydro>(mesh.layout(), mesh.exchange_.interfaces,
            split ? lowest_ : -1, mesh.baseWidth(), mesh.omega(), true,
            [](int) { return 0.; }, 0., nullptr, mesh.exchange_.halos, split, Mesh::kAder);
        if (!*batch_)
            throw std::length_error("Cannot construct the local CUDA gravity batch");
        entropyStencil(mesh);
        std::vector<EulerPatch> patches(mesh.size());
        for (std::size_t p = 0; p < mesh.size(); ++p) {
            auto const &[level, box] = mesh.region(p);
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
            int(patches.size()));
        upload(mesh);
        field_->solve(view(), false);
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
        double const limit = (end - time) / length_;
        double dt = std::min(limit, 2 * cfl / (rate + std::hypot(rate, std::sqrt(4 * cfl * beta))));
        device.eulerSave(count_);
        while (time + dt * length_ > time) {
            if (local)
                batch_->select(base, base);
            else
                full();
            device.refresh(dt, nullptr);
            batch_->beginMassFluxes(true);
            double const physical = dt == limit ? end - time : dt * length_;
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
                field_->solve(endpoint, true);
                work_.finish(endpoint, field_->acceleration(), half, field_->previous(),
                    field_->potential(), field_->residualWork());
            } catch (...) {
                full();
                device.eulerRestore(count_);
                if (solving) field_->solve(view(), false);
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

    void download(auto &mesh) {
        batch_->device_->eulerRead(batch_->packed_.get(), count_);
        batch_->unpack(mesh.grids_, [&](auto &g) -> auto & {
            return mesh.state(&g - mesh.grids_.data());
        });
    }
};

}    // namespace astro_cuda::hydro
