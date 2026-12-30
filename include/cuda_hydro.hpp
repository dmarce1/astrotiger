// Both synchronized and subcycled batches can retain the topology and
// mirror between steps. Subcycles also keep pending parents and registers.
#pragma once

#include <cstddef>
#include <cstdint>
#include <memory>
#include <type_traits>
#ifndef __CUDACC__
#include <algorithm>
#include <array>
#include <bit>
#include <cstring>
#include <iterator>
#include <limits>
#include <numeric>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>
#endif

#include "amr_rotation.hpp"
#include "cuda_hydro_geometry.hpp"
#include "cuda_mixture.hpp"
#include "cuda_mortar.hpp"
#ifndef __CUDACC__
#include "ader.hpp"
#include "amr_distribution.hpp"
#include "amr_exchange.hpp"
#include "amr_parallel.hpp"
#include "cuda_backend.hpp"
#include "cuda_hydro_cache.hpp"
#include "options.hpp"
#include "srhd_state.hpp"
#include "transverse_shocks.hpp"
#endif

namespace astro_cuda::hydro {

template <int D>
struct Basis {
    static constexpr int modes = D == 2 ? 6 : 10;
    static constexpr int nodes = D == 2 ? 16 : 64;
    static constexpr int surface = D == 2 ? 3 : 6;
    static constexpr int faceNodes = nodes / 4;
    static constexpr int lower = D + 1;

    double evaluate[modes][nodes];
    double derivative[D][lower][nodes];
    int target[D][lower];
    int endpoint[D][2][faceNodes];
    double project[surface][faceNodes];
    int trace[D][modes];
    double lift[D][2][modes];
    double point[D][nodes];
};

struct Parameters {
    double gamma, pressureSwitch;
    double omega[3];
    bool moving, hllc;
    double fuShuThreshold;
};

template <int D, bool relativistic>
struct Modes {
    static constexpr int fields = D + 3 - int(relativistic);
    double value[fields][Basis<D>::modes];
};

template <int D>
struct SpaceTime {
    static constexpr int modes = D == 2 ? 10 : 15;
    static constexpr int nodes = 4 * Basis<D>::nodes;
    static constexpr int controls = D == 2 ? 27 : 81;
    struct Mode {
        int spatial, power, below, above;
    };
    Mode map[modes];
    int average[Basis<D>::modes];
    double time[3][4], weight[4];
    double projectTime[Basis<D>::modes][Basis<D>::nodes];
    double strong[D][D + 2][nodes];
    double bernstein[controls][modes];
};

// Non-owning view of the local Euler arrays. A tick can swap the backing
// state, so take a new view after completing an interval.
struct EulerView {
    int count, faces, rowCount;
    Cell<3> const *cells;
    Modes<3, false> *state;
    double *mass;
    Mortar const *mortars;
    MortarRow const *rows;
    Basis<3> const *basis = nullptr;
};

template <int D>
struct Predictor {
    double value[D + 3][SpaceTime<D>::modes];
};

template <int D>
struct Change {
    using Mask = std::conditional_t<D == 2, std::uint32_t, std::uint64_t>;
    int cell;
    std::uint32_t offset;
    Mask changed, nonzero;
};

// The host projection needs only the lost mass dipole and angular momentum
// and the two lower bounds used to allocate the correction among cells.
template <int D>
struct LimiterLoss {
    double removed[D * (D + 1) / 2], density, energy;
};

// One recipient face ghost. A coarse donor supplies one child, a
// refined donor supplies all siblings in the host transfer order.
template <int D>
struct Donors {
    int child;
    int cell[1 << D];
};

enum class Limiter { moments, component };
enum class AderEndpoint { host, uniform, patch };

template <int D, bool sr>
constexpr std::size_t limitedBytes(std::size_t count, bool collect) {
    return count * (sizeof(Modes<D, sr>) + (collect ? sizeof(LimiterLoss<D>) : 0)) + sizeof(int);
}

// The two windows can have different extents. A fine-only tick may
// complete the pending corrector of a much larger parent level.
struct Tick {
    int ghosts, endpointGhosts;
    int boundary, firstWaiting;
    bool drift, first;

    std::size_t means(int active, int dimensions, bool ader) const {
        return drift ? std::size_t(active) * dimensions * (ader ? 1 : 2) : 0;
    }

    template <int D, bool sr>
    std::size_t bytes(Window step, bool ader) const {
        auto const tail = means(step.active, D, ader) +
            (sr ? 0 : std::size_t(boundary - firstWaiting) * 2);
        return limitedBytes<D, sr>(step.finishing, !sr) + tail * sizeof(double);
    }
};

// The same topology, basis and storage serve all three SSPRK stages.
template <int D, bool relativistic>
struct Device {
    virtual ~Device() = default;
    virtual void setMixture(int count, int cells, int edges, bool ader, bool local) = 0;
    virtual void uploadPartial(Partial field, std::size_t offset, double const *src, std::size_t n) = 0;
    virtual void downloadPartial(Partial field, double *dst, std::size_t n) = 0;
    virtual void prepareMixture(int stage) = 0;
    virtual EulerView eulerView(int cells, int faces, int rows) = 0;
    virtual double synchronizedRate() = 0;
    virtual bool synchronizedStep(SpaceTime<D> const *table, double updateSwitch,
        double const *project) = 0;
    virtual void eulerStencil(int const *offsets, int count, int const *donors,
        int entries, double const *project) = 0;
    virtual double eulerRate(int count, int coarsest) = 0;
    virtual void eulerSave(int count) = 0;
    virtual void eulerRestore(int count) = 0;
    virtual void eulerRead(Modes<D, relativistic> *dest, int count) = 0;
    virtual bool eulerTick(Tick tick, SpaceTime<D> const *table, double updateSwitch) = 0;
    virtual void setRate(double x, double y, double z) = 0;
    virtual void refresh(double dt, unsigned char const *flags) = 0;
    virtual void shockNormals(unsigned char const *normals) = 0;
    virtual void beginMassFluxes(std::size_t cells, int mortars) = 0;
    virtual void exportMassFluxes(void *dest) = 0;
    virtual void sync(Modes<D, relativistic> const *all, Change<D> const *changes,
        int n, std::size_t bytes, int stage) = 0;
    virtual void saveBase() = 0;
    virtual void configureExports(int const *indices, int n) = 0;
    virtual void exportStates(Modes<D, relativistic> *states, int n) = 0;
    virtual void importStates(Modes<D, relativistic> const *states) = 0;
    virtual void importIncrement(Modes<D, relativistic> const *states, int offset,
        int n, int stage) = 0;
    virtual void correct(Modes<D, relativistic> *states, Predictor<D> const *imports,
        bool rotating) = 0;
    virtual bool limited(Modes<D, relativistic> *states, bool patch, bool collect,
        int ghostCount, int stage, bool advance,
        amr::RkRotation const *rotation, int levels, bool keepEndpoint = false) = 0;
    virtual bool subcycle(Modes<D, relativistic> *states, Tick tick,
        SpaceTime<D> const *basis, amr::RkRotation const *rk,
        amr::RotationProfile<3> const *ader, int levels) = 0;
    virtual void configureGhosts(Donors<D> const *sources, int n) = 0;
    virtual void configureMortars(MortarBasis<D> const &basis, Mortar const *faces, int n,
        MortarRow const *rows, int nr) = 0;
    virtual void select(Window step) = 0;
    virtual void saveBoundary(Modes<D, relativistic> const *base, int count, int capacity) = 0;
    virtual bool apply(Modes<D, relativistic>* states, amr::RkRotation const* rotation,
        int levels, int stage) = 0;
    virtual void predict(Modes<D, relativistic>* states, SpaceTime<D> const& basis,
        Predictor<D>* traces, int mortars, amr::RotationProfile<3> const* rotation, int levels,
        double *momentum) = 0;
    static std::unique_ptr<Device> create(
        Basis<D> const& basis, Cell<D> *cells, int count, CellMetrics const &metrics,
        Parameters parameters, bool patchShocks = false);
};

#ifndef __CUDACC__
// Successful device evaluations on this host thread, including individual RK stages.
std::size_t completedBatches() noexcept;
std::size_t completedLimits() noexcept;
std::size_t completedMortars() noexcept;

template <int D>
SpaceTime<D> const& spaceTime() {
    using A = SpaceTime<D>;
    using V = ader::Basis<D, 3, Degree::total>;
    static_assert(V::kModes == A::modes);
    // The device gathers the three possible contributions in this order.
    static_assert([] {
        for (int k = 0; k < V::kModes; ++k) {
            auto const &t = V::time[k];
            if (t.lower >= k || (t.higher >= 0 && t.higher <= k)) return false;
        }
        return true;
    }());
    static A const result = [] {
        A a{};
        for (int m = 0; m < Basis<D>::modes; ++m) {
            a.average[m] = V::average[m];
            for (int k = V::average[m]; k >= 0; k = V::time[k].higher) {
                auto const& t = V::time[k];
                a.map[k] = {m, t.power, t.lower, t.higher};
            }
        }
        for (int k = 0; k < 3; ++k) {
            std::array<double, 3> unit{};
            unit[k] = 1;
            auto const v = dgSynthesize<double, 1, 3, kSolverQuadrature>(unit);
            for (int t = 0; t < 4; ++t) {
                a.time[k][t] = v[t];
            }
        }
        for (int t = 0; t < 4; ++t) {
            std::array<double, 4> unit{};
            unit[t] = 1;
            a.weight[t] = dgAnalyze<double, 1, 3, kSolverQuadrature>(unit)[0];
        }
        // An ADER face has D coordinates, including time.
        for (int q = 0; q < Basis<D>::nodes; ++q) {
            std::array<double, Basis<D>::nodes> unit{};
            unit[q] = 1;
            auto const v = dgAnalyze<double, D, 3, kSolverQuadrature>(unit);
            for (int m = 0; m < Basis<D>::modes; ++m)
                a.projectTime[m][q] = v[m];
        }
        // At degree two each strong derivative has exactly one source per
        // lower mode. Fold P1' = P0 and P2' = 3 P1 into the projection.
        for (int q = 0; q < A::nodes; ++q) {
            std::array<double, A::nodes> unit{};
            unit[q] = 1;
            auto const modes = dgAnalyze<double, D + 1, 3, kSolverQuadrature>(unit);
            for (int d = 0; d < D; ++d) {
                for (int j = 0; j < D + 2; ++j) {
                    auto const pair = V::Table::pairs[d + 1][j];
                    a.strong[d][j][q] = modes[pair.high] / pair.slopeFactor;
                }
            }
        }
        for (int m = 0; m < A::modes; ++m) {
            std::array<double, A::modes> unit{};
            unit[m] = 1;
            auto const net = dgLegendre2Bernstein<double, D + 1, 3>(unit);
            for (int j = 0; j < A::controls; ++j) {
                a.bernstein[j][m] = net[j];
            }
        }
        return a;
    }();
    return result;
}

// Obtain each column by applying the solver's DG transforms to a unit
// vector. Keep the host's graded mode order, quadrature and normalization.
template <int D>
Basis<D> const& basis() {
    using B = Basis<D>;
    constexpr int order = 3;
    static_assert(B::modes == kModeSize<D, order>);
    static_assert(B::nodes == kNodeSize<D, order, kSolverQuadrature>);
    static_assert(B::lower == kDerivativeSize<D, order>);
    static B const result = [] {
        B b{};
        for (int m = 0; m < B::modes; ++m) {
            std::array<double, B::modes> unit{};
            unit[m] = 1;
            auto const values = dgSynthesize<double, D, order, kSolverQuadrature>(unit);
            for (int q = 0; q < B::nodes; ++q) {
                b.evaluate[m][q] = values[q];
            }
        }
        for (int q = 0; q < B::nodes; ++q) {
            std::array<double, B::nodes> unit{};
            unit[q] = 1;
            auto const x = getQuadraturePoint<double, D, order, kSolverQuadrature>(q);
            for (int d = 0; d < D; ++d) {
                b.point[d][q] = x[d];
                auto const values = dgAnalyzeDerivative<double, D, order, kSolverQuadrature>(d, unit);
                for (int j = 0; j < B::lower; ++j) {
                    b.derivative[d][j][q] = values[j];
                    b.target[d][j] = DgModeTable<double, D, order>::pairs[d][j].high;
                }
            }
        }
        for (int q = 0; q < B::faceNodes; ++q) {
            std::array<double, B::faceNodes> unit{};
            unit[q] = 1;
            auto const values = dgAnalyze<double, D - 1, order, kSolverQuadrature>(unit);
            for (int j = 0; j < B::surface; ++j) {
                b.project[j][q] = values[j];
            }
        }
        for (int d = 0; d < D; ++d) {
            for (int side = 0; side < 2; ++side) {
                auto const face = dg::toFace(d, 2 * side - 1);
                for (int q = 0; q < B::faceNodes; ++q) {
                    b.endpoint[d][side][q] = dgLobattoFaceIndex<D, order>(face, q);
                }
                for (int j = 0; j < B::surface; ++j) {
                    std::array<double, B::surface> unit{};
                    unit[j] = 1;
                    auto const values = dgLift<double, D, order>(face, unit);
                    for (int m = 0; m < B::modes; ++m) {
                        if (values[m] != 0) {
                            b.trace[d][m] = j;
                            b.lift[d][side][m] = values[m];
                        }
                    }
                }
            }
        }
        return b;
    }();
    return result;
}

template <int D, bool relativistic>
class Batch {
    friend class EulerCycle;
    using State = Modes<D, relativistic>;
    std::vector<int> offset_;
    bool complete_ = true;
    std::vector<amr::Cell> boundary_;
    // Only partitioned batches have remote strips. The same ordering applies
    // to states, ADER predictors and limiter ghosts across HPX localities.
    bool partitioned_ = false;
    std::vector<amr::Cell> exports_, remoteHistory_;
    std::vector<int> remotePatches_;
    struct Prefix {
        int cells = 0, faces = 0, boundary = 0, rows = 0, ghosts = 0;
        int imports = 0, exports = 0, history = 0;
    };
    std::array<Prefix, 15> prefix_{};
    Window step_{};
    int boundaryCount_ = 0, width_;
    std::unique_ptr<State[]> packed_;
    std::unique_ptr<Device<D, relativistic>> device_;
    // packed_ doubles as an exact mirror of input_ after a successful
    // predictor or combined RK stage. Compare bits, including signed zero.
    bool mirror_ = false, hadShocks_ = false, extended_ = false;
    int ordinal_ = -1, nextStage_ = -1, coarsest_ = -1;
    std::size_t count_ = 0;
    double dt_ = 0, gamma_ = 0, pressureSwitch_ = 0, fuShuThreshold_ = 0;
    std::unique_ptr<std::uint64_t[]> edits_;
    std::size_t editWords_ = 0;
    std::vector<unsigned char> flags_;

    // The same traversal packs a mortar and recovers its integral, without
    // keeping another permutation alongside the exchange plan.
    // Partial densities use the gas batch's fine-first cell numbering. The
    // host only packs polynomial coefficients for the existing HPX exchanges.
    int mixtureCount_ = 0;
    std::vector<double> partials_;

#include "cuda_hydro_batch_mixture.ipp"
#include "cuda_hydro_batch_cycle.ipp"
#include "cuda_hydro_batch_advance.ipp"

private:

    auto mortarIndex(bool subcycle) const {
        std::array<int, 15> next{};
        for (int l = 0; l < 14; ++l)
            next[l] = prefix_[l + 1].faces;
        return [next, subcycle](int left, int right) mutable {
            return next[subcycle ? std::max(left, right) : 0]++;
        };
    }

#include "cuda_hydro_ader_pack.ipp"

    std::size_t limitedStorageBytes() const {
        auto bytes = limitedBytes<D, relativistic>(count_, !relativistic);
        if (!relativistic && coarsest_ >= 0 && !partitioned_) {
            // Up to two RK momentum means per direction. Each pair of
            // waiting energy terms replaces a whole omitted endpoint cell.
            bytes += count_ * 2 * D * sizeof(double);
        }
        return bytes;
    }

    void reserveLimited() {
        if (extended_)
            return;
        auto const bytes = limitedStorageBytes();
        if (bytes <= (count_ + prefix_[0].imports) * sizeof(State)) {
            extended_ = true;
            return;
        }
        auto next = std::make_unique_for_overwrite<State[]>((bytes + sizeof(State) - 1) / sizeof(State));
        if (mirror_)
            std::memcpy(next.get(), packed_.get(), std::size_t(step_.active) * sizeof(State));
        packed_ = std::move(next);
        extended_ = true;
    }

public:
    static constexpr bool exportsMomentumMeans = true;

#include "cuda_hydro_batch_layout.ipp"

    explicit operator bool() const { return bool(device_); }

    bool closedStencil() const {
        return !partitioned_ && step_.start < 0 && complete_;
    }

    void select(int start, int finish) {
        if (start < 0 || finish < 0 || start >= int(prefix_.size()) || finish >= int(prefix_.size()))
            throw std::out_of_range("Invalid CUDA AMR tick");
        auto const &active = prefix_[start];
        // A successful local endpoint mirrors precisely the prefix that
        // starts next. Other selections require a complete upload.
        mirror_ = mirror_ && !partitioned_ && step_.active == active.cells;
        step_ = {active.cells, prefix_[finish].cells, active.faces, start, active.rows};
        if (partitioned_) {
            step_.owned = int(count_);
            step_.imports = active.imports;
        }
        boundaryCount_ = active.boundary;
        device_->select(step_);
    }

    std::size_t ownedCells() const { return count_; }
    int importedCells() const { return prefix_[0].imports; }
    bool waitingOnly() const { return !step_.active && step_.faces; }

    // A single register spans every tick of a hierarchy attempt. A remote
    // left state can supply a same-level flux to a locally owned right cell.
    void beginMassFluxes(bool active) {
        device_->beginMassFluxes(active ? count_ + importedCells() : 0,
            active ? prefix_[0].faces : 0);
    }

    // Call after consuming the endpoint limiter losses. Reuse the host
    // staging area and keep the resident mirror when its tail has room.
    void exportMassFluxes(auto &grids, auto const &layout, auto const &interfaces,
        std::span<double> integrals, auto const &flux, bool subcycle) {
        auto const stride = count_ + importedCells();
        auto const bytes = (D * stride + prefix_[0].faces) * sizeof(double);
        auto const states = extended_ ?
            (limitedBytes<D, relativistic>(count_, !relativistic) + sizeof(State) - 1) /
                sizeof(State) : 0;
        auto storage = std::as_writable_bytes(std::span(packed_.get(), std::max(states, stride)));
        if (storage.size() < bytes || integrals.size() != interfaces.size())
            throw std::length_error("Invalid CUDA hydro mass flux storage");
        if (mirror_ && storage.size() - count_ * sizeof(State) >= bytes)
            storage = storage.subspan(count_ * sizeof(State));
        else
            mirror_ = false;
        device_->exportMassFluxes(storage.data());
        for (std::size_t p = 0; p < layout.size(); ++p) {
            if (offset_[p] < 0 || std::size_t(offset_[p]) >= count_) continue;
            auto const size = layout[p].box.volume() * sizeof(double);
            for (int d = 0; d < D; ++d)
                std::memcpy(flux(grids[p], d),
                    storage.data() + (d * stride + offset_[p]) * sizeof(double), size);
        }
        auto index = mortarIndex(subcycle);
        for (std::size_t k = 0; k < interfaces.size(); ++k) {
            auto const &[left, right, axis, half] = interfaces[k];
            if (offset_[left.patch] < 0 || offset_[right.patch] < 0) continue;
            auto const level = layout[left.patch].level;
            if (half < 0) {
                auto const i = offset_[left.patch] + left.index;
                auto const j = axis * stride + i;
                std::memcpy(&integrals[k], storage.data() + j * sizeof(double), sizeof(double));
                // Interior planes store dt F / h. Patch seams use dt F,
                // and must not also appear as interior cell transfers.
                integrals[k] *= 1.0 / (width_ << level);
                if (std::size_t(i) < count_) flux(grids[left.patch], axis)[left.index] = 0;
            } else {
                auto const j = D * stride + index(level, layout[right.patch].level);
                std::memcpy(&integrals[k], storage.data() + j * sizeof(double), sizeof(double));
            }
        }
    }

    // A partition receives the owner's shock normals in the trace exchange.
    // Upload only the two active prefixes. A waiting parent's bits remain
    // resident, even when no local cell advances on a fine tick.
    void shockNormals(auto const &grids) requires(!relativistic) {
        bool any = false;
        for (std::size_t p = 0; p < grids.size(); ++p) {
            int const i = offset_[p];
            int const slot = i < step_.owned ? i : step_.active + (i - step_.owned);
            if (i < 0 || (i >= step_.active && i < step_.owned) ||
                slot >= step_.active + step_.imports) continue;
            auto const &mask = grids[p].shockFlags();
            if (mask.empty()) continue;
            if (!any) flags_.assign(step_.active + step_.imports, 0);
            any = true;
            std::copy(mask.begin(), mask.end(), flags_.begin() + slot);
        }
        if (any || !flags_.empty()) device_->shockNormals(any ? flags_.data() : nullptr);
        if (!any && step_.active == step_.owned && step_.imports == prefix_[0].imports)
            flags_.clear();
    }

    // ExchangePlan already maps a remote patch to a compact donor strip.
    // Only the active part is transferred. Waiting parent histories and
    // predictors must survive until their second fine step.
    void importStates(auto const &grids) {
        if (!step_.imports) return;
        for (int p : remotePatches_) {
            if (offset_[p] >= step_.owned + step_.imports) break;
            auto const &fields = grids[p].state();
            for (std::size_t i = 0; i < fields[0][0].size(); ++i)
                for (int f = 0; f < State::fields; ++f)
                    for (int m = 0; m < Basis<D>::modes; ++m)
                        packed_[offset_[p] + i].value[f][m] = fields[f][m][i];
        }
        device_->importStates(packed_.get() + count_);
    }

    void importHistory(auto const &grids, auto const &values, int stage) {
        int const n = prefix_[step_.start].history;
        if (!n) return;
        auto *buffer = packed_.get() + count_;
        for (int j = 0; j < n; ++j) {
            auto const [p, i] = remoteHistory_[j];
            auto const &fields = values(grids[p]);
            for (int f = 0; f < State::fields; ++f)
                for (int m = 0; m < Basis<D>::modes; ++m)
                    buffer[j].value[f][m] = fields[f][m][i];
        }
        device_->importIncrement(buffer, int(boundary_.size()), n, stage);
    }

    // The next exchange must carry limited states, including any final
    // positivity scaling. Leave all interior modes on the device.
    void exportStates(auto &grids, auto const &state) {
        int const n = prefix_[std::max(0, step_.start)].exports;
        if (!n) return;
        mirror_ = false;
        device_->exportStates(packed_.get(), n);
        for (int j = 0; j < n; ++j) {
            auto const [p, i] = exports_[j];
            auto &fields = state(grids[p]);
            for (int f = 0; f < State::fields; ++f)
                for (int m = 0; m < Basis<D>::modes; ++m)
                    fields[f][m][i] = packed_[j].value[f][m];
        }
    }

    // Capture the unlimited RK input before the host limiter changes it.
    // K0 and K1 are recorded directly by the device lift.
    void saveBoundary(auto const &grids) {
        mirror_ = false;
        for (int j = 0; j < boundaryCount_; ++j) {
            auto const [p, i] = boundary_[j];
            auto const &fields = grids[p].state();
            for (int f = 0; f < State::fields; ++f)
                for (int m = 0; m < Basis<D>::modes; ++m)
                    packed_[j].value[f][m] = fields[f][m][i];
        }
        device_->saveBoundary(packed_.get(), boundaryCount_,
            int(boundary_.size() + remoteHistory_.size()));
    }

    void setRate(Options::Grid::Omega omega) {
        if constexpr (D == 3)
            device_->setRate(omega.x, omega.y, omega.z);
    }

    bool compatible(int coarsest = -1) const {
        auto const &o = getOptions().hydro;
        return coarsest_ == coarsest && ordinal_ == deviceIndex() && gamma_ == o.gamma &&
            pressureSwitch_ == o.dualEnergy.pressureSwitch &&
            (relativistic || fuShuThreshold_ == o.fuShuThreshold);
    }

    void refresh(double dt, TransverseShocks<D> const *shocks = nullptr) {
        bool active = false;
        if (shocks) {
            flags_.resize(count_);
            for (std::size_t i = 0; i < count_; ++i) {
                unsigned char mask = 0;
                for (int d = 0; d < D; ++d)
                    if (shocks->template face<double>(i, d))
                        mask |= 1u << d;
                flags_[i] = mask;
                active |= mask != 0;
            }
        }
        if (dt != dt_ || active || hadShocks_) {
            device_->refresh(dt, active ? flags_.data() : nullptr);
            dt_ = dt;
            hadShocks_ = active;
        }
    }

    void pack(auto& grids, bool alreadyLimited, int stage = -1, bool entropyOnly = false) {
        bool sparse = mirror_;
        // Only the entropy tracer can change on the host between two
        // internal ADER ticks. Always rescan on entry, including retries.
        int const firstField = entropyOnly && sparse ? State::fields - 1 : 0;
        mirror_ = false;
        // Grow compact cell descriptors down and literals up from a
        // common boundary. The resulting packet needs a single transfer.
        using Mask = typename Change<D>::Mask;
        constexpr int modes = Basis<D>::modes;
        constexpr int width = State::fields * modes;
        constexpr int header = sizeof(Change<D>) / sizeof(std::uint64_t);
        static_assert(width <= 8 * sizeof(Mask) && sizeof(Change<D>) == 8 * header);
        auto const split = count_ * header;
        auto const capacity = count_ * (width - header);
        std::size_t literals = 0;
        int n = 0;
        for (std::size_t p = 0; p < grids.size(); ++p) {
            if (offset_[p] < 0 || offset_[p] >= step_.active) {
                continue;
            }
            auto& grid = grids[p];
            if (!alreadyLimited) {
                grid.enforceRealizability();
            }
            auto const& fields = grid.state();
            auto* out = packed_.get() + offset_[p];
            for (std::size_t i = 0; i < fields[0][0].size(); ++i) {
                Mask changed = 0, nonzero = 0;
                auto const offset = literals;
                for (int f = firstField; f < State::fields; ++f) {
                    double row[modes];
                    for (int m = 0; m < modes; ++m)
                        row[m] = fields[f][m][i];
                    auto &saved = out[i].value[f];
                    if (sparse) {
                        if (!std::memcmp(row, saved, sizeof(row)))
                            continue;
                        reserveEdits(count_ * width);
                        for (int m = 0; m < modes; ++m) {
                            auto const value = std::bit_cast<std::uint64_t>(row[m]);
                            if (value == std::bit_cast<std::uint64_t>(saved[m]))
                                continue;
                            Mask const bit = Mask(1) << (f * modes + m);
                            changed |= bit;
                            // A limiter often zeros many high modes. Positive
                            // zero needs only a bit. Preserve -0 as a literal.
                            if (value) {
                                if (literals >= capacity ||
                                    literals >= std::numeric_limits<std::uint32_t>::max()) {
                                    sparse = false;
                                    break;
                                }
                                nonzero |= bit;
                                edits_[split + literals++] = value;
                            }
                        }
                    }
                    std::memcpy(saved, row, sizeof(row));
                }
                if (sparse && changed) {
                    Change<D> const edit{offset_[p] + int(i), std::uint32_t(offset), changed, nonzero};
                    ++n;
                    std::memcpy(edits_.get() + split - std::size_t(n) * header, &edit, sizeof(edit));
                }
            }
        }
        auto const words = std::size_t(n) * header;
        // A subcycle's inactive suffix may contain pending increments
        // or polynomials. Never stage a correction packet over them.
        if (words + literals > std::size_t(step_.active) * width)
            sparse = false;
        auto const *packet = sparse && n ?
            reinterpret_cast<Change<D> const *>(edits_.get() + split - words) : nullptr;
        device_->sync(sparse ? nullptr : packed_.get(), packet, sparse ? n : 0,
            (words + literals) * sizeof(std::uint64_t), stage);
    }

    // Save the original, unlimited state for SSPRK. The limiter may edit
    // the input before the first derivative, including after a retry.
    void begin(auto &grids) {
        pack(grids, true);
        device_->saveBase();
        mirror_ = true;
        nextStage_ = 0;
    }

    // On one owner the entire tick can run without publishing stage
    // states. Return the finishing prefix, plus only the data required by
    // the host's ordered drift reduction and entropy stencil.
    template <bool ader>
    bool subcycle(auto &grids, auto const &state, int finish, bool drift,
        std::span<std::conditional_t<ader, amr::RotationProfile<3>, amr::RkRotation> const> rotation,
        auto const &addDrift, auto const &saveEnergy) {
        static_assert(!ader || !relativistic);
        if (partitioned_ || step_.start < 0 || prefix_.at(finish).cells != step_.finishing)
            throw std::logic_error("Invalid local CUDA hydro tick");
        reserveLimited();
        Tick const tick{prefix_[step_.start].ghosts, prefix_[finish].ghosts, boundaryCount_,
            std::min(boundaryCount_, prefix_[finish].boundary), drift && !relativistic,
            step_.start == coarsest_};
        // SRHD has no intermediate entropy update or moment projection.
        // Each finished prefix is already the next tick's exact input.
        bool const publish = !relativistic || finish == coarsest_;
        if constexpr (ader) {
            if (step_.active >= 4096 && grids.size() > 1)
                packAder(grids, tick.first);
            else
                pack(grids, true, -1, !tick.first);
        } else if (!relativistic || tick.first) {
            pack(grids, true);
        }
        SpaceTime<D> const *table = nullptr;
        amr::RkRotation const *rk = nullptr;
        amr::RotationProfile<3> const *profiles = nullptr;
        if constexpr (ader) {
            table = &spaceTime<D>();
            profiles = rotation.data();
        } else {
            rk = rotation.data();
        }
        if (!device_->subcycle(publish ? packed_.get() : nullptr, tick, table, rk,
                profiles, int(rotation.size())))
            return false;
        if constexpr (!relativistic) {
            auto const *tail = reinterpret_cast<unsigned char const *>(packed_.get()) +
                limitedBytes<D, false>(step_.finishing, true) - sizeof(int);
            auto const read = [&](std::size_t index) {
                double value;
                std::memcpy(&value, tail + index * sizeof(double), sizeof(double));
                return value;
            };
            // Reuse the old active mean rows before unpacking the new
            // endpoints. The same host sum sees the same cells in order.
            if (tick.drift) {
                for (int s = 0; s < (ader ? 1 : 2); ++s) {
                    endpointPatches<ader>(grids.size(), [&](std::size_t p) {
                        if (offset_[p] < 0 || offset_[p] >= step_.active) return;
                        auto &fields = state(grids[p]);
                        auto const first = std::size_t(s) * step_.active + offset_[p];
                        for (int d = 0; d < D; ++d)
                            for (std::size_t i = 0; i < fields[d][0].size(); ++i)
                                fields[d][0][i] = read((first + i) * D + d);
                        addDrift(p, s + 1, fields);
                    });
                }
            }
            auto index = tick.means(step_.active, D, ader);
            for (int j = tick.firstWaiting; j < tick.boundary; ++j) {
                auto const [p, i] = boundary_[j];
                saveEnergy(p, i, read(index), read(index + 1));
                index += 2;
            }
        }
        select(finish, finish);
        if (publish) {
            unpack<ader>(grids, state);
            mirror_ = true;
        }
        return true;
    }

    // Try a closed three-stage step or one halo-assisted limiter pass.
    // Rejection invalidates the mirror and leaves every grid untouched.
    bool limited(auto &grids, auto const &state, Limiter kind, bool patch, bool collect,
        bool advance, std::span<amr::RkRotation const> rotation = {}, int stage = -1) {
        if (!device_ || !complete_ || (advance && !closedStencil()) ||
            (advance && !relativistic && !patch && prefix_[0].ghosts) ||
            (stage >= 0 && (advance || collect || stage > 2)) ||
            (kind == Limiter::component) != relativistic || (relativistic && collect))
            return false;
        if (stage >= 0 && step_.start < 0 && stage != nextStage_)
            throw std::logic_error("Invalid CUDA SSPRK3 limiter sequence");
        if (stage < 0)
            reserveLimited();
        int const ghosts = prefix_[std::max(0, step_.start)].ghosts;
        if (advance) nextStage_ = -1;
        pack(grids, true, step_.start < 0 ? stage : -1);
        if (partitioned_) importStates(grids);
        if (advance && !relativistic && !patch)
            hadShocks_ = true;
        if (!device_->limited(stage < 0 ? packed_.get() : nullptr, patch, collect,
                ghosts, stage, advance, rotation.data(), int(rotation.size())))
            return false;
        if (stage >= 0) {
            if (partitioned_) exportStates(grids, state);
            return true;    // the derivative consumes the limited prefix directly
        }
        mirror_ = step_.start < 0 && !partitioned_;
        unpack(grids, state);
        return true;
    }

    LimiterLoss<D> loss(std::size_t patch, std::size_t i) const requires(!relativistic) {
        LimiterLoss<D> data;
        auto const *tail = reinterpret_cast<unsigned char const *>(packed_.get() + step_.active);
        std::memcpy(&data, tail + (offset_[patch] + i) * sizeof(data), sizeof(data));
        return data;
    }

    void applyLimited(auto &grids, auto const &target, int stage,
        std::span<amr::RkRotation const> rotation) {
        if (partitioned_) importStates(grids);
        if (!device_->apply(packed_.get(), rotation.data(), int(rotation.size()), stage)) {
            using Grid = std::remove_reference_t<decltype(grids[0])>;
            throw typename Grid::InvalidMean();
        }
        if (step_.start < 0) {
            mirror_ = true;
            nextStage_ = stage == 2 ? -1 : stage + 1;
        }
        unpack(grids, target, stage == 2);
    }

    void advanceStage(auto &grids, auto const &state, int stage,
        std::span<amr::RkRotation const> rotation = {}) {
        if (stage != nextStage_ || stage < 0 || stage > 2)
            throw std::logic_error("Invalid CUDA SSPRK3 stage sequence");
        nextStage_ = -1;
        pack(grids, true, stage);
        if (partitioned_) importStates(grids);
        else if (mixtureCount_) device_->prepareMixture(stage);
        if (!device_->apply(packed_.get(), rotation.data(), int(rotation.size()), stage))
            throw std::logic_error("Unexpected prediction in synchronized CUDA batch");
        mirror_ = true;
        unpack(grids, state);
        nextStage_ = stage == 2 ? -1 : stage + 1;
    }

    template <bool subcycledAder>
    void endpointPatches(std::size_t size, auto const &visit) const {
        // Each host patch owns its output and its reduction. Keep short
        // prefixes serial to avoid scheduling more tasks than useful rows.
        if (subcycledAder && step_.active >= 4096) {
            amr::forPatches(size, visit);
        } else {
            for (std::size_t p = 0; p < size; ++p) visit(p);
        }
    }

    template <bool subcycledAder = false>
    void unpack(auto& grids, auto const& stage, bool finishing = false) {
        endpointPatches<subcycledAder>(grids.size(), [&](std::size_t p) {
            if (offset_[p] < 0 || offset_[p] >= (finishing ? step_.finishing : step_.active)) {
                return;
            }
            auto& fields = stage(grids[p]);
            auto const* in = packed_.get() + offset_[p];
            for (std::size_t i = 0; i < fields[0][0].size(); ++i) {
                for (int f = 0; f < State::fields; ++f) {
                    for (int m = 0; m < Basis<D>::modes; ++m) {
                        fields[f][m][i] = in[i].value[f][m];
                    }
                }
            }
        });
    }

    void derivative(auto& grids, auto const& stage, bool alreadyLimited = false,
        std::span<amr::RkRotation const> rotation = {}, int stageIndex = 0) {
        pack(grids, alreadyLimited);
        if (partitioned_) importStates(grids);
        else if (mixtureCount_) device_->prepareMixture(stageIndex);
        if (!device_->apply(packed_.get(), rotation.data(), int(rotation.size()), stageIndex)) {
            using Grid = std::remove_reference_t<decltype(grids[0])>;
            throw typename Grid::InvalidMean();
        }
        unpack(grids, stage, stageIndex == 2);
    }

    // Return true only when the corrector and endpoint limiter both ran.
    // On rejection the caller receives the original unlimited corrector.
    bool predict(auto& grids, auto const& update, auto const& polynomial,
        std::span<amr::RotationProfile<3> const> rotation = {},
        bool exportMomentum = true, AderEndpoint endpoint = AderEndpoint::host) requires(!relativistic) {
        bool const close = endpoint != AderEndpoint::host && closedStencil();
        if (close)
            reserveLimited();
        pack(grids, true);
        auto traces = std::make_unique_for_overwrite<Predictor<D>[]>(boundaryCount_);
        std::unique_ptr<double[]> momentum;
        if (exportMomentum)
            momentum = std::make_unique_for_overwrite<double[]>(step_.active * std::size_t(D));
        device_->predict(close ? nullptr : packed_.get(), spaceTime<D>(), traces.get(), boundaryCount_,
            rotation.data(), int(rotation.size()), momentum.get());
        bool const limited = close && device_->limited(packed_.get(), endpoint == AderEndpoint::patch,
            true, prefix_[0].ghosts, -1, false, nullptr, 0);
        mirror_ = !partitioned_ && step_.start < 0;
        if (!partitioned_) unpack(grids, update, true);
        // Stationary drift correction consumes only these D space-time
        // means. Only the subcycled limiter needs parent polynomials.
        if (momentum) {
            for (std::size_t p = 0; p < grids.size(); ++p) {
                if (offset_[p] < 0 || offset_[p] >= step_.active)
                    continue;
                auto &q = polynomial(grids[p]);
                for (int d = 0; d < D; ++d)
                    for (std::size_t i = 0; i < q[d][0].size(); ++i)
                        q[d][0][i] = momentum[(offset_[p] + i) * D + d];
            }
        }
        for (int j = 0; j < boundaryCount_; ++j) {
            auto const [p, i] = boundary_[j];
            auto& q = polynomial(grids[p]);
            for (int f = 0; f < State::fields; ++f) {
                for (int m = 0; m < SpaceTime<D>::modes; ++m) {
                    q[f][m][i] = traces[j].value[f][m];
                }
            }
        }
        return limited;
    }

    // ADER's local predictor precedes the peer exchange. The shared
    // space-time flux and both lifts can run once all traces are present.
    void correct(auto &grids, auto const &update, auto const &polynomial,
        bool rotating) requires(!relativistic) {
        auto remote = std::make_unique_for_overwrite<Predictor<D>[]>(step_.imports);
        for (int p : remotePatches_) {
            int const first = offset_[p] - step_.owned;
            if (first >= step_.imports) break;
            auto const &q = polynomial(grids[p]);
            for (std::size_t i = 0; i < q[0][0].size(); ++i)
                for (int f = 0; f < State::fields; ++f)
                    for (int k = 0; k < SpaceTime<D>::modes; ++k)
                        remote[first + i].value[f][k] = q[f][k][i];
        }
        device_->correct(packed_.get(), remote.get(), rotating);
        unpack(grids, update, true);
        mirror_ = step_.start < 0;
    }
};

// Only use with an owner that invalidates its cache when topology, cell
// dimensions or solver change. Rotation rates are launch parameters.
// Recheck runtime backend selection before taking this path.
template <int D, bool sr>
Batch<D, sr> &resident(Cache<D, sr> &cache, auto const &layout, auto const &interfaces,
    int width, Options::Grid::Omega omega, bool hllc, double dt, double h = 0,
    TransverseShocks<D> const *shocks = nullptr,
    std::span<typename amr::ExchangePlanD<D>::Halo const> halos = {},
    bool ader = false, amr::distributed::Partition<D> const *partition = nullptr, int species = 0) {
    if (!cache.batch || !cache.batch->compatible()) {
        cache.batch.reset();
        cache.batch = std::make_shared<Batch<D, sr>>(layout, interfaces, -1, width,
            omega, hllc, [dt](int) { return dt; }, h, shocks, halos, false, ader, partition, species);
    } else {
        cache.batch->setRate(omega);
        cache.batch->refresh(dt, shocks);
    }
    return *cache.batch;
}

template <int D, class Gas, bool sr>
Batch<D, sr> &uniformBatch(Cache<D, sr> &cache, int width, double dt, double h,
    TransverseShocks<D> const *shocks = nullptr, int species = 0) {
    std::array const layout{amr::PatchBox<D>{0, amr::Region<D>(width)}};
    return resident<D, sr>(cache, layout, std::span<amr::Interface const>{}, width, {},
        !std::is_same_v<Gas, SRHDStateHLL<double, D>>, dt, h, shocks, {}, false, nullptr, species);
}

template <int D, class Gas>
inline constexpr bool uniformSupported = ((D == 2 || D == 3) &&
    std::is_same_v<Gas, EulerStateHLLC<double, D>>) ||
    (D == 2 && (std::is_same_v<Gas, SRHDStateHLL<double, 2>> ||
                   std::is_same_v<Gas, SRHDStateHLLC<double, 2>>));

#endif

}    // namespace astro_cuda::hydro
