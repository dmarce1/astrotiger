// Batch the active patches. Mixed-level predictor/reflux faces stay with
// the host so their corrections use exactly the same subcycling schedule.
#pragma once

#include <cstddef>
#include <cstdint>
#include <memory>
#include <type_traits>
#ifndef __CUDACC__
#include <array>
#include <bit>
#include <cstring>
#include <limits>
#include <span>
#include <stdexcept>
#include <vector>
#endif

#include "amr_rotation.hpp"
#ifndef __CUDACC__
#include "ader.hpp"
#include "amr_exchange.hpp"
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

template <int D>
struct Cell {
    int low[D], high[D];    // -1 at a mortar
    unsigned short transverse;    // uniform-grid HLLC face flags
    unsigned short rotationSlot;    // active level relative to the first, zero if synchronized
    int mortar;             // compact output slot for host ADER traces
    double scale, h;
    double center[D];
};

struct Parameters {
    double gamma, pressureSwitch;
    double omega[3];
    bool moving, hllc;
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
    double strong[D][D + 2][nodes];
    double bernstein[controls][modes];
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

// The same topology, basis and storage serve all three SSPRK stages.
template <int D, bool relativistic>
struct Device {
    virtual ~Device() = default;
    virtual void setRate(double x, double y, double z) = 0;
    virtual void refresh(double dt, unsigned char const *flags) = 0;
    virtual void sync(Modes<D, relativistic> const *all, Change<D> const *changes,
        int n, std::size_t bytes, int stage) = 0;
    virtual void saveBase() = 0;
    virtual void apply(Modes<D, relativistic>* states, amr::RkRotation const* rotation,
        int levels, int stage) = 0;
    virtual void predict(Modes<D, relativistic>* states, SpaceTime<D> const& basis,
        Predictor<D>* traces, int mortars, amr::RotationProfile<3> const* rotation, int levels,
        double *momentum) = 0;
    static std::unique_ptr<Device> create(
        Basis<D> const& basis, Cell<D> const* cells, int count, Parameters parameters);
};

#ifndef __CUDACC__
// Successful device evaluations on this host thread, including individual RK stages.
std::size_t completedBatches() noexcept;

template <int D>
SpaceTime<D> const& spaceTime() {
    using A = SpaceTime<D>;
    using V = ader::Basis<D, 3, Degree::total>;
    static_assert(V::kModes == A::modes);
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
    using State = Modes<D, relativistic>;
    std::vector<int> offset_;
    std::vector<amr::Cell> mortars_;
    std::unique_ptr<State[]> packed_;
    std::unique_ptr<Device<D, relativistic>> device_;
    // packed_ doubles as an exact mirror of input_ after a successful
    // predictor or combined RK stage. Compare bits, including signed zero.
    bool mirror_ = false, hadShocks_ = false;
    int ordinal_ = -1, nextStage_ = -1;
    std::size_t count_ = 0;
    double dt_ = 0, gamma_ = 0, pressureSwitch_ = 0;
    std::unique_ptr<std::uint64_t[]> edits_;
    std::vector<unsigned char> flags_;

public:
    static constexpr bool exportsMomentumMeans = true;

    Batch(auto const& layout, auto const& interfaces, int start, int width,
        Options::Grid::Omega omega, bool hllc, auto const& stepSize,
        double uniformSpacing = 0, TransverseShocks<D> const* shocks = nullptr,
        std::span<typename amr::ExchangePlanD<D>::Halo const> aderHalos = {}) {
        std::size_t count = 0;
        for (auto const& patch : layout) {
            if (patch.level >= start) {
                count += patch.box.volume();
            }
        }
        if (count > std::numeric_limits<int>::max() || !enabled(count)) {
            return;
        }
        auto const& options = getOptions().hydro;
        count_ = count;
        ordinal_ = deviceIndex();
        gamma_ = options.gamma;
        pressureSwitch_ = options.dualEnergy.pressureSwitch;
        Parameters const params{relativistic ? options.gamma : EulerStateHLLC<double, D>::kGamma,
            options.dualEnergy.pressureSwitch, {omega.x, omega.y, omega.z}, omega.rotating(), hllc};
        std::vector<Cell<D>> cells(count);
        offset_.resize(layout.size(), -1);
        int next = 0;
        for (std::size_t p = 0; p < layout.size(); ++p) {
            auto const& [level, box] = layout[p];
            if (level < start) {
                continue;
            }
            offset_[p] = next;
            double const h = uniformSpacing ? uniformSpacing : 1.0 / (width << level);
            dt_ = stepSize(level);
            double const scale = 2 * dt_ / h;
            auto const strides = box.strides();
            forEach(box, [&](auto const& x) {
                int const i = offset_[p] + int(box.flatten(x));
                auto& cell = cells[i];
                for (int d = 0; d < D; ++d) {
                    int const seam = uniformSpacing ? int((width - 1) * strides[d]) : 0;
                    cell.low[d] = x[d] > box.lowerBound(d) ? i - strides[d]
                        : uniformSpacing ? i + seam : -1;
                    cell.high[d] = x[d] + 1 < box.upperBound(d) ? i + strides[d]
                        : uniformSpacing ? i - seam : -1;
                    if (shocks && shocks->template face<double>(i, d)) {
                        cell.transverse |= 1u << d;
                        hadShocks_ = true;
                    }
                }
                cell.scale = scale;
                cell.h = h;
                if constexpr (D == 3) {
                    cell.rotationSlot = start < 0 ? 0 : level - start;
                    for (int d = 0; d < 3; ++d)
                        cell.center[d] = (x[d] + 0.5) * h - 0.5;
                }
            });
            next += int(box.volume());
        }
        for (auto const& face : interfaces) {
            if (face.half < 0 && offset_[face.left.patch] >= 0) {
                int const l = offset_[face.left.patch] + face.left.index;
                int const r = offset_[face.right.patch] + face.right.index;
                cells[l].high[face.axis] = r;
                cells[r].low[face.axis] = l;
            }
        }
        if (!aderHalos.empty()) {
            // The entropy stencil can also request a waiting coarse cell
            // across a fine edge or corner, without sharing a face.
            for (std::size_t p = 0; p < layout.size(); ++p) {
                for (auto const& g : aderHalos[p].corners) {
                    auto const [q, i] = g.donors[0];
                    if (offset_[q] >= 0 && layout[q].level < layout[p].level) {
                        cells[offset_[q] + i].mortar = -1;
                    }
                }
            }
            // Export each needed polynomial once even at mortar intersections.
            for (int p = 0; p < int(layout.size()); ++p) {
                if (offset_[p] < 0) continue;
                for (int i = 0; i < layout[p].box.volume(); ++i) {
                    auto& c = cells[offset_[p] + i];
                    for (int d = 0; d < D; ++d) {
                        if (c.mortar || c.low[d] < 0 || c.high[d] < 0) {
                            mortars_.push_back({p, i});
                            c.mortar = int(mortars_.size());
                            break;
                        }
                    }
                }
            }
        }
        device_ = Device<D, relativistic>::create(basis<D>(), cells.data(), int(count), params);
        packed_ = std::make_unique_for_overwrite<State[]>(count);
    }

    explicit operator bool() const { return bool(device_); }

    void setRate(Options::Grid::Omega omega) {
        if constexpr (D == 3)
            device_->setRate(omega.x, omega.y, omega.z);
    }

    bool compatible() const {
        auto const &o = getOptions().hydro;
        return ordinal_ == deviceIndex() && gamma_ == o.gamma &&
            pressureSwitch_ == o.dualEnergy.pressureSwitch;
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

    void pack(auto& grids, bool alreadyLimited, int stage = -1) {
        bool sparse = mirror_;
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
            if (offset_[p] < 0) {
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
                for (int f = 0; f < State::fields; ++f) {
                    double row[modes];
                    for (int m = 0; m < modes; ++m)
                        row[m] = fields[f][m][i];
                    auto &saved = out[i].value[f];
                    if (sparse) {
                        if (!std::memcmp(row, saved, sizeof(row)))
                            continue;
                        if (!edits_)
                            edits_ = std::make_unique_for_overwrite<std::uint64_t[]>(count_ * width);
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

    void advanceStage(auto &grids, auto const &state, int stage,
        std::span<amr::RkRotation const> rotation = {}) {
        if (stage != nextStage_ || stage < 0 || stage > 2)
            throw std::logic_error("Invalid CUDA SSPRK3 stage sequence");
        nextStage_ = -1;
        pack(grids, true, stage);
        device_->apply(packed_.get(), rotation.data(), int(rotation.size()), stage);
        mirror_ = true;
        unpack(grids, state);
        nextStage_ = stage == 2 ? -1 : stage + 1;
    }

    void unpack(auto& grids, auto const& stage) {
        for (std::size_t p = 0; p < grids.size(); ++p) {
            if (offset_[p] < 0) {
                continue;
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
        }
    }

    void derivative(auto& grids, auto const& stage, bool alreadyLimited = false,
        std::span<amr::RkRotation const> rotation = {}, int stageIndex = 0) {
        pack(grids, alreadyLimited);
        device_->apply(packed_.get(), rotation.data(), int(rotation.size()), stageIndex);
        unpack(grids, stage);
    }

    void predict(auto& grids, auto const& update, auto const& polynomial,
        std::span<amr::RotationProfile<3> const> rotation = {},
        bool exportMomentum = true) requires(!relativistic) {
        pack(grids, true);
        auto traces = std::make_unique_for_overwrite<Predictor<D>[]>(mortars_.size());
        std::unique_ptr<double[]> momentum;
        if (exportMomentum)
            momentum = std::make_unique_for_overwrite<double[]>(count_ * D);
        device_->predict(packed_.get(), spaceTime<D>(), traces.get(), int(mortars_.size()),
            rotation.data(), int(rotation.size()), momentum.get());
        mirror_ = true;
        unpack(grids, update);
        // Stationary drift correction consumes only these D space-time
        // means. Export full polynomials only at coarse/fine boundaries.
        if (momentum) {
            for (std::size_t p = 0; p < grids.size(); ++p) {
                if (offset_[p] < 0)
                    continue;
                auto &q = polynomial(grids[p]);
                for (int d = 0; d < D; ++d)
                    for (std::size_t i = 0; i < q[d][0].size(); ++i)
                        q[d][0][i] = momentum[(offset_[p] + i) * D + d];
            }
        }
        for (std::size_t j = 0; j < mortars_.size(); ++j) {
            auto const [p, i] = mortars_[j];
            auto& q = polynomial(grids[p]);
            for (int f = 0; f < State::fields; ++f) {
                for (int m = 0; m < SpaceTime<D>::modes; ++m) {
                    q[f][m][i] = traces[j].value[f][m];
                }
            }
        }
    }
};

// Only use with an owner that invalidates its cache when topology, cell
// dimensions or solver change. Rotation rates are launch parameters.
// Recheck runtime backend selection before taking this path.
template <int D, bool sr>
Batch<D, sr> &resident(Cache<D, sr> &cache, auto const &layout, auto const &interfaces,
    int width, Options::Grid::Omega omega, bool hllc, double dt, double h = 0,
    TransverseShocks<D> const *shocks = nullptr,
    std::span<typename amr::ExchangePlanD<D>::Halo const> halos = {}) {
    if (!cache.batch || !cache.batch->compatible()) {
        cache.batch.reset();
        cache.batch = std::make_shared<Batch<D, sr>>(layout, interfaces, -1, width,
            omega, hllc, [dt](int) { return dt; }, h, shocks, halos);
    } else {
        cache.batch->setRate(omega);
        cache.batch->refresh(dt, shocks);
    }
    return *cache.batch;
}

template <int D, class Gas, bool sr>
Batch<D, sr> &uniformBatch(Cache<D, sr> &cache, int width, double dt, double h,
    TransverseShocks<D> const *shocks = nullptr) {
    std::array const layout{amr::PatchBox<D>{0, amr::Region<D>(width)}};
    return resident(cache, layout, std::span<amr::Interface const>{}, width, {},
        !std::is_same_v<Gas, SRHDStateHLL<double, D>>, dt, h, shocks);
}

template <int D, class Gas>
inline constexpr bool uniformSupported = ((D == 2 || D == 3) &&
    std::is_same_v<Gas, EulerStateHLLC<double, D>>) ||
    (D == 2 && (std::is_same_v<Gas, SRHDStateHLL<double, 2>> ||
                   std::is_same_v<Gas, SRHDStateHLLC<double, 2>>));

#endif

}    // namespace astro_cuda::hydro
