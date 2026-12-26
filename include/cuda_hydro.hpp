// Batch the active patches. Mixed-level predictor/reflux faces stay with
// the host so their corrections use exactly the same subcycling schedule.
#pragma once

#include <cstddef>
#include <memory>
#ifndef __CUDACC__
#include <array>
#include <limits>
#include <span>
#include <type_traits>
#include <vector>
#endif

#include "amr_rotation.hpp"
#ifndef __CUDACC__
#include "ader.hpp"
#include "amr_exchange.hpp"
#include "cuda_backend.hpp"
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
    double centerSpeed[D];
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

// The same topology, basis and storage serve all three SSPRK stages.
template <int D, bool relativistic>
struct Device {
    virtual ~Device() = default;
    virtual void apply(Modes<D, relativistic>* states, amr::RkRotation const* rotation,
        int levels, int stage) = 0;
    virtual void predict(Modes<D, relativistic>* states, SpaceTime<D> const& basis,
        Predictor<D>* traces, int mortars, amr::RotationProfile<3> const* rotation, int levels) = 0;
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

public:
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
            double const scale = 2 * stepSize(level) / h;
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
                    }
                }
                cell.scale = scale;
                cell.h = h;
                if constexpr (D == 3) {
                    if (params.moving) {
                        cell.rotationSlot = start < 0 ? 0 : level - start;
                        for (int d = 0; d < 3; ++d) {
                            int const a = (d + 1) % 3, b = (d + 2) % 3;
                            cell.centerSpeed[d] = params.omega[a] * ((x[b] + 0.5) * h - 0.5)
                                - params.omega[b] * ((x[a] + 0.5) * h - 0.5);
                        }
                    }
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

    void pack(auto& grids, bool alreadyLimited) {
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
                for (int f = 0; f < State::fields; ++f) {
                    for (int m = 0; m < Basis<D>::modes; ++m) {
                        out[i].value[f][m] = fields[f][m][i];
                    }
                }
            }
        }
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
        std::span<amr::RotationProfile<3> const> rotation = {}) requires(!relativistic) {
        pack(grids, true);
        auto traces = std::make_unique_for_overwrite<Predictor<D>[]>(mortars_.size());
        device_->predict(packed_.get(), spaceTime<D>(), traces.get(), int(mortars_.size()),
            rotation.data(), int(rotation.size()));
        unpack(grids, update);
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

template <int D, class Gas>
inline constexpr bool uniformSupported = ((D == 2 || D == 3) &&
    std::is_same_v<Gas, EulerStateHLLC<double, D>>) ||
    (D == 2 && (std::is_same_v<Gas, SRHDStateHLL<double, 2>> ||
                   std::is_same_v<Gas, SRHDStateHLLC<double, 2>>));

template <int D, class Gas>
void uniform(auto& grid, auto& output, double dt, double h, TransverseShocks<D> const& shocks) {
    constexpr bool sr = !std::is_same_v<Gas, EulerStateHLLC<double, D>>;
    constexpr int width = std::remove_reference_t<decltype(grid)>::kInteriorWidth;
    std::array const layout{amr::PatchBox<D>{0, amr::Region<D>(width)}};
    Batch<D, sr> batch(layout, std::span<amr::Interface const>{}, 0, width, {},
        !std::is_same_v<Gas, SRHDStateHLL<double, D>>, [dt](int) { return dt; }, h, &shocks);
    std::span grids(&grid, 1);
    batch.derivative(grids, [&](auto&) -> auto& { return output; }, true);
}
#endif

}    // namespace astro_cuda::hydro
