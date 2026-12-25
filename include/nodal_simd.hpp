// Element-parallel nodal DG with explicit time integration and a posteriori flux correction.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <experimental/simd>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <valarray>

#include "box.hpp"
#include "nodal_ader.hpp"
#include "nodal_hydro.hpp"
#include "runge_kutta.hpp"
#include "simd.hpp"
#include "transverse_shocks.hpp"

namespace nodal {

enum class Integrator { ssprk3, ssprk104, ader };
enum class AderCorrection { fullStep, substep };

// Storage order is [element row][local node][field][element in row].
// Neighbors off the end of a periodic row need one wrapped lane.
template <int D, int N, DensityBounds policy = DensityBounds::sensor,
    RiemannSolver internal = RiemannSolver::llf, typename ShockControl = TransverseShocks<D>>
class SimdHydro : private detail::Mesh<D, N> {
    static_assert(D >= 1 && D <= 3 && N >= 1 && N <= 4);
    using Mesh = detail::Mesh<D, N>;
    using Mesh::h;
    using Mesh::width_;
    using Ader = detail::AderPredictor<D, N>;
    using Correction = detail::FluxCorrection<D, N, policy, internal>;
    using Grid = std::valarray<double>;
    static constexpr int nodes = Correction::kNodes;
    static constexpr int fields = D + 3;

    // In 2D Q3, two half-step averages fit in one grid of exterior fluxes
    // and three grids of interior fluxes (the last three time slices).
    static constexpr bool canPair = D == 2 && N == 4;
    static constexpr size_t aderRows = 5;
    static constexpr size_t rkRows = 3;
    static constexpr bool canStream = D == 2 && N == 4 && internal == RiemannSolver::llf;

    size_t rkScratchSize() const {
        return std::min(cells_, 2 * rkRows) * cells_ * nodes * fields;
    }

    // The streaming RK kernel uses LLF internally. Only its HLLC surface
    // flux needs element means, and ADC needs pressure alone.
    size_t rkSensorSize() const {
        constexpr int rows = std::is_same_v<ShockControl, TransverseShocks<D>> ? D + 2 : 1;
        return surface_ == RiemannSolver::hllc ? rows * box_.volume() : 0;
    }

    size_t scratchSize() const {
        return paired_ ? std::min(cells_, 2 * aderRows) * cells_ * nodes * fields : state_.size();
    }

    template <typename V>
    using Gas = detail::State<D, V>;
    template <typename V>
    using Element = std::array<Gas<V>, nodes>;

public:
    // Isolated Q3 Euler-Poisson mode is defined in nodal_simd_gravity.hpp.
    struct SelfGravity;
    using State = Gas<double>;
    using DG = typename Mesh::DG;
    using Mesh::visit;

    explicit SimdHydro(int cells, RiemannSolver surface = RiemannSolver::llf,
        Integrator integrator = Integrator::ssprk3, int fvSubsteps = 1,
        AderCorrection correction = AderCorrection::fullStep)
      : Mesh(cells)
      , cells_(cells)
      , box_(cells_)
      , surface_(surface)
      , integrator_(integrator)
      , fvSubsteps_(fvSubsteps)
      , interval_(correction == AderCorrection::substep && fvSubsteps > 1)
      , paired_(canPair && interval_ && fvSubsteps == 2)
      , stream_(canStream && integrator == Integrator::ssprk104)
      , state_(ipow(width_, D) * fields)
      , stage_(state_.size())
      , predicted_(stream_ ? std::max(rkScratchSize(), rkSensorSize()) : scratchSize())
      , anchor_(integrator == Integrator::ssprk104 || interval_ ? scratchSize() : 0) {
        if (correction == AderCorrection::substep && integrator != Integrator::ader) {
            throw std::invalid_argument("Substep correction requires ADER");
        }
        if (stream_) {
            time_[0].resize(rkScratchSize());
            time_[1].resize(rkScratchSize());
        } else if (paired_) {
            surfaces_[0].resize(scratchSize());
        } else if (interval_) {
            for (auto &axis : surfaces_) {
                axis.resize(state_.size());
            }
        }
        if (fvSubsteps < 1 ||
            (fvSubsteps > 1 && (integrator != Integrator::ader || N < 2 || D > N))) {
            throw std::invalid_argument("FV subcycling requires ADER with N >= max(2,D)");
        }
        if (integrator == Integrator::ader) {
            for (auto &slice : time_) {
                slice.resize(scratchSize());
            }
        }
        if (surface != RiemannSolver::llf && surface != RiemannSolver::hllc) {
            throw std::invalid_argument("Expected an LLF or HLLC surface flux");
        }
    }

    int stageCount() const {
        if (integrator_ == Integrator::ader) {
            return 1;
        }
        return integrator_ == Integrator::ssprk104 ? Rk10Stage4<double>::stageCount() :
                                                     Rk3Stage3<double>::stageCount();
    }

    Statistics const &statistics() const {
        return statistics_;
    }

    void initialize(auto &&initial) {
        visit([&](size_t i, auto const &x, double) {
            State const u = initial(x, i);
            check(u);
            write(state_, index(i), u);
        });
        statistics_ = {};
    }

    // Scalar access for diagnostics uses the same indexing as Hydro.
    struct View {
        SimdHydro const &solver;
        size_t size() const {
            return solver.state_.size() / fields;
        }
        State operator[](size_t i) const {
            return solver.template read<double>(solver.state_, solver.index(i));
        }
        State front() const {
            return (*this)[0];
        }
    };

    View state() const {
        return {*this};
    }
    State integral() const {
        return this->integrate(state());
    }

    // CFL applies to each forward Euler update or one ADER step. SSPRK(10,4) takes a full
    // step six times as long, shortening all ten updates at the final time.
    double advance(double remaining, double cfl = 0.5 / (2 * N - 1)) {
        if (!(remaining > 0 && cfl > 0 && cfl <= 1)) {
            throw std::invalid_argument("Expected positive time remaining and 0 < CFL <= 1");
        }
        double const ssp = integrator_ == Integrator::ssprk104 ? Rk10Stage4<double>::cfl() :
                                                                 Rk3Stage3<double>::cfl();
        double const dt = std::min(remaining, ssp * cfl * h() / maxSpeed());
        double const substep = dt / ssp;
        if (!(substep > 0)) {
            throw std::runtime_error("FCT step underflow");
        }
        Statistics trial;
        std::array<double, N> scale;
        for (int i = 0; i < N; ++i) {
            scale[i] = 2 * substep / (h() * DG::weights[i]);
        }
        if (integrator_ == Integrator::ader) {
            detectShocks(state_);
        }
        if (paired_) {
            if constexpr (canPair) {
                pairedStep(dt, scale, trial);
            }
        } else if (integrator_ == Integrator::ader) {
            spaceTime(box_, dt, trial);
            if (fvSubsteps_ == 1) {
                update<true>(state_, substep, scale, 1, trial);
            } else if constexpr (N >= 2 && D <= N) {
                if (interval_) {
                    // Preserve q[0] while stage_ carries the corrected substep state.
                    anchor_.swap(stage_);
                    cacheSurfaces(box_);
                    for (double &v : scale) {
                        v /= fvSubsteps_;
                    }
                    for (int s = 0; s < fvSubsteps_; ++s) {
                        weights_ = Ader::intervalWeights(s, fvSubsteps_);
                        update<true, true>(
                            s == 0 ? state_ : stage_, dt / fvSubsteps_, scale, s + 1, trial);
                    }
                } else {
                    subcycle(dt, scale, trial);
                }
            }
        } else {
            for (int stage = 1; stage <= stageCount(); ++stage) {
                auto const &input = stage == 1 ? state_ : stage_;
                detectShocks(input);
                if constexpr (canStream) {
                    if (stream_) {
                        rkStage(input, substep, scale, stage, trial);
                        continue;
                    }
                }
                update<false>(input, substep, scale, stage, trial);
            }
        }
        state_.swap(stage_);
        statistics_.accept(trial);
        return dt;
    }

private:
    using Rows = Box<D, size_t>;

    template <bool paired = false>
    void spaceTime(Rows const &rows, double dt, Statistics &trial) {
        forEachSimd<double>(rows, [&]<typename V>(auto const &point) {
            auto const p = position<paired ? aderRows : 0>(point);
            auto const q = Ader::template predict<V>(
                loadElement<V>(state_, p.state), dt / h(), trial.predictorFallbacks);
            for (int t = 0; t < N; ++t) {
                Grid &slice = t == 0 ? (paired ? anchor_ : stage_) : time_[t - 1];
                for (int i = 0; i < nodes; ++i) {
                    write(slice, p.base + i * fields * cells_, q[t][i]);
                }
            }
        });
    }

    void pairedStep(double dt, std::array<double, N> scale, Statistics &trial)
        requires(canPair)
    {
        for (double &v : scale) {
            v *= 0.5;
        }
        auto const row = [&](size_t y) { return Rows({y, 0}, {y + 1, cells_}); };
        auto const fv = [&](size_t y, int stage) {
            forEachSimd<double>(row(y), [&]<typename V>(auto const &point) {
                predict<V, true, true, true>(stage == 1 ? state_ : stage_,
                    position<aderRows>(point), dt * 0.5, stage, trial);
            });
        };
        auto const limit = [&](size_t y, int stage) {
            forEachSimd<double>(row(y), [&]<typename V>(auto const &point) {
                correct<V, true, true>(
                    stage == 1 ? state_ : stage_, position<aderRows>(point), scale, stage, trial);
            });
        };
        // Each pass trails its producer by one row. The second FV pass
        // can overwrite the first reference only after both neighbors
        // have used its density for their bounds. Row y-4 is then final.
        for (size_t y = 0; y < cells_; ++y) {
            spaceTime<true>(row(y), dt, trial);
            if (y >= 1) {
                cacheSurfaces<true>(row(y - 1));
            }
            if (y >= 2) {
                fv(y - 1, 1);
            }
            if (y >= 4) {
                limit(y - 2, 1);
            }
            if (y >= 6) {
                fv(y - 3, 2);
            }
            if (y >= 8) {
                limit(y - 4, 2);
            }
        }
        // The interior pass at radius r covered [r, cells_-r). Complete
        // the periodic seam once, even when the two boundary strips overlap.
        auto const finish = [&](size_t r, auto visitRow) {
            size_t const width = std::min(r, cells_);
            for (size_t y = 0; y < width; ++y) {
                visitRow(y);
            }
            for (size_t y = std::max(width, cells_ - width); y < cells_; ++y) {
                visitRow(y);
            }
        };
        cacheSurfaces<true>(row(cells_ - 1));
        finish(1, [&](size_t y) { fv(y, 1); });
        finish(2, [&](size_t y) { limit(y, 1); });
        finish(3, [&](size_t y) { fv(y, 2); });
        finish(4, [&](size_t y) { limit(y, 2); });
    }

    template <bool ader, bool interval = false>
    void update(Grid const &input, double substep, std::array<double, N> const &scale, int stage,
        Statistics &trial) {
        forEachSimd<double>(box_, [&]<typename V>(auto const &point) {
            predict<V, ader, interval>(input, position(point), substep, stage, trial);
        });
        // The predictor is frozen. Corrections touch only internal faces,
        // so each pack may now overwrite its own stage input.
        forEachSimd<double>(box_, [&]<typename V>(auto const &point) {
            correct<V, ader, false, interval>(input, position(point), scale, stage, trial);
        });
    }

    size_t cells_;
    Box<D, size_t> box_;
    RiemannSolver surface_;
    Integrator integrator_;
    int fvSubsteps_;
    bool interval_, paired_, stream_;
    Grid state_, stage_, predicted_, anchor_;
    ShockControl shocks_;
    // Positive faces hold N time samples, or just two half-step averages.
    std::array<Grid, D> surfaces_;
    std::array<double, N> weights_{};
    // ADER's first time slice lives in stage_ or anchor_. Streaming RK
    // uses the first two scratch arrays for internal and exterior fluxes.
    std::array<Grid, N - 1> time_;
    Statistics statistics_;

    template <typename V>
    Gas<V> timeAverage(auto flux) const {
        Gas<V> const first = flux(stage_);
        Gas<V> average = first;
        for (int t = 1; t < N; ++t) {
            average += Ader::weights[t] * (flux(time_[t - 1]) - first);
        }
        return average;
    }

    struct Position {
        size_t cell;     // full grid index of the shock flags
        size_t state;    // full grid index of the input and result
        size_t base;     // scratch grid index
        size_t x;
        std::array<size_t, D> left, right;
    };

    // Retain the first rows for the periodic seam and rotate the rest.
    // ADER needs five of each, while a single RK stage needs three.
    template <size_t rows>
    static size_t scratchRow(size_t y) {
        return y < rows ? y : rows + y % rows;
    }

    template <size_t rows = 0>
    Position position(typename Box<D, size_t>::Point const &point) const {
        Position p;
        p.cell = box_.flatten(point);
        p.x = point.back();
        p.state = (p.cell - p.x) * (nodes * fields) + p.x;
        p.base = p.state;
        if constexpr (rows != 0) {
            p.base = scratchRow<rows>(point[0]) * cells_ * nodes * fields + p.x;
        }
        size_t stride = 1;
        for (int d = D - 1; d >= 0; --d) {
            if constexpr (rows != 0) {
                if (d == 0) {
                    size_t const y = point[0];
                    p.left[0] = scratchRow<rows>(y ? y - 1 : cells_ - 1) * stride + p.x;
                    p.right[0] = scratchRow<rows>(y + 1 < cells_ ? y + 1 : 0) * stride + p.x;
                    break;
                }
            }
            p.left[d] = point[d] ? p.base - stride : p.base + (cells_ - 1) * stride;
            p.right[d] = point[d] + 1 < cells_ ? p.base + stride : p.base - (cells_ - 1) * stride;
            stride *= cells_;
            if (d == D - 1) {
                stride *= nodes * fields;
            }
        }
        return p;
    }

    size_t index(size_t i) const {
        size_t row = 0, node = 0;
        size_t const x = i % width_ / N;
        for (int d = D - 1; d >= 0; --d) {
            size_t const k = i % width_;
            i /= width_;
            if (d != D - 1) {
                row += (k / N) * ipow(cells_, D - 2 - d);
            }
            node += (k % N) * ipow(size_t(N), D - 1 - d);
        }
        return (row * nodes + node) * fields * cells_ + x;
    }

    template <typename V>
    Gas<V> read(Grid const &grid, size_t base) const {
        Gas<V> result;
        for (int f = 0; f < fields; ++f) {
            result[f] = cell_simd::load<V>(grid, base + f * cells_);
        }
        return result;
    }

    template <typename V>
    void write(Grid &grid, size_t base, Gas<V> const &value) const {
        for (int f = 0; f < fields; ++f) {
            cell_simd::store(grid, base + f * cells_, value[f]);
        }
    }

    template <typename V>
    V adjacent(Grid const &grid, Position const &p, int axis, int side, int node, int f) const {
        size_t const offset = (node * fields + f) * cells_;
        if constexpr (std::experimental::is_simd_v<V>) {
            if (axis == D - 1 &&
                ((side < 0 && p.x == 0) || (side > 0 && p.x + V::size() == cells_))) {
                // Only the outermost pack can straddle the periodic seam.
                size_t const row = p.base - p.x + offset;
                return V([&](auto lane) {
                    size_t const x = p.x + lane;
                    return grid[row +
                        (side < 0 ? (x ? x - 1 : cells_ - 1) : (x + 1 == cells_ ? 0 : x + 1))];
                });
            }
        }
        return cell_simd::load<V>(grid, (side < 0 ? p.left[axis] : p.right[axis]) + offset);
    }

    template <typename V>
    static V check(Gas<V> const &u) {
        if (!u.sanityCheck()) {
            throw std::domain_error("Nonpositive nodal density, total energy or tracer");
        }
        V const pressure = State::kGammaMinusOne * u.energyResidual(1.0 / u.getDensity());
        if (!std::experimental::all_of(pressure > 0.0)) {
            throw std::domain_error("Nonpositive nodal pressure");
        }
        return pressure;
    }

    double maxSpeed() const {
        std::array<double, D> speed{};
        forEachSimd<double>(box_, [&]<typename V>(auto const &point) {
            using std::max;
            using std::abs;
            using std::sqrt;
            size_t const base =
                (box_.flatten(point) - point.back()) * nodes * fields + point.back();
            std::array<V, D> maxima{};
            for (int i = 0; i < nodes; ++i) {
                auto const u = read<V>(state_, base + i * fields * cells_);
                V const irho = 1.0 / u.getDensity();
                V const sound = sqrt(State::kGamma * u.getPressure(irho) * irho);
                for (int a = 0; a < D; ++a) {
                    maxima[a] = max(maxima[a], sound + abs(u[a] * irho));
                }
            }
            for (int a = 0; a < D; ++a) {
                speed[a] = std::max(speed[a], detail::maximum(maxima[a]));
            }
        });
        double total = 0;
        for (double const s : speed) {
            total += s;
        }
        return total;
    }

    template <typename V>
    Element<V> loadElement(Grid const &grid, size_t base) const {
        Element<V> result;
        for (int i = 0; i < nodes; ++i) {
            result[i] = read<V>(grid, base + i * fields * cells_);
        }
        return result;
    }

    // Use the pressure of the Lobatto-weighted mean, as in the modal solver.
    // All time samples of one ADER step share the same face controls.
    void detectShocks(Grid const &input) {
        if (D == 1 || (surface_ != RiemannSolver::hllc && internal != RiemannSolver::hllc)) {
            return;
        }
        static constexpr auto weights = [] {
            std::array<double, nodes> w{};
            for (int i = 0; i < nodes; ++i) {
                w[i] = 1;
                int index = i;
                for (int d = 0; d < D; ++d) {
                    w[i] *= 0.5 * DG::weights[index % N];
                    index /= N;
                }
            }
            return w;
        }();
        size_t const count = box_.volume();
        // Paired ADER rotates predictor rows. Its full-size output grid is
        // free until the first correction, so reuse it for the sensor.
        Grid &scratch = paired_ ? stage_ : predicted_;
        forEachSimd<double>(box_, [&]<typename V>(auto const &point) {
            auto const p = position(point);
            Gas<V> mean;
            for (int i = 0; i < nodes; ++i) {
                mean += weights[i] * read<V>(input, p.state + i * fields * cells_);
            }
            V const irho = 1.0 / mean.getDensity();
            cell_simd::store(scratch, p.cell, mean.getPressure(irho));
            if constexpr (std::is_same_v<ShockControl, TransverseShocks<D>>) {
                // Only large pressure jumps need sound speeds.
                cell_simd::store(scratch, (D + 1) * count + p.cell, irho);
                for (int d = 0; d < D; ++d) {
                    cell_simd::store(scratch, (d + 1) * count + p.cell, mean[d] * irho);
                }
            }
        });
        shocks_.detect(cells_, count, scratch,
            [&](size_t i, int d) { return scratch[(d + 1) * count + i]; },
            [&](size_t i) {
                return std::sqrt(State::kGamma * scratch[i] * scratch[(D + 1) * count + i]);
            });
    }

    template <typename V>
    auto faceShocks(Position const &p, int side) const {
        std::array<decltype(shocks_.template face<V>(p.cell, 0)), D> mask{};
        if (D > 1 && (side == 0 ? internal : surface_) == RiemannSolver::hllc) {
            for (int d = 0; d < D; ++d) {
                mask[d] = shocks_.template face<V>(p.cell, d, side);
            }
        }
        return mask;
    }

    // The FV predictor and DG update share their element boundary flux.
    template <typename V>
    Gas<V> surfaceFlux(
        Gas<V> const &left, Gas<V> const &right, int axis, auto const &shock) const {
        if (surface_ == RiemannSolver::hllc) {
            using Face = EulerStateHLLC<V, D>;
            return solveRiemannProblem(Face(left), Face(right), axis, shock);
        }
        return solveRiemannProblem(left, right, axis);
    }

    // Integrate the same flux samples on both halves of the time step.
    template <typename V>
    auto halfAverages(auto flux) const {
        constexpr auto w0 = Ader::intervalWeights(0, 2);
        constexpr auto w1 = Ader::intervalWeights(1, 2);
        Gas<V> const first = flux(anchor_);
        Gas<V> a = first, b = first;
        for (int t = 1; t < N; ++t) {
            auto const diff = flux(time_[t - 1]) - first;
            a += w0[t] * diff;
            b += w1[t] * diff;
        }
        return std::pair{a, b};
    }

    // A single HLLC/LLF solve per face point and Gauss time serves both
    // neighbors and every subinterval.
    template <bool paired = false>
    void cacheSurfaces(Rows const &rows) {
        forEachSimd<double>(rows, [&]<typename V>(auto const &point) {
            auto const p = position<paired ? aderRows : 0>(point);
            auto const shocks = faceShocks<V>(p, 1);
            int face = 0;
            Correction::forEachLine([&](int axis, int start, int stride) {
                int const end = start + (N - 1) * stride;
                auto const flux = [&](Grid const &q) {
                    Gas<V> right;
                    for (int f = 0; f < fields; ++f) {
                        right[f] = adjacent<V>(q, p, axis, 1, start, f);
                    }
                    auto const left = read<V>(q, p.base + end * fields * cells_);
                    return surfaceFlux(left, right, axis, shocks[axis]);
                };
                if constexpr (paired) {
                    constexpr int faces = D * nodes / N;
                    static_assert(2 * faces <= nodes);
                    auto const [a, b] = halfAverages<V>(flux);
                    write(surfaces_[0], p.base + face * fields * cells_, a);
                    write(surfaces_[0], p.base + (face + faces) * fields * cells_, b);
                    ++face;
                } else {
                    for (int t = 0; t < N; ++t) {
                        write(surfaces_[axis], p.base + (start + t * stride) * fields * cells_,
                            flux(t == 0 ? anchor_ : time_[t - 1]));
                    }
                }
            });
        });
    }

    template <typename V>
    Gas<V> intervalAverage(auto flux) const {
        Gas<V> const first = flux(0);
        Gas<V> average = first;
        for (int t = 1; t < N; ++t) {
            average += weights_[t] * (flux(t) - first);
        }
        return average;
    }

    // Both incident surface solves have consumed this pack. Compute
    // both sets of interior targets before recycling the time slices
    // so that every direction still sees the original predictor.
    template <typename V>
    void cacheTargets(size_t base) {
        constexpr int edges = Correction::kInternalFaces;
        static_assert(2 * edges <= (N - 1) * nodes);
        std::array<Gas<V>, 2 * edges> high;
        int edge = 0;
        Correction::forEachLine([&](int axis, int start, int stride) {
            std::array<Gas<V>, N> first, second;
            for (int k = 0; k < N; ++k) {
                size_t const j = base + (start + k * stride) * fields * cells_;
                auto const [a, b] =
                    halfAverages<V>([&](Grid const &q) { return read<V>(q, j).flux(axis); });
                first[k] = a;
                second[k] = b;
            }
            auto const a = detail::dgFluxes<D, N>(first);
            auto const b = detail::dgFluxes<D, N>(second);
            for (int k = 0; k < N - 1; ++k, ++edge) {
                high[edge] = a[k];
                high[edge + edges] = b[k];
            }
        });
        for (int i = 0; i < 2 * edges; ++i) {
            write(time_[i / nodes], base + (i % nodes) * fields * cells_, high[i]);
        }
    }

    // A 2D Q3 element has 24 interior faces and 8 positive boundary points.
    // Store its 24 DG minus FV fluxes first, then its 8 shared boundary
    // fluxes. Two 16-node scratch arrays suffice for all directions.
    static constexpr int firstSurface = Correction::kInternalFaces - nodes;

    template <typename V>
    void rkSurfaces(Grid const &input, Position const &state, Position const &scratch) {
        static_assert(firstSurface + D * nodes / N == nodes);
        auto const plus = faceShocks<V>(state, 1);
        int face = firstSurface;
        Correction::forEachLine([&](int axis, int start, int stride) {
            int const end = start + (N - 1) * stride;
            auto const left = read<V>(input, state.base + end * fields * cells_);
            Gas<V> right;
            for (int f = 0; f < fields; ++f) {
                right[f] = adjacent<V>(input, state, axis, 1, start, f);
            }
            write(time_[1], scratch.base + face++ * fields * cells_,
                surfaceFlux(left, right, axis, plus[axis]));
        });
    }

    template <typename V>
    void rkPredict(Grid const &input, Position const &p, double dt, int stage, Statistics &trial) {
        using std::max;
        auto const u = loadElement<V>(input, p.state);
        Element<V> rate{};
        int face = firstSurface, edge = 0;
        Correction::forEachLine([&](int axis, int start, int stride) {
            std::array<Gas<V>, N> physical;
            std::array<V, N> speed;
            for (int k = 0; k < N; ++k) {
                auto const &node = u[start + k * stride];
                physical[k] = node.fluxAndSpeed(axis, speed[k]);
            }
            auto const high = detail::dgFluxes<D, N>(physical);
            Gas<V> left;
            for (int f = 0; f < fields; ++f) {
                left[f] = adjacent<V>(time_[1], p, axis, -1, face, f);
            }
            for (int k = 0; k < N; ++k) {
                int const i = start + k * stride;
                Gas<V> right;
                if (k + 1 < N) {
                    right = 0.5 *
                        (physical[k] + physical[k + 1] -
                            max(speed[k], speed[k + 1]) * (u[i + stride] - u[i]));
                    write(time_[edge / nodes], p.base + (edge % nodes) * fields * cells_,
                        high[k] - right);
                    ++edge;
                } else {
                    right = read<V>(time_[1], p.base + face * fields * cells_);
                }
                rate[i] += (2 / (h() * DG::weights[k])) * (left - right);
                left = right;
            }
            ++face;
        });
        using std::min;
        V minP(trial.minPredictorPressure);
        for (int i = 0; i < nodes; ++i) {
            Gas<V> const low = u[i] + dt * rate[i];
            minP = min(minP, detail::checkPredictor(low, stage));
            write(predicted_, p.base + i * fields * cells_, low);
        }
        trial.minPredictorPressure = detail::minimum(minP);
    }

    void rkStage(Grid const &input, double dt, std::array<double, N> const &scale, int stage,
        Statistics &trial)
        requires(canStream)
    {
        auto const row = [&](size_t y) { return Rows({y, 0}, {y + 1, cells_}); };
        auto const predictRow = [&](size_t y) {
            forEachSimd<double>(row(y), [&]<typename V>(auto const &point) {
                rkPredict<V>(input, position<rkRows>(point), dt, stage, trial);
            });
        };
        auto const limitRow = [&](size_t y) {
            forEachSimd<double>(row(y), [&]<typename V>(auto const &point) {
                correct<V, false, true>(input, position<rkRows>(point), scale, stage, trial);
            });
        };
        // Row zero needs the last row's positive flux. Delay its prediction
        // and the corrections of rows 0, 1 and the last row. Each other
        // correction can overwrite its input after both neighboring rows
        // have supplied their FV densities. The first three rows stay live
        // because row 1 needs the predicted density of row 2 at the seam.
        for (size_t y = 0; y < cells_; ++y) {
            forEachSimd<double>(row(y), [&]<typename V>(auto const &point) {
                rkSurfaces<V>(input, position(point), position<rkRows>(point));
            });
            if (y >= 1) {
                predictRow(y);
            }
            if (y >= 3) {
                limitRow(y - 1);
            }
        }
        predictRow(0);
        limitRow(0);
        if (cells_ > 1) {
            limitRow(1);
        }
        if (cells_ > 2) {
            limitRow(cells_ - 1);
        }
    }

    template <typename V, bool ader, bool interval, bool paired = false>
    void predict(Grid const &input, Position const &p, double dt, int stage, Statistics &trial) {
        if constexpr (paired) {
            if (stage == 1) {
                cacheTargets<V>(p.base);
            }
        }
        auto const u = loadElement<V>(input, p.state);
        auto const minus = faceShocks<V>(p, -1);
        auto const plus = faceShocks<V>(p, 1);
        auto const inside = faceShocks<V>(p, 0);
        int line = (stage - 1) * (D * nodes / N);
        int edge = 0;
        Element<V> rate{};
        Correction::forEachLine([&](int axis, int start, int stride) {
            int const end = start + (N - 1) * stride;
            auto const face = [&](int side) {
                int const here = side < 0 ? start : end;
                int const there = side < 0 ? end : start;
                auto const flux = [&](Grid const &grid) {
                    Gas<V> neighbor;
                    for (int f = 0; f < fields; ++f) {
                        neighbor[f] = adjacent<V>(grid, p, axis, side, there, f);
                    }
                    auto const local =
                        ader ? read<V>(grid, p.base + here * fields * cells_) : u[here];
                    return side < 0 ? surfaceFlux(neighbor, local, axis, minus[axis]) :
                                      surfaceFlux(local, neighbor, axis, plus[axis]);
                };
                if constexpr (paired) {
                    if (side > 0) {
                        return read<V>(surfaces_[0], p.base + line * fields * cells_);
                    }
                    Gas<V> value;
                    for (int f = 0; f < fields; ++f) {
                        value[f] = adjacent<V>(surfaces_[0], p, axis, -1, line, f);
                    }
                    return value;
                } else if constexpr (interval) {
                    return intervalAverage<V>([&](int t) {
                        int const slot = start + t * stride;
                        if (side > 0) {
                            return read<V>(surfaces_[axis], p.base + slot * fields * cells_);
                        }
                        Gas<V> value;
                        for (int f = 0; f < fields; ++f) {
                            value[f] = adjacent<V>(surfaces_[axis], p, axis, -1, slot, f);
                        }
                        return value;
                    });
                } else if constexpr (ader) {
                    return timeAverage<V>(flux);
                } else {
                    return flux(input);
                }
            };
            Gas<V> left = face(-1);
            for (int k = 0; k < N; ++k) {
                int const i = start + k * stride;
                Gas<V> const right =
                    i == end ? face(1) : Correction::lowFlux(u[i], u[i + stride], axis, inside);
                rate[i] += (2 / (h() * DG::weights[k])) * (left - right);
                if constexpr (paired) {
                    if (i != end) {
                        // Subtract the flux used in this FV update.
                        // The second half may overwrite the first half's differences.
                        int const j = (stage - 1) * Correction::kInternalFaces + edge;
                        auto const high =
                            read<V>(time_[j / nodes], p.base + (j % nodes) * fields * cells_);
                        write(time_[edge / nodes], p.base + (edge % nodes) * fields * cells_,
                            high - right);
                        ++edge;
                    }
                }
                left = right;
            }
            ++line;
        });
        using std::min;
        V minP(trial.minPredictorPressure);
        for (int i = 0; i < nodes; ++i) {
            Gas<V> const low = u[i] + dt * rate[i];
            minP = min(minP, detail::checkPredictor(low, stage));
            write(predicted_, p.base + i * fields * cells_, low);
        }
        trial.minPredictorPressure = detail::minimum(minP);
    }

    // Use predicted_ for each element's positive-side surface fluxes. After
    // this pass all temporal volume data can be consumed element by element.
    void subcycle(double dt, std::array<double, N> const &scale, Statistics &trial) {
        static_assert(D * nodes / N <= nodes);
        static_assert(Correction::kInternalFaces <= (N - 1) * nodes);
        forEachSimd<double>(box_, [&]<typename V>(auto const &point) {
            auto const p = position(point);
            auto const shocks = faceShocks<V>(p, 1);
            int face = 0;
            Correction::forEachLine([&](int axis, int start, int stride) {
                int const end = start + (N - 1) * stride;
                auto const average = timeAverage<V>([&](Grid const &slice) {
                    Gas<V> neighbor;
                    for (int f = 0; f < fields; ++f) {
                        neighbor[f] = adjacent<V>(slice, p, axis, 1, start, f);
                    }
                    return surfaceFlux(read<V>(slice, p.base + end * fields * cells_), neighbor,
                        axis, shocks[axis]);
                });
                write(predicted_, p.base + face++ * fields * cells_, average);
            });
        });
        forEachSimd<double>(box_,
            [&]<typename V>(auto const &point) { evolveReference<V>(position(point), dt, trial); });
        // stage_ now holds the final FV states. Keep them frozen for all bounds.
        predicted_.swap(stage_);
        forEachSimd<double>(box_, [&]<typename V>(auto const &point) {
            correct<V, true, true>(state_, position(point), scale, 1, trial);
        });
    }

    template <typename V>
    void evolveReference(Position const &p, double dt, Statistics &trial) {
        constexpr int faces = D * nodes / N;
        constexpr int edges = Correction::kInternalFaces;
        std::array<Gas<V>, faces> left, right;
        int face = 0;
        Correction::forEachLine([&](int axis, int, int) {
            for (int f = 0; f < fields; ++f) {
                left[face][f] = adjacent<V>(predicted_, p, axis, -1, face, f);
            }
            right[face] = read<V>(predicted_, p.base + face * fields * cells_);
            ++face;
        });
        auto low = loadElement<V>(state_, p.base);
        auto const inside = faceShocks<V>(p, 0);
        std::array<Gas<V>, edges> sums{};
        double const fraction = 1.0 / fvSubsteps_;
        V minP(trial.minPredictorPressure);
        using std::min;
        for (int sub = 0; sub < fvSubsteps_; ++sub) {
            Element<V> rate{};
            face = 0;
            int edge = 0;
            Correction::forEachLine([&](int axis, int start, int stride) {
                auto flux = left[face];
                for (int k = 0; k < N; ++k) {
                    int const i = start + k * stride;
                    auto const next = k + 1 == N ?
                        right[face] :
                        Correction::lowFlux(low[i], low[i + stride], axis, inside);
                    if (k + 1 < N) {
                        sums[edge++] += next;
                    }
                    rate[i] += (2 / (h() * DG::weights[k])) * (flux - next);
                    flux = next;
                }
                ++face;
            });
            for (int i = 0; i < nodes; ++i) {
                low[i] += (dt * fraction) * rate[i];
                minP = min(minP, detail::checkPredictor(low[i], sub + 1));
            }
        }
        trial.minPredictorPressure = detail::minimum(minP);

        // FCT must subtract the very same time-averaged internal flux used
        // by the reference. Compute every difference before recycling q.
        int edge = 0;
        Correction::forEachLine([&](int axis, int start, int stride) {
            std::array<Gas<V>, N> physical;
            for (int k = 0; k < N; ++k) {
                physical[k] = timeAverage<V>([&](Grid const &slice) {
                    return read<V>(slice, p.base + (start + k * stride) * fields * cells_)
                        .flux(axis);
                });
            }
            auto const high = detail::dgFluxes<D, N>(physical);
            for (int k = 0; k < N - 1; ++k) {
                sums[edge] = high[k] - fraction * sums[edge];
                ++edge;
            }
        });
        for (int i = 0; i < edges; ++i) {
            write(time_[i / nodes], p.base + (i % nodes) * fields * cells_, sums[i]);
        }
        for (int i = 0; i < nodes; ++i) {
            write(stage_, p.base + i * fields * cells_, low[i]);
        }
    }

    template <typename V, bool ader, bool storedDifferences = false, bool interval = false>
    void correct(Grid const &input, Position const &p, std::array<double, N> const &scale,
        int stage, Statistics &trial) {
        auto const u = loadElement<V>(input, p.state);
        auto const low = loadElement<V>(predicted_, p.base);
        auto const bounds = [&](int i, V rho) {
            using std::max;
            using std::min;
            V lower = rho, upper = rho;
            int stride = 1;
            for (int axis = D - 1; axis >= 0; --axis, stride *= N) {
                int const k = i / stride % N;
                int const span = (N - 1) * stride;
                V const left = k ? low[i - stride].getDensity() :
                                   adjacent<V>(predicted_, p, axis, -1, i + span, D);
                V const right = k + 1 < N ? low[i + stride].getDensity() :
                                            adjacent<V>(predicted_, p, axis, 1, i - span, D);
                lower = min(lower, min(left, right));
                upper = max(upper, max(left, right));
            }
            return std::pair{lower, upper};
        };
        Element<V> delta{};
        auto const timeFlux = [&] {
            if constexpr (storedDifferences) {
                return [&](int edge) {
                    return read<V>(time_[edge / nodes], p.base + (edge % nodes) * fields * cells_);
                };
            } else if constexpr (interval) {
                return [&](int i, int axis) {
                    return intervalAverage<V>([&](int t) {
                        auto const &q = t == 0 ? anchor_ : time_[t - 1];
                        return read<V>(q, p.base + i * fields * cells_).flux(axis);
                    });
                };
            } else if constexpr (ader) {
                return [&](int i, int axis) {
                    return timeAverage<V>([&](Grid const &slice) {
                        return read<V>(slice, p.base + i * fields * cells_).flux(axis);
                    });
                };
            } else {
                return nullptr;
            }
        }();
        V const factor = Correction::template apply<storedDifferences, interval>(
            [&](int i) -> Gas<V> const & { return u[i]; },
            [&](int i) -> Gas<V> const & { return low[i]; }, bounds, scale, delta, trial,
            this->relativeCap_, timeFlux, faceShocks<V>(p, 0));
        using std::min;
        V minP(trial.minPressure), minRho(trial.minDensity), minTau(trial.minTau);
        for (int i = 0; i < nodes; ++i) {
            size_t const j = p.state + i * fields * cells_;
            Gas<V> result = low[i] + factor * delta[i];
            if (!ader && stage == 5) {
                // Store 0.1 U0 + 0.9 FE(U4) for the last convex combination.
                // Keeping U0 intact lets an inadmissible step fail atomically.
                check(result);
                auto const original = read<V>(state_, j);
                auto const increment = result - original;
                write(anchor_, j, original + 0.9 * increment);
                result = original + 0.4 * increment;
            } else if (!ader && stage == 10) {
                check(result);
                auto const anchor = read<V>(anchor_, j);
                result = anchor + 0.6 * (result - anchor);
            } else if (integrator_ == Integrator::ssprk3 && stage > 1) {
                check(result);
                auto const original = read<V>(state_, j);
                double const beta = stage == 2 ? 0.25 : 2.0 / 3.0;
                result = original + beta * (result - original);
            }
            minP = min(minP, check(result));
            minRho = min(minRho, result.getDensity());
            minTau = min(minTau, result.getTau());
            write(stage_, j, result);
        }
        trial.minPressure = detail::minimum(minP);
        trial.minDensity = detail::minimum(minRho);
        trial.minTau = detail::minimum(minTau);
    }
};

}    // namespace nodal
