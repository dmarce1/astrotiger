// Element-parallel nodal DG with explicit time integration and a posteriori flux correction.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <experimental/simd>
#include <stdexcept>
#include <utility>
#include <valarray>

#include "box.hpp"
#include "nodal_ader.hpp"
#include "nodal_hydro.hpp"
#include "runge_kutta.hpp"
#include "simd.hpp"

namespace nodal {

enum class Integrator { ssprk3, ssprk104, ader };

// Storage order is [element row][local node][field][element in row].
// Neighbors off the end of a periodic row need one wrapped lane.
template <int D, int N, DensityBounds policy = DensityBounds::sensor>
class SimdHydro : private detail::Mesh<D, N> {
    static_assert(D >= 1 && D <= 3 && N >= 1 && N <= 4);
    using Mesh = detail::Mesh<D, N>;
    using Mesh::h;
    using Mesh::width_;
    using Ader = detail::AderPredictor<D, N>;
    using Correction = detail::FluxCorrection<D, N, policy>;
    using Grid = std::valarray<double>;
    static constexpr int nodes = Correction::kNodes;
    static constexpr int fields = D + 3;

    template <typename V>
    using Gas = detail::State<D, V>;
    template <typename V>
    using Element = std::array<Gas<V>, nodes>;

public:
    using State = Gas<double>;
    using DG = typename Mesh::DG;
    using Mesh::visit;

    explicit SimdHydro(int cells, RiemannSolver surface = RiemannSolver::llf,
        Integrator integrator = Integrator::ssprk3)
      : Mesh(cells)
      , cells_(cells)
      , box_(cells_)
      , surface_(surface)
      , integrator_(integrator)
      , state_(ipow(width_, D) * fields)
      , stage_(state_.size())
      , predicted_(state_.size())
      , anchor_(integrator == Integrator::ssprk104 ? state_.size() : 0) {
        if (integrator == Integrator::ader) {
            for (auto &slice : time_) {
                slice.resize(state_.size());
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
            forEachSimd<double>(box_, [&]<typename V>(auto const &point) {
                size_t const base = position(point).base;
                auto const q = Ader::template predict<V>(
                    loadElement<V>(state_, base), dt / h(), trial.predictorFallbacks);
                for (int t = 0; t < N; ++t) {
                    Grid &slice = t == 0 ? stage_ : time_[t - 1];
                    for (int i = 0; i < nodes; ++i) {
                        write(slice, base + i * fields * cells_, q[t][i]);
                    }
                }
            });
            update<true>(state_, substep, scale, 1, trial);
        } else {
            for (int stage = 1; stage <= stageCount(); ++stage) {
                update<false>(stage == 1 ? state_ : stage_, substep, scale, stage, trial);
            }
        }
        state_.swap(stage_);
        statistics_.accept(trial);
        return dt;
    }

private:
    template <bool ader>
    void update(Grid const &input, double substep, std::array<double, N> const &scale, int stage,
        Statistics &trial) {
        forEachSimd<double>(box_, [&]<typename V>(auto const &point) {
            predict<V, ader>(input, position(point), substep, stage, trial);
        });
        // The predictor is frozen. Corrections touch only internal faces,
        // so each pack may now overwrite its own stage input.
        forEachSimd<double>(box_, [&]<typename V>(auto const &point) {
            correct<V, ader>(input, position(point), scale, stage, trial);
        });
    }

    size_t cells_;
    Box<D, size_t> box_;
    RiemannSolver surface_;
    Integrator integrator_;
    Grid state_, stage_, predicted_, anchor_;
    // Reuse stage_ for the first time slice. Once the FV predictor is
    // frozen the DG volume correction consumes only its own time slices.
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
        size_t base;
        size_t x;
        std::array<size_t, D> left, right;
    };

    Position position(typename Box<D, size_t>::Point const &point) const {
        Position p;
        p.x = point.back();
        p.base = (box_.flatten(point) - p.x) * (nodes * fields) + p.x;
        size_t stride = 1;
        for (int d = D - 1; d >= 0; --d) {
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

    // The FV predictor and DG update share their element boundary flux.
    // Internal subcell fluxes stay LLF, as in FluxCorrection::apply.
    template <typename V>
    Gas<V> surfaceFlux(Gas<V> const &left, Gas<V> const &right, int axis) const {
        if (surface_ == RiemannSolver::hllc) {
            using Face = EulerStateHLLC<V, D>;
            return solveRiemannProblem(Face(left), Face(right), axis);
        }
        return solveRiemannProblem(left, right, axis);
    }

    template <typename V, bool ader>
    void predict(Grid const &input, Position const &p, double dt, int stage, Statistics &trial) {
        auto const u = loadElement<V>(input, p.base);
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
                    return side < 0 ? surfaceFlux(neighbor, local, axis) :
                                      surfaceFlux(local, neighbor, axis);
                };
                if constexpr (ader) {
                    return timeAverage<V>(flux);
                } else {
                    return flux(input);
                }
            };
            Gas<V> left = face(-1);
            for (int k = 0; k < N; ++k) {
                int const i = start + k * stride;
                Gas<V> const right =
                    i == end ? face(1) : solveRiemannProblem(u[i], u[i + stride], axis);
                rate[i] += (2 / (h() * DG::weights[k])) * (left - right);
                left = right;
            }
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

    template <typename V, bool ader>
    void correct(Grid const &input, Position const &p, std::array<double, N> const &scale,
        int stage, Statistics &trial) {
        auto const u = loadElement<V>(input, p.base);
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
            if constexpr (ader) {
                return [&](int i, int axis) {
                    return timeAverage<V>([&](Grid const &slice) {
                        return read<V>(slice, p.base + i * fields * cells_).flux(axis);
                    });
                };
            } else {
                return nullptr;
            }
        }();
        V const factor = Correction::apply([&](int i) -> Gas<V> const & { return u[i]; },
            [&](int i) -> Gas<V> const & { return low[i]; }, bounds, scale, delta, trial,
            this->relativeCap_, timeFlux);
        using std::min;
        V minP(trial.minPressure), minRho(trial.minDensity), minTau(trial.minTau);
        for (int i = 0; i < nodes; ++i) {
            size_t const j = p.base + i * fields * cells_;
            Gas<V> result = low[i] + factor * delta[i];
            if (stage == 5) {
                // Store 0.1 U0 + 0.9 FE(U4) for the last convex combination.
                // Keeping U0 intact lets an inadmissible step fail atomically.
                check(result);
                auto const original = read<V>(state_, j);
                auto const increment = result - original;
                write(anchor_, j, original + 0.9 * increment);
                result = original + 0.4 * increment;
            } else if (stage == 10) {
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
