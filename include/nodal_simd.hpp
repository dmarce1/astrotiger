// Element-parallel nodal DG with SSPRK3 and a posteriori flux correction.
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
#include "nodal_hydro.hpp"
#include "simd.hpp"

namespace nodal {

// Storage order is [element row][local node][field][element in row].
// Neighbors off the end of a periodic row need one wrapped lane.
template <int D, int N>
class SimdHydro : private detail::Mesh<D, N> {
    static_assert(D >= 1 && D <= 3 && N >= 1 && N <= 4);
    using Mesh = detail::Mesh<D, N>;
    using Mesh::h;
    using Mesh::width_;
    using Correction = detail::FluxCorrection<D, N>;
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

    explicit SimdHydro(int cells)
      : Mesh(cells)
      , cells_(cells)
      , box_(cells_)
      , state_(ipow(width_, D) * fields)
      , stage_(state_.size())
      , predicted_(state_.size()) {}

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

    double advance(double remaining, double cfl = 0.5 / (2 * N - 1)) {
        if (!(remaining > 0 && cfl > 0 && cfl <= 1)) {
            throw std::invalid_argument("Expected positive time remaining and 0 < CFL <= 1");
        }
        double const dt = std::min(remaining, cfl * h() / maxSpeed());
        if (!(dt > 0)) {
            throw std::runtime_error("FCT step underflow");
        }
        Statistics trial;
        std::array<double, N> scale;
        for (int i = 0; i < N; ++i) {
            scale[i] = 2 * dt / (h() * DG::weights[i]);
        }
        for (double const beta : {1.0, 0.25, 2.0 / 3.0}) {
            auto const &input = beta == 1 ? state_ : stage_;
            forEachSimd<double>(box_, [&]<typename V>(auto const &point) {
                predict<V>(input, position(point), dt, beta, trial);
            });
            // The predictor is frozen. Corrections touch only internal faces,
            // so each pack may now overwrite its own stage input.
            forEachSimd<double>(box_, [&]<typename V>(auto const &point) {
                correct<V>(input, position(point), scale, beta, trial);
            });
        }
        state_.swap(stage_);
        statistics_.accept(trial);
        return dt;
    }

private:
    size_t cells_;
    Box<D, size_t> box_;
    Grid state_, stage_, predicted_;
    Statistics statistics_;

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

    template <typename V>
    void predict(Grid const &input, Position const &p, double dt, double beta, Statistics &trial) {
        auto const u = loadElement<V>(input, p.base);
        Element<V> rate{};
        Correction::forEachLine([&](int axis, int start, int stride) {
            int const end = start + (N - 1) * stride;
            auto const neighbor = [&](int side, int i) {
                Gas<V> result;
                for (int f = 0; f < fields; ++f) {
                    result[f] = adjacent<V>(input, p, axis, side, i, f);
                }
                return result;
            };
            Gas<V> left = solveRiemannProblem(neighbor(-1, end), u[start], axis);
            for (int k = 0; k < N; ++k) {
                int const i = start + k * stride;
                Gas<V> const right =
                    solveRiemannProblem(u[i], i == end ? neighbor(1, start) : u[i + stride], axis);
                rate[i] += (2 / (h() * DG::weights[k])) * (left - right);
                left = right;
            }
        });
        using std::min;
        V minP(trial.minPredictorPressure);
        for (int i = 0; i < nodes; ++i) {
            Gas<V> const low = u[i] + dt * rate[i];
            minP = min(minP, detail::checkPredictor(low, beta));
            write(predicted_, p.base + i * fields * cells_, low);
        }
        trial.minPredictorPressure = detail::minimum(minP);
    }

    template <typename V>
    void correct(Grid const &input, Position const &p, std::array<double, N> const &scale,
        double beta, Statistics &trial) {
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
        V const factor = Correction::apply([&](int i) -> Gas<V> const & { return u[i]; },
            [&](int i) -> Gas<V> const & { return low[i]; }, bounds, scale, delta, trial);
        using std::min;
        V minP(trial.minPressure), minRho(trial.minDensity), minTau(trial.minTau);
        for (int i = 0; i < nodes; ++i) {
            size_t const j = p.base + i * fields * cells_;
            Gas<V> result = low[i] + factor * delta[i];
            if (beta != 1) {
                check(result);
                auto const original = read<V>(state_, j);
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
