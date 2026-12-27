// Compile the same driver against each revision. Compare --check outputs before timing.
#include <array>
#include <atomic>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <experimental/simd>
#include <iostream>
#include <stdexcept>
#include <string_view>
#include <valarray>
#include <vector>

#include "box.hpp"
#include "constants.hpp"
#include "euler_state.hpp"
#include "radiation.hpp"
#include "simd.hpp"

namespace {

constexpr std::size_t cells = 4099;
using Four = std::array<double, 4>;

struct Probe {
    bool timed;
    std::uint64_t hash = 0;

    void record(double x) {
        if (!std::isfinite(x))
            throw std::runtime_error("Nonfinite output");
        if (!timed)
            std::cout.write(reinterpret_cast<char const*>(&x), sizeof(x));
        hash = 31 * hash + std::bit_cast<std::uint64_t>(x);
    }

    void run(std::string_view name, int repeats, auto kernel, auto verify) {
        kernel();
        if (!timed) {
            verify();
            return;
        }
        hash = 0;
        auto const start = std::chrono::steady_clock::now();
        for (int i = 0; i < repeats; ++i) {
            kernel();
            std::atomic_signal_fence(std::memory_order_seq_cst);
        }
        auto const elapsed = std::chrono::steady_clock::now() - start;
        verify();
        std::cout << name << ',' << repeats * cells << ','
                  << std::chrono::duration_cast<std::chrono::nanoseconds>(elapsed).count()
                  << ',' << hash << '\n';
    }
};

template <int D, bool scalar, bool moving = false>
void faces(Probe& probe, std::string_view name, auto velocity) {
    using Gas = EulerStateHLLC<double, D>;
    constexpr int dim = D - 1;
    auto left = repeat<Gas::kFields>(std::valarray<double>(cells));
    auto right = left;
    auto result = left;
    for (std::size_t i = 0; i < cells; ++i) {
        for (bool side : {false, true}) {
            double const rho = (side ? 0.8 : 1.1) + 0.002 * (i % 31);
            double const v = velocity(i) + (side ? -0.01 : 0.015) * (i % 9);
            double const thermal = (side ? 1.1 : 1.5) + (i % 7) * 0.03125;
            Gas state(0.);
            state.setDensity(rho);
            state.setMomentum(dim, rho * v);
            state.setEnergy(thermal + 0.5 * rho * v * v);
            state.setTau(Gas::entropyTracer(thermal));
            cell_simd::store(side ? right : left, i, state);
        }
    }
    auto const calculate = [&]<typename V>(auto const& point) {
        auto const i = point[0];
        using State = EulerStateHLLC<V, D>;
        State const l(cell_simd::load<V>(left, i)), r(cell_simd::load<V>(right, i));
        if constexpr (moving)
            cell_simd::store(result, i, solveRiemannProblem(l, r, dim, false, V(0.375)));
        else
            cell_simd::store(result, i, solveRiemannProblem(l, r, dim));
    };
    probe.run(name, 48, [&] {
        if constexpr (scalar) {
            for (std::size_t i = 0; i < cells; ++i)
                calculate.template operator()<double>(std::array{i});
        } else {
            forEachSimd<double>(Box<1, std::size_t>(cells), calculate);
        }
    }, [&] {
        for (auto const& row : result)
            for (double x : row)
                probe.record(x);
    });
}

struct Cell {
    Four rad, gas;
    double tau;
    int iterations;
};

void sources(Probe& probe, std::string_view name, Opacities opacity, double speed, double flux,
    double depth, double ratio) {
    std::vector<Cell> initial(cells), result(cells);
    double const c = getCodeConstants().c;
    double const dt = depth * ratio / c;
    for (std::size_t i = 0; i < cells; ++i) {
        double const energy = 0.015625 + 0.0001 * (i % 67);
        double const heat = 0.25 + 0.0005 * (i % 47);
        double const v = speed * (1 - 0.001 * (i % 23));
        initial[i] = {{energy * flux, 0., 0., energy}, {v, 0., 0., heat + 0.5 * v * v},
            std::pow(heat, 1. / 1.4), 0};
    }
    probe.run(name, 6, [&] {
        for (std::size_t i = 0; i < cells; ++i) {
            auto& u = result[i];
            u = initial[i];
            u.iterations = solveImplicitRadiation(u.rad, u.gas, 1., 1., opacity, 1.4, dt, &u.tau, ratio);
        }
    }, [&] {
        for (std::size_t i = 0; i < cells; ++i) {
            auto const& u = result[i];
            auto const& old = initial[i];
            for (int d = 0; d < 4; ++d) {
                double const factor = d == 3 ? ratio : ratio / c;
                double const error = (u.gas[d] - old.gas[d]) + factor * (u.rad[d] - old.rad[d]);
                if (std::abs(error) > 2.e-14)
                    throw std::runtime_error("Nonconservative exchange");
                probe.record(u.rad[d]);
                probe.record(u.gas[d]);
            }
            if (!(u.rad[3] > 0 && u.gas[3] > 0 && u.tau > 0))
                throw std::runtime_error("Invalid energy or tracer");
            probe.record(u.tau);
            probe.record(u.iterations);
        }
    });
}

}    // namespace

int main(int argc, char** argv) {
    std::string_view const mode = argc == 2 ? argv[1] : "";
    if (mode != "--time" && mode != "--check")
        throw std::invalid_argument("Expected --time or --check");
    Probe probe{mode == "--time"};
    auto const wind = [](auto) { return 5.; };
    auto const slow = [](auto) { return -0.125; };
    auto const outside = [](auto i) { return i % 2 ? -5. : 5.; };
    auto const mixed = [](auto i) { return i % 2 ? -5. : 0.; };
    faces<3, true>(probe, "scalar_wind", wind);
    faces<3, true>(probe, "scalar_slow", slow);
    faces<3, false>(probe, "pack_wind", wind);
    faces<3, false>(probe, "pack_slow", slow);
    faces<3, false>(probe, "pack_mixed", mixed);
    faces<2, false, true>(probe, "moving_opposite", outside);
    faces<2, false, true>(probe, "moving_slow", slow);
    sources(probe, "balanced", {0, 1, 1}, 0, 0, 1, 1);
    sources(probe, "thin", {0.2, 1, 0.8}, 0.01, 0.7, 1.e-12, 1);
    sources(probe, "moving", {0.2, 1, 0.8}, 0.01, 0.7, 1, 1);
    sources(probe, "stiff", {0.2, 1, 0.8}, -0.01, 0.5, 1.e3, 8);
    sources(probe, "beam", {0, 1, 1}, 0.002, 1, 0.01, 1);
    sources(probe, "no_source", {0, 0, 0}, 0.01, 0.7, 1, 1);
    return std::cout.flush() ? 0 : 1;
}
