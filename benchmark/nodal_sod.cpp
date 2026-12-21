// Periodic Sod tube, axis aligned in 1D or tilted by 45 degrees in 2D.
#include <algorithm>
#include <array>
#include <charconv>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <exception>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string_view>
#include <system_error>

#include "nodal_hydro.hpp"
#include "sod_shock_tube.hpp"

namespace {

template <typename T>
T number(std::string_view arg) {
    T value;
    auto const end = arg.data() + arg.size();
    auto const result = std::from_chars(arg.data(), end, value);
    if (result.ec != std::errc{} || result.ptr != end) {
        throw std::invalid_argument("Invalid numeric argument");
    }
    return value;
}

// Fraction of a weight-defined subcell in the low state, with exact area
// fractions even where the diagonal discontinuity cuts a rectangle.
template <int D, int N>
double lowFraction(size_t index, int cells) {
    using DG = typename nodal::Hydro<D, N>::DG;
    double origin = 0;
    std::array<double, D> widths;
    for (int axis = D - 1; axis >= 0; --axis) {
        size_t const k = index % (size_t(cells) * N);
        index /= size_t(cells) * N;
        double offset = k / N;
        for (size_t i = 0; i < k % N; ++i) {
            offset += 0.5 * DG::weights[i];
        }
        origin += offset / cells;
        widths[axis] = 0.5 * DG::weights[k % N] / cells;
    }
    auto const below = [&](double cut) {
        double const z = cut - origin;
        if constexpr (D == 1) {
            return std::clamp(z / widths[0], 0.0, 1.0);
        } else {
            double const a = widths[0], b = widths[1];
            if (z <= 0) {
                return 0.0;
            }
            if (z >= a + b) {
                return 1.0;
            }
            return (z * z - sqr(std::max(0.0, z - a)) - sqr(std::max(0.0, z - b))) / (2 * a * b);
        }
    };
    double fraction = 0;
    for (int i = 0; i < D; ++i) {
        fraction += below(i + 0.75) - below(i + 0.25);
    }
    return std::clamp(fraction, 0.0, 1.0);
}

template <int D, int N>
void run(int cells, nodal::Method method, std::string_view name, double finalTime, double cfl) {
    using Solver = nodal::Hydro<D, N>;
    using State = typename Solver::State;
    Solver grid(cells, method);
    auto const left = initSodShockTube<double, D>({0.0});
    auto const right = initSodShockTube<double, D>({0.5});
    grid.initialize([&](auto const &, size_t i) {
        return left + lowFraction<D, N>(i, cells) * (right - left);
    });
    auto const initial = grid.integral();
    int steps = 0;
    double time = 0;
    auto const start = std::chrono::steady_clock::now();
    try {
        while (time < finalTime) {
            time += grid.advance(finalTime - time, cfl);
            ++steps;
        }
    } catch (std::exception const &) {
        std::cerr << name << " failed after " << steps << " accepted steps at t=" << time << ". ";
        throw;
    }
    double const seconds =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    SodSolver const exact(1, 0, 1, 0.125, 0, 0.1, State::kGamma);
    double densityError = 0, pressureError = 0;
    double minPressure = grid.state().front().getPressure();
    double minDensity = grid.state().front().getDensity();
    grid.visit([&](size_t i, auto const &x, double weight) {
        double phase = 0;
        for (auto const coordinate : x) {
            phase += coordinate;
        }
        phase -= std::floor(phase);
        auto const [rho, velocity, p] =
            exact((std::min(phase, 1 - phase) - 0.25) / std::sqrt(double(D)), time);
        auto const &u = grid.state()[i];
        densityError += weight * std::abs(u.getDensity() - rho);
        pressureError += weight * std::abs(u.getPressure() - p);
        minPressure = std::min(minPressure, u.getPressure());
        minDensity = std::min(minDensity, u.getDensity());
    });
    double drift = 0;
    for (double const change : grid.integral() - initial) {
        drift = std::max(drift, std::abs(change));
    }
    auto const &stats = grid.statistics();
    double const blend = stats.interfaces ? stats.fvWeight / stats.interfaces : 0;
    std::cout << "dimensions,nodes,cells,method,time,cfl,steps,seconds,rho_L1,p_L1,min_rho,min_p,"
                 "max_drift,internal_faces,limited_faces,mean_fv_weight\n"
              << std::setprecision(10) << D << ',' << N << ',' << cells << ',' << name << ','
              << time << ',' << cfl << ',' << steps << ',' << seconds << ',' << densityError << ','
              << pressureError << ',' << minDensity << ',' << minPressure << ',' << drift << ','
              << stats.interfaces << ',' << stats.limited << ',' << blend << '\n';
}

}    // namespace

int main(int argc, char **argv) try {
    int const nodes = argc > 1 ? number<int>(argv[1]) : 4;
    int const cells = argc > 2 ? number<int>(argv[2]) : 32;
    std::string_view const name = argc > 3 ? argv[3] : "limited";
    int const dimensions = argc > 4 ? number<int>(argv[4]) : 2;
    double const time = argc > 5 ? number<double>(argv[5]) : 0.06;
    double const cfl = argc > 6 ? number<double>(argv[6]) : 0.8;
    if (argc > 7 || nodes < 1 || nodes > 4 || dimensions < 1 || dimensions > 2 || cells < 1 ||
        !(time > 0 && time <= 0.08) || !(cfl > 0 && cfl <= 1) ||
        (name != "limited" && name != "sensor" && name != "dg" && name != "fv")) {
        throw std::invalid_argument("Invalid parameters");
    }
    auto const method = name == "limited" ? nodal::Method::limited :
        name == "sensor"                  ? nodal::Method::sensor :
        name == "fv"                      ? nodal::Method::fv :
                                            nodal::Method::dg;
    auto const dispatch = [&]<int N>() {
        if (dimensions == 1) {
            run<1, N>(cells, method, name, time, cfl);
        } else {
            run<2, N>(cells, method, name, time, cfl);
        }
    };
    switch (nodes) {
    case 1:
        dispatch.template operator()<1>();
        break;
    case 2:
        dispatch.template operator()<2>();
        break;
    case 3:
        dispatch.template operator()<3>();
        break;
    case 4:
        dispatch.template operator()<4>();
        break;
    }
    return 0;
} catch (std::invalid_argument const &error) {
    std::cerr << error.what()
              << "\nUsage: nodal_sod [nodes 1-4] [elements/axis] "
                 "[limited|sensor|fv|dg] [dimensions 1-2] [time (0,0.08]] [CFL (0,1]]\n";
    return 1;
} catch (std::exception const &error) {
    std::cerr << error.what() << '\n';
    return 1;
}
