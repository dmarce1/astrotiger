// This harness also builds unchanged against the pre-screening sources.
#include <array>
#include <chrono>
#include <iostream>
#include <tuple>

#include "cold_cells.hpp"

int main() {
    using namespace cold;
    setup();
    constexpr int cells = 128, repeats = 8;
    for (auto const &row : std::array{
             std::tuple{"atmosphere", 1.e-5, 1.e5, 1.e5, he},
             std::tuple{"helium", 1.e6, 8.e6, 1.e7, he},
             std::tuple{"CO", 3.4e7, 8.e6, 1.e7, co},
             std::tuple{"boundary", 1.e6, 7.99e7, 8.01e7, mixed},
             std::tuple{"mixed", 1.e6, 8.e6, 1.e9, mixed},
             std::tuple{"hot", 1.e6, 9.e8, 1.e9, he}}) {
        auto const &[name, rho, left, right, fuel] = row;
        Patch initial(cells);
        for (int i = 0; i < cells; ++i)
            initial.set(i, rho, left, right, fuel, fuel);
        auto p = initial;
        using Clock = std::chrono::steady_clock;
        double seconds = 0, sum = 0;
        for (int i = -1; i < repeats; ++i) {
            p = initial;
            auto const start = Clock::now();
            double const heat = nuclear::react<1, 2, Degree::total, Reject>(
                p, p.species, 1.e-5 / timeUnit, true, {p.rates, .1});
            if (i >= 0)
                seconds += std::chrono::duration<double>(Clock::now() - start).count();
            sum += heat;
        }
        std::cout << name << " " << cells * repeats * kNodeSize<1, 2, kSolverQuadrature> / seconds
                  << " nodes/s heat_sum=" << sum << '\n';
    }
}
