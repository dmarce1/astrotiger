// Run against both source trees with identical compiler flags. See README.md.
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <limits>
#include <stdexcept>
#include <vector>

#include "dust_material.hpp"
#include "dust_transport.hpp"
#include "lightcone.hpp"
#include "pn_exchange.hpp"

namespace {
    template <typename Function>
    void measure(char const *name, int count, Function const &operation) {
        using Clock = std::chrono::steady_clock;
        double sum = 0;
        auto const start = Clock::now();
        for (int i = 0; i < count; ++i)
            sum += operation(i);
        auto const elapsed = std::chrono::duration<double, std::nano>(Clock::now() - start);
        if (!std::isfinite(sum) || sum == 0)
            throw std::runtime_error("invalid workload checksum");
        std::printf("%s %.6f %a\n", name, elapsed.count() / count, sum);
    }

    void verify() {
        double const inf = std::numeric_limits<double>::infinity();
        bool rejected = false;
        try {
            dust::validate({1., {0., inf, 0.}, 0.});
        } catch (std::domain_error const &) {
            rejected = true;
        }
        if (!rejected) throw std::runtime_error("unrepresentable velocity accepted");
        rejected = false;
        try {
            (void)dust::HeatCapacity(2.).energy(inf);
        } catch (std::domain_error const &) {
            rejected = true;
        }
        if (!rejected) throw std::runtime_error("infinite temperature accepted");
#ifndef NDEBUG
        rejected = false;
        try {
            std::array<double, 5> u{1., 0., 0., 0., inf}, rate{};
            radiation::pnStageRate(u, rate, {0., 0., 0., 1.}, 1., 1., {0., 1., 1.}, 1.4, .01, 1.);
        } catch (std::domain_error const &) {
            rejected = true;
        }
        if (!rejected) throw std::runtime_error("missed debug moment diagnostic");
#endif
    }
}

int main() {
    verify();
    int constexpr n = 8192;
    std::vector<dust::State> cells(n);
    std::vector<double> temperatures(n);
    std::array<double, 64> t{}, capacity{};
    for (int i = 0; i < 64; ++i) {
        t[i] = i * 16.;
        capacity[i] = .5 + .02 * i;
    }
    dust::HeatCapacity const table(t, capacity);
    for (int i = 0; i < n; ++i) {
        double const x = ((i * 6221) % n + .5) / n;
        cells[i] = {1. + x, {.5 + x, x - .25, -.03}, 1.5 + x};
        temperatures[i] = x * 1024.;
    }
    measure("dust_speed", n * 256, [&](int i) {
        return dust::transport_detail::speed(cells[i % n]);
    });
    measure("grain_energy", n * 32, [&](int i) {
        return double(table.energy(temperatures[i % n]));
    });
    measure("lightcone", n * 48, [&](int i) {
        return lightcone::nestedPixel(256, cells[i % n].momentum);
    });
    measure("P8_scattering", n * 16, [&](int i) {
        std::array<double, 9> u{cells[i % n].rho, 0., .015, 0., .006, 0., .003, 0., .001};
        std::array<double, 9> rate{};
        radiation::pnStageRate(u, rate, {0., 0., 0., 1.}, 1., 1., {0., 2., 2.}, 1.4, .01, 1.);
        return rate[2] + rate[4] + rate[6] + rate[8];
    });
}
