#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>

#include <gtest/gtest.h>

#include "../src/compton_quadrature.hpp"
#ifdef GRRAD_CUDA
#include "grrad_parallel.hpp"

void grradDepositOnDevice(double const *energies, int count, double weight, double *results);
#endif

namespace {

struct Band {
    double photon;
};
constexpr std::array knots{Band{1.}, Band{4.}, Band{10.}};

#ifdef GRRAD_CUDA
TEST(GrRadCudaDeposition, KnotsNeighborsAndOpenTails) {
#else
TEST(GrRadDeposition, KnotsNeighborsAndOpenTails) {
#endif
    std::array<double, 12> energy{};
    std::size_t index = 0;
    for (auto const &band : knots) {
        double const x = band.photon;
        energy[index++] = std::nextafter(x, 0.);
        energy[index++] = x;
        energy[index++] = std::nextafter(x, 2 * x);
        energy[index++] = x + .75;
    }
    // The previous (weight * width) / width formula overshoots at 4
    // with weight .1. Large weights also overflow the old product.
    for (double const weight : {.1, 1., .5 * std::numeric_limits<double>::max()}) {
        std::array<double, 3 * energy.size()> cpu{};
        std::size_t receiver = 0;
        for (std::size_t i = 0; i < energy.size(); ++i) {
            SCOPED_TRACE(i);
            auto *row = cpu.data() + 3 * i;
            double const x = energy[i];
            radiation::angular::deposit(row, knots, x, weight, receiver);
            double sum = 0, moment = 0;
            for (std::size_t k = 0; k < knots.size(); ++k) {
                ASSERT_GE(row[k], 0.);
                ASSERT_LE(row[k], weight);
                double const center = knots[k].photon;
                if (x == center) {
                    EXPECT_EQ(row[k], weight);
                } else if ((k && x <= knots[k - 1].photon) ||
                    (k + 1 < knots.size() && x >= knots[k + 1].photon)) {
                    EXPECT_EQ(row[k], 0.);
                }
                sum += row[k];
                moment += (row[k] / weight) * center;
            }
            EXPECT_DOUBLE_EQ(sum, weight);
            EXPECT_DOUBLE_EQ(moment, std::clamp(x, 1., 10.));
            if (x > 1. && x < 4.) {
                EXPECT_GT(row[0], 0.);
                EXPECT_GT(row[1], 0.);
            }
            if (x > 4. && x < 10.) {
                EXPECT_GT(row[1], 0.);
                EXPECT_GT(row[2], 0.);
            }
        }
#ifdef GRRAD_CUDA
        if (!grrad::gpu::available()) {
            GTEST_SKIP();
        }
        std::array<double, 2 * cpu.size()> device{};
        grradDepositOnDevice(energy.data(), int(energy.size()), weight, device.data());
        EXPECT_TRUE(std::equal(cpu.begin(), cpu.end(), device.begin()));
        for (std::size_t i = 0; i < energy.size(); ++i) {
            for (std::size_t k = 0; k < knots.size(); ++k) {
                EXPECT_EQ(cpu[3 * i + k], device[cpu.size() + k * energy.size() + i]);
            }
        }
#endif
    }
}

} // namespace
