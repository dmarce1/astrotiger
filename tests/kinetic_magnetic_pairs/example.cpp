// A perpendicular-mode photon emitted tangent to a curved field.
#include <cmath>
#include <iomanip>
#include <iostream>
#include <random>

#include "kinetic_magnetic_pairs.hpp"

int main() {
    using namespace radiation::magnetic;
    std::mt19937_64 rng(17);
    auto const uniform = [&] { return std::generate_canonical<double, 53>(rng); };
    constexpr double epsilon = 200, radius = 1.e7, b = .165;
    Ray ray(epsilon, Mode::perpendicular, 1, -std::log(1 - uniform()));
    constexpr double step = 1000;
    std::cout << std::setprecision(16);
    for (int i = 0; i < 120; ++i) {
        Segment const path{step / lightSpeed, b * criticalGauss, 0,
            std::sin(i * step / radius), std::sin((i + 1) * step / radius), 1};
        bool const converted = ray.advance(path, uniform, [&](Pair pair) {
            auto const photon = decayFundamental(pair, pair.electron.level == 1, uniform);
            std::cout << "cm,seconds,weight,p_minus,p_plus,secondary,field_y,field_z,energy_error\n"
                      << pair.distanceCm << ',' << pair.distanceCm / lightSpeed << ',' << pair.weight << ','
                      << pair.electron.parallel << ',' << pair.positron.parallel << ',' << photon.energy << ','
                      << pair.recoil1 << ',' << pair.recoil2 << ','
                      << pair.electron.gamma() + pair.positron.gamma() + photon.energy - epsilon << '\n';
        });
        if (converted) {
            return 0;
        }
    }
    return 1;
}
