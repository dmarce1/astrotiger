#include <cmath>
#include <iomanip>
#include <iostream>
#include <numbers>

#include "polar_cap_gap.hpp"

int main() {
    using namespace radiation::gap;
    double constexpr unit = rest / e;
    double constexpr weight = unit / (4 * std::numbers::pi * e);
    double constexpr dt = .05 / c;
    double constexpr current = .01 * weight * e * c;
    Tube tube(Geometry::uniform(8, 1, 1, 0), .2 * unit);
    double const initial = tube.fieldEnergy();
    double driver = 0, work = 0, input = 0, returned = 0, escaped = 0;
    for (int i = 0; i < 8; ++i) {
        input += tube.inject(i + .5, .5 * weight, {0}, {0});
    }
    input += tube.supply(Sign::electron, .01 * weight, {.05});
    input += tube.inject(7.95, .005 * weight, {1}, {1});
    std::cout << std::setprecision(12)
              << "seconds,statvolt,driver_erg,work_erg,field_erg,leptons_erg,source_erg,"
                 "return_erg,escape_erg,residual_erg\n";
    bool screened = false;
    for (int k = 1; k <= 40; ++k) {
        auto const step = tube.advance(dt, current);
        driver += step.driver;
        work += step.work;
        returned += step.returned.energy;
        escaped += step.escaped.energy;
        double const field = tube.fieldEnergy(), particles = tube.inventory().energy;
        double const residual = field - initial + particles + returned + escaped - input - driver;
        double const voltage = tube.voltage();
        screened |= voltage < 0;
        std::cout << k * dt << ',' << voltage << ',' << driver << ',' << work << ',' << field
                  << ',' << particles << ',' << input << ',' << returned << ',' << escaped << ','
                  << residual << '\n';
        if (!(std::abs(residual) < 1e-12 * input &&
                std::abs(field - initial + work - driver) < 1e-12 * initial)) {
            return 1;
        }
    }
    return screened && returned > 0 && escaped > 0 ? 0 : 1;
}
