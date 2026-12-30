// Standalone reproduction on the historical stellar solver. prepare.py creates
// the checked trajectory and solver headers in the scratch include directory.
#include <algorithm>
#include <bit>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string>

#include "projection.hpp"
#include "weight.hpp"
#include "trajectory.hpp"

static_assert(STAR_SIDE >= 6 && STAR_SIDE <= 16 && STAR_SIDE % 2 == 0);

int main(int argc, char **argv) try {
    if (argc != 3 && argc != 4)
        throw std::invalid_argument("Expected HLLC weight, on/off and optional step limit");
    std::string const blend(argv[1]), limiter(argv[2]);
    if (blend == "0")
        radial_test::weight = 0;
    else if (blend == "0.5")
        radial_test::weight = .5;
    else if (blend == "0.75")
        radial_test::weight = .75;
    else if (blend != "1")
        throw std::invalid_argument("Unknown HLLC weight");
    if (limiter != "on" && limiter != "off")
        throw std::invalid_argument("Expected limiter on/off");
    auto const opts = hermiteOptions();
    if (!opts.independent || !opts.james || opts.degree != 3 || !useSimdSmoother())
        throw std::invalid_argument("Expected jet3 and the SIMD smoother");
    globalOptions.hydro.dualEnergy.pressureSwitch = 0;
    Mesh m(STAR_SIDE);
    LaneEmden le;
    V const spin{0., 0., .09};
    State start(m.n), model(m.n);
    initialize(m, start, le, false, spin);
    auto const fit = recover(m, StarIntegrals(m, start.u), model);
    Totals const equilibrium(m, start, start);
    double const tdyn = std::sqrt(std::pow(le.surface, 3) / (G * double(equilibrium.mass)));
    double const rate = amplitude / tdyn;
    State a(m.n), b(m.n), anchor(m.n);
    std::cerr << std::setprecision(17) << "Serial field matched, equilibrium ready "
              << STAR_SIDE << ' ' << projection << ' ' << blend << ' ' << limiter << '\n';
    // Start the control from the unperturbed star using the exact trial dt.
    int count = 0;
    {
        Trajectory rest(m, start, model, fit.spin, limiter == "off");
        double const vmax = perturb(m, start, rate);
        count = int(std::ceil(tdyn * 3 * (std::sqrt(gm) + vmax) / (m.h * .24)));
        rest.advance(tdyn / count, a, b, anchor);
        double error = 0;
        for (int i = 0; i < m.n; ++i) {
            double const delta = std::abs(rest.state.u[i][rho] - start.u[i][rho]);
            if (!(delta < 1.e-11))
                throw std::runtime_error("Unperturbed density drift");
            error = std::max(error, delta);
        }
        if (rest.run.stats.stages != 10 || rest.run.stats.retries)
            throw std::runtime_error("Unperturbed control needed retries");
        std::cerr << "Rest max density change " << error << '\n';
    }
    Totals const init(m, start, start);
    long double const kick = .5L * rate * rate * init.r2;
    long double const angular = (init.angular[2] - equilibrium.angular[2]) / equilibrium.angular[2];
    long double const added = (init.etot - equilibrium.etot) / kick;
    if (init.mass != equilibrium.mass || !(std::abs(angular) < 1.e-13) ||
        !(std::abs(added - 1) < 1.e-7))
        throw std::runtime_error("Initial impulse failed conservation checks");

    double const dt = tdyn / count, period = 2 * std::numbers::pi / spin[2];
    int const steps = int(std::ceil(period / dt));
    int const limit = argc == 4 ? std::stoi(argv[3]) : steps;
    if (limit < 1 || limit > steps)
        throw std::invalid_argument("Bad step limit");
    std::cerr << "tdyn " << tdyn << " count " << count << " steps " << steps << " kick "
              << kick << " energy ratio " << added << " dLz " << angular << '\n';

    Trajectory trial(m, start, model, fit.spin, limiter == "off");
    std::cout << std::setprecision(17)
              << "side,projection,weight,limiter,step,time,t_dyn,turns,amplitude,"
                 "dilation,axial,radial_ke,drms,center,dIz,dLz,mass_err,energy_err,L_err,"
                 "escaped,external,stages,limited,interior,cuts,shortfalls,fallbacks,retries,"
                 "speed_caps,redistributions"
#ifdef RADIAL_INTERIOR
                 ",region"
#endif
                 "\n";
    for (int k = 0; k <= limit; ++k) {
        double const time = k == steps ? period : k * dt;
        if (k) {
            trial.advance(k == steps ? period - (k - 1) * dt : dt, a, b, anchor);
            if (limiter == "off" && trial.run.stats.limited)
                throw std::runtime_error("Limiter active in bypass control");
        }
        std::cout << STAR_SIDE << ',' << projection << ',' << blend << ',' << limiter << ','
                  << k << ',' << time << ',' << time / tdyn << ',' << time / period << ','
                  << amplitude;
        trial.write(m, start, init, rate);
#ifdef RADIAL_INTERIOR
        std::cout << ",interior";
#endif
        std::cout << std::endl;
        if (!std::cout)
            throw std::runtime_error("Cannot write radial history");
    }
} catch (std::exception const &error) {
    std::cerr << error.what() << '\n';
    return 1;
}
