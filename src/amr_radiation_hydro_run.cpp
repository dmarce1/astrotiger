#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <stdexcept>
#include <string>

#include "amr_radiation_hydro.hpp"
#include "amr_ratio.hpp"
#include "amr_regrid.hpp"
#include "constants.hpp"
#include "options.hpp"
#include "problems.hpp"

namespace problems {
namespace {

    using Point = amr::PointD<3>;
    using Light = RadiationState<double>;

    // A density enhancement and a displaced radiation pulse. Their gradients
    // tag different parts of the unit cube even with the same level limits.
    double bump(double x, double y, double z) {
        return std::exp(-80 * (x * x + y * y + z * z));
    }

    auto material(std::array<double, 3> const& x) {
        amr::Hydro3D::State u;
        double const rho = 1 + 0.8 * bump(x[0] - .25, x[1] - .5, x[2] - .5);
        u.setDensity(rho);
        u.setMomentum({0.01 * rho, 0, 0});
        u.setEnergy(0.01005 * rho);
        u.setTau(u.entropyTracer(0.01 * rho));
        return u;
    }

    template <class Gas>
    auto totals(Gas const& gas, amr::M1Mesh const& light, int width, double ratio) {
        auto sum = gas.totals();
        double const c = getCodeConstants().c;
        for (size_t p = 0; p < light.size(); ++p) {
            double const h = 1. / (width * amr::refinementPower(light.region(p).level));
            double const weight = ratio * h * h * h;
            std::array<long double, 4> patch{};
            for (auto const& u : light.state(p)) {
                for (int f = 0; f < 4; ++f) {
                    patch[f] += u[f];
                }
            }
            for (int f = 0; f < 4; ++f) {
                sum[f == 3 ? 4 : f] += weight * patch[f] / (f == 3 ? 1 : c);
            }
        }
        return sum;
    }

    void writeLeaves(auto const& mesh, int width, std::string const& name, char const* columns,
        auto const& fields) {
        std::ofstream file;
        file.exceptions(std::ios::badbit | std::ios::failbit);
        file.open("radiation_hydro_3d_" + name + ".csv");
        file << std::setprecision(17) << "x,y,z,dx,level,patch," << columns << '\n';
        for (size_t p = 0; p < mesh.size(); ++p) {
            auto const& [level, box] = mesh.region(p);
            double const h = 1. / (width * amr::refinementPower(level));
            forEach(box, [&](Point x) {
                for (int j : x) {
                    file << (j + .5) * h << ',';
                }
                file << h << ',' << level << ',' << p;
                for (double value : fields(mesh.state(p), box.flatten(x))) {
                    file << ',' << value;
                }
                file << '\n';
            });
        }
        file.close();
    }

    template <class Gas>
    void evolve(Run const& run) {
        auto const& opt = getOptions().amr;
        auto const mode = opt.layout == "octree" ? amr::LayoutMode::octree : amr::LayoutMode::patch;
        int const width = opt.radiationCellsPerAxis ? opt.radiationCellsPerAxis : run.width;
        int const levels = opt.radiationLevels < 0 ? opt.levels : opt.radiationLevels;
        double const threshold = opt.radiationThreshold ? opt.radiationThreshold : opt.threshold;
        double const ratio = getOptions().radiation.clightRsla;
        // As for the existing Cartesian exchange test, set a_R T^4 = 1e-4
        // at specific thermal energy 0.01.
        auto const c = getCodeConstants();
        double const temp = std::sqrt(std::sqrt(1.e-4 / c.aR));
        double const mu = temp * c.kB / ((Gas::State::kGamma - 1) * c.amu * 0.01);

        Gas gas(run.width, opt.levels, mode, opt.blockSize);
        amr::M1Mesh light(width, levels, mode, opt.blockSize);
        gas.initialize(material);
        // On a power-of-two grid both the spacing and half-cell offsets
        // are exact. Other widths retain the original division and rounding.
        bool const dyadic = std::has_single_bit(unsigned(width));
        double const h = 1. / width;
        auto const displacement = [=](int i, double center) {
            return dyadic ? std::fma(double(i), h, .5 * h - center) : (i + .5) / width - center;
        };
        light.initialize([&](Point x) {
            double const e = 1.e-4 *
                (1 + bump(displacement(x[0], .75), displacement(x[1], .5), displacement(x[2], .5)));
            return Light({0.2 * e, 0., 0., e});
        });
        amr::RadiationHydro coupled(gas, light, mu, Opacities{5, 8, 3}, ratio);
        auto const initial = totals(gas, light, width, ratio);
        for (int l = 0; l < opt.levels && gas.adapt(opt.threshold); ++l) {
        }
        for (int l = 0; l < levels && light.adapt(threshold); ++l) {
        }

        auto const method =
            opt.subcycle ? amr::TimeStepping::subcycle : amr::TimeStepping::synchronized;
        auto regrid = amr::RegridSchedule::coupled(opt, gas, light);
        size_t steps = 0, cycles = 0, gasChanges = 0, lightChanges = 0;
        double time = 0;
        while (time < run.finalTime) {
            time += coupled.advance(time, run.finalTime, method);
            ++steps;
            cycles += coupled.lastRadiationCycles();
            if (time < run.finalTime && regrid.due(steps)) {
                bool const gasChanged = gas.adapt(opt.threshold);
                bool const lightChanged = light.adapt(threshold);
                gasChanges += gasChanged;
                lightChanges += lightChanged;
                if (gasChanged || lightChanged)
                    regrid = amr::RegridSchedule::coupled(opt, gas, light, steps);
            }
        }
        size_t cells = 0;
        for (auto const& patch : light.layout()) {
            cells += patch.box.volume();
        }
        auto const final = totals(gas, light, width, ratio);
        double const energyError = std::abs(final[4] - initial[4]);
        double const momentumError =
            std::hypot(final[0] - initial[0], final[1] - initial[1], final[2] - initial[2]);
        double const massError = std::abs(final[3] - initial[3]);
        std::printf(
            "steps=%zu radiation_cycles=%zu time=%.17g hydro_cells=%zu radiation_cells=%zu "
            "hydro_patches=%zu radiation_patches=%zu hydro_regrids=%zu radiation_regrids=%zu "
            "mass_error=%.12g momentum_error=%.12g energy_error=%.12g\n",
            steps, cycles, time, gas.cells(), cells, gas.size(), light.size(), gasChanges,
            lightChanges, massError, momentumError, energyError);
        if (!(massError <= 1.e-10 * initial[3] && energyError <= 1.e-10 * initial[4] &&
                momentumError <= 1.e-10 * initial[4])) {
            throw std::runtime_error("Coupled AMR conservation check failed");
        }
        if (run.output) {
            writeLeaves(gas, run.width, "gas", "rho,mx,my,mz,Eg,tau", [](auto const& u, size_t i) {
                return std::array{
                    u[3][0][i], u[0][0][i], u[1][0][i], u[2][0][i], u[4][0][i], u[5][0][i]};
            });
            writeLeaves(light, width, "radiation", "Hx,Hy,Hz,Er",
                [](auto const& u, size_t i) { return u[i]; });
        }
    }

}    // namespace

void runRadiationHydro(Run const& run) {
    if (run.integrator == "ader") {
        evolve<amr::AderHydro3D>(run);
    } else {
        evolve<amr::Hydro3D>(run);
    }
}

}    // namespace problems
