#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <valarray>
#include <vector>

#include <helmholtz/eos.hpp>

#include "burn.hpp"
#include "dg.hpp"
#include "nuclear.hpp"
#include "nuclear_dg.hpp"

namespace manufactured::dg {
namespace {

    constexpr double densityUnit = 1.e7;
    constexpr double velocityUnit = 2.e8;
    constexpr double seconds = 1.e-8;
    constexpr std::array<double, 3> velocity{0.125, -0.0625, 0.03125};

    struct RestoreOptions {
        Options saved = std::move(globalOptions);
        ~RestoreOptions() {
            globalOptions = std::move(saved);
        }
    };

    struct Reject : std::runtime_error {
        explicit Reject(char const* why = "Invalid DG burn density")
          : std::runtime_error(why) {}
    };

    struct Point {
        double rho, energy, heat;
        nuclear::Fractions initial, final;
    };

    // The reference evolves analytic point values through the temperature
    // interface, independently of the modal projection and conserved EOS
    // inversion in react(). This tests the spatial reaction map at fixed dt.
    Point reference(std::array<double, 3> const& x) {
        double const phase = 2 * std::numbers::pi * (x[0] + x[1] + x[2]);
        double const rho = 1 + 0.06 * std::cos(phase);
        double const t = 1.e9 * (1 + 0.04 * std::sin(phase + 0.3));
        nuclear::Fractions fraction, derivative;
        composition(phase, fraction, derivative);

        auto const& nuclei = nuclear::isotopes();
        double ions = 0, electrons = 0;
        Point point;
        point.rho = rho;
        for (std::size_t s = 0; s < nuclear::count; ++s) {
            double const y = fraction[s] / nuclei[s].A;
            ions += y;
            electrons += y * nuclei[s].Z;
            point.initial[s] = rho * fraction[s];
        }
        static helmholtz::Eos const eos;
        auto const gas = eos.evaluate({t, rho * densityUnit, 1 / ions, electrons / ions});
        constexpr double v2 = velocityUnit * velocityUnit;
        point.energy = rho * gas.total.energy.value / v2;
        for (double v : velocity)
            point.energy += 0.5 * rho * v * v;

        static nuclear::Network const network;
        auto const burn = network.burn(rho * densityUnit, t, seconds, fraction);
        point.heat = rho * burn.specificHeatRelease / v2;
        for (std::size_t s = 0; s < nuclear::count; ++s)
            point.final[s] = rho * fraction[s];
        return point;
    }

    template <int P>
    struct Gas {
        using Field = std::array<std::valarray<double>, kModeSize<3, P>>;
        std::array<Field, 5> fields;

        Field& operator[](int f) {
            return fields[f];
        }
        Field const& getDensity() const {
            return fields[3];
        }
    };

    template <int P>
    Result runBurn(int width) {
        constexpr int M = kModeSize<3, P>;
        using Modes = std::array<double, M>;
        using Partials = std::array<Modes, nuclear::count>;
        struct Profile {
            Modes rho{}, energy{};
            Partials partial{};
            std::vector<Point> points;
        };
        // Translating by a cell along any axis adds exactly 2*pi/width
        // to the phase. Only the independent reference and initial projection
        // use this symmetry. Every numerical cell runs the full DG operator.
        auto const phaseCell = [width](int i) {
            return (i % width + i / width % width + i / (width * width)) % width;
        };
        std::vector<Profile> profiles(width);
        for (auto& profile : profiles)
            profile.points.reserve(5 * 5 * 5);
        Modes mass{};
        integrate<P>(width, [&](int i, auto const& x, auto const& basis, double weight) {
            if (i >= width)
                return;
            auto& profile = profiles[i];
            auto const& point = profile.points.emplace_back(reference(x));
            for (int m = 0; m < M; ++m) {
                double const w = weight * basis[m];
                if (i == 0)
                    mass[m] += w * basis[m];
                profile.rho[m] += w * point.rho;
                profile.energy[m] += w * point.energy;
                for (std::size_t s = 0; s < nuclear::count; ++s)
                    profile.partial[s][m] += w * point.initial[s];
            }
        });
        for (auto& profile : profiles) {
            for (int m = 0; m < M; ++m) {
                profile.rho[m] /= mass[m];
                profile.energy[m] /= mass[m];
                for (auto& partial : profile.partial)
                    partial[m] /= mass[m];
            }
        }

        int const cells = width * width * width;
        Gas<P> gas;
        for (auto& field : gas.fields)
            for (auto& mode : field)
                mode.resize(cells);
        species::Block mixture;
        mixture.resize(nuclear::count, cells, M);
        auto const& b = getOptions().burn;
        for (int i = 0; i < cells; ++i) {
            auto const& profile = profiles[phaseCell(i)];
            for (int m = 0; m < M; ++m) {
                for (int d = 0; d < 3; ++d)
                    gas[d][m][i] = velocity[d] * profile.rho[m];
                gas[3][m][i] = profile.rho[m];
                gas[4][m][i] = profile.energy[m];
            }
            for (std::size_t s = 0; s < nuclear::count; ++s)
                mixture.store(b.slot[s], i, profile.partial[s]);
        }

        double const total = nuclear::react<3, P, Degree::total, Reject>(gas, mixture, 1., true);
        if (!(total > 0 && std::isfinite(total)))
            throw std::runtime_error("Expected heat release from the DG helium burn");

        Result result;
        result.steps = 1;
        result.blocks.push_back({"heat"});
        result.blocks.push_back({"partial"});
        result.blocks.push_back({"delta_rhoX"});
        int previous = -1;
        std::size_t q = 0;
        Modes heat;
        Partials change;
        integrate<P>(width, [&](int i, auto const&, auto const& basis, double weight) {
            auto const& profile = profiles[phaseCell(i)];
            if (i != previous) {
                previous = i;
                q = 0;
                for (int m = 0; m < M; ++m)
                    heat[m] = gas[4][m][i] - profile.energy[m];
                for (std::size_t s = 0; s < nuclear::count; ++s) {
                    change[s] = mixture.load<double, M>(b.slot[s], i);
                    for (int m = 0; m < M; ++m)
                        change[s][m] -= profile.partial[s][m];
                }
            }
            auto const& point = profile.points.at(q++);
            auto const evaluate = [&](Modes const& a) {
                return std::inner_product(a.begin(), a.end(), basis.begin(), 0.);
            };
            result.blocks[0].add(evaluate(heat), point.heat, weight);
            for (std::size_t s = 0; s < nuclear::count; ++s) {
                double const delta = evaluate(change[s]);
                result.blocks[1].add(evaluate(profile.partial[s]) + delta, point.final[s], weight);
                result.blocks[2].add(delta, point.final[s] - point.initial[s], weight);
            }
        });
        return result;
    }

}    // namespace

Result burning(int order, int width) {
    RestoreOptions restore;
    globalOptions = {};
    auto& h = globalOptions.hydro;
    h.integrator = "rk";
    h.eos = "helmholtz";
    h.densityUnit = densityUnit;
    h.velocityUnit = velocityUnit;
    auto& b = globalOptions.burn;
    b.hydro = true;
    b.timeUnit = seconds;
    nuclear::prepareHydro(globalOptions);
    switch (order) {
    case 1:
        return runBurn<1>(width);
    case 2:
        return runBurn<2>(width);
    case 3:
        return runBurn<3>(width);
    case 4:
        return runBurn<4>(width);
    default:
        throw std::invalid_argument("Nuclear DG order must be 1 to 4");
    }
}

}    // namespace manufactured::dg
