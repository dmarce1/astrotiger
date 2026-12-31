#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <numbers>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <helmholtz/eos.hpp>

#include "physical_constants.hpp"
#include "chemistry.hpp"
#include "dwd_profiles.hpp"
#include "scf_mesa.hpp"

namespace dwd {
namespace {
    constexpr double solar = PhysicalConstants::solarMass<double>(), newton = PhysicalConstants::gravitationalConstant<double>();
    constexpr double area = 4 * std::numbers::pi;
    constexpr int core = 120, count = core + 24;
    constexpr double mantle = .01;

    struct ThermalZone {
        double mass, temperature;
        bool helium;
    };

    bool otherIsotope(std::string name) {
        if (name == "neutron" || name == "d")
            return true;
        auto const digit = name.find_first_of("0123456789");
        if (digit != 1 && digit != 2)
            return false;
        name[0] = char(std::toupper(static_cast<unsigned char>(name[0])));
        name.insert(digit, 1, '-');
        try {
            return chemistry::Particle::parse(name).nuclide().has_value();
        } catch (std::invalid_argument const&) {
            return false;
        }
    }

    // Same radius, mass, density, log and zone-order conventions as white_dwarf::solve.
    struct Input : scf::detail::ThermalColumns {
        std::vector<ThermalZone> zones;
        std::vector<int> other;
        std::array<int, 4> index{-1, -1, -1, -1};
        std::array<double, 4> value{};
        bool logarithm = false;

        int columns(std::vector<std::string> const& names) override {
            for (int i = 0; i < int(names.size()); ++i) {
                auto name = names[i];
                std::erase(name, '-');
                int k = -1;
                if (name == "t" || name == "temperature")
                    k = 0;
                else if (name == "logt" || name == "log_t" || name == "log10_t") {
                    k = 0;
                    logarithm = true;
                } else if (name == "he4")
                    k = 1;
                else if (name == "c12")
                    k = 2;
                else if (name == "o16")
                    k = 3;
                if (k >= 0) {
                    if (index[k] >= 0)
                        throw std::invalid_argument("Duplicate Double_Det column " + name);
                    index[k] = i;
                } else if (otherIsotope(name))
                    other.push_back(i);
            }
            if (std::ranges::min(index) < 0)
                throw std::invalid_argument("Double_Det requires T or logT and he4, c12, o16");
            return std::max(std::ranges::max(index), other.empty() ? -1 : other.back());
        }

        bool uses(int i) const override {
            return std::ranges::find(index, i) != index.end() ||
                std::ranges::binary_search(other, i);
        }

        void set(int i, double x) override {
            auto const column = std::ranges::find(index, i);
            if (column != index.end())
                value[column - index.begin()] = x;
            else if (x < 0 || x > 1.e-10)
                throw std::invalid_argument("Additional isotope in Double_Det");
        }

        double pressure(double rho, double mass) override {
            auto const [t, he, c, o] = value;
            bool const shell = he > .5;
            double const co = shell ? 0. : .5;
            if (!(mass > 0 && rho > 0 && he >= 0 && he <= 1 && c >= 0 && o >= 0 &&
                    std::abs(he + c + o - 1) <= 1.e-10 && std::abs(he - double(shell)) <= 1.e-10 &&
                    std::abs(c - co) <= 1.e-10 && std::abs(o - co) <= 1.e-10 &&
                    (!logarithm || (t >= 3 && t <= 13))))
                throw std::invalid_argument("Expected pure He or equal C/O in Double_Det");
            double const temperature = logarithm ? std::pow(10., t) : t;
            zones.push_back({mass, temperature, shell});
            static helmholtz::Eos const eos;
            double const a = shell ? 4. : 96. / 7;
            return eos.evaluate({temperature, rho, a, .5 * a}).total.pressure.value;
        }
    };

    // The sharp interface must be a mass face. Rebin temperature alone,
    // averaging over the overlap of the old and new mass intervals.
    auto thermalProfile(scf::Star const& star, double mass, double temperature) {
        double const boundary = mass - mantle;
        if (star.mesaProfile.empty())
            return std::vector<ThermalZone>{{boundary, temperature, false},
                {mass, temperature, true}};
        Input input;
        scf::MesaProfile const check(star, &input);
        auto& zones = input.zones;
        if (!input.reversed)
            std::ranges::reverse(zones);
        auto const interface = std::ranges::find(zones, true, &ThermalZone::helium);
        if (interface == zones.begin() || interface == zones.end() ||
            std::abs((interface - 1)->mass - boundary) > 1.e-10 ||
            std::abs(zones.back().mass - mass) > 1.e-10)
            throw std::invalid_argument("Double_Det requires masses 1.0 and 0.6 including 0.01 He each");
        (interface - 1)->mass = boundary;
        zones.back().mass = mass;
        double previous = 0;
        for (auto const& z : zones) {
            if (z.mass <= previous || z.helium != (z.mass > boundary))
                throw std::invalid_argument("Expected increasing mass and one sharp He interface");
            previous = z.mass;
        }
        return std::move(zones);
    }

    struct Shell {
        double mass, dm, temperature, rho, r, v, pressure, gamma, a;
        helmholtz::Result state() const {
            static helmholtz::Eos const eos;
            return eos.evaluate({temperature, rho, a, a * .5});
        }
    };

    using Star = std::array<Shell, count>;

    double cube(double r) {
        return r * r * r;
    }

    // Concentrate mass faces toward the origin, composition jump and surface.
    void stratify(Star& star, std::vector<ThermalZone> const& zones) {
        double const mass = zones.back().mass;
        double start = 0;
        auto zone = zones.begin();
        for (int i = 0; i < count; ++i) {
            auto& s = star[i];
            bool const helium = i >= core;
            double const x = (i + 1.) / core;
            double const stop = helium ? mass - mantle * cube(double(count - 1 - i) / (count - core)) :
                                         (mass - mantle) * cube(x) * (4 - 3 * x);
            s.mass = stop * solar;
            s.dm = (stop - start) * solar;
            s.a = helium ? 4. : 96. / 7;
            s.rho = 1.e7;
            double integral = 0;
            for (double q = start; q < stop;) {
                double const end = std::min(stop, zone->mass);
                integral += (end - q) * zone->temperature;
                q = end;
                if (q == zone->mass)
                    ++zone;
            }
            s.temperature = integral / (stop - start);
            start = stop;
        }
    }

    // Staggered Lagrangian shells, Paxton et al. (2011), equations (4), (7).
    // Each acceleration acts on half of each adjacent cell. Vacuum outside.
    double faceMass(Star const& star, int i) {
        return .5 * (star[i].dm + (i + 1 < count ? star[i + 1].dm : 0.));
    }

    double gravity(Shell const& s) {
        return newton * s.mass / (s.r * s.r);
    }

    // Iterate radius outward and pressure inward at fixed T(m), X(m),
    // using one Newton correction in log(rho) per Helmholtz evaluation.
    void equilibrate(Star& star) {
        for (int iteration = 0; iteration < 500; ++iteration) {
            double volume = 0;
            for (auto& s : star) {
                volume += s.dm / s.rho;
                s.r = std::cbrt(3 * volume / area);
            }
            double pressure = 0, defect = 0;
            for (int i = count; i-- > 0;) {
                auto& s = star[i];
                pressure += gravity(s) * faceMass(star, i) / (area * s.r * s.r);
                auto const p = s.state().total.pressure;
                if (!(p.value > 0 && p.d_density > 0))
                    throw std::runtime_error("Unstable Double_Det equation of state");
                double const d = std::log(pressure / p.value) * p.value / (s.rho * p.d_density);
                defect = std::max(defect, std::abs(d));
                s.rho *= std::exp(std::clamp(d, -2., 2.));
            }
            if (defect < 1.e-6)
                return;
        }
        throw std::runtime_error("Double_Det radial hydrostatic solve failed to converge");
    }

    // Small adiabatic radial motions only. Stagger face velocities by half a
    // step. Friction removes residual kinetic energy without heating the star.
    // Like Pakmor et al. (2021), leave the last fifth undamped.
    double relax(Star& star) {
        double const dyn = std::sqrt(cube(star.back().r) / (newton * star.back().mass));
        std::array<double, count> initial{};
        for (int i = 0; i < count; ++i)
            initial[i] = star[i].temperature;
        double peak = 0, drift = 0, oldDt = 0, time = 0, mach = 0, residual = 0;
        for (int step = 0;; ++step) {
            if (step > 50000)
                throw std::runtime_error("Double_Det radial relaxation stalled");
            double dt = 5 * dyn - time, inner = 0;
            mach = peak = residual = 0;
            for (int i = 0; i < count; ++i) {
                auto& s = star[i];
                if (!(s.r > inner))
                    throw std::runtime_error("Crossing shells in Double_Det relaxation");
                double const rho = 3 * s.dm / (area * (cube(s.r) - cube(inner)));
                s.temperature *= 1 + s.gamma * (rho / s.rho - 1);
                s.rho = rho;
                auto const state = s.state();
                s.gamma = state.response.gamma3 - 1;
                s.pressure = state.total.pressure.value;
                double const cs = state.response.newtonian_sound_speed;
                dt = std::min(dt, .35 * (s.r - inner) / cs);
                inner = s.r;
                drift = std::max(drift, std::abs(s.temperature / initial[i] - 1));
                mach = std::max(mach, std::abs(s.v) / cs);
                peak = std::max(peak, s.temperature);
            }
            double const kick = .5 * (oldDt + dt);
            double const damp = time < 4 * dyn ? std::exp(-4 * kick / dyn) : 1;
            for (int i = 0; i < count; ++i) {
                auto& s = star[i];
                double const dp = s.pressure - (i + 1 < count ? star[i + 1].pressure : 0.);
                double const g = gravity(s);
                double const accel = area * s.r * s.r * dp / faceMass(star, i) - g;
                residual = std::max(residual, std::abs(accel / g));
                s.v = damp * (s.v + kick * accel);
                s.r += dt * s.v;
            }
            if (dt == 0)
                break;
            oldDt = dt;
            time += dt;
        }
        std::printf("Double_Det isolated mass_Msun=%.9g radius_cm=%.9g He_depth_cm=%.9g "
                    "central_density_cgs=%.9g relax_s=%.9g final_Mach=%.6g "
                    "max_abs_dT_over_T=%.6g final_max_abs_a_over_g=%.6g peak_K=%.9g\n",
            star.back().mass / solar, star.back().r, star.back().r - star[core - 1].r,
            star.front().rho, time, mach, drift, residual, peak);
        if (!(mach < 1.e-3 && drift < 1.e-3 && residual < 1.e-3))
            throw std::runtime_error("Double_Det isolated radial equilibrium did not hold");
        return peak;
    }
}    // namespace

std::array<double, 2> profiles(scf::Parameters& p, std::string const& directory) {
    if (p.star[0].mesaProfile.empty() != p.star[1].mesaProfile.empty())
        throw std::invalid_argument("Supply both Double_Det profiles or neither");
    std::array<double, 2> peak{};
    for (int s = 0; s < 2; ++s) {
        auto& input = p.star[s];
        if (input.mesaRotation || input.mesaCoreRadius || input.mesaMass || input.mesaParticle)
            throw std::invalid_argument("Expected intact, synchronous Double_Det inputs");
        Star star{};
        stratify(star, thermalProfile(input, s ? .6 : 1., s ? 8.e6 : 1.e7));
        equilibrate(star);
        peak[s] = relax(star);
        auto const path = std::filesystem::path(directory) / (s ? "secondary.data" : "primary.data");
        std::ofstream out;
        out.exceptions(std::ios::badbit | std::ios::failbit);
        out.open(path, std::ios::out | std::ios::noreplace);
        out << std::setprecision(17) << "zone radius_cm mass rho temperature he4 c12 o16\n";
        for (int i = count; i-- > 0;) {
            auto const& z = star[i];
            out << count - i << ' ' << z.r << ' ' << z.mass / solar << ' ' << z.rho << ' '
                << z.temperature << (i < core ? " 0 .5 .5\n" : " 1 0 0\n");
        }
        out.close();
        input.mesaProfile = path.string();
    }
    p.binary = true;
    return peak;
}

}    // namespace dwd
