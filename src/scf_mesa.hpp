#pragma once

#include <algorithm>
#include <cctype>
#include <charconv>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "physical_constants.hpp"
#include "scf.hpp"
#include "scf_cells.hpp"
#include "scf_particle.hpp"
#include "scf_physical.hpp"
#include "scf_spin.hpp"

namespace scf {

// The radius enters the seed and the optional core fit. The equation of
// state itself depends only on thermodynamic variables.
class MesaProfile {
    struct Zone {
        double radius, rho, pressure;
        double h = 0, gamma = 0;
    };
    std::vector<Zone> table;
    double rhoUnit, hUnit;
    bool replaceCore;
    detail::SpinLaw rotation;
    double particleFraction = 0;
    std::vector<double> seedCore;

    struct Column {
        int position = -1;
        bool log = false;
    };

    static double number(std::string text, bool log) {
        for (char& c : text)
            if (c == 'D' || c == 'd')
                c = 'e';
        double x;
        auto const last = text.data() + text.size();
        auto const result = std::from_chars(text.data() + (text.front() == '+'), last, x);
        if (result.ec != std::errc{} || result.ptr != last)
            throw std::invalid_argument("invalid field " + text);
        if (log)
            x = std::pow(10., x);
        if (!std::isfinite(x) || (log && x == 0))
            throw std::invalid_argument("unrepresentable field " + text);
        return x;
    }

    struct Scales {
        double mass = 0;
        bool cm = false;
        int j = -1, omega = -1, speed = -1, inertia = -1, weight = -1;
        bool faceWeight = false, masses = false;
        std::vector<detail::SpinFace> spin;
    };

    Scales read(Star const& star, detail::ThermalColumns* thermal) {
        auto const& file = star.mesaProfile;
        Scales scales{};
        scales.mass = star.mesaMass;
        std::ifstream input(file);
        if (!input)
            throw std::invalid_argument("Cannot open MESA profile " + file);
        // Standard profile.data has separate metadata and zone headers.
        // OctoTiger's older exports start on physical line 14.
        Column rho, pressure, radius, mass;
        int metadata = -1, lastThermal = -1;
        double surface = -1;
        int lineNo = 0;
        bool named = false;
        try {
            for (std::string line; std::getline(input, line);) {
                ++lineNo;
                auto const comment = line.find_first_of("#!");
                if (comment != std::string::npos)
                    line.resize(comment);
                std::istringstream fields(line);
                std::string word;
                if (!(fields >> word))
                    continue;
                if (metadata >= 0) {
                    for (int i = 0; i < metadata; ++i)
                        if (!(fields >> std::quoted(word)))
                            throw std::invalid_argument("missing star_mass");
                    scales.mass = number(word, false);
                    metadata = -1;
                    continue;
                }
                if (!named && table.empty()) {
                    bool zone = false;
                    std::vector<std::string> columns;
                    rho = pressure = radius = mass = {};
                    scales.j = scales.omega = scales.speed = scales.inertia = scales.weight = -1;
                    scales.faceWeight = false;
                    int i = 0;
                    do {
                        for (char& c : word)
                            c = char(std::tolower(static_cast<unsigned char>(c)));
                        if (thermal) {
                            columns.push_back(word);
                            if (word == "mass")
                                mass = {i, false};
                        }
                        if (star.mesaRotation) {
                            if (word == "j_rot")
                                scales.j = i;
                            if (word == "omega")
                                scales.omega = i;
                            if (word == "i_rot")
                                scales.inertia = i;
                            if (word == "v_rot")
                                scales.speed = i;
                            if (word == "dm_bar") {
                                scales.weight = i;
                                scales.faceWeight = true;
                            }
                            if (word == "dm" && !scales.faceWeight)
                                scales.weight = i;
                            if (word == "mass")
                                mass = {i, false};
                        }
                        if ((star.mesaParticle || star.mesaRotation) && !scales.mass) {
                            if (word == "star_mass")
                                metadata = i;
                            if (word == "mass")
                                mass = {i, false};
                        }
                        if (word == "zone")
                            zone = true;
                        if (word == "logrho" || word == "log_rho" || word == "log10_rho")
                            rho = {i, true};
                        if (rho.position < 0 && (word == "rho" || word == "density"))
                            rho = {i, false};
                        if (word == "logp" || word == "log_p" || word == "log10_p")
                            pressure = {i, true};
                        if (pressure.position < 0 && (word == "pressure" || word == "p"))
                            pressure = {i, false};
                        if (word == "logr" || word == "logr_cm" || word == "log10_r")
                            radius = {i, true};
                        if (radius.position < 0 &&
                            (word == "radius" || word == "radius_cm" || word == "r"))
                            radius = {i, false};
                        if (radius.position == i)
                            scales.cm = word.ends_with("_cm");
                        ++i;
                    } while (fields >> word);
                    if (metadata >= 0)
                        continue;
                    if (rho.position >= 0 && (thermal || pressure.position >= 0) && radius.position >= 0) {
                        if (thermal) {
                            if (mass.position < 0)
                                throw std::invalid_argument("thermal MESA requires a mass column");
                            lastThermal = thermal->columns(columns);
                            pressure = {};    // Rebuild with the evolution EOS.
                        }
                        named = true;
                        continue;
                    }
                    if (zone || (rho.position >= 0 && pressure.position >= 0))
                        throw std::invalid_argument(
                            "expected density, pressure and radius columns");
                    if (lineNo <= 13)
                        continue;
                    if (thermal)
                        throw std::invalid_argument("thermal MESA requires named columns");
                    rho = {2, true};
                    pressure = {3, true};
                    radius = {4, true};
                    scales.cm = true;
                    if (star.mesaRotation)
                        scales.speed = 5;
                    fields.clear();
                    fields.seekg(0);
                    fields >> word;
                }
                Zone z{};
                detail::SpinFace spin{};
                if (star.mesaRotation && std::max({scales.j, scales.omega, scales.speed}) < 0)
                    throw std::invalid_argument("mesaRotation needs j_rot, omega or v_rot");
                double zoneMass = 0;
                int const last =
                    std::max({lastThermal, rho.position, pressure.position, radius.position, mass.position,
                        scales.j, scales.omega, scales.speed, scales.inertia, scales.weight});
                for (int i = 0; i <= last; ++i) {
                    if (i && !(fields >> word))
                        throw std::invalid_argument("missing zone data");
                    if (i == scales.j)
                        spin.j = number(word, false);
                    if (i == scales.inertia)
                        spin.inertia = number(word, false);
                    if (i == scales.weight)
                        spin.weight = number(word, false);
                    if (i == scales.omega || (scales.omega < 0 && i == scales.speed))
                        spin.omega = number(word, false);
                    if (i == rho.position)
                        z.rho = number(word, rho.log);
                    if (i == pressure.position)
                        z.pressure = number(word, pressure.log);
                    if (i == mass.position)
                        zoneMass = number(word, false);
                    if (i == radius.position)
                        z.radius = number(word, radius.log);
                    if (thermal && thermal->uses(i))
                        thermal->set(i, number(word, false));
                }
                if (thermal)
                    z.pressure = thermal->pressure(z.rho, zoneMass);
                if (!(z.rho > 0 && z.pressure > 0 && z.radius >= 0))
                    throw std::invalid_argument(
                        "expected positive density and pressure and nonnegative radius");
                if (star.mesaRotation) {
                    spin.radius = z.radius * (scales.cm ? 1. : PhysicalConstants::solarRadius<double>());
                    spin.rho = z.rho;
                    spin.mass = zoneMass;
                    scales.masses = mass.position >= 0;
                    scales.spin.push_back(spin);
                }
                if (mass.position >= 0 && z.radius > surface && !star.mesaMass &&
                    (surface >= 0 || !scales.mass)) {
                    surface = z.radius;
                    scales.mass = zoneMass;
                }
                table.push_back(z);
            }
            if (input.bad() || table.size() < 2)
                throw std::invalid_argument("expected at least two zones");
        } catch (std::invalid_argument const& error) {
            throw std::invalid_argument(file + ":" + std::to_string(lineNo) + ": " + error.what());
        }
        return scales;
    }

    // Between knots P = P_i (rho/rho_i)^gamma. Integrate dP/rho and
    // invert that same primitive, including the isothermal limit.
    static double increment(Zone const& z, double rho) {
        double const u = std::log1p((rho - z.rho) / z.rho), t = z.gamma - 1;
        return z.gamma * z.pressure / z.rho * (t == 0 ? u : std::expm1(t * u) / t);
    }

    static double logRatio(Zone const& z, double h) {
        double const u = (h - z.h) * z.rho / (z.gamma * z.pressure), t = z.gamma - 1;
        if (t * u <= -1)
            throw std::runtime_error("MESA enthalpy exceeds the terminal EOS segment");
        return t == 0 ? u : std::log1p(t * u) / t;
    }

    Zone const& segment(double x, double Zone::* key) const {
        auto const it = std::upper_bound(table.begin() + 1, table.end(), x,
            [key](double v, Zone const& z) { return v < z.*key; });
        return *(it - 1);
    }

    double checkedDensity(double d) const {
        double const floor = table.front().rho;
        if (!(d >= floor * (1 - 4 * std::numeric_limits<double>::epsilon()) && std::isfinite(d)))
            throw std::domain_error("Density below the MESA surface or out of range");
        return std::max(d, floor);
    }

public:
    explicit MesaProfile(Star const& star, detail::ThermalColumns* thermal = nullptr)
      : replaceCore(star.mesaCoreRadius > 0) {
        auto scales = read(star, thermal);
        if (table.front().radius < table.back().radius) {
            if (thermal)
                thermal->reversed = true;
            std::reverse(table.begin(), table.end());
            std::reverse(scales.spin.begin(), scales.spin.end());
        }
        auto fail = [&](std::string const& why) {
            throw std::invalid_argument(star.mesaProfile + ": " + why);
        };
        double const surface = table.front().radius;
        if (thermal)
            thermal->radiusCm = surface * (scales.cm ? 1. : PhysicalConstants::solarRadius<double>());
        if (!(surface > 0))
            fail("invalid surface radius");
        for (auto& z : table)
            z.radius /= surface;
        for (std::size_t i = 1; i < table.size(); ++i) {
            auto& a = table[i - 1];
            auto& b = table[i];
            if (!(b.radius < a.radius && b.rho > a.rho && b.pressure > a.pressure))
                fail("radius must decrease and density and pressure must increase inward at zone " +
                    std::to_string(i + 1));
            a.gamma = std::log1p((b.pressure - a.pressure) / a.pressure) /
                std::log1p((b.rho - a.rho) / a.rho);
            b.h = a.h + increment(a, b.rho);
            if (!(b.h > a.h && std::isfinite(b.h)))
                fail("unresolved enthalpy step at zone " + std::to_string(i + 1));
        }
        table.back().gamma = table[table.size() - 2].gamma;
        hUnit = table.back().h;
        rhoUnit = table.back().rho;
        // Preserve the original enthalpy span. At an optional radius cut
        // use continuous n=3 gas, matched in pressure and density.
        if (replaceCore) {
            double const r = star.mesaCoreRadius;
            auto it = std::lower_bound(table.begin(), table.end(), r,
                [](Zone const& z, double x) { return z.radius > x; });
            if (it == table.end() || it == table.begin() || r <= table.back().radius)
                fail("mesaCoreRadius must be inside the resolved profile");
            auto const& a = *(it - 1);
            double const u = (a.radius - r) / (a.radius - it->radius);
            double const dlog = u * std::log(it->rho / a.rho);
            if (it->radius != r) {
                it->radius = r;
                it->rho = a.rho * std::exp(dlog);
                it->pressure = a.pressure * std::exp(a.gamma * dlog);
                it->h = a.h + increment(a, it->rho);
            }
            table.erase(it + 1, table.end());
            auto& b = table.back();
            b.gamma = 4. / 3.;
            double const hc = 4 * (b.pressure - table.front().pressure) / b.rho;
            if (!(hc > 0 && b.h < hUnit))
                fail("unresolved MESA core interface");
            if (star.mesaParticle) {
                if (!(scales.mass > 0))
                    fail("mesaParticle needs star_mass, a mass column or an explicit mesaMass in "
                         "solar units");
                // Named MESA radii are solar unless marked _cm. Older
                // OctoTiger exports store log10 of the radius in cm.
                auto const fit = detail::fitParticle(
                    scales.mass * PhysicalConstants::solarMass<double>(), surface * (scales.cm ? 1. : PhysicalConstants::solarRadius<double>()), r, b.h, b.rho,
                    hc, [&](double h) { return density(h); }, seedCore);
                hUnit = fit.h;
                particleFraction = fit.mass;
            }
            rhoUnit = b.rho * std::pow(1 + (hUnit - b.h) / hc, 3);
        }
        if (thermal && star.mesaRotation)
            scales.mass = scales.spin.front().mass;
        if (star.mesaRotation)
            rotation.build(scales.spin, scales.mass * PhysicalConstants::solarMass<double>(), scales.spin.front().radius,
                particleFraction, scales.j >= 0, scales.omega < 0, scales.inertia >= 0,
                scales.weight >= 0, scales.masses);
        if (!(rhoUnit > 0 && std::isfinite(rhoUnit)))
            fail("invalid density scale");
        for (auto& z : table) {
            z.h /= hUnit;
            z.rho /= rhoUnit;
            z.pressure = (z.pressure / rhoUnit) / hUnit;
            if (!(z.pressure > 0 && z.rho > 0 && std::isfinite(z.pressure)))
                fail("unrepresentable normalized profile");
        }
    }

    detail::SpinLaw const& spin() const {
        return rotation;
    }
    double particleMassFraction() const {
        return particleFraction;
    }
    double densityUnit() const {
        return rhoUnit;
    }
    double enthalpyUnit() const {
        return hUnit;
    }

    void setScale(Structure& e, double centralH) const {
        if (!(centralH > 0 && std::isfinite(centralH)))
            throw std::runtime_error("Invalid central MESA enthalpy");
        e.mesaH = centralH;
        if (replaceCore) {
            auto const& b = table.back();
            e.coreIndex = 3;
            e.interfaceH = b.h * centralH;
            e.coreDensity = e.envelopeDensity = e.amplitude * b.rho;
            e.coreH = 4 * (b.pressure - table.front().pressure) / b.rho * centralH;
        }
    }

    double seed(double r) const {
        if (r >= 1)
            return 0;
        auto it = std::lower_bound(table.begin() + 1, table.end(), r,
            [](Zone const& z, double v) { return z.radius > v; });
        if (it == table.end() && !seedCore.empty()) {
            double const pos = (seedCore.size() - 1) * r / table.back().radius;
            auto const i = std::min(std::size_t(pos), seedCore.size() - 2);
            return std::lerp(seedCore[i], seedCore[i + 1], pos - i);
        }
        if (it == table.end())
            return replaceCore ? std::lerp(1., table.back().rho, r / table.back().radius) : 1.;
        auto const& a = *(it - 1);
        return std::lerp(a.rho, it->rho, (a.radius - r) / (a.radius - it->radius));
    }

    double density(double h) const {
        auto const& z = segment(h, &Zone::h);
        double const d = z.rho * std::exp(logRatio(z, h));
        if (!(d > 0 && std::isfinite(d)))
            throw std::runtime_error("MESA density out of range");
        return d;
    }

    double enthalpy(double rho) const {
        rho = checkedDensity(rho);
        auto const& z = segment(rho, &Zone::rho);
        return z.h + increment(z, rho);
    }

    double pressureFromH(double h) const {
        auto const& z = segment(h, &Zone::h);
        return (z.pressure - table.front().pressure) +
            z.pressure * std::expm1(z.gamma * logRatio(z, h));
    }

    double pressure(double rho) const {
        rho = checkedDensity(rho);
        auto const& z = segment(rho, &Zone::rho);
        return (z.pressure - table.front().pressure) +
            z.pressure * std::expm1(z.gamma * std::log1p((rho - z.rho) / z.rho));
    }
};

// Integrate only H > 0. Clip each integration interval starting at the
// highest corner, so even a thin sliver contributes to the cell mean.
// The largest slope is integrated last using dP/dH = rho.
inline double mesaAverage(Structure const& e, double h, detail::Gradient g, bool pressure) {
    for (double& x : g)
        x = std::abs(x);
    std::sort(g.begin(), g.end());
    double const top = h + .5 * (g[0] + g[1] + g[2]);
    if (!(top > 0))
        return 0;
    auto const quad = [](double peak, double drop, auto const& sample) {
        if (drop == 0)
            return sample(peak);
        constexpr double a = .3872983346207417;
        double const span = std::min(peak, drop);
        double const mid = peak - .5 * span;
        return (span / drop) *
            ((5. / 18) * (sample(mid - a * span) + sample(mid + a * span)) +
                (4. / 9) * sample(mid));
    };
    auto const p = [&](double u) {
        if (u <= 0)
            return 0.;
        if (e.coreIndex && u > e.interfaceH)
            return e.pressure(e.density(u));
        return e.amplitude * e.mesaH * e.mesa->pressureFromH(u / e.mesaH);
    };
    return quad(top, g[0], [&](double x) {
        return quad(x, g[1], [&](double y) {
            if (pressure)
                return quad(y, g[2], p);
            if (g[2] < 1.e-7 * y)
                return e.density(y - .5 * g[2]);
            return (p(y) - p(y - g[2])) / g[2];
        });
    });
}
}    // namespace scf
