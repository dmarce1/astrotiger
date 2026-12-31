#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstddef>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

#include <helmholtz/eos.hpp>

#include "physical_constants.hpp"
#include "options.hpp"
#include "scf_mesa.hpp"
#include "white_dwarf.hpp"

namespace white_dwarf {
namespace {
    constexpr double solarMass = PhysicalConstants::solarMass<double>(), newton = PhysicalConstants::gravitationalConstant<double>();

    auto evaluate(double rho, double t, nuclear::Fractions const& x) {
        auto const plasma = getOptions().hydro.composition.plasma(x, 0);
        static helmholtz::Eos const eos;
        auto const result = eos.evaluate({t, rho, plasma.abar, plasma.zbar});
        if (!(result.total.energy.value > 0 && result.total.pressure.value > 0 &&
                result.response.newtonian_sound_speed > 0))
            throw std::domain_error("Inadmissible Helmholtz white dwarf state");
        return result.total;
    }

    struct Zone {
        double mass, temperature;
        nuclear::Fractions x;
    };

    std::string canonical(std::string name) {
        std::erase(name, '-');
        for (auto& c : name)
            c = char(std::tolower(static_cast<unsigned char>(c)));
        return name == "d" ? "h2" : name;
    }

    // Distinguish other nuclear columns from ordinary MESA diagnostics.
    bool isotope(std::string name) {
        if (name == "neutron")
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

    struct Profile : scf::detail::ThermalColumns {
        std::vector<Zone> zones;
        std::vector<int> fields;
        int temperature = -1;
        bool log = false;
        Zone current{};

        int columns(std::vector<std::string> const& names) override {
            auto const& h = getOptions().hydro;
            std::array<std::string, nuclear::count> symbols;
            for (int s = 0; s < h.species; ++s)
                symbols[s] = canonical(h.composition[s][0].particle.symbol());
            int last = -1;
            fields.assign(names.size(), -1);
            for (int i = 0; i < int(names.size()); ++i) {
                auto const& name = names[i];
                bool const logged = name == "logt" || name == "log_t" || name == "log10_t";
                if (logged || name == "t" || name == "temperature") {
                    if (temperature >= 0)
                        throw std::invalid_argument("Ambiguous MESA temperature columns");
                    temperature = last = i;
                    log = logged;
                }
                auto const label = canonical(name);
                auto const it = std::ranges::find(symbols, label);
                if (it == symbols.end()) {
                    if (isotope(label)) {
                        fields[i] = -2;
                        last = i;
                    }
                    continue;
                }
                int const slot = int(it - symbols.begin());
                if (std::ranges::find(fields, slot) != fields.end())
                    throw std::invalid_argument("Duplicate MESA isotope " + name);
                fields[i] = slot;
                last = i;
            }
            if (temperature < 0)
                throw std::invalid_argument("Missing MESA logT or temperature");
            return last;
        }

        bool uses(int i) const override {
            return i == temperature || fields[i] != -1;
        }

        void set(int i, double value) override {
            if (i == temperature) {
                if (log && (value < 3 || value > 13))
                    throw std::invalid_argument("MESA logT outside Helmholtz table");
                current.temperature = log ? std::pow(10., value) : value;
            } else {
                if (value < 0 || value > 1)
                    throw std::invalid_argument("Invalid MESA isotope mass fraction");
                if (fields[i] < 0) {
                    if (value > 1.e-10)
                        throw std::invalid_argument("MESA isotope absent from the nuclear network");
                    return;
                }
                current.x[fields[i]] = value;
            }
        }

        double pressure(double rho, double mass) override {
            if (!(mass > 0 && rho > 0 && current.temperature > 0))
                throw std::invalid_argument("Expected positive enclosed mass, density and temperature");
            double const sum = std::accumulate(current.x.begin(), current.x.end(), 0.);
            if (!(std::abs(sum - 1) <= 1.e-10))
                throw std::invalid_argument(
                    "MESA fractions for the active network must sum to one. Check unsupported isotopes");
            for (auto& x : current.x)
                x /= sum;
            current.mass = mass;
            zones.push_back(current);
            return evaluate(rho, current.temperature, current.x).pressure.value;
        }
    };

    Material material(double density, double temperature, nuclear::Fractions const& x) {
        auto const& h = getOptions().hydro;
        auto const gas = evaluate(density * h.densityUnit, temperature, x);
        double const v2 = h.velocityUnit * h.velocityUnit;
        Material result{temperature, gas.pressure.value / (h.densityUnit * v2),
            density * (gas.energy.value / v2), {}};
        for (std::size_t s = 0; s < x.size(); ++s)
            result.partial[s] = density * x[s];
        return result;
    }

    // Integrate overlapping mass intervals in one outward-to-inward sweep.
    // Give cells of equal density exactly the same shell average.
    void mapStar(Data& data, Profile const& profile, int star, double& pressure) {
        auto const& model = data.model;
        auto const& rho = model.density;
        int const n = model.width, m = n / 2;
        int const end = model.reflectedX ? m : n;
        struct Ranked {
            std::size_t index, destination;
        };
        std::vector<Ranked> order;
        long double total = 0;
        for (int i = 0; i < end; ++i) {
            if (model.component(i) != star)
                continue;
            for (int j = m; j < n; ++j)
                for (int k = m; k < n; ++k) {
                    auto const index = (std::size_t(i) * n + j) * n + k;
                    if (rho[index] == 0)
                        continue;
                    if (model.primaryFraction(i) != 1 - star)
                        throw std::runtime_error("White dwarfs need a resolved vacuum gap at L1");
                    total += rho[index];
                    order.push_back({index, data.occupied.size() + order.size()});
                }
        }
        data.occupied.resize(data.occupied.size() + order.size());
        std::ranges::sort(order, {}, [&](Ranked cell) { return rho[cell.index]; });
        auto const& zones = profile.zones;
        long double const mass = zones.front().mass;
        double const volume = (model.reflectedX ? 8. : 4.) / (double(n) * n * n);
        double const floor = data.background.conserved[3];
        std::size_t zone = 0;
        long double used = 0;
        for (std::size_t a = 0; a < order.size();) {
            double const d = rho[order[a].index];
            auto b = a + 1;
            while (b < order.size() && rho[order[b].index] == d)
                ++b;
            long double const shell = (b - a) * static_cast<long double>(d);
            long double const finish = used + shell;
            double t = 0;
            nuclear::Fractions x{};
            while (used < finish) {
                long double const edge = zone + 1 == zones.size() ? finish :
                    (mass - zones[zone + 1].mass) * total / mass;
                long double const next = std::min(finish, edge);
                double const weight = double((next - used) / shell);
                auto const& z = zones[zone];
                t += weight * z.temperature;
                for (std::size_t s = 0; s < x.size(); ++s)
                    x[s] += weight * z.x[s];
                used = next;
                if (used == edge && zone + 1 < zones.size())
                    ++zone;
            }
            auto const& bg = data.background.material;
            if (d < floor) {
                double const f = d / floor;
                t = std::lerp(bg.temperature, t, f);
                for (std::size_t s = 0; s < x.size(); ++s)
                    x[s] = std::lerp(bg.partial[s] / floor, x[s], f);
            }
            auto const gas = material(std::max(d, floor), t, x);
            double const dv = volume * (b - a);
            data.atmosphereMass -= dv * std::min(d, floor);
            pressure += gas.pressure * dv;
            for (; a < b; ++a) {
                auto const [i, destination] = order[a];
                data.pressureError += volume * std::abs(gas.pressure -
                    model.state(int(i / n / n), int(i / n % n), int(i % n)).pressure);
                data.occupied[destination] = {i, gas};
            }
        }
    }
}    // namespace

void Data::checkConfiguration() const {
    auto const& opt = getOptions();
    auto const& h = opt.hydro;
    if (!opt.burn.hydro || !h.localPlasma() || h.localSaha || h.integrator != "rk" ||
        opt.grid.scale.enabled() || opt.grid.omega.rotating() ||
        h.species != int(nuclear::count) || !std::ranges::equal(slot, opt.burn.slot) ||
        h.densityUnit != densityUnit || h.velocityUnit != velocityUnit ||
        opt.burn.timeUnit * velocityUnit != lengthUnit)
        throw std::invalid_argument("Expected the same prepared nuclear Helmholtz units and slots");
    nuclear::Network const network(h.composition);
    for (std::size_t i = 0; i < slot.size(); ++i)
        if (slot[i] != network.transportSlot(i))
            throw std::invalid_argument("Nuclear transport order differs from the prepared slots");
}

Data solve(int width, scf::Parameters p, gravity::Options g, Atmosphere atmosphere) {
    auto const& opt = getOptions();
    auto const& h = opt.hydro;
    Data data{};
    data.lengthUnit = opt.burn.timeUnit * h.velocityUnit;
    data.densityUnit = h.densityUnit;
    data.velocityUnit = h.velocityUnit;
    data.gravitationalConstant = newton * h.densityUnit * opt.burn.timeUnit * opt.burn.timeUnit;
    if (opt.burn.slot.size() != nuclear::count || !(atmosphere.density > 0) ||
        !(atmosphere.temperature > 0) || !(data.lengthUnit > 0 && h.velocityUnit > 0 &&
            h.densityUnit > 0 && std::isfinite(data.lengthUnit)))
        throw std::invalid_argument("Invalid white dwarf units, atmosphere or nuclear setup");
    std::ranges::copy(opt.burn.slot, data.slot.begin());
    data.checkConfiguration();
    if (p.contact || p.freeMassRatio || (!p.binary && !p.star[1].mesaProfile.empty()))
        throw std::invalid_argument("Expected a single star or a detached MESA binary");
    g.gravitationalConstant = data.gravitationalConstant;
    double const length = data.lengthUnit;
    double const massUnit = h.densityUnit * length * length * length;
    scf::detail::Physical fixed{h.densityUnit, h.velocityUnit * h.velocityUnit};
    std::array<Profile, 2> profiles;
    std::array<double, 2> masses{};
    int const count = p.binary ? 2 : 1;
    for (int s = 0; s < count; ++s) {
        auto const& input = p.star[s];
        if (input.mesaProfile.empty() || input.mesaCoreRadius || input.mesaParticle ||
            input.mesaMass)
            throw std::invalid_argument(
                "White dwarf needs an intact MESA profile without core or mass overrides");
        auto& profile = profiles[s];
        fixed.profile[s] = std::make_shared<scf::MesaProfile>(input, &profile);
        auto& zones = profile.zones;
        if (profile.reversed)
            std::ranges::reverse(zones);
        for (std::size_t i = 1; i < zones.size(); ++i)
            if (!(zones[i].mass < zones[i - 1].mass))
                throw std::invalid_argument("MESA enclosed mass must increase outward");
        masses[s] = zones.front().mass * solarMass / massUnit;
        fixed.radius[s] = profile.radiusCm / length;
        if (!(fixed.radius[s] < .5 && fixed.radius[s] * width >= 4))
            throw std::invalid_argument("MESA radius needs at least four cells and room in the box");
    }
    if (p.binary) {
        p.massRatio = masses[1] / masses[0];
        if (p.massRatio > 1)
            throw std::invalid_argument("List the more massive white dwarf first");
    } else
        p.size = fixed.radius[0];
    data.model = scf::detail::solvePhysical(width, masses[0] + masses[1], p, g, fixed);
    nuclear::Fractions x{};
    auto const& ids = nuclear::isotopes();
    auto const helium = std::ranges::find_if(ids, [](auto id) { return id.Z == 2 && id.A == 4; });
    if (helium == ids.end())
        throw std::invalid_argument("White dwarf atmosphere requires network He4");
    x[data.slot[helium - ids.begin()]] = 1;
    double const floor = atmosphere.density / h.densityUnit;
    auto& bg = data.background;
    bg.material = material(floor, atmosphere.temperature, x);
    bg.conserved = {0, 0, 0, floor, bg.material.internal};
    data.atmosphereMass = floor;
    double pressure = 0;
    for (int s = 0; s < (data.model.reflectedX ? 1 : count); ++s)
        mapStar(data, profiles[s], s, pressure);
    auto const& model = data.model;
    data.pressureError /= model.pressureIntegral;
    data.virialError = std::abs((2 * model.kinetic + model.virial + 3 * pressure) / model.virial);
    if (!(data.pressureError < .05 && data.virialError < .05 &&
            data.atmosphereMass < 1.e-5 * (masses[0] + masses[1])))
        throw std::runtime_error("White dwarf equilibrium failed. Check mesh, profiles and atmosphere. "
            "Relative pressure error " + std::to_string(data.pressureError) +
            ", virial error " + std::to_string(data.virialError));
    return data;
}

Cell Data::cell(int i, int j, int k) const {
    int const n = model.width;
    if (i < 0 || i >= n || j < 0 || j >= n || k < 0 || k >= n)
        throw std::out_of_range("White dwarf mesh index");
    auto const rho = model.density[(std::size_t(i) * n + j) * n + k];
    if (!rho)
        return background;
    int const a = model.reflectedX ? std::min(i, n - 1 - i) : i;
    auto const index = (std::size_t(a) * n + std::max(j, n - 1 - j)) * n + std::max(k, n - 1 - k);
    auto const it = std::ranges::lower_bound(occupied, index, {}, &Entry::index);
    auto const pos = [&](int l) { return (l + .5 - n / 2) * model.spacing; };
    auto const v = model.velocity(pos(i), pos(j), pos(k));
    double const d = std::max(rho, background.conserved[3]);
    Cell result{{0, 0, 0, d, it->material.internal}, it->material};
    for (int axis = 0; axis < 3; ++axis) {
        result.conserved[axis] = d * v[axis];
        result.conserved[4] += .5 * d * v[axis] * v[axis];
    }
    return result;
}

}    // namespace white_dwarf
