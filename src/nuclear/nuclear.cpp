#include <algorithm>
#include <cfenv>
#include <cmath>
#include <numeric>
#include <stdexcept>

#include "backend.hpp"
#ifdef OCTOII_NUCLEAR_CUDA
#include "cuda_backend.hpp"
#include "nuclear_gpu.hpp"
#endif

namespace nuclear {
namespace {

    // Newton iterates and cold EOS trial points may raise exceptions even if
    // the accepted state is valid. Preserve the caller's traps on every exit.
    struct FloatingEnvironment {
        std::fenv_t saved;
        FloatingEnvironment() {
            if (std::feholdexcept(&saved)) {
                throw std::runtime_error("Cannot save floating point environment");
            }
        }
        ~FloatingEnvironment() {
            std::fesetenv(&saved);
        }
    };

    Isotopes pureIsotopes(chemistry::Composition const& composition) {
        if (composition.size() != count) {
            throw std::invalid_argument("Nuclear network requires one slot per evolved isotope");
        }
        Isotopes order{};
        for (std::size_t i = 0; i < count; ++i) {
            auto const parts = composition[i];
            if (parts.size() != 1 || parts[0].massFraction != 1) {
                throw std::invalid_argument("A reacting slot must contain a single pure isotope");
            }
            auto const id = parts[0].particle.nuclide();
            if (!id || id->A == 0) {
                throw std::invalid_argument("A reacting slot requires an explicit isotope");
            }
            order[i] = *id;
        }
        return order;
    }

}    // namespace

Fractions fuel(chemistry::Composition const& mixture) {
    if (mixture.size() != 1) {
        throw std::invalid_argument("Nuclear fuel must be one mixture");
    }
    Fractions x{};
    auto const& nuclei = isotopes();
    for (auto const& component : mixture[0]) {
        auto const id = component.particle.nuclide();
        if (!id || id->A == 0) {
            throw std::invalid_argument("Nuclear fuel requires explicit isotopes");
        }
        auto const it = std::ranges::find(nuclei, *id);
        if (it == nuclei.end()) {
            throw std::invalid_argument("Fuel isotope absent from the selected nuclear network");
        }
        x[it - nuclei.begin()] += component.massFraction;
    }
    return x;
}

Network::Network() {
    std::iota(slot_.begin(), slot_.end(), 0);
}

Network::Network(chemistry::Composition const& c)
  : Network(pureIsotopes(c)) {}

Network::Network(std::span<chemistry::Nuclide const> order) {
    if (order.size() != count) {
        throw std::invalid_argument("Unexpected nuclear species count");
    }
    auto const& nuclei = isotopes();
    for (std::size_t i = 0; i < count; ++i) {
        auto const it = std::ranges::find(order, nuclei[i]);
        if (it == order.end()) {
            throw std::invalid_argument("Missing or duplicate isotope in nuclear species order");
        }
        slot_[i] = static_cast<std::uint8_t>(it - order.begin());
    }
}

helmholtz::Composition detail::composition(Fractions const& x) {
    auto const& nuclei = isotopes();
    double ions = 0, electrons = 0, sum = 0;
    for (std::size_t i = 0; i < count; ++i) {
        if (!(x[i] >= 0 && x[i] <= 1)) {
            throw std::invalid_argument("Invalid nuclear mass fraction");
        }
        sum += x[i];
        double const molar = x[i] / nuclei[i].A;
        ions += molar;
        electrons += molar * nuclei[i].Z;
    }
    if (std::abs(sum - 1) > 1.e-12 || !(electrons > 0)) {
        throw std::invalid_argument("Nuclear burn requires normalized X and positive Ye");
    }
    return {1 / ions, electrons / ions};
}

Burn Network::burn(double rho, double temperature, double dt, std::span<double> x) const {
    return advance(rho, temperature, dt, x, nullptr, nullptr);
}

Burn Network::burnConserved(double rho, double dt, std::span<double> rhoX, double& internalEnergy,
    double& totalEnergy) const {
    return advance(rho, internalEnergy, dt, rhoX, &internalEnergy, &totalEnergy);
}

Burn Network::advance(double rho, double thermal, double dt, std::span<double> values,
    double* internalEnergy, double* totalEnergy, double limit) const {
    FloatingEnvironment guard;
    if (internalEnergy &&
        (internalEnergy == totalEnergy ||
            !(std::isfinite(*totalEnergy) && *totalEnergy >= thermal))) {
        throw std::invalid_argument("Invalid nuclear cell energies");
    }
    if (values.size() != count || !(dt >= 0 && std::isfinite(dt))) {
        throw std::invalid_argument("Invalid nuclear cell state or duration");
    }
    return integrateCell(rho, thermal, dt, values, internalEnergy, totalEnergy, limit);
}

Burn Network::burnParcel(double rho, double seconds, std::span<double> values,
    double& thermal, double& total, double limit) const {
#ifndef NDEBUG
    return advance(rho, thermal, seconds, values, &thermal, &total, limit);
#else
    // HydroBurnStep checked seconds and the species count. This pure thermal
    // parcel has identical internal and total energy in distinct storage.
    FloatingEnvironment guard;
    return integrateCell(rho, thermal, seconds, values, &thermal, &total, limit);
#endif
}

Burn Network::integrateCell(double rho, double thermal, double dt, std::span<double> values,
    double* internalEnergy, double* totalEnergy, double limit) const {
    if (!(rho > 0 && std::isfinite(rho) && thermal > 0 && std::isfinite(thermal)))
        throw std::invalid_argument("Invalid nuclear cell state or duration");
    double const scale = internalEnergy ? rho : 1;
    Fractions x;
    for (std::size_t i = 0; i < count; ++i) {
        x[i] = values[slot_[i]] / scale;
    }
    auto const initial = detail::composition(x);
    double heat, t;
    helmholtz::Composition final;
#ifdef OCTOII_NUCLEAR_CUDA
    if (dt > 0 && astro_cuda::enabled(1)) {
        std::array<double, count + 2> point;
        point[0] = rho;
        point[1] = thermal / scale;
        std::ranges::copy(x, point.begin() + 2);
        gpu::solve(point, 1, dt, internalEnergy ? gpu::Input::specificEnergy : gpu::Input::temperature);
        t = point[0];
        heat = point[1];
        std::copy_n(point.begin() + 2, count, x.begin());
        final = detail::composition(x);
    } else
#endif
    {
        auto const& table = detail::eos();
        double const temperature =
            internalEnergy ? table.temperature_from_energy(rho, thermal / rho, initial) : thermal;
        if (!(temperature > helmholtz::minimum_temperature && temperature < 1.e11)) {
            throw std::out_of_range("Temperature outside the nuclear integration range");
        }
        double const energy = internalEnergy ?
            thermal / rho :
            table.evaluate({temperature, rho, initial.abar, initial.zbar}).total.energy.value;
        if (dt == 0) {
            return {temperature, 0, initial.zbar / initial.abar};
        }
        if constexpr (name == "aprox13") {
            if (limit > 0 && detail::negligible(rho, temperature, dt, energy, initial, x, limit))
                return {temperature, 0, initial.zbar / initial.abar};
        }

        heat = detail::integrate(rho, temperature, dt, x);
        final = detail::composition(x);
        t = table.temperature_from_energy(rho, energy + heat, final, temperature);
        if (!(t > helmholtz::minimum_temperature && t < 1.e11)) {
            throw std::runtime_error("Burn ended outside the nuclear integration range");
        }
    }
    // Publish only after the complete solve and EOS inversion have succeeded.
    if (internalEnergy) {
        double const delta = rho * heat;
        double const internal = *internalEnergy + delta;
        double const total = *totalEnergy + delta;
        if (!(internal > 0 && total >= internal && std::isfinite(total))) {
            throw std::overflow_error("Invalid energy after nuclear burn");
        }
        *internalEnergy = internal;
        *totalEnergy = total;
    }
    for (std::size_t i = 0; i < count; ++i) {
        values[slot_[i]] = scale * x[i];
    }
    return {t, heat, final.zbar / final.abar};
}

}    // namespace nuclear
