// The Timmes table is embedded once in dmarce1/helmholtz.
#include <algorithm>
#include <cfenv>
#include <cmath>
#include <ranges>
#include <vector>

#include <helmholtz/device.hpp>
#include <helmholtz/eos.hpp>

#include "helmholtz_state.hpp"
#include "saha.hpp"

namespace stellar_eos {
namespace {

    // A short Newton iteration suffices in the smooth, weakly coupled regime.
    // The separate ideal-particle and photon estimates only seed the iteration.
    // Keep the library's bracket, Coulomb branch search and noise handling for
    // difficult states. The answer must never depend on the previous cell.
    bool solve(helmholtz::TableView const& table, double rho, double target,
        helmholtz::Variable variable, double& t, helmholtz::Result& result,
        chemistry::Plasma<double> plasma) {
        using namespace helmholtz;
        constexpr double gasConstant = 8.314462618e7, radiationConstant = 7.5657e-15;
        bool const energy = variable == Variable::energy;
        double const specific = energy ? target : target / rho;
        // mu = abar / (1 + zbar). Keep the fixed-composition operation order.
        double const ideal =
            specific * plasma.abar / ((energy ? 1.5 : 1.0) * gasConstant * (1 + plasma.zbar));
        double const radiation =
            std::sqrt(std::sqrt((energy ? rho * target : 3.0 * target) / radiationConstant));
        t = std::min(ideal, radiation);
        for (int i = 0; i < 8; ++i) {
            if (evaluate(table, {t, rho, plasma.abar, plasma.zbar}, result) != Status::success ||
                result.coulomb_suppressed || result.plasma_coupling >= 1) {
                break;
            }
            auto const& q = energy ? result.total.energy : result.total.pressure;
            if (!(q.d_temperature > 0)) {
                break;
            }
            double const residual = q.value - target;
            double const step = residual / q.d_temperature;
            if (std::abs(residual) <= 1e-13 * target && std::abs(step) <= 1e-12 * t) {
                return true;
            }
            t -= step;
        }
        return temperature(table, rho, target, {plasma.abar, plasma.zbar}, variable, Component::total, t) ==
            Status::success &&
            evaluate(table, {t, rho, plasma.abar, plasma.zbar}, result) == Status::success;
    }

    Thermal invert(double rho, double target, helmholtz::Variable variable,
        chemistry::Plasma<double> plasma) {
        using namespace helmholtz;
        if (!(rho > 0 && target > 0 && plasma.abar > 0 && plasma.zbar > 0)) {
            return {};
        }
        static Eos const eos;
        static auto const table = eos.tableView();
        auto const& h = getOptions().hydro;
        // Trial temperatures, including the endpoints, can have invalid
        // derivatives. Let the EOS report status and restore the caller's traps.
        std::fenv_t env;
        std::feholdexcept(&env);
        double const density = rho * h.densityUnit;
        double const energyUnit = h.velocityUnit * h.velocityUnit;
        double const pressureUnit = h.densityUnit * energyUnit;
        target *= variable == Variable::energy ? energyUnit : pressureUnit;
        double t;
        Result result;
        Thermal gas{};
        if (h.localSaha || !h.sahaMixture.empty()) {
            SahaState state;
            auto const mixture = h.localSaha ?
                SahaMixture(plasma, h.sahaH2, h.sahaDeuterium, h.sahaHydrogenIons,
                    h.sahaDeuteriumIons, h.sahaHeliumHydrides, h.sahaLithiumHydrides,
                    h.sahaOxygenMolecules, h.sahaDeuteratedOxygen, h.sahaOxygenIons,
                    h.sahaDeuteratedOxygenIons, h.sahaFormylIons, h.sahaIsoformylIons,
                    h.sahaCarbonHydrides, h.sahaMethylene) :
                SahaMixture(h);
            if (invertSaha(table, mixture, density, target, variable, t, state)) {
                gas = {state.pressure.value / pressureUnit, std::sqrt(state.soundSquared) / h.velocityUnit,
                    state.energy.value / energyUnit, t, state.molecularWeight, state.h2Fraction,
                    state.hdFraction, state.d2Fraction, state.hMinusFraction, state.h2PlusFraction,
                    state.h3PlusFraction, state.dMinusFraction, state.hdPlusFraction, state.d2PlusFraction,
                    state.h2dPlusFraction, state.hd2PlusFraction, state.d3PlusFraction,
                    state.hehPlusFraction, state.hedPlusFraction, state.lihFraction, state.lidFraction,
                    state.lihPlusFraction, state.lidPlusFraction, state.coFraction, state.ohFraction,
                    state.h2oFraction, state.odFraction, state.hdoFraction, state.d2oFraction,
                    state.coPlusFraction, state.ohPlusFraction, state.h2oPlusFraction, state.h3oPlusFraction,
                    state.odPlusFraction, state.hdoPlusFraction, state.d2oPlusFraction,
                    state.h2doPlusFraction, state.hd2oPlusFraction, state.d3oPlusFraction,
                    state.hcoPlusFraction, state.dcoPlusFraction, state.hocPlusFraction, state.docPlusFraction,
                    state.chFraction, state.cdFraction, state.chPlusFraction, state.cdPlusFraction,
                    state.ch2Fraction, state.chdFraction, state.cd2Fraction,
                    state.ch2PlusFraction, state.chdPlusFraction, state.cd2PlusFraction};
            }
        } else if (solve(table, density, target, variable, t, result, plasma) &&
            validate(result, Component::total) == Status::success) {
            gas.pressure = result.total.pressure.value / pressureUnit;
            gas.sound = result.response.newtonian_sound_speed / h.velocityUnit;
            gas.energy = result.total.energy.value / energyUnit;
            gas.temperature = t;
            gas.molecularWeight = plasma.molecularWeight();
        }
        if (!(gas.pressure > 0 && gas.sound > 0 && gas.energy > 0 && std::isfinite(gas.pressure) &&
                std::isfinite(gas.sound) && std::isfinite(gas.energy))) {
            gas = {};
        }
        std::fesetenv(&env);
        return gas;
    }

}    // namespace

Thermal fromEnergy(double rho, double energy, chemistry::Plasma<double> plasma) {
    // Adjacent lanes in planar and uniform flows often have identical inputs.
    // Reuse an exact match only, including composition and both unit scales.
    struct Last {
        double rho, energy, abar, zbar, densityUnit, velocityUnit;
        bool sahaH2, sahaDeuterium, sahaHydrogenIons, sahaDeuteriumIons, sahaHeliumHydrides,
            sahaLithiumHydrides, sahaOxygenMolecules, sahaDeuteratedOxygen, sahaOxygenIons,
            sahaDeuteratedOxygenIons, sahaFormylIons, sahaIsoformylIons, sahaCarbonHydrides, sahaMethylene;
        Thermal gas;
    };
    thread_local Last last{};
    thread_local std::vector<Options::Hydro::Nucleus> mixture;
    // The projection buffer is scratch storage. Keep the actual abundances
    // in the key, since equal nuclear means do not imply equal populations.
    thread_local std::vector<chemistry::IonAbundance> elements;
    auto const& h = getOptions().hydro;
    if (h.localSaha && plasma.elements.empty())
        return {};
    if (!h.localSaha)
        plasma.elements = {};
    if (rho != last.rho || energy != last.energy || plasma.abar != last.abar || plasma.zbar != last.zbar ||
        h.densityUnit != last.densityUnit || h.velocityUnit != last.velocityUnit ||
        h.sahaH2 != last.sahaH2 || h.sahaDeuterium != last.sahaDeuterium ||
        h.sahaHydrogenIons != last.sahaHydrogenIons ||
        h.sahaDeuteriumIons != last.sahaDeuteriumIons ||
        h.sahaHeliumHydrides != last.sahaHeliumHydrides || h.sahaLithiumHydrides != last.sahaLithiumHydrides ||
        h.sahaOxygenMolecules != last.sahaOxygenMolecules ||
        h.sahaDeuteratedOxygen != last.sahaDeuteratedOxygen || h.sahaOxygenIons != last.sahaOxygenIons ||
        h.sahaDeuteratedOxygenIons != last.sahaDeuteratedOxygenIons || h.sahaFormylIons != last.sahaFormylIons ||
        h.sahaIsoformylIons != last.sahaIsoformylIons || h.sahaCarbonHydrides != last.sahaCarbonHydrides ||
        h.sahaMethylene != last.sahaMethylene ||
        mixture != h.sahaMixture || !std::ranges::equal(elements, plasma.elements)) {
        if (h.localSaha)
            elements.assign(plasma.elements.begin(), plasma.elements.end());
        else if (!elements.empty())
            elements.clear();
        if (mixture != h.sahaMixture) {
            mixture = h.sahaMixture;
        }
        last = {rho, energy, plasma.abar, plasma.zbar, h.densityUnit, h.velocityUnit, h.sahaH2,
            h.sahaDeuterium, h.sahaHydrogenIons, h.sahaDeuteriumIons, h.sahaHeliumHydrides,
            h.sahaLithiumHydrides, h.sahaOxygenMolecules, h.sahaDeuteratedOxygen, h.sahaOxygenIons,
            h.sahaDeuteratedOxygenIons, h.sahaFormylIons, h.sahaIsoformylIons,
            h.sahaCarbonHydrides, h.sahaMethylene,
            invert(rho, energy, helmholtz::Variable::energy, plasma)};
    }
    return last.gas;
}

Thermal fromPressure(double rho, double pressure, chemistry::Plasma<double> plasma) {
    auto const& h = getOptions().hydro;
    if (h.localSaha && plasma.elements.empty())
        return {};
    auto const gas = invert(rho, pressure, helmholtz::Variable::pressure, plasma);
    if (gas.pressure > 0 && (h.localSaha || !h.sahaMixture.empty())) {
        // Near a Coulomb switch more than one temperature may give the
        // requested energy. Never initialize a pressure we cannot recover.
        auto const recovered = fromEnergy(rho, gas.energy, plasma);
        if (std::abs(recovered.pressure - pressure) > 1e-8 * pressure) {
            return {};
        }
    }
    return gas;
}

}    // namespace stellar_eos
