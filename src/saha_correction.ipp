// Thermodynamic corrections to the atomic HELM result.
#pragma once

#include <cmath>

namespace stellar_eos {
namespace {

    // HELM already counts each nucleus as a monatomic particle. Take H2
    // and D2 at rest as the energy zeros. Each free nucleus carries half
    // its homonuclear binding energy, so the HD ground energy is
    // (D_H2 + D_D2)/2 - D_HD. Preserve the isotope exchange heat.
    void molecularCorrection(Hydrogen const& gas, Equilibrium const& eq, double rho, double t,
        double offsetT, double offsetRho, SahaState& s) {
        constexpr double unit = avo * k;
        s.energy.value += 0.5 * unit * (gas.h * hh.binding + gas.d * dd.binding);
        s.entropy -= unit * (gas.h * std::log(eq.freeH) + gas.d * std::log(eq.freeD));
        auto const correct = [&](Molecule const& pair, Moment const& n, int loss = 1) {
            double const number = unit * n.value;
            double const nt = unit * (n.dLogT / t + n.dEta * offsetT);
            double const nr = unit * (n.dLogRho / rho + n.dEta * offsetRho);
            s.pressure.value -= loss * number * rho * t;
            s.pressure.dTemperature -= loss * rho * (number + t * nt);
            s.pressure.dDensity -= loss * t * (number + rho * nr);
            s.energy.value -= number * pair.gap;
            s.energy.dTemperature += number * (pair.cv - 1.5 * loss) - nt * pair.gap;
            s.energy.dDensity -= nr * pair.gap;
            s.entropy -= number * (loss + pair.gap / t);
        };
        if (gas.he > 0) {
            s.entropy -= unit * gas.he * std::log(eq.freeHe);
            correct(gas.hehPlus, eq.hehPlus);
            correct(gas.hedPlus, eq.hedPlus);
        }
        if (gas.li > 0) {
            s.entropy -= unit * gas.li * std::log(eq.freeLi);
            correct(gas.lih, eq.lih);
            correct(gas.lid, eq.lid);
            correct(gas.lihPlus, eq.lihPlus);
            correct(gas.lidPlus, eq.lidPlus);
        }
        if (gas.carbon > 0 || gas.oxygen > 0) {
            // Linear per-nucleus energy references preserve mixing energy
            // and set the CO and H2O ground states to zero alongside H2.
            constexpr double oxygenZero = waterBinding - hh.binding;
            constexpr double carbonZero = coBinding - oxygenZero;
            s.energy.value += unit * (gas.carbon * carbonZero + gas.oxygen * oxygenZero);
            s.entropy -= unit * (gas.carbon * std::log(eq.freeCarbon) +
                gas.oxygen * std::log(eq.freeOxygen));
            if (gas.carbonHydrides()) {
                correct(gas.ch, eq.ch);
                correct(gas.cd, eq.cd);
                correct(gas.chPlus, eq.chPlus);
                correct(gas.cdPlus, eq.cdPlus);
                if (gas.methylene()) {
                    correct(gas.ch2, eq.ch2, 2);
                    correct(gas.chd, eq.chd, 2);
                    correct(gas.cd2, eq.cd2, 2);
                    correct(gas.ch2Plus, eq.ch2Plus, 2);
                    correct(gas.chdPlus, eq.chdPlus, 2);
                    correct(gas.cd2Plus, eq.cd2Plus, 2);
                }
            }
            correct(gas.co, eq.co);
            if (gas.hcoPlus.association > 0 || gas.dcoPlus.association > 0) {
                correct(gas.hcoPlus, eq.hcoPlus, 2);
                correct(gas.dcoPlus, eq.dcoPlus, 2);
            }
            correct(gas.oh, eq.oh);
            correct(gas.h2o, eq.h2o, 2);
            if (gas.oxygenIons) {
                correct(gas.coPlus, eq.coPlus);
                correct(gas.ohPlus, eq.ohPlus);
                correct(gas.h2oPlus, eq.h2oPlus, 2);
                correct(gas.h3oPlus, eq.h3oPlus, 3);
            }
            if (gas.od.association > 0) {
                correct(gas.od, eq.od);
                correct(gas.hdo, eq.hdo, 2);
                correct(gas.d2o, eq.d2o, 2);
            }
            if (gas.heavyOxygenIons) {
                correct(gas.odPlus, eq.odPlus);
                correct(gas.hdoPlus, eq.hdoPlus, 2);
                correct(gas.d2oPlus, eq.d2oPlus, 2);
                correct(gas.h2doPlus, eq.h2doPlus, 3);
                correct(gas.hd2oPlus, eq.hd2oPlus, 3);
                correct(gas.d3oPlus, eq.d3oPlus, 3);
            }
        }
        if (gas.h > 0)
            correct(gas.h2, eq.h2);
        if (gas.h2Plus.association > 0) {
            correct(gas.h2Plus, eq.h2Plus);
            correct(gas.h3Plus, eq.h3Plus, 2);
        }
        if (gas.d > 0) {
            correct(gas.d2, eq.d2);
            if (gas.d2Plus.association > 0) {
                correct(gas.d2Plus, eq.d2Plus);
                correct(gas.d3Plus, eq.d3Plus, 2);
                if (gas.h > 0) {
                    correct(gas.hdPlus, eq.hdPlus);
                    correct(gas.h2dPlus, eq.h2dPlus, 2);
                    correct(gas.hd2Plus, eq.hd2Plus, 2);
                }
            }
            if (gas.h > 0)
                correct(gas.hdGas, eq.hdGas);
        }
    }

}    // namespace
}    // namespace stellar_eos
