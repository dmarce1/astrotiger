// F. X. Timmes's multistage Saha model coupled to the HELM electron table.
// See https://cococubed.com/code_pages/eos_ionize.shtml (public_ionization.f).
#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>

#include <helmholtz/device.hpp>

#include "physical_constants.hpp"
#include "saha.hpp"
#include "saha_data.hpp"
#include "saha_inventory.ipp"
#include "saha_molecules.ipp"
#include "saha_correction.ipp"

namespace stellar_eos {
namespace {

    constexpr double ev = PhysicalConstants::electronVolt<double>();
    constexpr double qe = PhysicalConstants::elementaryCharge<double>();
    constexpr double densityScale = 0.1;
    constexpr double diluteMaxTemperature = 5e7;

    // A molecule and its cation have identical stoichiometry. Eliminate
    // their ratio at fixed electron potential, then recover both moments.
    struct MolecularIon {
        double neutral = 1, positive = 0;
        Response change{};

        double combine(Molecule const& a, Molecule const& b, double threshold, double t,
            double factor, double slope) {
            double const ion = b.association * factor;
            double const total = a.association + ion;
            if (total > 0) {
                neutral = a.association / total;
                positive = ion / total;
                change = {slope, (threshold + a.gap - b.gap) / t, 0};
            }
            return total;
        }

        // Use the actual atomic C and C+ populations, including the Saha
        // exponent guards. Both channels bind a neutral hydrogen isotope.
        double carbonPair(IonStages const& c, Molecule const& a, Molecule const& b, double t) {
            double const atom = c.atom * a.association, ion = c.ion * b.association;
            double const sum = atom + ion;
            if (sum > 0) {
                neutral = atom / sum;
                positive = ion / sum;
                change = c.positive + (-1) * c.neutral;
                change.temp += (a.gap - b.gap) / t;
            }
            return sum;
        }

        void split(Response rate, double number, Moment& molecule, Moment& ion) const {
            molecule = (rate + (-positive) * change).population(neutral * number);
            ion = (rate + neutral * change).population(positive * number);
        }
    };

    template <bool ions, bool isotopes = false>
    void hydrogenPopulations(Hydrogen const& gas, double t, double abar, double neutralWeight,
        double logEta, double logT, double offset, PartnerStages const& he, IonStages const& li,
        IonStages const& carbon, PartnerStages const& oxygen, Equilibrium& result) {
        double const p = 1 / (1 + neutralWeight), a = neutralWeight * p;
        Response const ladder{logEta, logT, 0};
        AtomicStages const h(a, p, ladder, offset, ions ? affinity : 0, t);
        AtomicStages const d(a, p, ladder, offset, isotopes ? dAffinity : 0, t);
        double const aa = 2 * gas.h2.association * gas.h * h.atom * h.atom;
        double const bb = 2 * gas.d2.association * gas.d * d.atom * d.atom;
        double const ab = gas.hdGas.association * gas.d * h.atom * d.atom;
        double const ba = gas.hdGas.association * gas.h * h.atom * d.atom;
        double const pair = ions ? 2 * gas.h2Plus.association * gas.h * h.atom * h.ion : 0;
        double const triple = ions ? 3 * gas.h3Plus.association * gas.h * gas.h * h.atom * h.atom * h.ion : 0;
        Inventory light{aa + pair, triple, ab, 0, 0}, heavy{bb, 0, ba, 0, 0};
        double x, y, ddPair = 0, mixed = 0;
        if constexpr (isotopes) {
            ddPair = 2 * gas.d2Plus.association * gas.d * d.atom * d.ion;
            mixed = gas.hdPlus.association * d.atom * h.ion;
            double const hhd = gas.h2dPlus.association * h.atom * d.atom * h.ion;
            double const hdd = gas.hd2Plus.association * d.atom * d.atom * h.ion;
            light.xy += mixed * gas.d;
            light.xxy = 2 * hhd * gas.h * gas.d;
            light.xyy = hdd * gas.d * gas.d;
            heavy.xx += ddPair;
            heavy.xxx = 3 * gas.d3Plus.association * gas.d * gas.d * d.atom * d.atom * d.ion;
            heavy.xy += mixed * gas.h;
            heavy.xxy = 2 * hdd * gas.h * gas.d;
            heavy.xyy = hhd * gas.h * gas.h;
        }
        Oxygen balance{};
        MolecularIon coIon, ohIon, waterIon;
        MolecularIon odIon, hdoIon, d2oIon;
        MolecularIon chIon, cdIon;
        MolecularIon ch2Ion, chdIon, cd2Ion;
        if (gas.bindsCarbonOrOxygen()) {
            double co = gas.co.association, oh = gas.oh.association, water = gas.h2o.association;
            double od = gas.od.association, hdo = gas.hdo.association, d2o = gas.d2o.association;
            if (gas.oxygenIons || gas.heavyOxygenIons) {
                // Each ion releases exactly one electron. Use the same
                // shifted potential and exponent guard as the H ladder.
                double const factor = std::exp(std::clamp(-offset, -200., 200.));
                double const slope = std::abs(offset) < 200 ? -1 : 0;
                co = coIon.combine(gas.co, gas.coPlus, coIonization, t, factor, slope);
                oh = ohIon.combine(gas.oh, gas.ohPlus, ohIonization, t, factor, slope);
                water = waterIon.combine(gas.h2o, gas.h2oPlus, waterIonization, t, factor, slope);
                if (gas.heavyOxygenIons) {
                    od = odIon.combine(gas.od, gas.odPlus, odIonization, t, factor, slope);
                    hdo = hdoIon.combine(gas.hdo, gas.hdoPlus, hdoIonization, t, factor, slope);
                    d2o = d2oIon.combine(gas.d2o, gas.d2oPlus, d2oIonization, t, factor, slope);
                }
            }
            balance = {gas.carbon, gas.oxygen, gas.h, co * carbon.atom * oxygen.atom,
                oh * h.atom * oxygen.atom, water * gas.h * h.atom * h.atom * oxygen.atom};
            if (gas.oxygenIons) {
                double const atoms = gas.h * h.atom;
                balance.kHydronium = gas.h3oPlus.association * atoms * atoms * h.ion * oxygen.atom;
            }
            if (gas.hcoPlus.association > 0 || gas.dcoPlus.association > 0) {
                double const atoms = carbon.atom * oxygen.atom;
                balance.kHCO = gas.hcoPlus.association * h.ion * atoms;
                balance.kDCO = gas.dcoPlus.association * d.ion * atoms;
                balance.deuterium = gas.d;
            }
            if (gas.od.association > 0) {
                balance.deuterium = gas.d;
                balance.kOD = od * d.atom * oxygen.atom;
                balance.kHDO = hdo * h.atom * d.atom * oxygen.atom;
                balance.kD2O = d2o * gas.d * d.atom * d.atom * oxygen.atom;
                if (gas.heavyOxygenIons) {
                    // Each molecule uses just one ionization channel.
                    double const hdO = d.atom * oxygen.atom;
                    balance.kH2DO = gas.h2doPlus.association * h.atom * h.ion * hdO;
                    balance.kHD2O = gas.hd2oPlus.association * d.atom * h.ion * hdO;
                    balance.kD3O = gas.d3oPlus.association * gas.d * gas.d * d.atom * d.ion * hdO;
                }
            }
            if (gas.carbonHydrides()) {
                balance.kCH = chIon.carbonPair(carbon, gas.ch, gas.chPlus, t) * h.atom;
                balance.kCD = cdIon.carbonPair(carbon, gas.cd, gas.cdPlus, t) * d.atom;
                if (gas.methylene()) {
                    balance.kCH2 = ch2Ion.carbonPair(carbon, gas.ch2, gas.ch2Plus, t) * h.atom * h.atom;
                    balance.kCHD = chdIon.carbonPair(carbon, gas.chd, gas.chdPlus, t) * h.atom * d.atom;
                    balance.kCD2 = cd2Ion.carbonPair(carbon, gas.cd2, gas.cd2Plus, t) * d.atom * d.atom;
                }
                balance.deuterium = gas.d;
            }
            if (gas.h > 0 || balance.deuterium > 0)
                light.oxygen = &balance;
        }
        bool const lightFirst = light.oxygen || gas.h >= gas.d;
        Hydrides hydrides{}, lithium{};
        if (gas.he > 0) {
            // One dissociation channel per molecule, He + H+ or He + D+.
            double const ah = gas.hehPlus.association * he.atom * h.ion;
            double const ad = gas.hedPlus.association * he.atom * d.ion;
            hydrides = {ah * gas.he, ad * gas.he, ah * gas.h, ad * gas.d};
        }
        double lh = 0, ld = 0, lp = 0, ldp = 0;
        if (gas.li > 0) {
            lh = gas.lih.association * li.atom * h.atom;
            ld = gas.lid.association * li.atom * d.atom;
            lp = gas.lihPlus.association * li.ion * h.atom;
            ldp = gas.lidPlus.association * li.ion * d.atom;
            double const ah = lh + lp, ad = ld + ldp;
            lithium = {ah * gas.li, ad * gas.li, ah * gas.h, ad * gas.d};
            result.valid = lithium.solve(light, heavy, lightFirst, x, y, result.freeLi,
                gas.he > 0 ? &hydrides : nullptr, &result.freeHe);
        } else if (gas.he > 0) {
            result.valid = hydrides.solve(light, heavy, lightFirst, x, y, result.freeHe);
        } else if (light.oxygen || isotopes) {
            result.valid = lightFirst ? isotopeFractions(light, heavy, x, y) :
                                        isotopeFractions(heavy, light, y, x);
        } else {
            result.valid = gas.h >= gas.d || triple > 0 ?
                freeFractions(aa + pair, ab, bb, ba, triple, x, y) :
                freeFractions(bb, ba, aa + pair, ab, 0, y, x);
        }
        if (!result.valid)
            return;
        result.freeH = x * h.scale;
        result.freeD = y * d.scale;
        double const h2 = aa * x * x, d2 = bb * y * y;
        double const hInHD = ab * x * y, dInHD = ba * x * y;
        double const h2Plus = pair * x * x, h3Plus = triple * x * x * x;

        // Logarithmic derivatives of each mass-action coefficient.
        auto const rate = [t](Molecule const& m, int loss = 1) {
            return Response{0, -m.gap / t, double(loss)};
        };
        Response const hhRate = 2 * h.neutral + rate(gas.h2);
        Response const ddRate = 2 * d.neutral + rate(gas.d2);
        Response const hdRate = h.neutral + d.neutral + rate(gas.hdGas);
        Response const pairRate = h.neutral + h.positive + rate(gas.h2Plus);
        Response const tripleRate = 2 * h.neutral + h.positive + rate(gas.h3Plus, 2);
        Response u = h2 * hhRate + hInHD * hdRate;
        Response v = d2 * ddRate + dInHD * hdRate;
        if constexpr (ions)
            u = u + h2Plus * pairRate + h3Plus * tripleRate;
        Response ddIonRate{}, hdIonRate{}, hhdRate{}, hddRate{}, dddRate{};
        if constexpr (isotopes) {
            ddIonRate = d.neutral + d.positive + rate(gas.d2Plus);
            hdIonRate = d.neutral + h.positive + rate(gas.hdPlus);
            hhdRate = h.neutral + d.neutral + h.positive + rate(gas.h2dPlus, 2);
            hddRate = 2 * d.neutral + h.positive + rate(gas.hd2Plus, 2);
            dddRate = 2 * d.neutral + d.positive + rate(gas.d3Plus, 2);
            u = u + (mixed * gas.d * x * y) * hdIonRate + (light.xxy * x * x * y) * hhdRate +
                (light.xyy * x * y * y) * hddRate;
            v = v + (ddPair * y * y) * ddIonRate + (heavy.xxx * y * y * y) * dddRate +
                (mixed * gas.h * x * y) * hdIonRate + (heavy.xxy * y * y * x) * hddRate +
                (heavy.xyy * y * x * x) * hhdRate;
        }
        // Differentiate the two inventories in log x and log y.
        double hx = 1 + h2 + h2Plus + 2 * h3Plus + light.xxy * x * x * y;
        double dy = 1 + d2 + ddPair * y * y + 2 * heavy.xxx * y * y * y + heavy.xxy * y * y * x;
        double hy = y * light.cross(x, y), dx = x * heavy.cross(y, x);
        if (light.oxygen)
            hx = x * light.diagonal(x, y);    // Only the H channels outside oxygen molecules
        if (balance.deuterium > 0)
            dy = y * heavy.diagonal(y, x);
        double const z = result.freeHe;
        Response hehRate{}, hedRate{}, w{};
        double zh = 0, zd = 0;
        if (gas.he > 0) {
            hehRate = he.neutral + h.positive + rate(gas.hehPlus);
            hedRate = he.neutral + d.positive + rate(gas.hedPlus);
            double const hz = hydrides.hBound * x * z, dz = hydrides.dBound * y * z;
            zh = hydrides.boundH * x * z;
            zd = hydrides.boundD * y * z;
            // Eliminate d log z from the H and D equations. The diagonal
            // of the He row is one since both hydrides contain one He.
            w = zh * hehRate + zd * hedRate;
            hydrides.eliminate(x, y, z, hx, hy, dx, dy);
            u = u + hz * (hehRate + (-1) * w);
            v = v + dz * (hedRate + (-1) * w);
        }
        double const l = result.freeLi;
        Response lhRate{}, ldRate{}, lpRate{}, ldpRate{}, liRate{};
        double lH = 0, lD = 0;
        if (gas.li > 0) {
            // Eliminate the independent Li row just as for He, but
            // retain both charge channels for its explicit response.
            lhRate = li.neutral + h.neutral + rate(gas.lih);
            ldRate = li.neutral + d.neutral + rate(gas.lid);
            lpRate = li.positive + h.neutral + rate(gas.lihPlus);
            ldpRate = li.positive + d.neutral + rate(gas.lidPlus);
            Response const dh = (x * l) * (lh * lhRate + lp * lpRate);
            Response const dd = (y * l) * (ld * ldRate + ldp * ldpRate);
            liRate = gas.h * dh + gas.d * dd;
            lH = lithium.boundH * x * l;
            lD = lithium.boundD * y * l;
            lithium.eliminate(x, y, l, hx, hy, dx, dy);
            u = u + gas.li * dh + (-lithium.hBound * x * l) * liRate;
            v = v + gas.li * dd + (-lithium.dBound * y * l) * liRate;
        }
        Oxygen::Balance o{};
        Response coRate{}, ohRate{}, waterRate{}, oRate{};
        Response hcoRate{}, dcoRate{};
        Response chRate{}, cdRate{};
        Response ch2Rate{}, chdRate{}, cd2Rate{}, carbonShift{};
        Response odRate{}, hdoRate{}, d2oRate{}, hydroniumRate{};
        Response h2doRate{}, hd2oRate{}, d3oRate{};
        double hSlope = 0, dSlope = 0;
        if (gas.bindsCarbonOrOxygen()) {
            o = balance.at(x, y);
            coRate = carbon.neutral + oxygen.neutral + rate(gas.co);
            ohRate = h.neutral + oxygen.neutral + rate(gas.oh);
            waterRate = 2 * h.neutral + oxygen.neutral + rate(gas.h2o, 2);
            if (gas.oxygenIons) {
                coRate = coRate + coIon.positive * coIon.change;
                ohRate = ohRate + ohIon.positive * ohIon.change;
                waterRate = waterRate + waterIon.positive * waterIon.change;
                hydroniumRate = 2 * h.neutral + h.positive + oxygen.neutral + rate(gas.h3oPlus, 3);
            }
            // Each water binds one oxygen. Count both isotopes when
            // differentiating the common oxygen balance.
            double const pool = o.pool();
            Response bound = (o.co * pool) * coRate + o.oh * ohRate + o.water * waterRate;
            Response displacement{};
            if (gas.carbonHydrides()) {
                chRate = carbon.neutral + h.neutral + rate(gas.ch) + chIon.positive * chIon.change;
                cdRate = carbon.neutral + d.neutral + rate(gas.cd) + cdIon.positive * cdIon.change;
                displacement = o.oxygenated() * (o.f.cH * chRate + o.f.cD * cdRate);
                if (balance.methylene()) {
                    ch2Rate = carbon.neutral + 2 * h.neutral + rate(gas.ch2, 2) + ch2Ion.positive * ch2Ion.change;
                    chdRate = carbon.neutral + h.neutral + d.neutral + rate(gas.chd, 2) + chdIon.positive * chdIon.change;
                    cd2Rate = carbon.neutral + 2 * d.neutral + rate(gas.cd2, 2) + cd2Ion.positive * cd2Ion.change;
                    carbonShift = o.m.hh * ch2Rate + o.m.hd * chdRate + o.m.dd * cd2Rate;
                    displacement = displacement + o.oxygenated() * carbonShift;
                }
                bound = bound + (-1) * displacement;
            }
            if (balance.formyl()) {
                auto const atoms = carbon.neutral + oxygen.neutral;
                hcoRate = atoms + h.positive + rate(gas.hcoPlus, 2);
                dcoRate = atoms + d.positive + rate(gas.dcoPlus, 2);
                bound = bound + pool * (o.f.hco * hcoRate + o.f.dco * dcoRate);
            }
            if (balance.deuterium > 0) {
                odRate = d.neutral + oxygen.neutral + rate(gas.od);
                hdoRate = h.neutral + d.neutral + oxygen.neutral + rate(gas.hdo, 2);
                d2oRate = 2 * d.neutral + oxygen.neutral + rate(gas.d2o, 2);
                if (gas.heavyOxygenIons) {
                    odRate = odRate + odIon.positive * odIon.change;
                    hdoRate = hdoRate + hdoIon.positive * hdoIon.change;
                    d2oRate = d2oRate + d2oIon.positive * d2oIon.change;
                    h2doRate = h.neutral + d.neutral + h.positive + oxygen.neutral + rate(gas.h2doPlus, 3);
                    hd2oRate = 2 * d.neutral + h.positive + oxygen.neutral + rate(gas.hd2oPlus, 3);
                    d3oRate = 2 * d.neutral + d.positive + oxygen.neutral + rate(gas.d3oPlus, 3);
                    bound = bound + o.h2do * h2doRate + o.hd2o * hd2oRate + o.d3o * d3oRate;
                }
                bound = bound + o.od * odRate + o.hdo * hdoRate + o.d2o * d2oRate;
            }
            if (gas.oxygenIons)
                bound = bound + o.hydronium * hydroniumRate;
            oRate = (-1 / o.denominator) * bound;
            hSlope = o.hCount() / o.denominator;
            dSlope = o.dCount() / o.denominator;
            // Expand waterRate + oRate before subtracting the nearly
            // identical rates in the cold, water-dominated limit.
            auto const relative = [&](Response r) {
                Response sum = o.o * r + (o.co * pool) * (r + (-1) * coRate) +
                    o.oh * (r + (-1) * ohRate) + o.water * (r + (-1) * waterRate);
                if (balance.formyl())
                    sum = sum + pool * (o.f.hco * (r + (-1) * hcoRate) + o.f.dco * (r + (-1) * dcoRate));
                if (balance.deuterium > 0)
                    sum = sum + o.od * (r + (-1) * odRate) + o.hdo * (r + (-1) * hdoRate) +
                        o.d2o * (r + (-1) * d2oRate);
                if (gas.oxygenIons)
                    sum = sum + o.hydronium * (r + (-1) * hydroniumRate);
                if (gas.heavyOxygenIons)
                    sum = sum + o.h2do * (r + (-1) * h2doRate) + o.hd2o * (r + (-1) * hd2oRate) +
                        o.d3o * (r + (-1) * d3oRate);
                return (1 / o.denominator) * (sum + displacement);
            };
            u = u + o.hOH * (ohRate + oRate) + o.hWater * relative(waterRate);
            if (balance.deuterium > 0) {
                auto const exchange = relative(hdoRate);
                u = u + o.hHDO * exchange;
                v = v + o.dOD * (odRate + oRate) + o.dHDO * exchange + o.dD2O * relative(d2oRate);
            }
            if (gas.oxygenIons)
                u = u + o.hHydronium * relative(hydroniumRate);
            if (gas.heavyOxygenIons) {
                auto const q = relative(h2doRate), r = relative(hd2oRate);
                u = u + o.hH2DO * q + o.hHD2O * r;
                v = v + o.dH2DO * q + o.dHD2O * r + o.dD3O * relative(d3oRate);
            }
            if (gas.carbonHydrides()) {
                // Eliminate C after accounting for the free-O response.
                auto const& f = o.f;
                auto const a = hcoRate + oRate, b = dcoRate + oRate;
                auto const shift = (-f.cCO) * (coRate + oRate) + (-f.cHCO) * a + (-f.cDCO) * b +
                    (-f.cH) * chRate + (-f.cD) * cdRate + (-1) * carbonShift;
                u = u + f.hHCO * (a + shift) + f.hCH * (chRate + shift);
                v = v + f.dDCO * (b + shift) + f.dCD * (cdRate + shift);
                if (balance.methylene()) {
                    u = u + o.m.hHH * (ch2Rate + shift) + o.m.hHD * (chdRate + shift);
                    v = v + o.m.dDD * (cd2Rate + shift) + o.m.dHD * (chdRate + shift);
                }
            } else if (balance.formyl()) {
                // The C row removes the common response of all three
                // carbon channels. Use differences to retain trace ions.
                auto const& f = o.f;
                auto const exchange = hcoRate + (-1) * dcoRate;
                u = u + f.hHCO * (o.c * relative(hcoRate) + f.cCO * (hcoRate + (-1) * coRate) +
                    f.cDCO * exchange);
                v = v + f.dDCO * (o.c * relative(dcoRate) + f.cCO * (dcoRate + (-1) * coRate) +
                    (-f.cHCO) * exchange);
            }
            o.addSlopes(hx, hy, dx, dy);
        }
        double const det = hx * dy - hy * dx;
        Response const lx = (1 / det) * (hy * v + (-dy) * u);
        Response const ly = (1 / det) * (dx * u + (-hx) * v);
        result.h2 = (hhRate + 2 * lx).population(0.5 * gas.h * h2);
        result.hdGas = (hdRate + lx + ly).population(gas.h * hInHD);
        result.d2 = (ddRate + 2 * ly).population(0.5 * gas.d * d2);
        auto const add = [](Moment& m, Moment const& n, double factor) {
            m.value += factor * n.value;
            m.dEta += factor * n.dEta;
            m.dLogT += factor * n.dLogT;
            m.dLogRho += factor * n.dLogRho;
        };
        // Only the free fraction of each partner occupies atomic stages.
        auto const freeStages = [](Moment const& m, double fraction, Response slope) {
            Moment free = slope.population(fraction * m.value);
            free.dEta += fraction * m.dEta;
            free.dLogT += fraction * m.dLogT;
            return free;
        };
        Moment charged = (lx + h.positive).population(gas.h * x * h.ion);
        add(charged, (ly + d.positive).population(gas.d * y * d.ion), 1);
        if (gas.he > 0) {
            Response const lz = (-1) * (w + zh * lx + zd * ly);
            result.hehPlus = (hehRate + lx + lz).population(gas.h * hydrides.hBound * x * z);
            result.hedPlus = (hedRate + ly + lz).population(gas.d * hydrides.dBound * y * z);
            add(charged, result.hehPlus, 1);
            add(charged, result.hedPlus, 1);
            result.charge = freeStages(he.charge, z, lz);
            result.energy = freeStages(he.energy, z, lz);
        }
        if (gas.li > 0) {
            Response const ll = (-1) * (liRate + lH * lx + lD * ly);
            double const hLi = gas.h * gas.li * x * l, dLi = gas.d * gas.li * y * l;
            result.lih = (lhRate + lx + ll).population(lh * hLi);
            result.lid = (ldRate + ly + ll).population(ld * dLi);
            result.lihPlus = (lpRate + lx + ll).population(lp * hLi);
            result.lidPlus = (ldpRate + ly + ll).population(ldp * dLi);
            add(result.charge, freeStages(li.charge, l, ll), 1);
            add(result.energy, freeStages(li.energy, l, ll), 1);
            // The positive hydrides dissociate into Li+ and a neutral
            // atom, so charge the Li threshold instead of hydrogen's.
            Moment positive = result.lihPlus;
            add(positive, result.lidPlus, 1);
            add(result.charge, positive, abar);
            add(result.energy, positive, avo * ev * atomic::potential[3]);
        }
        if (gas.bindsCarbonOrOxygen()) {
            Response const lo = oRate + (-hSlope) * lx + (-dSlope) * ly;
            Response lc = (-balance.kCO * gas.oxygen * o.o * o.c) * (coRate + lo);
            result.freeCarbon = o.c;
            result.freeOxygen = o.o;
            auto const ionize = [&](Moment const& ion, double threshold) {
                add(result.charge, ion, abar);
                add(result.energy, ion, avo * k * threshold);
            };
            if (balance.formyl())
                lc = lc + (-o.f.cHCO) * (hcoRate + lx + lo) + (-o.f.cDCO) * (dcoRate + ly + lo);
            Response co = o.c * (coRate + lo);
            if (gas.carbonHydrides()) {
                auto const a = chRate + lx, b = cdRate + ly;
                lc = lc + (-o.f.cH) * a + (-o.f.cD) * b;
                co = co + o.f.cH * (coRate + lo + (-1) * a) + o.f.cD * (coRate + lo + (-1) * b);
                if (balance.methylene()) {
                    auto const hh = ch2Rate + 2 * lx, hd = chdRate + lx + ly, dd = cd2Rate + 2 * ly;
                    lc = lc + (-o.m.hh) * hh + (-o.m.hd) * hd + (-o.m.dd) * dd;
                    co = co + o.m.hh * (coRate + lo + (-1) * hh) + o.m.hd * (coRate + lo + (-1) * hd) +
                        o.m.dd * (coRate + lo + (-1) * dd);
                    ch2Ion.split(hh + lc, gas.carbon * o.m.hh, result.ch2, result.ch2Plus);
                    chdIon.split(hd + lc, gas.carbon * o.m.hd, result.chd, result.chdPlus);
                    cd2Ion.split(dd + lc, gas.carbon * o.m.dd, result.cd2, result.cd2Plus);
                }
                chIon.split(a + lc, gas.carbon * o.f.cH, result.ch, result.chPlus);
                cdIon.split(b + lc, gas.carbon * o.f.cD, result.cd, result.cdPlus);
                // Charge and ionization energy transferred from the C+ ladder.
                Moment positive = result.chPlus;
                add(positive, result.cdPlus, 1);
                if (balance.methylene()) {
                    add(positive, result.ch2Plus, 1);
                    add(positive, result.chdPlus, 1);
                    add(positive, result.cd2Plus, 1);
                }
                add(result.charge, positive, abar);
                add(result.energy, positive, avo * ev * atomic::potential[15]);
            }
            if (balance.formyl()) {
                auto const& f = o.f;
                auto const hr = hcoRate + lx, dr = dcoRate + ly;
                co = co + f.cHCO * (coRate + (-1) * hr) + f.cDCO * (coRate + (-1) * dr);
                result.hcoPlus = (hr + lc + lo).population(gas.oxygen * f.hco);
                result.dcoPlus = (dr + lc + lo).population(gas.oxygen * f.dco);
                // The bound proton or deuteron carries its original charge.
                add(charged, result.hcoPlus, 1);
                add(charged, result.dcoPlus, 1);
            }
            Response const oh = ohRate + lx + lo;
            Response const water = waterRate + 2 * lx + lo;
            if (gas.oxygenIons) {
                coIon.split(co, gas.oxygen * o.co, result.co, result.coPlus);
                ohIon.split(oh, gas.oxygen * o.oh, result.oh, result.ohPlus);
                waterIon.split(water, gas.oxygen * o.water, result.h2o, result.h2oPlus);
                result.h3oPlus = (hydroniumRate + 3 * lx + lo).population(gas.oxygen * o.hydronium);
                // Hydronium carries the proton threshold. The other ions
                // carry the ionization energy of their neutral molecule.
                add(charged, result.h3oPlus, 1);
                ionize(result.coPlus, coIonization);
                ionize(result.ohPlus, ohIonization);
                ionize(result.h2oPlus, waterIonization);
            } else {
                result.co = co.population(gas.oxygen * o.co);
                result.oh = oh.population(gas.oxygen * o.oh);
                result.h2o = water.population(gas.oxygen * o.water);
            }
            if (gas.heavyOxygenIons) {
                odIon.split(odRate + ly + lo, gas.oxygen * o.od, result.od, result.odPlus);
                hdoIon.split(hdoRate + lx + ly + lo, gas.oxygen * o.hdo, result.hdo, result.hdoPlus);
                d2oIon.split(d2oRate + 2 * ly + lo, gas.oxygen * o.d2o, result.d2o, result.d2oPlus);
                result.h2doPlus = (h2doRate + 2 * lx + ly + lo).population(gas.oxygen * o.h2do);
                result.hd2oPlus = (hd2oRate + lx + 2 * ly + lo).population(gas.oxygen * o.hd2o);
                result.d3oPlus = (d3oRate + 3 * ly + lo).population(gas.oxygen * o.d3o);
                ionize(result.odPlus, odIonization);
                ionize(result.hdoPlus, hdoIonization);
                ionize(result.d2oPlus, d2oIonization);
                add(charged, result.h2doPlus, 1);
                add(charged, result.hd2oPlus, 1);
                add(charged, result.d3oPlus, 1);
            } else if (balance.deuterium > 0) {
                result.od = (odRate + ly + lo).population(gas.oxygen * o.od);
                result.hdo = (hdoRate + lx + ly + lo).population(gas.oxygen * o.hdo);
                result.d2o = (d2oRate + 2 * ly + lo).population(gas.oxygen * o.d2o);
            }
            add(result.charge, freeStages(carbon.charge, o.c, lc), 1);
            add(result.energy, freeStages(carbon.energy, o.c, lc), 1);
            add(result.charge, freeStages(oxygen.charge, o.o, lo), 1);
            add(result.energy, freeStages(oxygen.energy, o.o, lo), 1);
        }
        if constexpr (isotopes) {
            result.dMinus = (ly + d.neutral + d.capture).population(gas.d * y * d.negative);
            result.hdPlus = (hdIonRate + lx + ly).population(gas.h * gas.d * mixed * x * y);
            result.d2Plus = (ddIonRate + 2 * ly).population(0.5 * gas.d * ddPair * y * y);
            result.d3Plus = (dddRate + 3 * ly).population(gas.d * heavy.xxx * y * y * y / 3);
            result.h2dPlus = (hhdRate + 2 * lx + ly).population(gas.d * heavy.xyy * y * x * x);
            result.hd2Plus = (hddRate + lx + 2 * ly).population(gas.h * light.xyy * x * y * y);
            add(charged, result.hdPlus, 1);
            add(charged, result.d2Plus, 1);
            add(charged, result.h2dPlus, 1);
            add(charged, result.hd2Plus, 1);
            add(charged, result.d3Plus, 1);
            add(result.energy, result.dMinus, -avo * k * dAffinity);
        }
        if constexpr (ions) {
            result.hMinus = (lx + h.neutral + h.capture).population(gas.h * x * h.negative);
            result.h2Plus = (pairRate + 2 * lx).population(0.5 * gas.h * h2Plus);
            result.h3Plus = (tripleRate + 3 * lx).population(gas.h * h3Plus / 3);
            add(charged, result.h2Plus, 1);
            add(charged, result.h3Plus, 1);
            add(result.energy, result.hMinus, -avo * k * affinity);
        }
        // The remaining ions carry one stripped H or D electron. Subtract
        // their binding energy separately in molecularCorrection.
        add(result.charge, charged, abar);
        add(result.energy, charged, avo * ev * atomic::potential[0]);
    }

    Equilibrium populations(SahaMixture const& h, Hydrogen const& h2, double rho, double t,
        double eta) {
        double const offset = eta - rho / densityScale;
        double const beta = ev / (k * t);
        Equilibrium result;
        PartnerStages he, oxygen;
        IonStages li, carbon;
        auto const addElement = [&](int z, double abundance) {
            IonStages* stages = z == 3 && h2.li > 0 ? &li : z == 6 && h2.carbonHydrides() ? &carbon : nullptr;
            auto const* chi = atomic::potential + z * (z - 1) / 2;
            auto const* g = atomic::weight + (z - 1) * (z + 2) / 2;
            double const cap = 200.0 / z;
            double saturated = 0;    // Same cap for every stage of this element.
            Moment norm, charge, energy;
            // One downward pass through all Z+1 stages. Differentiate the
            // normalized moments, including the response of the denominator.
            double w = 1, logEta = 0, logT = 0;
            for (int q = z; q > 0; --q) {
                if (stages && q == 1) {
                    stages->ion = w;
                    stages->positive = {logEta, logT, 0};
                }
                norm.add(w, logEta, logT);
                charge.add(q * w, logEta, logT);
                // Timmes uses q times the individual threshold at stage q.
                energy.add(q * w * chi[q - 1], logEta, logT);
                double const x = chi[q - 1] * beta;
                double const exponent = x + offset;
                if (exponent < -200) {
                    w = 0;
                    break;
                }
                if (exponent > 200) {
                    if (saturated == 0)
                        saturated = std::pow(10.0, cap);
                    w *= saturated;
                } else {
                    w *= (double(g[q - 1]) / g[q]) * std::exp(std::min(cap, exponent));
                    if (exponent < cap) {
                        logEta += 1;
                        logT -= x;
                    }
                }
            }
            if (z == 1 && (h2.abundance() > 0 || h2.bindsCarbonOrOxygen())) {
                if (h.sahaDeuteriumIons && h2.d > 0)
                    hydrogenPopulations<true, true>(h2, t, h.abar, w, logEta, logT, offset,
                        he, li, carbon, oxygen, result);
                else if (h.sahaHydrogenIons && h2.h > 0)
                    hydrogenPopulations<true>(h2, t, h.abar, w, logEta, logT, offset,
                        he, li, carbon, oxygen, result);
                else
                    hydrogenPopulations<false>(h2, t, h.abar, w, logEta, logT, offset,
                        he, li, carbon, oxygen, result);
                return;
            }
            norm.add(w, logEta, logT);    // Neutral atoms
            if (stages) {
                Response const minusNorm{-norm.dEta / norm.value, -norm.dLogT / norm.value, 0};
                stages->atom = w / norm.value;
                stages->neutral = Response{logEta, logT, 0} + minusNorm;
                stages->ion /= norm.value;
                stages->positive = stages->positive + minusNorm;
                stages->charge.accumulate(charge, norm, h.abar * abundance);
                stages->energy.accumulate(energy, norm, avo * ev * abundance);
                return;
            }
            if ((z == 2 && h2.he > 0) ||
                ((z == 6 || (z == 8 && h2.oxygen > 0)) && h2.bindsCarbonOrOxygen())) {
                PartnerStages& partner = z == 2 ? he : z == 6 ? static_cast<PartnerStages&>(carbon) : oxygen;
                partner.atom = w / norm.value;
                partner.neutral = {logEta - norm.dEta / norm.value, logT - norm.dLogT / norm.value, 0};
                partner.charge.accumulate(charge, norm, h.abar * abundance);
                partner.energy.accumulate(energy, norm, avo * ev * abundance);
                return;
            }
            result.charge.accumulate(charge, norm, h.abar * abundance);
            result.energy.accumulate(energy, norm, avo * ev * abundance);
        };
        // Compute the participating ladders before the coupled H/D solve.
        if (h2.li > 0)
            addElement(3, h2.li);
        if (h2.he > 0)
            addElement(2, h2.he);
        if (h2.bindsCarbonOrOxygen()) {
            if (h2.carbon > 0)
                addElement(6, h2.carbon);
            if (h2.oxygen > 0)
                addElement(8, h2.oxygen);
        }
        // Run the common balance even for hydrogen-free CO.
        if (h2.abundance() > 0 || h2.bindsCarbonOrOxygen())
            addElement(1, h2.abundance());
        auto const separate = [&](int charge) {
            return (charge != 1 || h2.abundance() == 0) && (charge != 2 || h2.he == 0) &&
                (charge != 3 || h2.li == 0) &&
                ((charge != 6 && (charge != 8 || h2.oxygen == 0)) || !h2.bindsCarbonOrOxygen());
        };
        for (auto const& n : h.fixed)
            if (separate(n.charge))
                addElement(n.charge, n.fraction / n.mass);
        for (auto const& n : h.local)
            if (n.number > 0 && separate(n.charge))
                addElement(n.charge, n.number);
        return result;
    }

    // HELM supplies electron-positron thermodynamics and kinetic eta at the
    // *free* charge. Keep all the ions, irrespective of their ionization state.
    bool thermal(helmholtz::TableView const& table, double rho, double t, double a,
        double z, helmholtz::Result& r) {
        double const ye = (1 / a) * z;
        if (ye >= 1e-16 && rho * ye >= helmholtz::minimum_electron_density) {
            return helmholtz::evaluate(table, {t, rho, a, z}, r, {false}) == helmholtz::Status::success;
        }
        // Nearly neutral, cool gas can be below the table even at ordinary
        // mass density. Use the nondegenerate, pair-free limit only here.
        if (t > diluteMaxTemperature) {
            return false;
        }
        // Anchor the classical scaling at the table edge so eta, P and e
        // are continuous through the change of representation.
        double const edge = a * std::max(1e-16, helmholtz::minimum_electron_density / rho) *
            (1 + 1e-14);
        if (helmholtz::evaluate(table, {t, rho, a, edge}, r, {false}) != helmholtz::Status::success) {
            return false;
        }
        double const ratio = z / edge;
        double const logRatio = std::log(ratio);
        auto& eta = r.electron_chemical_potential;
        eta = {eta.value + logRatio, eta.d_temperature, 1 / rho, 0, 1 / z};
        auto const& el = r.electrons_positrons;
        auto const& ion = r.ions;
        auto const& rad = r.radiation;
        double const p = ratio * el.pressure.value;
        double const e = ratio * el.energy.value;
        r.total.pressure = {rad.pressure.value + ion.pressure.value + p,
            rad.pressure.d_temperature + ion.pressure.d_temperature + ratio * el.pressure.d_temperature,
            ion.pressure.d_density + p / rho, 0, p / z};
        r.total.energy = {rad.energy.value + ion.energy.value + e,
            rad.energy.d_temperature + ion.energy.d_temperature + ratio * el.energy.d_temperature,
            rad.energy.d_density, 0, e / z};
        r.total.entropy.value = rad.entropy.value + ion.entropy.value +
            ratio * el.entropy.value - (p / (rho * t)) * logRatio;
        return true;
    }

    // Solve z = F(eta(z),T,rho) in log charge. F decreases with eta.
    // Newton is especially useful for dilute gas with exponentially small z.
    bool neutral(helmholtz::TableView const& table, SahaMixture const& h, Hydrogen const& h2,
        double rho, double t, double& z, helmholtz::Result& r, Equilibrium& eq) {
        double low = 0, high = h.zbar;
        z = high;
        // Newton can cycle between the two bracket endpoints. Preserve its
        // usual path, then force contraction as in invertSaha.
        for (int i = 0; i < 128; ++i) {
            if (!thermal(table, rho, t, h.abar, z, r)) {
                return false;
            }
            auto const& eta = r.electron_chemical_potential;
            eq = populations(h, h2, rho, t, eta.value);
            if (!eq.valid)
                return false;
            // Solve positive charge = free electrons + H- + D-. The net
            // charge can be negative away from the root, so never log it.
            auto& f = eq.charge;
            auto const& hm = eq.hMinus;
            auto const& dmIon = eq.dMinus;
            Moment const m{hm.value + dmIon.value, hm.dEta + dmIon.dEta,
                hm.dLogT + dmIon.dLogT, hm.dLogRho + dmIon.dLogRho};
            double const negative = z + h.abar * m.value;
            double const dm = h.abar * m.dEta;
            // Scale by the inferred error in z, including the sensitivity
            // to pressure ionization in cold degenerate matter.
            double const derivative = 1 - (f.dEta - dm) * eta.d_zbar;
            if (std::abs(f.value - negative) <= 2e-13 * z * derivative) {
                f.value -= h.abar * m.value;
                f.dEta -= dm;
                f.dLogT -= h.abar * m.dLogT;
                f.dLogRho -= h.abar * m.dLogRho;
                return true;
            }
            if (f.value < negative) {
                high = z;
            } else {
                low = z;
            }
            if (i < 64) {
                double const slope = (1 + dm * eta.d_zbar) * (z / negative) -
                    f.dEta * eta.d_zbar * z / f.value;
                double const next = z * std::exp(std::log(f.value / negative) / slope);
                if (next > low && next < high) {
                    z = next;
                    continue;
                }
            }
            z = low > 0 ? std::sqrt(low) * std::sqrt(high) : 0.5 * high;
        }
        return false;
    }

    // Timmes's coulomb_ion uses the nuclear Zbar and a free-electron sphere.
    // The HELM correction for a fully ionized single mean ion is disabled.
    void coulomb(SahaMixture const& h, double rho, double t, double dzdt, double dzdr,
        SahaState& s) {
        constexpr double a1 = -0.898004, b1 = 0.96786, c1 = 0.220703, d1 = -0.86097, e1 = 2.5269;
        constexpr double a2 = 0.29561, b2 = 1.9885, c2 = 0.288675;
        double const density = rho * avo * s.freeCharge / h.abar;
        double const gamma = std::pow(h.zbar, 5.0 / 3) * (qe * qe / (k * t)) *
            std::cbrt((4 * std::numbers::pi / 3) * density);
        s.coupling = gamma;
        double u, du, entropy;    // Dimensionless u and du/d(log Gamma)
        if (gamma >= 1) {
            double const x = std::sqrt(std::sqrt(gamma));
            u = a1 * gamma + b1 * x + c1 / x + d1;
            du = a1 * gamma + 0.25 * (b1 * x - c1 / x);
            entropy = e1 - 3 * b1 * x + 5 * c1 / x - d1 * (std::log(gamma) - 1);
        } else {
            double const x = c2 * gamma * std::sqrt(gamma);
            double const y = a2 * std::pow(gamma, b2);
            u = y - 3 * x;
            du = b2 * y - 4.5 * x;
            entropy = y * (b2 - 1) / b2 - x;
        }
        double const gas = avo * k / h.abar;
        double const e = gas * t * u;
        double const p = rho * e / 3;
        if (s.pressure.value + p <= 0) {
            return;
        }
        double const et = gas * (u + du * (t * dzdt / (3 * s.freeCharge) - 1));
        double const er = gas * t * du * (1 / rho + dzdr / s.freeCharge) / 3;
        s.pressure.value += p;
        s.pressure.dTemperature += rho * et / 3;
        s.pressure.dDensity += (e + rho * er) / 3;
        s.energy.value += e;
        s.energy.dTemperature += et;
        s.energy.dDensity += er;
        s.entropy += gas * entropy;
    }

}    // namespace

bool evaluateSaha(helmholtz::TableView const& table, SahaMixture const& h, double rho,
    double t, SahaState& s) {
    if (h.sahaIsoformylIons && !h.sahaFormylIons)
        return false;
    if (h.sahaDeuteratedOxygenIons && !(h.sahaDeuteratedOxygen && h.sahaOxygenIons))
        return false;
    if ((h.sahaDeuteratedOxygen || h.sahaOxygenIons || h.sahaFormylIons) && !h.sahaOxygenMolecules)
        return false;
    if (h.sahaMethylene && !h.sahaCarbonHydrides)
        return false;
    if ((h.sahaHeliumHydrides || h.sahaLithiumHydrides || h.sahaCarbonHydrides || h.sahaOxygenMolecules) &&
        !(h.sahaH2 && h.sahaDeuterium))
        return false;
    if (h.sahaDeuteriumIons && !(h.sahaH2 && h.sahaDeuterium && h.sahaHydrogenIons))
        return false;
    if ((h.fixed.empty() && h.local.empty()) || !(rho > 0 && t >= helmholtz::minimum_temperature &&
            t <= helmholtz::maximum_temperature && rho * (h.zbar / h.abar) <=
                helmholtz::maximum_electron_density)) {
        return false;
    }
    for (auto const& n : h.local)
        if (n.charge < 1 || n.charge > 30 || !(n.number >= 0))
            return false;
    helmholtz::Result r;
    Equilibrium eq;
    double z;
    Hydrogen const h2(h, rho, t);
    if (!neutral(table, h, h2, rho, t, z, r, eq)) {
        return false;
    }
    auto const& eta = r.electron_chemical_potential;
    auto const& f = eq.charge;
    auto const& u = eq.energy;
    // Implicit differentiation of neutrality, including the pressure-ionization term.
    double const denom = 1 - f.dEta * eta.d_zbar;
    double const etar = eta.d_density - 1 / densityScale;
    double const dzdt = (f.dLogT / t + f.dEta * eta.d_temperature) / denom;
    double const dzdr = (f.dEta * etar + f.dLogRho / rho) / denom;
    auto const total = [=](helmholtz::Quantity const& q) {
        return SahaState::Quantity{q.value, q.d_temperature + q.d_zbar * dzdt,
            q.d_density + q.d_zbar * dzdr};
    };
    s.freeCharge = z;
    // One O per molecule, independent of the hydrogen inventory.
    double const totalC = h2.carbon > 0 ? h2.carbon : 1;
    s.chFraction = eq.ch.value / totalC;
    s.cdFraction = eq.cd.value / totalC;
    s.chPlusFraction = eq.chPlus.value / totalC;
    s.cdPlusFraction = eq.cdPlus.value / totalC;
    s.ch2Fraction = eq.ch2.value / totalC;
    s.chdFraction = eq.chd.value / totalC;
    s.cd2Fraction = eq.cd2.value / totalC;
    s.ch2PlusFraction = eq.ch2Plus.value / totalC;
    s.chdPlusFraction = eq.chdPlus.value / totalC;
    s.cd2PlusFraction = eq.cd2Plus.value / totalC;
    double const totalO = h2.oxygen > 0 ? h2.oxygen : 1;
    s.coFraction = eq.co.value / totalO;
    s.ohFraction = eq.oh.value / totalO;
    s.h2oFraction = eq.h2o.value / totalO;
    s.odFraction = eq.od.value / totalO;
    s.hdoFraction = eq.hdo.value / totalO;
    s.d2oFraction = eq.d2o.value / totalO;
    s.coPlusFraction = eq.coPlus.value / totalO;
    s.hcoPlusFraction = eq.hcoPlus.value / totalO;
    s.dcoPlusFraction = eq.dcoPlus.value / totalO;
    s.hocPlusFraction = s.hcoPlusFraction * h2.hocShare;
    s.docPlusFraction = s.dcoPlusFraction * h2.docShare;
    s.hcoPlusFraction *= 1 - h2.hocShare;
    s.dcoPlusFraction *= 1 - h2.docShare;
    s.ohPlusFraction = eq.ohPlus.value / totalO;
    s.h2oPlusFraction = eq.h2oPlus.value / totalO;
    s.h3oPlusFraction = eq.h3oPlus.value / totalO;
    s.odPlusFraction = eq.odPlus.value / totalO;
    s.hdoPlusFraction = eq.hdoPlus.value / totalO;
    s.d2oPlusFraction = eq.d2oPlus.value / totalO;
    s.h2doPlusFraction = eq.h2doPlus.value / totalO;
    s.hd2oPlusFraction = eq.hd2oPlus.value / totalO;
    s.d3oPlusFraction = eq.d3oPlus.value / totalO;
    // The remaining fractions count H + D nuclei.
    double const totalH = h2.abundance() > 0 ? h2.abundance() : 1;
    s.h2Fraction = 2 * eq.h2.value / totalH;
    s.hdFraction = 2 * eq.hdGas.value / totalH;
    s.d2Fraction = 2 * eq.d2.value / totalH;
    s.hMinusFraction = eq.hMinus.value / totalH;
    s.h2PlusFraction = 2 * eq.h2Plus.value / totalH;
    s.h3PlusFraction = 3 * eq.h3Plus.value / totalH;
    s.dMinusFraction = eq.dMinus.value / totalH;
    s.hdPlusFraction = 2 * eq.hdPlus.value / totalH;
    s.d2PlusFraction = 2 * eq.d2Plus.value / totalH;
    s.h2dPlusFraction = 3 * eq.h2dPlus.value / totalH;
    s.hd2PlusFraction = 3 * eq.hd2Plus.value / totalH;
    s.d3PlusFraction = 3 * eq.d3Plus.value / totalH;
    s.hehPlusFraction = eq.hehPlus.value / totalH;
    s.hedPlusFraction = eq.hedPlus.value / totalH;
    s.lihFraction = eq.lih.value / totalH;
    s.lidFraction = eq.lid.value / totalH;
    s.lihPlusFraction = eq.lihPlus.value / totalH;
    s.lidPlusFraction = eq.lidPlus.value / totalH;
    double const loss = eq.lih.value + eq.lid.value + eq.lihPlus.value + eq.lidPlus.value +
        eq.hehPlus.value + eq.hedPlus.value + eq.h2.value + eq.hdGas.value +
        eq.d2.value + eq.h2Plus.value +
        eq.hdPlus.value + eq.d2Plus.value +
        2 * (eq.h3Plus.value + eq.h2dPlus.value + eq.hd2Plus.value + eq.d3Plus.value) +
        eq.co.value + eq.oh.value + 2 * eq.h2o.value +
        eq.od.value + 2 * (eq.hdo.value + eq.d2o.value) +
        eq.coPlus.value + eq.ohPlus.value + 2 * eq.h2oPlus.value + 3 * eq.h3oPlus.value +
        eq.odPlus.value + 2 * (eq.hdoPlus.value + eq.d2oPlus.value) +
        3 * (eq.h2doPlus.value + eq.hd2oPlus.value + eq.d3oPlus.value) +
        2 * (eq.hcoPlus.value + eq.dcoPlus.value) +
        eq.ch.value + eq.cd.value + eq.chPlus.value + eq.cdPlus.value +
        2 * (eq.ch2.value + eq.chd.value + eq.cd2.value +
            eq.ch2Plus.value + eq.chdPlus.value + eq.cd2Plus.value);
    s.molecularWeight = h.abar / (1 + z - loss * h.abar);
    s.eta = eta.value;
    s.ionizationEnergy = u.value;
    s.pressure = total(r.total.pressure);
    s.energy = total(r.total.energy);
    s.energy.value += u.value;
    double const offsetT = eta.d_temperature + eta.d_zbar * dzdt;
    double const offsetRho = etar + eta.d_zbar * dzdr;
    s.energy.dTemperature += u.dLogT / t + u.dEta * offsetT;
    s.energy.dDensity += u.dEta * offsetRho + u.dLogRho / rho;
    s.entropy = r.total.entropy.value + u.value / t;
    if (h2.abundance() > 0 || h2.carbon > 0 || h2.oxygen > 0)
        molecularCorrection(h2, eq, rho, t, offsetT, offsetRho, s);
    coulomb(h, rho, t, dzdt, dzdr, s);

    auto const& p = s.pressure;
    auto const& e = s.energy;
    // The pressure-ionization model is empirical. Use the characteristic
    // derivative of the actual Euler closure, without a Maxwell substitution.
    s.soundSquared = p.dDensity + (p.value / (rho * rho) - e.dDensity) *
        (p.dTemperature / e.dTemperature);
    return std::isfinite(p.value) && std::isfinite(e.value);
}

bool invertSaha(helmholtz::TableView const& table, SahaMixture const& h, double rho,
    double target, helmholtz::Variable variable, double& t, SahaState& state) {
    bool const energy = variable == helmholtz::Variable::energy;
    if (!(target > 0 && std::isfinite(target) && rho > 0 && std::isfinite(rho)) ||
        (!energy && variable != helmholtz::Variable::pressure)) {
        return false;
    }
    double low = helmholtz::minimum_temperature, high = helmholtz::maximum_temperature;
    if (rho * ((1 / h.abar) * h.zbar) < helmholtz::minimum_electron_density) {
        high = diluteMaxTemperature;
    }
    double const ideal = (energy ? target / 1.5 : target / rho) * h.abar / (avo * k * (1 + h.zbar));
    constexpr double radiation = PhysicalConstants::radiationConstant<double>();
    double const photons = std::sqrt(std::sqrt((energy ? rho * target : 3 * target) / radiation));
    t = std::clamp(std::min(ideal, photons), low, high);
    // Newton can alternate between the bracket ends in an ionization
    // transition. Keep its usual budget, then bisect in log temperature.
    // The table spans ten decades, so 56 halvings reach double precision.
    constexpr int newtonLimit = 80;
    constexpr int bisectionLimit = 56;
    for (int i = 0; i < newtonLimit + bisectionLimit; ++i) {
        if (!evaluateSaha(table, h, rho, t, state)) {
            return false;
        }
        auto const& q = energy ? state.energy : state.pressure;
        double const residual = q.value - target;
        // Require a residual even when the bracket closes at a Coulomb switch.
        // A carbon binding offset can dominate the thermal energy in cold
        // gas. Also bound the inferred temperature error for trace species
        // while a resolvable Newton correction remains inside the bracket.
        bool const refine = h.sahaCarbonHydrides && q.dTemperature > 0 &&
            std::abs(residual) > 2e-12 * t * q.dTemperature && high - low > 2e-12 * t &&
            (residual > 0 ? t > low : t < high);
        if (!refine && std::abs(residual) <= 2e-12 * target) {
            return state.pressure.value > 0 && state.energy.value > 0 &&
                state.energy.dTemperature > 0 && std::isfinite(state.energy.dTemperature) &&
                state.soundSquared > 0 && std::isfinite(state.soundSquared);
        }
        if (residual > 0) {
            high = t;
        } else {
            low = t;
        }
        if (low == high) {
            return false;
        }
        if (i + 1 < newtonLimit && q.dTemperature > 0) {
            double const next = t - residual / q.dTemperature;
            if (next > low && next < high) {
                t = next;
                continue;
            }
        }
        t = std::sqrt(low * high);
    }
    return false;
}

}    // namespace stellar_eos
