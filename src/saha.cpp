// F. X. Timmes's multistage Saha model coupled to the HELM electron table.
// See https://cococubed.com/code_pages/eos_ionize.shtml (public_ionization.f).
#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>

#include <helmholtz/device.hpp>

#include "saha.hpp"
#include "saha_data.hpp"
#include "saha_molecules.ipp"

namespace stellar_eos {
namespace {

    // Retain the CGS constants used for the ionization thresholds and Coulomb fit.
    constexpr double ev = 1.602e-12, qe = 4.8032068e-10;
    constexpr double densityScale = 0.1;
    constexpr double diluteMaxTemperature = 5e7;

    // dEta is the derivative with respect to eta - rho/densityScale.
    // Molecular mass action adds an independent density dependence.
    struct Moment {
        double value = 0, dEta = 0, dLogT = 0, dLogRho = 0;

        void add(double valueIn, double logEta, double logT) {
            value += valueIn;
            dEta += valueIn * logEta;
            dLogT += valueIn * logT;
        }

        void accumulate(Moment const& sum, Moment const& norm, double scale) {
            double const mean = sum.value / norm.value;
            value += scale * mean;
            dEta += scale * ((sum.dEta - mean * norm.dEta) / norm.value);
            dLogT += scale * ((sum.dLogT - mean * norm.dLogT) / norm.value);
        }
    };

    struct Equilibrium {
        Moment charge, energy;
        Moment h2, hdGas, d2, hMinus, h2Plus, h3Plus;    // Numbers per unit mass in u
        Moment dMinus, hdPlus, d2Plus, h2dPlus, hd2Plus, d3Plus;
        Moment hehPlus, hedPlus;
        Moment lih, lid, lihPlus, lidPlus;
        double freeLi = 1;
        double freeHe = 1;    // All helium stages outside the hydrides
        double freeH = 1, freeD = 1;    // Atoms and bare nuclei, excluding anions
        bool valid = true;
    };

    // x + aa x^2 + aaa x^3 + ab xy = y + bb y^2 + ba xy = 1.
    // Eliminate y by its stable quadratic root. The remaining residual
    // increases monotonically. No subtraction of trace HD or free atoms.
    bool freeFractions(double aa, double ab, double bb, double ba, double aaa, double& x, double& y) {
        x = 2 / (1 + std::sqrt(1 + 4 * aa));
        if (aaa == 0 && ab == 0 && ba == 0) {
            y = 2 / (1 + std::sqrt(1 + 4 * bb));
            return true;
        }
        if (aaa > 1)
            x = std::min(x, 1 / std::cbrt(aaa));
        if (aaa > 0 && ab > 0) {
            // y decreases with x. Its lower bound tightens the upper
            // bound on x when almost all trace H is in HD.
            double const b = 1 + ba * x;
            double const ymin = 2 / (b + std::sqrt(b * b + 4 * bb));
            x = std::min(x, 1 / (1 + ab * ymin));
        }
        double low = 0, high = x;
        for (int i = 0; i < 56; ++i) {
            double const linear = 1 + ba * x;
            double const root = std::sqrt(linear * linear + 4 * bb);
            y = 2 / (linear + root);
            double const residual = x * (1 + (aa + aaa * x) * x + ab * y) - 1;
            if (std::abs(residual) <= 2e-15)
                return true;
            (residual > 0 ? high : low) = x;
            double const slope = 1 + (2 * aa + 3 * aaa * x) * x +
                ab * y * (1 - ba * x / root);
            double const next = x - residual / slope;
            x = next > low && next < high ? next : 0.5 * (low + high);
        }
        return false;
    }

    // Inventory of one isotope relative to its total, with free atomic
    // fractions x (this isotope) and y (other). Coefficients include
    // the number of nuclei of this isotope in each species.
    struct Inventory {
        double xx, xxx, xy, xxy, xyy;
        double single = 1;    // Free atom and its hydrides at fixed free He and Li

        double linear(double y) const {
            return single + y * (xy + xyy * y);
        }
        double total(double x, double y) const {
            return x * (linear(y) + x * (xx + xxy * y + xxx * x));
        }
        double diagonal(double x, double y) const {
            return linear(y) + x * (2 * (xx + xxy * y) + 3 * xxx * x);
        }
        double cross(double x, double y) const {
            return x * (xy + xxy * x + 2 * xyy * y);
        }

        // Solve b x + c x^2 + d x^3 = 1 from an upper bound. Positive
        // coefficients make Newton monotone, including the trace limit.
        double root(double y) const {
            double const b = linear(y), c = xx + xxy * y;
            double x = 2 / (b + std::sqrt(b * b + 4 * c));
            if (xxx * x * x * x > 1)
                x = 1 / std::cbrt(xxx);
            for (int i = 0; i < 16; ++i) {
                double const r = x * (b + x * (c + xxx * x)) - 1;
                if (std::abs(r) <= 1.e-15)
                    break;
                x -= r / (b + x * (2 * c + 3 * xxx * x));
            }
            return x;
        }
    };

    bool isotopeFractions(Inventory const& h, Inventory const& d, double& x, double& y) {
        // As x grows the D root falls. The Schur complement of the
        // conservation Jacobian is positive. Bracket the unique root.
        x = h.root(0);
        x = h.root(d.root(x));
        double low = 0, high = x;
        for (int i = 0; i < 56; ++i) {
            y = d.root(x);
            double const r = h.total(x, y) - 1;
            if (std::abs(r) <= 4.e-15)
                return std::abs(d.total(y, x) - 1) <= 4.e-15;
            (r > 0 ? high : low) = x;
            double const slope = h.diagonal(x, y) - h.cross(x, y) * d.cross(y, x) / d.diagonal(y, x);
            double const next = x - r / slope;
            x = next > low && next < high ? next : 0.5 * (low + high);
        }
        return false;
    }

    // Logarithmic responses to the shifted electron potential, log T
    // and log rho. Products in mass action become sums of responses.
    struct Response {
        double eta, temp, rho;
        Response operator+(Response b) const {
            return {eta + b.eta, temp + b.temp, rho + b.rho};
        }
        friend Response operator*(double a, Response b) {
            return {a * b.eta, a * b.temp, a * b.rho};
        }
        Moment population(double number) const {
            return {number, number * eta, number * temp, number * rho};
        }
    };

    // Fractions and normalized moments of an unbound He or Li ladder.
    struct PartnerStages {
        double atom = 0;
        Response neutral{};
        Moment charge, energy;
    };

    struct LithiumStages : PartnerStages {
        double ion = 0;
        Response positive{};
    };

    // One partner (He or Li) binds one H or D. Sum the channels
    // sharing those nuclei before solving their inventories. At fixed
    // free partner fraction z they are linear in x and y. The remaining
    // balance increases monotonically by the Schur complement of the
    // positive conservation Jacobian in log abundances.
    struct Hydrides {
        double hBound, dBound, boundH, boundD;    // Relative to the respective inventories

        void eliminate(double x, double y, double z, double& hx, double& hy,
            double& dx, double& dy) const {
            // d log z has unit diagonal since each hydride binds one partner.
            double const hz = hBound * x * z, dz = dBound * y * z;
            double const zh = boundH * x * z, zd = boundD * y * z;
            hx -= hz * zh;
            hy -= hz * zd;
            dx -= dz * zh;
            dy -= dz * zd;
        }

        bool solve(Inventory& h, Inventory& d, bool lightFirst, double& x, double& y, double& z,
            Hydrides const* helium = nullptr, double* freeHe = nullptr) const {
            double const hBase = h.single, dBase = d.single;
            double low = 0, high = 1;
            z = 1 / (1 + boundH + boundD);
            for (int i = 0; i < 56; ++i) {
                h.single = std::fma(hBound, z, hBase);
                d.single = std::fma(dBound, z, dBase);
                // For simultaneous Li and He, solve the He balance at
                // fixed free Li. The inner solve has no other partner.
                if (helium) {
                    if (!helium->solve(h, d, lightFirst, x, y, *freeHe))
                        return false;
                } else if (!(lightFirst ? isotopeFractions(h, d, x, y) : isotopeFractions(d, h, y, x))) {
                    return false;
                }
                double const u = boundH * x, v = boundD * y;
                double const r = std::fma(z, 1 + u + v, -1.);
                if (std::abs(r) <= 4.e-15)
                    return true;
                (r > 0 ? high : low) = z;
                double hx = x * h.diagonal(x, y), hy = y * h.cross(x, y);
                double dx = x * d.cross(y, x), dy = y * d.diagonal(y, x);
                if (helium)
                    helium->eliminate(x, y, *freeHe, hx, hy, dx, dy);
                double const det = hx * dy - hy * dx;
                double const hz = hBound * x * z, dz = dBound * y * z;
                double const slope = 1 + u * (1 - (dy * hz - hy * dz) / det) +
                    v * (1 - (hx * dz - dx * hz) / det);
                double const next = z - r / slope;
                z = next > low && next < high ? next : 0.5 * (low + high);
            }
            return false;
        }
    };

    struct AtomicStages {
        double atom, ion, negative, scale;
        Response neutral, positive, capture;

        AtomicStages(double a, double p, Response ladder, double offset, double binding, double t) {
            double ratio = 0;
            capture = {};
            if (binding > 0) {
                // Both anions are singlets, g(anion)/g(atom) = 1/2.
                double const exponent = offset + binding / t;
                if (exponent >= -200) {
                    ratio = 0.5 * std::exp(std::min(200., exponent));
                    if (exponent < 200)
                        capture = {1, -binding / t, 0};
                }
            }
            scale = 1 / (1 + a * ratio);
            atom = a * scale;
            ion = p * scale;
            negative = atom * ratio;
            neutral = ion * ladder + (-negative) * capture;
            positive = (-(atom + negative)) * ladder + (-negative) * capture;
        }
    };

    template <bool ions, bool isotopes = false>
    void hydrogenPopulations(Hydrogen const& gas, double t, double abar, double neutralWeight,
        double logEta, double logT, double offset, PartnerStages const& he, LithiumStages const& li,
        Equilibrium& result) {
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
            result.valid = lithium.solve(light, heavy, gas.h >= gas.d, x, y, result.freeLi,
                gas.he > 0 ? &hydrides : nullptr, &result.freeHe);
        } else if (gas.he > 0) {
            result.valid = hydrides.solve(light, heavy, gas.h >= gas.d, x, y, result.freeHe);
        } else if constexpr (isotopes) {
            result.valid = gas.h >= gas.d ? isotopeFractions(light, heavy, x, y) :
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
        PartnerStages he;
        LithiumStages li;
        auto const addElement = [&](int z, double abundance) {
            auto const* chi = atomic::potential + z * (z - 1) / 2;
            auto const* g = atomic::weight + (z - 1) * (z + 2) / 2;
            double const cap = 200.0 / z;
            double saturated = 0;    // Same cap for every stage of this element.
            Moment norm, charge, energy;
            // One downward pass through all Z+1 stages. Differentiate the
            // normalized moments, including the response of the denominator.
            double w = 1, logEta = 0, logT = 0;
            for (int q = z; q > 0; --q) {
                if (z == 3 && h2.li > 0 && q == 1) {
                    li.ion = w;
                    li.positive = {logEta, logT, 0};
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
            if (z == 1 && h2.abundance() > 0) {
                if (h.sahaDeuteriumIons && h2.d > 0)
                    hydrogenPopulations<true, true>(h2, t, h.abar, w, logEta, logT, offset, he, li, result);
                else if (h.sahaHydrogenIons && h2.h > 0)
                    hydrogenPopulations<true>(h2, t, h.abar, w, logEta, logT, offset, he, li, result);
                else
                    hydrogenPopulations<false>(h2, t, h.abar, w, logEta, logT, offset, he, li, result);
                return;
            }
            norm.add(w, logEta, logT);    // Neutral atoms
            if (z == 3 && h2.li > 0) {
                Response const minusNorm{-norm.dEta / norm.value, -norm.dLogT / norm.value, 0};
                li.atom = w / norm.value;
                li.neutral = Response{logEta, logT, 0} + minusNorm;
                li.ion /= norm.value;
                li.positive = li.positive + minusNorm;
                li.charge.accumulate(charge, norm, h.abar * abundance);
                li.energy.accumulate(energy, norm, avo * ev * abundance);
                return;
            }
            if (z == 2 && h2.he > 0) {
                he.atom = w / norm.value;
                he.neutral = {logEta - norm.dEta / norm.value, logT - norm.dLogT / norm.value, 0};
                he.charge.accumulate(charge, norm, h.abar * abundance);
                he.energy.accumulate(energy, norm, avo * ev * abundance);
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
        // Count the shared charge ladder only once, including both isotopes.
        if (h2.abundance() > 0)
            addElement(1, h2.abundance());
        auto const separate = [&](int charge) {
            return (charge != 1 || h2.abundance() == 0) && (charge != 2 || h2.he == 0) &&
                (charge != 3 || h2.li == 0);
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
        for (int i = 0; i < 64; ++i) {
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
            double const slope = (1 + dm * eta.d_zbar) * (z / negative) -
                f.dEta * eta.d_zbar * z / f.value;
            double const next = z * std::exp(std::log(f.value / negative) / slope);
            if (next > low && next < high) {
                z = next;
            } else {
                z = low > 0 ? std::sqrt(low) * std::sqrt(high) : 0.5 * high;
            }
        }
        return false;
    }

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
    if ((h.sahaHeliumHydrides || h.sahaLithiumHydrides) && !(h.sahaH2 && h.sahaDeuterium))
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
    // All fractions use the same denominator, the H + D inventory.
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
        2 * (eq.h3Plus.value + eq.h2dPlus.value + eq.hd2Plus.value + eq.d3Plus.value);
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
    if (h2.abundance() > 0)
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
    double const photons = std::sqrt(std::sqrt((energy ? rho * target : 3 * target) / 7.5657e-15));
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
        if (std::abs(residual) <= 2e-12 * target) {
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
