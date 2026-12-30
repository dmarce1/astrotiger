// Atomic responses and molecular inventory balances at fixed electron potential.
#pragma once

#include <algorithm>
#include <cmath>

namespace stellar_eos {
namespace {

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
        Moment ch, cd, chPlus, cdPlus;
        Moment co, oh, h2o, od, hdo, d2o;
        Moment coPlus, ohPlus, h2oPlus, h3oPlus;
        Moment hcoPlus, dcoPlus;
        Moment odPlus, hdoPlus, d2oPlus, h2doPlus, hd2oPlus, d3oPlus;
        double freeCarbon = 1, freeOxygen = 1;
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

    // At fixed free H and D fractions x,y and electron potential, eliminate C
    // and O before solving the isotope balances. Both neutral fractions
    // and ionization stages are conditional on the unbound inventory.
    struct Oxygen {
        // Pairwise variance of a bound isotope count. Group by 0..3
        // copies to retain trace species when almost all O is in water.
        // single, twice and triple count nuclei per isotope nucleus.
        // zero, two and three count molecules per O nucleus.
        static double variance(double zero, double single, double twice, double triple,
            double two, double three) {
            return (single + 2 * twice + 3 * triple) * zero + single * two +
                (4 * single + 0.5 * twice) * three;
        }

        // Fractions in the carbon ladder at fixed free O. The same
        // molecule is counted against its isotope, carbon and oxygen.
        struct Formyl {
            double hco, dco;    // Per O
            double hHCO, dDCO;  // Per H, per D
            double cCO, cHCO, cDCO;    // Per C (cCO includes CO+)
            double cH, cD, hCH, dCD;   // CH and CD including cations, per C and per isotope
        };

        struct Balance {
            double c, o;           // Free fractions of the C and O ladders
            double co, oh, water;  // Per O nucleus, including corresponding singly charged ions
            double hOH, hWater;    // H nuclei in each, per H nucleus
            double denominator;    // O diagonal after eliminating carbon
            double slope;          // d(bound H/H)/d log x
            double od, hdo, d2o;
            double hHDO, dHDO, dOD, dD2O;
            double hydronium, hHydronium;    // H3O+ per O nucleus and its H nuclei per H
            double h2do, hd2o, d3o;    // Deuterated hydronium ions per O
            double hH2DO, dH2DO, hHD2O, dHD2O, dD3O;    // Bound H/H or D/D
            Formyl f;

            double three() const {
                return hydronium + h2do + hd2o + d3o;
            }
            double boundH() const {
                return hOH + hWater + hHDO + hHydronium + hH2DO + hHD2O;
            }
            double boundD() const {
                return dOD + dD2O + dHDO + dH2DO + dHD2O + dD3O;
            }

            // The carbon pool outside CO and formyl now includes CH and CD.
            // Binding O can release a hydride, hence the negative terms.
            double pool() const {
                return c + f.cH + f.cD;
            }
            double oxygenated() const {
                return co + f.hco + f.dco;
            }
            double hCount() const {
                return oh + 2 * water + hdo + 3 * hydronium + 2 * h2do + hd2o + pool() * f.hco - f.cH * oxygenated();
            }
            double dCount() const {
                return od + 2 * d2o + hdo + h2do + 2 * hd2o + 3 * d3o + pool() * f.dco - f.cD * oxygenated();
            }
            // In the carbon-eliminated oxygen row, each oxygenated carbon
            // state exchanges with each state outside the CO group. Their
            // isotope-count differences range from -1 through 1. Include
            // the -1 pairs explicitly in the variance to retain cold traces.
            double diagonal(double zero, double single, double twice, double triple,
                double one, double two, double three, double negative) const {
                double const positive = variance(zero, single, twice, triple, two, three);
                return (positive + negative * (zero + 4 * one + 9 * two + 16 * three)) / denominator;
            }

            void carbonSlopes(double& hx, double& hy, double& dx, double& dy) const {
                double const noH = c + f.cD, noD = c + f.cH;
                double const coD = co + f.dco, coH = co + f.hco;
                double const carbonO = f.cCO + f.cHCO + f.cDCO;
                hx += diagonal(o + od + d2o + d3o + coD * noH + f.hco * f.cH,
                    hOH + hHDO + hHD2O + f.hHCO * noH, hWater + hH2DO, hHydronium,
                    oh + hdo + hd2o + f.hco * noH, water + h2do, hydronium, f.hCH * (f.cCO + f.cDCO)) +
                    f.hHCO * (f.cCO + f.cDCO) + f.hCH * noH;
                dy += diagonal(o + oh + water + hydronium + coH * noD + f.dco * f.cD,
                    dOD + dHDO + dH2DO + f.dDCO * noD, dD2O + dHD2O, dD3O,
                    od + hdo + h2do + f.dco * noD, d2o + hd2o, d3o, f.dCD * (f.cCO + f.cHCO)) +
                    f.dDCO * (f.cCO + f.cHCO) + f.dCD * noD;
                hy += hHDO + hH2DO + 2 * hHD2O - (f.hHCO + f.hCH) * (f.cDCO + f.cD) -
                    (boundH() + pool() * f.hHCO - carbonO * f.hCH) * (dCount() / denominator);
                dx += dHDO + 2 * dH2DO + dHD2O - (f.dDCO + f.dCD) * (f.cHCO + f.cH) -
                    (boundD() + pool() * f.dDCO - carbonO * f.dCD) * (hCount() / denominator);
            }

            // Eliminate the free C and O fractions. The two diagonal
            // entries are variances of the respective isotope counts.
            void addSlopes(double& hx, double& hy, double& dx, double& dy) const {
                if (f.hCH > 0 || f.dCD > 0)
                    return carbonSlopes(hx, hy, dx, dy);
                hx += slope;
                // Eliminating C leaves only the free-carbon fraction
                // of each formyl ion coupled to the O row. The rest
                // exchanges within the CO / HCO+ / DCO+ group.
                double const other = o + (co + f.hco) * c + oh + water + hydronium;
                dy += variance(other, dOD + dHDO + dH2DO + c * f.dDCO, dD2O + dHD2O, dD3O,
                    d2o + hd2o, d3o) / denominator + f.dDCO * (f.cCO + f.cHCO);
                hy += hHDO + hH2DO + 2 * hHD2O - f.hHCO * f.cDCO -
                    (boundH() + c * f.hHCO) * (dCount() / denominator);
                dx += dHDO + 2 * dH2DO + dHD2O - f.dDCO * f.cHCO -
                    (boundD() + c * f.dDCO) * (hCount() / denominator);
            }
        };
        double carbon, oxygen, hydrogen, kCO, kOH, kWater;
        double deuterium = 0, kOD = 0, kHDO = 0, kD2O = 0, kHydronium = 0;
        double kH2DO = 0, kHD2O = 0, kD3O = 0;
        double kHCO = 0, kDCO = 0;
        double kCH = 0, kCD = 0;

        bool hydrides() const {
            return kCH > 0 || kCD > 0;
        }

        bool formyl() const {
            return kHCO > 0 || kDCO > 0;
        }

        Balance at(double x, double y = 0) const {
            double const a = kOH * x, b = kWater * x * x;
            double const d = kOD * y, e = kD2O * y * y, m = kHDO * x * y;
            double const g = kHydronium * x * x * x;
            double const j = kH2DO * x * x * y, l = kHD2O * x * y * y, p = kD3O * y * y * y;
            double const s = 1 + hydrogen * (a + b + g) +
                deuterium * (d + e + hydrogen * m + hydrogen * (hydrogen * j + deuterium * l) + p);
            // At fixed x,y the pool outside CO and formyl has weight pool.
            // Fold it into K, then recover the actual unbound fraction c.
            double const pool = 1 + hydrogen * x * kCH + deuterium * y * kCD;
            double const K = (kCO + hydrogen * x * kHCO + deuterium * y * kDCO) / pool;
            // The quadratic for o is K O s o^2 + [s + K(C-O)] o = 1.
            // Take C-O first and use the noncancelling root on each side
            // of C/O=1, even when essentially all carbon is bound.
            double const linear = std::fma(K, carbon - oxygen, s);
            double const quadratic = K * oxygen * s;
            double const root = std::sqrt(std::fma(linear, linear, 4 * quadratic));
            double const o = linear >= 0 ? 2 / (linear + root) : (root - linear) / (2 * quadratic);
            double const c = 1 / (pool * (1 + K * oxygen * o));
            double const co = kCO * carbon * o * c;
            double const oh = hydrogen * a * o, water = hydrogen * b * o;
            double const hOH = oxygen * a * o, hWater = 2 * oxygen * b * o;
            double const od = deuterium * d * o, d2o = deuterium * e * o;
            double const hdo = hydrogen * deuterium * m * o;
            double const hHDO = oxygen * deuterium * m * o, dHDO = oxygen * hydrogen * m * o;
            double const h2do = hydrogen * hydrogen * deuterium * j * o;
            double const hd2o = hydrogen * deuterium * deuterium * l * o, d3o = deuterium * p * o;
            double const hH2DO = 2 * oxygen * hydrogen * deuterium * j * o;
            double const dH2DO = oxygen * hydrogen * hydrogen * j * o;
            double const hHD2O = oxygen * deuterium * deuterium * l * o;
            double const dHD2O = 2 * oxygen * hydrogen * deuterium * l * o;
            Formyl f{};
            if (formyl() || hydrides()) {
                double const hco = kHCO * x * c, dco = kDCO * y * c;
                double const u = oxygen * o, v = carbon * o;
                f = {hydrogen * hco * v, deuterium * dco * v, carbon * hco * u, carbon * dco * u,
                    kCO * u * c, hydrogen * hco * u, deuterium * dco * u,
                    hydrogen * x * kCH * c, deuterium * y * kCD * c,
                    carbon * x * kCH * c, carbon * y * kCD * c};
            }
            double const other = o + (co + f.dco) * c + od + d2o + d3o;
            double const hydronium = hydrogen * g * o, hHydronium = 3 * oxygen * g * o;
            double const denominator = other + oh + water + hdo + hydronium + h2do + hd2o + c * f.hco +
                (f.cH + f.cD) * (co + f.hco + f.dco);
            double const slope = variance(other, hOH + hHDO + hHD2O + c * f.hHCO, hWater + hH2DO,
                hHydronium, water + h2do, hydronium) / denominator + f.hHCO * (f.cCO + f.cDCO);
            return {c, o, co, oh, water, hOH, hWater, denominator, slope,
                od, hdo, d2o, hHDO, dHDO, oxygen * d * o, 2 * oxygen * e * o, hydronium, hHydronium,
                h2do, hd2o, d3o, hH2DO, dH2DO, hHD2O, dHD2O, 3 * oxygen * p * o, f};
        }
    };

    // Inventory of one isotope relative to its total, with free atomic
    // fractions x (this isotope) and y (other). Coefficients include
    // the number of nuclei of this isotope in each species.
    struct Inventory {
        double xx, xxx, xy, xxy, xyy;
        double single = 1;    // Free atom and its hydrides at fixed free He and Li
        Oxygen const* oxygen = nullptr;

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

    // At fixed free oxygen z the isotope budgets are again positive
    // polynomials. Solve them with the existing two-isotope root, then
    // close the oxygen balance with a bracketed step in log z.
    bool isotopeFractions(Inventory const& h, Inventory const& d, double& x, double& y);

    bool carbonFractions(Oxygen const& q, double freeO, Inventory& a, Inventory& b,
        double& x, double& y, double& c);

    bool waterFractions(Inventory const& h, Inventory const& d, double& x, double& y) {
        auto const& q = *h.oxygen;
        double const H = q.hydrogen, D = q.deuterium, O = q.oxygen, C = q.carbon;
        // CH/CD can return oxygen to the free pool as x,y grow. Bound
        // both effects independently, even if the oxygen root is nonmonotone.
        Oxygen bounds = q;
        bounds.kCH = bounds.kCD = 0;
        double low = bounds.at(1, 1).o;
        bounds.kCO /= 1 + H * q.kCH + D * q.kCD;
        double high = bounds.at(0, 0).o;
        double z = high;
        for (int i = 0; i < 80; ++i) {
            auto a = h, b = d;
            a.oxygen = nullptr;
            double const free = O * z;
            a.single += q.kOH * free;
            b.single += q.kOD * free;
            a.xx += 2 * q.kWater * free;
            a.xxx += 3 * q.kHydronium * free;
            b.xx += 2 * q.kD2O * free;
            a.xy += D * q.kHDO * free;
            b.xy += H * q.kHDO * free;
            a.xxy += 2 * H * D * q.kH2DO * free;
            b.xyy += H * H * q.kH2DO * free;
            a.xyy += D * D * q.kHD2O * free;
            b.xxy += 2 * H * D * q.kHD2O * free;
            b.xxx += 3 * q.kD3O * free;
            double c = 1 / (1 + q.kCO * free);
            if (q.formyl() || q.hydrides()) {
                if (!carbonFractions(q, free, a, b, x, y, c))
                    return false;
            } else if (!(H >= D ? isotopeFractions(a, b, x, y) : isotopeFractions(b, a, y, x))) {
                return false;
            }

            auto const o = q.at(x, y);
            double const ratio = z / o.o;
            double r = std::log(ratio), scale = 1;
            // Near H+D = 2(O-C), remove CO and all three waters from
            // the residual. Otherwise the difference of nearly complete
            // inventories loses the trace free atoms and hydroxyls.
            double const excess = 2 * (O - C) - (H + D);
            double const ch = H * x * q.kHCO * free * c, cd = D * y * q.kDCO * free * c;
            double const formyl = C * (ch + cd);
            double const chFree = H * x * q.kCH * c, cdFree = D * y * q.kCD * c;
            double const hydrides = C * (chFree + cdFree);
            double const traces = 2 * C * c + std::abs(excess) +
                O * (2 * z + (o.oh + o.od + o.three()) * ratio) + formyl + 3 * hydrides;
            bool const saturated = traces < std::min(O, H + D);
            if (saturated) {
                double const outside = H * h.total(x, y) + D * d.total(y, x);
                // In 2(O-C) - H - D, each hydronium and each formyl
                // ion has coefficient -1. CH and CD each contribute -3.
                r = O * (2 * z + (o.oh + o.od - o.three()) * ratio) - (excess + 2 * C * c) -
                    outside - formyl - 3 * hydrides;
                scale = traces + outside;
            }
            if (std::abs(r) <= 5.e-15 * scale)
                return true;
            (r > 0 ? high : low) = z;

            // Implicit response of the two polynomials to log z.
            double const hf = C * x * q.kHCO * free * c, df = C * y * q.kDCO * free * c;
            double const hh = C * x * q.kCH * c, dd = C * y * q.kCD * c;
            double const hx = x * a.diagonal(x, y) - (hf + hh) * (ch + chFree);
            double const hy = y * a.cross(x, y) - (hf + hh) * (cd + cdFree);
            double const dx = x * b.cross(y, x) - (df + dd) * (ch + chFree);
            double const dy = y * b.diagonal(y, x) - (df + dd) * (cd + cdFree);
            double const carbonO = q.kCO * free * c + ch + cd;
            double const hz = o.boundH() * ratio + hf * (c + chFree + cdFree) - hh * carbonO;
            double const dz = o.boundD() * ratio + df * (c + chFree + cdFree) - dd * carbonO;
            double const det = hx * dy - hy * dx;
            double const lx = (hy * dz - dy * hz) / det;
            double const ly = (dx * hz - hx * dz) / det;
            double slope = 1 + (o.hCount() * lx + o.dCount() * ly) / o.denominator;
            if (saturated) {
                double const dh = x * h.diagonal(x, y) * lx + y * h.cross(x, y) * ly;
                double const dd = x * d.cross(y, x) * lx + y * d.diagonal(y, x) * ly;
                double const exchange = ch * lx + cd * ly;
                slope = 2 * (free + C * c * (q.kCO * free * c + ch + cd + exchange)) +
                    formyl * (exchange - c) - C * exchange +
                    O * ratio * (o.oh * (1 + lx) + o.od * (1 + ly) -
                        o.hydronium * (1 + 3 * lx) - o.h2do * (1 + 2 * lx + ly) -
                        o.hd2o * (1 + lx + 2 * ly) - o.d3o * (1 + 3 * ly)) - H * dh - D * dd;
                if (q.hydrides()) {
                    double const shift = chFree * lx + cdFree * ly;
                    double const carbonRate = carbonO + exchange + shift;
                    slope += (2 * C * c + formyl) * shift + formyl * (chFree + cdFree) +
                        3 * (hydrides * carbonRate - C * shift);
                }
            }
            double const step = slope > 0 ? r / slope : 0;
            double const next = std::abs(step) < 160 ? z * std::exp(-step) : z;
            z = next > low && next < high ? next : std::sqrt(low) * std::sqrt(high);
        }
        return false;
    }

    bool oxygenFractions(Inventory const& h, Inventory const& d, double& x, double& y) {
        // All oxygen channels consume H. Omitting them gives an upper
        // bound. Freezing free O at its maximum gives a lower bound.
        auto const& oxygen = *h.oxygen;
        double high = h.root(0);
        high = h.root(d.root(high));
        auto full = h;
        double const available = oxygen.oxygen * oxygen.at(0).o;
        full.single += available * oxygen.kOH;
        full.xx += 2 * available * oxygen.kWater;
        double low = full.root(d.root(0));
        x = high;
        for (int i = 0; i < 80; ++i) {
            y = d.root(x);
            auto const o = oxygen.at(x);
            double const outside = h.total(x, y);
            double r = outside + o.hOH + o.hWater - 1;
            double scale = 1;
            // Nearly pure water leaves very little atomic H. Subtract
            // twice the O balance and add twice the C balance to remove
            // both water and CO from the residual. Resolve the remaining
            // traces relative to their own scale at H = 2 (O - C).
            double const excess = 2 * (oxygen.oxygen - oxygen.carbon) - oxygen.hydrogen;
            if (o.hWater > 0.5 && std::abs(excess) < oxygen.hydrogen) {
                double const freeC = 2 * oxygen.carbon * o.c;
                double const otherO = oxygen.oxygen * (2 * o.o + o.oh);
                double const traces = std::abs(excess) + freeC + otherO;
                if (traces < oxygen.hydrogen) {
                    r = outside + ((excess + freeC) - otherO) / oxygen.hydrogen;
                    scale = outside + traces / oxygen.hydrogen;
                }
            }
            if (std::abs(r) <= 4.e-15 * scale)
                return std::abs(d.total(y, x) - 1) <= 4.e-15;
            (r > 0 ? high : low) = x;
            double const slope = h.diagonal(x, y) - h.cross(x, y) * d.cross(y, x) / d.diagonal(y, x);
            double const next = x - x * r / (x * slope + o.slope);
            x = next > low && next < high ? next : std::sqrt(low) * std::sqrt(high);
        }
        return false;
    }

    bool isotopeFractions(Inventory const& h, Inventory const& d, double& x, double& y) {
        if (h.oxygen && h.oxygen->oxygen == 0) {
            auto a = h, b = d;
            a.oxygen = nullptr;
            double c = 1;
            return carbonFractions(*h.oxygen, 0, a, b, x, y, c);
        }
        if (h.oxygen)
            return h.oxygen->deuterium > 0 || h.oxygen->kHydronium > 0 ||
                h.oxygen->formyl() || h.oxygen->hydrides() ?
                waterFractions(h, d, x, y) : oxygenFractions(h, d, x, y);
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

    // Fractions and normalized moments of an unbound atomic ladder.
    struct PartnerStages {
        double atom = 0;
        Response neutral{};
        Moment charge, energy;
    };

    struct IonStages : PartnerStages {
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
                if (h.oxygen)
                    h.oxygen->at(x, y).addSlopes(hx, hy, dx, dy);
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

    // At fixed free oxygen the carbon ladder is a single partner,
    // just like helium. First fold CO and CO+ into the free-C weight
    // c, then bind H/D as a hydride or formyl ion and recover free C.
    bool carbonFractions(Oxygen const& q, double freeO, Inventory& a, Inventory& b,
        double& x, double& y, double& c) {
        double const h = (q.kHCO * freeO + q.kCH) * c, d = (q.kDCO * freeO + q.kCD) * c;
        Hydrides const carbon{q.carbon * h, q.carbon * d, q.hydrogen * h, q.deuterium * d};
        double fraction;
        if (!carbon.solve(a, b, q.hydrogen >= q.deuterium, x, y, fraction))
            return false;
        c *= fraction;
        return true;
    }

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

}    // namespace
}    // namespace stellar_eos
