// OPAL Type 1 Rosseland mean mass extinction, Iglesias & Rogers (1996).
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iterator>
#include <limits>
#include <span>
#include <stdexcept>

#include "constants.hpp"
#include "opacities.hpp"
#include "stellar_opacities.hpp"

namespace {

// GN93hz prints log10(kappa) to three decimal places. Keep all those digits,
// with the same marker for 9.999 and the omitted high-density tails.
struct Table {
    double X;
    std::int16_t milliDex[70][19];
};

#include "opal/z0000.inc"
#include "opal/z0001.inc"
#include "opal/z0003.inc"
#include "opal/z0010.inc"
#include "opal/z0020.inc"
#include "opal/z0040.inc"
#include "opal/z0100.inc"
#include "opal/z0200.inc"
#include "opal/z0300.inc"
#include "opal/z0400.inc"
#include "opal/z0600.inc"
#include "opal/z0800.inc"
#include "opal/z1000.inc"

struct Layer {
    double Z;
    std::span<Table const> tables;
};

constexpr Layer layers[] = {{0., z0000}, {.0001, z0001}, {.0003, z0003}, {.001, z0010},
    {.002, z0020}, {.004, z0040}, {.01, z0100}, {.02, z0200}, {.03, z0300}, {.04, z0400},
    {.06, z0600}, {.08, z0800}, {.10, z1000}};

struct Interval {
    int lo;
    int hi;
    double weight;
};

Interval bracket(double index, int const last) {
    // Round trips through CGS and log10 can move an exact node by a few ulps.
    // In particular an adjacent missing entry must never get nonzero weight.
    double const nearest = std::round(index);
    if (std::abs(index - nearest) < 2.e-13) {
        index = nearest;
    }
    if (!(index >= 0 && index <= last)) {
        throw std::out_of_range("Outside the OPAL temperature or density grid");
    }
    int const lo = static_cast<int>(index);
    return {lo, lo + (index > lo), index - lo};
}

double sample(Table const& table, Interval const t, Interval const r) {
    auto const row = [&](int const i) {
        auto const& values = table.milliDex[i];
        if (values[r.lo] == 9999 || values[r.hi] == 9999) {
            throw std::out_of_range("Missing OPAL opacity in the interpolation cell");
        }
        // Both milli-dex samples and their integer difference are exact in
        // double. A single FMA also handles rows crossing log opacity zero.
        return std::fma(r.weight, double(values[r.hi] - values[r.lo]), double(values[r.lo]));
    };
    double const low = row(t.lo);
    return t.lo == t.hi ? low : std::lerp(low, row(t.hi), t.weight);
}

double interpolateX(Layer const& layer, double const X, Interval const t, Interval const r) {
    if (X >= layer.tables.back().X) {
        return sample(layer.tables.back(), t, r);
    }
    auto const upper = std::ranges::lower_bound(layer.tables, X, {}, &Table::X);
    double const high = sample(*upper, t, r);
    if (X == upper->X) {
        return high;
    }
    auto const& lower = *(upper - 1);
    return std::lerp(sample(lower, t, r), high, (X - lower.X) / (upper->X - lower.X));
}

// The analytic model supports a much wider range of code units than the
// tables. Reject unrepresentable CGS arguments before a narrowing conversion.
double positiveCgs(long double const value) {
    if (!std::isfinite(value) || value <= 0) {
        throw std::invalid_argument("Invalid OPAL thermodynamic state");
    }
    if (value > std::numeric_limits<double>::max() || value < std::numeric_limits<double>::min()) {
        throw std::out_of_range("CGS state outside the OPAL grid");
    }
    return double(value);
}

}    // namespace

double opalRosseland(
    double const rhoCgs, double const temperatureK, double const X, double const Z) {
    if (!(std::isfinite(rhoCgs) && std::isfinite(temperatureK) && std::isfinite(X) &&
            std::isfinite(Z) && rhoCgs > 0 && temperatureK > 0 && X >= 0 && Z >= 0 && X <= 1 - Z)) {
        throw std::invalid_argument("Invalid OPAL density, temperature or mass fractions");
    }
    auto const upper = std::ranges::lower_bound(layers, Z, {}, &Layer::Z);
    if (upper == std::end(layers)) {
        throw std::out_of_range("OPAL Type 1 requires Z <= 0.1");
    }

    // log T spacing changes at 6 and 8.1. log R spacing is always 0.5.
    double const logT = std::log10(temperatureK);
    double const logR = std::log10(rhoCgs) - 3 * (logT - 6);
    auto const t = bracket(logT <= 6 ? (logT - 3.75) * 20 :
            logT <= 8.1              ? 45 + (logT - 6) * 10 :
                                       66 + (logT - 8.1) * 5,
        69);
    auto const r = bracket((logR + 8) * 2, 18);

    double value;
    if (upper->Z == Z) {
        value = interpolateX(*upper, X, t, r);
    } else {
        auto const& lower = *(upper - 1);
        // The last common constant-X track is 0.95 up through Z=0.04,
        // then 0.90. In the remaining wedge preserve the fractional distance
        // to the Y=0 edge on both layers, including the Z=0.10 apex.
        double const common = upper->Z <= .04 ? .95 : .90;
        double x0 = X;
        double x1 = X;
        if (X > common) {
            double const fraction = (X - common) / (1 - Z - common);
            x0 = std::lerp(common, lower.tables.back().X, fraction);
            x1 = std::lerp(common, upper->tables.back().X, fraction);
        }
        value = std::lerp(interpolateX(lower, x0, t, r), interpolateX(*upper, x1, t, r),
            (Z - lower.Z) / (upper->Z - lower.Z));
    }
    return std::pow(10., .001 * value);
}

Opacities opalOpacities(
    double const rho, double const temperatureK, double const X, double const Z) {
    if (rho == 0) {
        return {};
    }
    auto const& units = getUnits();
    long double const column = stellar_opacity::columnDensity(rho, units);
    long double const rhoCgs = column / units.code2cm();
    double const rosseland = opalRosseland(positiveCgs(rhoCgs), temperatureK, X, Z);
    auto const fit = stellar_opacity::fit(column, rhoCgs, temperatureK, X);
    // OPAL already includes scattering. The exchange solver needs an estimate
    // of that contribution, bounded by the tabulated total.
    double const chi = column * rosseland;
    return {fit.planck(Z), chi, std::min(fit.scattering, chi)};
}

Opacities opalOpacities(double const rho, double const e, double const mu, double const gamma,
    double const X, double const Z) {
    if (rho == 0 && e == 0) {
        return {};
    }
    if (!(std::isfinite(rho) && std::isfinite(e) && std::isfinite(mu) && std::isfinite(gamma) &&
            rho > 0 && e > 0 && mu > 0 && gamma > 1)) {
        throw std::invalid_argument("Invalid OPAL ideal gas state");
    }
    return opalOpacities(
        rho, positiveCgs(stellar_opacity::idealTemperature(rho, e, mu, gamma)), X, Z);
}
