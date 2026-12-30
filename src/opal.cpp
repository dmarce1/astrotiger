// OPAL Type 1 Rosseland extinction and TOPS absorption and scattering. See OPAL.md.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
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

struct TopsRow {
    double logT;
    std::uint8_t first;
    std::uint8_t last;
    std::uint16_t offset;    // Add the global density index to address this packed row.
};

constexpr auto missing = std::numeric_limits<std::int32_t>::min();

#include "tops/grid.inc"

struct Layer {
    double Z;
    std::span<Table const> tables;
    TopsTable const* planck;
    TopsTable const* scattering;

    template <std::size_t N>
    constexpr Layer(double z, Table const (&rosseland)[N], TopsTable const (&absorption)[N],
        TopsTable const (&electrons)[N])
      : Z(z), tables(rosseland), planck(absorption), scattering(electrons) {}
};

constexpr Layer layers[] = {{0., z0000, p0000, s0000}, {.0001, z0001, p0001, s0001},
    {.0003, z0003, p0003, s0003}, {.001, z0010, p0010, s0010}, {.002, z0020, p0020, s0020},
    {.004, z0040, p0040, s0040}, {.01, z0100, p0100, s0100}, {.02, z0200, p0200, s0200},
    {.03, z0300, p0300, s0300}, {.04, z0400, p0400, s0400}, {.06, z0600, p0600, s0600},
    {.08, z0800, p0800, s0800}, {.10, z1000, p1000, s1000}};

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

struct Track {
    Layer const& layer;
    Interval x;

    double interpolate(auto const& lookup) const {
        double const low = lookup(layer, x.lo);
        return x.lo == x.hi ? low : std::lerp(low, lookup(layer, x.hi), x.weight);
    }
};

Track track(Layer const& layer, double const X) {
    auto const tables = layer.tables;
    auto const upper = std::ranges::lower_bound(tables, X, {}, &Table::X);
    int const i = int(upper - tables.begin());
    if (upper == tables.end()) {
        return {layer, {i - 1, i - 1, 0.}};
    }
    if (X == upper->X) {
        return {layer, {i, i, 0.}};
    }
    double const lower = tables[i - 1].X;
    return {layer, {i - 1, i, (X - lower) / (upper->X - lower)}};
}

// Both means use the same composition weights but different thermodynamic grids.
struct Point {
    double logT;
    double logRho;
    Track low;
    Track high;
    double weightZ;

    double interpolate(auto const& lookup) const {
        double const value = low.interpolate(lookup);
        return &low.layer == &high.layer ? value :
                                          std::lerp(value, high.interpolate(lookup), weightZ);
    }
};

Point locate(double const rhoCgs, double const temperatureK, double const X, double const Z) {
    if (
#ifndef NDEBUG
        !std::isfinite(X) || !std::isfinite(Z) ||
#endif
        !(std::isfinite(rhoCgs) && std::isfinite(temperatureK) && rhoCgs > 0 &&
            temperatureK > 0 && X >= 0 && Z >= 0 && X <= 1 - Z)) {
        throw std::invalid_argument("Invalid OPAL density, temperature or mass fractions");
    }
    auto const upper = std::ranges::lower_bound(layers, Z, {}, &Layer::Z);
    if (upper == std::end(layers)) {
        throw std::out_of_range("OPAL Type 1 requires Z <= 0.1");
    }

    double const logT = std::log10(temperatureK);
    double const logRho = std::log10(rhoCgs);
    if (upper->Z == Z) {
        auto const exact = track(*upper, X);
        return {logT, logRho, exact, exact, 0.};
    }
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
    return {logT, logRho, track(lower, x0), track(*upper, x1),
        (Z - lower.Z) / (upper->Z - lower.Z)};
}

double rosseland(Point const& point) {
    // log T spacing changes at 6 and 8.1. log R spacing is always 0.5.
    double const logT = point.logT;
    double const logR = point.logRho - 3 * (logT - 6);
    auto const t = bracket(logT <= 6 ? (logT - 3.75) * 20 :
            logT <= 8.1              ? 45 + (logT - 6) * 10 :
                                       66 + (logT - 8.1) * 5,
        69);
    auto const r = bracket((logR + 8) * 2, 18);

    double const value = point.interpolate(
        [&](Layer const& layer, int const i) { return sample(layer.tables[i], t, r); });
    return std::pow(10., .001 * value);
}

// TOPS prints the odd half-decades slightly above their nominal values.
// Each node stays in its own bin, so one comparison gives the exact lower
// bound, even just below a printed node or outside the table.
double const *topsDensityUpper(double logRho) {
    constexpr int first = int(2 * logDensities[0]);
    constexpr int count = std::size(logDensities);
    static_assert([] {
        for (int i = 0; i < count; ++i) {
            if (!(first + i <= 2 * logDensities[i] && 2 * logDensities[i] < first + i + 1))
                return false;
        }
        return true;
    }());
    // locate() took log10 of a positive finite double.
    int const i = std::clamp(int(std::floor(2 * logRho)) - first, 0, count - 1);
    return logDensities + i + (logRho > logDensities[i]);
}

// The temperature grid is irregular. At 64 bins per decade no bin
// contains two nodes. Empty bins point to the next occupied bin's row.
TopsRow const *topsTemperatureUpper(double logT) {
    constexpr int first = int(64 * temperatures[0].logT);
    constexpr int last = int(64 * std::rbegin(temperatures)->logT);
    static constexpr auto rows = [] {
        std::array<std::uint8_t, last - first + 1> index{};
        int next = first;
        for (std::size_t i = 0; i < std::size(temperatures); ++i) {
            int const bin = int(64 * temperatures[i].logT);
            if (bin < next || i > std::numeric_limits<std::uint8_t>::max())
                throw "TOPS temperature index needs more bins or wider entries";
            while (next <= bin)
                index[next++ - first] = std::uint8_t(i);
        }
        return index;
    }();
    int const bin = std::clamp(int(64 * logT), first, last);
    auto const *row = temperatures + rows[bin - first];
    return row + (logT > row->logT);
}

Interval topsBracket(auto const& axis, double const value, auto const project, auto const *upper) {
    // The source gives kT in keV and its Kelvin equivalent to 12 significant
    // digits. Snap either representation to the same node, including the ends.
    constexpr double tolerance = 3.e-12;
    int const hi = int(upper - std::begin(axis));
    if (upper != std::end(axis) && project(*upper) - value <= tolerance) {
        return {hi, hi, 0.};
    }
    if (hi && value - project(axis[hi - 1]) <= tolerance) {
        return {hi - 1, hi - 1, 0.};
    }
    if (!hi || upper == std::end(axis)) {
        throw std::out_of_range("Outside the TOPS temperature or density grid");
    }
    double const lower = project(axis[hi - 1]);
    return {hi - 1, hi, (value - lower) / (project(*upper) - lower)};
}

// The two TOPS tables share the native thermodynamic grid and missing cells.
struct TopsCell {
    Interval density;
    int low;
    int high;
    double weight;
};

TopsCell topsCell(Point const& point) {
    auto const logT = [](TopsRow const& row) { return row.logT; };
    auto const t = topsBracket(temperatures, point.logT, logT, topsTemperatureUpper(point.logT));
    auto const r = topsBracket(
        logDensities, point.logRho, std::identity{}, topsDensityUpper(point.logRho));
    auto const rowOffset = [&](int const i) {
        auto const& row = temperatures[i];
        if (r.lo < row.first || r.hi > row.last) {
            throw std::out_of_range("Outside the TOPS density range for this temperature");
        }
        return row.offset;
    };
    int const low = rowOffset(t.lo);
    int const high = t.lo == t.hi ? low : rowOffset(t.hi);
    return {r, low, high, t.weight};
}

double topsOpacity(Point const& point, TopsCell const& cell, TopsTable const* Layer::* field) {
    auto const r = cell.density;
    double const value = point.interpolate([&](Layer const& layer, int const i) {
        auto const& table = (layer.*field)[i];
        auto const sampleRow = [&](int const offset) {
            auto const a = table[offset + r.lo];
            auto const b = table[offset + r.hi];
            if (a == missing || b == missing) {
                throw std::out_of_range("TOPS substituted a density in the interpolation cell");
            }
            return std::fma(r.weight, double(b) - a, double(a));
        };
        double const a = sampleRow(cell.low);
        return cell.low == cell.high ? a : std::lerp(a, sampleRow(cell.high), cell.weight);
    });
    return std::pow(10., 1.e-8 * value);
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
    return rosseland(locate(rhoCgs, temperatureK, X, Z));
}

double topsPlanck(
    double const rhoCgs, double const temperatureK, double const X, double const Z) {
    auto const point = locate(rhoCgs, temperatureK, X, Z);
    return topsOpacity(point, topsCell(point), &Layer::planck);
}

double topsScattering(
    double const rhoCgs, double const temperatureK, double const X, double const Z) {
    auto const point = locate(rhoCgs, temperatureK, X, Z);
    return topsOpacity(point, topsCell(point), &Layer::scattering);
}

Opacities opalOpacities(
    double const rho, double const temperatureK, double const X, double const Z) {
    if (rho == 0) {
        return {};
    }
    auto const& units = getUnits();
    long double const column = stellar_opacity::columnDensity(rho, units);
    long double const rhoCgs = column / units.code2cm();
    auto const point = locate(positiveCgs(rhoCgs), temperatureK, X, Z);
    double const chi = column * rosseland(point);
    auto const cell = topsCell(point);
    double const kappa = column * topsOpacity(point, cell, &Layer::planck);
    // OPAL already includes scattering. Bound the independently derived
    // electron contribution by the total required by the exchange solver.
    double const scattering = column * topsOpacity(point, cell, &Layer::scattering);
    return {kappa, chi, std::min(scattering, chi)};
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
