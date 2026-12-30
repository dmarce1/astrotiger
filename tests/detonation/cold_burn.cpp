#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <utility>

#include "cold_cells.hpp"

namespace {

using namespace cold;

void require(bool ok, char const *message) {
    if (!ok)
        throw std::runtime_error(message);
}

template <typename Error>
void throws(auto &&call) {
    try {
        call();
    } catch (Error const &) {
        return;
    }
    throw std::runtime_error("Missing rejection");
}

struct Parcel {
    double rho, e;
    Fractions x;

    double step(double dt, double limit) {
        double const r = rho / densityUnit;
        for (double &v : x)
            v *= r;
        nuclear::HydroBurnStep const solve(dt / timeUnit);
        double const heat = solve.burn(r, e * r / v2, x, limit) * v2 / r;
        e += heat;
        for (double &v : x)
            v /= r;
        require(std::abs(std::accumulate(x.begin(), x.end(), 0.) - 1) < 2.e-14 &&
                std::ranges::min(x) >= 0, "Abundance conservation");
        return heat;
    }

    double temperature() const {
        return eos.temperature_from_energy(rho, e, mixture(x));
    }
};

double distance(Fractions const &a, Fractions const &b) {
    double result = 0;
    for (std::size_t i = 0; i < a.size(); ++i)
        result = std::max(result, std::abs(a[i] - b[i]));
    return result;
}

// Use the pinned solver's nonzero Ni floor as a witness that VODE ran.
// All initial test mixtures here have zero Ni.
double worstHeat = 0, worstRelative = 0, worstX = 0;

bool compare(double rho, double t, Fractions x, double dt, double limit = .05) {
    Parcel live{rho, energy(rho, t, x), x};
    auto full = live;
    double const e = live.e;
    double const heat = live.step(dt, limit);
    double const reference = full.step(dt, 0);
    require(full.x.back() > 0, "Missing unscreened reference");
    if (live.x.back() > 0) {
        require(heat == reference && live.x == full.x, "Changed full solve");
        return false;
    }
    require(heat == 0 && live.e == e, "Heat on cold path");
    worstHeat = std::max(worstHeat, std::abs(reference));
    worstRelative = std::max(worstRelative, std::abs(reference) / e);
    worstX = std::max(worstX, distance(live.x, full.x));
    require(std::abs(reference) <= 5.e-14 * e && distance(live.x, full.x) < 5.e-15,
        "Cold reference disagreement");
    return true;
}

void envelope() {
    require(compare(1.e-5, 1.e5, he, 1.e-3), "Atmosphere never screened");
    require(compare(1.e6, 8.e6, he, 1.e-8), "Tiny He step never screened");
    require(compare(3.4e7, 1.e7, co, 1.e-5), "Core never screened");
    require(compare(1.e5, 8.e6, mixed, .01), "Mixed fuel never screened");
    require(!compare(1.e6, 8.e6, he, 1.01), "Long step screened");
    require(!compare(1.e6, 8.e6, he, .01, 1.e-13), "Tight limiter ignored");
    require(!compare(5.1e7, 8.e6, co, .01), "High density screened");
    require(!compare(1.e6, 8.e6, {.99, 0, 0, .01}, .01), "Ash screened");
    require(!compare(1.e6, 8.01e7, he, 1.e-5), "High temperature screened");
    require(!compare(1.e6, 1.e9, he, 1.e-5), "Ignition screened");
    require(!compare(1.e7, 2.e9, co, 1.e-9), "Carbon burning screened");
    int durationSensitive = 0;
    for (auto const &fuel : {he, co, mixed}) {
        int total = 0, skipped = 0;
        for (double rho : {1.e3, 1.e5, 1.e6, 3.4e7, 5.e7})
            for (double t : {8.e6, 9.99e6, 1.001e7, 2.e7, 4.e7, 6.e7, 7.99e7, 8.01e7}) {
                bool const tiny = compare(rho, t, fuel, 1.e-8);
                bool const shortStep = compare(rho, t, fuel, 1.e-3);
                bool const longStep = compare(rho, t, fuel, .1);
                require(tiny == shortStep && (!longStep || tiny), "Inconsistent rate horizon");
                durationSensitive += tiny && !longStep;
                total += 3;
                skipped += tiny + shortStep + longStep;
            }
        require(skipped > 0 && skipped < total, "Degenerate guard");
        std::cout << "X_He=" << fuel[0] << " screened=" << skipped << "/" << total << '\n';
    }
    std::cout << "duration_sensitive=" << durationSensitive << " max_erg/g=" << worstHeat
              << " max_de/e=" << worstRelative
              << " max_dX=" << worstX << '\n';
    require(durationSensitive > 0, "Duration never changes the rate decision");
}

void ignition() {
    Parcel live{1.e6, energy(1.e6, 8.e6, he), he};
    auto full = live;
    double maxX = 0, maxE = 0, maxT = 0;
    int first = -1, reference = -1;
    auto advance = [&](double dt, int i) {
        live.step(dt, .05);
        full.step(dt, 0);
        maxX = std::max(maxX, distance(live.x, full.x));
        maxE = std::max(maxE, std::abs(live.e - full.e) / full.e);
        double const t = live.temperature(), u = full.temperature();
        maxT = std::max(maxT, std::abs(t - u) / u);
        if (first < 0 && t >= 1.05e9)
            first = i;
        if (reference < 0 && u >= 1.05e9)
            reference = i;
    };
    for (int i = 0; i < 128; ++i)
        advance(.01, i);
    require(live.x.back() == 0, "Repeated cold step ran VODE");
    // Give both trajectories identical external heat pulses, then turn
    // off the external source and let helium self-heat past 1.05 GK.
    double previous = 8.e6;
    for (double t : {1.1e7, 4.e7, 7.99e7, 8.01e7, 2.e8, 5.e8, 1.e9}) {
        double const pulse = energy(live.rho, t, he) - energy(live.rho, previous, he);
        live.e += pulse;
        full.e += pulse;
        advance(1.e-6, 0);
        previous = t;
    }
    require(live.x.back() > 0 && live.temperature() < 1.05e9, "Failed transition to burning");
    auto resumed = live;
    for (int i = 1; i <= 100 && (first < 0 || reference < 0); ++i) {
        advance(1.e-5, i);
        resumed.step(1.e-5, .05);
        require(resumed.e == live.e && resumed.x == live.x, "Parcel replay mismatch");
    }
    std::cout << "ignition steps=" << first << "/" << reference << " max_dX=" << maxX
              << " max_de/e=" << maxE << " max_dT/T=" << maxT << '\n';
    require(first > 0 && first == reference && live.x[0] < .999, "Changed ignition");
    require(maxX < 1.e-11 && maxE < 1.e-11 && maxT < 1.e-9, "Trajectory diverged");
}

template <bool screen = true>
double react(Patch &p, double seconds, double fraction = .1, bool before = true) {
    return nuclear::react<1, 2, Degree::total, Reject, screen>(p, p.species, seconds / timeUnit,
        before, fraction ? detonation::Patch{p.rates, fraction} : detonation::Patch{});
}

void cells() {
    Patch p(3);
    p.set(0, 1.e6, 8.e6, 1.e7, he, mixed);
    p.set(1, 1.e6, 8.e6, 1.e9, mixed, he);
    p.set(2, 1.e6, 8.e6, 1.e9, he, co);
    p.rates[2] = 0;
    auto const original = p;
    auto full = p;
    double const delta = react(p, 1.e-5);
    double const reference = react<false>(full, 1.e-5);
    require(delta > 0 && std::abs(delta - reference) < 1.e-13, "Mixed heat mismatch");
    require(p.gas[2][0][0] == original.gas[2][0][0] &&
            p.gas[2][0][1] > original.gas[2][0][1] &&
            std::abs(p.gas[2][0][1] - original.gas[2][0][1] - delta) < 1.e-13,
        "Missed hot node or changed cold energy");
    double error = 0;
    for (int i = 0; i < 3; ++i) {
        for (int m = 0; m < 2; ++m) {
            double sum = 0;
            for (int s = 0; s < p.species.count; ++s) {
                auto const modes = p.species.load<double, 2>(s, i);
                sum += modes[m];
                require(modes[0] >= std::abs(modes[1]) - 1.e-14, "Inadmissible endpoint");
                error = std::max(error, std::abs(modes[m] - full.species.load<double, 2>(s, i)[m]));
                if (i == 2)
                    require(modes == original.species.load<double, 2>(s, i), "Changed shock modes");
            }
            require(std::abs(sum - p.gas[1][m][i]) < 1.e-13, "Nonconservative projected mode");
            require(p.gas[0][m][i] == original.gas[0][m][i] &&
                    p.gas[1][m][i] == original.gas[1][m][i], "Changed momentum or density");
            require(std::abs(p.gas[2][m][i] - full.gas[2][m][i]) < 1.e-13, "Changed energy mode");
        }
    }
    std::cout << "mixed heat=" << delta << " max_modal_error=" << error << '\n';
    require(error < 1.e-12, "Modal species disagreement");
    auto unguarded = original;
    require(react(unguarded, 1.e-5, 0) > delta, "Shock mask ineffective");
    auto limited = original;
    auto limitedFull = original;
    double const small = react(limited, 1.e-5, .001);
    require(small > 0 && small < delta &&
            std::abs(small - react<false>(limitedFull, 1.e-5, .001)) < 1.e-13,
        "Changed reduced-duration burn");

    auto bad = original;
    bad.species.density[getOptions().burn.slot[0] * 3] = -.1;
    throws<Reject>([&] { react(bad, 1.e-5); });
    bad = original;
    bad.gas[2][0][0] = .03126;
    bad.gas[2][1][0] = 0;
    throws<std::out_of_range>([&] { react(bad, 1.e-5); });
    throws<Reject>([&] { react(bad, 1.e-5, .1, false); });
    bad = original;
    globalOptions.burn.maxEnergyFraction = 1.e-12;
    throws<Reject>([&] { react(bad, 1.e-5); });
    globalOptions.burn.maxEnergyFraction = .1;
}

void tinySteps() {
    Patch initial(1);
    initial.set(0, 1.e6, 8.e6, 8.e6, he, he);
    for (double dt : {1.e-5, 1.e-8, 1.e-10, 1.e-12}) {
        auto p = initial;
        auto full = initial;
        require(react(p, dt) == react<false>(full, dt), "Tiny-step heat mismatch");
        auto const ni = getOptions().burn.slot.back();
        require((p.species.density[ni] == 0) == (dt >= 1.e-8), "Crossing limit ignored");
    }
    // A roundoff repair can exceed a tiny sound-crossing budget even
    // for inert material. The original rejection must survive screening.
    initial.species.density[getOptions().burn.slot[1]] = -5.e-13;
    auto full = initial;
    throws<Reject>([&] { react(initial, 1.e-12); });
    throws<Reject>([&] { react<false>(full, 1.e-12); });
    require(initial.species.density == full.species.density, "Rejected step published changes");
}

}    // namespace

int main() try {
    cold::setup();
    envelope();
    ignition();
    cells();
    tinySteps();
    return 0;
} catch (std::exception const &e) {
    std::cerr << e.what() << '\n';
    return 1;
}
