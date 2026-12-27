// Exercise exactly the literature branch of evolvePatchMHD's adapt lambda.
#include <algorithm>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <optional>
#include <stdexcept>
#include <vector>

#include "mhd_measurements.hpp"
#include "mhd_volume_run.hpp"

namespace {
namespace tests = mhd::literature;
namespace volume = mhd::volume;

template <class Grid>
void check(Grid const &g, char const *stage) {
    std::uint64_t hash = 14695981039346656037ULL;
    auto const add = [&](double x) {
        if (!std::isfinite(x))
            throw std::runtime_error("Nonfinite state");
        hash = (hash ^ std::bit_cast<std::uint64_t>(x)) * 1099511628211ULL;
    };
    double pressure = 1e30;
    for (auto b : g.background())
        add(b);
    for (std::size_t p = 0; p < g.size(); ++p) {
        auto const &[level, box] = g.region(p);
        add(level);
        for (int k = 0; k < Grid::dimensions; ++k) {
            add(box.lowerBound(k));
            add(box.upperBound(k));
        }
        auto const &fields = g.state(p);
        for (auto const &field : fields)
            for (auto const &mode : field)
                for (double x : mode)
                    add(x);
        for (auto const &cell : g.potential(p))
            for (double x : cell)
                add(x);
        for (int i = 0; i < box.volume(); ++i) {
            typename Grid::State u;
            for (int f = 0; f < u.fieldCount(); ++f)
                u[f] = fields[f][0][i];
            pressure = std::min(pressure, u.getPressure());
        }
    }
    double const div = g.maxMagneticDivergence(), jump = g.maxNormalJump();
    if (!(div < 1.e-11 && jump < 1.e-11 && pressure > 0))
        throw std::runtime_error("Invalid CT state");
    std::printf("%s cells=%zu hash=%016llx div=%a jump=%a p=%a E=%a\n", stage,
        g.cells(), static_cast<unsigned long long>(hash), div, jump, pressure, g.totals()[4]);
}

template <class Grid>
void restart(Grid &g) {
    typename Grid::Layout layout;
    typename Grid::Potentials a;
    std::vector<typename Grid::Fields> fields;
    for (std::size_t p = 0; p < g.size(); ++p) {
        layout.push_back(g.region(p));
        fields.push_back(g.state(p));
        a.push_back(g.potential(p));
    }
    g.restore(layout, fields, true, g.background(), std::move(a));
}

template <int D>
void run(int count, bool moving, bool subcycle = false) {
    using Grid = amr::MHD<D, 3>;
    using State = typename Grid::State;
    using Clock = std::chrono::steady_clock;
    constexpr auto kind = tests::Case::fast;
    std::optional<tests::Case> const problem(kind);
    auto const &options = getOptions().amr;
    Grid grid(D == 2 ? 32 : 8, 1, amr::LayoutMode::patch, 2);
    if constexpr (D == 2)
        grid.initialize([](auto const &x) { return tests::initial(kind, x); },
            [](auto const &x) { return tests::potential(kind, x); }, tests::background(kind));
    else
        grid.initialize([](auto const &x) { return volume::smoothState(kind, x); },
            [](auto const &x) { return volume::potential(kind, x); }, volume::background(kind));
    tests::RegridState before, after;
    double time = 0, regridEnergyError = 0;
    int samples = 0;
    auto const adapt = [&]() -> bool {
#include "adapt.inc"
        throw std::logic_error("Missing problem");
    };
    if (!adapt() || !grid.coarseFineFaces() || adapt())
        throw std::runtime_error("Expected one initial change");
    samples = 0;
    int changes = 0;
    if (!count)
        check(grid, "ready");
    double us = 0;
    int const repeats = count ? (moving ? count : 16 * count) : 4;
    for (int i = 0; i < repeats; ++i) {
        time = moving && !(i % 2) ? .125 : 0.;
        auto const start = count ? Clock::now() : Clock::time_point{};
        bool const changed = adapt();
        if (count)
            us += std::chrono::duration<double, std::micro>(Clock::now() - start).count();
        if (changed != moving)
            throw std::logic_error("Unexpected layout");
        changes += changed;
        if (!count) {
            check(grid, "adapted");
            if (i == 1) {
                restart(grid);
                check(grid, "restored");
            }
            auto const stepping = subcycle ? amr::TimeStepping::subcycle : amr::TimeStepping::synchronized;
            double const dt = grid.advance(0., 1.e-5, stepping);
            if (dt != 1.e-5 || grid.lastFineSteps() != (1 << int(subcycle)))
                throw std::runtime_error("Unexpected step");
            check(grid, "advanced");
        }
    }
    if (samples != (DEFERRED ? 2 * changes : repeats + changes))
        throw std::runtime_error("Incorrect number of diagnostic calls");
    std::printf("D=%d moving=%d sub=%d changes=%d repeats=%d samples=%d", D, int(moving),
        int(subcycle), changes, repeats, samples);
    if (count)
        std::printf(" us=%.9f", us / repeats);
    std::printf(" div=%a,%a jump=%a,%a p=%a,%a dE=%a\n",
        before.divergence, after.divergence, before.normal, after.normal,
        before.minPressure, after.minPressure, regridEnergyError);
    check(grid, "final");
    if (!count) {
        if constexpr (D == 2) {
            auto const d = tests::measure(grid, kind, 0., "");
            tests::report(kind, 0., d, d.magnetic);
        } else {
            double start = 0;
            volume::reportPatch(grid, kind, 0., start, "");
        }
    }
}
}    // namespace

int main(int argc, char **argv) {
    globalOptions.hydro.gamma = 5. / 3;
    globalOptions.hydro.mhdCleaning = MhdCleaning::ct;
    globalOptions.amr.distributed = false;
    int const count = argc > 1 ? std::atoi(argv[1]) : 0;
    for (bool moving : {false, true}) {
        run<2>(count, moving);
        run<3>(count, moving);
        if (!count) {
            run<2>(0, moving, true);
            run<3>(0, moving, true);
        }
    }
}
