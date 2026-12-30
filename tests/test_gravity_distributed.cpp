// Compare complete local fields, including every physical and slab ghost,
// against single-locality transforms and isolated multigrid.
#include <algorithm>
#include <array>
#include <cfenv>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string>
#include <vector>

#include <fftw3-hpx-runtime.hpp>
#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>

#include "amr_collectives.hpp"
#include "amr_gas_range.hpp"
#include "amr_launch.hpp"
#include "amr_poisson.hpp"
#include "distributed_fft.hpp"
#include "gravity.hpp"
#include "options.hpp"
#include "problems.hpp"
#include "signed_gravity_check.hpp"

namespace {
namespace dist = amr::distributed;
using gravity::Boundary;
using gravity::Method;

void check(bool success, char const *reason) {
    if (dist::maximum({double(!success), 0, 0, 0})[0])
        throw std::runtime_error(reason);
}

void fields(int dimensions, int order, Boundary boundary, int n = 8, Method method = Method::fft) {
    constexpr double length = 3.25, G = 0.625;
    int const g = order / 2, nz = dimensions == 2 ? 1 : n;
    using Split = gravity::DistributedFft::Split;
    gravity::DistributedFft slab(n, length, G, boundary, dimensions, order,
        method == Method::p3m ? Split::grid : Split::none);
    gravity::Solver serial(n, length, {.boundary = boundary, .order = order,
        .gravitationalConstant = G, .method = method, .dimensions = dimensions});
    int const first = slab.firstPlane(), end = first + slab.planeCount();
    bool ok = slab.spacing() == length / n &&
        slab.scalarSource().size() == std::size_t(end - first) * n * nz;
    for (int i = 0; i < n; ++i)
        ok &= (slab.owner(i) == dist::rank()) == (first <= i && i < end);
    check(ok, "Distributed slab ownership mismatch");

    // Non-symmetric data, a corner impulse, a uniform source and a reset.
    std::vector<double> initial;
    double mean = 0;
    bool saved = false;
    auto const density = [](std::size_t i) {
        return 1.125 + 0.25 * std::cos(0.125 * i) + 0.125 * std::sin(0.75 * i);
    };
    for (int pass : {0, 1, 2, 3, 0}) {
        auto source = serial.scalarSource();
        for (std::size_t i = 0; i < source.size(); ++i) {
            if (pass == 0)
                source[i] = density(i);
            else if (pass == 1)
                source[i] = i == std::size_t(n - 1) ? 1. : 0.;
            else
                source[i] = pass == 2 ? 1. : 0.;
        }
        std::copy_n(source.begin() + first * n * nz, slab.scalarSource().size(),
            slab.scalarSource().begin());
        serial.solve(source);
        slab.solve();
        if (pass == 3 || dist::sites() == 1)
            ok &= slab.bytes() == 0 && slab.packets() == 0;
        if (pass == 0) {
            auto const field = slab.potentialSlab();
            if (saved)
                check(slab.background() == mean && std::ranges::equal(field, initial),
                    "Repeated distributed mean or potential changed");
            else {
                initial.assign(field.begin(), field.end());
                mean = slab.background();
                saved = true;
            }
        }
        auto const compare = [&](double a, double b) {
            ok &= std::isfinite(a) && std::isfinite(b) &&
                std::abs(a - b) <= 2.e-11 * std::max(1., std::abs(b));
        };
        if (pass == 2)
            compare(slab.background(), boundary == Boundary::periodic ? 1. : 0.);
        if (first != end) {
            for (int i = first - g; i < end + g; ++i)
                for (int j = -g; j < n + g; ++j)
                    for (int k = nz == 1 ? 0 : -g; k < (nz == 1 ? 1 : n + g); ++k)
                        compare(slab.potential(i, j, k), serial.potential(i, j, k));
            for (int i = first; i < end; ++i)
                for (int j = 0; j < n; ++j)
                    for (int k = 0; k < nz; ++k) {
                        auto const a = slab.acceleration(i, j, k);
                        auto const b = serial.acceleration(i, j, k);
                        for (int axis = 0; axis < 3; ++axis)
                            compare(a[axis], b[axis]);
                    }
        }
        check(ok, "Distributed potential, background or force mismatch");
    }
    auto rho = slab.scalarSource();
    std::fill(rho.begin(), rho.end(), 0.);
    if (first == 0)
        rho.front() = std::numeric_limits<double>::quiet_NaN();
    bool rejected = false;
    try {
        slab.solve();
    } catch (std::invalid_argument const &) {
        rejected = true;
    }
    check(rejected, "Nonfinite source on one owner must fail on all");

    // Reuse the same plan after rejection. Alternate the two-remap grid
    // solve with a one-remap correction, with no test vote between them.
    if (method == Method::p3m && boundary == Boundary::periodic && order == 2) {
        for (int pass = 0; pass < 6; ++pass) {
            for (std::size_t j = 0; j < rho.size(); ++j) {
                auto const i = std::size_t(first) * n * nz + j;
                rho[j] = pass % 2 ? density(i) : double(i == std::size_t(pass));
            }
            if (pass % 2) {
                slab.solve();
                ok &= slab.background() == mean && std::ranges::equal(slab.potentialSlab(), initial);
            } else {
                slab.solveP3mCorrection();
            }
        }
        check(ok, "Stale distributed P3M remap after retry");
    }
}

// Exercise the opt-in periodic tree independently of the exact serial
// controls. Empty sites, uneven ownership and a failed solve must all
// advance the same channel tags, including across repeated calls.
void periodicTree(int n) {
    dist::PeriodicPoisson slab(n, 2., 1.);
    // A console-only configuration error must fail collectively before
    // opening channels. The same instance must still accept a valid retry.
    if (n == 4) {
        for (auto key : {"OCTOII_POISSON_REDUCTION", "OCTOII_POISSON_PLACEMENT",
                 "OCTOII_POISSON_HALO", "OCTOII_POISSON_SMOOTH"}) {
            auto const *value = std::getenv(key);
            std::string const saved = value ? value : "";
            bool const present = value != nullptr;
            if (!dist::rank())
                setenv(key, "invalid", 1);
            dist::Result report{};
            bool rejected = false;
            try {
                slab.solve(report);
            } catch (std::invalid_argument const &) {
                rejected = true;
            }
            if (!dist::rank()) {
                if (present)
                    setenv(key, saved.c_str(), 1);
                else
                    unsetenv(key);
            }
            check(rejected, "Invalid multigrid route must fail on all owners");
        }
    }
    auto const *setting = std::getenv("OCTOII_POISSON_REDUCTION");
    std::string const previous = setting ? setting : "";
    if (!dist::rank())
        setenv("OCTOII_POISSON_REDUCTION", "tree", 1);
    gravity::Solver serial(n, 2., {.boundary = Boundary::periodic,
        .gravitationalConstant = 1., .tolerance = 1.e-11});
    auto const offset = std::size_t(slab.firstPlane()) * n * n;
    std::vector<double> initial;
    double firstResidual = 0;
    for (int pass = 0; pass < 4; ++pass) {
        auto source = serial.scalarSource();
        for (std::size_t i = 0; i < source.size(); ++i)
            source[i] = .25 * std::sin(.1234 * (i + 1)) + (i % 7 == 0);
        source[1] += 8.;
        source.back() -= 2.;
        if (pass == 1)
            source.back() = std::numeric_limits<double>::quiet_NaN();
        if (pass == 2) {
            constexpr bool wide = std::numeric_limits<long double>::max_exponent >
                std::numeric_limits<double>::max_exponent;
            std::fill(source.begin(), source.end(), wide ? 0x1p1022 : 1.);
        }
        auto local = slab.scalarSource();
        std::copy_n(source.begin() + offset, local.size(), local.begin());
        dist::Result report{};
        bool rejected = false;
        double residual = 0;
        try {
            residual = slab.solve(report);
        } catch (std::invalid_argument const &) {
            if (pass != 1)
                throw;
            rejected = true;
        }
        check(rejected == (pass == 1), "Periodic tree source validity vote failed");
        if (pass == 1)
            continue;
        auto const slabPhi = slab.potentialSlab();
        check(gas_range::samePotential(slab, n), "Incorrect local multigrid potential layout");
        if (pass == 2) {
            check(!report.poissonCycles && !residual && slab.background() == source.front() &&
                std::ranges::all_of(slabPhi, [](double v) { return v == 0.; }),
                "Periodic tree uniform source or wide sum failed");
            continue;
        }
        if (!pass) {
            initial.assign(slabPhi.begin(), slabPhi.end());
            firstResidual = residual;
        } else {
            check(firstResidual == residual && std::ranges::equal(slabPhi, initial),
                "Periodic tree repeat failed");
        }
        serial.solve(source);
        bool ok = std::isfinite(residual) && residual >= 0 && residual <= 1.e-11;
        auto const compare = [&](double a, double b) {
            ok &= std::isfinite(a) && std::isfinite(b) &&
                std::abs(a - b) <= 1.e-12 * std::max(1., std::abs(b));
        };
        for (int i = slab.firstPlane(); i < slab.firstPlane() + slab.planeCount(); ++i)
            for (int j = 0; j < n; ++j)
                for (int k = 0; k < n; ++k) {
                    compare(slab.potential(i, j, k), serial.potential(i, j, k));
                    auto const a = slab.acceleration(i, j, k);
                    auto const b = serial.acceleration(i, j, k);
                    for (int d = 0; d < 3; ++d)
                        compare(a[d], b[d]);
                }
        check(ok, "Periodic tree potential, force or residual mismatch");
    }
    if (!dist::rank()) {
        if (previous.empty())
            unsetenv("OCTOII_POISSON_REDUCTION");
        else
            setenv("OCTOII_POISSON_REDUCTION", previous.c_str(), 1);
    }
}

void isolatedMultigrid(int n, int degree) {
    constexpr double length = 3.25, G = .625, tolerance = 1.e-11;
    dist::IsolatedPoisson slab(n, length, G, degree);
    gravity::Solver serial(n, length, {.boundary = Boundary::multipole, .order = 2,
        .gravitationalConstant = G, .degree = degree, .tolerance = tolerance});
    int const first = slab.firstPlane(), end = first + slab.planeCount();
    bool ok = first >= 0 && first <= end && end <= n && slab.spacing() == length / n &&
        slab.scalarSource().size() == std::size_t(end - first) * n * n;
    for (int i = 0; i < n; ++i)
        ok &= (slab.owner(i) == dist::rank()) == (first <= i && i < end);
    check(ok, "Isolated multigrid slab ownership mismatch");

    enum class Case { compact, corner, zero, invalid, repeat };
    std::vector<double> initial(slab.scalarSource().size());
    for (auto pass : {Case::compact, Case::corner, Case::zero, Case::invalid, Case::repeat}) {
        auto source = serial.scalarSource();
        std::fill(source.begin(), source.end(), 0.);
        if (pass == Case::compact || pass == Case::repeat) {
            // Break reflection symmetry about all axes, including across the
            // central slab seam. Coordinates are measured in half cells.
            int const radius = 3 * n / 4;
            for (int i = 0; i < n; ++i)
                for (int j = 0; j < n; ++j)
                    for (int k = 0; k < n; ++k) {
                        int const x = 2 * i + 1 - n, y = 2 * j + 1 - n, z = 2 * k + 1 - n;
                        if (x * x + y * y + z * z <= radius * radius)
                            source[(i * n + j) * n + k] = 1. + (4 * x - 2 * y + z) / (8. * n);
                    }
        } else if (pass == Case::corner) {
            source.back() = 1.;
        } else if (pass == Case::invalid) {
            source.back() = std::numeric_limits<double>::quiet_NaN();
        }
        auto local = slab.scalarSource();
        std::copy_n(source.begin() + first * n * n, local.size(), local.begin());
        dist::Result report{};
        if (pass == Case::invalid) {
            bool rejected = false;
            try {
                slab.solve(report);
            } catch (std::invalid_argument const &) {
                rejected = true;
            }
            check(rejected, "Nonfinite isolated source on one owner must fail on all");
            continue;
        }
        double const residual = slab.solve(report);
        auto const ref = serial.solve(source);
        ok = std::isfinite(residual) && residual >= 0 && residual <= tolerance &&
            slab.outsideExpansion() == ref.outsideExpansion &&
            ref.outsideExpansion == (pass == Case::corner);
        if (pass == Case::zero)
            ok &= residual == 0 && report.poissonCycles == 0;
        else
            ok &= report.poissonCycles > 0;
        check(ok, "Isolated multigrid residual, cycles or exterior support mismatch");

        auto const compare = [&](double actual, double expected) {
            ok &= std::isfinite(actual) && std::isfinite(expected) &&
                std::abs(actual - expected) <= 1.e-12 * std::max(1., std::abs(expected));
            if (pass == Case::zero)
                ok &= actual == 0;
        };
        std::size_t p = 0;
        for (int i = first; i < end; ++i)
            for (int j = 0; j < n; ++j)
                for (int k = 0; k < n; ++k, ++p) {
                    double const phi = slab.potential(i, j, k);
                    compare(phi, serial.potential(i, j, k));
                    if (pass == Case::compact)
                        initial[p] = phi;
                    if (pass == Case::repeat)
                        ok &= initial[p] == phi;
                    auto const a = slab.acceleration(i, j, k);
                    auto const b = serial.acceleration(i, j, k);
                    for (int d = 0; d < 3; ++d)
                        compare(a[d], b[d]);
                }
        check(ok, "Isolated multigrid potential, force or repeat mismatch");
    }
}

// Reuse the same four solvers for changing, asymmetric sources. Exercise
// thin slabs, empty ranks and the isolated sample cache on the second solve.
template <typename Solver>
void smoothing(int n) {
    Solver base(n, 1., 1.), paired(n, 1., 1.), fine(n, 1., 1.), one(n, 1., 1.);
    auto const save = [](char const *key) -> std::string {
        auto const *value = std::getenv(key);
        return value ? value : "";
    };
    auto const halo = save("OCTOII_POISSON_HALO"), smooth = save("OCTOII_POISSON_SMOOTH");
    for (int pass = 0; pass < 2; ++pass) {
        dist::Result control{};
        auto const run = [&](Solver &solver, char const *exchange, char const *schedule,
                             dist::Result &report) {
            if (!dist::rank() && !pass) {
                setenv("OCTOII_POISSON_HALO", exchange, 1);
                setenv("OCTOII_POISSON_SMOOTH", schedule, 1);
            }
            auto source = solver.scalarSource();
            for (size_t p = 0; p < source.size(); ++p) {
                size_t const global = size_t(solver.firstPlane()) * n * n + p;
                source[p] = 1. + double((global * (7 + pass) + pass) % 29) / 32.;
            }
            return solver.solve(report);
        };
        double const expected = run(base, "color", "full", control);
        auto const compare = [&](Solver &solver, char const *schedule, bool exact) {
            dist::Result report{};
            double const residual = run(solver, "paired", schedule, report);
            bool ok = residual >= 0 && residual <= 1.e-11;
            if (exact) {
                ok &= expected == residual && control.poissonCycles == report.poissonCycles;
                if (dist::sites() > 2 && solver.planeCount())
                    ok &= report.poissonPackets < control.poissonPackets;
            }
            auto const close = [&](double x, double y) {
                return std::isfinite(x) && std::isfinite(y) &&
                    (exact ? x == y : std::abs(x - y) <= 1.e-10 * std::max(1., std::abs(y)));
            };
            for (int i = base.firstPlane(); i < base.firstPlane() + base.planeCount(); ++i)
                for (int j = 0; j < n; ++j)
                    for (int k = 0; k < n; ++k) {
                        ok &= close(solver.potential(i, j, k), base.potential(i, j, k));
                        auto const a = solver.acceleration(i, j, k);
                        auto const b = base.acceleration(i, j, k);
                        for (int d = 0; d < 3; ++d)
                            ok &= close(a[d], b[d]);
                    }
            check(ok, "Paired halo, source refresh or selective smoothing mismatch");
        };
        compare(paired, "full", true);
        compare(fine, "fine", false);
        compare(one, "one", false);
    }
    if (!dist::rank()) {
        auto const restore = [](char const *key, std::string const &value) {
            if (value.empty())
                unsetenv(key);
            else
                setenv(key, value.c_str(), 1);
        };
        restore("OCTOII_POISSON_HALO", halo);
        restore("OCTOII_POISSON_SMOOTH", smooth);
    }
}

void wideScale() {
    if constexpr (std::numeric_limits<long double>::max_exponent >
            std::numeric_limits<double>::max_exponent) {
        constexpr double G = 1.e308;
        gravity::DistributedFft slab(8, 8., G, Boundary::periodic, 2);
        // At the Nyquist frequency the Poisson multiplier is -4/pi.
        // With the internal scale of 1/2, 2G overflows but 4G/pi fits.
        auto rho = slab.scalarSource();
        for (std::size_t k = 0; k < rho.size(); ++k)
            rho[k] = k % 2 ? 1. : -1.;
        std::feclearexcept(FE_OVERFLOW);
        slab.solve();
        bool ok = !std::fetestexcept(FE_OVERFLOW);
        for (int i = slab.firstPlane(); i < slab.firstPlane() + slab.planeCount(); ++i)
            ok &= std::abs(slab.potential(i, 0) / G - 4 / std::numbers::pi) < 2.e-14;
        check(ok, "Overflow restoring a finite periodic potential");
    }
}

void wideForce(int d, int order) {
    constexpr int n = 8;
    constexpr double G = 7.e306, t = 2 * std::numbers::pi / n;
    bool ok = true;
    for (double box : {double(n), std::numeric_limits<double>::min(),
             std::numeric_limits<double>::max()}) {
        gravity::DistributedFft slab(n, box, G, Boundary::periodic, d, order);
        int const first = slab.firstPlane(), end = first + slab.planeCount();
        auto out = slab.scalarSource().begin();
        for (int i = first; i < end; ++i)
            for (int j = 0; j < (d == 2 ? n : n * n); ++j)
                *out++ = box == n ? std::sin(t * i) : 0.;
        slab.solve();
        double const symbol = order == 2 ? std::sin(t) : order == 4 ?
            (8 * std::sin(t) - std::sin(2 * t)) / 6 :
            (45 * std::sin(t) - 9 * std::sin(2 * t) + std::sin(3 * t)) / 30;
        std::feclearexcept(FE_INVALID | FE_OVERFLOW);
        for (int i = first; i < end; ++i) {
            auto const force = slab.acceleration(i, 0);
            if (box == n)
                ok &= std::abs(force[0] / G - n * n * symbol * std::cos(t * i) /
                    std::numbers::pi) < 1.e-12;
            else
                ok &= force == std::array<double, 3>{};
        }
        ok &= !std::fetestexcept(FE_INVALID | FE_OVERFLOW);
    }
    check(ok, "Intermediate overflow in a finite distributed force");
}

void checkP3mCorrection(int n) {
    constexpr double length = 3.25, G = .625;
    gravity::Solver grid(n, length, {.boundary = Boundary::periodic,
        .gravitationalConstant = G, .method = Method::p3m});
    dist::PeriodicPoisson field(n, length, G, 0, false, Method::p3m);
    dist::PeriodicPoisson cloud(n, length, G, 0, false, Method::p3m, true);
    int const first = field.firstPlane(), end = first + field.planeCount();
    auto const fill = [&](auto local, int offset) {
        std::size_t i = std::size_t(offset) * n * n;
        for (double &v : local) {
            v = 1.5 + std::cos(.723 * i) + (i == std::size_t(n) * n * n - 1 ? 5. : 0.);
            ++i;
        }
    };
    fill(cloud.scalarSource(), first);
    fill(grid.scalarSource(), 0);
    dist::Result expected{};
    cloud.solve(expected);
    grid.solve(grid.scalarSource());
    for (bool correction : {true, false, true}) {
        fill(field.scalarSource(), first);
        dist::Result report{};
        if (correction)
            field.solveP3mCorrection(report);
        else
            field.solve(report);
        bool ok = report.poissonCells == expected.poissonCells;
        // Only the cloud FFT traffic is needed. The subtraction of the
        // full stencil must not exchange a second set of density planes.
        if (correction)
            ok &= report.poissonBytes == expected.poissonBytes &&
                report.poissonPackets == expected.poissonPackets &&
                report.gravityBytes == expected.gravityBytes &&
                report.gravityPackets == expected.gravityPackets;
        auto const compare = [&](double value, double full, double clouds) {
            double const error = correction ? value + full - clouds : value - full;
            ok &= std::abs(error) < 2.e-12;
        };
        if (first != end)
            for (int i = first - 1; i <= end; ++i)
                for (int j = -1; j <= n; ++j)
                    for (int k = -1; k <= n; ++k)
                        compare(field.potential(i, j, k), grid.potential(i, j, k),
                            cloud.potential(i, j, k));
        for (int i = first; i < end; ++i)
            for (int j = 0; j < n; ++j)
                for (int k = 0; k < n; ++k) {
                    auto const a = field.acceleration(i, j, k);
                    auto const b = grid.acceleration(i, j, k);
                    auto const c = cloud.acceleration(i, j, k);
                    for (int d = 0; d < 3; ++d)
                        compare(a[d], b[d], c[d]);
                }
        check(ok, "Distributed particle mesh difference or traffic mismatch");
    }
}

void checkAdapter(Method method) {
    constexpr int n = 8;
    dist::PeriodicPoisson field(n, 1., 1., 0, false, method);
    auto density = field.scalarSource();
    auto out = density.begin();
    for (int i = field.firstPlane(); i < field.firstPlane() + field.planeCount(); ++i)
        for (int j = 0; j < n * n; ++j)
            *out++ = 1 + (i == 0);
    dist::Result traffic{};
    double const residual = field.solve(traffic);
    bool ok = residual == 0 && !field.device() && field.background() == 1.125;
    ok &= gas_range::samePotential(field, n);
    for (int i = field.firstPlane(); i < field.firstPlane() + field.planeCount(); ++i) {
        auto const row = field.potentialRow(i, -1);
        ok &= row.size() == n && row.back() == field.potential(i, n - 1, -1);
        ok &= std::isfinite(field.acceleration(i, 0, 0)[0]);
    }
    check(ok, "PeriodicPoisson FFT adapter mismatch");
}
}    // namespace

int run(hpx::program_options::variables_map &options) {
    int status = 0;
    try {
        if (int(dist::sites()) != options["sites"].as<int>())
            throw std::runtime_error("Unexpected locality count");
        for (int d : {2, 3})
            for (int order : {2, 4, 6})
                for (auto boundary : {Boundary::periodic, Boundary::multipole, Boundary::james})
                    fields(d, order, boundary);
        // More localities than source planes is valid. With three
        // sites the source, output and spectral slabs differ in size.
        for (int d : {2, 3}) {
            fields(d, 2, Boundary::multipole, 2);
            fields(d, 4, Boundary::multipole, 16);
        }
        wideScale();
        for (int d : {2, 3})
            for (int order : {2, 4, 6})
                wideForce(d, order);
        for (int order : {2, 4, 6})
            for (auto boundary : {Boundary::periodic, Boundary::multipole, Boundary::james})
                fields(3, order, boundary, 8, Method::p3m);
        for (auto boundary : {Boundary::periodic, Boundary::multipole}) {
            fields(3, 2, boundary, 2, Method::p3m);
            fields(3, 4, boundary, 16, Method::p3m);
        }
        checkAdapter(Method::fft);
        checkAdapter(Method::p3m);
        checkP3mCorrection(2);
        checkP3mCorrection(8);
        for (int n : {8, 32}) {
            smoothing<dist::PeriodicPoisson>(n);
            smoothing<dist::IsolatedPoisson>(n);
        }
        for (auto const method : {Method::multigrid, Method::fft}) {
            namespace sg = signed_gravity;
            check(sg::scalar(method), "Signed periodic scalar scaling changed the field");
            dist::PeriodicPoisson field(sg::width, 1., sg::smallG, 0, false, method);
            dist::PeriodicPoisson control(sg::width, 1., sg::referenceG, 0, false, method);
            check(sg::compare(field, control, field.firstPlane(), [](auto &grid, auto) {
                dist::Result result{};
                double const residual = grid.solve(result);
                return std::pair{result.poissonCycles, residual};
            }), "Signed periodic slab scaling changed the field");
        }
        check(gas_range::verify(1.), "Ordinary gas gather failed");
        check(gas_range::verify(1.6e308), "Overflow in a finite gas-cell force");
        periodicTree(4);
        periodicTree(64);
        isolatedMultigrid(4, 0);
        isolatedMultigrid(8, 4);
        isolatedMultigrid(16, 4);
        isolatedMultigrid(16, 8);
        // The 64 -> 32 step uses several owners even with cutoff 16.
        isolatedMultigrid(64, 4);
        if (!dist::rank())
            std::printf("Distributed FFT gravity verified on %zu localities\n", dist::sites());
    } catch (std::exception const &e) {
        std::fprintf(stderr, "FFT gravity test failed: %s\n", e.what());
        status = 1;
    }
    auto const global = dist::maximum({double(status), 0, 0, 0});
    if (!dist::rank()) {
        // The console launches the actual driver actions. Worker hpx_main
        // tasks have finished the slab collectives and can serve requests.
        if (dist::sites() > 1 && global[0] == 0) {
            try {
                Options options;
                options.grid.cellsPerAxis = 8;
                options.grid.order = 4;
                options.amr.distributed = true;
                options.gravity.solver = Method::fft;
                options.output.enabled = false;
                options.initial.totalMass = 1.;
                for (int d : {2, 3}) {
                    options.gravity.dimensions = d;
                    for (auto mode : {"periodic", "multipole"}) {
                        options.run.mode = mode;
                        problems::runGravity(options);
                    }
                }
                options.gravity.solver = Method::p3m;
                for (auto mode : {"periodic", "multipole"}) {
                    options.run.mode = mode;
                    problems::runGravity(options);
                }
                options.run.mode = "multipole";
                options.gravity.dimensions = 3;
                options.gravity.solver = Method::multigrid;
                options.grid.order = 2;
                problems::runGravity(options);
                options.grid.order = 4;
                bool rejected = false;
                try {
                    problems::runGravity(options);
                } catch (std::invalid_argument const &) {
                    rejected = true;
                }
                if (!rejected)
                    throw std::runtime_error("Distributed isolated multigrid accepted order 4");
            } catch (std::exception const &error) {
                std::fprintf(stderr, "Distributed gravity driver failed: %s\n", error.what());
                status = 1;
            }
        }
        hpx::finalize();
    }
    return status || global[0];
}

int main(int argc, char **argv) {
    namespace po = hpx::program_options;
    po::options_description options;
    options.add_options()("sites", po::value<int>()->default_value(1), "Expected HPX localities");
    hpx::init_params params;
    params.desc_cmdline = options;
    params.cfg = {"hpx.run_hpx_main!=1", "hpx.stacks.small_size=1048576"};
    fftw_hpx::configure_runtime(params);
    return hpx::init(run, argc, argv, params);
}
