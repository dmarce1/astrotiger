// Physical profiles and actual HPX owner work for the 3D modal CT driver.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstring>
#include <exception>
#include <iterator>
#include <limits>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>

#include "amr_mhd.hpp"
#include "amr_mhd_retry.hpp"
#include "amr_mhd_sheet.hpp"
#include "amr_mhd_volume.hpp"
#include "amr_workers.hpp"

namespace volume_test {

void configure(double gamma, bool hll) {
    globalOptions.hydro.mhdSolver = hll ? RiemannSolver::hll : RiemannSolver::hlld;
    globalOptions.hydro.gamma = gamma;
    globalOptions.hydro.mhdCleaning = MhdCleaning::ct;
    globalOptions.hydro.integrator = "rk";
    globalOptions.hydro.reconstruction = "modal";
}

}    // namespace volume_test

HPX_PLAIN_ACTION(volume_test::configure, configureVolumeMhd_action);

namespace {

namespace d = amr::distributed;
using Grid = amr::MHD<3, 3>;
using mhd::volume::PatchRotor;
using mhd::volume::Point;
using mhd::volume::Shock;
using std::numbers::pi;

void require(bool yes, char const *what) {
    if (!yes)
        throw std::runtime_error(what);
}

// Only the rotor uses the new public initial condition. Keep the remaining
// profiles in this test to reproduce their admissibility limits.
struct Profile {
    Shock kind;

    explicit Profile(std::string const &name) : kind(mhd::volume::identify(name)) {
        if (mhd::volume::tube(kind))
            throw std::invalid_argument("Not a periodic profile");
    }

    mhd::volume::State operator()(Point const &x) const {
        return kind == Shock::rotor ? PatchRotor{}(x) : mhd::volume::shockState(kind, x);
    }

    Point background() const {
        if (kind == Shock::rotor)
            return PatchRotor::background();
        if (kind == Shock::sheet || kind == Shock::ot)
            return {};
        auto const u = (*this)({});
        return {u[5], u[6], u[7]};
    }

    Point potential(Point const &x) const {
        if (kind == Shock::rotor)
            return PatchRotor::potential(x);
        if (kind == Shock::sheet)
            return {mhd::literature::potential(mhd::literature::Case::sheet, {x[0], x[1]})[0], 0., 0.};
        if (kind != Shock::ot)
            return {};
        // Integrate the transverse modes of the scaled Eq. 5.21 in
        // arXiv:1905.13722. The CT basis stores (Az, -Ay, Ax).
        constexpr double k = 2 * pi, scale = mhd::literature::fieldUnit / k;
        double const cx = std::cos(k * x[0]), cz = std::cos(k * x[2]);
        return {scale * (cx + .5 * std::cos(2 * k * x[1])),
            .5 * scale * (cx - cz), .5 * scale * (std::cos(k * x[1]) - cz)};
    }

    bool refine(Grid &grid) const {
        if (kind != Shock::sheet)
            return grid.adapt(kind == Shock::ot ? .30 : .08);
        // The density and magnetic energy do not mark a sign reversal.
        std::vector<std::vector<amr::PointD<3>>> tags(1);
        for (int i : {2, 6})
            for (int j = 0; j < 8; j += 2)
                for (int k = 0; k < 8; k += 2)
                    tags[0].push_back({i, j, k});
        return grid.regrid(amr::makeLayout<3>(8, std::move(tags), grid.layoutMode(), 2));
    }

    double endTime() const {
        return kind == Shock::rotor ? .15 : kind == Shock::ot ? .5 : kind == Shock::sheet ? 10 : .2;
    }
};

// Independent of the production profile and potential. The two transverse
// frequencies and the z polarization distinguish this from an extruded OT.
auto reference(Point x, Shock kind, double gamma) {
    double const b = 1. / std::sqrt(4 * pi);
    Point velocity, magnetic;
    double density, pressure;
    if (kind == Shock::blast || kind == Shock::axial) {
        double const r = std::hypot(x[0] - .5, x[1] - .5, x[2] - .5);
        density = 1;
        pressure = r < .1 ? 10. : .1;
        velocity = {};
        magnetic = {1., 0., 0.};
        if (kind == Shock::blast)
            magnetic.fill(std::sqrt(1. / 3));
    } else if (kind == Shock::sheet) {
        density = 1;
        pressure = .05 / (4 * pi);
        velocity = {.1 * std::sin(2 * pi * x[1]) * std::cos(2 * pi * x[2]), 0., 0.};
        magnetic = {0., std::abs(x[0] - .5) > .25 ? b : -b, 0.};
    } else if (kind == Shock::rotor) {
        for (auto &a : x)
            a -= .5;
        double const r = std::hypot(x[0], x[1], x[2]);
        double const f = r <= .1 ? 1 : r >= .115 ? 0 : (.115 - r) / .015;
        density = 1 + 9 * f;
        pressure = 1;
        double const w = r <= .1 ? 20. : 2 * f / r;
        velocity = {-w * x[1], w * x[0], 0.};
        magnetic = {5 * b, 0., 0.};
    } else {
        double const a = std::sin(2 * pi * x[0]), c = std::sin(2 * pi * x[1]);
        double const z = std::sin(2 * pi * x[2]);
        density = 25 / (36 * pi);
        pressure = 5 / (12 * pi);
        velocity = {-c, a, 0.};
        magnetic = {b * (.5 * z - std::sin(4 * pi * x[1])), b * (a + .5 * z), .5 * b * (a + c)};
    }
    std::array<double, 9> u{};
    u[3] = density;
    u[4] = pressure / (gamma - 1);
    for (int i = 0; i < 3; ++i) {
        u[i] = density * velocity[i];
        u[5 + i] = magnetic[i];
        u[4] += .5 * (density * velocity[i] * velocity[i] + magnetic[i] * magnetic[i]);
    }
    return u;
}

double checkProfile(Grid const &grid, Profile const &data, double gamma) {
    double worst = 0;
    auto const check = [&](double a, double b) {
        require(std::abs(a - b) < 3.e-13, "profile or projected cell mean");
        worst = std::max(worst, std::abs(a - b));
    };
    for (Point const x : {Point{.5, .5, .5}, Point{.52, .53, .60}, Point{.52, .53, .62},
             Point{.30, .31, .77}}) {
        auto const u = data(x);
        auto const exact = reference(x, data.kind, gamma);
        for (int f = 0; f < 9; ++f)
            check(u[f], exact[f]);
    }

    double const h = 1. / grid.baseWidth();
    double const q = std::sqrt(.6) * h / 2;
    std::array<double, 3> const offset{-q, 0., q}, w{5. / 18, 4. / 9, 5. / 18};
    for (size_t p = 0; p < grid.size(); ++p) {
        auto const &box = grid.region(p).box;
        auto const &fields = grid.state(p);
        forEach(box, [&](auto const &idx) {
            Point const center{h * (idx[0] + .5), h * (idx[1] + .5), h * (idx[2] + .5)};
            std::array<double, 9> avg{};
            for (int i = 0; i < 3; ++i)
                for (int j = 0; j < 3; ++j)
                    for (int k = 0; k < 3; ++k) {
                        auto const u = reference({center[0] + offset[i], center[1] + offset[j],
                            center[2] + offset[k]}, data.kind, gamma);
                        for (int f = 0; f < 9; ++f)
                            avg[f] += w[i] * w[j] * w[k] * u[f];
                    }
            // The projected curl integrates each transverse derivative
            // exactly by endpoint differences. Use analytic sine averages.
            if (data.kind == Shock::ot) {
                auto const sine = [&](int axis, double frequency) {
                    double const a = pi * frequency;
                    return std::sin(2 * a * center[axis]) * std::sin(a * h) / (a * h);
                };
                double const b = 1. / std::sqrt(4 * pi);
                avg[5] = b * (.5 * sine(2, 1) - sine(1, 2));
                avg[6] = b * (sine(0, 1) + .5 * sine(2, 1));
                avg[7] = b * .5 * (sine(0, 1) + sine(1, 1));
            }
            for (int f = 0; f < 9; ++f)
                check(avg[f], fields[f][0][box.flatten(idx)]);
        });
    }
    return worst;
}

// The stage caches B before closing the unresolved interior modes of A.
// A rollback restores A exactly and projects B from that saved potential.
// Compare the derived, nonconstant modes to the fresh curl in this one
// comparison against the untouched peer. Both rolled-back caches must
// still match each other bitwise.
void identical(Grid const &a, Grid const &b, double *reprojection = nullptr) {
    require(a.size() == b.size() && a.totals() == b.totals(), "different totals");
    for (size_t p = 0; p < a.size(); ++p) {
        require(a.region(p).box == b.region(p).box && a.region(p).level == b.region(p).level,
            "different layout");
        for (int f = 0; f < 9; ++f)
            for (size_t m = 0; m < a.state(p)[f].size(); ++m) {
                auto const &x = a.state(p)[f][m], &y = b.state(p)[f][m];
                if (reprojection && f >= 5 && f < 8 && m)
                    continue;
                require(!std::memcmp(std::begin(x), std::begin(y), x.size() * sizeof(double)),
                    "different fluid modes");
            }
        auto const &x = a.potential(p), &y = b.potential(p);
        require(!std::memcmp(x.data(), y.data(), x.size() * sizeof(x.front())), "different curl");
        if (!reprojection)
            continue;
        double const h = 1. / (a.baseWidth() * amr::refinementPower(a.region(p).level));
        for (size_t c = 0; c < x.size(); ++c) {
            auto const curl = amr::PotentialBasis<3, 3>::curl(x[c], a.background(), h);
            for (int f = 5; f < 8; ++f)
                for (size_t m = 1; m < a.state(p)[f].size(); ++m) {
                    int index = 0;
                    for (int power : dg_detail::gradedPowers<3, 3>[m])
                        index = 4 * index + power;
                    double const restored = a.state(p)[f][m][c];
                    double const delta = std::abs(restored - b.state(p)[f][m][c]);
                    require(restored == curl[f - 5][index] &&
                        delta <= 32 * std::numeric_limits<double>::epsilon(), "rollback projection");
                    *reprojection = std::max(*reprojection, delta);
                }
        }
    }
}

// Exercise a retry and an aborted retry without integrating a shock in
// the quick test. Linear By(x) is exactly representable by the curl.
// A small energy slope puts one node close to the pressure boundary.
void retryControls() {
    volume_test::configure(5. / 3, false);
    globalOptions.amr.distributed = false;
    Grid grid(4, 0, amr::LayoutMode::octree, 2);
    constexpr double pressure = .02;
    grid.initialize([](Point const &x) {
        return Grid::State::fromPrimitive(1, {}, pressure, {0., .5 + x[0], 0.});
    }, [](Point const &x) { return Point{.5 * x[0] * (1 - x[0]), 0., 0.}; }, {0., 1., 0.});
    for (size_t m = 1; m < grid.state(0)[4].size(); ++m)
        if (dg_detail::gradedPowers<3, 3>[m] == std::array{1, 0, 0})
            grid.state(0)[4][m][0] -= 1.5 * pressure * (1 - 1.e-6);

    auto const original = grid;
    using volume_retry::advance;
    volume_retry::Report report;
    int calls = 0;
    auto const failOnce = [&] {
        if (++calls == 1)
            throw std::runtime_error(std::string(volume_retry::veto));
    };
    bool caught = false;
    try {
        advance(grid, report, [&]() -> double {
            failOnce();
            throw std::runtime_error("injected retry failure");
        });
    } catch (std::runtime_error const &error) {
        caught = std::string_view(error.what()) == "injected retry failure";
    }
    require(caught && calls == 2 && !report.retries, "retry failure handling");
    identical(original, grid);
    calls = 0;
    double const dt = advance(grid, report, [&] {
        failOnce();
        return 1.e-5;
    });
    require(dt == 1.e-5 && calls == 2 && report.retries == 1 && report.changed == 1 &&
        report.minAfter > report.minBefore, "missing local pressure correction");
    for (size_t p = 0; p < grid.size(); ++p) {
        require(grid.potential(p) == original.potential(p), "modified CT potential");
        for (int c = 0; c < grid.region(p).box.volume(); ++c)
            for (int f = 0; f < 9; ++f)
                for (size_t m = 0; m < grid.state(p)[f].size(); ++m)
                    if (p || c || !m || f != 4)
                        require(grid.state(p)[f][m][c] == original.state(p)[f][m][c],
                            "modified mean, magnetic or unrelated mode");
    }
    require(grid.maxMagneticDivergence() == original.maxMagneticDivergence() &&
        grid.maxNormalJump() == original.maxNormalJump(), "modified CT constraints");
    grid = original;
    grid.state(0)[3][0][1] = -1;
    calls = 0;
    caught = false;
    try {
        advance(grid, report, [&] {
            failOnce();
            return 1.e-5;
        });
    } catch (std::runtime_error const &error) {
        caught = error.what() == volume_retry::veto;
    }
    require(caught && calls == 1 && grid.state(0)[3][0][1] == -1, "masked invalid mean");

    using namespace mhd::volume;
    constexpr auto wave = Case::fast;
    Grid smooth(4, 0, amr::LayoutMode::octree, 2);
    smooth.initialize([](Point const &x) { return smoothState(wave, x); },
        [](Point const &x) { return mhd::volume::potential(wave, x); }, mhd::volume::background(wave));
    auto reference = smooth;
    double const exact = reference.advance(0., 1.e-5);
    report = {};
    require(advance(smooth, report, [&] { return smooth.advance(0., 1.e-5); }) == exact &&
        !report.retries, "changed smooth step");
    identical(reference, smooth);
}

// An admissible mean and uniform field give a strong anchor everywhere.
// A near-zero pressure at one end of the cell still needs a correction.
void sheetControls() {
    using namespace volume_retry;
    Grid grid(4, 0, amr::LayoutMode::octree, 2);
    grid.initialize([](Point const &) {
        return Grid::State::fromPrimitive(1, {}, .02, {0., .125, 0.});
    }, [](Point const &) { return Point{}; }, {0., .125, 0.});
    auto &energy = grid.state(0)[4];
    for (size_t m = 1; m < energy.size(); ++m)
        if (dg_detail::gradedPowers<3, 3>[m] == std::array{1, 0, 0})
            energy[m][0] -= .03 * (1 - 1.e-6);
    auto const original = grid;
    Report report;
    require(propose(grid, report, Trigger::weakAnchor).empty(), "weak anchor control");
    int calls = 0;
    auto const retry = [&]() -> double {
        if (++calls == 1)
            throw std::runtime_error(std::string(veto));
        require(grid.totals() == original.totals() && grid.potential(0) == original.potential(0),
            "changed CT field or conserved mean");
        throw std::runtime_error("abort sheet retry");
    };
    bool aborted = false;
    try {
        advance(grid, report, retry, Trigger::sheetPressure);
    } catch (std::runtime_error const &e) {
        aborted = std::string_view(e.what()) == "abort sheet retry";
    }
    require(aborted && calls == 2 && !report.changed, "missed pressure-only trigger");
    identical(original, grid);
}

// A valley in y is invisible at native Lobatto points. The four subfaces
// include y = 0. Exercise both face orientations and a simultaneous fine
// edit, including the case where the last allowed attempt fails.
void mixedControls() {
    using namespace volume_retry;
    Grid grid(8, 1, amr::LayoutMode::octree, 2);
    grid.initialize([](Point const &) {
        return Grid::State::fromPrimitive(1, {}, .02, {0., .125, 0.});
    }, [](Point const &) { return Point{}; }, {0., .125, 0.});
    require(Profile("current_sheet_3d").refine(grid), "missing synthetic mixed grid");
    size_t coarse = 0, fine = 0;
    while (coarse < grid.size() && grid.region(coarse).level)
        ++coarse;
    while (fine < grid.size() && !grid.region(fine).level)
        ++fine;
    require(coarse < grid.size() && fine < grid.size(), "missing sheet level");

    size_t square = 0, slope = 0;
    for (size_t m = 1; m < kModeSize<3, 3>; ++m) {
        auto const powers = dg_detail::gradedPowers<3, 3>[m];
        if (powers == std::array{0, 2, 0})
            square = m;
        if (powers == std::array{1, 0, 0})
            slope = m;
    }
    require(square && slope, "missing modal powers");
    auto const &box = grid.region(coarse).box;
    auto const right = box.strides()[0];
    grid.state(coarse)[4][square][0] = .06 * (1 - 1.e-6);
    grid.state(coarse)[4][square][right] = .06 * (1 - 1.e-6);
    auto const before = sheet_retry::inspect(grid);
    require(before.native > .01 && before.mortar > 0 && before.mortar < 3.e-8,
        "mortar-only pressure valley");
    grid.state(fine)[4][slope][0] = .03 * (1 - 1.e-6);
    auto const original = grid;
    Report report, failed;
    int calls = 0;
    bool abort = true;
    auto const retry = [&] {
        if (++calls <= 2)
            throw std::runtime_error(std::string(veto));
        auto const after = sheet_retry::inspect(grid);
        require(after.native >= .99 * .02 / 8 && after.mortar >= .99 * .02 / 8,
            "missed sheet samples");
        require(grid.totals() == original.totals() &&
            grid.maxMagneticDivergence() == original.maxMagneticDivergence() &&
            grid.maxNormalJump() == original.maxNormalJump(), "mixed retry changed invariants");
        if (abort)
            throw std::runtime_error("abort mixed retry");
        return 1.e-6;
    };
    bool caught = false;
    try {
        sheet_retry::advance(grid, report, failed, retry, false);
    } catch (std::runtime_error const &e) {
        caught = std::string_view(e.what()) == "abort mixed retry";
    }
    require(caught && calls == 3 && !report.retries && !report.changed, "mixed abort handling");
    identical(original, grid);

    abort = false;
    calls = 0;
    double const dt = sheet_retry::advance(grid, report, failed, retry, false);
    require(dt == 1.e-6 && calls == 3 && report.coarseRetries == 1 && report.coarseCells == 2 &&
        report.changed == 3 && report.retries == 1, "mixed retry accounting");
    for (size_t p = 0; p < grid.size(); ++p) {
        require(grid.potential(p) == original.potential(p), "changed potential");
        for (int f = 0; f < 9; ++f)
            for (size_t m = 0; m < grid.state(p)[f].size(); ++m)
                if (!m || f != 4)
                    for (int c = 0; c < grid.region(p).box.volume(); ++c)
                        require(grid.state(p)[f][m][c] == original.state(p)[f][m][c],
                            "changed protected sheet coefficient");
    }

    grid = original;
    grid.state(coarse)[4][square][0] = .06 * (1 + 1.e-3);
    caught = false;
    try {
        sheet_retry::inspect(grid);
    } catch (std::runtime_error const &e) {
        caught = std::string_view(e.what()) == "invalid coarse sheet trace";
    }
    require(caught, "accepted a negative subface pressure");
}

void verify(std::string const &name, bool sustain, bool hll, bool sub, unsigned cap, bool retry,
    bool sheetRetry = false, bool mixed = false, unsigned checkpoint = 0) {
    Profile const data(name);
    bool const rotor = data.kind == Shock::rotor;
    bool const sheet = data.kind == Shock::sheet;
    require(!sheetRetry || (sheet && sustain && !hll && !sub && !retry),
        "sheet retry requires synchronized current_sheet_3d HLLD without --retry-ct");
    require(!mixed || (sheet && sustain && !hll && !sub && !retry && !sheetRetry),
        "mixed retry requires synchronized current_sheet_3d HLLD alone");
    require(!checkpoint || (mixed && checkpoint <= cap), "invalid mixed checkpoint");
    double const gamma = rotor ? 1.4 : 5. / 3;
    for (size_t i = 1; i < d::sites(); ++i)
        hpx::async<configureVolumeMhd_action>(d::workerTargets()[i], gamma, hll).get();
    volume_test::configure(gamma, hll);
    Grid grid(8, 1, amr::LayoutMode::octree, 2);
    grid.initialize(data, [&](Point const &x) { return data.potential(x); }, data.background());
    auto const start = grid.totals();
    double const profileError = checkProfile(grid, data, gamma);
    require(data.refine(grid) && grid.coarseFineFaces(), "no initial coarse/fine boundary");

    std::optional<Grid> serial;
    if (d::sites() > 1)
        serial.emplace(grid);
    double time = 0, drift = 0, divergence = 0, jump = 0;
    double rho = std::numeric_limits<double>::max(), pressure = rho;
    unsigned step = 0, changes = 1;
    auto const method = sub ? amr::TimeStepping::subcycle : amr::TimeStepping::synchronized;
    volume_retry::Report actual, reference;
    auto const trigger = sheetRetry ? volume_retry::Trigger::sheetPressure :
                                      volume_retry::Trigger::weakAnchor;
    volume_retry::Report failed;
    double reprojection = 0;
    sheet_retry::Audit audit;
    std::exception_ptr rejection;
    auto const takeStep = [&](Grid &mesh, volume_retry::Report &report, double end) {
        int const fineSteps = mesh.lastFineSteps();
        size_t const updates = mesh.lastCellUpdates();
        failed = {};
        auto const stepOnce = [&] {
            try {
                return mesh.advance(time, end, method);
            } catch (...) {
                failed.record(mesh.lastTraffic());
                throw;
            }
        };
        try {
            double const dt = mixed ?
                sheet_retry::advance(mesh, report, failed, stepOnce, &mesh == &grid) :
                retry || sheetRetry ? volume_retry::advance(mesh, report, stepOnce, trigger) :
                                       stepOnce();
            require(dt > 0, "nonpositive step");
            return dt;
        } catch (std::runtime_error const &e) {
            if (!sheet || e.what() != volume_retry::veto)
                throw;
            rejection = std::current_exception();
        }
        // Check the serial rollback against the peer's unadvanced state,
        // then exercise the real distributed veto outside the handler.
        require(mesh.lastFineSteps() == fineSteps && mesh.lastCellUpdates() == updates,
            "changed accepted clock on rejection");
        if (serial)
            identical(*serial, grid, &mesh == &*serial ? &reprojection : nullptr);
        return 0.;
    };
    auto const check = [&] {
        if (serial)
            identical(*serial, grid);
        if (sheet && sustain) {
            auto const current = sheet_retry::inspect(grid);
            audit.native = std::min(audit.native, current.native);
            audit.mortar = std::min(audit.mortar, current.mortar);
            audit.nativeCount += current.nativeCount;
            audit.mortarCount += current.mortarCount;
        }
        auto const totals = grid.totals();
        for (size_t f = 0; f < totals.size(); ++f) {
            require(std::abs(totals[f] - start[f]) < 2.e-12, "nonconservative step or remap");
            drift = std::max(drift, std::abs(totals[f] - start[f]));
        }
        for (size_t p = 0; p < grid.size(); ++p) {
            auto const &fields = grid.state(p);
            for (int c = 0; c < grid.region(p).box.volume(); ++c) {
                mhd::volume::State u;
                for (int f = 0; f < 9; ++f)
                    u[f] = fields[f][0][c];
                double const gas = u.getPressure();
                require(u[3] > 0 && std::isfinite(u[3]) && gas > 0 && std::isfinite(gas),
                    "inadmissible mean");
                rho = std::min(rho, u[3]);
                pressure = std::min(pressure, gas);
            }
        }
        double const div = grid.maxMagneticDivergence(), normal = grid.maxNormalJump();
        require(div < 2.e-12 && normal < 2.e-12, "CT constraints");
        divergence = std::max(divergence, div);
        jump = std::max(jump, normal);
    };
    auto const summary = [&](char const *label) {
        if (sheet && sustain)
            std::printf("Sheet coarse_retries=%zu coarse_cells=%zu p_native=%.10g p_trace=%.10g "
                        "native_nodes=%zu trace_nodes=%zu\n",
                actual.coarseRetries, actual.coarseCells, audit.native, audit.mortar,
                audit.nativeCount, audit.mortarCount);
        if (retry || sheetRetry || mixed)
            std::printf("CT retry count=%zu cells=%zu minimum_before=%.8g minimum_after=%.8g "
                        "veto_bytes=%zu veto_buffers=%zu peak_edit_bytes=%zu\n",
                actual.retries, actual.changed, actual.minBefore, actual.minAfter,
                actual.vetoBytes, actual.vetoBuffers, actual.peakEditBytes);
        std::printf("%s %s sites=%zu t=%.10g steps=%u changes=%u cells=%zu cf=%zu "
                    "profile=%.4g drift=%.4g div=%.4g jump=%.4g rho=%.6g p=%.6g bytes=%zu "
                    "buffers=%zu remote=%zu faces=%zu mixed=%zu\n", label, name.c_str(), d::sites(), time,
            step, changes, grid.cells(), grid.coarseFineFaces(), profileError, drift, divergence,
            jump, rho, pressure, actual.bytes, actual.buffers, actual.remote, actual.faces, actual.mixed);
    };
    check();
    double const end = sustain ? data.endTime() : 1.e-5;
    try {
        while (time < end && (!checkpoint || step < checkpoint)) {
            require(step < cap, "diagnostic step budget reached before endpoint");
            double referenceDt = 0;
            if (serial) {
                globalOptions.amr.distributed = false;
                referenceDt = takeStep(*serial, reference, end);
            }
            globalOptions.amr.distributed = serial.has_value();
            size_t const previous = actual.retries;
            double const dt = takeStep(grid, actual, end);
            if (actual.retries != previous)
                std::fprintf(stderr, "Recovered %s after %u steps at t=%.12g, corrected=%zu cf=%zu\n",
                    name.c_str(), step, time, actual.changed, grid.coarseFineFaces());
            if (serial)
                require(actual.retries == reference.retries && actual.changed == reference.changed &&
                    actual.coarseRetries == reference.coarseRetries &&
                    actual.coarseCells == reference.coarseCells && dt == referenceDt &&
                    serial->lastCellUpdates() == grid.lastCellUpdates() &&
                    serial->lastFineSteps() == grid.lastFineSteps(), "owner clock");
            if (!dt) {
                check();
                if (serial)
                    require(failed.bytes && failed.buffers && failed.remote && failed.faces,
                        "missing owner veto traffic");
                else
                    require(!failed.bytes && !failed.buffers, "single-site veto traffic");
                if (sheetRetry || mixed)
                    sheet_retry::inspect(grid, nullptr, true);
                summary("ACCEPTED");
                if (serial)
                    std::printf("Serial rollback max_reprojection=%.10g\n", reprojection);
                std::printf("Terminal veto bytes=%zu buffers=%zu remote=%zu faces=%zu mixed=%zu\n",
                    failed.bytes, failed.buffers, failed.remote, failed.faces, failed.mixed);
                std::rethrow_exception(rejection);
            }
            require(dt <= end - time && time + dt > time, "invalid step");
            time = dt == end - time ? end : time + dt;
            ++step;
            auto const t = grid.lastTraffic();
            if (serial)
                require(t.bytes && t.buffers && t.cells && t.faces, "missing owner work");
            else
                require(!t.bytes && !t.buffers, "single-site traffic");
            actual.record(t);
            check();
            if (step % 4 == 0) {
                bool const changed = data.refine(grid);
                if (serial)
                    require(data.refine(*serial) == changed, "different adaptation decision");
                if (changed) {
                    ++changes;
                    check();
                }
            }
            if (step % 32 == 0)
                std::fprintf(stderr, "%s step=%u t=%.10g dt=%.6g changes=%u\n",
                    name.c_str(), step, time, dt, changes);
        }
    } catch (std::exception const &) {
        std::fprintf(stderr, "%s stopped after %u steps at t=%.10g\n", name.c_str(), step, time);
        throw;
    }
    if (checkpoint) {
        require(step == checkpoint && grid.coarseFineFaces(), "missed mixed checkpoint");
        if (serial)
            require(actual.mixed, "no mixed edge at checkpoint");
        summary("CHECKPOINT");
        return;
    }
    require(time == end, "wrong endpoint");
    if (!sustain || rotor)
        require(!actual.retries, "unexpected recovery on a control");
    if ((rotor || data.kind == Shock::ot) && serial)
        require(actual.mixed, "no cross-owner mixed edge");
    if (sustain && rotor && hll && !sub)
        require(changes > 1 && grid.coarseFineFaces(), "no moving refinement");
    summary("PASS");
}

}    // namespace

int main(int argc, char **argv) {
    namespace po = hpx::program_options;
    hpx::init_params params;
    params.cfg = {"hpx.stacks.small_size=2097152"};
    po::options_description opts("Volume MHD diagnostics");
    opts.add_options()
        ("sites", po::value<unsigned>()->default_value(1), "Expected HPX localities")
        ("sustain", po::value<std::string>(), "Run one profile to its published endpoint")
        ("solver", po::value<std::string>()->default_value("hlld"), "hll or hlld")
        ("retry-ct", "Try a conservative energy correction after a terminal veto")
        ("sheet-retry", "Select by nodal pressure on the synchronized HLLD current sheet")
        ("mixed-retry", "Also constrain coarse volume and fine-facing nodes after sheet veto")
        ("sheet-checkpoint", po::value<unsigned>(), "Stop after N accepted mixed steps with original CFL")
        ("subcycle", "Use subcycling in the diagnostic")
        ("steps", po::value<unsigned>()->default_value(1024), "Diagnostic step budget");
    params.desc_cmdline = opts;
    return hpx::init([](po::variables_map &vm) {
        int status = 0;
        try {
            require(d::sites() == vm["sites"].as<unsigned>(), "wrong HPX locality count");
            if (vm.count("sustain")) {
                if (vm.count("sheet-checkpoint"))
                    require(vm["sheet-checkpoint"].as<unsigned>() > 0, "zero sheet checkpoint");
                auto const solver = vm["solver"].as<std::string>();
                require(solver == "hlld" || solver == "hll", "unknown solver");
                verify(vm["sustain"].as<std::string>(), true, solver == "hll", vm.count("subcycle"),
                    vm["steps"].as<unsigned>(), vm.count("retry-ct"), vm.count("sheet-retry"),
                    vm.count("mixed-retry"), vm.count("sheet-checkpoint") ?
                        vm["sheet-checkpoint"].as<unsigned>() : 0);
            } else {
                require(!vm.count("sheet-retry"), "sheet retry requires --sustain=current_sheet_3d");
                require(!vm.count("mixed-retry") && !vm.count("sheet-checkpoint"),
                    "mixed retry requires --sustain=current_sheet_3d");
                retryControls();
                sheetControls();
                mixedControls();
                for (auto name : {"brio_wu_3d", "ryu_jones_2a_3d"}) {
                    bool refused = false;
                    try {
                        Profile{name};
                    } catch (std::invalid_argument const &) {
                        refused = true;
                    }
                    require(refused, "tube accepted");
                }
                for (std::string const name : {"mhd_rotor_3d", "mhd_blast_3d", "mhd_blast_axis_3d",
                         "current_sheet_3d", "orszag_tang_3d"})
                    verify(name, false, name == "mhd_rotor_3d", false, 1, true);
            }
        } catch (std::exception const &error) {
            std::fprintf(stderr, "Volume MHD failed %s\n", error.what());
            status = 1;
        }
        hpx::finalize();
        return status;
    }, argc, argv, params);
}
