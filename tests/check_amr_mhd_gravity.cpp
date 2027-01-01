// One or two HPX localities. Only the test holds an uninterrupted serial oracle.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string_view>
#include <utility>
#include <valarray>
#include <vector>

#include <hpx/hpx_init.hpp>

#include "amr_mhd_gravity.hpp"
#include "amr_ownership.hpp"
#include "amr_partition.hpp"
#include "amr_workers.hpp"

namespace {

using Gravity = amr::MagneticGravity;
using Grid = Gravity::Mesh;
using Vector = std::array<double, 3>;
using amr::TimeStepping;
namespace d = amr::distributed;
constexpr double k = 2 * std::numbers::pi;
constexpr double tolerance = 3.e-12;

void require(bool condition, char const *reason) {
    if (!condition)
        throw std::runtime_error(reason);
}

// Perpendicular compressive mode with delta B_y/B0 = delta rho/rho0.
// Linear ideal MHD gives omega^2 = (c_s^2 + v_A^2) k^2 - 4 pi G rho0.
void initialize(Grid &mesh, double b, double amplitude, double velocity = 0) {
    mesh.initialize([=](Vector const &x) {
        double const perturbation = amplitude * std::cos(k * x[0]);
        return Grid::State::fromPrimitive(1 + perturbation,
            {velocity * std::sin(k * x[0]), 0, 0},
            1. / Grid::State::adiabaticIndex() + perturbation,
            {0, b * (1 + perturbation), 0});
    }, [=](Vector const &x) -> Vector {
        // A^{01}, A^{02}, A^{12} store Az, -Ay, Ax respectively.
        return {-b * amplitude * std::sin(k * x[0]) / k, 0, 0};
    }, {0, b, 0});
}

auto conserved(Grid const &mesh, Gravity const &gravity) {
    auto totals = mesh.totals();
    totals[4] += gravity.potentialEnergy();
    return totals;
}

double check(Grid const &mesh, Gravity const &gravity, std::array<double, 8> const &initial) {
    auto const result = conserved(mesh, gravity);
    double error = 0;
    for (size_t i = 0; i < initial.size(); ++i) {
        double const delta = std::abs(result[i] - initial[i]);
        require(delta < tolerance, i == 4 ? "binding energy" : "conservation");
        error = std::max(error, delta);
    }
    if (mesh.useCT()) {
        require(mesh.maxMagneticDivergence() < tolerance, "divergence");
        require(mesh.maxNormalJump() < tolerance, "normal jump");
    }
    return error;
}

double response(double b, int n) {
    constexpr double amplitude = 1.e-4, dt = 1.e-5;
    Grid mesh(n, 0);
    initialize(mesh, b, amplitude);
    for (size_t p = 0; p < mesh.size(); ++p) {
        auto const &u = mesh.state(p);
        require(std::abs(u[6][0] - b * u[3][0]).max() < 1.e-10, "Jeans magnetic mode");
    }
    Gravity gravity(mesh, 1., 1.);
    auto const initial = conserved(mesh, gravity);
    require(gravity.potentialEnergy() < 0., "Jeans binding");
    require(gravity.advance(0., dt) == dt, "Jeans clock");
    check(mesh, gravity, initial);
    double sine = 0., magnetic = 0.;
    for (size_t p = 0; p < mesh.size(); ++p) {
        auto const &box = mesh.region(p).box;
        auto const &u = mesh.state(p);
        forEach(box, [&](auto const &x) {
            auto const i = box.flatten(x);
            sine += u[0][0][i] * std::sin(k * (x[0] + 0.5) / mesh.baseWidth());
            for (int field = 5; field < 8; ++field)
                magnetic = std::max(magnetic, std::abs(u[field][0][i]));
        });
    }
    double const measured = 2 * sine / (mesh.cells() * amplitude * dt);
    double const expected = k * (1 + b * b) - 2.;
    std::printf("Jeans n=%d B=%g response=%g expected=%g\n", n, b, measured, expected);
    // Cell averaging, the centered gravity stencil and the DG face traces
    // on eight cells per wavelength give a finite spatial truncation error.
    require(std::abs(measured - expected) < 0.08 * expected, "Jeans acceleration");
    if (!b)
        require(magnetic == 0., "zero-field limit");
    return std::abs(measured - expected);
}

void thermalReserve() {
    Grid mesh(4, 0);
    initialize(mesh, 8., 0.);
    double const budget = amr::gravity_work::reserve(mesh.state(0), 0);
    double const gamma = Grid::State::adiabaticIndex();
    require(std::abs(budget - 1. / (gamma * (gamma - 1))) < tolerance, "magnetic heat debit");
}

Grid::Layout refineCenter() {
    Grid::Layout layout;
    amr::Region<3> inner({1, 1, 1}, {3, 3, 3});
    for (auto const &box : amr::subtract(amr::Region<3>(4), inner))
        layout.push_back({0, box});
    layout.push_back({1, amr::refine(inner)});
    return layout;
}

void restore(Grid const &mesh, Grid &next, Grid::Layout const &layout) {
    std::vector<Grid::Fields> fields;
    Grid::Potentials potentials;
    for (size_t p = 0; p < mesh.size(); ++p) {
        fields.push_back(mesh.state(p));
        if (mesh.useCT())
            potentials.push_back(mesh.potential(p));
    }
    next.restore(layout, fields, true, mesh.background(), std::move(potentials));
}

void compare(Grid const &x, Grid const &y) {
    require(x.size() == y.size(), "patch count");
    for (size_t p = 0; p < x.size(); ++p) {
        auto const &a = x.state(p);
        auto const &b = y.state(p);
        for (size_t f = 0; f < a.size(); ++f)
            for (size_t m = 0; m < a[f].size(); ++m)
                for (size_t i = 0; i < a[f][m].size(); ++i)
                    require(std::abs(a[f][m][i] - b[f][m][i]) < tolerance, "restored mode");
        if (x.useCT())
            for (size_t i = 0; i < x.potential(p).size(); ++i)
                for (size_t j = 0; j < x.potential(p)[i].size(); ++j)
                    require(std::abs(x.potential(p)[i][j] - y.potential(p)[i][j]) < tolerance,
                        "restored potential");
    }
}

// Reject a remote electric reply after an intermediate substep. Both
// the initial gravity impulse and face integrals must roll back together.
void retry() {
    if (!Grid::State::useCT() || d::sites() == 1)
        return;
    constexpr double dt = 1.e-4;
    auto const mode = TimeStepping::subcycle;
    Grid a(4, 1);
    initialize(a, 0.5, 0.04, 0.02);
    a.regrid(refineCenter());
    Grid b = a;
    Gravity control(a, 1., 1.);
    Gravity trial(b, 1., 1.);
    auto const initial = conserved(b, trial);
    globalOptions.amr.distributed = false;
    require(control.advance(0., dt, mode) == dt, "retry control");
    globalOptions.amr.distributed = true;
    Grid::CTChecks checks;
    std::vector<size_t> cut(b.size(), d::sites() - 1);
    checks.owners = cut;
    int rejected = 0;
    checks.exchange = [&](auto jobs, auto &traffic) {
        if (!rejected && checks.intermediate.count) {
            require(!jobs.back().data.empty(), "empty edge batch");
            jobs.back().data.front() = std::numeric_limits<double>::quiet_NaN();
        }
        auto reply = d::electricBatches(std::move(jobs), traffic);
        rejected += reply.back().empty();
        return reply;
    };
    require(trial.advance(0., 2 * dt, mode, &checks) == dt && rejected == 1,
        "gravity retry count");
    check(b, trial, initial);
    compare(a, b);
}

void hierarchy(TimeStepping mode) {
    constexpr double length = 1.25, g = 0.4, dt = 2.e-4;
    Grid mesh(4, 1);
    initialize(mesh, 0.5, 0.04, 0.02);
    Gravity gravity(mesh, length, g);
    auto const initial = conserved(mesh, gravity);
    auto const layout = refineCenter();
    require(gravity.regrid(layout) && mesh.coarseFineFaces(), "refinement");
    require(!gravity.regrid(layout), "unchanged layout");
    check(mesh, gravity, initial);
    bool const audit = mode == TimeStepping::subcycle && mesh.useCT();
    Grid::CTChecks first, next;
    auto const magnetic = mesh.state(layout.size() - 1)[6][0];
    globalOptions.amr.distributed = true;
    require(gravity.advance(0., dt, mode, audit ? &first : nullptr) == dt, "initial step");
    double drift = check(mesh, gravity, initial);
    require(std::abs(magnetic - mesh.state(layout.size() - 1)[6][0]).max() > 1.e-9, "induction");
    Grid restarted(4, 1);
    restore(mesh, restarted, layout);
    Gravity resumed(restarted, length, g);
    require(std::abs(gravity.potentialEnergy() - resumed.potentialEnergy()) < tolerance,
        "restore field");
    globalOptions.amr.distributed = false;
    require(gravity.advance(dt, 2 * dt, mode) == dt, "serial step");
    globalOptions.amr.distributed = true;
    std::vector<size_t> owners;
    if (audit && d::sites() > 1) {
        owners = d::partition<3>(layout, 1, d::sites(), getOptions().hydro.integrator != "ader");
        for (auto &site : owners)
            site = d::sites() - 1 - site;
        next.owners = owners;
    }
    require(resumed.advance(dt, 2 * dt, mode, audit ? &next : nullptr) == dt, "restart step");
    require(d::sites() == 1 || restarted.lastTraffic().cells > 0, "missing remote patch work");
    compare(mesh, restarted);
    drift = std::max(drift, check(restarted, resumed, initial));
    double div = 0., jump = 0.;
    if (audit) {
        for (auto const *checks : {&first, &next})
            for (auto const *v : {&checks->stages, &checks->intermediate, &checks->closing}) {
                require(v->count && v->divergence < tolerance && v->jump < tolerance &&
                    v->coarseFineJump < tolerance, "subcycle CT");
                div = std::max(div, v->divergence);
                jump = std::max(jump, v->coarseFineJump);
            }
    }
    require(resumed.regrid({{0, amr::Region<3>(4)}}), "coarsening");
    drift = std::max(drift, check(restarted, resumed, initial));
    std::printf("PASS sites=%zu subcycle=%d drift=%.3g div=%.3g cf=%.3g\n",
        d::sites(), int(mode == TimeStepping::subcycle), drift, div, jump);
}

}    // namespace

int main(int argc, char **argv) {
    for (int i = 1; i < argc; ++i) {
        std::string_view const arg(argv[i]);
        if (arg == "Weno") globalOptions.hydro.reconstruction = "weno";
        if (arg == "Ader") globalOptions.hydro.integrator = "ader";
        if (arg == "Glm") globalOptions.hydro.mhdCleaning = MhdCleaning::glm;
    }
    hpx::init_params params;
    params.cfg = {"hpx.stacks.small_size=2097152"};
    return hpx::init([](int, char **) {
        int result = 0;
        try {
            thermalReserve();
            if (!getOptions().hydro.weno() && Grid::State::useCT()) {
                response(0., 8);
                double const coarse = response(0.5, 8);
                require(response(0.5, 16) < 0.4 * coarse, "Jeans refinement");
            }
            hierarchy(TimeStepping::synchronized);
            hierarchy(TimeStepping::subcycle);
            retry();
        } catch (std::exception const &error) {
            std::fprintf(stderr, "MHD gravity: %s\n", error.what());
            result = 1;
        }
        hpx::finalize();
        return result;
    }, argc, argv, params);
}
