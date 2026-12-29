// Independent Cartesian and variable-width line controls for the moving
// gas cases. Only the test constructs the full mesh on each owner.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstring>
#include <set>
#include <stdexcept>
#include <type_traits>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>

#include "amr_volume_m1_run.hpp"

namespace hydro_test {
namespace v = problems::volume;
namespace m = v::adaptive_m1;
namespace dist = amr::distributed;
using v::Index;
using v::Gas;
using m::OwnerGrid;
using m::Job;
using m::Flow;

template <class U>
struct Cell {
    U rad{};
    Gas gas{};
};

template <class U>
Cell<U> initial(v::Setup const& setup, int i) {
    auto const s = setup.initial(i, 0, 0);
    Cell<U> a;
    std::copy_n(s.radiation.begin(), a.rad.size(), a.rad.begin());
    a.gas = v::fluid(s);
    return a;
}

// Call the physical solvers directly to check field ordering, opacity,
// reduced speed, entropy and recoil independently of the owner's adapter.
template <class U>
void interact(Cell<U>& a, v::Setup const& p, double dt, double ratio) {
    auto& u = a.rad;
    auto& g = a.gas;
    std::array<double, 4> material{g[0], g[1], g[2], g[4]};
    auto const opacity = p.opacity(g[3]);
    if constexpr (std::is_same_v<U, v::M1>) {
        std::array<double, 4> r{u[1], u[2], u[3], u[0]};
        solveImplicitRadiation(r, material, g[3], p.mu, opacity, p.gamma, dt, &g[5], ratio);
        u = {r[3], r[0], r[1], r[2]};
    } else if constexpr (std::is_same_v<U, v::M2>) {
        radiation::solveImplicitM2(u, material, g[3], p.mu, opacity, p.gamma, dt, &g[5], ratio, true);
    } else {
        radiation::solveImplicitM3(u, material, g[3], p.mu, opacity, p.gamma, dt, &g[5], ratio, true);
    }
    for (int d = 0; d < 3; ++d) g[d] = material[d];
    g[4] = material[3];
}

struct Errors {
    double radiation = 0, gas = 0;

    template <class U>
    void add(U const& a, Gas const& g, Cell<U> const& expected) {
        for (std::size_t f = 0; f < a.size(); ++f)
            radiation = std::max(radiation, std::abs(a[f] - expected.rad[f]) / expected.rad[0]);
        for (std::size_t f = 0; f < g.size(); ++f)
            gas = std::max(gas, std::abs(g[f] - expected.gas[f]) /
                expected.gas[f < 4 ? 3 : f]);
    }
};

// Complete flux at a physical face, oriented in the positive x
// direction. For reflection only components odd in x survive.
template <class U>
Cell<U> boundary(v::Setup const& p, int sign, Cell<U> const& a) {
    auto const f = v::fluxes(a.rad, true)[0];
    Cell<U> result;
    bool const reflect = p.boundary(0, sign) == v::Boundary::reflect;
    auto ghost = reflect ? a : initial<U>(p, sign > 0 ? p.width : -1);
    if (reflect) {
        ghost.gas[0] = -a.gas[0];
        for (std::size_t k : {1, 5, 6, 9, 12, 13})
            if (k < f.size()) result.rad[k] = f[k] + sign * a.rad[k];
    } else {
        auto const outside = v::fluxes(ghost.rad, true)[0];
        for (std::size_t k = 0; k < f.size(); ++k)
            result.rad[k] = .5 * (f[k] + outside[k] + sign * (a.rad[k] - ghost.rad[k]));
    }
    result.gas = sign < 0 ? solveRiemannProblem(ghost.gas, a.gas, 0) :
                            solveRiemannProblem(a.gas, ghost.gas, 0);
    return result;
}

double duration(Flow flow) {
    return flow == Flow::tube ? 1.2e-10 : .06;
}

template <class U>
bool uniform(bool pulse, bool perturb, Flow flow = Flow::periodic) {
    int const n = perturb ? 4 : 8;
    double const r = perturb ? 12. : 1.;
    globalOptions.radiation.clightRsla = r;
    Job job{n, 2, false, true, 2., r, pulse ? 1.5e-9 : perturb ? .001 : .06};
    job.pulse = pulse;
    job.flow = flow;
    job.acoustic = !pulse && !job.physicalGas();
    if (job.physicalGas()) job.end = duration(flow);
    OwnerGrid<U> run(job);
    v::Setup const p(job.name(), m::momentOrder<U>, n);
    v::Box const box({n, n, n}, {p.length, p.length, p.length});
    std::vector<U> rad(box.size()), next(box.size());
    std::vector<Cell<U>> cells(box.size());
    std::vector<double> chi(box.size());
    auto const index = [&](Index const& x) { return x[0] + n * (x[1] + n * x[2]); };
    for (int i = 0; i < box.size(); ++i) {
        auto const x = box.index(i);
        auto& a = cells[i];
        a = initial<U>(p, x[0]);
        if (perturb) {
            double const q = std::sin(x[0] + 2. * x[1] + 3. * x[2]);
            a.gas[1] = 1.e-5 * q * a.gas[3];
            a.gas[2] = 3.e-6 * (x[2] - 1) * a.gas[3];
            a.gas[4] += .5 * (a.gas[1] * a.gas[1] + a.gas[2] * a.gas[2]) / a.gas[3];
            // Tube perturbation starts in gas only, testing the full
            // packet decision independently of the radiation moments.
            if (flow != Flow::tube) a.rad[2] = 1.e-6 * q * a.rad[0];
        }
        rad[i] = a.rad;
    }
    if (perturb)
        run.initialize([&](int, Index const& x) { return cells[index(x)].rad; },
            [&](int, Index const& x) { return cells[index(x)].gas; });
    bool ok = true;
    Errors error;
    bool corrected = false;
    for (double time = 0;;) {
        run.visit([&](int patch, int level, Index const& x, U const& a) {
            ok &= !level;
            error.add(a, run.material(patch, x), cells[index(x)]);
        });
        double const end = job.end * p.timeUnit;
        if (time == end) break;
        double speed = 1 / r;
        std::vector<Gas> transported(box.size());
        for (int i = 0; i < box.size(); ++i) {
            auto const& g = cells[i].gas;
            transported[i] = g;
            chi[i] = p.opacity(g[3]).chi;
            for (int d = 0; d < 3; ++d)
                speed = std::max(speed, std::abs(g[d]) / g[3] + std::sqrt(p.gamma * g.getPressure() / g[3]));
        }
        ok &= std::abs(run.maxStep() * speed / box.step() - 1) < 1.e-13;
        double const dt = std::min(end - time, box.step() / speed);
        for (int i = 0; i < box.size(); ++i) {
            auto const x = box.index(i);
            for (int d = 0; d < (perturb ? 3 : 1); ++d) {
                if (job.physicalGas() && !d && (x[0] == 0 || x[0] == n - 1)) {
                    int const sign = x[0] ? 1 : -1;
                    auto const wall = boundary(p, sign, cells[i]);
                    for (int k = 0; k < Gas::kFields; ++k)
                        transported[i][k] -= sign * dt / box.h[0] * wall.gas[k];
                    if (sign > 0) continue;
                }
                int const j = i + (x[d] + 1 == n ? 1 - n : 1) * box.stride[d];
                // A thick face only takes the correction if the donor
                // half state is realizable for this angular order.
                double const tau = box.h[d] * std::min(chi[i], chi[j]);
                double const jump = rad[i][0] - rad[j][0];
                if (!corrected && tau > 1 && jump != 0) {
                    auto donor = jump > 0 ? rad[i] : rad[j];
                    auto const flux = v::fluxes(donor, true)[d];
                    v::add(donor, jump > 0 ? 1. : -1., flux);
                    v::isotropic(donor, -std::abs(jump) * (1 - 1 / (tau * tau)));
                    corrected = v::admissible(donor, true);
                }
                auto const f = solveRiemannProblem(cells[i].gas, cells[j].gas, d);
                for (int k = 0; k < Gas::kFields; ++k) {
                    transported[i][k] -= dt / box.h[d] * f[k];
                    transported[j][k] += dt / box.h[d] * f[k];
                }
            }
        }
        v::transport(box, rad, next, chi, {!job.physicalGas(), true, true}, dt, job.ratio, true,
            [&](int i, Index, int d, int sign, U const&, U const&) {
                if (!job.physicalGas() || d != 0) throw std::logic_error("Unexpected boundary");
                auto f = boundary(p, sign, cells[i]).rad;
                for (auto& value : f) value *= sign;
                return f;
            });
        for (int i = 0; i < box.size(); ++i) {
            auto& a = cells[i];
            a.gas = transported[i];
            a.rad = next[i];
            interact(a, p, dt, job.ratio);
            rad[i] = a.rad;
        }
        if (!run.step(dt)) throw std::runtime_error("Moving uniform update failed");
        time += dt;
    }
    auto const result = dist::maximum({double(!ok), error.radiation, error.gas, double(run.traffic().corrected)});
    ok = !result[0] && result[1] < 5.e-13 && result[2] < 5.e-13 && (result[3] > 0) == corrected;
    if (!job.physicalGas()) ok &= corrected == pulse;
    if (!dist::rank())
        std::printf("uniform M%d flow=%d pulse=%d perturb=%d rad=%.5g gas=%.5g thick=%.0f ok=%d\n",
            m::momentOrder<U>, int(flow), pulse, perturb, result[1], result[2], result[3], ok);
    return ok;
}

// One cell per x interval with its own physical width. Accumulate the
// complete GLF flux once at each face, including the isotropic donor
// correction. Use neither the patch graph nor its oriented increments.
template <class U>
struct Line {
    v::Setup base, fine;
    std::vector<int> map;
    std::vector<double> width;
    std::vector<Cell<U>> cells;
    int corrected = 0;
    m::HydroTransfers inward{};
    long double impulse = 0;

    explicit Line(OwnerGrid<U> const& grid)
      : base(grid.job().name(), m::momentOrder<U>, grid.job().width)
      , fine(grid.job().name(), m::momentOrder<U>, 2 * grid.job().width)
      , map(fine.width) {
        std::vector<bool> refined(base.width);
        for (auto const& [level, box] : grid.mesh())
            if (level)
                for (int i = box.lowerBound(0); i < box.upperBound(0); ++i) refined[i / 2] = true;
        for (int i = 0; i < fine.width;) {
            int const stride = refined[i / 2] ? 1 : 2;
            map[i] = map[i + stride - 1] = int(cells.size());
            cells.push_back(initial<U>(stride == 1 ? fine : base, i / stride));
            width.push_back(fine.length * stride / fine.width);
            i += stride;
        }
    }

    void step(double dt, double ratio) {
        int const n = int(cells.size());
        bool const walls = base.boundary(0, 1) != v::Boundary::periodic;
        std::vector<U> physical(n), flux(n + 1);
        std::vector<Gas> hllc(n + 1);
        for (int i = 0; i < n; ++i) physical[i] = v::fluxes(cells[i].rad, true)[0];
        for (int i = 0; i < n - int(walls); ++i) {
            int const j = (i + 1) % n;
            auto const& a = cells[i].rad;
            auto const& b = cells[j].rad;
            auto& f = flux[i];
            for (std::size_t k = 0; k < f.size(); ++k)
                f[k] = .5 * (physical[i][k] + physical[j][k] + (a[k] - b[k]));
            hllc[i] = solveRiemannProblem(cells[i].gas, cells[j].gas, 0);
            double const depth = .5 * (width[i] + width[j]) *
                std::min(base.opacity(cells[i].gas[3]).chi, base.opacity(cells[j].gas[3]).chi);
            if (depth > 1 && a[0] != b[0]) {
                int const from = a[0] > b[0] ? i : j;
                int const sign = from == i ? 1 : -1;
                auto donor = cells[from].rad;
                double const loss = std::abs(a[0] - b[0]) * (1 - 1 / (depth * depth));
                v::add(donor, sign, physical[from]);
                v::isotropic(donor, -loss);
                if (v::admissible(donor, true)) {
                    v::isotropic(f, -.5 * sign * loss);
                    ++corrected;
                }
            }
        }
        // Keep the exterior faces distinct. Use the profile at the
        // resolution of each edge cell, even when only one is refined.
        if (walls) {
            for (int side : {0, 1}) {
                int const sign = side ? 1 : -1;
                int const i = side ? n - 1 : 0;
                auto const& profile = width[i] < base.length / base.width ? fine : base;
                auto const f = boundary(profile, sign, cells[i]);
                flux[n - side] = f.rad;
                hllc[n - side] = f.gas;
                inward[side][0] -= sign * dt * f.gas[4];
                inward[side][1] -= sign * dt * f.rad[0];
                inward[side][2] -= sign * dt * f.gas[3];
                impulse -= sign * dt * (f.gas[0] + f.rad[1]);
            }
        } else {
            flux[n] = flux[n - 1];
            hllc[n] = hllc[n - 1];
        }
        for (int i = 0; i < n; ++i) {
            auto& a = cells[i];
            int const prev = i ? i - 1 : n;
            for (std::size_t k = 0; k < a.rad.size(); ++k)
                a.rad[k] += dt / (width[i] * ratio) * (flux[prev][k] - flux[i][k]);
            for (int k = 0; k < Gas::kFields; ++k)
                a.gas[k] += dt / width[i] * (hllc[prev][k] - hllc[i][k]);
            interact(a, base, dt, ratio);
        }
    }
};

bool equal(auto const& a, auto const& b) {
    return std::memcmp(a.data(), b.data(), a.size() * sizeof(double)) == 0;
}

template <class U>
bool mixed(bool pulse, bool tree, Flow flow = Flow::periodic) {
    double const r = tree ? 1. : 2.;
    globalOptions.radiation.clightRsla = r;
    Job job{tree ? 12 : pulse ? 10 : 20, tree || pulse ? 2 : 4, false, tree, .98, r, (pulse ? (tree ? 1.e-9 : 5.e-9) : .026) * r};
    job.pulse = pulse;
    job.acoustic = !pulse && flow == Flow::periodic;
    job.flow = flow;
    if (job.physicalGas()) job.end = duration(flow) * r;
    bool const last = dist::rank() + 1 == dist::sites();
    bool ok = true;
    if (dist::sites() > 1) {
        auto inconsistent = job;
        if (last) {
            if (job.physicalGas()) inconsistent.flow = flow == Flow::supercritical ? Flow::subcritical : Flow::supercritical;
            else std::swap(inconsistent.pulse, inconsistent.acoustic);
        }
        try {
            OwnerGrid<U> bad(inconsistent);
            ok = false;
        } catch (std::invalid_argument const&) {}
    }
    OwnerGrid<U> run(job), serial(job, true);
    Line<U> control(run);
    auto const& mesh = run.mesh();
    amr::ExchangePlanD<3> plan(mesh, job.width,
        amr::validateLayout(mesh, job.width, 1, job.topology()), false);
    std::set<std::array<int, 3>> donors;
    std::set<int> peers;
    std::size_t cross = 0;
    for (auto const& e : plan.interfaces) {
        if (job.physicalGas() && e.axis == 0) {
            auto const& left = mesh[e.left.patch];
            ok &= left.box.upperBound(0) != (job.width << left.level);
            ok &= mesh[e.right.patch].box.lowerBound(0) != 0;
        }
        if (run.owns(e.left.patch) == run.owns(e.right.patch)) continue;
        auto const src = run.owns(e.left.patch) ? e.left : e.right;
        int const dest = int(run.owner(run.owns(e.left.patch) ? e.right.patch : e.left.patch));
        donors.insert({dest, src.patch, src.index});
        peers.insert(dest);
        cross += e.half >= 0;
    }
    auto const unchanged = [&] {
        bool match = serial.time() == run.time() && serial.steps() == run.steps() &&
            serial.maxStep() == run.maxStep();
        run.visit([&](int p, int, Index const& x, U const& a) {
            match &= equal(a, serial.sample(p, x));
            match &= equal(run.material(p, x), serial.material(p, x));
        });
        return match;
    };
    // Invalid entropy on just one owner must leave both arrays untouched.
    try {
        run.initialize([&](int, Index const&) { return control.cells.front().rad; },
            [&](int, Index const&) {
                auto g = control.cells.front().gas;
                if (run.owns(0)) g[5] = -1;    // The last locality can be idle.
                return g;
            });
        ok = false;
    } catch (std::invalid_argument const&) {}
    ok &= unchanged();
    ok &= !run.step(.5 * run.maxStep(), last);
    ok &= unchanged();

    if (job.physicalGas()) {
        ok &= run.transfers() == m::HydroTransfers{};
        ok &= run.planarTransfer();
    }
    Errors error;
    auto const original = control.cells;
    auto const totals = [&] {
        std::array<long double, 3> sums{};
        serial.visit([&](int p, int l, Index const& x, U const& u) {
            auto const& g = serial.material(p, x);
            long double const w = l ? .125L : 1.L;
            sums[0] += w * g[3];
            sums[1] += w * (g[4] + r * u[0]);
            sums[2] += w * (g[0] + r * u[1]);
        });
        return sums;
    };
    auto const start = totals();
    long double budget = 0;
    double density = 0;
    double const end = job.end * control.base.timeUnit;
    while (run.time() < end) {
        double const dt = std::min(end - run.time(), run.maxStep());
        control.step(dt, r);
        if (!run.step(dt) || !serial.step(dt)) throw std::runtime_error("Unexpected hydro veto");
        ok &= unchanged();
        serial.visit([&](int p, int level, Index const& x, U const& a) {
            auto const& g = serial.material(p, x);
            auto const j = control.map[x[0] << (1 - level)];
            error.add(a, g, control.cells[j]);
            ok &= g[3] > 0 && g[5] > 0 && g.energyResidual(1 / g[3]) > 0 && g[1] == 0 && g[2] == 0;
            ok &= a[0] > 0 && std::abs(a[1]) <= a[0] && a[2] == 0 && a[3] == 0;
            density = std::max(density, std::abs(g[3] / original[j].gas[3] - 1));
        });
        auto const now = totals();
        // Sums use one weight per base volume. Surface contributions
        // scale as n^2 faces divided by the base cell width.
        auto const& [lo, hi] = control.inward;
        std::array<long double, 3> const net{lo[2] + hi[2], lo[0] + hi[0] + lo[1] + hi[1], control.impulse};
        long double const scale = job.width * job.width * job.width / control.base.length;
        for (int k = 0; k < 3; ++k)
            budget = std::max(budget, std::abs(now[k] - start[k] - scale * net[k]) / start[k == 1 ? 1 : 0]);
    }
    ok &= budget < 5.e-14 && density > 1.e-12;
    if (job.physicalGas()) {
        ok &= control.corrected > 0 && run.planarTransfer();
        if (flow != Flow::tube) {
            ok &= control.inward[0][1] == 0 && control.inward[1][2] > 0;
            ok &= std::abs(control.inward[0][2]) < 1.e-12 * control.inward[1][2];
            ok &= std::abs(control.inward[0][0]) < 1.e-12 * std::abs(control.inward[1][0]);
        } else {
            ok &= control.inward[0][1] > 0 && control.inward[1][1] < 0;
        }
    } else ok &= (control.corrected > 0) == pulse;
    auto const& t = run.traffic();
    auto const attempts = run.steps() + 1;
    auto const fields = m::planarFields<U>.size() + 4;
    ok &= t.vetoes == 1 && t.mixed == cross && run.time() == end;
    ok &= t.bytes == attempts * fields * sizeof(double) * donors.size() && t.packets == attempts * peers.size();
    double wallError = 0;
    m::Summary summary;
    m::collect(run, true, summary, [&](auto const& rows, long long step, double time, bool final) {
        ok &= step == run.steps() && time == end && final;
        if (job.physicalGas()) {
            ok &= rows.transfers == serial.transfers();
            for (int side : {0, 1}) {
                auto const& edge = side ? original.back() : original.front();
                double const scale[] = {edge.gas[4], edge.rad[0], edge.gas[3]};
                for (int k = 0; k < 3; ++k)
                    wallError = std::max(wallError, std::abs(rows.transfers[side][k] -
                        control.inward[side][k]) / (end * scale[k]));
            }
            ok &= wallError < 5.e-13;
        }
        for (int i = 0; i < job.width; ++i) {
            auto const l = control.map[2 * i], h = control.map[2 * i + 1];
            ok &= rows.refined[i] == (l != h);
            Cell<U> avg;
            for (std::size_t k = 0; k < avg.rad.size(); ++k)
                avg.rad[k] = .5 * (control.cells[l].rad[k] + control.cells[h].rad[k]);
            for (int k = 0; k < 6; ++k)
                avg.gas[k] = .5 * (control.cells[l].gas[k] + control.cells[h].gas[k]);
            Gas measured = avg.gas;
            std::copy_n(rows.gas.base[i].begin(), 5, measured.begin());
            error.add(rows.base[i], measured, avg);
        }
    });
    ok &= error.radiation < 5.e-13 && error.gas < 5.e-13;
    auto const result = dist::maximum({double(!ok), double(cross), double(t.active), double(t.bytes)});
    ok = !result[0] && (dist::sites() == 1 || (result[1] && result[2] && result[3]));
    if (!dist::rank()) {
        std::printf("mixed M%d flow=%d pulse=%d tree=%d steps=%lld face=%.5g rad=%.5g gas=%.5g budget=%.5Lg density=%.5g "
            "mixed=%.0f active=%.0f max_bytes=%.0f ok=%d\n",
            m::momentOrder<U>, int(flow), pulse, tree, run.steps(), wallError, error.radiation, error.gas, budget, density,
            result[1], result[2], result[3], ok);
        std::fflush(stdout);
    }
    return ok;
}

bool verify(bool walls) {
    bool ok = true;
    auto const check = [&]<class U>() {
        if (walls) {
            for (auto flow : {Flow::tube, Flow::subcritical, Flow::supercritical}) {
                ok &= uniform<U>(false, false, flow);
                ok &= uniform<U>(false, true, flow);
                for (bool tree : {true, false}) ok &= mixed<U>(false, tree, flow);
            }
            globalOptions.radiation.clightRsla = 1.;
            return;
        }
        ok &= uniform<U>(false, true);
        for (bool pulse : {false, true}) {
            ok &= uniform<U>(pulse, false);
            for (bool tree : {true, false}) ok &= mixed<U>(pulse, tree);
        }
        globalOptions.radiation.clightRsla = 1.;
    };
    check.operator()<v::M1>();
    check.operator()<v::M2>();
    check.operator()<v::M3>();
    return ok;
}

}    // namespace hydro_test

HPX_PLAIN_ACTION(hydro_test::verify, checkHydroAction);

int main(int argc, char** argv) {
    hpx::init_params params;
    params.cfg = {"hpx.stacks.small_size=1048576"};
    hpx::program_options::options_description options("FV hydro and radiation");
    options.add_options()("sites", hpx::program_options::value<int>()->default_value(1),
        "Expected number of HPX localities");
    options.add_options()("walls", "Check the pressure tube and both radiative shocks");
    params.desc_cmdline = options;
    return hpx::init([](hpx::program_options::variables_map& vm) {
        auto const sites = amr::distributed::sites();
        bool const walls = vm.count("walls");
        bool ok = sites <= 3 && int(sites) == vm["sites"].as<int>();
        if (ok) {
            std::vector<hpx::future<bool>> results;
            for (auto const& peer : hpx::find_remote_localities())
                results.push_back(hpx::async<checkHydroAction>(peer, walls));
            ok = hydro_test::verify(walls);
            for (auto& result : results) ok &= result.get();
        }
        hpx::finalize();
        return ok ? 0 : 1;
    }, argc, argv, params);
}
