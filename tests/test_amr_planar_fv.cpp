// Uniform controls compare all five fields against the native planar FV1 solver.
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>

#include "amr_console.hpp"
#include "amr_planar_layout.hpp"
#include "amr_planar_report.hpp"

namespace {
namespace fv = amr::physical;
namespace ref = problems::literature_hydro;
namespace dist = amr::distributed;

void require(bool ok, char const* message) {
    if (dist::maximum({0, 0, 0, double(!ok)})[3]) throw std::runtime_error(message);
}

template <class State>
void uniform(std::string const& name, int width, double end) {
    fv::Domains const domains{ref::Domain(name, width), ref::Domain(name, width * 2)};
    auto const& d = domains[0];
    ref::Grid<State> native(d);
    fv::Mesh<State> mesh(width, amr::planar::layout(width, name), fv::topology<2>,
        name == "double_mach" ? 4 : 1);
    auto const visit = [&](auto const& fn) {
        for (int p = 0; p < int(mesh.layout.size()); ++p) {
            if (!mesh.part.owns(p)) continue;
            auto const& box = mesh.layout[p].box;
            forEach(box, [&](auto const& x) {
                fn(mesh.cells[p][box.flatten(x)], native.cells[d.index(x[0], x[1])], x);
            });
        }
    };
    visit([&](auto& u, auto const&, auto const& x) { u = fv::profile<State>(d, x); });
    fv::Stepper<State> step(mesh, domains);
    double time = 0;
    int cycles = 0;
    while (time < end) {
        double const left = end - time;
        double const expected = native.advance(time, left, 1);
        double const dt = step.advance(time, left);
        bool ok = expected == dt && native.retries == step.retries;
        visit([&](auto const& u, auto const& q, auto const&) {
            for (int f = 0; f < State::fieldCount(); ++f)
                ok &= std::bit_cast<std::uint64_t>(u[f]) == std::bit_cast<std::uint64_t>(q[f]);
        });
        require(ok, "native planar state or step mismatch");
        time = dt >= left ? end : time + dt;
        ++cycles;
    }
    if (!dist::rank()) std::printf("Uniform %s width=%d cycles=%d bitwise\n", name.c_str(), width, cycles);
}

// The existing full-square Noh path uses DG. Compare its continuous
// initial profile and all four prescribed face fluxes, including tau.
// Averaging endpoint fluxes is exact here because the inflow is affine in t.
void nativeNoh() {
    using State = ref::Monatomic;
    ref::Domain const d("noh", 16);
    bool ok = true;
    for (int i = 0; i < d.nx; ++i) {
        double const lo = d.dx * i, hi = d.dx * (i + 1);
        for (int j = 0; j < d.ny; ++j) {
            auto const native = ref::average(lo, hi, [&](double x) {
                return ref::average(j * d.dx, (j + 1) * d.dx, [&](double y) { return problems::noh({x, y}); });
            });
            auto const mean = fv::profile<State>(d, amr::PointD<2>{i, j});
            for (int f = 0; f < State::kFields; ++f) ok &= mean[f] == native[f];
        }
        for (int axis : {0, 1}) {
            for (int sign : {-1, 1}) {
                double const edge = sign > 0 ? 1. : 0.;
                auto const exact = ref::average(lo, hi, [&](double s) {
                    std::array<double, 2> const x{axis ? s : edge, axis ? edge : s};
                    return 0.5 * (problems::noh(x, .2).flux(axis) + problems::noh(x, .6).flux(axis));
                });
                auto const flux = fv::faceFlux(d, State{}, axis, sign, amr::PointD<2>{i, i}, .2, .4);
                for (int f = 0; f < State::kFields; ++f) ok &= std::abs(flux[f] - exact[f]) < 2.e-14;
            }
        }
    }
    require(ok, "native full-square initial profile or face flux mismatch");
}

// Every cell on one owner touches a compressive jump inside its
// two-cell block. That jump is invisible in the other owner's single
// strip of means. The intermediate pressure prevents additional flags
// where active and inactive blocks meet, even across a split face.
void remoteTransverseFlags() {
    using State = ref::Air;
    fv::Mesh<State> mesh(10, amr::planar::layout(10, "implosion"));
    amr::FieldShocks<2> shocks;
    bool ok = true, remote = false, mixed = false;
    for (std::size_t pass = 0; pass < 2 * dist::sites(); ++pass) {
        int const axis = int(pass % 2);
        auto const active = [&](int p) { return mesh.part.owner(p) == pass / 2; };
        for (int p = 0; p < int(mesh.layout.size()); ++p) {
            if (!mesh.part.owns(p)) continue;
            auto const &box = mesh.layout[p].box;
            forEach(box, [&](auto const &x) {
                bool const low = x[axis] == box.lowerBound(axis);
                double const v = active(p) && low ? .7 : 0.;
                double const pressure = active(p) ? (low ? 1. : 1.7) : 1.25;
                mesh.cells[p][box.flatten(x)] = ref::gas<State>(1, axis ? 0 : v, axis ? v : 0, pressure);
            });
        }
        mesh.exchange();
        shocks.detect(mesh, mesh.cells);
        for (auto const &[l, r, d, half] : mesh.plan.interfaces) {
            bool const expected = axis != d && (active(l.patch) || active(r.patch));
            ok &= shocks.face(l, r, d) == expected;
            remote |= expected && active(l.patch) != active(r.patch);
            mixed |= expected && half >= 0;
        }
    }
    auto const result = dist::maximum({double(!ok), double(remote), double(mixed), 0});
    require(!result[0] && (dist::sites() == 1 || result[1]) && result[2],
        "missing FV transverse flag across owner or refinement boundary");
}

void failure() {
    using State = ref::Air;
    constexpr int width = 12;
    std::string const name = "implosion";
    fv::Domains const domains{ref::Domain(name, width), ref::Domain(name, 2 * width)};
    fv::Mesh<State> mesh(width, amr::planar::layout(width, name));
    auto const target = dist::sites() - 1;
    auto const checkVote = [&] {
        bool rejected = false;
        try {
            fv::localPhase([&] {
                if (dist::rank() == target) throw std::runtime_error("single owner failure");
            });
        } catch (std::runtime_error const&) {
            rejected = true;
        }
        require(rejected, "phase failure missed");
    };
    checkVote();
    int last = -1;
    State const initial = ref::gas<State>(1, 0, 0, 1);
    for (int p = 0; p < int(mesh.layout.size()); ++p) {
        if (!mesh.part.owns(p)) continue;
        std::ranges::fill(mesh.cells[p], initial);
        last = p;
    }
    fv::Stepper<State> step(mesh, domains);
    // A bad tracer on the last owner is detected after the energy halo.
    // Only that owner sees it. All others must discard their wall impulse.
    require(last >= 0, "missing owner work");
    if (dist::rank() == target) mesh.cells[last].back().setTau(-1.);
    bool rejected = false;
    try {
        step.advance(0, 1.e-5);
    } catch (std::runtime_error const&) {
        rejected = true;
    }
    if (dist::rank() == target) mesh.cells[last].back().setTau(initial.getTau());
    bool ok = rejected && step.retries == 20 && !step.tauUses;
    for (auto const& b : step.boundaries) ok &= b.total == std::array<double, 4>{};
    for (int p = 0; p < int(mesh.layout.size()); ++p)
        if (mesh.part.owns(p))
            for (auto const& u : mesh.cells[p]) ok &= u == initial;
    require(ok, "partial state or budget published on rejection");
    checkVote();
    // An empty participant must still enter every generation after a failed
    // phase. Reuse the halo communicator for checkpoint rows and metadata.
    using Row = std::vector<double>;
    auto const row = [target](std::size_t owner) {
        return owner == target ? Row{double(owner), 3.5} : Row{};
    };
    auto rows = dist::gatherRows(row(dist::rank()));
    ok = rows.size() == (dist::rank() ? 0 : dist::sites());
    for (std::size_t i = 0; i < rows.size(); ++i) ok &= rows[i] == row(i);
    require(ok, "misordered console gather");
    std::reverse(rows.begin(), rows.end());
    auto const local = dist::scatterRows(std::move(rows));
    require(local == row(target - dist::rank()), "misdirected checkpoint row");
    using Words = std::vector<std::uint32_t>;
    Words const words{0, UINT32_MAX};
    require(dist::broadcastRows(dist::rank() ? Words{} : Words{0, UINT32_MAX}) == words, "checkpoint words");
    require(dist::broadcastRows(Row{}).empty(), "empty broadcast");
    require(step.advance(0, 1.e-5) == 1.e-5, "retry failed");
    for (auto const& b : step.boundaries) ok &= b.total[b.axis] > 0 && !b.total[2] && !b.total[3];
    require(ok, "retry lost boundary flux");
}

using Gas = ref::Monatomic;
constexpr int rtWidth = 12;
constexpr auto rtName = "rayleigh_taylor";

fv::Domains rtDomains() {
    return {ref::Domain(rtName, rtWidth), ref::Domain(rtName, 2 * rtWidth)};
}

template <class State>
void visitOwned(fv::Mesh<State>& mesh, auto const& visit) {
    for (int p = 0; p < int(mesh.layout.size()); ++p) {
        if (!mesh.part.owns(p)) continue;
        auto const& [level, box] = mesh.layout[p];
        forEach(box, [&](auto const& x) { visit(mesh.cells[p][box.flatten(x)], level, x); });
    }
}

// Native 2D RT uses DG. Put its cell means into the unmodified volume FV1
// control with four identical periodic z planes. The z flux difference is
// zero. Cap both timesteps identically, since their CFL sums differ.
void uniformRt() {
    auto const d = rtDomains();
    ref::Domain const cube("rayleigh_taylor_3d", rtWidth, 4);
    ref::Grid<ref::VolumeMonatomic> native(cube);
    for (int i = 0; i < rtWidth; ++i)
        for (int j = 0; j < rtWidth; ++j) {
            auto const mean = ref::average(i * cube.dx, (i + 1) * cube.dx, [&](double x) {
                return ref::average(j * cube.dx, (j + 1) * cube.dx, [&](double y) {
                    return problems::rayleighTaylor({x, y});
                });
            });
            for (int k = 0; k < cube.nz; ++k) {
                auto& u = native.cells[cube.index(i, j, k)];
                u[0] = mean[0];
                u[1] = mean[1];
                u[2] = 0;
                u.setDensity(mean.getDensity());
                u.setEnergy(mean.getEnergy());
                u.setTau(mean.getTau());
            }
        }
    fv::Mesh<Gas> mesh(rtWidth, amr::planar::layout(rtWidth, rtName), fv::rtTopology<2>);
    visitOwned(mesh, [&](Gas& u, int l, auto const& x) { u = fv::profile<Gas>(d[l], x); });
    fv::Stepper<Gas> step(mesh, d);
    constexpr double dt = 1. / 256;
    bool ok = true;
    double peak = 0;
    for (int cycle = 0; cycle < 5 * 256; ++cycle) {
        double const time = cycle * dt;
        ok &= native.advance(time, dt, 1) == dt;
        ok &= step.advance(time, dt) == dt;
        visitOwned(mesh, [&](Gas const& u, int, auto const& x) {
            for (int k = 0; k < cube.nz; ++k) {
                auto const& q = native.cells[cube.index(x[0], x[1], k)];
                ok &= q[2] == 0;
                for (int f = 0; f < Gas::kFields; ++f)
                    peak = std::max(peak, std::abs(u[f] - q[f + (f >= 2)]));
            }
        });
    }
    peak = dist::maximum({peak, 0, 0, 0})[0];
    if (!dist::rank()) std::printf("Uniform RT t=5 steps=1280 max_field_error=%.17g\n", peak);
    require(ok && peak < 1.e-12 && !step.retries && !native.retries, "planar RT native FV1 mismatch");
}

void quietRt(bool jumpOnTransition) {
    auto const d = rtDomains();
    auto layout = amr::planar::layout(rtWidth, rtName);
    if (jumpOnTransition) {
        // Refine just above the contact to put the density jump on a
        // hanging face instead of between two fine layers.
        std::vector<std::vector<amr::PointD<2>>> tags(1);
        for (int i = 0; i < rtWidth; i += 2) tags[0].push_back({i, rtWidth / 2});
        layout = amr::makeLayout<2>(rtWidth, std::move(tags), amr::LayoutMode::octree, 2, fv::rtTopology<2>);
    }
    fv::Mesh<Gas> mesh(rtWidth, std::move(layout), fv::rtTopology<2>);
    auto const exact = [&](int l, auto const& x) {
        double const y = d[l].y(x[1]), rho = y < .5 ? 1 : 2;
        return ref::gas<Gas>(rho, 0, 0, 2.5 - .5 * rho * (y - .5));
    };
    visitOwned(mesh, [&](Gas& u, int l, auto const& x) { u = exact(l, x); });
    fv::Stepper<Gas> step(mesh, d);
    double peak = 0;
    constexpr double end = 1.;
    int cycles = 0;
    for (double time = 0; time < end; ++cycles) {
        double const remaining = end - time;
        double const dt = step.advance(time, remaining);
        time = dt >= remaining ? end : time + dt;
        visitOwned(mesh, [&](Gas const& u, int l, auto const& x) {
            auto const q = exact(l, x);
            for (int f = 0; f < Gas::kFields; ++f) peak = std::max(peak, std::abs(u[f] - q[f]));
        });
    }
    peak = dist::maximum({peak, 0, 0, 0})[0];
    bool ok = peak < 2.e-13 && !step.retries;
    std::array<double, 7> totals{};
    for (auto const& [a, b, axis, half] : mesh.plan.interfaces) {
        if (!mesh.part.owns(a.patch)) continue;
        if (half >= 0) {
            ok &= axis == 1;
            ++totals[0];
            totals[1] += !mesh.part.owns(b.patch);
        }
        if (!mesh.layout[b.patch].box.lowerBound(axis)) {
            ok &= axis == 0;
            ++totals[2];
        }
    }
    for (auto const& b : step.boundaries) {
        ok &= b.axis == 1 && !b.total[0] && !b.total[2] && !b.total[3];
        totals[b.sign < 0 ? 3 : 4] += b.total[1];
    }
    for (auto const& s : step.sources) {
        totals[5] += s.impulse;
        totals[6] += s.work;
    }
    std::vector<std::vector<double>> send(dist::sites());
    send[0].assign(totals.begin(), totals.end());
    totals = {};
    for (auto const& row : dist::exchange(std::move(send)))
        for (std::size_t i = 0; i < row.size(); ++i) totals[i] += row[i];
    if (!dist::rank()) {
        ok &= totals[0] == 4 * rtWidth && totals[2] == rtWidth + (jumpOnTransition ? 2 : 4);
        if (!jumpOnTransition && dist::sites() == 2) ok &= totals[1] > 0;
        ok &= std::abs(totals[3] - 2.75 * end) < 2.e-13 && std::abs(totals[4] - 2 * end) < 2.e-13;
        ok &= std::abs(totals[5] + .75 * end) < 2.e-13 && std::abs(totals[6]) < 2.e-13;
        std::printf("Quiet RT contact=%s steps=%d peak=%.9g cf=%.0f remote_cf=%.0f wrap=%.0f work=%.9g\n",
            jumpOnTransition ? "coarse-fine" : "fine-fine", cycles, peak, totals[0], totals[1], totals[2], totals[6]);
    }
    require(ok, "mixed planar RT equilibrium drift");
}

// Put a single post-shock state on the whole mesh. A cut face is an
// area-weighted sum of two fluxes, including at a nonzero stage time.
// Check all components of the integrated flux on each of the four sides.
void machFaces() {
    using State = ref::Air;
    constexpr int w = 8;
    fv::Domains const d{ref::Domain("double_mach", w), ref::Domain("double_mach", 2 * w)};
    fv::Mesh<State> mesh(w, fv::machLayout<2>(w), fv::machTopology<2>, 4);
    auto const post = ref::machState<State>(true);
    visitOwned(mesh, [&](State& u, int, auto const&) { u = post; });
    fv::Stepper<State> step(mesh, d);
    constexpr double t = .103, dt = .0002;
    require(step.advance(t, dt) == dt, "unexpected Mach face test step");
    std::array<State, 4> expected{};
    double const foot = 1. / 6, top = foot + (1 + 20 * t) / std::sqrt(3.);
    auto mirror = post;
    mirror[1] *= -1;
    State wall{};
    wall[1] = solveRiemannProblem(mirror, post, 1)[1];
    expected[0] = expected[1] = post.flux(0);
    expected[2] = foot * post.flux(1) + (4 - foot) * wall;
    expected[3] = top * post.flux(1) + (4 - top) * solveRiemannProblem(post, ref::machState<State>(false), 1);
    // This manufactured constant state differs from the native initial
    // profile, so only the accepted boundary integrals are used here.
    fv::Report<State> report;
    report.collect(mesh, step, d, false);
    bool ok = true;
    if (!dist::rank()) {
        for (int side = 0; side < 4; ++side)
            for (int f = 0; f < 4; ++f)
                ok &= std::abs(report.flux[side][f] - dt * expected[side][f]) < 2.e-13;
        std::printf("Mach split faces t=%.3f foot=%.8g top=%.8g\n", t, foot, top);
    }
    require(ok, "incorrect double Mach boundary integrals");

    auto bad = fv::machLayout<2>(w);
    bad.pop_back();
    bool rejected = false;
    try {
        fv::machPlan(bad, w, fv::machTopology<2>);
    } catch (std::invalid_argument const&) {
        rejected = true;
    }
    require(rejected, "accepted missing block at the downstream boundary");
}

// Circular data would give zero initial work and nearly zero net force.
// A lopsided disk with radial motion exercises both nonzero impulses and
// the use of old momenta in the work term on a mixed mesh.
void diskSource() {
    constexpr int w = 12;
    constexpr double dt = 1.e-4;
    fv::Domains const d{ref::Domain("keplerian_disk", w), ref::Domain("keplerian_disk", 2 * w)};
    fv::Mesh<Gas> mesh(w, fv::diskLayout<2>(w));
    auto const state = [](double x, double y) {
        return ref::gas<Gas>(1 + .08 * x - .06 * y, .1 * x, .1 * y, 1.);
    };
    visitOwned(mesh, [&](Gas& u, int l, auto const& x) {
        u = state(d[l].x(x[0]), d[l].y(x[1]));
    });
    fv::Stepper<Gas> step(mesh, d);
    require(step.advance(0, dt) == dt, "unexpected Keplerian source timestep");
    fv::Report<Gas> r;
    r.collect(mesh, step, d, false);
    bool ok = true;
    if (!dist::rank()) {
        std::array<double, 4> before{}, change{};
        for (auto const& [level, box] : mesh.layout) {
            auto const& grid = d[level];
            forEach(box, [&](auto const& index) {
                double const x = grid.x(index[0]), y = grid.y(index[1]);
                auto const u = state(x, y);
                double const h = -dt * grid.volume() / std::pow(x * x + y * y + .01, 1.5);
                for (int f = 0; f < 4; ++f) before[f] += grid.volume() * u[f];
                change[0] += h * x * u.getDensity();
                change[1] += h * y * u.getDensity();
                change[3] += h * (x * u[0] + y * u[1]);
            });
        }
        ok &= r.impulseX < 0 && r.impulse > 0 && r.work < 0;
        ok &= std::abs(change[0] - r.impulseX) < 1.e-15 && std::abs(change[1] - r.impulse) < 1.e-15 &&
            std::abs(change[3] - r.work) < 1.e-15;
        for (int f = 0; f < 4; ++f) {
            for (int a : {0, 2}) change[f] += r.flux[a][f] - r.flux[a + 1][f];
            ok &= std::abs(r.final[f] - before[f] - change[f]) < 1.e-12;
        }
        std::printf("Disk impulse=(%.12g,%.12g) work=%.12g\n", r.impulseX, r.impulse, r.work);
    }
    require(ok, "incorrect radial force or old-time work");
}

template <class State>
void retry(std::string const& name, int width) {
    bool const mach = name == "double_mach";
    fv::Domains const d{ref::Domain(name, width), ref::Domain(name, width * 2)};
    fv::Mesh<State> mesh(width, amr::planar::layout(width, name),
        name == rtName ? fv::rtTopology<2> : fv::topology<2>, mach ? 4 : 1);
    int last = -1;
    visitOwned(mesh, [&](State& u, int l, auto const& x) { u = fv::profile<State>(d[l], x); });
    for (int p = 0; p < int(mesh.layout.size()); ++p)
        if (mesh.part.owns(p)) last = p;
    require(last >= 0, "missing owner work");
    fv::Stepper<State> step(mesh, d);
    constexpr double dt = .0001;
    step.advance(0, dt);
    auto const accepted = mesh.cells;
    auto const before = step.sources;
    auto const walls = step.boundaries;
    if (dist::rank() + 1 == dist::sites()) mesh.cells[last].back().setTau(-1);
    bool rejected = false;
    try {
        step.advance(dt, dt);
    } catch (std::runtime_error const&) {
        rejected = true;
    }
    mesh.cells[last].back().setTau(accepted[last].back().getTau());
    bool ok = rejected && step.retries == 20;
    for (std::size_t i = 0; i < before.size(); ++i)
        ok &= step.sources[i].impulseX == before[i].impulseX &&
            step.sources[i].impulse == before[i].impulse && step.sources[i].work == before[i].work;
    for (std::size_t i = 0; i < walls.size(); ++i) ok &= step.boundaries[i].total == walls[i].total;
    for (int p = 0; p < int(mesh.layout.size()); ++p)
        if (mesh.part.owns(p)) ok &= mesh.cells[p] == accepted[p];
    require(ok, "rejected trial published state or source");
    require(step.advance(dt, dt) == dt, "planar retry failed");
    fv::Report<State> r;
    r.collect(mesh, step, d, false);
    if (!dist::rank()) {
        if (mach)
            ok &= r.flux[0][2] > 0 && r.flux[2][2] < 0 && r.flux[3][2] < 0 && !r.impulse && !r.work;
        else if (name == "keplerian_disk")
            ok &= r.work != 0 && r.disk.annulus > 0 && r.disk.angular > 0;
        else
            ok &= std::abs(r.impulse + 1.5 * dt) < 1.e-15 && r.work < 0;
        for (double e : r.error) ok &= std::abs(e) < 1.e-12;
    }
    require(ok, "planar retry count or balance incorrect");
}

}    // namespace

void checkPlanarFv() {
    auto& a = globalOptions.amr;
    a.layout = "octree";
    a.levels = 0;
    a.blockSize = 4;
    a.ratio = 2;
    // A single block leaves the second owner idle in all collectives.
    uniform<ref::Air>("implosion", 4, 0.045);
    a.blockSize = 2;
    uniform<ref::Air>("implosion", 12, 2.5);
    uniform<ref::Air>("double_mach", 16, .2);
    uniform<Gas>("keplerian_disk", 12, 6.3302505361864325);
    nativeNoh();
    uniformRt();
    a.levels = 1;
    remoteTransverseFlags();
    failure();
    quietRt(false);
    quietRt(true);
    retry<Gas>(rtName, rtWidth);
    diskSource();
    retry<Gas>("keplerian_disk", 12);
    a.blockSize = 4;
    machFaces();
    retry<ref::Air>("double_mach", 8);
    a.blockSize = 2;
    for (int width : {10, 16}) {
        for (std::string const name : {"implosion", "noh"}) {
            fv::Domains const d{ref::Domain(name, width), ref::Domain(name, width * 2)};
            auto const run = [&]<class State>() {
                fv::Mesh<State> mesh(width, amr::planar::layout(width, name));
                for (int p = 0; p < int(mesh.layout.size()); ++p) {
                    if (!mesh.part.owns(p)) continue;
                    auto const& [level, box] = mesh.layout[p];
                    forEach(box, [&](auto const& x) {
                        mesh.cells[p][box.flatten(x)] = fv::profile<State>(d[level], x);
                    });
                }
                fv::Stepper<State> step(mesh, d);
                double time = 0;
                while (time < .045) time += step.advance(time, .045 - time);
                step.releaseScratch();
                fv::Report<State> r;
                r.collect(mesh, step, d, true);
                bool ok = true;
                if (!dist::rank()) {
                    bool const noh = name == "noh";
                    auto const inflow = problems::nohInflow(0, time);
                    double const mass = r.initial[2] + (noh ? inflow[0] : 0);
                    double const energy = r.initial[3] + (noh ? inflow[1] : 0);
                    ok = std::abs(r.initial[2] - (noh ? 1. : .08015625)) < 1.e-13 &&
                        std::abs(r.initial[3] - (noh ? .5000015 : .2008125)) < 1.e-13 &&
                        std::abs(r.final[2] - mass) < 1.e-9 && std::abs(r.final[3] - energy) < 1.e-9 &&
                        r.minP > 0 && r.minRho > 0 && r.fine && r.fine < r.cells;
                    for (double e : r.error) ok &= std::abs(e) < 1.e-12;
                    if (dist::sites() == 2) ok &= r.remote && r.faces && r.bytes && (width != 10 || r.cf);
                    std::printf("%s W%d cells=%zu cf=%zu mass=%.16g error=%.3g p=%.6g\n",
                        name.c_str(), width, r.cells, r.cf, r.final[2], r.error[2], r.minP);
                }
                require(ok, "mixed planar budget or owner mismatch");
            };
            if (name == "implosion") run.template operator()<ref::Air>();
            else run.template operator()<ref::Monatomic>();
        }
    }
}

HPX_PLAIN_ACTION(checkPlanarFv, checkPlanarFv_action);

int main(int argc, char** argv) {
    hpx::init_params params;
    namespace po = hpx::program_options;
    po::options_description options("Planar physics");
    options.add_options()("sites", po::value<int>()->required(), "Required localities");
    params.desc_cmdline = options;
    return hpx::init([](po::variables_map& vm) {
        bool failed = vm["sites"].as<int>() != int(dist::sites());
        std::vector<hpx::future<void>> pending;
        for (auto const& id : hpx::find_remote_localities())
            pending.push_back(hpx::async<checkPlanarFv_action>(id));
        auto const run = [&](auto const& fn) {
            try {
                fn();
            } catch (std::exception const& e) {
                std::fprintf(stderr, "Planar FV error: %s\n", e.what());
                failed = true;
            }
        };
        run(checkPlanarFv);
        for (auto& f : pending) run([&] { f.get(); });
        hpx::finalize();
        return int(failed);
    }, argc, argv, params);
}
