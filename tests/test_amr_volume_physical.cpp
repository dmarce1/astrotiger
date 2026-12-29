// Uniform controls compare every accepted FV1 mode with the native 3D solver.
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>

#include "amr_planar_report.hpp"
#include "amr_planar_step.hpp"
#include "amr_volume_physical_mesh.hpp"
#include "amr_volume_physical_run.hpp"

namespace {
namespace fv = amr::physical;
namespace ref = problems::literature_hydro;
namespace dist = amr::distributed;

void require(bool ok, char const* message) {
    if (dist::maximum({0, 0, 0, double(!ok)})[3]) throw std::runtime_error(message);
}

template <class State>
void uniform(std::string const& name, int width, double end, int ripples = 1) {
    fv::Domains const domains{ref::Domain(name, width, 0, ripples), ref::Domain(name, width * 2, 0, ripples)};
    auto const& d = domains[0];
    ref::Grid<State> native(d);
    fv::Mesh<State> mesh(width, amr::volume_physical::layout(width, name),
        amr::volume_physical::boundaries(name), amr::volume_physical::aspect(name));
    auto const visit = [&](auto const& fn) {
        for (int p = 0; p < int(mesh.layout.size()); ++p) {
            if (!mesh.part.owns(p)) continue;
            auto const& box = mesh.layout[p].box;
            forEach(box, [&](auto const& x) {
                fn(mesh.cells[p][box.flatten(x)], native.cells[d.index(x[0], x[1], x[2])]);
            });
        }
    };
    for (int p = 0; p < int(mesh.layout.size()); ++p) {
        if (!mesh.part.owns(p)) continue;
        auto const& box = mesh.layout[p].box;
        forEach(box, [&](auto const& x) {
            mesh.cells[p][box.flatten(x)] = fv::profile<State>(d, x);
        });
    }
    fv::Stepper<State> step(mesh, domains);
    double time = 0;
    int cycles = 0;
    while (time < end) {
        double const left = end - time;
        double const expected = native.advance(time, left, 1);
        double const dt = step.advance(time, left);
        bool ok = expected == dt && native.retries == step.retries;
        visit([&](auto const& u, auto const& q) {
            for (int f = 0; f < State::fieldCount(); ++f)
                ok &= std::bit_cast<std::uint64_t>(u[f]) == std::bit_cast<std::uint64_t>(q[f]);
        });
        require(ok, "native volume state or step mismatch");
        time = dt >= left ? end : time + dt;
        ++cycles;
    }
    if (!dist::rank()) std::printf("Uniform %s width=%d ripples=%d cycles=%d bitwise\n",
        name.c_str(), width, ripples, cycles);
}

// Independent two-by-two quadrature of the upstream spherical solution on
// an off-centre face. Check both tangential momenta as well as normal flux.
void inflow() {
    using State = ref::VolumeMonatomic;
    ref::Domain const d("noh_3d", 10);
    constexpr double t = 0.18, pressure = 1.e-6;
    bool ok = true;
    for (int axis = 0; axis < 3; ++axis) {
        for (int sign : {-1, 1}) {
            amr::PointD<3> i{1, 6, 8};
            i[axis] = sign < 0 ? 0 : d.nx - 1;
            auto const f = fv::faceFlux(d, State{}, axis, sign, i, t, 0.001);
            std::array<double, 5> sum{};
            for (int k = 0; k < 4; ++k) {
                std::array<double, 3> x{};
                x[axis] = 0.5 * sign;
                for (int j = 0; j < 2; ++j) {
                    int const a = (axis + j + 1) % 3;
                    double const q = ((k >> j) & 1 ? 0.5 : -0.5) / std::sqrt(3.);
                    x[a] = (i[a] + 0.5 + q) / 10 - 0.5;
                }
                double const r = std::hypot(x[0], x[1], x[2]);
                double const v = -x[axis] / r;
                double const rho = (1 + t / r) * (1 + t / r);
                for (int j = 0; j < 3; ++j) sum[j] -= 0.25 * rho * v * x[j] / r;
                sum[axis] += 0.25 * pressure;
                sum[3] += 0.25 * rho * v;
                sum[4] += 0.25 * (0.5 * rho + 2.5 * pressure) * v;
            }
            for (int j = 0; j < 5; ++j) ok &= std::abs(f[j] - sum[j]) < 1.e-13;
        }
    }
    require(ok, "wrong Noh face flux");
}

void failure() {
    using State = ref::VolumeAir;
    constexpr int width = 10;
    std::string const name = "implosion_3d";
    fv::Domains const domains{ref::Domain(name, width), ref::Domain(name, 2 * width)};
    fv::Mesh<State> mesh(width, amr::volume_physical::layout(width, name),
        amr::volume_physical::boundaries(name));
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
    for (auto const& b : step.boundaries) ok &= std::ranges::all_of(b.total, [](double v) { return v == 0; });
    for (int p = 0; p < int(mesh.layout.size()); ++p)
        if (mesh.part.owns(p))
            for (auto const& u : mesh.cells[p]) ok &= u == initial;
    require(ok, "partial state or budget published on rejection");
    checkVote();
    require(step.advance(0, 1.e-5) == 1.e-5, "retry failed");
    for (auto const& b : step.boundaries) ok &= b.total[b.axis] > 0 && !b.total[3] && !b.total[4];
    require(ok, "retry lost boundary flux");
}

// A discrete hydrostatic contact with the native pressure slope and no
// perturbation. Pressure forces must balance gravity on each level and at
// both coarse/fine cuts. Use the accepted source totals, not a perturbed
// initial state recomputed by the production output routine.
void hydrostatic() {
    using State = ref::VolumeMonatomic;
    constexpr int w = 12;
    std::string const name = "rayleigh_taylor_3d";
    fv::Domains const domains{ref::Domain(name, w), ref::Domain(name, 2 * w)};
    fv::Mesh<State> mesh(w, amr::volume_physical::layout(w, name), fv::rtTopology<3>);
    auto const visit = [&](auto const& fn) {
        for (int p = 0; p < int(mesh.layout.size()); ++p) {
            if (!mesh.part.owns(p)) continue;
            auto const& [level, box] = mesh.layout[p];
            forEach(box, [&](auto const& x) {
                double const y = domains[level].y(x[1]);
                double const rho = y < 0.5 ? 1 : 2;
                fn(mesh.cells[p][box.flatten(x)], rho, 2.5 - 0.5 * rho * (y - 0.5));
            });
        }
    };
    visit([](State& u, double rho, double pressure) { u = ref::gas<State>(rho, 0, 0, pressure); });
    bool ok = true;
    std::array<double, 8> totals{};
    for (auto const& [a, b, axis, half] : mesh.plan.interfaces) {
        if (!mesh.part.owns(a.patch)) continue;
        if (half >= 0) {
            ok &= axis == 1;
            ++totals[0];
            totals[1] += !mesh.part.owns(b.patch);
        }
        if (!mesh.layout[b.patch].box.lowerBound(axis)) {
            ok &= axis != 1;
            ++totals[axis == 0 ? 2 : 3];
        }
    }
    fv::Stepper<State> step(mesh, domains);
    constexpr double end = 0.25;
    double time = 0;
    double residual = 0;
    int cycles = 0;
    while (time < end) {
        double const left = end - time;
        double const dt = step.advance(time, left);
        time = dt >= left ? end : time + dt;
        ++cycles;
        visit([&](State const& u, double rho, double pressure) {
            ok &= u.sanityCheck() && std::isfinite(u.getPressure());
            residual = std::max({residual, std::abs(u.getDensity() - rho), std::abs(u.getPressure() - pressure),
                std::abs(u[0]), std::abs(u[1]), std::abs(u[2])});
        });
    }
    for (auto const& side : step.boundaries) {
        ok &= side.axis == 1 && !side.total[0] && !side.total[2] && !side.total[3] && !side.total[4];
        totals[side.sign < 0 ? 4 : 5] += side.total[1];
    }
    for (auto const& source : step.sources) {
        totals[6] += source.impulse;
        totals[7] += source.work;
    }
    std::vector<std::vector<double>> send(dist::sites());
    send[0].assign(totals.begin(), totals.end());
    totals = {};
    for (auto const& row : dist::exchange(std::move(send)))
        for (std::size_t i = 0; i < row.size(); ++i) totals[i] += row[i];
    double const peak = dist::maximum({residual, 0, 0, 0})[0];
    if (!dist::rank()) {
        // Eight coarse and eight fine y layers. Two transitions each touch
        // (2w)^2 subfaces. Count every periodic wrap in both directions.
        ok &= totals[0] == 8 * w * w && (dist::sites() == 1 || totals[1] > 0);
        ok &= totals[2] == 24 * w && totals[3] == 24 * w;
        ok &= std::abs(totals[4] - 2.75 * end) < 2.e-13 && std::abs(totals[5] - 2 * end) < 2.e-13;
        ok &= std::abs(totals[6] + 0.75 * end) < 2.e-13 && std::abs(totals[7]) < 2.e-13;
        std::printf("RT quiet cycles=%d peak=%.9g cf=%.0f remote_cf=%.0f wrap_x=%.0f wrap_z=%.0f "
                    "impulse=%.15g work=%.9g\n",
            cycles, peak, totals[0], totals[1], totals[2], totals[3], totals[6], totals[7]);
    }
    require(ok && step.retries == 0 && peak < 2.e-13, "mixed RT equilibrium drift");
}

// Use the native perturbed state for an independent work check. A rejected
// trial at one site must leave both gravity totals untouched on every site.
void gravityBudget() {
    using State = ref::VolumeMonatomic;
    std::string const name = "rayleigh_taylor_3d";
    constexpr int w = 12;
    fv::Domains const d{ref::Domain(name, w), ref::Domain(name, 2 * w)};
    fv::Mesh<State> mesh(w, amr::volume_physical::layout(w, name), fv::rtTopology<3>);
    State* last = nullptr;
    for (int p = 0; p < int(mesh.layout.size()); ++p) {
        if (!mesh.part.owns(p)) continue;
        auto const& [l, box] = mesh.layout[p];
        forEach(box, [&](auto const& x) {
            last = &mesh.cells[p][box.flatten(x)];
            *last = ref::cellProfile<State>(d[l], x[0], x[1], x[2]);
        });
    }
    require(last != nullptr, "missing RT owner work");
    fv::Stepper<State> step(mesh, d);
    double const tau = last->getTau();
    if (dist::rank() + 1 == dist::sites()) last->setTau(-1.);
    constexpr double dt = 1.e-4;
    bool rejected = false;
    try {
        step.advance(0, dt);
    } catch (std::runtime_error const&) {
        rejected = true;
    }
    last->setTau(tau);
    bool ok = rejected && step.retries == 20;
    for (auto const& s : step.sources) ok &= s.impulse == 0 && s.work == 0;
    for (auto const& side : step.boundaries) ok &= side.total[1] == 0;
    require(ok, "rejected RT source leaked");
    require(step.advance(0, dt) == dt, "RT retry failed");
    fv::Report<State> report;
    report.collect(mesh, step, d, false);
    if (!dist::rank()) {
        // Each 1-cos factor integrates to one. The two half-height
        // layers have densities 1 and 2 and the profile is symmetric in y.
        ok &= std::abs(report.initial[1] - 0.00375) < 2.e-14;
        ok &= std::abs(report.initial[3] - 1.5) < 2.e-13;
        ok &= std::abs(report.work + 0.001875 * dt) < 1.e-17;
        ok &= std::abs(report.impulse + 0.75 * dt) < 1.e-16;
        for (double r : report.error) ok &= std::abs(r) < 2.e-13;
        std::printf("RT retry work=%.16g impulse=%.16g\n", report.work, report.impulse);
    }
    require(ok, "incorrect RT source integral");
}

// On a uniform postshock field the four imposed flux integrals reduce
// to a single face value per region. The lower cut stays at x=1/6 and
// the upper cut moves at 20/sqrt(3), evaluated at the old FV1 time.
// Test the subsonic y flux with a two-state Riemann solve, not an
// imposed physical flux (Woodward & Colella 1984, double Mach reflection).
void machBudget() {
    using State = ref::VolumeAir;
    // At width four the initial shock tags the upper half of the last
    // block column in the first cube, so x=1 has both face sizes.
    constexpr int w = 4;
    constexpr double time = 0.073, dt = 1.e-5;
    std::string const name = "double_mach_3d";
    fv::Domains const d{ref::Domain(name, w), ref::Domain(name, 2 * w)};
    fv::Mesh<State> mesh(w, amr::volume_physical::layout(w, name), fv::machTopology<3>, 4);
    auto const post = ref::machState<State>(true);
    State* last = nullptr;
    for (int p = 0; p < int(mesh.layout.size()); ++p) {
        if (!mesh.part.owns(p)) continue;
        std::ranges::fill(mesh.cells[p], post);
        last = &mesh.cells[p].back();
    }
    require(last != nullptr, "missing double Mach owner work");
    // A complete periodic z seam has area four, with no tangential
    // refinement jumps. Count each oriented face only on its left owner.
    std::vector<std::vector<double>> send(dist::sites());
    std::array<double, 5> area{};
    bool ok = true;
    for (auto const& [a, b, axis, half] : mesh.plan.interfaces) {
        if (!mesh.part.owns(a.patch)) continue;
        auto const& left = mesh.layout[a.patch];
        auto const& right = mesh.layout[b.patch];
        auto const& level = d[left.level];
        if (axis == 2) {
            ok &= half < 0;
            if (!right.box.lowerBound(2)) {
                ok &= left.box.upperBound(2) == level.nz;
                area[0] += level.dx * level.dx;
            }
        } else if (axis == 0 && left.box.upperBound(0) % level.ny == 0) {
            int const seam = left.box.upperBound(0) / level.ny;
            ok &= seam >= 1 && seam <= 3 && !right.level && right.box.lowerBound(0) == w * seam;
            area.at(seam) += level.dx * level.dx;
            if (half >= 0) area[4] += level.dx * level.dx;
        }
    }
    send[0].assign(area.begin(), area.end());
    area = {};
    for (auto const& row : dist::exchange(std::move(send)))
        for (std::size_t i = 0; i < row.size(); ++i) area[i] += row[i];
    require(ok && (dist::rank() || area == std::array<double, 5>{4, 1, 1, 1, 0.5}),
        "bad double Mach periodic or internal seams");

    fv::Stepper<State> step(mesh, d);
    if (dist::rank() + 1 == dist::sites()) last->setTau(-1.);
    bool rejected = false;
    try {
        step.advance(time, dt);
    } catch (std::runtime_error const&) {
        rejected = true;
    }
    last->setTau(post.getTau());
    ok &= rejected && step.retries == 20 && !step.tauUses;
    for (auto const& side : step.boundaries)
        for (double f : side.total) ok &= f == 0;
    for (int p = 0; p < int(mesh.layout.size()); ++p)
        if (mesh.part.owns(p))
            for (auto const& u : mesh.cells[p]) ok &= u == post;
    require(ok, "rejected double Mach step changed fields or budgets");
    require(step.advance(time, dt) == dt, "double Mach retry failed");

    fv::Report<State> r;
    r.collect(mesh, step, d, false);
    if (!dist::rank()) {
        State mirror = post;
        mirror[1] *= -1;
        double const wall = solveRiemannProblem(mirror, post, 1)[1];
        auto const top = solveRiemannProblem(post, ref::machState<State>(false), 1);
        double const foot = 1. / 6, front = foot + (1 + 20 * time) / std::sqrt(3.);
        auto const x = post.flux(0), y = post.flux(1);
        for (int f = 0; f < 5; ++f) {
            double const bottom = foot * y[f] + (f == 1 ? (4 - foot) * wall : 0);
            double const upper = front * y[f] + (4 - front) * top[f];
            auto const close = [](double a, double b) {
                return std::abs(a - b) <= 2.e-12 * std::max(1., std::abs(b));
            };
            ok &= close(r.flux[0][f] / dt, x[f]) && close(r.flux[1][f] / dt, x[f]);
            ok &= close(r.flux[2][f] / dt, bottom) && close(r.flux[3][f] / dt, upper);
            ok &= !r.flux[4][f] && !r.flux[5][f] && close(r.final[f], 4 * post[f] + dt * (bottom - upper));
        }
        std::printf("Double Mach seam=%.12g mixed=%.12g front=%.12g bottom_mass=%.12g top_mass=%.12g retries=%zu\n",
            area[0], area[4], front, r.flux[2][3], r.flux[3][3], step.retries);
    }
    require(ok, "incorrect double Mach boundary integral");
}

// Equilibrium can conceal a force sign error because its net impulse and
// initial work both vanish. Use a small, asymmetric inward flow with a
// vertical density gradient to test the old-time source and the full depth.
void diskBudget() {
    using State = ref::VolumeMonatomic;
    constexpr int w = 12;
    constexpr double dt = 1.e-4;
    std::string const name = "keplerian_disk_3d";
    fv::Domains const d{ref::Domain(name, w), ref::Domain(name, 2 * w)};
    fv::Mesh<State> mesh(w, amr::volume_physical::layout(w, name), fv::machTopology<3>);
    // Volume, source (x, y, work), five initial integrals, then the
    // twenty Cartesian x/y face integrals, all without replica cells.
    std::array<double, 29> expected{};
    State* last = nullptr;
    for (int p = 0; p < int(mesh.layout.size()); ++p) {
        if (!mesh.part.owns(p)) continue;
        auto const& [l, box] = mesh.layout[p];
        int const n = w << l;
        double const h = 5. / n, dv = h * h * h;
        forEach(box, [&](auto const& i) {
            double const x = (i[0] + 0.5) * h - 2.5, y = (i[1] + 0.5) * h - 2.5;
            double const rho = 1 + 0.05 * x - 0.04 * y + 0.02 * (i[2] + 0.5) * h;
            auto& u = mesh.cells[p][box.flatten(i)];
            u = ref::gas<State>(rho, -x / 16, -y / 16, 1);
            last = &u;
            double const r2 = x * x + y * y + 0.01;
            double const factor = -dt * dv / (r2 * std::sqrt(r2));
            expected[0] += dv;
            expected[1] += factor * rho * x;
            expected[2] += factor * rho * y;
            expected[3] += factor * (x * u[0] + y * u[1]);
            for (int f = 0; f < 5; ++f) expected[4 + f] += dv * u[f];
            for (int a = 0; a < 2; ++a) {
                if (i[a] != 0 && i[a] != n - 1) continue;
                bool const high = i[a] != 0;
                double const outside = (high ? 1 : -1) * (2.5 + h / 2);
                auto const g = ref::disk<State>(a ? x : outside, a ? outside : y);
                auto const flux = high ? solveRiemannProblem(u, g, a) : solveRiemannProblem(g, u, a);
                for (int f = 0; f < 5; ++f)
                    expected[9 + 5 * (2 * a + high) + f] += dt * h * h * flux[f];
            }
        });
    }
    require(last != nullptr, "missing disk owner work");
    std::vector<std::vector<double>> send(dist::sites());
    send[0].assign(expected.begin(), expected.end());
    expected = {};
    for (auto const& row : dist::exchange(std::move(send)))
        for (std::size_t i = 0; i < row.size(); ++i) expected[i] += row[i];

    fv::Stepper<State> step(mesh, d);
    double const tau = last->getTau();
    if (dist::rank() + 1 == dist::sites()) last->setTau(-1.);
    bool rejected = false;
    try {
        step.advance(0, dt);
    } catch (std::runtime_error const&) {
        rejected = true;
    }
    last->setTau(tau);
    require(rejected && step.retries == 20 && !step.tauUses, "bad disk owner missed");
    require(step.advance(0, dt) == dt, "disk retry failed");
    fv::Report<State> r;
    r.collect(mesh, step, d, false);
    bool ok = true;
    if (!dist::rank()) {
        // The report's equilibrium initial sums are inapplicable to this
        // asymmetric control. Use our own sums and exterior Riemann fluxes.
        auto const close = [](double a, double b) {
            return std::abs(a - b) <= 2.e-12 * std::max(1., std::abs(b));
        };
        ok &= close(expected[0], 125) && expected[1] < 0 && expected[2] > 0 && expected[3] > 0;
        ok &= close(r.impulseX / dt, expected[1] / dt) && close(r.impulse / dt, expected[2] / dt);
        ok &= close(r.work / dt, expected[3] / dt);
        for (int f = 0; f < 5; ++f) {
            double value = expected[4 + f];
            if (f < 2) value += expected[1 + f];
            if (f == 4) value += expected[3];
            for (int side = 0; side < 4; ++side) {
                double const flux = expected[9 + 5 * side + f];
                ok &= close(r.flux[side][f] / dt, flux / dt);
                value += side % 2 ? -flux : flux;
            }
            ok &= !r.flux[4][f] && !r.flux[5][f] && close(r.final[f], value);
        }
        std::printf("Disk volume=%.12g impulses=%.12g,%.12g work=%.12g retries=%zu\n",
            expected[0], r.impulseX, r.impulse, r.work, step.retries);
    }
    require(ok, "incorrect disk work, impulse or exterior budget");
}

}    // namespace

void checkVolumePhysical() {
    auto& a = globalOptions.amr;
    a.layout = "octree";
    a.levels = 0;
    a.blockSize = 4;
    a.ratio = 2;
    // Exercise an idle site and native boundary quadrature on all axes.
    uniform<ref::VolumeAir>("implosion_3d", 4, 0.012);
    a.blockSize = 2;
    uniform<ref::VolumeAir>("implosion_3d", 8, 2.5);
    uniform<ref::VolumeAir>("double_mach_3d", 8, 0.2);
    uniform<ref::VolumeMonatomic>("noh_3d", 8, 0.6);
    uniform<ref::VolumeMonatomic>("keplerian_disk_3d", 12, 6.3302505361864325);
    uniform<ref::VolumeMonatomic>("rayleigh_taylor_3d", 8, 0.25);
    uniform<ref::VolumeMonatomic>("rayleigh_taylor_3d", 8, 0.25, 3);
    a.levels = 1;
    a.subcycle = false;
    a.regridByFineStep = false;
    a.regridInterval = 0;
    a.batchCycles = 0;
    a.distributed = dist::sites() > 1;
    inflow();
    failure();
    hydrostatic();
    gravityBudget();
    machBudget();
    diskBudget();
    if (!dist::rank()) std::puts("PASS global failure votes, rollback, retry and wall impulse");
}

HPX_PLAIN_ACTION(checkVolumePhysical, checkVolumePhysical_action);

int main(int argc, char** argv) {
    hpx::init_params params;
    namespace po = hpx::program_options;
    po::options_description options("Physical volume FV");
    options.add_options()("sites", po::value<int>()->required(), "Required localities");
    options.add_options()("full", "Write both nominal-time volume solutions");
    options.add_options()("fine", "Write the higher-resolution Noh solution");
    options.add_options()("disk", po::value<int>(), "Write a Keplerian disk orbit at this base width");
    options.add_options()("study", "Use the shorter disk comparison interval");
    options.add_options()("mach", "Write the nominal-time double Mach solution");
    options.add_options()("rt", "Write the nominal-time Rayleigh-Taylor solution");
    params.desc_cmdline = options;
    return hpx::init([](po::variables_map& vm) {
        bool failed = vm["sites"].as<int>() != int(dist::sites());
        std::vector<hpx::future<void>> pending;
        for (auto const& id : hpx::find_remote_localities())
            pending.push_back(hpx::async<checkVolumePhysical_action>(id));
        auto const run = [&](auto const& fn) {
            try {
                fn();
            } catch (std::exception const& e) {
                std::fprintf(stderr, "Physical volume FV error: %s\n", e.what());
                failed = true;
            }
        };
        run(checkVolumePhysical);
        for (auto& f : pending) run([&] { f.get(); });
        if (!failed && (vm.count("full") || vm.count("fine"))) {
            std::string const restart;
            run([&] {
                for (auto const name : {"implosion_3d", "noh_3d"}) {
                    bool const noh = std::string_view(name) == "noh_3d";
                    if (vm.count("fine") && !noh) continue;
                    int const width = vm.count("fine") ? 24 : 10;
                    problems::runAmrVolumePhysical({name, noh ? 0.6 : 2.5, width, 1, true, 0, restart, 0});
                }
            });
        }
        // A full r=1 orbit tests stability, not equilibrium preservation.
        // At width 12 FV1 loses over half the mass through the open faces
        // and retains only about 30% of the initial angular momentum.
        // Use --study for the t=1 comparison in benchmark/volume_hydro.md.
        if (!failed && vm.count("disk")) {
            std::string const restart;
            double const end = vm.count("study") ? 1. : 6.3302505361864325;
            run([&] {
                problems::runAmrVolumePhysical({"keplerian_disk_3d", end, vm["disk"].as<int>(), 1,
                    true, 0, restart, 0});
            });
        }
        if (!failed && vm.count("mach")) {
            std::string const restart;
            run([&] { problems::runAmrVolumePhysical({"double_mach_3d", 0.2, 10, 1, true, 0, restart, 0}); });
        }
        if (!failed && vm.count("rt")) {
            std::string const restart;
            run([&] { problems::runAmrVolumePhysical({"rayleigh_taylor_3d", 5, 12, 1, true, 0, restart, 0}); });
        }
        hpx::finalize();
        return int(failed);
    }, argc, argv, params);
}
