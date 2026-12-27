#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <limits>
#include <span>
#include <stdexcept>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>

#include "amr_gravity.hpp"
#include "amr_hydro.hpp"
#include "amr_launch.hpp"
#include "cuda_backend.hpp"

using Bodies = std::vector<dark_matter::Particle>;
using Mode = amr::TimeStepping;
constexpr double L = 3., tol = 256 * std::numeric_limits<double>::epsilon();

void checkBackend(amr::distributed::Result const &result) {
    if (!result.poissonCells || !result.remotePoissonCells ||
        result.gpuPoissonCells != result.poissonCells)
        throw std::runtime_error("Expected distributed GPU work on all active slabs");
}

struct Budget {
    long double mass = 0, energy = 0;
    std::array<long double, 3> momentum{}, first{}, angular{};
};

Budget measure(auto const &mesh, Bodies const &bodies, double binding) {
    Budget sum;
    sum.energy = binding;
    for (size_t p = 0; p < mesh.size(); ++p) {
        auto const &[level, box] = mesh.region(p);
        auto const &u = mesh.state(p);
        long double const h = 1.L / (mesh.baseWidth() << level), v = h * h * h;
        forEach(box, [&](auto const &x) {
            size_t const i = box.flatten(x);
            auto const moment = [&](int d, int f) {
                return v * h * ((x[d] + .5L) * u[f][0][i] + u[f][3 - d][i] / 6.L);
            };
            sum.mass += v * u[3][0][i];
            sum.energy += v * u[4][0][i];
            for (int d = 0; d < 3; ++d) {
                int const a = (d + 1) % 3, b = (d + 2) % 3;
                sum.momentum[d] += v * u[d][0][i];
                sum.first[d] += moment(d, 3);
                sum.angular[d] += moment(a, b) - moment(b, a);
            }
        });
    }
    for (auto const &[x, p, mass] : bodies) {
        long double const m = mass / (1.L * L * L * L);
        sum.mass += m;
        for (int d = 0; d < 3; ++d) {
            int const a = (d + 1) % 3, b = (d + 2) % 3;
            sum.energy += .5L * m * p[d] * p[d];
            sum.momentum[d] += m * p[d];
            sum.first[d] += m * x[d] / L;
            sum.angular[d] += m * (x[a] * p[b] - x[b] * p[a]) / L;
        }
    }
    return sum;
}

struct Errors {
    long double energy = 0, momentum = 0, center = 0, angular = 0, fields = 0;
    static void check(long double &peak, long double diff, char const *name) {
        if (!(std::abs(diff) <= tol)) {
            std::fprintf(stderr, "%s: %.15Le\n", name, diff);
            throw std::runtime_error(name);
        }
        peak = std::max(peak, std::abs(diff));
    }
    // Box moments are invariant on remap, or after drift with quiet boundaries.
    void compare(Budget const &a, Budget const &b, bool moments = false, double dt = 0) {
        if (!(std::abs(a.mass - b.mass) <= tol)) throw std::runtime_error("mass");
        check(energy, (b.energy - a.energy) / std::abs(a.energy), "relative energy");
        for (int d = 0; d < 3; ++d) {
            check(momentum, b.momentum[d] - a.momentum[d], "momentum");
            if (moments) {
                check(center, b.first[d] / b.mass -
                    (a.first[d] + dt * a.momentum[d] / L) / a.mass, "center");
                check(angular, b.angular[d] - a.angular[d], "angular momentum");
            }
        }
    }
    void match(auto const &a, auto const &b, Bodies const &u, Bodies const &v) {
        if (a.size() != b.size() || u.size() != v.size()) throw std::runtime_error("layout");
        for (size_t p = 0; p < a.size(); ++p) {
            if (a.region(p).level != b.region(p).level || a.region(p).box != b.region(p).box)
                throw std::runtime_error("region");
            for (size_t f = 0; f < a.state(p).size(); ++f)
                for (size_t m = 0; m < a.state(p)[f].size(); ++m)
                    check(fields, std::abs(a.state(p)[f][m] - b.state(p)[f][m]).max(), "mode");
        }
        for (size_t i = 0; i < u.size(); ++i) {
            if (u[i].mass != v[i].mass) throw std::runtime_error("particle mass");
            for (int d = 0; d < 3; ++d) {
                check(fields, u[i].position[d] - v[i].position[d], "particle position");
                check(fields, u[i].momentum[d] - v[i].momentum[d], "particle momentum");
            }
        }
    }
    void print() const {
        std::printf(" relE=%.6Le dP=%.6Le dCOM=%.6Le dL=%.6Le maxdiff=%.17Lg\n",
            energy, momentum, center, angular, fields);
    }
};

auto reference(auto const &fn) {
    astro_cuda::ScopedMode cpu(astro_cuda::Mode::cpu);
    return fn();
}

template <typename Mesh>
void quiet() {
    using Box = amr::Region<3>;
    Box const middle({2, 2, 2}, {6, 6, 6});
    typename Mesh::Layout layout{{1, amr::refine(middle)}};
    for (auto const &box : amr::subtract(Box(8), middle)) layout.push_back({0, box});
    Mesh mesh(8, 1);
    mesh.reset(layout);
    using Gas = typename Mesh::State;
    mesh.initialize([](auto const &) { return Gas({0, 0, 0, 1., 1.5, Gas::entropyTracer(1.5)}); });
    // Laplacian of a compact potential spike away from the seams.
    auto &fine = mesh.state(0);
    auto const &box = mesh.region(0).box;
    forEach(box, [&](auto const &x) {
        int const radius = std::abs(x[0] - 7) + std::abs(x[1] - 8) + std::abs(x[2] - 7);
        auto const i = box.flatten(x);
        fine[3][0][i] = radius == 0 ? 1.75 : radius == 1 ? .875 : 1.;
        if (!radius) {
            fine[0][0][i] = .25;
            fine[1][0][i] = -.125;
            fine[2][0][i] = .0625;
            fine[4][0][i] += (.25 * .25 + .125 * .125 + .0625 * .0625) / (2 * 1.75);
        }
    });
    constexpr double dt = 1. / 4096;
    auto gravity = reference([&] { return amr::PeriodicGravity(mesh, L, 1.); });
    auto const base = measure(mesh, {}, gravity.potentialEnergy());
    auto remote = mesh;
    auto const r = amr::distributed::advance(remote, 0., dt, 1, Mode::subcycle, L, 1.);
    checkBackend(r);
    // Leave the serial field on the CPU, but use the same CUDA transport
    // here to isolate the kicks on the nearly constant outer patches.
    // The general cases below also compare against all-CPU evolution.
    if (gravity.resident()) throw std::runtime_error("Expected CPU reference field");
    auto const step = gravity.advance(0., dt, Mode::subcycle);
    if (r.time != dt || r.fineSteps != 2 || step != dt)
        throw std::runtime_error("quiet step");
    Errors errors;
    errors.compare(base, measure(mesh, {}, gravity.potentialEnergy()), true, dt);
    errors.compare(base, measure(remote, {}, r.finalPotential), true, dt);
    errors.match(mesh, remote, {}, {});
    errors.print();
}

template <typename Mesh>
void run(char const *name, Mode mode, bool mixed) {
    std::printf("%s subcycle=%d particles=%d ", name, mode == Mode::subcycle, mixed);
    Mesh mesh(4, 1);
    mesh.reset({{0, {{0, 0, 0}, {2, 4, 4}}}, {1, {{4, 0, 0}, {8, 8, 8}}}});
    mesh.initialize([](auto const &x) {
        using Gas = typename Mesh::State;
        double const rho = 1. + x[0] * x[1] + .1 * std::cos(13 * x[2] + x[0]);
        return Gas({.025, .028 * x[2], .05 * x[1], rho, 1.6, Gas::entropyTracer(1.5)});
    });
    mesh.state(0)[3][1][0] += .07;
    mesh.state(1)[3][2][3] -= .12;
    Bodies bodies;
    if (mixed) {
        bodies = {{{1.499999, .41, .73}, {.8, .2, -.02}, .035},
                  {{1.500001, 2.32, .48}, {-.6, .21, .03}, .023},
                  {{2.37, 1.95, 1.32}, {.17, -.34, -.53}, .014}};
    }
    auto remote = mesh;
    auto migrants = bodies;
    constexpr double G = .7, end = .5;
    // Only the reference uses the CPU. Do not override the HPX worker
    // threads while the distributed interval is in flight.
    auto gravity = reference([&] {
        return amr::PeriodicGravity(mesh, L, G, std::span<dark_matter::Particle>(bodies));
    });
    auto const base = measure(mesh, bodies, gravity.potentialEnergy());
    Errors errors;
    double time = 0;
    size_t moves = 0, packets = 0, bytes = 0;
    for (double threshold : {10., 1.e-4, 0.}) {
        int const count = time == 0 ? 2 : 1;
        amr::distributed::Endpoint prev;
        auto const r = amr::distributed::advance(remote, time, end, count, mode, L, G, migrants, &prev);
        checkBackend(r);
        moves += r.particleMigrations;
        packets += r.gravityPackets;
        bytes += r.gravityBytes;
        if (r.cycles != count || (count == 2 && mode == Mode::subcycle && r.fineSteps != 4))
            throw std::runtime_error("cycle count");
        for (int n = 0; n < count; ++n) {
            time += reference([&] { return gravity.advance(time, end, mode); });
            errors.compare(base, measure(mesh, bodies, gravity.potentialEnergy()));
        }
        if (time != r.time) {
            std::printf("times=%.17g,%.17g ", time, r.time);
            if (!(std::abs(time - r.time) <= 8 * std::numeric_limits<double>::epsilon() * time))
                throw std::runtime_error("time");
        }
        auto const before = measure(remote, migrants, r.finalPotential);
        errors.compare(base, before);
        errors.match(mesh, remote, bodies, migrants);
        if (!threshold) break;
        amr::distributed::Result after;
        auto const refresh = [&](auto &candidate, auto &next) {
            after = amr::distributed::refreshGravity(candidate, time, mode, L, G, migrants, &next);
            checkBackend(after);
        };
        if (!prev.device || !reference([&] { return gravity.adapt(threshold); }) ||
            !amr::distributed::adaptGravity(remote, threshold, L, migrants, prev, refresh))
            throw std::runtime_error("missing GPU regrid");
        if (r.poissonWidth == after.poissonWidth) throw std::runtime_error("unchanged Poisson width");
        errors.compare(before, measure(remote, migrants, after.finalPotential), true);
        errors.compare(before, measure(mesh, bodies, gravity.potentialEnergy()), true);
        errors.match(mesh, remote, bodies, migrants);
    }
    if (!packets || (mixed && moves < 2)) throw std::runtime_error("missing distributed activity");
    std::printf("moves=%zu bytes=%zu buffers=%zu", moves, bytes, packets);
    errors.print();
}

template <typename Mesh>
void suite(char const *name) {
    std::printf("%s quiet", name);
    quiet<Mesh>();
    for (auto mode : {Mode::synchronized, Mode::subcycle})
        for (bool mixed : {false, true}) run<Mesh>(name, mode, mixed);
}

// Empty and idle slabs must vote even though their GPU has no local
// cells. Compare every owned value with the identical CPU slab algorithm.
int verifySlabs() {
    using namespace amr::distributed;
    int failures = 0;
    for (int n : {2, 4, 8, 16}) {
        PeriodicPoisson cpu(n, L, .7, 24);
        PeriodicPoisson gpu(n, L, .7, 24, true);
        for (bool uniform : {true, false}) {
            auto a = cpu.scalarSource();
            auto b = gpu.scalarSource();
            for (size_t i = 0; i < a.size(); ++i)
                a[i] = b[i] = uniform ? 1. : 1. + ((i + 19 * rank()) % 7) * .015625;
            Result first, second;
            double const r = cpu.solve(first);
            double const s = gpu.solve(second);
            failures += !(std::abs(r - s) <= tol);
            failures += first.poissonBytes != second.poissonBytes ||
                first.poissonPackets != second.poissonPackets ||
                first.poissonCells != second.gpuPoissonCells;
            for (int i = 0; i < cpu.planeCount(); ++i)
                for (int j = 0; j < n; ++j) {
                    auto const expected = cpu.potentialRow(cpu.firstPlane() + i, j);
                    auto const actual = gpu.potentialRow(cpu.firstPlane() + i, j);
                    for (int k = 0; k < n; ++k)
                        failures += !(std::abs(expected[k] - actual[k]) <= tol);
                }
        }
    }
    return failures;
}

// A stationary register isolates the neighboring-heat exchange on the
// real split patch topology without requiring an unstable hydro step.
struct ColdMesh : amr::Hydro3D {
    using amr::Hydro3D::Hydro3D;
    void visitMassFluxes(auto const &visit) const {
        visitNeighbors([&](amr::Cell a, amr::Cell b) { visit(a, b, 0., 0.); });
    }
    void clearMassFluxes() {}
};

int verifyOwners() {
    int failures = verifySlabs();
    ColdMesh::Layout layout{{0, {{0, 0, 0}, {2, 4, 4}}}, {1, {{4, 0, 0}, {8, 8, 8}}}};
    ColdMesh mesh(4, 1, layout, {0, 1});
    auto const sink = layout[0].box.flatten(amr::PointD<3>{1, 1, 1});
    using Field = amr::gravity_work::PatchField;
    for (bool impossible : {false, true}) {
        Field mid(mesh.size()), work(mesh.size()), heat(mesh.size());
        for (size_t p = 0; p < mesh.size(); ++p) {
            if (!mesh.owns(p)) continue;
            size_t const cells = mesh.region(p).box.volume();
            auto &energy = mesh.state(p)[4][0];
            energy = 2.;
            mid[p].resize(cells);
            work[p].resize(cells);
            heat[p].assign(cells, p ? .25 : 0.);
            if (!p) {
                heat[p][sink] = 1.;
                work[p][sink] = impossible ? -2. : -1.0625;
            }
        }
        mesh.exchangeGravityPotential(mid);
        bool rejected = false;
        try {
            amr::gravity_work::ownerSettle(mesh, mid, heat, work);
        } catch (std::domain_error const &) {
            rejected = true;
        }
        failures += rejected != impossible;
        for (size_t p = 0; p < mesh.size(); ++p) {
            if (!mesh.owns(p)) continue;
            auto const &box = mesh.region(p).box;
            forEach(box, [&](auto const &x) {
                auto const i = box.flatten(x);
                bool const donor = p && x[0] == 4 && x[1] / 2 == 1 && x[2] / 2 == 1;
                double const debit = !p && i == sink ? 1. : donor ? .125 : 0.;
                failures += mesh.state(p)[4][0][i] != (impossible ? 2. : 2. - debit);
            });
        }
    }
    return failures;
}

HPX_PLAIN_ACTION(verifyOwners, verifyGravityOwners_action);

int hpx_main(int, char **) {
    int err = 0;
    try {
        if (amr::distributed::sites() < 2)
            throw std::runtime_error("HPX GPU gravity test needs multiple localities");
        std::vector<hpx::future<int>> checks;
        for (auto const &site : hpx::find_all_localities())
            checks.push_back(hpx::async<verifyGravityOwners_action>(site));
        for (auto &check : checks)
            if (check.get()) throw std::runtime_error("HPX GPU slab or cold mortar mismatch");
        std::puts("GPU slab and cold mortar checks passed");
        suite<amr::Hydro3D>("RK");
        suite<amr::AderHydro3D>("ADER");
    } catch (std::exception const &e) {
        std::fprintf(stderr, "ERROR %s\n", e.what());
        err = 1;
    }
    hpx::finalize();
    return err;
}

int main(int argc, char **argv) {
    hpx::init_params params;
    params.cfg = {"hpx.stacks.small_size=1048576"};
    return hpx::init(argc, argv, params);
}
