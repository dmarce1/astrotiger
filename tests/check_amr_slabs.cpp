// HPX-only comparison of each worker's slab with the complete serial field.
#include <algorithm>
#include <array>
#include <cfenv>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <numeric>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>

#include "amr_collectives.hpp"
#include "amr_launch.hpp"
#include "amr_moment_sum.hpp"
#include "amr_poisson.hpp"
#include "amr_slab_gas.hpp"
#include "amr_slab_particles.hpp"
#include "gravity.hpp"

namespace slabs {

namespace d = amr::distributed;

bool layout(d::PeriodicPoisson &solver, int n) {
    int const unit = n == 2 ? 1 : 2;
    int const groups = n / unit, sites = int(d::sites());
    int first = 0;
    for (int site = 0; site < sites; ++site) {
        int const planes = unit * (groups / sites + (site < groups % sites));
        if (size_t(site) == d::rank() &&
            (solver.firstPlane() != first || solver.planeCount() != planes)) {
            return false;
        }
        for (int i = first; i < first + planes; ++i) {
            if (solver.owner(i) != size_t(site)) {
                return false;
            }
        }
        first += planes;
    }
    auto const size = solver.scalarSource().size();
    return size == size_t(solver.planeCount()) * n * n && size < size_t(n) * n * n &&
        solver.owner(-1) == solver.owner(n - 1) && solver.owner(n) == solver.owner(0);
}

bool traffic(d::Result const &t, d::PeriodicPoisson const &solver, int n, int cycles) {
    if (t.poissonBytes != t.gravityBytes || t.poissonPackets != t.gravityPackets ||
        t.poissonCycles != size_t(cycles) ||
        t.poissonCells != (cycles ? size_t(solver.planeCount()) * n * n : 0)) {
        return false;
    }
    if (!cycles || !solver.planeCount()) {
        // A uniform source needs two ordered means and one norm. Only
        // nonfinal active slabs forward these partial sums.
        constexpr int bits = std::numeric_limits<double>::digits;
        constexpr int parts = (std::numeric_limits<long double>::digits + bits - 1) / bits;
        bool const forwards = solver.firstPlane() + solver.planeCount() < n;
        return t.poissonPackets == (forwards ? 3u : 0u) &&
            t.poissonBytes == (forwards ? sizeof(double) * (2 * (parts + 1) + 1) : 0);
    }
    // Every V-cycle exchanges at least the fine-level color passes.
    size_t const passes = cycles * (n == 2 ? 32 : 8);
    return t.poissonPackets >= passes &&
        t.poissonBytes >= passes * (n == 2 ? 2 : n * n) * sizeof(double);
}

bool matches(d::PeriodicPoisson const &solver, gravity::Solver const &reference, int n) {
    int const first = solver.firstPlane(), end = first + solver.planeCount();
    if (first == end) {
        return true;
    }
    // Both neighboring planes supply potential. Only interior cells have a force.
    for (int i = first - 1; i <= end; ++i) {
        for (int j = 0; j < n; ++j) {
            auto const row = reference.potentialRow((i + n) % n, j);
            if (!std::ranges::equal(solver.potentialRow(i, j), row)) {
                return false;
            }
            for (int k = 0; k < n; ++k) {
                if (solver.potential(i, j, k) != row[k] ||
                    (first <= i && i < end &&
                        solver.acceleration(i, j, k) != reference.acceleration(i, j, k))) {
                    return false;
                }
            }
        }
    }
    return true;
}

// A single non-dyadic patch on a worker. Locality zero has no leaves,
// but owns a slab. The middle gas cell and periodic clouds cross cuts.
struct Patch {
    amr::PatchBox<3> box{0, amr::Region<3>(3)};
    std::array<std::array<double, 27>, 1> density{};
    int baseWidth() const { return 3; }
    int maxLevel() const { return 0; }
    size_t size() const { return 1; }
    size_t owner(size_t) const { return 1; }
    size_t leafAt(amr::PointD<3>) const { return 0; }
    auto const &region(size_t) const { return box; }
    auto const &getDensity() const { return density; }
    auto const &state(size_t) const {
        if (d::rank() != 1) {
            throw std::logic_error("Access to a remote patch");
        }
        return *this;
    }
};

bool transfers() {
    constexpr int n = 8;
    Patch mesh;
    std::iota(mesh.density[0].begin(), mesh.density[0].end(), 1.);
    using dark_matter::Particle;
    std::array const particles{Particle{{0., 0.3, 0.99}, {}, .035},
        Particle{{.5, .99, .1}, {}, .25}, Particle{{.999, .3, .99}, {}, .001},
        Particle{{.26, .7, .4}, {}, .01}, Particle{{.73, .3, .7}, {}, .005}};
    bool const owner = d::rank() == 1;
    std::vector<d::Body> bodies;
    if (owner) {
        for (size_t i = 0; i < particles.size(); ++i) {
            bodies.push_back({i, particles[i]});
        }
    }
    d::ParticleBatch batch(bodies, 1., particles);
    d::PeriodicPoisson field(n, 1., 1.);
    d::SlabGas gas(mesh, field, n);
    d::SlabParticles clouds(field, n, 1.);
    d::Result traffic;
    auto const views = [](auto const &packets) {
        std::vector<std::span<double const>> in;
        for (auto const &packet : packets) {
            in.emplace_back(packet);
        }
        return in;
    };
    d::GravityBuffers out(d::sites());
    gas.pack(out);
    clouds.pack(batch, out);
    auto const queries = d::exchange(std::move(out));
    auto in = views(queries);
    auto rho = field.scalarSource();
    gas.deposit(in, rho);
    clouds.deposit(in, rho);

    // Brute-force intersection on the common 24^3 lattice.
    auto const visit = [&](auto const &apply) {
        forEach(mesh.box.box, [&](auto x) {
            auto const overlap = [](int a, int i) {
                return std::max(0, std::min(n * (a + 1), 3 * (i + 1)) - std::max(n * a, 3 * i));
            };
            forEach(amr::Region<3>(n), [&](auto y) {
                int const volume = overlap(x[0], y[0]) * overlap(x[1], y[1]) * overlap(x[2], y[2]);
                if (volume) {
                    apply(mesh.box.box.flatten(x), y[0], y[1], y[2], double(volume));
                }
            });
        });
    };
    gravity::Solver serial(n, 1., {.boundary = gravity::Boundary::periodic,
        .gravitationalConstant = 1., .tolerance = 1.e-11});
    auto all = serial.scalarSource();
    std::fill(all.begin(), all.end(), 0.);
    visit([&](size_t cell, int i, int j, int k, double volume) {
        all[(i * n + j) * n + k] += (mesh.density[0][cell] * (1. / 27)) * volume;
    });
    dark_matter::detail::deposit(particles, all, n, 1.);
    bool equal = std::ranges::equal(rho, all.subspan(field.firstPlane() * n * n, rho.size()));
    serial.solve(all);
    field.solve(traffic);
    std::vector<double> leaf(owner ? 4 * 27 : 0), force(3 * bodies.size());
    d::GravityBuffers answers(d::sites());
    gas.sample(answers, {}, false, traffic, leaf);
    clouds.sample(in, {}, false, answers, traffic);
    auto const replies = d::exchange(std::move(answers));
    auto received = views(replies);
    gas.unpack(received, leaf, false);
    clouds.unpack(batch, received, force, mesh, traffic, [](auto, double) {});
    for (auto v : received) {
        equal &= v.empty();
    }
    if (!d::rank()) {
        double energy = 0;
        batch.balance({}, force, energy);
        dark_matter::detail::Cloud const cloud(n, 1.);
        equal &= energy == dark_matter::detail::potentialEnergy(particles, cloud, serial);
        // Every binding here was delivered from a remote particle owner.
        std::vector<double> bindings;
        std::move(batch).bindings(bindings);
        if (bindings.size() != particles.size()) return false;
        for (size_t a = 0; a < particles.size(); ++a) {
            double phi = 0;
            cloud.visit(particles[a].position, [&](int i, int j, int k, double w) {
                phi += w * serial.potential(i, j, k);
            });
            equal &= bindings[a] == .5 * particles[a].mass * phi;
        }
    }
    if (owner) {
        std::vector<double> expected(leaf.size());
        visit([&](size_t cell, int i, int j, int k, double volume) {
            double const w = volume / (n * n * n);
            auto const g = serial.acceleration(i, j, k);
            for (int axis = 0; axis < 3; ++axis) {
                expected[3 * cell + axis] += w * g[axis];
            }
            expected[81 + cell] += w * serial.potential(i, j, k);
        });
        equal &= expected == leaf;
        dark_matter::detail::Cloud const cloud(n, 1.);
        for (size_t a = 0; a < particles.size(); ++a) {
            auto const g = cloud.acceleration(serial, particles[a].position);
            equal &= std::equal(g.begin(), g.end(), force.begin() + 3 * a);
        }
    }
    return equal;
}

// An HPX task can resume on a different OS thread after a halo wait.
// Exception flags belong to the worker, so visit the entire local pool
// both before and after sampling, including the worker we started on.
enum class Flags { clear, inject, raised, clean };

bool workerFlags(Flags operation) {
    auto const count = hpx::this_thread::get_pool()->get_os_thread_count();
    bool ok = true;
    for (size_t worker = 0; worker < count; ++worker) {
        hpx::launch::async_policy const policy(hpx::threads::thread_priority::bound,
            hpx::threads::thread_stacksize::default_,
            hpx::threads::thread_schedule_hint(static_cast<std::int16_t>(worker)));
        ok &= hpx::async(policy, [worker, operation] {
            if (hpx::get_local_worker_thread_num() != worker)
                return false;
            constexpr int mask = FE_INVALID | FE_OVERFLOW;
            if (operation == Flags::clear)
                return std::feclearexcept(FE_ALL_EXCEPT) == 0;
            if (operation == Flags::inject)
                return std::feraiseexcept(mask) == 0;
            return std::fetestexcept(mask) == (operation == Flags::raised ? mask : 0);
        }).get();
    }
    return ok;
}

// A sheet on the periodic cut gives equal and opposite face forces.
// At G=1e308 even the *weighted* left prefix exceeds DBL_MAX. The
// final force at the cut and at the two flanking probes still fits.
bool splitForces(gravity::Method method) {
    constexpr int n = 4;
    constexpr double length = .5, h = length / n;
    d::PeriodicPoisson field(n, length, 1.e308, 0, false, method);
    d::Result traffic{};
    d::SlabParticles clouds(field, n, length);
    auto const views = [](auto const &packets) {
        std::vector<std::span<double const>> in;
        for (auto const &packet : packets)
            in.emplace_back(packet);
        return in;
    };
    d::GravityBuffers sources(d::sites());
    if (!d::rank()) {
        for (int j = 0; j < n; ++j)
            for (int k = 0; k < n; ++k)
                clouds.pack(j * n + k, {{0., j * h, k * h}, {}, 1. / 16}, sources);
    }
    auto const deposits = d::exchange(std::move(sources));
    auto rho = field.scalarSource();
    std::fill(rho.begin(), rho.end(), 0.);
    clouds.deposit(views(deposits), rho);
    field.solve(traffic);

    // Build an independent wide reference from the actual solved potential.
    d::GravityBuffers rows(d::sites());
    for (int i = field.firstPlane(); i < field.firstPlane() + field.planeCount(); ++i)
        for (int j = 0; j < n; ++j) {
            auto const row = field.potentialRow(i, j);
            rows[0].insert(rows[0].end(), row.begin(), row.end());
        }
    std::vector<double> phi;
    for (auto const &packet : d::exchange(std::move(rows)))
        phi.insert(phi.end(), packet.begin(), packet.end());
    std::array const positions{0., h / 16, length - h / 16};
    d::GravityBuffers queries(d::sites());
    if (!d::rank())
        for (size_t i = 0; i < positions.size(); ++i)
            clouds.pack(i, {{positions[i], 0., 0.}, {}, 1.}, queries);
    auto const packets = d::exchange(std::move(queries));
    auto const in = views(packets);
    bool ok = true;
    bool const sends = d::rank() == field.owner(n - 1);
    amr::gravity_work::FieldWork previous;
    previous.save(field, n, std::vector<dark_matter::Particle>{}, true);
    for (int repeat = 0; repeat < 2; ++repeat) {
        d::GravityBuffers replies(d::sites());
        d::Result sample{};
        ok &= workerFlags(Flags::clear);
        clouds.sample(in, previous, true, replies, sample);
        ok &= sample.gravityPackets == size_t(sends);
        ok &= workerFlags(Flags::clean);
        auto const answers = d::exchange(std::move(replies));
        if (d::rank()) continue;
        auto const &values = answers[field.owner(0)];
        if (values.size() != 5 * positions.size() || phi.size() != n * n * n) {
            ok = false;
            continue;
        }
        dark_matter::detail::Cloud const cloud(n, length);
        for (size_t p = 0; p < positions.size(); ++p) {
            std::array<long double, 3> expected{};
            long double potential = 0;
            cloud.visit({positions[p], 0., 0.}, [&](int i, int j, int k, double w) {
                potential += static_cast<long double>(w) * phi[(i * n + j) * n + k];
                for (int axis = 0; axis < 3; ++axis) {
                    auto const at = [&](int shift) {
                        std::array index{i, j, k};
                        index[axis] = (index[axis] + shift + n) % n;
                        return static_cast<long double>(phi[(index[0] * n + index[1]) * n + index[2]]);
                    };
                    expected[axis] += w * ((at(-1) - at(1)) / (2 * h));
                }
            });
            // The saved and current fields are equal, so the midpoint
            // must reproduce the same interpolated potential.
            ok &= std::isfinite(values[5 * p + 3]) && values[5 * p + 3] == double(potential);
            ok &= values[5 * p + 4] == values[5 * p + 3];
            for (int axis = 0; axis < 3; ++axis) {
                double const actual = values[5 * p + axis];
                ok &= std::isfinite(actual) && actual == double(expected[axis]);
            }
        }
    }
    // A zero-source reuse must restore the ordinary one-double prefix.
    rho = field.scalarSource();
    std::fill(rho.begin(), rho.end(), 0.);
    field.solve(traffic);
    d::GravityBuffers replies(d::sites());
    d::Result sample{};
    clouds.sample(in, {}, false, replies, sample);
    return ok && sample.gravityPackets == size_t(sends) &&
        sample.gravityBytes == (sends ? positions.size() * sizeof(double) : 0);
}

// Multiple live solves must keep independent sequence spaces when
// one instance takes the zero-source shortcut.
bool alternating() {
    constexpr int width = 8;
    d::PeriodicPoisson a(width, 1., 1.), b(width, 1., 1.);
    auto solve = [&](d::PeriodicPoisson &field, int source) {
        auto density = field.scalarSource();
        std::fill(density.begin(), density.end(), 0.);
        if (source >= field.firstPlane() && source < field.firstPlane() + field.planeCount())
            density[(source - field.firstPlane()) * width * width] = 1.;
        d::Result report;
        return field.solve(report);
    };
    auto const first = solve(a, 0);
    auto const local = a.potentialSlab();
    std::vector<double> values(local.begin(), local.end());
    auto const other = solve(b, width - 1);
    auto const zero = solve(a, -1);
    auto const repeat = solve(b, 0);
    auto const final = solve(a, 0);
    return zero == 0 && other <= 1.e-11 && first == repeat && first == final &&
        std::ranges::equal(a.potentialSlab(), values) && std::ranges::equal(b.potentialSlab(), values);
}

// Alternate between direct two-site sums and a root-only finish. Extra
// sites own no patches but must prepare and receive the same correction.
int orderedMoments() {
    struct Layout {
        size_t me;
        bool idleRoot;
        size_t size() const { return 7; }
        size_t owner(size_t p) const { return idleRoot ? 1 : p % 2; }
        bool owns(size_t p) const { return owner(p) == me; }
    };
    constexpr std::array values{0x1p70, 1., -0x1p70, 5., 0x1p54, 1., -0x1p54};
    auto const expected = std::accumulate(values.begin(), values.end(), 0.L);
    int failures = 0;
    for (bool idleRoot : {false, true}) {
        Layout const mesh{d::rank(), idleRoot};
        auto const direct = d::sumPatches<double, 1>(mesh, d::sites(),
            [&](size_t p) { return std::array{values[p]}; }, [](size_t) {});
        failures += direct[0] != std::accumulate(values.begin(), values.end(), 0.);
        for (bool reject : {true, false}) {
            std::vector<double> rows;
            for (size_t p = 0; p < mesh.size(); ++p) {
                if (mesh.owns(p)) rows.insert(rows.end(), {values[p], double(p)});
            }
            size_t const sent = rows.size() * sizeof(double);
            size_t bytes = 0, packets = 0;
            bool prepared = false;
            auto const prepare = [&](auto const &total) {
                prepared = true;
                failures += total[0] != (mesh.me ? 0.L : expected);
                failures += total[1] != (mesh.me ? 0.L : 21.L);
            };
            struct Retry {};
            auto const finish = [&](auto const &total) {
                failures += mesh.me != 0 || !prepared;
                if (reject) throw Retry{};
                return std::array{double(total[0] + total[1])};
            };
            try {
                auto const result = d::sumGravityPatches<2>(mesh, d::sites(), std::move(rows),
                    [&](size_t n) { bytes += n; ++packets; }, finish, prepare);
                failures += reject || result[0] != double(expected + 21);
            } catch (Retry const &) {
                failures += !reject || mesh.me != 0;
            } catch (std::runtime_error const &) {
                failures += !reject || mesh.me == 0;
            }
            failures += !prepared;
            size_t const replies = reject ? 0 : d::sites() - 1;
            failures += bytes != (mesh.me ? sent : replies * sizeof(double));
            failures += packets != (mesh.me ? size_t(sent != 0) : replies);
        }
    }
    return failures;
}

int verify() {
    int failures = 0;
    if (d::sites() < 2) {
        return 1;
    }
    failures += orderedMoments();
    // A separate bound task on every worker must observe the injected
    // flags. The clean check must reject them until explicitly cleared.
    if (!workerFlags(Flags::inject) || !workerFlags(Flags::raised) || workerFlags(Flags::clean)) {
        std::fprintf(stderr, "Worker floating-point flag control failed on site %zu\n", d::rank());
        ++failures;
    }
    if (!splitForces(gravity::Method::multigrid)) {
        std::fprintf(stderr, "Multigrid split force failed on site %zu\n", d::rank());
        ++failures;
    }
#ifdef OCTOII_DISTRIBUTED_GRAVITY
    if (!splitForces(gravity::Method::fft)) {
        std::fprintf(stderr, "FFT split force failed on site %zu\n", d::rank());
        ++failures;
    }
#endif
    if (!alternating()) {
        std::fprintf(stderr, "Interleaved Poisson solves disagree on site %zu\n", d::rank());
        ++failures;
    }
    if (!transfers()) {
        std::fprintf(stderr, "Deposit or force mismatch on site %zu\n", d::rank());
        ++failures;
    }
    for (int cycles : {0, 24}) {
        // Width 64 exercises adjoint restriction with distributed coarse
        // grids and a subsequent transition to a single coarse owner.
        for (int n : {2, 4, 8, 16, 32, 64}) {
            d::PeriodicPoisson solver(n, 2.75, 0.75, cycles);
            if (d::maximum({double(!layout(solver, n)), 0, 0, 0})[0]) {
                std::fprintf(stderr, "Invalid distributed slab layout at n=%d\n", n);
                return 1;
            }
            auto local = solver.scalarSource();
            // A bad source on a remote slab must reject the solve on all workers.
            if (d::rank() == 1) {
                local.front() = std::numeric_limits<double>::quiet_NaN();
            }
            d::Result rejected;
            try {
                solver.solve(rejected);
                ++failures;
            } catch (std::invalid_argument const &) {
            }
            // Only this test allocates a serial reference on every locality.
            gravity::Solver serial(n, 2.75, {.boundary = gravity::Boundary::periodic,
                .gravitationalConstant = 0.75, .tolerance = 1.e-11, .symmetricCycles = cycles});
            for (int pass : {1, 0, 2}) {
                auto all = serial.scalarSource();
                // A partial sum can exceed double range even for a finite uniform mean.
                constexpr bool wide = std::numeric_limits<long double>::max_exponent >
                    std::numeric_limits<double>::max_exponent;
                double const base = !pass && wide ? 0x1p1022 : 1.;
                for (size_t i = 0; i < all.size(); ++i) {
                    all[i] = base + 0.125 * pass * std::sin((i + 1.) * 0.1234);
                }
                all.front() += 10 * pass;
                all.back() += 0.5 * pass;
                double const mean = double(std::accumulate(all.begin(), all.end(), 0.L) / all.size());
                std::copy_n(all.begin() + solver.firstPlane() * n * n, local.size(), local.begin());
                auto const expected = serial.solve(all).final;
                d::Result t;
                double const residual = solver.solve(t);
                if (residual != expected.relativeResidual || solver.background() != mean ||
                    !traffic(t, solver, n, expected.cycles) || !matches(solver, serial, n)) {
                    std::fprintf(stderr, "Slab mismatch on site %zu at n=%d cycles=%d pass=%d\n",
                        d::rank(), n, cycles, pass);
                    ++failures;
                }
            }
        }
    }
    return failures;
}

}    // namespace slabs

HPX_PLAIN_ACTION(slabs::verify, verifySlabs_action);

int hpx_main(int, char **) {
    std::vector<hpx::future<int>> checks;
    for (auto const &id : hpx::find_all_localities()) {
        checks.push_back(hpx::async<verifySlabs_action>(id));
    }
    int failures = 0;
    for (auto &check : checks) {
        failures += check.get();
    }
    std::printf("HPX slab checks on %zu localities, failures %d\n", checks.size(), failures);
    hpx::finalize();
    return failures ? 1 : 0;
}

int main(int argc, char **argv) {
    hpx::init_params params;
    params.cfg = {"hpx.stacks.small_size=1048576"};
    return hpx::init(argc, argv, params);
}
