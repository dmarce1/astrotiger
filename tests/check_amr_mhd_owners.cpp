// Only this small test keeps a complete serial oracle alongside the solver.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <H5Cpp.h>
#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>

#include "amr_io.hpp"
#include "amr_mhd.hpp"
#include "amr_ownership.hpp"
#include "amr_partition.hpp"
#include "amr_workers.hpp"
#include "mhd_problems.hpp"

namespace mhd_owners {

void options(bool ct, bool ader, int ratio, bool limited, bool weno) {
    globalOptions.hydro.reconstruction = weno ? "weno" : "modal";
    globalOptions.hydro.mhdCleaning = ct ? MhdCleaning::ct : MhdCleaning::glm;
    globalOptions.hydro.integrator = ader ? "ader" : "rk";
    globalOptions.hydro.mhdSolver = limited ? RiemannSolver::hll : RiemannSolver::hlld;
    globalOptions.amr.ratio = ratio;
}

}    // namespace mhd_owners

HPX_PLAIN_ACTION(mhd_owners::options, mhdOwnerOptions_action);

namespace {

namespace d = amr::distributed;

void require(bool condition, char const *what) {
    if (!condition)
        throw std::runtime_error(what);
}

template <int D>
auto hierarchy(bool nested) {
    std::vector<amr::PatchBox<D>> layout;
    amr::Region<D> box(4);
    for (int l = 0; l <= int(nested); ++l) {
        amr::PointD<D> lo{}, hi;
        if (nested)
            lo.fill(l ? amr::refinementRatio() + 1 : 1);
        hi.fill(lo[0] + 2);
        amr::Region<D> const inner(lo, hi);
        for (auto const &part : amr::subtract(box, inner))
            layout.push_back({l, part});
        box = amr::refine(inner);
    }
    layout.push_back({nested ? 2 : 1, box});
    return layout;
}

template <class Mesh>
void compare(Mesh const &serial, Mesh const &actual) {
    require(actual.size() == serial.size() && actual.totals() == serial.totals(), "totals");
    for (size_t p = 0; p < serial.size(); ++p) {
        auto const &u = serial.state(p);
        for (size_t f = 0; f < u.size(); ++f)
            for (size_t m = 0; m < u[f].size(); ++m) {
                auto const &row = u[f][m];
                auto const &other = actual.state(p)[f][m];
                require(row.size() == other.size() &&
                    !std::memcmp(std::begin(row), std::begin(other), row.size() * sizeof(double)),
                    "fluid mode mismatch");
            }
        if (serial.useCT()) {
            auto const &a = serial.potential(p);
            auto const &b = actual.potential(p);
            require(a.size() == b.size() &&
                !std::memcmp(a.data(), b.data(), a.size() * sizeof(a.front())), "potential mismatch");
        }
    }
}

// Check instantaneous electric lines after each stage, then the electric
// line integral over the complete step as the change in A.
// On a mixed face, prolong the change in the full coarse polynomial onto
// each child before comparing both endpoints of every tangential trace.
template <int D, int N>
double circulation(amr::MHD<D, N> const &grid, typename amr::MHD<D, N>::Layout const &layout,
    std::vector<size_t> const &owners, auto const &change, auto const &inspect,
    bool acrossOwners = d::sites() > 1) {
    using Basis = amr::PotentialBasis<D, N>;
    int const r = amr::refinementRatio();
    std::vector<typename Basis::ChildMap> maps;
    if (r != 2)
        for (int i = 0; i < r; ++i)
            maps.emplace_back(i, r);
    amr::ExchangePlanD<D> plan(layout, grid.baseWidth(),
        amr::validateLayout(layout, grid.baseWidth(), grid.maxLevel()), false);
    double error = 0, scale = 0;
    for (auto const &f : plan.interfaces) {
        if (acrossOwners && owners[f.left.patch] == owners[f.right.patch])
            continue;
        bool const left = grid.region(f.left.patch).level <= grid.region(f.right.patch).level;
        int const i = f.axis;
        auto const base = change(left ? f.left : f.right);
        auto coarse = base;
        auto const fine = change(left ? f.right : f.left);
        if (f.half >= 0) {
            int const step = amr::refinementPower(i);
            int const child = f.half % step + step * ((left ? r - 1 : 0) + r * (f.half / step));
            coarse = Basis::prolong(coarse, child, maps);
        }
        for (int j = 0; j < D; ++j) {
            if (i == j)
                continue;
            for (int m : {0, N})
                for (int k = 0; k < Basis::depth; ++k) {
                    auto const slot = [&](int side) {
                        return i < j ? Basis::index(i, j, side, m, k) :
                                       Basis::index(j, i, m, side, k);
                    };
                    inspect(base[slot(left ? N : 0)], fine[slot(left ? 0 : N)]);
                    double const value = coarse[slot(left ? N : 0)];
                    double const other = fine[slot(left ? 0 : N)];
                    require(std::isfinite(value) && std::isfinite(other), "nonfinite shared edge");
                    error = std::max(error, std::abs(value - other));
                    scale = std::max(scale, std::abs(value));
                }
        }
    }
    require(scale > 0 && error < 2.e-12, "edge circulation");
    return error;
}

// Count fused sums from patch extents alone, independently of the
// four-quadrant map, periodic wrapping and the imported mortar donors.
template <int D, int N>
size_t interiors(amr::MHD<D, N> const &grid, std::vector<size_t> const &owners,
    bool ader, bool subcycle) {
    size_t total = 0;
    for (size_t p = 0; p < grid.size(); ++p) {
        if (!owners[p])
            continue;
        auto const &[l, box] = grid.region(p);
        int const stages = ader ? grid.lastFineSteps() : N * (subcycle ? amr::refinementPower(l) : 1);
        for (int i = 0; i < D; ++i)
            for (int j = i + 1; j < D; ++j) {
                size_t n = stages;
                for (int k = 0; k < D; ++k)
                    n *= box.span(k) - (k == i || k == j);
                total += n;
            }
    }
    return total;
}

template <int D, int N>
size_t run(bool ct, bool ader, bool subcycle, int ratio, bool weno = false, bool reverse = false) {
    using Mesh = amr::MHD<D, N>;
    for (size_t i = 1; i < d::sites(); ++i)
        hpx::async<mhdOwnerOptions_action>(d::workerTargets()[i], ct, ader, ratio, N == 2, weno).get();
    mhd_owners::options(ct, ader, ratio, N == 2, weno);
    auto const method = subcycle ? amr::TimeStepping::subcycle : amr::TimeStepping::synchronized;
    Mesh serial(4, 2);
    if constexpr (N == 2) {
        serial.initialize(mhd::orszagTang, mhd::orszagTangPotential, {}, true);
    } else {
        serial.initialize([](auto const &x) {
            if constexpr (D == 2)
                return mhd::alfvenWave(x);
            else
                return mhd::alfvenWave3D(x);
        }, [](auto const &x) { return mhd::alfvenPotential(x); }, mhd::alfvenBackground<D>);
    }
    auto actual = serial;
    typename Mesh::Layout old;
    std::vector<size_t> prior;
    size_t moved = 0;
    double time = 0;
    for (bool nested : {false, true}) {
        auto layout = hierarchy<D>(nested);
        auto owners = d::partition<D>(layout, 2, d::sites(), subcycle && !(ct && ader));
        if (reverse)
            for (auto &peer : owners)
                peer = d::sites() - 1 - peer;
        for (size_t p = 0; p < old.size(); ++p)
            for (size_t q = 0; q < layout.size(); ++q)
                if (old[p].level == layout[q].level && prior[p] != owners[q])
                    moved += intersection(old[p].box, layout[q].box).volume();
        old = layout;
        prior = owners;
        require(serial.regrid(layout) && actual.regrid(layout) && serial.coarseFineFaces(), "regrid");
        // GLM has no edge packets to witness a coarse-fine cut. Check the
        // actual face partition in addition to the owner work counters.
        if (D == 3 && weno && !ct && d::sites() > 1) {
            amr::ExchangePlanD<D> const plan(layout, actual.baseWidth(),
                amr::validateLayout(layout, actual.baseWidth(), actual.maxLevel()), false);
            require(std::any_of(plan.interfaces.begin(), plan.interfaces.end(), [&](auto const &f) {
                return f.half >= 0 && owners[f.left.patch] != owners[f.right.patch];
            }), "no remote mixed WENO face");
        }
        compare(serial, actual);
        typename Mesh::Potentials before;
        if (ct)
            for (size_t p = 0; p < serial.size(); ++p)
                before.push_back(serial.potential(p));
        typename Mesh::CTChecks a, b;
        bool const audit = ct && subcycle;
        if (reverse)
            b.owners = owners;
        // Keep only the two incident endpoint coefficients, before
        // prolongation. Compare every shared value, including signed zero.
        std::vector<std::array<double, 2>> reference;
        size_t measured = 0, cursor = 0;
        double instant = 0;
        auto const instantaneous = [&](auto const &emf, auto const &inspect) {
            return circulation(actual, layout, owners,
                [&](amr::Cell c) { return emf[c.patch][c.index]; }, inspect);
        };
        a.inspectElectric = [&](auto const &emf) {
            instantaneous(emf, [&](double x, double y) { reference.push_back({x, y}); });
        };
        b.inspectElectric = [&](auto const &emf) {
            ++measured;
            double const error = instantaneous(emf, [&](double x, double y) {
                std::array<double, 2> const values{x, y};
                require(cursor < reference.size() && !std::memcmp(values.data(),
                    reference[cursor].data(), 2 * sizeof(double)), "stage coefficient mismatch");
                ++cursor;
            });
            instant = std::max(instant, error);
        };
        auto const initial = serial.totals();
        globalOptions.amr.distributed = false;
        double const end = time + 1.e-5;
        double const dt = serial.advance(time, end, method, audit ? &a : nullptr);
        globalOptions.amr.distributed = true;
        require(actual.advance(time, end, method, audit ? &b : nullptr) == dt &&
            actual.lastCellUpdates() == serial.lastCellUpdates() &&
            actual.lastFineSteps() == serial.lastFineSteps(), "clock or updates");
        time += dt;
        compare(serial, actual);
        double drift = 0;
        auto const totals = actual.totals();
        for (size_t f = 0; f < totals.size(); ++f) {
            require(std::abs(initial[f] - totals[f]) < 2.e-12, "conservation");
            drift = std::max(drift, std::abs(initial[f] - totals[f]));
        }
        double const divergence = ct ? actual.maxMagneticDivergence() : 0;
        double const jump = ct ? actual.maxNormalJump() : 0;
        require(divergence < 2.e-12 && jump < 2.e-12, "final CT constraint");
        auto const check = [](auto const &x, auto const &y) {
            require(y.count && y.count == x.count && y.divergence == x.divergence &&
                y.jump == x.jump && y.coarseFineJump == x.coarseFineJump &&
                y.divergence < 2.e-12 && y.jump < 2.e-12, "CT substeps");
        };
        if (audit) {
            check(a.stages, b.stages);
            check(a.intermediate, b.intermediate);
            check(a.closing, b.closing);
            require(measured == a.stages.count && cursor && cursor == reference.size(),
                "missing circulation stage");
        }
        auto const change = [&](amr::Cell c) {
            auto delta = actual.potential(c.patch)[c.index];
            for (size_t i = 0; i < delta.size(); ++i)
                delta[i] -= before[c.patch][c.index][i];
            return delta;
        };
        double const edge = ct ?
            circulation(actual, layout, owners, change, [](double, double) {}) : 0;
        auto const t = actual.lastTraffic();
        if (!ct || d::sites() == 1) {
            require(!t.edgeBytes && !t.edgeBuffers && !t.interiorEdges && !t.boundaryEdges,
                "unexpected edge traffic");
        } else {
            require(t.interiorEdges == interiors(actual, owners, ader, subcycle), "interior count");
            // Reversing a cut can put just the fine rectangle on the peer.
            // Its interior sums travel in the patch response. The coarse
            // owner computes every shared line when both levels are active.
            require((t.interiorEdges || t.boundaryEdges) &&
                bool(t.boundaryEdges) == bool(t.edgeBytes) &&
                bool(t.edgeBuffers) == bool(t.edgeBytes) &&
                t.crossMixedEdges <= t.mixedEdges && t.crossMixedEdges <= t.crossEdges,
                "incorrect owner edge work");
            if (!reverse || !ader)
                require(t.crossMixedEdges, "no remote mixed edge");
            if constexpr (D == 2)
                require(t.edgeBytes == t.boundaryEdges * 5 * sizeof(double) +
                    (t.edgeBuffers / 2) * sizeof(int), "vertex payload");
        }
        if (d::sites() > 1) {
            require(t.cells && t.faces && t.donors && t.plans && t.plans <= t.buffers / 2,
                "missing owner work");
            if (!subcycle || (ct && ader))
                require(t.plans == d::sites() - 1, "resent fixed geometry");
        } else {
            require(!t.cells && !t.faces && !t.bytes && !t.buffers, "serial traffic");
        }
        std::printf("PASS sites=%zu D%dN%d %s %s %s %s r%d cells=%zu moved=%zu faces=%zu "
                    "donors=%zu plans=%zu bytes=%zu buffers=%zu intermediate=%zu "
                    "div=%.6g jump=%.6g edge=%.6g drift=%.6g reverse=%d interior=%zu "
                    "boundary=%zu mixed=%zu cross=%zu crossMixed=%zu edgeBytes=%zu "
                    "edgeBuffers=%zu stages=%zu closing=%zu cf=%.6g finalDiv=%.6g finalJump=%.6g instant=%.6g coeffs=%zu\n",
            d::sites(), D, N, ct ? "ct" : "glm", ader ? "ader" : "rk",
            subcycle ? "sub" : "sync", weno ? "weno" : "modal", ratio, actual.cells(), moved,
            t.faces, t.donors, t.plans, t.bytes, t.buffers, b.intermediate.count, b.intermediate.divergence,
            b.intermediate.jump, edge, drift, reverse, t.interiorEdges, t.boundaryEdges,
            t.mixedEdges, t.crossEdges, t.crossMixedEdges, t.edgeBytes, t.edgeBuffers,
            b.stages.count, b.closing.count, b.intermediate.coarseFineJump, divergence, jump, instant, 2 * cursor);
    }
    return moved;
}

// An entire nested cut on the last owner puts periodic wraps there too.
// First poison a real request after an accepted fine tick. Then truncate
// a late reply. Check the physical retry and the hard-error rollback.
void rejection(bool ader) {
    using Grid = amr::MHD<2, 3>;
    constexpr auto sub = amr::TimeStepping::subcycle;
    for (size_t peer = 1; peer < d::sites(); ++peer)
        hpx::async<mhdOwnerOptions_action>(
            d::workerTargets()[peer], true, ader, 2, false, false).get();
    mhd_owners::options(true, ader, 2, false, false);
    Grid initial(4, 2);
    initial.initialize([](auto const &x) { return mhd::alfvenWave(x); },
        [](auto const &x) { return mhd::alfvenPotential(x); }, mhd::alfvenBackground<2>);
    require(initial.regrid(hierarchy<2>(true)), "rejection layout");
    auto expected = initial;
    globalOptions.amr.distributed = false;
    double const dt = expected.advance(0., 5.e-6, sub);
    require(dt == 5.e-6, "test interval");
    globalOptions.amr.distributed = true;
    auto actual = initial;
    std::vector<size_t> cut(initial.size(), d::sites() - 1);
    Grid::CTChecks audit;
    audit.owners = cut;
    size_t sent = 0, rejected = 0, vetoed = 0;
    audit.exchange = [&](auto jobs, auto &traffic) {
        require(!jobs.back().data.empty(), "missing last owner");
        ++sent;
        if (!rejected && audit.intermediate.count == 1) {
            rejected = sent;
            jobs.back().data.front() = std::numeric_limits<double>::quiet_NaN();
        }
        auto replies = d::electricBatches(std::move(jobs), traffic);
        vetoed += replies.back().empty();
        return replies;
    };
    require(actual.advance(0., 2 * dt, sub, &audit) == dt && vetoed == 1 &&
        rejected > 1 && sent == rejected + audit.stages.count, "remote veto retry");
    compare(expected, actual);
    require(actual.lastFineSteps() == expected.lastFineSteps() &&
        actual.lastCellUpdates() == expected.lastCellUpdates(), "retry counters");
    auto const traffic = actual.lastTraffic();
    // Each coarse/fine face pair contributes two fine corners that
    // belong to a hanging midpoint, not to a four-quadrant vertex.
    size_t const vertices = initial.cells() - initial.coarseFineFaces() / 4;
    require((!ader || traffic.boundaryEdges + traffic.interiorEdges == vertices * sent) &&
        !traffic.crossEdges && traffic.edgeBuffers == size_t(2 * sent), "duplicate edges");
    auto broken = initial;
    int count = 0;
    audit.exchange = [&](auto jobs, auto &t) {
        auto replies = d::electricBatches(std::move(jobs), t);
        if (++count == 3)
            replies.back().pop_back();
        return replies;
    };
    bool caught = false;
    try {
        broken.advance(0., dt, sub, &audit);
    } catch (std::runtime_error const &e) {
        caught = !std::strcmp(e.what(), "Incorrect MHD electric reply size");
    }
    require(caught && count == 3, "truncated reply");
    compare(initial, broken);
    require(broken.lastFineSteps() == initial.lastFineSteps() &&
        broken.lastCellUpdates() == initial.lastCellUpdates(), "hard rollback counters");
    auto accepted = initial;
    require(accepted.advance(0., dt) == dt && accepted.lastFineSteps() == 1,
        "prior synchronized step");
    auto exhausted = accepted;
    int refusals = 0;
    audit.exchange = [&](auto jobs, auto &t) {
        if (audit.stages.count == 2)
            jobs.back().data.front() = std::numeric_limits<double>::quiet_NaN();
        auto replies = d::electricBatches(std::move(jobs), t);
        refusals += replies.back().empty();
        return replies;
    };
    caught = false;
    try {
        exhausted.advance(dt, 2 * dt, sub, &audit);
    } catch (std::runtime_error const &e) {
        caught = !std::strcmp(e.what(), "No admissible patch MHD timestep");
    }
    require(caught && refusals == 12 && exhausted.lastFineSteps() == accepted.lastFineSteps() &&
        exhausted.lastCellUpdates() == accepted.lastCellUpdates(), "terminal rollback counters");
    compare(accepted, exhausted);
    std::ranges::fill(cut, 0);
    audit.exchange = {};
    require(broken.advance(0., dt, sub, &audit) == dt && !broken.lastTraffic().buffers,
        "traffic for idle peer");
    compare(expected, broken);
    // A prior audit cut must not escape into the next ordinary step.
    globalOptions.amr.distributed = false;
    double const next = expected.advance(dt, 2 * dt, sub);
    globalOptions.amr.distributed = true;
    require(broken.advance(dt, 2 * dt, sub) == next && broken.lastTraffic().crossMixedEdges,
        "ordinary cut not restored");
    compare(expected, broken);
    std::printf("PASS rejected=%zu %s stage=%zu retry=%.9g hardRollback=1 idle=1 "
                "vertices=%zu exhausted=%d counters=1\n",
        vetoed, ader ? "ader" : "rk", rejected, dt, vertices, refusals);
}

// Exercise the receiving endpoint independently of the console packer.
void invalidBatches() {
    mhd_owners::options(false, false, 2, true, false);
    using Grid = amr::MHD<2, 2>;
    auto const state = Grid::State::fromPrimitive(1., {}, 1., {});
    d::MagneticJob job{2, 2, 4, 1, 1, -1, 0., 1., {}, {0, 1, 1}, {}};
    constexpr size_t modes = kModeSize<2, 2>;
    for (int i = 0; i < 2; ++i)
        for (int f = 0; f < 9; ++f) {
            job.data.push_back(state[f]);
            job.data.insert(job.data.end(), modes - 1, 0.);
        }
    auto const reject = [](auto const &invalid) {
        try {
            Grid::remoteTerms(invalid);
        } catch (std::logic_error const &) {
            return;
        } catch (std::runtime_error const &) {
            return;
        }
        throw std::runtime_error("accepted invalid MHD mortar batch");
    };
    job.token = d::nextMeshToken();
    job.faces.push_back({0, 0, -1, 0, 0, -1});
    auto const reference = Grid::remoteTerms(job);
    require(reference.size() == 9 * (modes + kModeSize<1, 2>), "modal flux stride");
    reject(job);
    auto reuse = job;
    reuse.faces.clear();
    for (int i : {0, 1, 2, 3, 4, 5}) {
        auto bad = job;
        bad.token = d::nextMeshToken();
        bad.faces[0][i] = 99;
        reject(bad);
    }
    reject(reuse);
    job.token = d::nextMeshToken();
    require(Grid::remoteTerms(job) == reference, "changed plan");
    job.faces.clear();
    job.data.pop_back();
    reject(job);
    job.data.push_back(0.);
    job.data[12 * modes] = -1.;
    require(Grid::remoteTerms(job).empty(), "bad donor did not reject");
    job.data[12 * modes] = state[3];
    require(Grid::remoteTerms(job) == reference, "retry");
}

#include "amr_mhd_wave_restart.inc"

}    // namespace

int main(int argc, char **argv) {
    hpx::init_params params;
    params.cfg = {"hpx.stacks.small_size=2097152"};
    return hpx::init([](int count, char **args) {
        int status = 0;
        try {
            if (count == 2) {
                std::string phase(args[1]);
                bool const three = phase.starts_with("WaveThree");
                if (three)
                    phase.erase(4, 5);
                for (bool ader : {false, true})
                    wave::run(ader, phase, three ? 3 : 2);
                return hpx::finalize();
            }
            require(count == 1, "unexpected owner arguments");
            invalidBatches();
            for (bool ct : {true, false}) {
                size_t moved = 0;
                for (bool ader : {false, true}) {
                    for (bool subcycle : {true, false}) {
                        moved += run<2, 3>(ct, ader, subcycle, 2);
                        moved += run<3, 3>(ct, ader, subcycle, 2);
                    }
                    moved += run<2, 3>(ct, ader, true, 3);
                    moved += run<2, 2>(ct, ader, true, 2);
                    moved += run<2, 3>(ct, ader, true, 2, true);
                    size_t const migrated = run<3, 3>(ct, ader, true, 2, true);
                    require(d::sites() == 1 || migrated, "no 3D WENO owner migration");
                }
                require(d::sites() == 1 || moved, "no owner migration");
            }
            for (bool ader : {false, true})
                run<3, 3>(true, ader, true, 3);
            if (d::sites() > 1) {
                for (bool ader : {false, true}) {
                    run<2, 3>(true, ader, true, 2, false, true);
                    run<2, 3>(true, ader, true, 3, false, true);
                    run<3, 3>(true, ader, true, 2, false, true);
                    run<3, 3>(true, ader, true, 3, false, true);
                    rejection(ader);
                }
            }
        } catch (std::exception const &error) {
            std::fprintf(stderr, "MHD owners failed %s\n", error.what());
            status = 1;
        }
        hpx::finalize();
        return status;
    }, argc, argv, params);
}
