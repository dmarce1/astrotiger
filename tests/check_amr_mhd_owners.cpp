// Only this small test keeps a complete serial oracle alongside the solver.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <stdexcept>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>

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

// Check the electric line integral over a complete step as the change in A.
// On a mixed face, prolong the change in the full coarse polynomial onto
// each child before comparing both endpoints of every tangential trace.
template <int D, int N>
double circulation(amr::MHD<D, N> const &grid, typename amr::MHD<D, N>::Potentials const &before,
    typename amr::MHD<D, N>::Layout const &layout, std::vector<size_t> const &owners) {
    using Basis = amr::PotentialBasis<D, N>;
    auto const change = [&](amr::Cell c) {
        auto delta = grid.potential(c.patch)[c.index];
        for (size_t i = 0; i < delta.size(); ++i)
            delta[i] -= before[c.patch][c.index][i];
        return delta;
    };
    int const r = amr::refinementRatio();
    std::vector<typename Basis::ChildMap> maps;
    if (r != 2)
        for (int i = 0; i < r; ++i)
            maps.emplace_back(i, r);
    amr::ExchangePlanD<D> plan(layout, grid.baseWidth(),
        amr::validateLayout(layout, grid.baseWidth(), grid.maxLevel()), false);
    double error = 0, scale = 0;
    for (auto const &f : plan.interfaces) {
        if (d::sites() > 1 && owners[f.left.patch] == owners[f.right.patch])
            continue;
        bool const left = grid.region(f.left.patch).level <= grid.region(f.right.patch).level;
        int const i = f.axis;
        auto coarse = change(left ? f.left : f.right);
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

template <int D, int N>
size_t run(bool ct, bool ader, bool subcycle, int ratio, bool weno = false) {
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
        auto const owners = d::partition<D>(layout, 2, d::sites(), subcycle && !(ct && ader));
        for (size_t p = 0; p < old.size(); ++p)
            for (size_t q = 0; q < layout.size(); ++q)
                if (old[p].level == layout[q].level && prior[p] != owners[q])
                    moved += intersection(old[p].box, layout[q].box).volume();
        old = layout;
        prior = owners;
        require(serial.regrid(layout) && actual.regrid(layout) && serial.coarseFineFaces(), "regrid");
        compare(serial, actual);
        typename Mesh::Potentials before;
        if (ct)
            for (size_t p = 0; p < serial.size(); ++p)
                before.push_back(serial.potential(p));
        typename Mesh::CTChecks a, b;
        bool const audit = ct && subcycle;
        globalOptions.amr.distributed = false;
        double const end = time + 1.e-5;
        double const dt = serial.advance(time, end, method, audit ? &a : nullptr);
        globalOptions.amr.distributed = true;
        require(actual.advance(time, end, method, audit ? &b : nullptr) == dt &&
            actual.lastCellUpdates() == serial.lastCellUpdates() &&
            actual.lastFineSteps() == serial.lastFineSteps(), "clock or updates");
        time += dt;
        compare(serial, actual);
        auto const check = [](auto const &x, auto const &y) {
            require(y.count && y.count == x.count && y.divergence == x.divergence &&
                y.jump == x.jump && y.coarseFineJump == x.coarseFineJump &&
                y.divergence < 2.e-12 && y.jump < 2.e-12, "CT substeps");
        };
        if (audit) {
            check(a.stages, b.stages);
            check(a.intermediate, b.intermediate);
            check(a.closing, b.closing);
        }
        double const edge = ct ? circulation(actual, before, layout, owners) : 0;
        auto const t = actual.lastTraffic();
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
                    "div=%.6g jump=%.6g edge=%.6g\n",
            d::sites(), D, N, ct ? "ct" : "glm", ader ? "ader" : "rk",
            subcycle ? "sub" : "sync", weno ? "weno" : "modal", ratio, actual.cells(), moved, t.faces, t.donors, t.plans,
            t.bytes, t.buffers, b.intermediate.count, b.intermediate.divergence,
            b.intermediate.jump, edge);
    }
    return moved;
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

}    // namespace

int main(int argc, char **argv) {
    hpx::init_params params;
    params.cfg = {"hpx.stacks.small_size=2097152"};
    return hpx::init([](int, char **) {
        int status = 0;
        try {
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
                }
                require(d::sites() == 1 || moved, "no owner migration");
            }
        } catch (std::exception const &error) {
            std::fprintf(stderr, "MHD owners failed %s\n", error.what());
            status = 1;
        }
        hpx::finalize();
        return status;
    }, argc, argv, params);
}
