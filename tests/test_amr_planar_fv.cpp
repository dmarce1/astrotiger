// Uniform controls compare all five fields against the native planar FV1 solver.
#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>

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
    fv::Mesh<State> mesh(width, amr::planar::layout(width, name));
    auto const visit = [&](auto const& fn) {
        for (int p = 0; p < int(mesh.layout.size()); ++p) {
            if (!mesh.part.owns(p)) continue;
            auto const& box = mesh.layout[p].box;
            forEach(box, [&](auto const& x) {
                fn(mesh.cells[p][box.flatten(x)], native.cells[d.index(x[0], x[1])]);
            });
        }
    };
    visit([](auto& u, auto const& q) { u = q; });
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
    require(step.advance(0, 1.e-5) == 1.e-5, "retry failed");
    for (auto const& b : step.boundaries) ok &= b.total[b.axis] > 0 && !b.total[2] && !b.total[3];
    require(ok, "retry lost boundary flux");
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
    nativeNoh();
    a.levels = 1;
    failure();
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
