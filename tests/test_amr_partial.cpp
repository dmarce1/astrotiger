#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <span>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>

#include "amr_hydro.hpp"
#ifdef OCTOII_HELMHOLTZ
#include "chemistry.hpp"
#include "helmholtz_state.hpp"
#endif
#include "options.hpp"
#include "srhd_problems.hpp"

namespace {
template <class Mesh>
int compare(char const *name, amr::TimeStepping stepping, int species, bool automatic = false, bool shock = false) {
    static constexpr int D = Mesh::dimensions;
    using namespace amr::distributed;
    using State = Mesh::State;
    // Refine the periodic seam twice. Interleave ownership to hit mixed
    // volumes, diagonal-only donors and the union of requests across levels.
    auto const layout = amr::makeLayout<D>(8, {{amr::PointD<D>{}}, {amr::PointD<D>{}}},
        amr::LayoutMode::octree, 2);
    std::vector<size_t> owners(layout.size());
    for (size_t p = 0; p < layout.size(); ++p)
        owners[p] = (p + p / 5) % sites();
    Mesh reference(8, 2);
    reference.reset(layout);
    Mesh worker(8, 2, layout, owners);
    auto const initialize = [&](Mesh &mesh) {
        mesh.initialize([](auto const &x) {
            double const phase = 6.283185307179586 * (x[0] - x[1] + x[D - 1] * 0.5);
            double const rho = 1. + 0.12 * std::sin(phase);
            std::array<double, D> v{};
            v.fill(.125);
            if constexpr (Mesh::isSrhd || Mesh::isHelmholtz) {
                return State::fromPrimitive(rho, v, 1. + .05 * std::cos(phase));
            } else {
                State u;
                u.setDensity(rho);
                v.fill(rho * .125);
                u.setMomentum(v);
                double const e = 1.5 + .05 * std::cos(phase);
                u.setEnergy(e + D * .5 * rho * .125 * .125);
                u.setTau(u.entropyTracer(e));
                return u;
            }
        });
        if constexpr (Mesh::hasTracer) {
            // Keep the pressure jump on a patch boundary and the contact
            // along it. At their intersection the normal can be known on
            // just one of the two owners solving a transverse face.
            if (shock) {
                for (size_t p = 0; p < layout.size(); ++p) {
                    if (!mesh.owns(p)) continue;
                    auto &q = mesh.state(p);
                    auto const &box = layout[p].box;
                    int const mid = 4 << layout[p].level;
                    forEach(box, [&](auto const &x) {
                        State u;
                        double const rho = x[D - 1] < mid ? 1. : 2.;
                        double const e = x[0] < mid ? 1.5 : 6.;
                        u.setDensity(rho);
                        std::array<double, D> momentum{};
                        momentum[0] = rho * (x[0] < mid ? .25 : -.25);
                        u.setMomentum(momentum);
                        u.setEnergy(e + rho / 32.);
                        u.setTau(u.entropyTracer(e));
                        for (int f = 0; f < u.fieldCount(); ++f)
                            for (size_t m = 0; m < q[f].size(); ++m)
                                q[f][m][box.flatten(x)] = m ? 0. : u[f];
                    });
                }
            }
        }
        if (species > 0 && !automatic) {
            mesh.initializeSpecies(species, [](auto const &x, std::span<double> f) {
                f[0] = .1 + x[0] * .2;
                f[1] = .3 + x[1] * .2;
                f[2] = 1. - f[0] - f[1];
            });
        }
    };
    initialize(reference);
    initialize(worker);
    double error = 0.;
    auto const check = [&](double x, double y) {
        double const difference = std::abs(x - y);
        error = std::isfinite(difference) ? std::max(error, difference) : 1.e30;
    };
    check(reference.speciesCount(), species);
    check(worker.speciesCount(), species);
    std::vector<std::vector<double>> phi(layout.size());
    for (size_t p = 0; p < layout.size(); ++p)
        if (worker.owns(p)) phi[p].assign(layout[p].box.volume(), 1. + p);
    worker.exchangeGravityPotential(phi);
    worker.visitNeighbors([&](amr::Cell a, amr::Cell b) {
        for (auto c : {a, b}) check(phi[c.patch].at(c.index), 1. + c.patch);
    });
    double time = 0.;
    for (int step = 0; step < 2; ++step) {
        double const end = time + .0001;
        double const dt = reference.advance(time, end, stepping);
        check(worker.advance(time, end, stepping), dt);
        time += dt;
        for (size_t p = 0; p < layout.size(); ++p) {
            if (!worker.owns(p)) continue;
            auto const verify = [&](auto const &a, auto const &b) {
                check(a.size(), b.size());
                for (size_t i = 0; i < std::min(a.size(), b.size()); ++i) check(a[i], b[i]);
            };
            auto const &a = reference.state(p), &b = worker.state(p);
            for (size_t f = 0; f < a.size(); ++f)
                for (size_t m = 0; m < a[f].size(); ++m) verify(a[f][m], b[f][m]);
            size_t const values = species * layout[p].box.volume();
            check(worker.species(p).size(), values);
            check(worker.speciesModes(p).size(), values * (a[0].size() - 1));
            verify(reference.species(p), worker.species(p));
            verify(reference.speciesModes(p), worker.speciesModes(p));
        }
    }
    std::printf("%s %dD sub=%d sp=%d site=%zu bytes=%zu packets=%zu max=%.17g\n", name,
        D, stepping == amr::TimeStepping::subcycle, species, rank(), worker.payloadBytes(), worker.packets(), error);
    std::fflush(stdout);
    return error > 1.e-12;
}
}    // namespace

int checkPartial() {
    int errors = 0;
    for (auto mode : {amr::TimeStepping::synchronized, amr::TimeStepping::subcycle}) {
        errors += compare<amr::Hydro>("RK", mode, 3);
        errors += compare<amr::AderHydro>("ADER", mode, 3);
        auto const reconstruction = globalOptions.hydro.reconstruction;
        for (auto method : {"modal", "weno"}) {
            globalOptions.hydro.reconstruction = method;
            errors += compare<amr::Hydro>("RK-shock", mode, 0, false, true);
            errors += compare<amr::AderHydro>("ADER-shock", mode, 0, false, true);
            if (mode == amr::TimeStepping::subcycle) {
                errors += compare<amr::Hydro3D>("RK-shock", mode, 0, false, true);
                errors += compare<amr::AderHydro3D>("ADER-shock", mode, 0, false, true);
            }
        }
        globalOptions.hydro.reconstruction = reconstruction;
        double const previous = globalOptions.hydro.fuShuThreshold;
        globalOptions.hydro.fuShuThreshold = .003;
        errors += compare<amr::Hydro>("RK-FS2", mode, 3);
        errors += compare<amr::AderHydro>("ADER-FS2", mode, 3);
        globalOptions.hydro.fuShuThreshold = previous;
        errors += compare<amr::HydroImpl<amr::Hydro::RK, 2, SRHDStateHLLC>>("SRHD", mode, 0);
        errors += compare<amr::Hydro3D>("RK", mode, 3);
        errors += compare<amr::AderHydro3D>("ADER", mode, 3);
        errors += compare<amr::HydroImpl<amr::Hydro::RK, 3, SRHDStateHLL>>("SRHD", mode, 0);
#ifdef OCTOII_HELMHOLTZ
        using Helmholtz = amr::HydroImpl<amr::Hydro::RK, 2, HelmholtzState>;
        errors += compare<Helmholtz>("Helmholtz", mode, 3);
        // Exercise initialize() without a later initializeSpecies() masking missing donors.
        auto &h = globalOptions.hydro;
        auto const saved = h;
        h.eos = "helmholtz";
        h.composition = chemistry::Composition::parse("C-12,O-16");
        h.species = 2;
        h.reconstruction = "modal";
        errors += compare<Helmholtz>("Helmholtz-local-modal", mode, 2, true);
        h.fuShuThreshold = .003;
        errors += compare<Helmholtz>("Helmholtz-local-FS2", mode, 2, true);
        h.fuShuThreshold = previous;
        h.reconstruction = "weno";
        errors += compare<Helmholtz>("Helmholtz-local-weno", mode, 2, true);
        h = saved;
#endif
    }
    // Interleaved owners split the children of one coarse donor. The
    // intermediate endpoints also exercise the odd-in-time ADER modes.
    int const previous = globalOptions.amr.ratio;
    for (int r : {3, 4}) {
        globalOptions.amr.ratio = r;
        errors += compare<amr::Hydro>(r == 3 ? "RK-r3" : "RK-r4", amr::TimeStepping::subcycle, 3);
        errors += compare<amr::AderHydro>(r == 3 ? "ADER-r3" : "ADER-r4", amr::TimeStepping::subcycle, 3);
    }
    globalOptions.amr.ratio = previous;
    return errors;
}

HPX_PLAIN_ACTION(checkPartial, checkPartial_action);

int main(int argc, char **argv) {
    hpx::init_params params;
    params.cfg = {"hpx.stacks.small_size=2097152"};
    return hpx::init([](int, char **) {
        auto const peers = hpx::find_remote_localities();
        if (peers.size() != 1) {
            hpx::finalize();
            return 2;
        }
        auto pending = hpx::async<checkPartial_action>(peers.front());
        int const errors = checkPartial();
        int const total = errors + pending.get();
        hpx::finalize();
        return total ? 1 : 0;
    }, argc, argv, params);
}
