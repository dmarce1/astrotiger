// Manufactured multigroup thermal solution on independently owned leaves.
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <limits>
#include <span>
#include <string>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>

#include "amr_dust_thermal.hpp"

namespace {

namespace d = amr::distributed;
using dust::Vector;
using Light = RadiationState<double>;
constexpr auto tree = amr::LayoutMode::octree;
constexpr d::MeshStamp s{2, 0}, r{3, 0};
constexpr std::array sizes{dust::Grain{.125, 2.}, dust::Grain{.0625, 2.}};
constexpr std::array optics{
    dust::Optics{0., 0., .5}, dust::Optics{0., 0., .25}, dust::Optics{.25},
    dust::Optics{0., 0., .125}, dust::Optics{0., 0., .5}, dust::Optics{.5}};
constexpr double kappa[2][3] = {{1.5, .75, .75}, {.75, 3., 3.}};
constexpr double ratio = 2.5, dt = .04;

struct Checks {
    int errors = 0;
    void require(bool ok, char const *message) {
        if (!ok && ++errors <= 5)
            std::fprintf(stderr, "Dust thermal owner %zu: %s\n", d::rank(), message);
    }
    void rejects(auto const &fn) {
        try {
            fn();
            require(false, "expected a collective veto");
        } catch (std::exception const &) {}
    }
};

void cells(auto &mesh, auto const &fn) {
    for (std::size_t p = 0; p < mesh.size(); ++p) {
        if (!mesh.owns(p)) continue;
        auto const &[level, box] = mesh.region(p);
        double const n = mesh.baseWidth() * amr::refinementPower(level);
        forEach(box, [&](auto const &x) {
            Vector const center{(x[0] + .5) / n, (x[1] + .5) / n, (x[2] + .5) / n};
            fn(p, box.flatten(x), center, 1. / (n * n * n));
        });
    }
}

Vector coarse(Vector x) {
    for (double &v : x) v = v < .5 ? .25 : .75;
    return x;
}

// Temperature is constant per coarse cell. Density and intensity are
// affine, so the coarse center gives the exact volume restriction.
struct Oracle {
    bool variable;
    double const c = getCodeConstants().c;
    double const unit = std::pow(getCodeConstants().aR, -.25);
    std::array<double, 2> const cv{1. / unit, 2. / unit};
    std::array<double, 3> const upper{3. * unit, 6. * unit, std::numeric_limits<double>::infinity()};

    double rho(Vector x, std::size_t k) const { return .5 * (1 + x[0]) / (1 + k); }
    double temperature(Vector x, std::size_t k) const { return 1 + .1 * k + .1 * x[1]; }
    double energy(Vector x, std::size_t g) const { return .6 + .1 * g + .05 * x[2]; }

    double opacity(Vector center, std::size_t k, std::size_t g) const {
        return kappa[k][g] * (variable ? 1. - .25 * temperature(center, k) : 1.);
    }

    dust::ThermalModel model(bool mismatch = false, bool flip = false, bool equal = false) const {
        auto grains = sizes;
        if (equal) grains[1] = grains[0];
        if (flip) std::swap(grains[0], grains[1]);
        if (!variable) {
            auto capacity = cv;
            auto rows = optics;
            if (equal) capacity[1] = capacity[0];
            if (mismatch) capacity[0] *= 2.;
            if (flip) {
                std::swap(capacity[0], capacity[1]);
                for (int g = 0; g < 3; ++g) std::swap(rows[g], rows[g + 3]);
            }
            return {grains, capacity, upper, rows, ratio};
        }
        std::array<dust::MaterialTable, 2> tables;
        for (std::size_t k = 0; k < sizes.size(); ++k) {
            tables[k] = dust::MaterialTable::sample(std::array{0., 2 * unit}, 3,
                [&](double t) { return cv[equal ? 0 : k] * (.5 + t / unit); },
                [&](double t, std::size_t g) {
                    auto o = optics[3 * k + g];
                    o.absorption *= 1. - .25 * t / unit;
                    o.scattering *= 1. - .25 * t / unit;
                    return o;
                });
        }
        if (mismatch) tables[1].optics.back().scattering *= .9;
        if (flip) std::swap(tables[0], tables[1]);
        return {grains, upper, tables, ratio};
    }

    double heat(Vector center, std::size_t k, std::size_t g, double e) const {
        double const t = temperature(center, k);
        auto const band = radiation::planckBand(3. * g / t, 3. * (g + 1) / t);
        return dt * c * opacity(center, k, g) * (e - t * t * t * t * band.fraction);
    }

    double flux(Vector center) const {
        double const chi = opacity(center, 0, 2) * rho(center, 0) + opacity(center, 1, 2) * rho(center, 1);
        return .05 / (1 + dt * c * chi / ratio);
    }

    dust::State grain(Vector x, std::size_t k, bool final) const {
        auto const center = coarse(x);
        double specific = cv[k] * unit * temperature(center, k);
        if (variable) specific *= .5 * (1 + temperature(center, k));
        if (!final)
            for (int g = 0; g < 2; ++g) specific -= heat(center, k, g, energy(center, g));
        double const v = final ? dt * opacity(center, k, 2) * flux(center) : 0.;
        return {rho(x, k), {v * rho(x, k), 0., 0.}, rho(x, k) * specific};
    }

    Light photon(Vector x, std::size_t g, bool final) const {
        auto const center = coarse(x);
        if (g == 2) {
            double e = 1.;
            if (final)
                for (int k = 0; k < 2; ++k) {
                    double const v = dt * opacity(center, k, 2) * flux(center);
                    e -= .5 * rho(center, k) * v * v / ratio;
                }
            return Light({final ? flux(center) : .05, 0., 0., e});
        }
        double e = energy(x, g);
        if (!final)
            for (int k = 0; k < 2; ++k)
                e += rho(center, k) * heat(center, k, g, energy(x, g)) / ratio;
        return Light({0., 0., 0., e});
    }
};

void exercise(Checks &checks, dust::Links const &links, bool fineDust, bool reverse, bool variable) {
    globalOptions.amr.ratio = 3;
    auto const layout = [](int n) {
        return n == 6 ? amr::makeLayout<3>(n, {{{2, 2, 2}}}, tree, 2) :
                        amr::makeLayout<3>(n, {}, tree, 2);
    };
    int const nd = fineDust ? 6 : 2, nr = fineDust ? 2 : 6;
    dust::LeafMesh grains(nd, int(nd == 6), layout(nd), reverse, sizes.size());
    auto const group = [&] { return amr::M1Mesh(nr, int(nr == 6), tree, 2, layout(nr), false); };
    std::array<amr::M1Mesh, 3> bands{group(), group(), group()};
    d::CouplingPlan const plan(grains, s, bands.front(), r);
    Oracle const oracle{variable};
    auto const model = oracle.model();
    auto const fields = [&](bool initialize, bool final) {
        double const tol = final ? 2.e-11 : 0.;
        cells(grains, [&](auto p, auto i, Vector x, double) {
            for (std::size_t k = 0; k < sizes.size(); ++k) {
                auto const expected = oracle.grain(x, k, final);
                auto &u = grains.cell(p, i)[k];
                if (initialize) u = expected;
                checks.require(u.rho == expected.rho, "grain mass");
                checks.require(std::abs(u.thermal - expected.thermal) <= tol, "grain energy");
                for (int j = 0; j < 3; ++j)
                    checks.require(std::abs(u.momentum[j] - expected.momentum[j]) <= tol,
                        "grain momentum");
            }
        });
        for (std::size_t g = 0; g < bands.size(); ++g)
            cells(bands[g], [&](auto p, auto i, Vector x, double) {
                auto const expected = oracle.photon(x, g, final);
                auto &u = bands[g].state(p)[i];
                if (initialize) u = expected;
                for (int j = 0; j < 4; ++j)
                    checks.require(std::abs(u[j] - expected[j]) <= tol, "radiation state");
            });
    };
    fields(true, false);
    auto const exchange = [&](double step) {
        return dust::exchangeThermal(links, plan, grains, s, bands, r, model, step);
    };
    auto const zero = exchange(0.);
    checks.require(!zero.bytes && !zero.packets, "zero-step traffic");
    if (!reverse) {
        checks.rejects([&] {
            dust::exchangeThermal(links, plan, grains, s, bands, {r.id, 1}, model, dt);
        });
        checks.rejects([&] {
            dust::exchangeThermal(links, plan, grains, s, std::span(bands).first(2), r, model, dt);
        });
        if (links.sites > 1) {
            checks.rejects([&] { exchange(links.me ? dt : 0.); });
            checks.rejects([&] {
                auto const other = oracle.model(!links.me);
                dust::exchangeThermal(links, plan, grains, s, bands, r, other, dt);
            });
        }
        // Fail one coarse system only. No owner may publish staged results.
        auto const p = grains.size() - 1;
        double save = 0.;
        if (grains.owns(p)) save = std::exchange(grains.cell(p, 0)[1].thermal, -1.);
        checks.rejects([&] { exchange(dt); });
        if (grains.owns(p)) grains.cell(p, 0)[1].thermal = save;
        fields(false, false);
    }
    auto const traffic = exchange(dt);
    fields(false, true);
    // Match raw bits in physical order, including temperatures recovered
    // from the local heat law. In the equal case only optical rows differ.
    auto const snapshot = [&](dust::ThermalModel const &m, bool flip) {
        std::vector<std::uint64_t> values;
        auto const add = [&](double v) { values.push_back(std::bit_cast<std::uint64_t>(v)); };
        cells(grains, [&](auto p, auto i, Vector, double) {
            for (std::size_t k = 0; k < sizes.size(); ++k) {
                auto const local = flip ? 1 - k : k;
                auto const &u = grains.cell(p, i)[local];
                add(u.rho);
                for (auto x : u.momentum) add(x);
                add(u.thermal);
                add(m.temperature(u, local));
            }
        });
        for (auto &band : bands)
            cells(band, [&](auto p, auto i, Vector, double) {
                for (auto x : band.state(p)[i]) add(x);
            });
        return values;
    };
    auto const repeat = [&](bool flip, bool equal) {
        fields(true, false);
        if (flip) cells(grains, [&](auto p, auto i, Vector, double) {
            auto cell = grains.cell(p, i);
            std::swap(cell[0], cell[1]);
        });
        auto const local = oracle.model(false, flip, equal);
        auto const apply = [&](auto const &m) {
            return dust::exchangeThermal(links, plan, grains, s, bands, r, m, dt);
        };
        if (equal && links.sites > 1) {
            auto const before = snapshot(local, flip);
            checks.rejects([&] { apply(oracle.model(links.me != 0, flip, equal)); });
            checks.require(before == snapshot(local, flip), "material veto published a change");
        }
        auto const t = apply(local);
        checks.require(t.bytes == traffic.bytes && t.packets == traffic.packets,
            "permutation changed thermal traffic");
        return snapshot(local, flip);
    };
    bool const flip = links.sites == 1 || (links.me == 0) == reverse;
    auto const common = snapshot(model, false);
    checks.require(common == repeat(flip, false), "thermal order changed result");
    auto const tied = repeat(false, true);
    checks.require(tied == repeat(flip, true), "equal-size grains crossed optical rows");
    std::size_t expected = 0;
    plan.visit(grains, s, bands.front(), r, [&](auto const &tile, auto coarse, auto fine) {
        if (coarse == fine) return;
        auto const n = std::size_t(tile.leaves().volume()) * (fineDust ? sizes.size() : bands.size());
        expected += n * (fineDust && fine == links.me ? 5 : 4) * sizeof(double);
    });
    checks.require(traffic.bytes == expected, "thermal packet payload");
    checks.require(traffic.packets == std::size_t(expected > 0), "expected one packet per peer");
    if (links.sites > 1) checks.require(expected > 0, "missing thermal traffic");
    std::printf("dust thermal sites=%zu rank=%zu dust=%d radiation=%d reverse=%d variable=%d bytes=%zu\n",
        links.sites, links.me, nd, nr, int(reverse), int(variable), traffic.bytes);
}

int checkThermal() {
    Checks checks;
    dust::Links links;
    for (bool fineDust : {false, true})
        for (bool reverse : {false, true})
            for (bool variable : {false, true})
                exercise(checks, links, fineDust, reverse, variable);
    return checks.errors;
}

}    // namespace

HPX_PLAIN_ACTION(checkThermal, checkThermal_action);

int main(int argc, char **argv) {
    hpx::init_params params;
    params.cfg = {"hpx.stacks.small_size=1048576"};
    return hpx::init([](int, char **) {
        auto const peers = hpx::find_remote_localities();
        auto const sites = 1 + peers.size();
        if (auto const *expected = std::getenv("OCTOII_TEST_SITES");
            expected && std::to_string(sites) != expected) {
            std::fprintf(stderr, "Expected %s HPX localities, found %zu\n", expected, sites);
            hpx::finalize();
            return 1;
        }
        std::vector<hpx::future<int>> pending;
        for (auto const &peer : peers) pending.push_back(hpx::async<checkThermal_action>(peer));
        int errors = checkThermal();
        for (auto &result : pending) errors += result.get();
        hpx::finalize();
        return errors ? 1 : 0;
    }, argc, argv, params);
}
