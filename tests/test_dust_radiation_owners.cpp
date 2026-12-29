// Independent affine-field oracle for radiation pressure on resident AMR leaves.
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <span>
#include <string>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>

#include "amr_dust_drag.hpp"
#include "amr_dust_radiation.hpp"

namespace {

namespace d = amr::distributed;
using Gas = amr::Hydro3D;
using Light = RadiationState<double>;
using dust::Vector;
constexpr auto tree = amr::LayoutMode::octree;
constexpr d::MeshStamp g{1, 0}, s{2, 0}, r{3, 0};
constexpr std::array sizes{dust::Grain{.125, 2.}, dust::Grain{.0625, 2.}, dust::Grain{.25, 1.}};
constexpr std::array optics{dust::Optics{.5}, dust::Optics{.5, .5, .25}, dust::Optics{1., 1.}};
constexpr std::array kappa{1.5, 3., 0.};
constexpr double ratio = 2.5, dt = .5;
using Budget = std::array<long double, 4>;

struct Checks {
    int errors = 0;
    void require(bool ok, char const *message) {
        if (!ok && ++errors <= 5)
            std::fprintf(stderr, "Dust radiation owner %zu: %s\n", d::rank(), message);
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

double density(std::size_t k, Vector const &x) { return .0625 * (1 + k + x[k]); }
Vector velocity(std::size_t k) { return {0., -.01 * (1 + k), .005}; }
Vector flux(Vector const &x) { return {.02 * (1 + x[1]), .04 * (x[2] - .5), -.01 * x[0]}; }

// Every coarse cell has width 1/2. For affine fields the fine volume
// average is the coarse center value even across unequal leaf volumes.
double duration(Vector const &center, std::size_t bins) {
    double chi = 0.;
    for (std::size_t k = 0; k < bins; ++k) chi += kappa[k] * density(k, center);
    static double const c = getCodeConstants().c;
    return dt / (1 + dt * c / ratio * chi);
}

dust::State grain(Vector const &x, std::size_t k, std::size_t bins, bool kicked) {
    auto const center = coarse(x);
    double const rho = density(k, x);
    auto v = velocity(k);
    for (int j = 0; j < 3; ++j) {
        if (kicked) v[j] += kappa[k] * duration(center, bins) * flux(center)[j];
        v[j] *= rho;
    }
    return {rho, v};
}

Light photon(Vector const &x, std::size_t bins, bool kicked) {
    auto const h = flux(x), center = coarse(x);
    Light u({h[0], h[1], h[2], .125});
    if (!kicked) return u;
    double const step = duration(center, bins);
    for (int j = 0; j < 3; ++j) {
        u[j] *= step / dt;
        for (std::size_t k = 0; k < bins; ++k) {
            double const mid = velocity(k)[j] + .5 * kappa[k] * step * flux(center)[j];
            u[3] -= step / ratio * h[j] * density(k, center) * kappa[k] * mid;
        }
    }
    return u;
}

Budget measure(dust::LeafMesh &dust, amr::M1Mesh &light) {
    Budget total{};
    cells(dust, [&](auto p, auto i, Vector, double vol) {
        for (auto const &bin : dust.cell(p, i))
            for (int j = 0; j < 3; ++j) {
                long double const m = bin.momentum[j];
                total[j] += vol * m;
                total[3] += .5L * vol * m * m / bin.rho;
            }
    });
    double const c = getCodeConstants().c;
    cells(light, [&](auto p, auto i, Vector, double vol) {
        auto const &u = light.state(p)[i];
        for (int j = 0; j < 3; ++j) total[j] += ratio * vol * u[j] / c;
        total[3] += ratio * vol * u[3];
    });
    return total;
}

// Couple the radiation-driven mixture to a third mesh, initially at rest.
Budget drag(dust::Links const &links, dust::LeafMesh &dust) {
    auto const layout = amr::makeLayout<3>(4, {}, tree, 2);
    Gas gas(4, 0, layout, d::partition(layout, 0, links.sites, false), {}, {}, true);
    cells(gas, [&](auto p, auto i, Vector, double) {
        auto &u = gas.state(p);
        for (int f = 0; f < 6; ++f)
            for (auto &mode : u[f]) mode[i] = 0.;
        u[3][0][i] = u[4][0][i] = u[5][0][i] = 1.;
    });
    d::CouplingPlan const plan(gas, g, dust, s);
    dust::OwnerDrag source(gas, dust, std::span(sizes).first(dust.bins()));
    source.exchange(links, plan, g, s, dt);
    Budget change{};
    cells(gas, [&](auto p, auto i, Vector, double vol) {
        auto const &u = gas.state(p);
        for (int j = 0; j < 3; ++j) change[j] += vol * u[j][0][i];
        change[3] += vol * (u[4][0][i] - 1.);
    });
    return change;
}

// Equal radii and densities need not mean equal optics. Compare every
// component after undoing a different three-cycle on each locality.
void permutations(Checks &checks, dust::Links const &links, d::CouplingPlan const &plan,
    dust::LeafMesh &dust, amr::M1Mesh &light, dust::Traffic expected) {
    auto const run = [&](std::size_t shift) {
        auto local = [&](auto k) { return (k + shift) % sizes.size(); };
        auto grains = sizes;
        auto properties = optics;
        for (std::size_t k = 0; k < sizes.size(); ++k) {
            grains[local(k)] = k == 2 ? sizes[0] : sizes[k];
            properties[local(k)] = k == 2 ? dust::Optics{.37, -.1, .07} : optics[k];
        }
        cells(dust, [&](auto p, auto i, Vector x, double) {
            for (std::size_t k = 0; k < sizes.size(); ++k)
                dust.cell(p, i)[local(k)] = grain(x, k, sizes.size(), false);
        });
        cells(light, [&](auto p, auto i, Vector x, double) {
            light.state(p)[i] = photon(x, sizes.size(), false);
        });
        auto const snapshot = [&] {
            std::vector<std::uint64_t> values;
            auto const add = [&](double v) { values.push_back(std::bit_cast<std::uint64_t>(v)); };
            cells(dust, [&](auto p, auto i, Vector, double) {
                for (std::size_t k = 0; k < sizes.size(); ++k) {
                    auto const &u = dust.cell(p, i)[local(k)];
                    add(u.rho);
                    for (auto x : u.momentum) add(x);
                    add(u.thermal);
                }
            });
            cells(light, [&](auto p, auto i, Vector, double) {
                for (auto x : light.state(p)[i]) add(x);
            });
            return values;
        };
        auto const exchange = [&](auto const &table) {
            dust::RadiationPressure const pressure(grains, table, ratio);
            return dust::exchangeRadiation(links, plan, dust, s, light, r, pressure, dt);
        };
        if (shift && links.sites > 1) {
            auto const before = snapshot();
            auto wrong = properties;
            // Same effective pressure, different raw scattering and absorption.
            if (links.me) wrong[local(0)] = {0., 0., .5};
            checks.rejects([&] { exchange(wrong); });
            checks.require(before == snapshot(), "gray veto published a change");
        }
        auto const t = exchange(properties);
        checks.require(t.bytes == expected.bytes && t.packets == expected.packets,
            "grain permutation changed gray traffic");
        return snapshot();
    };
    auto const common = run(0);
    checks.require(common == run(1 + links.me), "different gray results after permutation");
}

void exercise(Checks &checks, dust::Links const &links, bool fineDust, bool reverse,
    std::size_t bins, bool withGas = false) {
    globalOptions.amr.ratio = withGas ? 2 : 3;
    int const fine = withGas ? 8 : 6;
    int const nd = fineDust ? fine : 2, nr = fineDust ? 2 : fine;
    auto const layout = [&](int n) {
        return n == 6 ? amr::makeLayout<3>(n, {{{2, 2, 2}}}, tree, 2) :
                        amr::makeLayout<3>(n, {}, tree, 2);
    };
    dust::LeafMesh dust(nd, int(nd == 6), layout(nd), reverse, bins);
    amr::M1Mesh light(nr, int(nr == 6), tree, 2, layout(nr), false);
    d::CouplingPlan const plan(dust, s, light, r);
    dust::RadiationPressure const pressure{std::span(sizes).first(bins),
        std::span(optics).first(bins), ratio};
    cells(dust, [&](auto p, auto i, Vector x, double) {
        for (std::size_t k = 0; k < bins; ++k) dust.cell(p, i)[k] = grain(x, k, bins, false);
    });
    cells(light, [&](auto p, auto i, Vector x, double) {
        light.state(p)[i] = photon(x, bins, false);
    });
    auto const compare = [&](bool kicked) {
        double const tolerance = kicked ? 2.e-15 : 0.;
        cells(dust, [&](auto p, auto i, Vector x, double) {
            for (std::size_t k = 0; k < bins; ++k) {
                auto const expected = grain(x, k, bins, kicked);
                auto const &bin = dust.cell(p, i)[k];
                checks.require(bin.rho == expected.rho, "dust mass changed");
                for (int j = 0; j < 3; ++j)
                    checks.require(std::abs(bin.momentum[j] - expected.momentum[j]) <= tolerance,
                        "grain impulse");
            }
        });
        cells(light, [&](auto p, auto i, Vector x, double) {
            auto const expected = photon(x, bins, kicked);
            for (int j = 0; j < 4; ++j)
                checks.require(std::abs(light.state(p)[i][j] - expected[j]) <= tolerance,
                    "M1 attenuation or work");
        });
    };
    auto const exchange = [&](double step) {
        return dust::exchangeRadiation(links, plan, dust, s, light, r, pressure, step);
    };
    auto const zero = exchange(0.);
    checks.require(!zero.bytes && !zero.packets, "zero-step traffic");
    if (!reverse && bins > 1) {
        checks.rejects([&] {
            dust::exchangeRadiation(links, plan, dust, s, light, {r.id, 1}, pressure, dt);
        });
        if (links.sites > 1) {
            checks.rejects([&] { exchange(links.me ? 0. : dt); });
            checks.rejects([&] {
                auto mismatch = optics;
                if (!links.me) mismatch[1].asymmetry = 1.;
                dust::RadiationPressure const other(sizes, mismatch, ratio);
                dust::exchangeRadiation(links, plan, dust, s, light, r, other, dt);
            });
        }
        // On the fine-light branch this invalid energy is discovered only
        // after the reply. All other staged impulses must also be discarded.
        auto const p = light.size() - 1;
        if (light.owns(p)) light.state(p)[0][3] = -1.;
        checks.rejects([&] { exchange(dt); });
        if (light.owns(p)) {
            checks.require(light.state(p)[0][3] == -1., "veto overwrote invalid input");
            light.state(p)[0][3] = .125;
        }
    }
    compare(false);
    auto const before = measure(dust, light);
    auto const traffic = exchange(dt);
    compare(true);
    auto const gas = withGas ? drag(links, dust) : Budget{};
    auto const after = measure(dust, light);
    if (bins == sizes.size() && !withGas) permutations(checks, links, plan, dust, light, traffic);
    std::size_t remote = 0, splits = 0;
    plan.visit(dust, s, light, r, [&](auto const &tile, auto a, auto b) {
        if (a == links.me && a != b) {
            ++remote;
            if (tile.depth) ++splits;
        }
    });
    std::vector<std::vector<double>> stats(links.sites);
    auto &out = stats[0];
    for (int j = 0; j < 4; ++j) out.push_back(double(after[j] - before[j] + gas[j]));
    for (auto n : {remote, splits, traffic.bytes, traffic.packets}) out.push_back(double(n));
    out.push_back(double(gas[0]));
    auto rows = d::exchange(std::move(stats));
    if (links.me) return;
    auto &sum = rows[0];
    for (std::size_t p = 1; p < rows.size(); ++p)
        for (std::size_t j = 0; j < sum.size(); ++j) sum[j] += rows[p][j];
    double const dp = std::hypot(sum[0], sum[1], sum[2]);
    checks.require(dp < 3.e-14 && std::abs(sum[3]) < 3.e-14, "energy or momentum imbalance");
    if (withGas) checks.require(sum[8] > 0., "gas received no momentum");
    if (links.sites > 1) {
        checks.require(sum[4] > 0 && sum[5] > 0, "missing remote fragments");
        checks.require(sum[6] == sum[4] * (fineDust ? 8 : 7) * sizeof(double) && sum[7] == 2,
            "expected one request and one reply per peer with fixed-size tile payload");
    } else checks.require(!sum[6] && !sum[7], "unexpected serial traffic");
    std::printf("dust pressure sites=%zu gas=%d dust=%d light=%d bins=%zu reverse=%d "
                "remote=%.0f bytes=%.0f packets=%.0f dp=%g dE=%g\n",
        links.sites, withGas ? 4 : 0, nd, nr, bins, int(reverse), sum[4], sum[6], sum[7],
        dp, sum[3]);
}

int checkPressure() {
    Checks checks;
    dust::Links links;
    for (bool fineDust : {false, true}) {
        exercise(checks, links, fineDust, false, 1);
        for (bool reverse : {false, true})
            exercise(checks, links, fineDust, reverse, sizes.size());
    }
    exercise(checks, links, false, false, sizes.size(), true);
    return checks.errors;
}

}    // namespace

HPX_PLAIN_ACTION(checkPressure, checkPressure_action);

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
        for (auto const &peer : peers) pending.push_back(hpx::async<checkPressure_action>(peer));
        int errors = checkPressure();
        for (auto &result : pending) errors += result.get();
        hpx::finalize();
        return errors ? 1 : 0;
    }, argc, argv, params);
}
