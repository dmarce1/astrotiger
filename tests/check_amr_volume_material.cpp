// Independent Cartesian and variable-width line controls for the moving
// gas cases. Only the test constructs the full mesh on each owner.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstring>
#include <set>
#include <stdexcept>
#include <type_traits>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>

#include "amr_volume_m1_run.hpp"

namespace material_test {
namespace v = problems::volume;
namespace m = v::adaptive_m1;
namespace dist = amr::distributed;
using v::Index;
using v::Gas;
using m::OwnerGrid;
using m::Job;

template <class U>
struct Cell {
    U rad{};
    Gas gas{};
};

template <class U>
Cell<U> initial(v::Setup const& setup, int i) {
    auto const s = setup.initial(i, 0, 0);
    Cell<U> a;
    std::copy_n(s.radiation.begin(), a.rad.size(), a.rad.begin());
    a.gas[0] = .01;
    a.gas[3] = 1;
    a.gas[4] = .01 + .5 * .01 * .01;
    a.gas[5] = Gas::entropyTracer(.01);
    return a;
}

// Call the physical solvers directly to check field ordering, opacity,
// reduced speed, entropy and recoil independently of the owner's adapter.
template <class U>
void interact(Cell<U>& a, v::Setup const& p, double dt, double ratio) {
    auto& u = a.rad;
    auto& g = a.gas;
    std::array<double, 4> material{g[0], g[1], g[2], g[4]};
    Opacities const opacity{10., 40., 30.};
    if constexpr (std::is_same_v<U, v::M1>) {
        std::array<double, 4> r{u[1], u[2], u[3], u[0]};
        solveImplicitRadiation(r, material, 1., p.mu, opacity, p.gamma, dt, &g[5], ratio);
        u = {r[3], r[0], r[1], r[2]};
    } else if constexpr (std::is_same_v<U, v::M2>) {
        radiation::solveImplicitM2(u, material, 1., p.mu, opacity, p.gamma, dt, &g[5], ratio, true);
    } else {
        radiation::solveImplicitM3(u, material, 1., p.mu, opacity, p.gamma, dt, &g[5], ratio, true);
    }
    for (int d = 0; d < 3; ++d) g[d] = material[d];
    g[4] = material[3];
}

struct Errors {
    double radiation = 0, gas = 0;

    template <class U>
    void add(U const& a, Gas const& g, Cell<U> const& expected) {
        for (std::size_t f = 0; f < a.size(); ++f)
            radiation = std::max(radiation, std::abs(a[f] - expected.rad[f]) / 1.e-4);
        for (std::size_t f = 0; f < g.size(); ++f)
            gas = std::max(gas, std::abs(g[f] - expected.gas[f]) / .01);
    }
};

template <class U>
bool uniform(int perturb) {
    int const n = perturb ? 4 : 8;
    Job const job{n, 2, false, true, 2., perturb ? 2. : 1., perturb ? .001 : .06, 0, false, true};
    OwnerGrid<U> run(job);
    v::Setup const p("radiation", m::momentOrder<U>, n);
    v::Box const box({n, n, n}, {1, 1, 1});
    std::vector<U> rad(box.size()), next(box.size());
    std::vector<Cell<U>> cells(box.size());
    std::vector<double> chi(box.size(), 40.);
    auto const index = [&](Index const& x) { return x[0] + n * (x[1] + n * x[2]); };
    for (int i = 0; i < box.size(); ++i) {
        auto const x = box.index(i);
        auto& a = cells[i];
        a = initial<U>(p, x[0]);
        if (perturb) {
            double const q = std::sin(x[0] + 2. * x[1] + 3. * x[2]);
            // On the first pass only the gas breaks the plane symmetry.
            a.gas[1] = .001 * q;
            a.gas[2] = .0003 * (x[2] - 1);
            a.gas[4] += .5 * (a.gas[1] * a.gas[1] + a.gas[2] * a.gas[2]);
            if (perturb == 2) {
                a.rad[2] = 1.e-6 * q;
                a.rad[3] = 5.e-7 * q;
                if constexpr (m::momentOrder<U> > 1) a.rad[5] = 1.e-7 * q;
                if constexpr (m::momentOrder<U> == 3) a.rad[13] = 1.e-8 * q;
            }
        }
        rad[i] = a.rad;
    }
    if (perturb)
        run.initialize([&](int, Index const& x) { return cells[index(x)].rad; },
            [&](int, Index const& x) { return cells[index(x)].gas; });
    bool ok = true;
    Errors error;
    for (double time = 0;;) {
        run.visit([&](int patch, int level, Index const& x, U const& a) {
            ok &= !level;
            error.add(a, run.material(patch, x), cells[index(x)]);
        });
        if (time == job.end) break;
        double const dt = std::min(job.end - time, box.step() * job.ratio);
        v::transport(box, rad, next, chi, {true, true, true}, dt, job.ratio, true,
            [](auto...) { throw std::logic_error("Nonperiodic reference"); return U{}; });
        for (int i = 0; i < box.size(); ++i) {
            auto& a = cells[i];
            a.rad = next[i];
            interact(a, p, dt, job.ratio);
            rad[i] = a.rad;
        }
        if (!run.step(dt)) throw std::runtime_error("Moving uniform update failed");
        time += dt;
    }
    auto const result = dist::maximum({double(!ok), error.radiation, error.gas, double(run.traffic().corrected)});
    ok = !result[0] && result[1] < 5.e-14 && result[2] < 5.e-14 && result[3] > 0;
    if (!dist::rank())
        std::printf("uniform gas M%d perturb=%d rad=%.5g gas=%.5g thick=%.0f ok=%d\n",
            m::momentOrder<U>, perturb, result[1], result[2], result[3], ok);
    return ok;
}

// One cell per x interval with its own physical width. Accumulate the
// complete GLF flux once at each face, including the isotropic donor
// correction. Use neither the patch graph nor its oriented increments.
template <class U>
struct Line {
    v::Setup base, fine;
    std::vector<int> map;
    std::vector<double> width;
    std::vector<Cell<U>> cells;
    int corrected = 0;

    explicit Line(OwnerGrid<U> const& grid)
      : base("radiation", m::momentOrder<U>, grid.job().width)
      , fine("radiation", m::momentOrder<U>, 2 * grid.job().width)
      , map(fine.width) {
        std::vector<bool> refined(base.width);
        for (auto const& [level, box] : grid.mesh())
            if (level)
                for (int i = box.lowerBound(0); i < box.upperBound(0); ++i) refined[i / 2] = true;
        for (int i = 0; i < fine.width;) {
            int const stride = refined[i / 2] ? 1 : 2;
            map[i] = map[i + stride - 1] = int(cells.size());
            cells.push_back(initial<U>(stride == 1 ? fine : base, i / stride));
            width.push_back(double(stride) / fine.width);
            i += stride;
        }
    }

    void step(double dt, double ratio) {
        int const n = int(cells.size());
        std::vector<U> physical(n), flux(n);
        for (int i = 0; i < n; ++i) physical[i] = v::fluxes(cells[i].rad, true)[0];
        for (int i = 0; i < n; ++i) {
            int const j = (i + 1) % n;
            auto const& a = cells[i].rad;
            auto const& b = cells[j].rad;
            auto& f = flux[i];
            for (std::size_t k = 0; k < f.size(); ++k)
                f[k] = .5 * (physical[i][k] + physical[j][k] + (a[k] - b[k]));
            double const depth = 20 * (width[i] + width[j]);
            if (depth > 1 && a[0] != b[0]) {
                int const from = a[0] > b[0] ? i : j;
                int const sign = from == i ? 1 : -1;
                auto donor = cells[from].rad;
                double const loss = std::abs(a[0] - b[0]) * (1 - 1 / (depth * depth));
                v::add(donor, sign, physical[from]);
                v::isotropic(donor, -loss);
                if (v::admissible(donor, true)) {
                    v::isotropic(f, -.5 * sign * loss);
                    ++corrected;
                }
            }
        }
        for (int i = 0; i < n; ++i) {
            auto& a = cells[i];
            for (std::size_t k = 0; k < a.rad.size(); ++k)
                a.rad[k] += dt / (width[i] * ratio) * (flux[(i + n - 1) % n][k] - flux[i][k]);
            interact(a, base, dt, ratio);
        }
    }
};

bool equal(auto const& a, auto const& b) {
    return std::memcmp(a.data(), b.data(), a.size() * sizeof(double)) == 0;
}

template <class U>
bool mixed(bool tree) {
    double const r = tree ? 2. : 1.;
    Job const job{24, 2, false, tree, .0515, r, .06 * r, 5, false, true};
    bool const last = dist::rank() + 1 == dist::sites();
    bool ok = true;
    if (dist::sites() > 1) {
        auto inconsistent = job;
        if (last) inconsistent.moving = false;
        try {
            OwnerGrid<U> bad(inconsistent);
            ok = false;
        } catch (std::invalid_argument const&) {}
    }
    OwnerGrid<U> run(job), serial(job, true);
    Line<U> control(run);
    auto const& mesh = run.mesh();
    amr::ExchangePlanD<3> plan(mesh, job.width, amr::validateLayout(mesh, job.width, 1), false);
    std::set<std::array<int, 3>> donors;
    std::set<int> peers;
    std::size_t cross = 0;
    for (auto const& e : plan.interfaces) {
        if (run.owns(e.left.patch) == run.owns(e.right.patch)) continue;
        auto const src = run.owns(e.left.patch) ? e.left : e.right;
        int const dest = int(run.owner(run.owns(e.left.patch) ? e.right.patch : e.left.patch));
        donors.insert({dest, src.patch, src.index});
        peers.insert(dest);
        cross += e.half >= 0;
    }
    auto const unchanged = [&] {
        bool match = serial.time() == run.time() && serial.steps() == run.steps();
        run.visit([&](int p, int, Index const& x, U const& a) {
            match &= equal(a, serial.sample(p, x));
            match &= equal(run.material(p, x), serial.material(p, x));
        });
        return match;
    };
    // Invalid entropy on just one owner must leave both arrays untouched.
    try {
        run.initialize([&](int, Index const&) { return control.cells.front().rad; },
            [&](int, Index const&) {
                auto g = control.cells.front().gas;
                if (last) g[5] = -1;
                return g;
            });
        ok = false;
    } catch (std::invalid_argument const&) {}
    ok &= unchanged();
    ok &= !run.step(.5 * run.maxStep(), last);
    ok &= unchanged();

    double const step = .8 / (3 * 2 * job.width) * r;
    ok &= std::abs(step - run.maxStep()) < 1.e-16;
    Errors error;
    long double budget = 0;
    double recoil = 0, heat = 0;
    while (run.time() < job.end) {
        double const dt = std::min(job.end - run.time(), run.maxStep());
        control.step(dt, r);
        if (!run.step(dt)) throw std::runtime_error("Unexpected mixed material veto");
        if (!serial.step(dt)) throw std::runtime_error("Unexpected serial material veto");
        ok &= unchanged();
        long double e = 0, px = 0;
        serial.visit([&](int p, int level, Index const& x, U const& a) {
            auto const& g = serial.material(p, x);
            auto const j = control.map[x[0] << (1 - level)];
            error.add(a, g, control.cells[j]);
            ok &= g[3] == 1 && g[5] > 0 && g.energyResidual(1.) > 0 && g[1] == 0 && g[2] == 0;
            ok &= a[0] > 0 && std::abs(a[1]) <= a[0] && a[2] == 0 && a[3] == 0;
            long double const weight = level ? .125L : 1.L;
            e += weight * (g[4] + r * a[0]);
            px += weight * (g[0] + r * a[1]);
            heat = std::max(heat, std::abs(g[4] - .01005));
            recoil = std::max(recoil, std::abs(g[0] - .01));
        });
        long double const volume = job.width * job.width * job.width;
        budget = std::max({budget, std::abs(e / volume - (.01005L + r * .0001L)),
            std::abs(px / volume - .01L)});
    }
    ok &= budget < 3.e-15 && recoil > 1.e-9 && heat > 1.e-9 && control.corrected > 0;
    ok &= error.radiation < 5.e-14 && error.gas < 5.e-14;
    auto const& t = run.traffic();
    auto const fields = std::is_same_v<U, v::M1> ? 4 : m::planarFields<U>.size();
    ok &= run.steps() == 11 && t.vetoes == 1 && t.mixed == cross;
    ok &= t.bytes == 12 * fields * sizeof(double) * donors.size() && t.packets == 12 * peers.size();
    auto const result = dist::maximum({double(!ok), double(cross), double(t.active), double(t.bytes)});
    ok = !result[0] && (dist::sites() == 1 || (result[1] && result[2] && result[3]));
    if (!dist::rank())
        std::printf("mixed gas M%d tree=%d r=%.0f rad=%.5g gas=%.5g budget=%.5Lg recoil=%.5g "
            "heat=%.5g mixed=%.0f active=%.0f max_bytes=%.0f ok=%d\n",
            m::momentOrder<U>, tree, r, error.radiation, error.gas, budget, recoil, heat,
            result[1], result[2], result[3], ok);
    return ok;
}

template <class U>
bool report(bool tree) {
    double const r = tree ? 2. : 1.;
    Job const job{24, 2, false, tree, .0515, r, .06 * r, 5, false, true};
    OwnerGrid<U> serial(job, true);
    std::vector<long long> steps;
    bool ok = true;
    auto const summary = m::launch<U>(job, [&](auto const& rows, long long step, double time, bool final) {
        steps.push_back(step);
        ok &= final == (time == job.end);
        if (!final) return;
        while (serial.time() < job.end)
            if (!serial.step(std::min(job.end - serial.time(), serial.maxStep())))
                throw std::runtime_error("Report control failed");
        std::array<std::array<long double, U{}.size() + 5>, 24> mean{};
        serial.visit([&](int p, int l, Index const& x, U const& a) {
            auto& row = mean[x[0] >> l];
            auto const& g = serial.material(p, x);
            double const w = l ? .125 : 1.;
            for (std::size_t k = 0; k < a.size(); ++k) row[k] += w * a[k];
            for (int k = 0; k < 5; ++k) row[a.size() + k] += w * g[k];
        });
        for (int i = 0; i < job.width; ++i) {
            auto const& row = mean[i];
            for (std::size_t k = 0; k < rows[i].size(); ++k)
                ok &= std::abs(rows[i][k] - row[k] / 576.) < 3.e-18;
            for (int k = 0; k < 5; ++k)
                ok &= std::abs(rows.gas[i][k] - row[rows[i].size() + k] / 576.) < 3.e-16;
        }
    });
    ok &= steps == std::vector<long long>{0, 5, 10, 11};
    ok &= summary.fine > 0 && summary.cells > summary.fine && summary.corrected > 0;
    if (dist::sites() > 1)
        ok &= summary.active && summary.mixed && summary.bytes && summary.packets &&
            summary.outputBytes && summary.outputPackets == 4 * (dist::sites() - 1);
    summary.print(serial.steps(), m::momentOrder<U>);
    return ok;
}

bool verify() {
    bool ok = true;
    auto const check = [&]<class U>() {
        for (int perturb : {0, 1, 2}) ok &= uniform<U>(perturb);
        for (bool tree : {false, true}) ok &= mixed<U>(tree);
    };
    check.operator()<v::M1>();
    check.operator()<v::M2>();
    check.operator()<v::M3>();
    return ok;
}

}    // namespace material_test

HPX_PLAIN_ACTION(material_test::verify, checkMaterialAction);

int main(int argc, char** argv) {
    hpx::init_params params;
    params.cfg = {"hpx.stacks.small_size=1048576"};
    hpx::program_options::options_description options("FV moving material");
    options.add_options()("sites", hpx::program_options::value<int>()->default_value(1),
        "Expected number of HPX localities");
    params.desc_cmdline = options;
    return hpx::init([](hpx::program_options::variables_map& vm) {
        namespace v = problems::volume;
        auto const sites = amr::distributed::sites();
        bool ok = sites <= 3 && int(sites) == vm["sites"].as<int>();
        if (ok) {
            std::vector<hpx::future<bool>> results;
            for (auto const& peer : hpx::find_remote_localities())
                results.push_back(hpx::async<checkMaterialAction>(peer));
            ok = material_test::verify();
            for (auto& result : results) ok &= result.get();
            for (bool tree : {false, true}) {
                ok &= material_test::report<v::M1>(tree);
                ok &= material_test::report<v::M2>(tree);
                ok &= material_test::report<v::M3>(tree);
            }
        }
        hpx::finalize();
        return ok ? 0 : 1;
    }, argc, argv, params);
}
