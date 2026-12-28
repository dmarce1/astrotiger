#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <set>
#include <stdexcept>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>

#include "amr_volume_m1_run.hpp"
#include "constants.hpp"

namespace {
namespace m = problems::volume::adaptive_m1;
namespace v = problems::volume;
namespace dist = amr::distributed;
using v::M2;
using v::Index;
using m::M2Grid;
using m::Job;

bool uniform(int n, bool perturb, double ratio) {
    Job const job{n, 2, false, true, 2., ratio, perturb ? .002 : .2};
    M2Grid run(job);
    v::Setup const setup(job.name(), 2, n);
    v::Box const box({n, n, n}, {1, 1, 1});
    auto const profile = [&](int, Index const& x) {
        auto const s = setup.initial(x[0], x[1], x[2]);
        M2 u;
        std::copy_n(s.radiation.begin(), 9, u.begin());
        if (perturb) {
            // Force the native full angular inversion, including shear.
            double const a = std::sin(x[0] + 2. * x[1] + 3. * x[2]);
            u = {1. + .03 * a, .02, .03 * a, -.01, .33 + .01 * a, .004,
                -.01, .34, .002 + .001 * a};
        }
        return u;
    };
    if (perturb) run.initialize(profile);
    std::vector<M2> u(box.size()), next(box.size());
    double const chi = setup.opacity(0).chi;
    std::vector<double> depth(box.size(), chi);
    for (int i = 0; i < box.size(); ++i) u[i] = profile(0, box.index(i));
    double error = 0, scale = 0;
    bool ok = true;
    for (double t = 0;;) {
        run.visit([&](int, int l, Index const& x, M2 const& state) {
            ok &= l == 0;
            int const i = x[0] + n * (x[1] + n * x[2]);
            for (int f = 0; f < 9; ++f) {
                error = std::max(error, std::abs(state[f] - u[i][f]));
                scale = std::max(scale, std::abs(u[i][f]));
            }
        });
        if (t == job.end) break;
        double const dt = std::min(job.end - t, box.step() / (1 / ratio));
        v::transport(box, u, next, depth, {true, true, true}, dt, ratio, true,
            [](auto...) { throw std::logic_error("Not periodic"); return M2{}; });
        for (auto& a : next) problems::plane::scatter(a, dt * chi / ratio);
        u.swap(next);
        if (!run.step(dt)) throw std::runtime_error("Uniform M2 update rejected");
        t += dt;
    }
    auto const peak = dist::maximum({error, scale, double(run.traffic().corrected), 0});
    ok &= peak[0] < 2e-14 * peak[1] && (n != 4 || peak[2] > 0);
    if (!dist::rank())
        std::printf("uniform M2 n=%d perturb=%d ratio=%.1f error=%.6g thick=%.0f ok=%d\n",
            n, perturb, ratio, peak[0]/peak[1], peak[2], int(ok));
    return ok;
}

bool setupVotes() {
    bool ok = true;
    auto const last = dist::rank() + 1 == dist::sites();
    for (int which = 0; which < (dist::sites() == 1 ? 1 : 5); ++which) {
        Job job{8, 2, false, false, .08, 1., .012};
        if (last) {
            if (which == 0) job.front = true;
            if (which == 1) job.tree = true;
            if (which == 2) job.ratio = 2;
            if (which == 3) setLengthScale(2.);
        }
        try {
            if (last && which == 4) {
                m::Grid wrongOrder(job);
            } else {
                M2Grid check(job);
            }
            ok = false;
        } catch (std::invalid_argument const&) {}
        if (last && which == 3) setLengthScale(1.);
    }
    return ok;
}

bool same(M2Grid const& run, M2Grid const& reference) {
    bool ok = run.steps() == reference.steps() && run.time() == reference.time();
    run.visit([&](int p, int, Index const& x, M2 const& state) {
        using Bits = std::array<std::uint64_t, 9>;
        ok &= std::bit_cast<Bits>(state) == std::bit_cast<Bits>(reference.sample(p, x));
    });
    return ok;
}


// At the mixed-grid test width all faces are optically thin. The native
// Cartesian stencil needs one transverse copy for this planar solution.
// Re-average each pair of coarse-cell children after every fine step.
// Fluxes internal to a parent cancel and the scatter update is linear.
struct FineControl {
    int n;
    v::Box box;
    std::vector<double> chi;
    std::vector<M2> data, next;
    std::vector<bool> fine;

    explicit FineControl(M2Grid const& run)
      : n(run.job().width)
      , box({2 * n, 1, 1}, {1., .5 / n, .5 / n})
      , chi(2 * n, 5.)
      , data(2 * n)
      , next(2 * n)
      , fine(n) {
        v::Setup const base("gaussian_pulse", 2, n);
        v::Setup const refined("gaussian_pulse", 2, 2 * n);
        for (auto const& [l, region] : run.mesh()) {
            if (!l) continue;
            for (int i = region.lowerBound(0); i < region.upperBound(0); ++i) fine[i / 2] = true;
        }
        for (int i = 0; i < 2 * n; ++i) {
            auto const cell = fine[i / 2] ? refined.initial(i, 0, 0) : base.initial(i / 2, 0, 0);
            std::copy_n(cell.radiation.begin(), 9, data[i].begin());
        }
    }

    void step(double dt) {
        v::transport(box, data, next, chi, {true, true, true}, dt, 1., true,
            [](auto...) { throw std::logic_error("Unexpected boundary"); return M2{}; });
        for (auto& a : next) problems::plane::scatter(a, dt * chi.front());
        data.swap(next);
        for (int i = 0; i < n; ++i) {
            if (fine[i]) continue;
            for (int f = 0; f < 9; ++f) {
                double const mean = .5 * (data[2 * i][f] + data[2 * i + 1][f]);
                data[2 * i][f] = data[2 * i + 1][f] = mean;
            }
        }
    }
};


// Only one cross-owner donor changes. Force the global format to
// expand on the smallest subnormal, then test both retention on veto
// and a return to compact packets after reinitialization.
bool fallback(bool compactAgain) {
    Job const job{4, 2, false, true, 2., 1., .01};
    M2Grid run(job), serial(job, true);
    auto const& mesh = run.mesh();
    amr::ExchangePlanD<3> plan(mesh, job.width, amr::validateLayout(mesh, job.width, 1), false);
    Index target{};
    for (auto const& e : plan.interfaces) {
        auto const [p, i] = e.left;
        if (run.owner(p) == run.owner(e.right.patch)) continue;
        forEach(mesh[p].box, [&](Index const& x) {
            if (int(mesh[p].box.flatten(x)) == i) target = x;
        });
        break;
    }
    bool const last = dist::rank() + 1 == dist::sites();
    bool ok = !run.step(job.end, last);
    auto const compact = run.traffic().bytes;
    auto const packets = run.traffic().packets;
    double const tiny = std::numeric_limits<double>::denorm_min();
    ok &= std::bit_cast<std::uint64_t>(tiny) == 1;
    // With no longitudinal flux the native relative flux tolerance
    // can underflow. Require the owner's decision to match that solve.
    M2 const isolated{1, 0, tiny, 0, 1. / 3, 0, 0, 1. / 3, 0};
    bool supported = true;
    try {
        radiation::closeM2Slab(isolated);
    } catch (std::domain_error const&) {
        supported = false;
    }
    try {
        run.initialize([&](int, Index const& x) {
            auto u = isolated;
            if (x != target) u[2] = 0;
            return u;
        });
        ok &= supported;
    } catch (std::invalid_argument const&) {
        ok &= !supported && same(run, serial);
    }
    // A resolved longitudinal flux keeps the physical closure
    // well-conditioned. Only the donor has a transverse component.
    auto const set = [&](double y) {
        auto const profile = [&](int, Index const& x) {
            return M2{1, .1, x == target ? y : 0., 0, 1. / 3, 0, 0, 1. / 3, 0};
        };
        run.initialize(profile);
        serial.initialize(profile);
    };
    set(tiny);
    ok &= !run.step(job.end, last);
    ok &= same(run, serial);
    auto const wide = run.traffic().bytes - compact;
    ok &= 4 * wide == 9 * compact;
    if (compactAgain) set(0.);
    ok &= run.step(job.end);
    ok &= serial.step(job.end);
    ok &= same(run, serial) && run.traffic().packets == 3 * packets;
    auto const final = run.traffic().bytes - compact - wide;
    ok &= final == (compactAgain ? compact : wide);
    auto const result = dist::maximum({double(!ok), double(compact), double(wide), double(final)});
    ok = !result[0] && (dist::sites() == 1 || result[1] > 0);
    if (!dist::rank())
        std::printf("check M2 subnormal=%.3e isolated=%d compact=%.0f full=%.0f final=%.0f ok=%d\n",
            tiny, supported, result[1], result[2], result[3], ok);
    return ok;
}

bool mixed(bool tree) {
    Job const job{24, 2, false, tree, .08, 1., .06};
    M2Grid run(job), reference(job, true);
    auto const& mesh = run.mesh();
    amr::ExchangePlanD<3> plan(mesh, job.width, amr::validateLayout(mesh, job.width, 1), false);
    std::set<std::array<int, 3>> donors;
    std::set<int> peers;
    std::size_t remote = 0, cross = 0, seams = 0;
    for (auto const& e : plan.interfaces) {
        seams += e.half >= 0;
        if (run.owns(e.left.patch) == run.owns(e.right.patch)) continue;
        ++remote;
        cross += e.half >= 0;
        auto const src = run.owns(e.left.patch) ? e.left : e.right;
        int const dest = int(run.owner(run.owns(e.left.patch) ? e.right.patch : e.left.patch));
        donors.insert({dest, src.patch, src.index});
        peers.insert(dest);
    }
    bool ok = seams > 0;
    bool const last = dist::rank() + 1 == dist::sites();
    // One negative covariance and one valid covariance outside the
    // native polar quadrature support. Both must fail collectively.
    for (M2 const& invalid : {M2{1, 0, 0, 0, .1, .8, 0, .1, 0},
                             M2{1, 0, 0, 0, 1.e-8, 0, 0, .5 * (1 - 1.e-8), 0}}) {
        try {
            run.initialize([&](int, Index const&) {
                return last ? invalid : M2{1, 0, 0, 0, .4, 0, 0, .3, 0};
            });
            ok = false;
        } catch (std::invalid_argument const&) {}
        ok &= same(run, reference);
    }
    double const step = run.maxStep();
    try {
        run.step(last ? (dist::sites() == 1 ? -step : .5 * step) : step);
        ok = false;
    } catch (std::invalid_argument const&) {}
    ok &= same(run, reference);
    ok &= !run.step(step, last);
    ok &= same(run, reference);

    v::Setup const setup(job.name(), 2, job.width);
    long double initial = 0, momentum = 0;
    for (int x = 0; x < job.width; ++x) {
        auto const a = setup.initial(x, 0, 0).radiation;
        initial += a[0];
        momentum += a[1];
    }
    long double const area = job.width * job.width;
    FineControl control(run);
    double delta = 0, scale = 0, anisotropy = 0;
    long double residual = 0;
    for (;;) {
        long double energy = 0, flux = 0;
        reference.visit([&](int, int l, Index const& x, M2 const& a) {
            ok &= a[0] >= 0 && std::abs(a[1]) <= (1 + 1.e-13) * a[0] && a[2] == 0 && a[3] == 0;
            double const zz = a[0] - a[4] - a[7];
            ok &= a[5] == 0 && a[6] == 0 && a[8] == 0 && a[7] >= 0 && zz >= 0 &&
                std::abs(a[7] - zz) <= 2.e-14 * a[0] && a[1] * a[1] <= (1 + 2.e-14) * a[0] * a[4];
            auto const& expected = control.data[x[0] << (1 - l)];
            for (int f = 0; f < 9; ++f) delta = std::max(delta, std::abs(expected[f] - a[f]));
            scale = std::max(scale, expected[0]);
            anisotropy = std::max(anisotropy, std::abs(a[4] - a[0] / 3));
            energy += l ? .125 * a[0] : a[0];
            flux += l ? .125 * a[1] : a[1];
        });
        residual = std::max({residual, std::abs(energy / area - initial) / initial,
            std::abs(flux / area - momentum) / initial});
        if (run.time() == job.end) break;
        double const dt = std::min(job.end - run.time(), step);
        control.step(dt);
        if (!run.step(dt)) throw std::runtime_error("Unexpected mixed-grid veto");
        if (!reference.step(dt)) throw std::runtime_error("Unexpected serial veto");
        ok &= same(run, reference);
    }
    auto const& t = run.traffic();
    // Check that one of the cross-owner coarse/fine interfaces has
    // a resolved energy jump, beyond counting unequal state vectors.
    double jump = 0;
    for (auto const& e : plan.interfaces) {
        if (e.axis != 0 || e.half < 0 || run.owns(e.left.patch) == run.owns(e.right.patch)) continue;
        auto const& left = mesh[e.left.patch].box;
        auto const& right = mesh[e.right.patch].box;
        // The two profiles are planar. Sample either transverse point
        // in each donor box on opposite sides of the same x-interface.
        double const a = reference.sample(e.left.patch,
            {left.upperBound(0) - 1, left.lowerBound(1), left.lowerBound(2)})[0];
        double const b = reference.sample(e.right.patch,
            {right.lowerBound(0), right.lowerBound(1), right.lowerBound(2)})[0];
        jump = std::max(jump, std::abs(a - b));
    }
    auto const attempts = std::size_t(run.steps() + 1);
    ok &= !cross || jump > 1.e-12 * initial / job.width;
    ok &= delta < 3.e-14 * scale && anisotropy > 1.e-4 * scale;
    ok &= residual < 2.e-13 && run.steps() == 11 && t.vetoes == 1;
    ok &= t.remote == remote && t.mixed == cross && t.packets == attempts * peers.size() &&
        t.bytes == attempts * donors.size() * 4 * sizeof(double);
    auto const peak = dist::maximum({double(!ok), double(t.mixed), double(t.active), double(t.bytes)});
    ok = !peak[0] && (dist::sites() == 1 || (peak[1] && peak[2] && peak[3]));
    if (!dist::rank())
        std::printf("owner M2 tree=%d validated=%d relative=%.5g residual=%.5Lg mixed=%.0f "
            "active=%.0f bytes=%.0f ok=%d\n", tree, !peak[0], delta / scale, residual, peak[1], peak[2], peak[3], ok);
    return ok;
}

bool outputTest(bool tree) {
    Job job{24, 2, false, tree, .08, 2., .12, 5};
    M2Grid reference({24, 2, false, tree, .08, 1., .06}, true);
    bool ok = true;
    std::vector<long long> steps;
    auto const summary = m::launch<M2>(job, [&](auto const& rows, long long step, double time, bool final) {
        while (reference.steps() < step) {
            if (!reference.step(std::min(.06 - reference.time(), reference.maxStep())))
                throw std::runtime_error("Unexpected reference veto");
        }
        steps.push_back(step);
        ok &= time == reference.time() * 2 && final == (time == job.end);
        std::array<std::array<long double, 9>, 24> average{};
        reference.visit([&](int, int l, Index const& x, M2 const& a) {
            for (int f = 0; f < 9; ++f) average[x[0] >> l][f] += l ? .125 * a[f] : a[f];
        });
        double peak = 0;
        for (auto const& a : rows.base) peak = std::max(peak, a[0]);
        for (int i = 0; i < job.width; ++i) {
            for (int f = 0; f < 9; ++f)
                ok &= std::abs(rows[i][f] - average[i][f] / 576.) < 2.e-14 * peak;
            auto const& b = rows[job.width - i - 1];
            for (int f = 0; f < 9; ++f)
                ok &= std::abs(rows[i][f] - (f == 1 ? -b[f] : b[f])) < 2.e-14 * peak;
        }
    });
    ok &= steps == std::vector<long long>{0, 5, 10, 11};
    ok &= summary.cells > summary.fine && summary.fine > 0;
    ok &= summary.cells - 7 * summary.fine / 8 == 24 * 24 * 24;
    if (dist::sites() > 1)
        ok &= summary.mixed && summary.active && summary.bytes && summary.packets &&
            summary.outputBytes && summary.outputPackets == steps.size() * (dist::sites() - 1);
    else ok &= !summary.faces && !summary.bytes && !summary.outputBytes;
    summary.print(reference.steps(), 2);
    std::printf("check M2 profile tree=%d ok=%d\n", tree, ok);
    return ok;
}

}    // namespace

bool checkVolumeM2() {
    bool ok = setupVotes();
    ok &= fallback(false);
    ok &= fallback(true);
    ok &= uniform(16, false, 1);
    ok &= uniform(4, false, 1);
    ok &= uniform(4, true, 2);
    for (bool tree : {false, true}) ok &= mixed(tree);
    return ok;
}

HPX_PLAIN_ACTION(checkVolumeM2, checkVolumeM2Action);

int main(int argc, char** argv) {
    hpx::init_params params;
    params.cfg = {"hpx.stacks.small_size=1048576"};
    hpx::program_options::options_description options("FV volume M2");
    options.add_options()("sites", hpx::program_options::value<int>()->default_value(1),
        "Expected number of HPX localities");
    params.desc_cmdline = options;
    return hpx::init([](hpx::program_options::variables_map& vm) {
        auto const sites = dist::sites();
        bool ok = sites <= 3 && int(sites) == vm["sites"].as<int>();
        if (ok) {
            std::vector<hpx::future<bool>> results;
            for (auto const& peer : hpx::find_remote_localities())
                results.push_back(hpx::async<checkVolumeM2Action>(peer));
            ok = checkVolumeM2();
            for (auto& result : results) ok &= result.get();
            for (bool tree : {false, true}) ok &= outputTest(tree);
        }
        hpx::finalize();
        return ok ? 0 : 1;
    }, argc, argv, params);
}
