#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <set>
#include <stdexcept>
#include <string_view>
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
using v::M1;
using v::Index;
using m::Grid;
using m::Job;

bool uniform(bool front, int n, bool perturb, double ratio) {
    Job const job{n, 2, front, true, 2., ratio, front ? .15 : .2};
    Grid run(job);
    v::Setup const setup(job.name(), 1, n);
    v::Box const box({n,n,n}, {1,1,1});
    auto const profile = [&](int, Index const& x) {
        auto const s = setup.initial(x[0], x[1], x[2]);
        M1 u;
        std::copy_n(s.radiation.begin(), 4, u.begin());
        if (perturb) {
            u[0] *= 1 + .03 * std::sin(x[1] + 2. * x[2]);
            u[2] = .015 * u[0] * std::cos(x[1]);
            u[3] = .02 * u[0] * std::sin(x[2]);
        }
        return u;
    };
    if (perturb) run.initialize(profile);
    std::vector<M1> u(box.size()), next(box.size());
    double const chi = setup.opacity(0).chi;
    std::vector<double> depth(box.size(), chi);
    for (int i = 0; i < box.size(); ++i) u[i] = profile(0, box.index(i));
    double error = 0, scale = 0;
    bool ok = true;
    for (double t = 0;;) {
        run.visit([&](int, int l, Index const& x, M1 const& state) {
            ok &= l == 0;
            int const i = x[0] + n * (x[1] + n * x[2]);
            for (int f = 0; f < 4; ++f) {
                error = std::max(error, std::abs(state[f] - u[i][f]));
                scale = std::max(scale, std::abs(u[i][f]));
            }
        });
        if (t == job.end) break;
        double const dt = std::min(job.end - t, box.step() / (1 / ratio));
        v::transport(box, u, next, depth, {true,true,true}, dt, ratio, true,
            [](auto...) { throw std::logic_error("Not periodic"); return M1{}; });
        for (auto& a : next) problems::plane::scatter(a, dt * chi / ratio);
        u.swap(next);
        ok &= run.step(dt);
        t += dt;
    }
    auto const peak = dist::maximum({error, scale, double(run.traffic().corrected), 0});
    ok &= peak[0] < 2e-14 * peak[1] && (n != 4 || front || peak[2] > 0);
    if (!dist::rank())
        std::printf("uniform front=%d n=%d perturb=%d ratio=%.1f error=%.6g thick=%.0f ok=%d\n",
            front, n, perturb, ratio, peak[0]/peak[1], peak[2], int(ok));
    return ok;
}

bool setupVotes() {
    bool ok = true;
    auto const last = dist::rank() + 1 == dist::sites();
    for (int which = 0; which < (dist::sites() == 1 ? 1 : 5); ++which) {
        Job job{8, 2, true, false, .08, 1., .012};
        if (last) {
            if (which == 0) job.block = 3;
            if (which == 1) job.tree = true;
            if (which == 2) job.end *= 2;
            if (which == 3) job.interval = 1;
            if (which == 4) setLengthScale(2.);
        }
        try {
            Grid check(job);
            ok = false;
        } catch (std::invalid_argument const&) {}
        if (which == 4 && last) setLengthScale(1.);
    }
    return ok;
}

bool same(Grid const& run, Grid const& reference) {
    bool ok = run.steps() == reference.steps() && run.time() == reference.time();
    run.visit([&](int p, int, Index const& x, M1 const& state) {
        using Bits = std::array<std::uint64_t, 4>;
        ok &= std::bit_cast<Bits>(state) == std::bit_cast<Bits>(reference.sample(p, x));
    });
    return ok;
}


// Independent check of mixed-face areas on a nonplanar field. At
// these widths all faces are optically thin. Start a native FV step
// with each coarse state copied to its eight children. Internal fluxes
// cancel in their mean, and scattering is linear with constant depth.
bool fineControl(bool front) {
    Job const job{24, 2, front, front, .08, 1., .06};
    Grid run(job), serial(job, true);
    auto const profile = [](int l, Index const& x) {
        return M1{1. + .1 * std::sin(x[0] + 2. * x[1] - x[2]),
            .05 * std::cos(x[0] - x[1]), .06 * std::sin(x[2] + l), .08 * std::cos(x[2] - x[0])};
    };
    run.initialize(profile);
    serial.initialize(profile);
    double const dt = run.maxStep();
    bool ok = run.step(dt);
    ok &= serial.step(dt);
    ok &= same(run, serial);
    if (dist::rank()) return ok;
    int const n = 2 * job.width;
    v::Box const fine({n, n, n}, {1, 1, 1});
    double const chi = v::Setup(job.name(), 1, job.width).opacity(0).chi;
    ok &= chi < job.width;
    std::vector<M1> input(fine.size()), result(fine.size());
    auto const children = [&](int l, Index const& x, auto const& visit) {
        int const r = 2 - l;
        for (int k = 0; k < r; ++k)
            for (int j = 0; j < r; ++j)
                for (int i = 0; i < r; ++i)
                    visit(x[0] * r + i + n * (x[1] * r + j + n * (x[2] * r + k)));
    };
    serial.visit([&](int, int l, Index const& x, M1 const&) {
        auto const u = profile(l, x);
        children(l, x, [&](int i) { input[i] = u; });
    });
    v::transport(fine, input, result, std::vector<double>(fine.size(), chi), {true, true, true},
        dt, job.ratio, true, [](auto...) { throw std::logic_error("Not periodic"); return M1{}; });
    for (auto& u : result) problems::plane::scatter(u, dt * chi / job.ratio);
    double error = 0;
    serial.visit([&](int, int l, Index const& x, M1 const& u) {
        M1 average{};
        children(l, x, [&](int i) { v::add(average, l ? 1. : .125, result[i]); });
        for (int f = 0; f < 4; ++f) error = std::max(error, std::abs(u[f] - average[f]));
    });
    std::printf("physical mixed front=%d absolute_error=%.6g\n", front, error);
    return ok && error < 4.e-15;
}

bool mixed(bool front, bool tree) {
    Job const job{24, 2, front, tree, .08, 1., .06};
    Grid run(job), reference(job, true);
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
    try {
        run.initialize([&](int, Index const&) {
            return last ? M1{1, 2, 0, 0} : M1{1, 0, 0, 0};
        });
        ok = false;
    } catch (std::invalid_argument const&) {}
    ok &= same(run, reference);
    double const step = run.maxStep();
    try {
        run.step(last ? (dist::sites() == 1 ? -step : .5 * step) : step);
        ok = false;
    } catch (std::invalid_argument const&) {}
    ok &= same(run, reference);
    ok &= !run.step(step, last);
    ok &= same(run, reference);

    v::Setup const setup(job.name(), 1, job.width);
    long double initial = 0, momentum = 0;
    for (int x = 0; x < job.width; ++x) {
        auto const a = setup.initial(x, 0, 0).radiation;
        initial += a[0];
        momentum += a[1];
    }
    long double const area = job.width * job.width;
    long double residual = 0;
    for (;;) {
        long double energy = 0, flux = 0;
        reference.visit([&](int, int l, Index const&, M1 const& a) {
            ok &= a[0] >= 0 && std::abs(a[1]) <= (1 + 1.e-13) * a[0] && a[2] == 0 && a[3] == 0;
            energy += l ? .125 * a[0] : a[0];
            flux += l ? .125 * a[1] : a[1];
        });
        residual = std::max({residual, std::abs(energy / area - initial) / initial,
            std::abs(flux / area - momentum) / initial});
        if (run.time() == job.end) break;
        double const dt = std::min(job.end - run.time(), step);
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
    ok &= residual < 2.e-13 && run.steps() == 11 && t.vetoes == 1;
    ok &= t.remote == remote && t.mixed == cross && t.packets == attempts * peers.size() &&
        t.bytes == attempts * donors.size() * 4 * sizeof(double);
    auto const peak = dist::maximum({double(!ok), double(t.mixed), double(t.active), double(t.bytes)});
    ok = !peak[0] && (dist::sites() == 1 || (peak[1] && peak[2] && peak[3]));
    if (!dist::rank())
        std::printf("owner front=%d tree=%d validated=%d residual=%.5Lg mixed=%.0f "
            "active=%.0f bytes=%.0f ok=%d\n", front, tree, !peak[0], residual, peak[1], peak[2], peak[3], ok);
    return ok;
}

bool outputTest(bool front, bool tree) {
    Job job{24, 2, front, tree, .08, 2., .12, 5};
    Grid reference({24, 2, front, tree, .08, 1., .06}, true);
    bool ok = true;
    std::vector<long long> steps;
    auto const summary = m::launch(job, [&](m::Profile const& rows, long long step, double time, bool final) {
        while (reference.steps() < step) {
            if (!reference.step(std::min(.06 - reference.time(), reference.maxStep())))
                throw std::runtime_error("Unexpected reference veto");
        }
        steps.push_back(step);
        ok &= time == reference.time() * 2 && final == (time == job.end);
        std::array<std::array<long double, 4>, 24> average{};
        reference.visit([&](int, int l, Index const& x, M1 const& a) {
            for (int f = 0; f < 4; ++f) average[x[0] >> l][f] += l ? .125 * a[f] : a[f];
        });
        double peak = 0;
        for (auto const& a : rows.base) peak = std::max(peak, a[0]);
        for (int i = 0; i < job.width; ++i) {
            for (int f = 0; f < 4; ++f)
                ok &= std::abs(rows[i][f] - average[i][f] / 576.) < 2.e-14 * peak;
            if (!front) {
                auto const& b = rows[job.width - i - 1];
                ok &= std::abs(rows[i][0] - b[0]) < 2.e-14 * peak;
                ok &= std::abs(rows[i][1] + b[1]) < 2.e-14 * peak;
            }
        }
    });
    ok &= steps == std::vector<long long>{0, 5, 10, 11};
    ok &= summary.cells > summary.fine && summary.fine > 0;
    ok &= summary.cells - 7 * summary.fine / 8 == 24 * 24 * 24;
    if (dist::sites() > 1)
        ok &= summary.mixed && summary.active && summary.bytes && summary.packets &&
            summary.outputBytes && summary.outputPackets == steps.size() * (dist::sites() - 1);
    else ok &= !summary.faces && !summary.bytes && !summary.outputBytes;
    summary.print(reference.steps());
    std::printf("check profile front=%d tree=%d ok=%d\n", front, tree, ok);
    return ok;
}

bool reports() {
    Job const faulty{8, 2, true, false, .08, 1., .012, 0, true};
    bool ok = false;
    try {
        m::launch(faulty, [](auto const&, auto...) { throw std::runtime_error("output veto"); });
    } catch (std::runtime_error const& error) {
        ok = std::string_view(error.what()) == "output veto";
    }
    int frames = 0;
    m::launch(faulty, [&](auto const&, long long, double, bool) { ++frames; });
    ok &= frames == 2;
    for (bool front : {true, false})
        for (bool tree : {false, true}) ok &= outputTest(front, tree);
    return ok;
}

}    // namespace

bool checkVolumeM1() {
    bool ok = setupVotes();
    for (bool front : {true, false}) {
        ok &= fineControl(front);
        ok &= uniform(front, 16, false, 1);
        ok &= uniform(front, 8, true, 2);
        if (!front) ok &= uniform(front, 4, false, 1);
        for (bool tree : {false, true}) ok &= mixed(front, tree);
    }
    return ok;
}

HPX_PLAIN_ACTION(checkVolumeM1, checkVolumeM1Action);

int main(int argc, char** argv) {
    hpx::init_params params;
    params.cfg = {"hpx.stacks.small_size=1048576"};
    hpx::program_options::options_description options("FV volume M1");
    options.add_options()("sites", hpx::program_options::value<int>()->default_value(1),
        "Expected number of HPX localities");
    params.desc_cmdline = options;
    return hpx::init([](hpx::program_options::variables_map& vm) {
        auto const sites = dist::sites();
        bool ok = sites <= 3 && int(sites) == vm["sites"].as<int>();
        if (ok) {
            std::vector<hpx::future<bool>> results;
            for (auto const& peer : hpx::find_remote_localities())
                results.push_back(hpx::async<checkVolumeM1Action>(peer));
            ok = checkVolumeM1();
            for (auto& result : results) ok &= result.get();
            ok &= reports();
        }
        hpx::finalize();
        return ok ? 0 : 1;
    }, argc, argv, params);
}
