// Marshak baths, Su-Olson sources, stationary material and owner budgets.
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

namespace wall_test {
namespace v = problems::volume;
namespace m = v::adaptive_m1;
namespace d = amr::distributed;
using v::Index;
using m::Job;
using m::OwnerGrid;

template <class U>
constexpr int order = m::momentOrder<U>;

template <class U>
U initial(v::Setup const& p, Index const& x) {
    auto const s = p.initial(x[0], x[1], x[2]);
    U u;
    std::copy_n(s.radiation.begin(), u.size(), u.begin());
    return u;
}

// Solve the two-by-two linear system directly and damp the deviations
// from isotropy. No call to the owner's source implementation.
template <class U>
void source(U& u, double& heat, double dt, double ratio, bool su) {
    long double const z = (su ? 1.L : 100.L) * dt / ratio;
    long double const a = u[0], b = heat;
    long double const den = 1 + (1 + ratio) * z;
    long double const energy = ((1 + ratio * z) * a + z * b) / den;
    heat = double(((1 + z) * b + ratio * z * a) / den);
    u[0] = double(energy);
    for (std::size_t k = 1; k < u.size(); ++k) {
        bool const diagonal = k == 4 || k == 7;
        long double const prior = u[k] - (diagonal ? a / 3 : 0);
        u[k] = double(prior / (1 + z) + (diagonal ? energy / 3 : 0));
    }
}

// With specular reflection only moments odd in x carry an outward
// numerical flux. Evaluate by parity instead of mirroring a packet.
template <class U>
U reflecting(U const& u, U const& f, int sign) {
    U wall{};
    for (int k : {1, 5, 6, 9, 12, 13})
        if (k < int(u.size())) wall[k] = u[k] + sign * f[k];
    return wall;
}

template <class U>
bool uniform(bool perturb, bool su) {
    int const n = perturb ? 4 : 12;
    Job const job{n, 2, false, true, 2., perturb ? 2. : 1.,
        perturb ? .0001 : (su ? 11.125 : .25), 0, false, false, !su, su};
    OwnerGrid<U> grid(job);
    v::Setup const p(job.name(), order<U>, n);
    double const length = su ? 30. : 1.;
    v::Box const box({n, n, n}, {length, length, length});
    std::vector<U> data(box.size()), next(box.size());
    std::vector<double> chi(data.size(), su ? 1. : 100.), heat(data.size(), su ? 1.e-10 : 1.e-12);
    auto const index = [=](Index const& x) { return x[0] + n * (x[1] + n * x[2]); };
    for (int i = 0; i < box.size(); ++i) {
        auto const x = box.index(i);
        data[i] = initial<U>(p, x);
        if (perturb) {
            double const q = std::sin(x[0] + 2. * x[1] + 3. * x[2]);
            heat[i] = .4 - .01 * q;
            data[i] = U{1. + .02 * q, .02, .01 * q, -.01};
            if constexpr (order<U> > 1) {
                data[i][4] = .34;
                data[i][5] = .002;
                data[i][7] = .33;
                data[i][8] = .001 * q;
            }
            if constexpr (order<U> == 3) {
                data[i][9] = .012;
                data[i][10] = .003 * q;
                data[i][12] = .004;
                data[i][13] = -.001;
                data[i][15] = -.002;
            }
        }
    }
    if (perturb)
        grid.initialize([&](int, Index const& x) { return data[index(x)]; },
            [&](int, Index const& x) {
                v::Gas g{};
                g[4] = heat[index(x)];
                return g;
            });
    bool ok = true;
    double error = 0, material = 0;
    long double net = 0;
    auto const boundary = [&](int, Index, int axis, int sign, U const& u, U const& f) {
        if (axis != 0) throw std::logic_error("Unexpected nonperiodic axis");
        if (su) return reflecting(u, f, sign);
        return v::marshakFace(u, sign, p.bath(sign));
    };
    for (double t = 0; t < job.end;) {
        double const dt = std::min(job.end - t, box.step() / (1 / job.ratio));
        net += v::transport(box, data, next, chi, {false, true, true}, dt, job.ratio, true, boundary);
        for (int i = 0; i < box.size(); ++i) {
            if (su) {
                auto const x = box.index(i);
                double const power = p.initial(x[0], x[1], x[2]).source;
                v::isotropic(next[i], power * std::clamp(p.sourceEnd - t, 0., dt) / job.ratio);
            }
            source(next[i], heat[i], dt, job.ratio, su);
        }
        data.swap(next);
        if (!grid.step(dt)) throw std::runtime_error("Uniform wall step failed");
        if (su) ok &= net == 0 && grid.boundaryEnergy() == std::array<long double, 2>{};
        grid.visit([&](int patch, int level, Index const& x, U const& a) {
            int const i = index(x);
            ok &= !level;
            for (std::size_t k = 0; k < a.size(); ++k)
                error = std::max(error, std::abs(a[k] - data[i][k]));
            material = std::max(material, std::abs(grid.heat(patch, x) - heat[i]));
            if (!perturb && grid.steps() == 2 && x[0] == n - 1)
                ok &= std::abs(a[0] - (su ? 1.e-10 : 1.e-12)) < 1.e-24;
        });
        t += dt;
    }
    auto const result = d::maximum({double(!ok), error, material, double(grid.traffic().corrected)});
    ok = !result[0] && result[1] < 5.e-14 && result[2] < 5.e-14;
    // The cold uniform Marshak control has no corrected donor.
    if (!su || perturb) ok &= (result[3] > 0) == perturb;
    if (!d::rank())
        std::printf("uniform %s M%d perturb=%d radiation=%.6g heat=%.6g net=%.6Lg corrected=%.0f ok=%d\n",
            su ? "olson" : "wall", order<U>, perturb, result[1], result[2], net / box.size(), result[3], ok);
    return ok;
}

template <class U>
struct Cell {
    U rad;
    double heat = 1.e-12;
};

// One cell per x interval with its own physical width. Accumulate the
// complete GLF flux once at each face, including the isotropic donor
// correction. Use neither the patch graph nor its oriented increments.
template <class U>
struct Line {
    v::Setup base, fine;
    std::vector<int> map;
    std::vector<double> width;
    std::vector<Cell<U>> cells;
    std::array<long double, 2> gain{};
    int corrected = 0;
    bool su;
    double time = 0;

    explicit Line(OwnerGrid<U> const& grid)
      : base(grid.job().name(), m::momentOrder<U>, grid.job().width)
      , fine(grid.job().name(), m::momentOrder<U>, 2 * grid.job().width)
      , map(fine.width)
      , su(grid.job().suOlson) {
        std::vector<bool> refined(base.width);
        for (auto const& [level, box] : grid.mesh())
            if (level)
                for (int i = box.lowerBound(0); i < box.upperBound(0); ++i) refined[i / 2] = true;
        for (int i = 0; i < fine.width;) {
            int const stride = refined[i / 2] ? 1 : 2;
            map[i] = map[i + stride - 1] = int(cells.size());
            cells.push_back({initial<U>(stride == 1 ? fine : base, {i / stride, 0, 0}), su ? 1.e-10 : 1.e-12});
            width.push_back(base.length * stride / fine.width);
            i += stride;
        }
    }

    void step(double dt, double ratio) {
        int const n = int(cells.size());
        std::vector<U> physical(n), flux(n + 1);
        for (int i = 0; i < n; ++i) physical[i] = v::fluxes(cells[i].rad, true)[0];
        flux[0] = su ? reflecting(cells.front().rad, physical.front(), -1) :
            v::marshakFace(cells.front().rad, -1, 4.);
        for (auto& f : flux[0]) f = -f;
        flux[n] = su ? reflecting(cells.back().rad, physical.back(), 1) :
            v::marshakFace(cells.back().rad, 1, 1.e-12);
        gain[0] += dt * flux[0][0];
        gain[1] -= dt * flux[n][0];
        for (int i = 0; i + 1 < n; ++i) {
            int const j = i + 1;
            auto const& a = cells[i].rad;
            auto const& b = cells[j].rad;
            auto& f = flux[j];
            for (std::size_t k = 0; k < f.size(); ++k)
                f[k] = .5 * (physical[i][k] + physical[j][k] + (a[k] - b[k]));
            double const depth = (su ? .5 : 50.) * (width[i] + width[j]);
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
        double x = 0;
        for (int i = 0; i < n; ++i) {
            auto& a = cells[i];
            for (std::size_t k = 0; k < a.rad.size(); ++k)
                a.rad[k] += dt / (width[i] * ratio) * (flux[i][k] - flux[i + 1][k]);
            if (su && x < .5 && time < 10.) {
                // Integrate the geometrical overlap in x and t directly.
                double const dx = std::min(.5, x + width[i]) - x;
                double const span = std::min(time + dt, 10.) - time;
                double const deposit = dx * span / (width[i] * ratio);
                a.rad[0] += deposit;
                if constexpr (order<U> > 1) {
                    a.rad[4] += deposit / 3;
                    a.rad[7] += deposit / 3;
                }
            }
            x += width[i];
            source(a.rad, a.heat, dt, ratio, su);
        }
        time += dt;
    }
};

Job settings(bool tree, bool su) {
    if (su) return {12, 2, false, tree, .08, tree ? 1.6 : 1., 11.125, 5, false, false, false, true};
    double const r = tree ? 2. : 1.;
    return {12, 2, false, tree, .08, r, .25 * r, 5, false, false, true};
}

bool equal(auto const& a, auto const& b) {
    return std::memcmp(a.data(), b.data(), a.size() * sizeof(double)) == 0;
}

template <class U>
bool mixed(bool tree, bool su) {
    auto const job = settings(tree, su);
    double const r = job.ratio;
    bool const last = d::rank() + 1 == d::sites();
    bool ok = true;
    if (d::sites() > 1) {
        auto inconsistent = job;
        if (last) inconsistent.suOlson = inconsistent.marshak = false;
        try {
            OwnerGrid<U> bad(inconsistent);
            ok = false;
        } catch (std::invalid_argument const&) {}
    }
    OwnerGrid<U> run(job), serial(job, true);
    Line<U> control(run);
    auto const& mesh = run.mesh();
    amr::ExchangePlanD<3> plan(mesh, job.width, amr::validateLayout(mesh, job.width, 1, job.topology()), false);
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
            match &= run.heat(p, x) == serial.heat(p, x);
        });
        return match;
    };
    // A bad wall setting or a single owner's bad heat must abort collectively.
    try {
        run.initialize([&](int, Index const&) { return control.cells.front().rad; },
            [&](int, Index const&) {
                v::Gas g{};
                // The last site can be empty. Target a known owner.
                g[4] = run.owns(0) ? -1. : .5;
                return g;
            });
        ok = false;
    } catch (std::invalid_argument const&) {}
    ok &= unchanged();
    double const length = su ? 30. : 1.;
    ok &= control.width.front() == length / (2 * job.width) && control.width.back() == length / job.width;
    ok &= std::abs(.8 * length / (3 * 2 * job.width) * r - run.maxStep()) < 2.e-16;
    long double localPower = 0;
    if (su) {
        run.visit([&](int, int level, Index const& x, U const&) {
            long double const h = 30.L / (job.width << level);
            long double const width = std::max(0.L, std::min(.5L, h * (x[0] + 1)) - h * x[0]);
            localPower += width * h * h;
        });
    }
    long double budget = 0, walls = 0, injection = 0;
    bool clipped = false;
    double radiation = 0, heat = 0;
    while (run.time() < job.end) {
        double const dt = std::min(job.end - run.time(), run.maxStep());
        auto const prior = run.sourceEnergy();
        double const start = run.time();
        if (run.steps() == (su && tree ? 18 : 1)) {
            auto const before = run.boundaryEnergy();
            // The octree Su-Olson trial spans the cutoff. Repeat it at
            // the accepted dt after the last locality vetoes the trial.
            ok &= !run.step(su && tree ? dt : .5 * dt, last);
            ok &= unchanged() && before == run.boundaryEnergy() && prior == run.sourceEnergy();
        }
        control.step(dt, r);
        if (!run.step(dt) || !serial.step(dt)) throw std::runtime_error("Unexpected mixed wall veto");
        ok &= unchanged();
        long double e = 0;
        serial.visit([&](int p, int level, Index const& x, U const& a) {
            auto const& expected = control.cells[control.map[x[0] << (1 - level)]];
            double const g = serial.heat(p, x);
            for (std::size_t k = 0; k < a.size(); ++k)
                radiation = std::max(radiation, std::abs(a[k] - expected.rad[k]));
            heat = std::max(heat, std::abs(g - expected.heat));
            ok &= g > 0 && a[0] > 0 && std::abs(a[1]) <= a[0] && a[2] == 0 && a[3] == 0;
            e += (level ? .125L : 1.L) * (g + r * a[0]);
        });
        auto const& q = serial.boundaryEnergy();
        if (su) {
            if (start < 10. && run.time() > 10. + 1.e-6) clipped = true;
            if (start >= 10.) ok &= prior == run.sourceEnergy();
            double const duration = std::min(10., run.time());
            ok &= q == std::array<long double, 2>{} && run.boundaryEnergy() == q;
            ok &= std::abs(localPower * duration - run.sourceEnergy()) < 1.e-11L;
            injection = std::max(injection, std::abs(450.L * duration - serial.sourceEnergy()));
        } else if (run.steps() == 1) {
            ok &= std::abs(q[0] - dt * (1 - 1.e-12L / 4)) < 2.e-17;
            ok &= std::abs(q[1]) < 1.e-27;
        }
        for (int i : {0, 1}) walls = std::max(walls, std::abs(q[i] - control.gain[i]));
        long double const volume = job.width * job.width * job.width;
        if (su) {
            long double const expected = (1 + r) * 1.e-10L + std::min(run.time(), 10.) / 60.L;
            budget = std::max(budget, std::abs(e / volume - expected));
        } else {
            budget = std::max(budget, std::abs(e / volume - (1 + r) * 1.e-12L - q[0] - q[1]));
        }
    }
    ok &= budget < 3.e-15 && walls < 3.e-15 && control.corrected > 0;
    if (su) ok &= (!tree || clipped) && injection < 1.e-11L && control.cells.front().heat > .1;
    else ok &= control.gain[0] > .2 && control.gain[1] < 0 && control.cells.front().heat > .1;
    ok &= radiation < 5.e-14 && heat < 5.e-14;
    auto const& t = run.traffic();
    auto const fields = std::is_same_v<U, v::M1> ? 4 : m::planarFields<U>.size();
    std::size_t const attempts = (su ? (tree ? 21 : 34) : 23) + 1;
    ok &= run.steps() == int(attempts) - 1 && t.vetoes == 1 && t.mixed == cross;
    ok &= t.bytes == attempts * fields * sizeof(double) * donors.size() && t.packets == attempts * peers.size();
    auto const result = d::maximum({double(!ok), double(cross), double(t.active), double(t.bytes)});
    ok = !result[0] && (d::sites() == 1 || (result[1] && result[2] && result[3]));
    if (!d::rank())
        std::printf("mixed %s M%d tree=%d r=%g rad=%.5g heat=%.5g budget=%.5Lg walls=%.5Lg "
            "dose_err=%.5Lg left=%.10Lg right=%.10Lg mixed=%.0f active=%.0f max_bytes=%.0f ok=%d\n",
            su ? "olson" : "wall", order<U>, tree, r, radiation, heat, budget, walls, injection,
            control.gain[0], control.gain[1],
            result[1], result[2], result[3], ok);
    return ok;
}

template <class U>
bool report(bool tree, bool su) {
    auto const job = settings(tree, su);
    OwnerGrid<U> serial(job, true);
    Line<U> reference(serial);
    std::vector<long long> steps;
    bool ok = true;
    double t = 0;
    long long j = 0;
    auto const summary = m::launch<U>(job, [&](auto const& rows, long long step, double time, bool final) {
        steps.push_back(step);
        while (j < step) {
            double const dt = std::min(job.end - t, serial.maxStep());
            reference.step(dt, job.ratio);
            t += dt;
            ++j;
        }
        ok &= time == t && final == (time == job.end);
        ok &= rows.gas.base.size() == (final ? std::size_t(job.width) : 0);
        for (int i = 0; i < job.width; ++i) {
            auto const& a = reference.cells[reference.map[2 * i]];
            auto const& b = reference.cells[reference.map[2 * i + 1]];
            for (std::size_t k = 0; k < a.rad.size(); ++k)
                ok &= std::abs(rows[i][k] - .5 * (a.rad[k] + b.rad[k])) < 5.e-14;
            if (final) ok &= std::abs(rows.gas[i][4] - .5 * (a.heat + b.heat)) < 5.e-14;
        }
        if (final)
            for (int i : {0, 1}) ok &= std::abs(rows.boundary[i] - reference.gain[i]) < 3.e-15;
        if (su) ok &= rows.boundary == std::array<long double, 2>{} &&
            std::abs(rows.source - (final ? 4500.L : 0.L)) < 1.e-11L;
    });
    if (!su) ok &= steps == std::vector<long long>{0, 5, 10, 15, 20, 23};
    else if (tree) ok &= steps == std::vector<long long>{0, 5, 10, 15, 20, 21};
    else ok &= steps == std::vector<long long>{0, 5, 10, 15, 20, 25, 30, 34};
    ok &= summary.fine > 0 && summary.cells > summary.fine && summary.corrected > 0;
    if (d::sites() > 1) {
        ok &= summary.active && summary.mixed && summary.bytes && summary.packets;
        auto const& mesh = serial.mesh();
        auto const owners = d::partition(mesh, 1, d::sites(), false, AmrPartition::level);
        std::set<std::array<int, 3>> planes;
        std::set<int> senders;
        for (int p = 0; p < serial.patches(); ++p) {
            if (!owners[p]) continue;
            senders.insert(int(owners[p]));
            auto const& [level, box] = mesh[p];
            for (int x = box.lowerBound(0); x < box.upperBound(0); ++x)
                planes.insert({int(owners[p]), level, x});
        }
        // Every peer sends counters and wall integrals or the source, including
        // an empty peer when the two-patch layout runs on three sites.
        auto const fields = steps.size() * m::planarFields<U>.size() + 1;
        ok &= summary.outputPackets == (steps.size() - 1) * senders.size() + d::sites() - 1;
        ok &= summary.outputBytes == sizeof(double) * (fields * planes.size() + (su ? 7 : 8) * (d::sites() - 1));
        ok &= senders.size() + 1 == (tree ? d::sites() : std::size_t(2));
    }
    summary.print(j, order<U>);
    return ok;
}

// Integrate the incoming half-sphere of a bath of energy density four.
// Subtraction cancels the outgoing contribution for an arbitrary cell.
template <class U>
bool incoming() {
    auto const u = initial<U>(v::Setup{"marshak", order<U>, 12}, {});
    for (int sign : {-1, 1}) {
        U expected{};
        expected[0] = -1.;
        expected[1] = sign * (2. / 3.);
        if constexpr (order<U> > 1) {
            expected[4] = -.5;
            expected[7] = -.25;
        }
        if constexpr (order<U> == 3) {
            expected[9] = sign * .4;
            expected[12] = sign * (2. / 15.);
        }
        auto const hot = v::marshakFace(u, sign, 4.);
        auto const cold = v::marshakFace(u, sign, 0.);
        for (std::size_t k = 0; k < u.size(); ++k)
            if (!(std::abs(hot[k] - cold[k] - expected[k]) < 5.e-16)) return false;
    }
    return true;
}

bool verify(bool su) {
    bool ok = true;
    auto const check = [&]<class U>() {
        if (!su) ok &= incoming<U>();
        for (bool perturb : {false, true}) ok &= uniform<U>(perturb, su);
        for (bool tree : {false, true}) ok &= mixed<U>(tree, su);
    };
    check.operator()<v::M1>();
    check.operator()<v::M2>();
    check.operator()<v::M3>();
    return ok;
}

}    // namespace wall_test

HPX_PLAIN_ACTION(wall_test::verify, checkMarshakAction);

int main(int argc, char** argv) {
    hpx::init_params params;
    params.cfg = {"hpx.stacks.small_size=1048576"};
    hpx::program_options::options_description options("FV physical walls");
    options.add_options()("sites", hpx::program_options::value<int>()->default_value(1),
        "Expected number of HPX localities");
    options.add_options()("su-olson", "Use the reflecting Su-Olson source");
    params.desc_cmdline = options;
    return hpx::init([](hpx::program_options::variables_map& vm) {
        namespace v = problems::volume;
        bool const su = vm.count("su-olson");
        auto const sites = amr::distributed::sites();
        bool ok = sites <= 3 && int(sites) == vm["sites"].as<int>();
        if (ok) {
            std::vector<hpx::future<bool>> results;
            for (auto const& peer : hpx::find_remote_localities())
                results.push_back(hpx::async<checkMarshakAction>(peer, su));
            ok = wall_test::verify(su);
            for (auto& result : results) ok &= result.get();
            for (bool tree : {false, true}) {
                ok &= wall_test::report<v::M1>(tree, su);
                ok &= wall_test::report<v::M2>(tree, su);
                ok &= wall_test::report<v::M3>(tree, su);
            }
        }
        hpx::finalize();
        return ok ? 0 : 1;
    }, argc, argv, params);
}
