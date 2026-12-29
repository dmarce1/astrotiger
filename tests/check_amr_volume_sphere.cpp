// Independent finest-voxel addressing, donor update and source for the
// 3D Cartesian emitting sphere. No production halo or interface indexing.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <stdexcept>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>

#include "amr_volume_sphere_run.hpp"

namespace sphere_test {

namespace v = problems::volume;
namespace s = v::sphere;
namespace d = amr::distributed;
using v::Index;
using s::Job;

template <class U>
constexpr int order = v::adaptive_m1::momentOrder<U>;

template <class U>
double difference(U const& a, U const& b) {
    double result = 0;
    for (std::size_t k = 0; k < a.size(); ++k) {
        if (!std::isfinite(a[k] - b[k])) return 1;
        result = std::max(result, std::abs(a[k] - b[k]));
    }
    return result;
}

// Solve du/dt = chi (u_bath - u) / ratio by backward Euler on all
// independent moments, without the solver's scattering decomposition.
template <class U>
double source(U& u, double chi, double duration) {
    double const old = u[0], z = chi * duration;
    for (std::size_t k = 0; k < u.size(); ++k) {
        double const bath = !k ? 1. : (k == 4 || k == 7) ? 1. / 3 :
            (k == 16 || k == 23) ? .2 : k == 19 ? 1. / 15 : 0.;
        u[k] = (u[k] + bath * z) / (1 + z);
    }
    return u[0] - old;
}

// Contract the fifth tensor along each pair of axes. Test the cached
// full-space flux on an off-axis state as well as vacuum and pole beams.
bool angular() {
    s::Closure<v::M4> closure;
    closure.tensor.resize(1);
    auto const check = [&](v::M4 const& u) {
        closure.close(0, u);
        auto const native = v::fluxes(u, false);
        for (int a = 0; a < 3; ++a)
            if (closure.flux(u, a, 0) != native[a]) return false;
        if (u[0] == 0) return true;
        auto const q = radiation::thirdMoment(u);
        auto const& fifth = closure.tensor.front();
        for (int i = 0; i < 3; ++i)
            for (int j = i; j < 3; ++j)
                for (int k = j; k < 3; ++k) {
                    double trace = 0;
                    for (int a = 0; a < 3; ++a) trace += fifth(i, j, k, a, a);
                    if (!(std::abs(trace - q(i, j, k)) < 1.e-14)) return false;
                }
        return true;
    };
    // I(n) = 1 + n_x/4 - n_y/8 + n_z/16 is strictly positive on S^2.
    v::M4 state{};
    state[0] = 1;
    state[1] = 1. / 12;
    state[2] = -1. / 24;
    state[3] = 1. / 48;
    state[4] = state[7] = 1. / 3;
    state[9] = 1. / 20;
    state[10] = -1. / 120;
    state[11] = state[15] = 1. / 240;
    state[12] = 1. / 60;
    state[14] = -1. / 40;
    state[16] = state[23] = .2;
    state[19] = 1. / 15;
    if (!check(state) || !check({})) return false;
    for (int a = 0; a < 3; ++a) {
        v::M4 pole{1};
        pole[1 + a] = -1;
        if (a < 2) {
            pole[4 + 3 * a] = pole[16 + 7 * a] = 1;
            pole[9 + 5 * a] = -1;
        }
        if (!check(pole) || closure.tensor[0](a, a, a, a, a) != -1) return false;
    }
    return true;
}

template <class U>
U bulbState(v::Setup const& setup, Index x) {
    auto const data = setup.initial(x[0], x[1], x[2]);
    U u{};
    if constexpr (order<U> < 4) std::copy_n(data.radiation.begin(), u.size(), u.begin());
    return u;
}

// Native uniform GLF stencil with fixed ghosts and the actual stationary
// scattering update. W8 exercises the optical donor correction.
template <class U>
bool bulbUniform() {
    Job const job{8, 2, true, false, 2., 1.5, .16, 0, false, true, true};
    s::Grid<U> grid(job);
    int const n = job.width;
    v::Box const box({n, n, n}, {2, 2, 2});
    v::Setup const setup("equilibrium_sphere", order<U>, n);
    std::vector<U> state(box.size()), trial(box.size());
    std::vector<double> chi(box.size()), power(box.size());
    for (int i = 0; i < box.size(); ++i) {
        auto const [x,y,z] = box.index(i);
        auto const a = setup.initial(x, y, z);
        chi[i] = setup.opacity(a.rho).chi;
        power[i] = a.source;
        state[i] = bulbState<U>(setup, box.index(i));
    }
    auto const fixed = [&](int, Index x, int d, int sign, U const& u, U const& f) {
        x[d] += sign;
        auto const ghost = bulbState<U>(setup, x);
        U packet = u;
        v::add(packet, sign, f);
        v::add(packet, -1, ghost);
        v::add(packet, sign, v::fluxes(ghost, false)[d]);
        for (double& a : packet) a *= .5;
        return packet;
    };
    double error = 0;
    long double escaped = 0;
    bool ok = grid.maxStep() == box.step() / (1 / job.ratio);
    while (grid.time() < job.end) {
        double const dt = std::min(job.end - grid.time(), grid.maxStep());
        escaped -= v::transport(box, state, trial, chi, {}, dt, job.ratio, false, fixed);
        for (int i = 0; i < box.size(); ++i) {
            v::isotropic(trial[i], power[i] * dt / job.ratio);
            problems::plane::scatter(trial[i], dt * chi[i] / job.ratio);
        }
        state.swap(trial);
        if (!grid.step(dt)) throw std::runtime_error("Rejected uniform equilibrium step");
        for (int p = 0; p < grid.patches(); ++p) {
            if (!grid.owns(p)) continue;
            ok &= grid.mesh()[p].level == 0;
            forEach(grid.mesh()[p].box, [&](Index const& x) {
                int const i = x[0] + n * (x[1] + n * x[2]);
                error = std::max(error, difference(grid.sample(p,x), state[i]));
            });
        }
    }
    auto const worst = d::maximum({error, double(grid.traffic().corrected), 0, 0});
    escaped *= 8.L / box.size();
    v::adaptive_m1::Summary stats;
    s::collect(grid, true, stats, [&](auto const& rows, auto, auto, auto) {
        ok &= std::abs(rows.escape - escaped) < 2.e-11;
        std::printf("equilibrium M%d uniform max=%.6g escape=%.9Lg corrected=%zu\n",
            order<U>, worst[0], rows.escape, stats.corrected);
    });
    return ok && worst[0] < 2.e-11 && worst[1] > 0;
}

// Uniform cross-check using the native global unsplit stencil, physical
// time and full-sphere closure, including positive vacuum escape.
template <class U>
bool uniform(bool opaque) {
    Job const job{8, 2, true, opaque, 2., 1.5, .75};
    s::Grid<U> grid(job);
    int const n = job.width;
    v::Box const box({n, n, n}, {4, 4, 4});
    auto const setup = job.setup(order<U>);
    std::vector<U> state(box.size()), trial(box.size());
    std::vector<double> chi(box.size());
    for (int i = 0; i < box.size(); ++i) {
        auto const [x,y,z] = box.index(i);
        chi[i] = setup.opacity(setup.initial(x, y, z).rho).chi;
    }
    auto const vacuum = [](int, Index, int, int sign, U const& u, U const& f) {
        U packet;
        for (std::size_t k = 0; k < u.size(); ++k) packet[k] = .5 * (u[k] + sign * f[k]);
        return packet;
    };
    double error = 0;
    long double escaped = 0;
    bool ok = grid.maxStep() == box.step() / (1 / job.ratio);
    while (grid.time() < job.end) {
        double const dt = std::min(job.end - grid.time(), grid.maxStep());
        escaped -= v::transport(box, state, trial, chi, {}, dt, job.ratio, false, vacuum);
        for (int i = 0; i < box.size(); ++i) source(trial[i], chi[i], dt / job.ratio);
        state.swap(trial);
        if (!grid.step(dt)) throw std::runtime_error("Rejected uniform emitting sphere");
        for (int p = 0; p < grid.patches(); ++p) {
            if (!grid.owns(p)) continue;
            ok &= grid.mesh()[p].level == 0;
            forEach(grid.mesh()[p].box, [&](Index const& x) {
                int const i = x[0] + n * (x[1] + n * x[2]);
                error = std::max(error, difference(grid.sample(p,x), state[i]));
            });
        }
    }
    auto const worst = d::maximum({error, 0, 0, 0})[0];
    if (!d::rank()) std::printf("sphere M%d uniform opaque=%d max=%.6g escaped=%.9Lg\n",
        order<U>, opaque, worst, escaped / 8);
    return ok && worst < 2.e-11 && escaped > 0;
}

template <class U>
struct Reference {
    struct Leaf {
        Index x, base;
        int p, side;
        double chi;
        std::size_t owner;
    };

    int n;
    double h;
    bool optical, line;
    std::vector<Leaf> mesh;
    std::vector<int> map;
    std::vector<U> state, trial;
    std::vector<double> power;
    long double initial = 0, emitted = 0;
    std::array<long double,6> escaped{};
    std::array<double,3> seam{};

    int index(Index x) const { return x[0] + n * (x[1] + n * x[2]); }

    explicit Reference(s::Grid<U> const& grid)
      : n(2 * grid.job().width), h((grid.job().equilibrium ? 2. : 4.) / n), optical(grid.job().optical()),
        line(grid.job().pulse == s::Pulse::line), map(n * n * n, -1) {
        for (int p = 0; p < grid.patches(); ++p) {
            auto const& [l, box] = grid.mesh()[p];
            int const b = l ? 1 : 2;
            forEach(box, [&](Index const& x) {
                Index const base{b * x[0], b * x[1], b * x[2]};
                int r2 = 0;
                for (int i : base) {
                    int const a = 2 * i + b - n;
                    r2 += a * a;
                }
                double const chi = r2 * 4 < n * n ? (grid.job().opaque ? 7500. : 8.) : 0.;
                for (int k = 0; k < b; ++k)
                    for (int j = 0; j < b; ++j)
                        for (int i = 0; i < b; ++i) {
                            auto& entry = map.at(index({base[0]+i, base[1]+j, base[2]+k}));
                            if (entry != -1) throw std::logic_error("Overlapping sphere leaves");
                            entry = int(mesh.size());
                        }
                mesh.push_back({x,base,p,b,chi,grid.owner(p)});
            });
        }
        if (std::ranges::find(map,-1) != map.end()) throw std::logic_error("Gap in sphere mesh");
        state.resize(mesh.size());
        trial.resize(mesh.size());
        if (optical) {
            // Unit impulse distributed over the central 8 fine cells
            // or over a 2-by-2 column along the entire z axis.
            for (std::size_t i = 0; i < mesh.size(); ++i) {
                auto& a = mesh[i];
                a.chi = 0;
                auto const central = [&](int x) { return std::abs(2*x+1-n) == 1; };
                if (!central(a.base[0]) || !central(a.base[1]) || (!line && !central(a.base[2]))) continue;
                if (a.side != 1) throw std::logic_error("Coarse pulse leaf");
                double const e = 1 / ((line ? 4*n : 8) * h * h * h);
                v::isotropic(state[i], e);
                initial += static_cast<long double>(grid.job().ratio) * e * h * h * h;
            }
        }
        if (grid.job().equilibrium) {
            v::Setup const coarse("equilibrium_sphere", order<U>, n / 2);
            v::Setup const fine("equilibrium_sphere", order<U>, n);
            for (std::size_t i = 0; i < mesh.size(); ++i) {
                auto& a = mesh[i];
                auto const& setup = a.side == 1 ? fine : coarse;
                a.chi = 5.;
                state[i] = bulbState<U>(setup, a.x);
                auto const [x,y,z] = a.x;
                power.push_back(setup.initial(x,y,z).source);
                long double const width = h * a.side;
                initial += width * width * width * grid.job().ratio * state[i][0];
            }
        }
    }

    // Send each cell's outgoing half-states to its neighbors, traversing
    // every coarse face as four finest-level pixels. Reverse indexing is
    // independent of production exchange plans and shifted face algebra.
    void advance(double dt, double ratio) {
        double const speed = dt / (ratio * h);
        std::vector<v::Setup> setup;
        if (!power.empty())
            for (int width : {n, n / 2}) setup.emplace_back("equilibrium_sphere", order<U>, width);
        for (std::size_t i = 0; i < mesh.size(); ++i) {
            double const center = 1 - 3 * speed / mesh[i].side;
            for (std::size_t k = 0; k < U{}.size(); ++k) trial[i][k] = center * state[i][k];
        }
        for (std::size_t i = 0; i < mesh.size(); ++i) {
            auto const& a = mesh[i];
            auto const& u = state[i];
            if (!u[0]) continue;
            auto const flux = v::fluxes(u, false);
            for (int axis = 0; axis < 3; ++axis)
                for (int sign : {-1, 1}) {
                    U packet = u;
                    v::add(packet, sign, flux[axis]);
                    Index origin = a.base;
                    origin[axis] += sign < 0 ? -1 : a.side;
                    if (line && axis == 2) origin[axis] = (origin[axis] + n) % n;
                    if (origin[axis] < 0 || origin[axis] >= n) {
                        if (!power.empty()) {
                            auto x = a.x;
                            x[axis] += sign;
                            U incoming = bulbState<U>(setup[a.side - 1], x);
                            v::add(incoming, -sign, v::fluxes(incoming, false)[axis]);
                            v::add(trial[i], .5 * speed / a.side, incoming);
                            packet[0] -= incoming[0];
                        }
                        escaped[2 * axis + (sign > 0)] += .5 * dt * h * h * a.side * a.side * packet[0];
                        continue;
                    }
                    for (int r = 0; r < a.side; ++r)
                        for (int q = 0; q < a.side; ++q) {
                            Index x = origin;
                            x[(axis + 1) % 3] += q;
                            x[(axis + 2) % 3] += r;
                            int const j = map[index(x)];
                            auto const& b = mesh[j];
                            double const tau = .5 * h * (a.side + b.side) * std::min(a.chi, b.chi);
                            double const wa = .5 * speed / (a.side * a.side * a.side);
                            double const wb = .5 * speed / (b.side * b.side * b.side);
                            double loss = 0;
                            if (tau > 1 && u[0] > state[j][0]) {
                                U donor = packet;
                                loss = (u[0] - state[j][0]) * (1 - 1 / (tau * tau));
                                v::isotropic(donor, -loss);
                                if (!v::admissible(donor, false)) loss = 0;
                            }
                            v::add(trial[j], wb, packet);
                            v::isotropic(trial[j], -wb * loss);
                            v::isotropic(trial[i], wa * loss);
                            if (a.side != b.side && a.owner != b.owner && u[0] > state[j][0]) {
                                double const f = packet[0] - loss - state[j][0] + sign * state[j][axis+1];
                                seam[axis] = std::max(seam[axis], .5 * std::abs(f));
                            }
                        }
                }
        }
        state.swap(trial);
        for (std::size_t i = 0; i < mesh.size(); ++i) {
            double const width = h * mesh[i].side;
            if (optical) {
                // Independent backward Euler scattering toward isotropy.
                auto& u = state[i];
                for (std::size_t k = 1; k < u.size(); ++k) {
                    double const fraction = (k == 4 || k == 7) ? 1. / 3 :
                        (k == 16 || k == 23) ? .2 : k == 19 ? 1. / 15 : 0.;
                    u[k] = (u[k] + dt / ratio * fraction * u[0]) / (1 + dt / ratio);
                }
            } else if (power.empty()) {
                emitted += width * width * width * ratio * source(state[i], mesh[i].chi, dt / ratio);
            } else {
                // Independently damp deviations from an isotropic tensor.
                double const e = dt * power[i] / ratio;
                double const depth = 5 * dt / ratio;
                auto& u = state[i];
                for (std::size_t f = 1; f < u.size(); ++f) {
                    double const iso = (f == 4 || f == 7) ? 1. / 3 : 0.;
                    u[f] = (u[f] + iso * (e + depth * (u[0] + e))) / (1 + depth);
                }
                u[0] += e;
                emitted += width * width * width * dt * power[i];
            }
        }
    }
};

// Each owner checks all its own leaves. Check every restricted field
// on the console. Repeat a rejected step collectively.
template <class U>
bool mixed(bool tree, bool bulb = false, s::Pulse pulse = s::Pulse::none) {
    bool const optical = pulse != s::Pulse::none, line = pulse == s::Pulse::line;
    double const ratio = optical ? (tree ? 1. : 2.) : (tree ? 2. : 1.);
    double const duration = optical ? (tree ? .20 : .35) : (bulb ? .06 : .25);
    Job const job{optical && !tree ? 10 : 12, 2, tree, tree && !bulb && !optical, .08,
        ratio, ratio * duration, 0, false, true, bulb, pulse};
    s::Grid<U> grid(job);
    bool const root = !d::rank();
    Reference<U> ref(grid);
    bool ok = true;
    double worst = 0;
    v::adaptive_m1::Summary stats;
    while (grid.time() < job.stop()) {
        double const dt = std::min(job.stop() - grid.time(), grid.maxStep());
        auto const beforeSteps = grid.steps();
        if (optical ? grid.time() + dt == job.stop() : beforeSteps == 2) {
            auto const time = grid.time();
            auto const src = grid.source(), esc = grid.escape();
            std::vector<U> before;
            for (auto const& a : ref.mesh)
                if (grid.owns(a.p)) before.push_back(grid.sample(a.p, a.x));
            ok &= !grid.step(dt, d::rank() + 1 == d::sites());
            ok &= grid.time() == time && grid.steps() == beforeSteps && grid.source() == src && grid.escape() == esc;
            std::size_t j = 0;
            for (auto const& a : ref.mesh)
                if (grid.owns(a.p)) ok &= before[j++] == grid.sample(a.p, a.x);
        }
        ref.advance(job.physical(dt), job.ratio);
        if (!grid.step(dt)) throw std::runtime_error("Rejected mixed sphere step");
        for (std::size_t i = 0; i < ref.mesh.size(); ++i) {
            auto const& a = ref.mesh[i];
            if (!grid.owns(a.p)) continue;
            auto const& u = grid.sample(a.p, a.x);
            worst = std::max(worst, difference(u, ref.state[i]));
            ok &= v::admissible(u, false);
        }
    }
    worst = d::maximum({worst,0,0,0})[0];
    ok &= grid.traffic().vetoes == 1 && worst < 2.e-11;
    double const peak = std::max({ref.seam[0],ref.seam[1],ref.seam[2]});
    long double esc = 0;
    for (auto a : ref.escaped) {
        esc += a;
        ok &= optical ? a == 0 : a > 0 && std::abs(a - ref.escaped[0]) < 1.e-13;
    }
    s::collect(grid, true, stats, [&](auto const& rows, auto, auto, auto) {
        int const n = job.width;
        std::vector<U> expected(n * n * n);
        std::vector<double> rho(expected.size());
        for (std::size_t i = 0; i < ref.mesh.size(); ++i) {
            auto const& a = ref.mesh[i];
            auto const& x = a.base;
            int const j = x[0] / 2 + n * (x[1] / 2 + n * (x[2] / 2));
            double const w = a.side == 1 ? .125 : 1.;
            v::add(expected[j], w, ref.state[i]);
            if (job.bath()) rho[j] += w * (a.chi != 0);
        }
        long double energy = 0;
        std::array<double,3> flux{};
        double transverse = 0, fourth = 0;
        for (int i = 0; i < int(expected.size()); ++i) {
            auto const u = rows[i];
            energy += u[0];
            ok &= rows.gas[i][3] == rho[i] && difference(u, expected[i]) < 2.e-11;
            for (int a = 0; a < 3; ++a) flux[a] = std::max(flux[a], std::abs(u[a+1]));
            if (line) ok &= difference(u, rows[i % (n*n)]) < 2.e-11;
            if constexpr (order<U> > 1) transverse = std::max(transverse, std::abs(u[5]));
            if constexpr (order<U> == 4) {
                int const x = i % n, y = i / n % n;
                auto const oppositeX = rows[i + n - 1 - 2 * x];
                auto const oppositeY = rows[i + n * (n - 1 - 2 * y)];
                fourth = std::max(fourth, std::min(std::abs(u[17]), std::abs(u[18])));
                ok &= std::abs(u[17] + oppositeX[17]) < 2.e-11 &&
                    std::abs(u[17] + oppositeY[17]) < 2.e-11 &&
                    std::abs(u[18] + oppositeX[18]) < 2.e-11 &&
                    std::abs(u[18] - oppositeY[18]) < 2.e-11;
            }
        }
        energy *= (bulb ? 8.L : 64.L) * job.ratio / (n*n*n);
        if (bulb) {
            ok &= std::abs(rows.source - .01 * job.end) < 1.e-14 &&
                std::abs(rows.initial - ref.initial) < 1.e-13 && grid.steps() == 3;
        }
        if (optical) {
            double const h = 2. / n, size = 2 * h;
            double const density = 1 / (size * size * (line ? 4 : size));
            long double const initial = static_cast<long double>(ratio) * h * h * h * density * (line ? 8*n : 8);
            ok &= rows.initial == initial && std::abs(ref.initial - ratio) < 1.e-13 &&
                rows.source == 0 && rows.escape == 0 && grid.steps() == (tree ? 5 : 7);
        }
        ok &= flux[0] > 0 && std::abs(flux[0]-flux[1]) < 2.e-11;
        ok &= line ? flux[2] < 2.e-11 : std::abs(flux[0]-flux[2]) < 2.e-11;
        if constexpr (order<U> > 1) ok &= transverse > 0;
        if constexpr (order<U> == 4) {
            ok &= fourth > 1.e-10;
            std::printf("M4 common off-axis Rxxxy/Rxxxz peak=%.9g\n", fourth);
        }
        ok &= std::abs(energy - rows.initial + rows.escape - rows.source) < 1.e-12 &&
            std::abs(rows.source - ref.emitted) < 2.e-11 && std::abs(rows.escape - esc) < 2.e-11;
        if (optical) std::printf("%s ", line ? "line" : "point");
        std::printf("sphere M%d tree=%d max=%.3g seam=%.6g src=%.12Lg escape=%.8Lg "
            "balance=%.3Lg flux=%.8g Pxy=%.6g\n", order<U>, tree, worst, peak, rows.source, rows.escape,
            energy - rows.initial + rows.escape - rows.source, flux[0], transverse);
    });
    if (root) {
        stats.print(grid.steps(), order<U>);
        ok &= stats.fine > 0 && stats.fine < stats.cells && (job.bath() ? stats.corrected > 0 : !stats.corrected);
        if (bulb) {
            ok &= stats.cells == (tree ? 2176u : 5312u) && stats.fine == (tree ? 512u : 4096u);
            if (d::sites() > 1) {
                auto const donors = d::sites() == 2 ? (tree ? 517 : 1106) : (tree ? 845 : 2042);
                ok &= stats.bytes == 4 * donors * U{}.size() * sizeof(double) &&
                    stats.packets == 4 * d::sites() * (d::sites() - 1);
            }
        }
        if (d::sites() > 1)
            ok &= peak > 0 && stats.active > 0 && stats.faces >= stats.mixed && stats.mixed > 0 &&
                stats.bytes > 0 && stats.packets > 0 && stats.outputPackets == d::sites()-1;
        else ok &= !stats.active && !stats.mixed && !stats.bytes && !stats.packets;
    }
    if constexpr (order<U> == 4) {
        if (!optical && root && d::sites() > 1) {
            // W12 B2, six accepted steps plus one rejected trial. Count
            // deduplicated angular donors, excluding the final report.
            auto const donors = d::sites() == 2 ? (tree ? 517 : 1106) : (tree ? 845 : 2042);
            ok &= stats.bytes == 7 * donors * U{}.size() * sizeof(double);
            ok &= stats.packets == 7 * d::sites() * (d::sites() - 1);
        }
    }
    return ok;
}

bool negative() {
    Job job{8, 2, false, false, .1, 1., .25};
    bool ok = true;
    auto const last = d::rank()+1 == d::sites();
    auto const reject = [](Job j) {
        try {
            s::Grid<v::M1> grid(j);
            return false;
        } catch (std::invalid_argument const&) {
            return true;
        }
    };
    auto bad = job;
    if (last) bad.block = 3;
    ok &= reject(bad);
    if (d::sites() > 1) {
        if (last) job.opaque = true;
        ok &= reject(job);
        job.opaque = false;
    }
    s::Grid<v::M1> grid(job);
    try {
        grid.step(last ? -1. : grid.maxStep());
        ok = false;
    } catch (std::invalid_argument const&) {
        ok &= !grid.steps();
    }
    v::adaptive_m1::Summary stats;
    try {
        s::collect(grid, true, stats, [](auto const&, auto, auto, auto) {
            throw std::runtime_error("Synthetic output failure");
        });
        ok = false;
    } catch (std::runtime_error const&) {
        ok &= grid.step(grid.maxStep());
    }
    return ok;
}

// The opaque sphere has chi = 7500. At this finite, CFL-safe step,
// dt * chi exceeds DBL_MAX, but the physical depth is only 225.
// Compare every angular component and the integrated source to the
// same first step in unscaled physical time.
template <class U>
bool largeRatio() {
    Job const job{12, 2, true, true, .08, 1.e306, 3.e304};
    auto unit = job;
    unit.ratio = 1;
    unit.end = .03;
    s::Grid<U> scaled(job), control(unit);
    if (!control.step(unit.end) || !scaled.step(job.end)) {
        std::printf("sphere M%d finite depth step rejected\n", order<U>);
        return false;
    }
    double error = 0;
    for (int p = 0; p < scaled.patches(); ++p)
        forEach(scaled.mesh()[p].box, [&](Index const& x) {
            auto const& expected = control.sample(p, x);
            error = std::max(error, difference(scaled.sample(p, x), expected));
            if (expected[0] > 0)
                error = std::max(error, std::abs(expected[0] - 225. / 226.));
        });
    auto const emitted = scaled.source() / job.ratio;
    std::printf("sphere M%d finite depth max=%.3g scaled source=%.12Lg\n",
        order<U>, error, scaled.source());
    return scaled.steps() == 1 && scaled.time() == job.end && scaled.escape() == 0 &&
        error < 1.e-14 && emitted > 0 && std::isfinite(double(scaled.source())) &&
        std::abs(emitted - control.source()) < 1.e-13;
}

// One coarse patch leaves the additional HPX localities idle. The
// native vacuum stencil loses energy on this run, including for M4.
template <class U>
bool opticalUniform(s::Pulse pulse) {
    bool const line = pulse == s::Pulse::line;
    Job const job{4, 4, false, false, 2., 1.5, .90, 0, false, true, false, pulse};
    s::Grid<U> grid(job);
    v::Box const box({4,4,4}, {4,4,4});
    std::vector<U> state(box.size()), trial(box.size());
    for (int k = line ? 0 : 1; k < (line ? 4 : 3); ++k)
        for (int j : {1,2})
            for (int i : {1,2}) v::isotropic(state[i + 4*j + 16*k], line ? 1./16 : 1./8);
    auto const vacuum = [](int, Index, int, int sign, U const& u, U const& f) {
        U out{};
        v::add(out, .5, u);
        v::add(out, .5 * sign, f);
        return out;
    };
    long double escaped = 0;
    bool ok = grid.maxStep() == box.step() && grid.patches() == 1;
    for (double t = 0; t < job.end / job.ratio;) {
        double const dt = std::min(job.end / job.ratio - t, box.step());
        escaped -= v::transport(box, state, trial, {}, {false,false,line}, dt * job.ratio,
            job.ratio, false, vacuum);
        for (auto& u : trial) problems::plane::scatter(u, dt);
        state.swap(trial);
        if (!grid.step(dt)) throw std::runtime_error("Rejected optical step");
        t += dt;
    }
    v::adaptive_m1::Summary stats;
    s::collect(grid, true, stats, [&](auto const& rows, auto steps, double t, bool) {
        double worst = 0;
        for (int i = 0; i < box.size(); ++i)
            worst = std::max(worst, difference(rows[i], state[i]));
        ok &= worst < 2.e-11 && steps == 3 && t == job.physical(job.stop()) &&
            rows.initial == job.ratio && rows.source == 0 && escaped > 0 &&
            std::abs(escaped - rows.escape) < 1.e-13 && !stats.packets && !stats.bytes;
        std::printf("%s M%d native max=%.6g escape=%.9Lg idle=%zu\n",
            line ? "line" : "point", order<U>, worst, rows.escape, std::size_t(d::sites()-1));
    });
    return ok;
}

// The W12 line used to lose one ULP when a partial integral was rounded
// on each owner. Check the exact weighted sum on both resolutions.
bool opticalBudget(bool includeSteps) {
    bool ok = true;
    for (auto pulse : {s::Pulse::point, s::Pulse::line}) {
        bool const line = pulse == s::Pulse::line;
        for (bool refined : {false, true}) {
            Job const job{12, 2, true, false, refined ? .08 : 2., 1., .20, 0, false, true, false, pulse};
            s::Grid<v::M1> grid(job);
            int const n = refined ? 24 : 12;
            double const h = 4. / n;
            long double const volume = static_cast<long double>(h) * h * h;
            double const peak = 1 / ((2*h) * (2*h) * (line ? 4 : 2*h));
            long double const expected = volume * peak * (line ? 4*n : 8);
            v::adaptive_m1::Summary stats;
            s::collect(grid, true, stats, [&](auto const& rows, auto, auto, auto) {
                ok &= rows.initial == expected && (stats.fine > 0) == refined;
                auto const weight = line ? .25 : .125;
                ok &= rows[6 + 12*(6 + 12*6)][0] == (refined ? weight : 1.) * peak;
                std::printf("budget line=%d refined=%d initial=%.21Lg\n", line, refined, rows.initial);
            });
        }
        if (!includeSteps) continue;
        ok &= mixed<v::M1>(true, false, pulse);
        ok &= mixed<v::M1>(false, false, pulse);
    }
    if (!includeSteps) return ok;
    ok &= mixed<v::M2>(true, false, s::Pulse::line);
    ok &= mixed<v::M3>(true, false, s::Pulse::line);
    return ok;
}

bool opticalChecks() {
    Job job{8, 2, true, false, .08, 1., .06};
    job.pulse = s::Pulse::line;
    bool ok = true;
    try {
        s::Grid<v::M4> invalid(job);
        ok = false;
    } catch (std::invalid_argument const&) {}
    if (d::sites() > 1) {
        if (!d::rank()) job.pulse = s::Pulse::point;
        try {
            s::Grid<v::M1> mismatch(job);
            ok = false;
        } catch (std::invalid_argument const&) {}
    }
    auto const check = [&]<class U>(s::Pulse pulse) {
        ok &= opticalUniform<U>(pulse);
        for (bool tree : {true, false}) ok &= mixed<U>(tree, false, pulse);
    };
    for (auto pulse : {s::Pulse::point, s::Pulse::line}) {
        check.operator()<v::M1>(pulse);
        check.operator()<v::M2>(pulse);
        check.operator()<v::M3>(pulse);
        if (pulse == s::Pulse::point) check.operator()<v::M4>(pulse);
    }
    return ok;
}

bool verify(bool fourth, bool bulb, bool optical, bool budget) {
    if (budget) return opticalBudget(true);
    if (optical) {
        bool const report = opticalBudget(false);
        return opticalChecks() && report;
    }
    bool ok = negative();
    if (bulb) {
        Job job{8, 2, true, false, .08, 1., .06};
        job.equilibrium = true;
        job.opaque = d::rank() + 1 == d::sites();
        try {
            s::Grid<v::M1> invalid(job);
            ok = false;
        } catch (std::invalid_argument const&) {}
        if (d::sites() > 1) {
            job.opaque = false;
            job.equilibrium = d::rank() == 0;
            try {
                s::Grid<v::M1> mismatch(job);
                ok = false;
            } catch (std::invalid_argument const&) {}
        }
        if (d::sites() == 1) ok &= angular() && largeRatio<v::M4>();
    }
    auto const check = [&]<class U>() {
        if (bulb) {
            ok &= bulbUniform<U>();
            for (bool tree : {false, true}) ok &= mixed<U>(tree, true);
            return;
        }
        if (d::sites() == 1 && !largeRatio<U>()) {
            ok = false;
            return;
        }
        for (bool mode : {false,true}) {
            ok &= uniform<U>(mode);
            ok &= mixed<U>(mode);
        }
    };
    if (fourth) {
        ok &= angular();
        check.operator()<v::M4>();
        return ok;
    }
    check.operator()<v::M1>();
    check.operator()<v::M2>();
    check.operator()<v::M3>();
    return ok;
}

}    // namespace sphere_test

HPX_PLAIN_ACTION(sphere_test::verify, checkSphereAction);

int main(int argc, char** argv) {
    hpx::init_params params;
    params.cfg = {"hpx.stacks.small_size=1048576"};
    hpx::program_options::options_description options("Cartesian emitting sphere");
    options.add_options()("sites", hpx::program_options::value<int>()->default_value(1),
        "Expected number of HPX localities");
    options.add_options()("m4", "Run the full angular M4 controls");
    options.add_options()("optical-budget", "Check exact optical energy reports");
    options.add_options()("optical", "Check the point and line pulses");
    options.add_options()("equilibrium", "Check the Gaussian scattering sphere");
    params.desc_cmdline = options;
    return hpx::init([](hpx::program_options::variables_map& vm) {
        auto const sites = amr::distributed::sites();
        bool ok = sites <= 3 && int(sites) == vm["sites"].as<int>();
        if (ok) {
            bool const fourth = vm.count("m4");
            bool const bulb = vm.count("equilibrium");
            bool const optical = vm.count("optical");
            bool const budget = vm.count("optical-budget");
            std::vector<hpx::future<bool>> results;
            for (auto const& peer : hpx::find_remote_localities())
                results.push_back(hpx::async<checkSphereAction>(peer, fourth, bulb, optical, budget));
            ok = sphere_test::verify(fourth, bulb, optical, budget);
            for (auto& result : results) ok &= result.get();
        }
        hpx::finalize();
        return ok ? 0 : 1;
    }, argc, argv, params);
}
