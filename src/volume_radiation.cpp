// Uniform Cartesian gray benchmarks using all three spatial fluxes.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <vector>

#include "amr_volume_m1_run.hpp"
#include "amr_volume_optical_run.hpp"
#include "amr_volume_shell_run.hpp"
#include "amr_volume_sphere_run.hpp"
#include "euler_state.hpp"
#include "fv_shocks.hpp"
#include "m2_transport.hpp"
#include "m3_transport.hpp"
#include "m4_transport.hpp"
#include "options.hpp"
#include "problems.hpp"
#include "thermal_root.hpp"
#include "volume_radiation.hpp"
#include "volume_radiation_dg.hpp"

namespace problems {
namespace volume {

template <class U>
U moments(State const& s) {
    U u{};
    if constexpr (std::is_same_v<U, M4>) {
        // The only M4 material setup is the sphere turning on in vacuum.
        // The common initial state only stores moments through degree three.
        if (s.radiation != decltype(s.radiation){}) {
            throw std::logic_error("M4 material initialization requires vacuum");
        }
    } else {
        std::copy_n(s.radiation.begin(), u.size(), u.begin());
    }
    return u;
}

// Include physical faces exactly once and use one common flux at each interior face.
long double advanceGas(Setup const& p, Box const& box, std::vector<Gas>& gas,
    std::vector<Gas>& next, double dt) {
    bool const uniform = !p.radial &&
        std::equal(gas.begin() + p.width, gas.end(), gas.begin());
    FVShocks shocks;
    if (!uniform) {
        shocks.reset(gas.size());
        for (int d = 0; d < 3; ++d)
            shocks.scan(0, gas.size(), d, box.n[d], box.stride[d], p.boundary(d, 1) == Boundary::periodic,
                [&](std::size_t i) -> Gas const & { return gas[i]; });
    }
    next = gas;
    long double net = 0;
    for (int i = 0; i < box.size(); ++i) {
        auto const pos = box.index(i);
        auto const& a = gas[i];
        for (int d = 0; d < (uniform ? 1 : 3); ++d) {
            double const step = dt / box.h[d];
            bool const high = pos[d] + 1 == p.width;
            bool const wrap = p.boundary(d, 1) == Boundary::periodic;
            if (!high || wrap) {
                int const j = i + (high ? 1 - p.width : 1) * box.stride[d];
                auto const f = solveRiemannProblem(a, gas[j], d, shocks.face(i, j, d));
                add(next[i], -step, f);
                add(next[j], step, f);
            }
            if (wrap || (!high && pos[d] != 0)) {
                continue;
            }
            int const sign = high ? 1 : -1;
            Gas ghost = a;
            auto const bc = p.boundary(d, sign);
            if (bc == Boundary::fixed) {
                auto x = pos;
                x[d] += sign;
                ghost = fluid(p.initial(x[0], x[1], x[2]));
            } else if (bc == Boundary::reflect || (bc == Boundary::vacuum && sign * a[d] < 0)) {
                ghost[d] *= -1;
            }
            auto const f = high ? solveRiemannProblem(a, ghost, d) : solveRiemannProblem(ghost, a, d);
            add(next[i], -sign * step, f);
            net -= sign * step * f[4];
        }
    }
    gas.swap(next);
    return net;
}

template <class U>
double stationary(U& u, Gas& g, Setup const& p, Opacities opacity, double dt, double ratio) {
    double const z = dt * opacity.kappa / ratio;
    double const before = u[0];
    double energy = before;
    if (p.material == Material::bath) {
        energy = (before + z) / (1 + z);
    } else if (p.material == Material::linear) {
        linearExchange(u, g[4], opacity, dt, ratio);
        return 0;
    } else if (p.material == Material::thermal && z > 0) {
        energy = sphere::thermalEnergy(before, g[4], z, ratio, g[3] * p.cv, p.aR);
    }
    // Preserve only the attenuated traceless moments, adding isotropic emission.
    plane::scatter(u, dt * opacity.chi / ratio);
    isotropic(u, energy - before);
    u[0] = energy;
    return p.material == Material::bath ? ratio * (energy - before) : 0;
}

template <class Rows, class GasRows = std::vector<Gas>>
void finish(Run const& run, Box const& box, Rows const& u, long long steps,
    long double initial, long double net, double ratio, Point origin, Setup const* setup = nullptr,
    GasRows const& gas = {}) {
    using U = typename Rows::value_type;
    std::ofstream out;
    bool const fullOutput = run.output && !run.movieSlice;
    if (fullOutput) {
        out.exceptions(std::ios::badbit | std::ios::failbit);
        out.open(std::string(run.name) + ".csv");
        out << "x,y,z,E,Hx,Hy,Hz";
        if constexpr (!std::is_same_v<U, M1>) {
            out << ",Pxx,Pxy,Pxz,Pyy,Pyz";
        }
        if constexpr (std::is_same_v<U, M3> || std::is_same_v<U, M4>) {
            out << ",Qxxx,Qxxy,Qxxz,Qxyy,Qxyz,Qyyy,Qyyz";
        }
        if constexpr (std::is_same_v<U, M4>) {
            out << ",Rxxxx,Rxxxy,Rxxxz,Rxxyy,Rxxyz,Rxyyy,Rxyyz,Ryyyy,Ryyyz";
        }
        if (setup) {
            out << ",rho,vx,vy,vz,gas_energy";
        }
        out << '\n' << std::setprecision(17);
    }
    long double total = 0, energy = 0;
    double const length = setup ? setup->lengthUnit : 1;
    double const scale = setup ? setup->energyUnit : 1;
    double maxHz = 0, jump = 0;
    for (int i = 0; i < box.size(); ++i) {
        auto const& a = u[i];
        if (!(a[0] >= 0 && std::hypot(a[1], a[2], a[3]) <= (1 + 1.e-10) * a[0])) {
            throw std::runtime_error("Invalid Cartesian radiation energy or flux");
        }
        energy += a[0];
        total += ratio * a[0] + (setup ? gas[i][4] : 0);
        maxHz = std::max(maxHz, std::abs(a[3]));
        if (i >= box.stride[2]) {
            jump = std::max(jump, std::abs(a[0] - u[i - box.stride[2]][0]));
        }
        if (fullOutput) {
            auto const pos = box.index(i);
            for (int d = 0; d < 3; ++d) {
                out << (origin[d] + box.h[d] * (pos[d] + .5)) / length << ',';
            }
            for (std::size_t k = 0; k < a.size(); ++k) {
                out << (k ? "," : "") << a[k] / scale;
            }
            if (setup) {
                auto const& g = gas[i];
                out << ',' << g[3] / setup->densityUnit;
                for (int d = 0; d < 3; ++d) {
                    out << ',' << (g[3] ? g[d] / g[3] / setup->speedUnit : 0.);
                }
                out << ',' << g[4] / scale;
            }
            out << '\n';
        }
    }
    if (fullOutput) {
        out.close();
    }
    double const residual = std::abs(total - initial - net) / std::max(initial, total);
    if (!(residual < 1.e-8 && total > 0)) {
        throw std::runtime_error("Cartesian radiation energy budget failed");
    }
    std::printf("nx=%d ny=%d nz=%d steps=%lld energy_residual=%.10g radiation_integral=%.10g "
                "max_abs_Hz=%.9g max_z_energy_jump=%.9g c_over_chat=%.10g\n",
        box.n[0], box.n[1], box.n[2], steps, residual,
        double(energy / scale) * (box.h[0] / length) * (box.h[1] / length) * (box.h[2] / length),
        maxHz / scale, jump / scale, ratio);
}

template <class Rows>
void snapshot(Run const& run, Box const& box, Rows const& u, long long step, double time, double scale, bool final);

template <class U>
void materialRun(Run const& run, Setup const& p) {
    double const ratio = getOptions().radiation.clightRsla;
    int const n = p.width;
    Box const box({n, n, n}, {p.length, p.length, p.length});
    bool const hydro = p.material == Material::hydro;
    bool const moving = hydro || p.material == Material::exchange;
    std::vector<U> u(box.size()), next(box.size());
    std::vector<Gas> gas(box.size()), tmp;
    std::vector<double> source(box.size()), chi(box.size());
    std::array<bool, 3> periodic{};
    for (int d = 0; d < 3; ++d) {
        periodic[d] = p.boundary(d, 1) == Boundary::periodic;
    }
    long double initial = 0, net = 0;
    for (int i = 0; i < box.size(); ++i) {
        auto const pos = box.index(i);
        auto const s = p.initial(pos[0], pos[1], pos[2]);
        gas[i] = fluid(s);
        u[i] = moments<U>(s);
        source[i] = s.source;
        chi[i] = p.opacity(s.rho).chi;
        initial += gas[i][4] + ratio * u[i][0];
    }
    auto const boundary = [&](int, Index pos, int d, int sign, U const& a, U const& f) {
        auto const bc = p.boundary(d, sign);
        if (bc == Boundary::marshak) {
            if constexpr (std::is_same_v<U, M4>) {
                throw std::logic_error("No Cartesian M4 Marshak setup");
            } else {
                return marshakFace(a, sign, p.bath(sign));
            }
        }
        U packet = a;
        add(packet, sign, f);
        if (bc == Boundary::fixed) {
            pos[d] += sign;
            U const ghost = moments<U>(p.initial(pos[0], pos[1], pos[2]));
            add(packet, -1, ghost);
            add(packet, sign, fluxes(ghost, !p.radial)[d]);
        } else if (bc == Boundary::reflect || (bc == Boundary::outflow && sign * a[d + 1] < 0)) {
            auto const reverse = mirror(packet, d);
            add(packet, -1, reverse);
        } else if (bc == Boundary::outflow) {
            packet = {};
            add(packet, 2 * sign, f);
        }
        // Vacuum has zero incoming half-state.
        for (double& v : packet) {
            v *= .5;
        }
        return packet;
    };
    long long steps = 0;
    double const end = run.finalTime * p.timeUnit;
    snapshot(run, box, u, 0, 0, p.energyUnit, false);
    for (double t = 0; t < end; ++steps) {
        double speed = 1 / ratio;
        if (hydro) {
            for (auto const& g : gas) {
                double const v = std::max({std::abs(g[0]), std::abs(g[1]), std::abs(g[2])}) / g[3];
                speed = std::max(speed, v + std::sqrt(p.gamma * g.getPressure() / g[3]));
            }
        }
        double const dt = std::min(end - t, box.step() / speed);
        if (!(dt > 0 && t + dt > t)) {
            throw std::runtime_error("Volume radiation timestep stalled");
        }
        net += transport(box, u, next, chi, periodic, dt, ratio, !p.radial, boundary);
        u.swap(next);
        if (hydro) {
            net += advanceGas(p, box, gas, tmp, dt);
        }
        // In a planar moving-medium test every transverse copy has
        // identical material and no external source. Reuse the costly
        // exchange only while all its inputs agree bit for bit.
        bool const repeat = moving && !p.radial &&
            std::equal(gas.begin() + n, gas.end(), gas.begin()) &&
            std::equal(u.begin() + n, u.end(), u.begin());
        double const duration = std::clamp(p.sourceEnd - t, 0., dt);
        std::optional<GrayStage> stage;
        std::optional<ExchangeStep<U>> fixed;
        if (hydro) stage.emplace(p.mu, p.gamma, dt, ratio);
        // Only hydro transports density. The exchange setup retains its
        // initial unit density and opacity, including the cached chi.
        if (p.material == Material::exchange)
            fixed.emplace(1., p.mu, p.opacity(1.), p.gamma, dt, ratio);
        for (int i = 0; i < box.size(); ++i) {
            if (repeat && i >= n) {
                u[i] = u[i - n];
                gas[i] = gas[i - n];
                chi[i] = chi[i - n];
                continue;
            }
            auto& g = gas[i];
            double const power = source[i] * duration;
            net += power;
            isotropic(u[i], power / ratio);
            if (p.rhoFloor > 0) {
                if (!(g[3] > 0)) {
                    throw std::runtime_error("Nonpositive shell gas density");
                }
                g[3] = std::max(g[3], p.rhoFloor);
                double const minimum = p.heatFloor + .5 * (sqr(g[0]) + sqr(g[1]) + sqr(g[2])) / g[3];
                if (g[4] < minimum) {
                    net += minimum - g[4];
                    g[4] = minimum;
                    g[5] = Gas::entropyTracer(p.heatFloor);
                }
            }
            if (fixed) {
                assert(g[3] == 1.);
                exchange(u[i], g, p, *fixed);
                continue;
            }
            auto const opacity = p.opacity(g[3]);
            chi[i] = opacity.chi;
            if (hydro) {
                exchange(u[i], g, p, opacity, *stage);
            } else {
                net += stationary(u[i], g, p, opacity, dt, ratio);
            }
        }
        t += dt;
        snapshot(run, box, u, steps + 1, t / p.timeUnit, p.energyUnit, t >= end);
    }
    finish(run, box, u, steps, initial, net, ratio, {p.origin, p.origin, p.origin}, &p, gas);
}

template <class Rows>
void snapshot(Run const& run, Box const& box, Rows const& u, long long step,
    double time, double scale, bool final) {
    bool const due = run.outputEvery ? final || step % run.outputEvery == 0 :
                                      run.movieSlice && (step == 0 || final);
    if (!run.output || !due) {
        return;
    }
    std::ofstream out;
    out.exceptions(std::ios::badbit | std::ios::failbit);
    auto const base = std::string(run.name) + "." + std::to_string(step);
    if (run.movieSlice) {
        // Native double time, then ny rows of nx floats at k = nz/2.
        out.open(base + ".xy.bin", std::ios::binary);
        out.write(reinterpret_cast<char const *>(&time), sizeof(time));
        std::vector<float> row(box.n[0]);
        int i = (box.n[2] / 2) * box.stride[2];
        for (int j = 0; j < box.n[1]; ++j) {
            for (auto &e : row)
                e = static_cast<float>(u[i++][0] / scale);
            out.write(reinterpret_cast<char const *>(row.data()), row.size() * sizeof(float));
        }
        out.close();
        return;
    }
    // Regular output retains the three central sections and final full CSV.
    out.open(base + ".slices.csv");
    out << "time,i,j,k,E\n" << std::setprecision(17);
    for (int i = 0; i < box.size(); ++i) {
        auto const x = box.index(i);
        if (x[0] == box.n[0] / 2 || x[1] == box.n[1] / 2 || x[2] == box.n[2] / 2) {
            out << time << ',' << x[0] << ',' << x[1] << ',' << x[2] << ',' << u[i][0] / scale << '\n';
        }
    }
    out.close();
}

template <class U>
void opticalRun(Run const& run, std::string_view key) {
    int const n = run.width;
    bool const point = key == "point_source";
    bool const pulse = point || key == "line_source";
    bool const crossing = key == "crossing_beams";
    bool const single = key == "single_shadow";
    bool const screen = !pulse && !crossing;
    auto const& mode = getOptions().run.mode;
    if (!mode.empty() && !(crossing && mode == "one_beam")) {
        throw std::invalid_argument("Unsupported Cartesian light source mode");
    }
    double const ratio = getOptions().radiation.clightRsla;
    int const m = (3 * n + 2) / 5;
    Box const box = pulse ? Box({n, n, n}, {4, 4, 4}) :
        crossing ? Box({n, 4 * n, n}, {1, 4, 1}) : Box({n, m, m}, {1, .6, .6});
    Point const origin = pulse ? Point{-2, -2, -2} :
        crossing ? Point{} : Point{-.5, -.3, -.3};
    double const angle = (crossing ? 45. : single ? 0. : 14.) * std::numbers::pi / 180;
    double const c = std::cos(angle), s = std::sin(angle);
    U const up = plane::beam<U>(c, s), down = plane::beam<U>(crossing ? -c : c, crossing ? s : -s);
    std::vector<U> u(box.size()), next(box.size());
    std::vector<double> opacity(screen ? box.size() : 0);
    long double initial = 0, net = 0;
    if (pulse) {
        int const lo = (n - 1) / 2, hi = n / 2;
        double const size = box.h[0] * (hi - lo + 1);
        for (int k = point ? lo : 0; k <= (point ? hi : n - 1); ++k) {
            for (int j = lo; j <= hi; ++j) {
                for (int i = lo; i <= hi; ++i) {
                    double const density = 1 / (size * size * (point ? size : 4));
                    isotropic(u[i + n * (j + n * k)], density);
                    initial += ratio * density;
                }
            }
        }
    } else if (screen) {
        for (int i = 0; i < box.size(); ++i) {
            auto const x = box.index(i);
            double const y = origin[1] + (x[1] + .5) * box.h[1];
            double const z = origin[2] + (x[2] + .5) * box.h[2];
            opacity[i] = plane::cloud(origin[0] + (x[0] + .5) * box.h[0], std::hypot(y, z));
        }
    }
    auto const face = [&](int, Index pos, int d, int sign, U const& a, U const& f) {
        U out{};
        if (pulse) {
            add(out, .5, a);
            add(out, .5 * sign, f);
        } else if (crossing && sign < 0) {
            if constexpr (std::is_same_v<U, M1>) {
                out = plane::outgoingY(a, -1);
            }
            double const x = (pos[0] + .5) / n;
            double const z = (pos[2] + .5) / n;
            double const window = plane::aperture(z, box.h[2], .5);
            add(out, -s * window * plane::aperture(x, box.h[0], .25), up);
            if (mode.empty()) {
                add(out, -s * window * plane::aperture(x, box.h[0], .75), down);
            }
        } else if (screen && d == 0 && sign < 0) {
            add(out, -c, up);
            if (!single) {
                add(out, -c, down);
            }
        } else if (screen && d == 1) {
            if (!single) {
                double const escape = std::clamp(.5 * (s * a[0] + sign * a[2]), 0., s * a[0]);
                add(out, -s, sign > 0 ? down : up);
                if constexpr (std::is_same_v<U, M1>) {
                    if (a[0] > 0) {
                        add(out, escape / a[0], a);
                    }
                } else {
                    add(out, escape, sign > 0 ? up : down);
                }
            }
        } else {
            add(out, sign, f);
        }
        return out;
    };
    std::array<bool, 3> const periodic{crossing, false, !point};
    long long steps = 0;
    double const end = run.finalTime / ratio;
    snapshot(run, box, u, 0, 0, 1, false);
    for (double t = 0; t < end; ++steps) {
        double const dt = std::min(end - t, box.step());
        if (!(t + dt > t)) {
            throw std::runtime_error("Optical timestep stalled");
        }
        net += transport(box, u, next, {}, periodic, dt * ratio, ratio, false, face);
        u.swap(next);
        for (int i = 0; i < box.size(); ++i) {
            if (pulse) {
                plane::scatter(u[i], dt);
            } else {
                if (screen) {
                    double const before = u[i][0];
                    for (double& value : u[i]) {
                        value /= 1 + dt * opacity[i];
                    }
                    net += ratio * (u[i][0] - before);
                }
                net -= ratio * plane::clearUnderflow(u[i]);
                if (!(u[i][0] >= 0)) {
                    throw std::runtime_error("Negative 3D beam energy");
                }
                // A single attenuated ray stays on the cone boundary.
                // Check and restore the same angular identity used for a
                // ray pair, here with coincident directions and nonzero x.
                plane::align(u[i], up, down, crossing || single ? 0 : 1);
            }
        }
        t += dt;
        snapshot(run, box, u, steps + 1, t * ratio, 1, t >= end);
    }
    finish(run, box, u, steps, initial, net, ratio, origin);
}

template <class U, class Solver>
void evolveP2(Run const &run, Box const &box, Solver &dg, Setup const *sphere) {
    double const ratio = getOptions().radiation.clightRsla;
    double const end = run.finalTime / ratio;
    // For total degree two, mean = 0.4 center + 0.1 sum(face means).
    // GLF positivity therefore needs dt*(10/h + kappa) <= 1.
    int const substeps = sphere && run.width < 8 ? 5 : 4;
    double const step = box.step() / substeps;
    if (sphere && step * (10 / box.h[0] + sphere->opacity(1.).chi) > 1.)
        throw std::invalid_argument("Emitter opacity exceeds P2 explicit source CFL");
    std::vector<U> u(box.size());
    long long steps = 0;
    long double net = 0;
    snapshot(run, box, u, 0, 0, 1, false);
    for (double t = 0; t < end;) {
        double const dt = std::min(end - t, step);
        if (!(t + dt > t))
            throw std::runtime_error("P2 radiation timestep stalled");
        net += ratio * dg.advance(dt);
        ++steps;
        t = std::min(steps * step, end);
        if (t >= end || (run.output && run.outputEvery && steps % run.outputEvery == 0)) {
            dg.extract(u, box);
            snapshot(run, box, u, steps, t * ratio, 1, t >= end);
        }
    }
    std::vector<Gas> gas(sphere ? box.size() : 0);
    if (sphere) {
        for (int i = 0; i < box.size(); ++i) {
            auto const x = box.index(i);
            gas[i] = fluid(sphere->initial(x[0], x[1], x[2]));
        }
    }
    std::printf("space=%s time_scheme=SSPRK3 modes=%d limited_cells=%lld dt_max=%.10g\n",
        Solver::evolvedModes == 1 ? "WENO3" : "P2", Solver::evolvedModes, dg.reductions, step * ratio);
    finish(run, box, u, steps, 0, net, ratio, sphere ? Point{-2, -2, -2} : Point{}, sphere, gas);
}

template <class U>
void runP2(Run const &run, std::string_view name, int rank) {
    int const n = run.width;
    if (n % 2 || !getOptions().run.mode.empty())
        throw std::invalid_argument("P2 radiation needs even width and the symmetric default setup");
    auto const evolve = [&]<class State>(Box const& box, Setup const* sphere) {
        if (getOptions().hydro.weno()) {
            p2::Stage<State, true> grid(box, sphere);
            evolveP2<U>(run, box, grid, sphere);
        } else {
            p2::Stage<State> grid(box, sphere);
            evolveP2<U>(run, box, grid, sphere);
        }
    };
    if (name == "crossing_beams") {
        Box const box({n, 4 * n, n}, {1, 4, 1});
        using Rays = std::conditional_t<std::is_same_v<U, M1>, M1, p2::Pair>;
        evolve.template operator()<Rays>(box, nullptr);
    } else {
        Setup const p(name, rank, n);
        Box const box({n, n, n}, {4, 4, 4});
        evolve.template operator()<U>(box, &p);
    }
}

template <class U>
void adaptiveShell(Run const &run, std::string_view name) {
    auto const &options = getOptions();
    auto const &a = options.amr;
    if (run.order != 1 || run.integrator != "rk" || !run.restart.empty() || !options.run.mode.empty() ||
        (a.layout != "patch" && a.layout != "octree") || a.levels != 1 || a.ratio != 2 ||
        a.regridInterval || a.batchCycles || a.subcycle || a.regridByFineStep ||
        a.partition != AmrPartition::level || (!a.distributed && amr::distributed::sites() > 1))
        throw std::invalid_argument("Expected fixed Cartesian shell FV1 AMR with one 2:1 level");

    double const ratio = options.radiation.clightRsla;
    shell::Job const job{run.width, a.blockSize, a.layout == "octree", name == "dusty_shell",
        a.threshold, ratio, run.finalTime, run.output ? run.outputEvery : 0,
        run.output && run.movieSlice, run.output && !run.movieSlice};
    long long steps = 0;
    auto const summary = shell::launch<U>(job, [&](shell::Rows<U> const &rows, Setup const &p,
                                               long long step, double time, bool final) {
        int const n = run.width;
        Box const box({n, n, n}, {p.length, p.length, p.length});
        snapshot(run, box, rows, step, time, p.energyUnit, final);
        if (!final) return;

        auto const &b = rows.budget;
        auto const initial = b[shell::initialEnergy];
        long double net = b[shell::emission] + b[shell::floorHeat];
        long double change = b[shell::floorMass];
        for (int side = 0; side < 6; ++side) {
            int const at = shell::boundary + 3 * side;
            net += b[at] + b[at + 1];
            change += b[at + 2];
        }
        typename shell::Rows<U>::GasRows const gas{rows};
        long double mass = 0, material = 0;
        for (int i = 0; i < box.size(); ++i) {
            auto const g = gas[i];
            mass += g[3];
            material += g[4];
        }
        auto const initialMass = b[shell::initialMass];
        if (!(std::abs(mass - initialMass - change) < 1.e-10L * std::max(mass, initialMass)))
            throw std::runtime_error("Cartesian shell mass budget failed");
        finish(run, box, rows, step, initial, net, ratio, {p.origin, p.origin, p.origin}, &p, gas);

        long double const dx = box.h[0] / p.lengthUnit;
        long double const volume = dx * dx * dx;
        auto const energy = [&](long double x) { return double(x * volume / p.energyUnit); };
        auto const matter = [&](long double x) { return double(x * volume / p.densityUnit); };
        std::printf("initial_integral=%.17g material_integral=%.17g initial_mass=%.17g mass_integral=%.17g "
                    "source_integral=%.17g floor_mass=%.17g floor_energy=%.17g",
            energy(initial), energy(material), matter(initialMass), matter(mass), energy(b[shell::emission]),
            matter(b[shell::floorMass]), energy(b[shell::floorHeat]));
        constexpr char const *sides[] = {"xlo", "xhi", "ylo", "yhi", "zlo", "zhi"};
        for (int side = 0; side < 6; ++side) {
            int const at = shell::boundary + 3 * side;
            std::printf(" gas_%s=%.17g radiation_%s=%.17g mass_%s=%.17g", sides[side], energy(b[at]),
                sides[side], energy(b[at + 1]), sides[side], matter(b[at + 2]));
        }
        std::putchar('\n');
        steps = step;
    });
    summary.print(steps, adaptive_m1::momentOrder<U>);
}

template <class U>
void adaptiveOptical(Run const& run, std::string_view name) {
    auto const& options = getOptions();
    auto const& a = options.amr;
    auto const& mode = options.run.mode;
    bool const crossing = name == "crossing_beams";
    if (run.order != 1 || run.integrator != "rk" || !run.restart.empty() ||
        (!mode.empty() && !(crossing && mode == "one_beam")) ||
        (a.layout != "patch" && a.layout != "octree") || a.levels != 1 || a.ratio != 2 ||
        a.regridInterval || a.batchCycles || a.subcycle || a.regridByFineStep ||
        a.partition != AmrPartition::level || (!a.distributed && amr::distributed::sites() > 1))
        throw std::invalid_argument("Expected fixed Cartesian optical FV1 AMR with one 2:1 level");

    double const ratio = options.radiation.clightRsla;
    auto const problem = crossing ? optical::Case::crossing :
        name == "single_shadow" ? optical::Case::single : optical::Case::pair;
    optical::Job const job{run.width, a.blockSize, a.layout == "octree", mode == "one_beam",
        a.threshold, ratio, run.finalTime, run.output ? run.outputEvery : 0,
        run.output && run.movieSlice, run.output && !run.movieSlice, problem};
    AmrOptics<U> const optics(name, mode, run.width);
    auto const& box = optics.box;
    long long steps = 0;
    auto const summary = optical::launch<U>(job, [&](auto const& rows, long long step, double t, bool final) {
        snapshot(run, box, rows, step, t, 1, final);
        if (final) {
            auto const& [xl, xh, yl, yh, absorbed, underflow] = rows.budget;
            long double const net = xl + xh + yl + yh - absorbed - underflow;
            double const dv = box.h[0] * box.h[1] * box.h[2];
            finish(run, box, rows, step, 0, net / dv, ratio, optics.origin);
            std::printf("initial_integral=0 boundary_xlo=%.17g boundary_xhi=%.17g "
                "boundary_ylo=%.17g boundary_yhi=%.17g absorbed_integral=%.17g underflow_integral=%.17g\n",
                double(xl), double(xh), double(yl), double(yh), double(absorbed), double(underflow));
            steps = step;
        }
    });
    summary.print(steps, adaptive_m1::momentOrder<U>);
}

template <class U>
void adaptiveSphere(Run const& run) {
    auto const& options = getOptions();
    auto const& a = options.amr;
    auto const& mode = options.run.mode;
    bool const equilibrium = run.name.starts_with("equilibrium_sphere_");
    auto const thermal = run.name.starts_with("ensman_heating_") ? sphere::Thermal::heating :
        run.name.starts_with("ensman_cooling_") ? sphere::Thermal::cooling : sphere::Thermal::none;
    auto const pulse = run.name.starts_with("point_source_") ? sphere::Pulse::point :
        run.name.starts_with("line_source_") ? sphere::Pulse::line : sphere::Pulse::none;
    if (run.order != 1 || run.integrator != "rk" || !run.restart.empty() ||
        (!mode.empty() && (equilibrium || thermal != sphere::Thermal::none ||
            pulse != sphere::Pulse::none || mode != "opaque")) || (a.layout != "patch" && a.layout != "octree") ||
        a.levels != 1 || a.ratio != 2 || a.regridInterval || a.batchCycles || a.subcycle ||
        a.regridByFineStep || a.partition != AmrPartition::level ||
        (!a.distributed && amr::distributed::sites() > 1))
        throw std::invalid_argument("Expected fixed Cartesian sphere FV1 AMR with one 2:1 level");

    int const n = run.width;
    double const ratio = options.radiation.clightRsla;
    sphere::Job const job{n, a.blockSize, a.layout == "octree", mode == "opaque",
        a.threshold, ratio, run.finalTime, run.output ? run.outputEvery : 0,
        run.output && run.movieSlice, run.output && !run.movieSlice, equilibrium, pulse, thermal};
    job.check();
    constexpr int rank = adaptive_m1::momentOrder<U>;
    std::optional<Setup> setup;
    if (!job.optical()) setup.emplace(job.setup(rank));
    double const length = setup ? setup->length : 4, x = setup ? setup->origin : -2;
    Box const box({n, n, n}, {length, length, length});
    long long steps = 0;
    auto const summary = sphere::launch<U>(job, [&](auto const& rows, long long step, double t, bool final) {
        snapshot(run, box, rows, step, setup ? t / setup->timeUnit : t, setup ? setup->energyUnit : 1., final);
        if (final) {
            long double const net = (rows.source - rows.escape) * box.size() / (length * length * length);
            long double const initial = rows.initial * box.size() / (length * length * length);
            finish(run, box, rows, step, initial, net, ratio, {x, x, x}, setup ? &*setup : nullptr, rows.gas);
            auto const integral = [&](long double value) {
                if (job.shell()) {
                    auto const unit = static_cast<long double>(setup->lengthUnit);
                    value /= unit * unit * unit * setup->energyUnit;
                }
                return double(value);
            };
            if (!job.bath()) std::printf("initial_integral=%.17g ", integral(rows.initial));
            std::printf("source_integral=%.17g escape_integral=%.17g\n", integral(rows.source), integral(rows.escape));
            steps = step;
        }
    });
    summary.print(steps, rank);
}

template <class U>
void adaptiveMoments(Run const& run, std::string_view name) {
    auto const& options = getOptions();
    auto const& a = options.amr;
    if (run.order != 1 || run.integrator != "rk" || !run.restart.empty() ||
        !options.run.mode.empty() || (a.layout != "patch" && a.layout != "octree") ||
        a.levels != 1 || a.ratio != 2 || a.regridInterval || a.batchCycles || a.subcycle ||
        a.regridByFineStep || a.partition != AmrPartition::level ||
        (!a.distributed && amr::distributed::sites() > 1))
        throw std::invalid_argument("Expected fixed Cartesian FV1 AMR with one 2:1 level");

    int const n = run.width;
    double const ratio = options.radiation.clightRsla;
    adaptive_m1::Job const job{n, a.blockSize, name == "radiation_front", a.layout == "octree",
        a.threshold, ratio, run.finalTime, run.output ? run.outputEvery : 0, run.output && run.movieSlice,
        name == "radiation", name == "marshak", name == "su_olson",
        name == "advected_pulse", name == "radiative_acoustic", adaptive_m1::flowFor(name)};
    job.check();
    constexpr int rank = adaptive_m1::momentOrder<U>;
    Setup const setup(name, rank, n);
    double const length = setup.length;
    Box const box({n, n, n}, {length, length, length});
    long double initial = 0;
    for (int x = 0; !job.hydro() && x < n; ++x) {
        auto const s = setup.initial(x, 0, 0);
        double const gasEnergy = job.moving ? fluid(s)[4] : s.heat;
        initial += static_cast<long double>(n) * n * (gasEnergy + ratio * s.radiation[0]);
    }
    struct EmptyGas {
        std::array<double, 5> operator[](int) const { return {}; }
    };
    long long steps = 0;
    auto const summary = adaptive_m1::launch<U>(job, [&](auto const& rows, long long step, double t, bool final) {
        snapshot(run, box, rows, step, t / setup.timeUnit, setup.energyUnit, final);
        if (final) {
            if (job.hydro()) {
                // Rebuild the actual mixed-resolution initial integral
                // in x order, independent of the ownership partition.
                Setup const fine(name, rank, 2 * n);
                long double initialMass = 0, material = 0, mass = 0;
                for (int i = 0; i < n; ++i) {
                    int const count = rows.refined[i] ? 2 : 1;
                    auto const& profile = count == 2 ? fine : setup;
                    for (int child = 0; child < count; ++child) {
                        auto const s = profile.initial(count * i + child, 0, 0);
                        initial += (fluid(s)[4] + ratio * s.radiation[0]) / count;
                        initialMass += s.rho / count;
                    }
                    auto const& g = rows.gas.base[i];
                    material += g[4];
                    mass += g[3];
                }
                // Per-area transfers become sums of coarse cell averages
                // after dividing by the base cell width. Radiation carries
                // R in the total, cancelling the 1/R in its transport.
                auto const& [lo, hi] = rows.transfers;
                long double const dx = length / n;
                auto const net = [&](int k) { return (static_cast<long double>(lo[k]) + hi[k]) / dx; };
                if (!(std::abs(mass - initialMass - net(2)) < 1.e-10L * std::max(mass, initialMass)))
                    throw std::runtime_error("Cartesian gas mass budget failed");
                double const x = setup.origin;
                finish(run, box, rows, step, initial * n * n, (net(0) + net(1)) * n * n,
                    ratio, {x, x, x}, &setup, rows.gas);
                double const side = length / setup.lengthUnit;
                double const volume = side * side * side / n;
                if (job.physicalGas()) {
                    auto const energy = [&](double v) { return double(v / dx * volume / setup.energyUnit); };
                    auto const matter = [&](double v) { return double(v / dx * volume / setup.densityUnit); };
                    std::printf("gas_left=%.17g gas_right=%.17g radiation_left=%.17g radiation_right=%.17g "
                                "mass_left=%.17g mass_right=%.17g\n",
                        energy(lo[0]), energy(hi[0]), energy(lo[1]), energy(hi[1]), matter(lo[2]), matter(hi[2]));
                }
                std::printf("initial_integral=%.17g material_integral=%.17g initial_mass=%.17g mass_integral=%.17g\n",
                    double(initial * volume / setup.energyUnit), double(material * volume / setup.energyUnit),
                    double(initialMass * volume / setup.densityUnit), double(mass * volume / setup.densityUnit));
            } else if (job.walls()) {
                auto const [left, right] = rows.boundary;
                long double material = 0;
                for (auto const& g : rows.gas.base) material += g[4];
                long double const volume = length * length * length;
                finish(run, box, rows, step, initial, (left + right + rows.source) * box.size() / volume,
                    ratio, {}, &setup, rows.gas);
                if (job.suOlson) std::printf("source_integral=%.17g ", double(rows.source));
                std::printf("boundary_left=%.17g boundary_right=%.17g material_integral=%.17g\n",
                    double(left), double(right), double(volume * material / n));
            } else if (job.moving) {
                finish(run, box, rows, step, initial, 0., ratio, {}, &setup, rows.gas);
            } else {
                finish(run, box, rows, step, initial, 0., ratio, {}, &setup, EmptyGas{});
            }
            steps = step;
        }
    });
    summary.print(steps, rank);
}

}    // namespace volume

void runVolumeRadiation(Run const& run) {
    auto const name = run.name.substr(0, run.name.size() - 6);
    if (getOptions().amr.levels > 0 || getOptions().amr.layout == "octree") {
        if (name == "dusty_shell" || name == "radiating_blast") {
            if (run.name.ends_with("_m1")) return volume::adaptiveShell<volume::M1>(run, name);
            if (run.name.ends_with("_m2")) return volume::adaptiveShell<volume::M2>(run, name);
            if (run.name.ends_with("_m3")) return volume::adaptiveShell<volume::M3>(run, name);
            throw std::invalid_argument("Unsupported adaptive Cartesian shell order");
        }
        if (name == "crossing_beams" || name == "single_shadow" || name == "double_shadow") {
            if (run.name.ends_with("_m1")) return volume::adaptiveOptical<volume::M1>(run, name);
            if (run.name.ends_with("_m2")) return volume::adaptiveOptical<volume::M2>(run, name);
            if (run.name.ends_with("_m3")) return volume::adaptiveOptical<volume::M3>(run, name);
            if (run.name.ends_with("_m4") && name != "single_shadow")
                return volume::adaptiveOptical<volume::M4>(run, name);
            throw std::invalid_argument("Unsupported adaptive Cartesian optical order");
        }
        if (run.name == "emitting_sphere_3d_m1" || run.name == "equilibrium_sphere_3d_m1" ||
            run.name == "ensman_heating_3d_m1" || run.name == "ensman_cooling_3d_m1" ||
            run.name == "point_source_3d_m1" || run.name == "line_source_3d_m1")
            return volume::adaptiveSphere<volume::M1>(run);
        if (run.name == "emitting_sphere_3d_m2" || run.name == "equilibrium_sphere_3d_m2" ||
            run.name == "ensman_heating_3d_m2" || run.name == "ensman_cooling_3d_m2" ||
            run.name == "point_source_3d_m2" || run.name == "line_source_3d_m2")
            return volume::adaptiveSphere<volume::M2>(run);
        if (run.name == "emitting_sphere_3d_m3" || run.name == "equilibrium_sphere_3d_m3" ||
            run.name == "ensman_heating_3d_m3" || run.name == "ensman_cooling_3d_m3" ||
            run.name == "point_source_3d_m3" || run.name == "line_source_3d_m3")
            return volume::adaptiveSphere<volume::M3>(run);
        if (run.name == "emitting_sphere_3d_m4" || run.name == "point_source_3d_m4")
            return volume::adaptiveSphere<volume::M4>(run);
        if (run.name == "radiation_3d_m1" || run.name == "radiation_front_3d_m1" ||
            run.name == "gaussian_pulse_3d_m1" || run.name == "marshak_3d_m1" ||
            run.name == "su_olson_3d_m1" || run.name == "advected_pulse_3d_m1" ||
            run.name == "radiative_acoustic_3d_m1" || run.name == "pressure_tube_3d_m1" ||
            run.name == "subcritical_shock_3d_m1" || run.name == "supercritical_shock_3d_m1")
            return volume::adaptiveMoments<volume::M1>(run, name);
        if (run.name == "radiation_3d_m2" || run.name == "radiation_front_3d_m2" ||
            run.name == "gaussian_pulse_3d_m2" || run.name == "marshak_3d_m2" ||
            run.name == "su_olson_3d_m2" || run.name == "advected_pulse_3d_m2" ||
            run.name == "radiative_acoustic_3d_m2" || run.name == "pressure_tube_3d_m2" ||
            run.name == "subcritical_shock_3d_m2" || run.name == "supercritical_shock_3d_m2")
            return volume::adaptiveMoments<volume::M2>(run, name);
        if (run.name == "radiation_3d_m3" || run.name == "radiation_front_3d_m3" ||
            run.name == "gaussian_pulse_3d_m3" || run.name == "marshak_3d_m3" ||
            run.name == "su_olson_3d_m3" || run.name == "advected_pulse_3d_m3" ||
            run.name == "radiative_acoustic_3d_m3" || run.name == "pressure_tube_3d_m3" ||
            run.name == "subcritical_shock_3d_m3" || run.name == "supercritical_shock_3d_m3")
            return volume::adaptiveMoments<volume::M3>(run, name);
    }
    auto const solve = [&]<class U>(int rank) {
        if (run.order == 3) {
            if constexpr (std::is_same_v<U, volume::M4>) {
                throw std::invalid_argument("Cartesian M4 requires grid.order=1");
            } else {
                volume::runP2<U>(run, name, rank);
            }
        } else if (name == "crossing_beams" || name == "single_shadow" || name == "double_shadow" ||
            name == "line_source" || name == "point_source") {
            volume::opticalRun<U>(run, name);
        } else {
            volume::materialRun<U>(run, volume::Setup(name, rank, run.width, getOptions().run.mode));
        }
    };
    if (run.name.ends_with("_m1")) {
        solve.operator()<volume::M1>(1);
    } else if (run.name.ends_with("_m2")) {
        solve.operator()<volume::M2>(2);
    } else if (run.name.ends_with("_m4")) {
        solve.operator()<volume::M4>(4);
    } else {
        solve.operator()<volume::M3>(3);
    }
}

}    // namespace problems
