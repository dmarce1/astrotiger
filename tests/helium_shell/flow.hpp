// Two independent seeded local problems. The longitudinal coordinate is
// basal arc length in the annulus, radius in the spherical implosion.
#pragma once

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <vector>

#include <helmholtz/eos.hpp>

#include "planar_detonation.hpp"

namespace shell {

enum class Burn { live, inert, coast, interrupt };
enum class Mesh { uniform, adaptive, early, edge4, edge8 };

struct Controls {
    bool core = false;
    int n = 4; // finest cells per probe half-spacing R
    double scale = 2.e7, rho = 1.e6, temperature = 1.e8;
    double amplitude = 2.e9; // shell seed temperature or core density ratio
    double base = 5.e8, height = 4.e7, gravity = 5.e8, helium = 1;
    double cfl = 0.6, cap = 1;
    int radial = 0; // target rows per R, zero follows n
    double fixedStep = 0; // seconds, zero follows CFL
    Mesh mesh = Mesh::uniform;
    Burn burn = Burn::live;
    bool mask = true;

    void validate() const {
        if (!(n >= 2 && n <= 256 && n % 2 == 0 && scale >= 1 && scale <= 1.e9 &&
              rho >= 1.e4 && rho <= 1.e8 && temperature >= 1.e7 && temperature <= 2.e8 &&
              cfl >= 0.01 && cfl <= 0.8 && cap > 0 && cap <= 1))
            throw std::invalid_argument("Invalid scale, density, temperature, even n, CFL or cap");
        if (!(fixedStep >= 0 && std::isfinite(fixedStep)) ||
            (radial && (core || radial < 2 || radial > 64 || radial % 2)))
            throw std::invalid_argument("Invalid fixed step or shell radial resolution");
        if (!core && burn == Burn::interrupt)
            throw std::invalid_argument("Interrupted compression requires a core");
        if (core) {
            if (!(amplitude >= 1 && amplitude <= 4))
                throw std::invalid_argument("Invalid compression");
        } else if (!(base >= 4 * scale && base <= 2.e10 && height >= scale &&
                       height <= 8 * scale && gravity >= 0 && gravity <= 2.e9 &&
                       helium >= 0.5 && helium <= 1 && amplitude >= temperature &&
                       amplitude <= 4.e9 && n <= 64)) {
            throw std::invalid_argument("Invalid shell geometry, composition or seed");
        }
    }
};

using State = HelmholtzState<double, 2>;
struct Cell {
    State u{}; // longitudinal and transverse momentum, density, total gas energy
    State::Closure gas{};
    nuclear::Fractions x{};
    double seed = 0, heat = 0, temperature = 0, rate = 0;
    bool shocked = false;
    double rho() const { return u[2]; }
    double v(int axis) const { return u[axis] / rho(); }
    double e() const { return (u[3] - 0.5 * (u[0] * v(0) + u[1] * v(1))) / rho(); }
};

struct Layer {
    double r, phi, gravity;
    double rho, pressure, lower, upper; // hydrostatic reference, center and faces
};

struct Column {
    int index, width;
    double lo, hi, volume; // cm; volume per steradian for core, arc length otherwise
    double consumed = 0; // signed network loss of basal He or core C this step, g/cm or g/sr
    double center() const { return 0.5 * (lo + hi); }
};

struct Budget {
    double mass = 0, energy = 0, seed = 0, heat = 0, fuel = 0;
    void add(double dm, Cell const &a, double phi, std::size_t species) {
        mass += dm;
        energy += dm * (a.u[3] / a.rho() + phi);
        seed += dm * a.seed;
        heat += dm * a.heat;
        fuel += dm * a.x[species];
    }
};

class Flow {
    helmholtz::Eos eos;
    nuclear::Network network;
    std::vector<Cell> cells, work;
    std::vector<Column> grid, next;
    std::vector<Layer> layers;
    Budget initial{}, lost{};

    Column column(int i, int w) const {
        double const l = i * dx, r = (i + w) * dx;
        return {i, w, l, r, p.core ? (r - l) * (r * r + l * r + l * l) / 3 : r - l};
    }
    double potential(double r) const { return p.gravity * p.base * ((r - p.base) / r); }
    int offset(int i, int j) const { return i * rows + j; }

    enum class Closure { initial, transported, burned };
    void close(Cell &a, Closure from) const {
        auto const mix = detonation::plasma(a.x);
        if (from == Closure::transported)
            a.temperature = eos.temperature_from_energy(a.rho(), a.e(), mix, a.temperature);
        auto const z = eos.evaluate({a.temperature, a.rho(), mix.abar, mix.zbar});
        a.gas = {z.total.pressure.value, z.response.newtonian_sound_speed};
        if (from == Closure::initial)
            a.u[3] = a.rho() * z.total.energy.value;
#ifndef NDEBUG
        assert(a.gas.pressure > 0 && a.gas.sound > 0);
        assert(std::abs(std::accumulate(a.x.begin(), a.x.end(), 0.) - 1) < 1.e-12);
        assert(*std::ranges::min_element(a.x) >= 0);
        assert(a.seed >= -1.e-12 && a.seed <= 1 + 1.e-12);
#endif
    }

    // Hydrostatic half cells. Solve P(rho_j,T) + rho_j g_j dr/2 = P_{j-1/2}.
    void initialize() {
        Cell fuel;
        double const he = p.core ? 0 : p.helium;
        fuel.x[detonation::isotope(2, 4)] = he;
        fuel.x[detonation::isotope(6, 12)] = fuel.x[detonation::isotope(8, 16)] = 0.5 * (1 - he);
        fuel.temperature = p.temperature;
        fuel.u[2] = p.rho;
        close(fuel, Closure::initial);
        auto const mix = detonation::plasma(fuel.x);
        double pressure = fuel.gas.pressure;
        std::vector<Cell> ambient, seed;
        for (int j = 0; j < rows; ++j) {
            double const r = p.base + (j + 0.5) * dr;
            double const g = p.core ? 0 : p.gravity * (p.base / r) * (p.base / r);
            if (g > 0) {
                double lo = 1.e-4, hi = fuel.rho();
                for (int k = 0; k < 58; ++k) {
                    double const rho = 0.5 * (lo + hi);
                    auto const z = eos.evaluate({p.temperature, rho, mix.abar, mix.zbar});
                    (z.total.pressure.value + 0.5 * dr * g * rho > pressure ? hi : lo) = rho;
                }
                fuel.u[2] = hi;
                close(fuel, Closure::initial);
            }
            double const upper = pressure - dr * g * fuel.rho();
            if (!(upper > 0 && std::abs(0.5 * (pressure + upper) - fuel.gas.pressure) <
                    1.e-9 * pressure))
                throw std::domain_error("Shell extends past hydrostatic atmosphere");
            layers.push_back({r, p.core ? 0 : potential(r), g, fuel.rho(),
                fuel.gas.pressure, pressure, upper});
            pressure = upper;
            ambient.push_back(fuel);
            Cell a = fuel;
            a.seed = 1;
            if (p.core)
                a.u[2] *= p.amplitude;
            else
                a.temperature = p.amplitude;
            close(a, Closure::initial);
            seed.push_back(a);
        }
        for (int k = 0; k < (p.core ? 22 : 12) * p.n;) {
            bool const inSeed = p.core ? k >= 20 * p.n : k < p.n;
            bool const fine = p.mesh == Mesh::uniform || inSeed ||
                (p.mesh == Mesh::edge4 && k < 4 * p.n) || (p.mesh == Mesh::edge8 && k < 8 * p.n);
            int const width = fine ? 1 : 2;
            grid.push_back(column(k, width));
            for (int j = 0; j < rows; ++j)
                cells.push_back(inSeed && (p.core || (j + 0.5) * dr < p.scale) ? seed[j] : ambient[j]);
            k += width;
        }
        sound = ambient[0].gas.sound;
        initial = totals();
        columnMass = initial.mass / (12 * p.scale);
    }

    // Two levels, monotone refinement. A complete column splits before the
    // front arrives. Constant injection conserves even unequal spherical volumes.
    void refine() {
        int const buffer = p.mesh == Mesh::early ? 8 : 4;
        int edge = p.core ? 20 * p.n : p.n;
        for (int i = 0; i < size(); ++i)
            for (int j = 0; j < rows; ++j) {
                auto const &a = at(i, j);
                if (a.shocked || a.gas.pressure > 1.01 * layers[j].pressure)
                    edge = p.core ? std::min(edge, grid[i].index) :
                        std::max(edge, grid[i].index + grid[i].width);
            }
        int const cut = p.core ? edge - buffer : edge + buffer;
        if ((p.core && cut >= refined) || (!p.core && cut <= refined))
            return;
        refined = cut;
        work.clear();
        next.clear();
        for (int i = 0; i < size(); ++i) {
            auto const &c = grid[i];
            bool const split = c.width == 2 && (p.core ? c.index >= cut : c.index < cut);
            splits += split;
            for (int k = 0; k <= int(split); ++k) {
                next.push_back(split ? column(c.index + k, 1) : c);
                auto const it = cells.begin() + offset(i, 0);
                work.insert(work.end(), it, it + rows);
            }
        }
        cells.swap(work);
        grid.swap(next);
    }

    Budget totals() const {
        Budget out = lost;
        for (int i = 0; i < size(); ++i)
            for (int j = 0; j < rows; ++j)
                out.add(volume(i, j) * at(i, j).rho(), at(i, j), layers[j].phi, fuelIndex);
        return out;
    }

    // One solve per face. Specific tracers accumulate only the incoming
    // mass times the donor difference and are divided by the new density.
    void face(int i, int j, int d, int side, double area, double dt) {
        if (area == 0)
            return;
        int const l = offset(i, j);
        int const h = side ? l : l + (d ? 1 : rows);
        auto const &a = cells[l], &b = cells[h];
        auto ga = a.gas, gb = b.gas;
        auto const &row = layers[j];
        double const r = row.r + (side == -1 ? -0.5 : 0.5) * dr;
        double const phi = d ? potential(r) : row.phi;
        double const ref = d ? (side == -1 ? row.lower : row.upper) : 0;
        if (d) {
            auto reconstruct = [ref](double pressure, double center) {
                double const face = ref + (pressure - center);
                return face > 0 ? face : pressure * (ref / center);
            };
            ga.pressure = reconstruct(ga.pressure, row.pressure);
            gb.pressure = reconstruct(gb.pressure, layers[side ? j : j + 1].pressure);
        }
        State f;
        if (side < 0 || (side > 0 && a.v(d) < 0)) {
            // Symmetry at the seed and reflecting base. The outer diode
            // permits escape but supplies no additional mass or energy.
            State ghost = a.u;
            ghost[d] *= -1;
            f = side < 0 ? solveRiemannProblem(ghost, a.u, d, ga, ga) :
                           solveRiemannProblem(a.u, ghost, d, ga, ga);
            f[1 - d] = f[2] = f[3] = 0;
        } else if (side > 0) {
            f = a.u.flux(d, ga);
            lost.add(dt * area * f[2], a, phi, fuelIndex);
            lost.energy += dt * area * a.v(d) * ga.pressure;
        } else {
            f = solveRiemannProblem(a.u, b.u, d, ga, gb);
        }
        auto apply = [&](int k, int x, int y, Cell const &donor, double sign) {
            double const w = sign * dt * area / volume(x, y);
            auto const &src = cells[k];
            auto &out = work[k];
            // Cancel the spherical pressure source or the stationary
            // atmosphere at each face. Transport angular momentum and E+rho Phi.
            out.u[0] += w * (p.core ? f[0] - src.gas.pressure :
                (d ? f[0] * r / layers[y].r : f[0]));
            out.u[1] += w * (f[1] - ref);
            out.u[2] += w * f[2];
            out.u[3] += w * (f[3] + f[2] * (phi - layers[y].phi));
            double const incoming = w * f[2];
            if (incoming <= 0)
                return;
            for (std::size_t s = 0; s < src.x.size(); ++s)
                out.x[s] += incoming * (donor.x[s] - src.x[s]);
            out.seed += incoming * (donor.seed - src.seed);
            out.heat += incoming * (donor.heat - src.heat);
        };
        apply(l, i, j, b, side < 0 ? 1 : -1);
        if (!side)
            apply(h, i + (1 - d), j + d, a, 1);
    }

    void transport(double dt) {
        work.assign(cells.size(), Cell{});
        for (int i = 0; i < size(); ++i) {
            grid[i].consumed = 0;
            auto const &c = grid[i];
            for (int j = 0; j < rows; ++j) {
                if (!i && !p.core)
                    face(i, j, 0, -1, dr, dt);
                face(i, j, 0, i + 1 == size(), p.core ? c.hi * c.hi : dr, dt);
                if (!p.core) {
                    if (!j)
                        face(i, j, 1, -1, c.volume, dt);
                    face(i, j, 1, j + 1 == rows, c.volume * (layers[j].r + 0.5 * dr) / p.base, dt);
                }
            }
        }
        for (int i = 0; i < size(); ++i)
            for (int j = 0; j < rows; ++j) {
                int const k = offset(i, j);
                auto const &a = cells[k];
                auto &b = work[k];
                if (!p.core) {
                    auto const &l = layers[j];
                    b.u[1] += dt * ((a.gas.pressure - l.pressure + a.u[0] * a.v(0)) / l.r -
                        (a.rho() - l.rho) * l.gravity);
                }
                for (int f = 0; f < 4; ++f)
                    b.u[f] += a.u[f];
                if (!(b.rho() > 0 && b.e() > 0))
                    throw std::domain_error("Inadmissible transport");
                double const inv = 1 / b.rho();
                for (std::size_t s = 0; s < a.x.size(); ++s)
                    b.x[s] = a.x[s] + b.x[s] * inv;
                b.seed = a.seed + b.seed * inv;
                b.heat = a.heat + b.heat * inv;
                b.temperature = a.temperature;
                if (b.u == a.u && b.x == a.x)
                    b.gas = a.gas;
                else {
                    try {
                        close(b, Closure::transported);
                    } catch (std::exception const &error) {
                        std::ostringstream message;
                        message.precision(17);
                        message << error.what() << (p.core ? " in core" : " in shell")
                                << " after transport, step=" << steps << " dt=" << dt
                                << " i=" << i << " j=" << j << " rho=" << b.rho()
                                << " e=" << b.e() << " previous_T=" << a.temperature
                                << " v=" << b.v(0) << " w=" << b.v(1);
                        throw std::domain_error(message.str());
                    }
                }
                auto mark = [&](Cell &prev, int axis) {
                    if (detonation::shock(prev.gas.pressure, b.gas.pressure, prev.v(axis), b.v(axis)))
                        prev.shocked = b.shocked = true;
                };
                if (i)
                    mark(work[k - rows], 0);
                if (j)
                    mark(work[k - 1], 1);
            }
        cells.swap(work);
    }

    void react(double dt) {
        nuclear::Fractions scratch;
        for (int i = 0; i < size(); ++i)
            for (int j = 0; j < rows; ++j) {
                Cell &a = cells[offset(i, j)];
                if (p.mask && a.shocked) {
                    ++vetoes;
                    continue;
                }
                if (a.temperature < (p.core ? 1.1e9 : 2.1e8))
                    continue;
                double t = a.temperature;
                double const length = p.core ? grid[i].width * dx :
                    std::min(grid[i].width * dx * layers[j].r / p.base, dr);
                auto const result = detonation::burn(dt, dt * a.gas.sound / length,
                    p.cap, false, 1, a.e(), a.x, scratch, [&](double duration, auto x) {
                        auto const z = network.burn(a.rho(), a.temperature, duration, x);
                        t = z.temperature;
                        return z.specificHeatRelease;
                    });
                if (result.elapsed < dt) {
                    ++limited;
                    minClock = std::min(minClock, result.elapsed / dt);
                }
                // burn() saves the post-transport, pre-solve composition in scratch.
                // Count the accepted source only, including any net fuel production.
                double const dm = volume(i, j) * a.rho();
                double const delta = scratch[fuelIndex] - a.x[fuelIndex];
                double const used = dm * delta;
                consumed += used;
                if (!j) {
                    grid[i].consumed = used;
                    // The stations are aligned faces even on the parent grid.
                    // Capture source changes between output samples and during
                    // loss of tracking. This is a fixed-position sum, not a tracer.
                    int const face = grid[i].index;
                    if (face >= 2 * p.n && face <= 10 * p.n && face % (2 * p.n) == 0)
                        stationLoss[face / (2 * p.n) - 1] += delta;
                }
                source += dm * result.heat;
                a.heat += result.heat;
                a.rate = result.heat / dt;
                a.u[3] += a.rho() * result.heat;
                a.temperature = t;
                // Network::burn already inverted the accepted energy for the new X.
                close(a, Closure::burned);
            }
    }

public:
    Controls const p;
    std::size_t const fuelIndex;
    double const dx;
    int const rows;
    double const dr;
    std::array<double, 5> stationLoss{}; // cumulative net source decrement in X at 2,4,...,10R
    double time = 0, sound = 0, columnMass = 0, source = 0, consumed = 0, minClock = 1;
    int refined, steps = 0, splits = 0, limited = 0, vetoes = 0;

    explicit Flow(Controls input) : p((input.validate(), input)),
        fuelIndex(p.core ? detonation::isotope(6, 12) : detonation::isotope(2, 4)), dx(p.scale / p.n),
        rows(p.core ? 1 : int(std::round(p.height / (p.radial ? p.scale / p.radial : dx)))),
        dr(p.core ? 0 : p.height / rows),
        refined(p.core ? 20 * p.n : p.n) {
        initialize();
    }
    int size() const { return int(grid.size()); }
    Cell const &at(int i, int j = 0) const { return cells[offset(i, j)]; }
    Column const &col(int i) const { return grid[i]; }
    Layer const &layer(int j) const { return layers[j]; }
    double volume(int i, int j) const {
        return grid[i].volume * (p.core ? 1 : layers[j].r * dr / p.base);
    }
    double balance() const {
        auto const t = totals();
        return std::max({std::abs(t.mass - initial.mass) / initial.mass,
            std::abs(t.energy - initial.energy - source) / initial.energy,
            std::abs(t.seed - initial.seed) / initial.seed,
            std::abs(t.fuel + consumed - initial.fuel) / initial.fuel,
            std::abs(t.heat - source) / initial.energy});
    }
    double step(bool allow = true) {
        if (p.mesh == Mesh::adaptive || p.mesh == Mesh::early)
            refine();
        double rate = 0;
        for (int i = 0; i < size(); ++i)
            for (int j = 0; j < rows; ++j) {
                auto const &a = at(i, j);
                auto const &c = grid[i];
                double const longitudinal = (std::abs(a.v(0)) + a.gas.sound) *
                    (p.core ? c.hi * c.hi / c.volume : p.base / (c.volume * layers[j].r));
                double const transverse = p.core ? 0 : (std::abs(a.v(1)) + a.gas.sound) *
                    (1 / dr + 0.5 / layers[j].r);
                rate = std::max(rate, longitudinal + transverse);
            }
        double const stable = p.cfl / rate;
        if (p.fixedStep > stable)
            throw std::domain_error("Fixed timestep exceeds CFL bound");
        double const dt = p.fixedStep ? p.fixedStep : stable;
        if (!(time + dt > time) || ++steps > 100000)
            throw std::runtime_error("Stalled hydro step");
        transport(dt);
        if (p.burn != Burn::inert && allow)
            react(dt);
        time += dt;
        return dt;
    }
};

}    // namespace shell
