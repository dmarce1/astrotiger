#include <algorithm>
#include <cassert>
#include <cmath>
#include <numbers>
#include <span>
#include <stdexcept>
#include <utility>

#include "grmhd.hpp"
#include "rotating_grmhd.hpp"
#include "stellar_magnetosphere.hpp"

namespace stellar {
namespace {

constexpr double pi = std::numbers::pi;
constexpr auto flat = fo_ccz4::minkowski();
constexpr double gamma = 2;

// dS_hat_phi / dv at fixed D and p/rho^2. With W=D/rho, the derivative
// of (rho+2p)W^2 v is D W^3 + 2p W^2.
double tangent(double d, double rho, double p, double b) {
    double const w = d / rho;
    return (d * w + 2 * p) * w * w + b * b;
}

void check(Setup const &s) {
    if (s.shells < 2 || s.grid.polar < 6 || s.polarRatio < 1 ||
        s.grid.polar % s.polarRatio || s.grid.polar / s.polarRatio < 3 || !(s.floor >= 0 && std::isfinite(s.floor)) ||
        std::size_t(s.shells) > std::vector<double>().max_size() / 16 / s.grid.polar) {
        throw std::invalid_argument("Invalid stellar grid or initial floor");
    }
}

// The toroidal field contributes B_t^2/2 to Eulerian energy but cancels
// from S_hat_phi. At fixed meridional velocity zero the remaining inverse
// is exactly transverse-field Valencia recovery in the physical triad.
grmhd::Primitive primitive(double d, double tau, double momentum, double field) {
    grmhd::Conserved const u{0, 0, momentum, d, tau, field, 0, 0, 0};
    return grmhd::Point(flat, u, gamma).primitive;
}

}    // namespace

Budget &Budget::operator+=(Budget const &b) {
    surface += b.surface;
    reaction += b.reaction;
    outgoing += b.outgoing;
    escaped += b.escaped;
    removed += b.removed;
    workError += b.workError;
    local.parallel += b.local.parallel;
    local.dominance += b.local.dominance;
    local.nullField += b.local.nullField;
    local.caps += b.local.caps;
    local.nulls += b.local.nulls;
    return *this;
}

System::System(Setup s, ffe::gr::Magnetosphere shell, double inner, auto sample, auto potential)
  : setup_(s)
  , exterior_(std::move(shell))
  , maxStep_(exterior_.mesh().maxStep())
  , annulus_(inner > 0)
  , rings_(s.grid.polar / s.polarRatio) {
    auto const &mesh = exterior_.mesh();
    int const n = rings_, fine = s.grid.polar;
    double const dt = pi / n;
    std::size_t const size = index(s.shells, 0);
    cells_.reserve(size);
    trace_.reserve(size);
    state_.resize(size);
    if (s.mode == Mode::live) {
        saved_.resize(size);
        rate_.resize(size);
    }

    // Match the angular curl stencil of the exterior on every shell.
    // For the annulus use the same monopole flux on both radial faces.
    std::vector<double> a(fine);
    for (int i = 0; i < s.shells; ++i) {
        if (inner == 0) {
            for (int j = 0; j < fine; ++j) {
                double const radius = mesh.point(0, j).r * ((i + 1.) / s.shells);
                a[j] = potential(radius, mesh.theta(j));
            }
        }
        double polar = 0;
        for (int j = 0; j < n; ++j) {
            int const begin = j * s.polarRatio, end = begin + s.polarRatio;
            int const left = begin + (s.polarRatio - 1) / 2, right = begin + s.polarRatio / 2;
            double const radius = 0.5 * (mesh.point(0, left).r + mesh.point(0, right).r);
            double const theta = (j + 0.5) * dt, dr = (radius - inner) / s.shells;
            double const r = inner + (i + 0.5) * dr;
            auto const [metric, rho, pressure, field] = sample(r, theta);
            double const c = metric.azimuth * r * std::sin(theta);
            double const volume = 2 * pi * dt * dr * metric.meridian * metric.meridian * r * c;
            double const v = (s.omega + metric.shiftRate) * c / metric.lapse;
            auto initial = [&](double d, double p) {
                return grmhd::fromPrimitive(flat, {d, {0, 0, v}, p, {field, 0, 0}, 0}, gamma);
            };
            auto u = initial(rho, pressure);
            double const entropy = pressure / (rho * rho);
            if (rho < s.floor) {
                auto const f = initial(s.floor, entropy * s.floor * s.floor);
                double const dj = c * (f[2] - u[2]);
                floor_ += {volume * (metric.lapse * ((f[3] - u[3]) + (f[4] - u[4])) -
                                       metric.shiftRate * dj), volume * dj};
                u = f;
            }
            // Sum integrated magnetic fluxes, never a mean of point samples.
            double radial = 0;
            for (int q = begin; q < end; ++q) {
                radial += inner > 0 ? potential(r, mesh.theta(q)) :
                    mesh.polarScale() * (a[std::min(q + 1, fine - 1)] - a[std::max(q - 1, 0)]);
            }
            radial *= 2 * pi * pi / fine;
            double const low = i > 0 ? cells_[index(i - 1, j)].radial : (inner > 0 ? radial : 0);
            polar -= radial - low;
            if (j == n - 1) {
                polar = 0;
            }
            cells_.push_back({metric.lapse, metric.shiftRate, c, volume, u[3], u[4], u[2],
                field, entropy, radial, polar});
            double const inertia = tangent(u[3], std::max(rho, s.floor),
                std::max(pressure, entropy * s.floor * s.floor), field);
            trace_.push_back({s.omega, 0, c * c * std::sqrt(inertia)});
            // Conservative torsional CFL bound using D <= rho h W^2.
            double const sum = std::abs(low) + std::abs(radial) + std::abs(polar) +
                (j > 0 ? std::abs(cells_[cells_.size() - 2].polar) : 0);
            if (sum > 0 && setup_.mode == Mode::live) {
                maxStep_ = std::min(maxStep_, 0.55 * volume * std::sqrt(u[3] + field * field)
                                                  / (metric.lapse * sum));
            }
        }
    }
    if (!(maxStep_ > 0)) {
        throw std::invalid_argument("Degenerate stellar cell or time step");
    }
}

System System::wind(Setup s, double flux, double density) {
    check(s);
    auto sample = [=](double r, double) {
        return Sample{{}, density, 0.1 * density, std::abs(flux) / (r * r)};
    };
    return {s, {ffe::gr::flatMesh(s.grid, 1), s.omega, ffe::gr::MichelWind{flux}}, 0.5,
        sample, [=](double, double t) { return flux * std::sin(t); }};
}

System System::dipole(Setup s, ffe::gr::Dipole field, double density) {
    check(s);
    // Ferraro potential, normalized to the exterior moment at r=1.
    // Only its axisymmetric component winds up in the stellar solver.
    double const mu = field.moment * std::cos(field.inclination);
    auto sample = [=](double r, double t) {
        double const br = (5 - 3 * r * r) * std::cos(t);
        double const bt = (6 * r * r - 5) * std::sin(t);
        return Sample{{}, density, 0.1 * density, std::abs(mu) * std::hypot(br, bt)};
    };
    auto potential = [=](double r, double t) {
        double const x = r * std::sin(t);
        return mu * 0.5 * (5 - 3 * r * r) * x * x;
    };
    return {s, {ffe::gr::flatMesh(s.grid, 1), s.omega, field}, 0., sample, potential};
}

System System::magnetic(Setup s, double current, int radial, int modes) {
    check(s);
    tov::MagneticStar const star(s.omega, current, tov::gamma, radial, modes);
    auto point = [&](double r, double t) {
        return star.sample({r * std::sin(t), 0, r * std::cos(t)});
    };
    auto metric = [](auto const &g, double x) {
        double const scale = std::exp(-g[fo_ccz4::logPhi]);
        return ffe::gr::Metric{std::exp(g[fo_ccz4::logAlpha]), g[fo_ccz4::beta + 1] / x,
            scale * std::sqrt(g[fo_ccz4::metric(0, 0)]),
            scale * std::sqrt(g[fo_ccz4::metric(1, 1)])};
    };
    auto surface = [&](double t) {
        double lo = 0, hi = 1.05 * std::max(star.equilibrium().pole, star.equilibrium().equator);
        if (point(hi, t).rho > 0) {
            throw std::domain_error("Magnetic surface not bracketed");
        }
        for (int it = 0; it < 46; ++it) {
            double const r = 0.5 * (lo + hi);
            (point(r, t).rho > 0 ? lo : hi) = r;
        }
        return hi;
    };
    ffe::gr::Mesh mesh(s.grid, surface, [&](double r, double t) {
        return metric(point(r, t).geometry, r * std::sin(t));
    });
    auto potential = [&](double r, double t) {
        double const x = r * std::sin(t);
        return x * x * point(r, t).potential;
    };
    double psi = 0;
    auto exterior = ffe::gr::Magnetosphere::fromPotential(std::move(mesh), s.omega,
        [&](auto const &m, int i, int j, int k) {
            if (k == 0) {
                psi = potential(m.point(i, j).r, m.theta(j));
            }
            return ffe::Vector{0, 0, psi};
        });
    auto sample = [&](double r, double t) {
        auto const p = point(r, t);
        auto const g = metric(p.geometry, r * std::sin(t));
        return Sample{g, p.rho, p.pressure, g.meridian * std::hypot(p.magnetic[0], p.magnetic[2])};
    };
    return {s, std::move(exterior), 0., sample, potential};
}

double System::omega(int j) const {
    assert(j >= 0 && j < setup_.grid.polar);
    return trace_[index(setup_.shells - 1, j / setup_.polarRatio)].omega;
}

void System::recover(std::size_t id) {
    auto const &c = cells_[id];
    auto const &u = state_[id];
    double const inverse = 1 / c.volume;
    double const b = c.arm * u.twist * inverse;
    double const tau = c.tau + (u.energy + c.shift * u.angular) * inverse / c.alpha - 0.5 * b * b;
    double const momentum = c.momentum + u.angular * inverse / c.arm;
    auto const p = primitive(c.density, tau, momentum, c.field);
    double const v = p.velocity[2];
    double const inertia = tangent(c.density, p.rho, p.pressure, c.field);
    trace_[id] = {c.alpha * v / c.arm - c.shift, c.alpha * c.arm * b,
        c.arm * c.arm * std::sqrt(inertia)};
}

void System::interiorFluxes() {
    std::fill(rate_.begin(), rate_.end(), State{});
    auto face = [&](std::size_t left, std::size_t right, double phi) {
        auto const &l = trace_[left];
        auto const &r = trace_[right];
        // Upwind the two linearized torsional characteristics. Work uses
        // the same traction and speed, on both sides, even for reversed B_n.
        double const sign = std::copysign(1., phi);
        double const speed = (l.impedance * l.omega + r.impedance * r.omega +
            sign * (r.tension - l.tension)) / (l.impedance + r.impedance);
        double const torque = phi * (sign * l.impedance * (l.omega - speed) - l.tension);
        double const power = speed * torque;
        double const winding = -phi * (speed - setup_.omega);
        rate_[left].energy -= power;
        rate_[left].angular -= torque;
        rate_[left].twist -= winding;
        rate_[right].energy += power;
        rate_[right].angular += torque;
        rate_[right].twist += winding;
    };
    int const n = rings_;
    for (int i = 0; i < setup_.shells; ++i) {
        for (int j = 0; j < n; ++j) {
            auto const id = index(i, j);
            auto const &c = cells_[id];
            if (i + 1 < setup_.shells) {
                face(id, id + n, c.radial);
            }
            if (j + 1 < n) {
                face(id, id + 1, c.polar);
            }
            if (i == 0 && annulus_) {
                // An annular wind has a free (zero traction) inner boundary.
                // The regular star has no flux at r=0.
                rate_[id].twist -= c.radial *
                    (trace_[id].omega - setup_.omega);
            }
        }
    }
}

template <int Stage, bool Track>
double System::Boundary::advance(ffe::gr::Mesh const &mesh, std::span<ffe::Fields const> input, double dt) {
    bool const live = star.setup_.mode == Mode::live;
    if (live) {
        star.interiorFluxes();
    } else if constexpr (!Track) {
        return 0;
    }
    constexpr double weight = Stage == 3 ? 2. / 3 : 1. / 6;
    double const angle = mesh.solidAngleStep();
    double work = 0;
    auto const grid = mesh.grid();
    bool const dynamic = live && star.setup_.surfaceInertia;
    double load = 0, inertia = 0;
    for (int j = 0; j < grid.polar; ++j) {
        auto const &g = mesh.point(0, j);
        int const ratio = star.setup_.polarRatio;
        auto const id = star.index(star.setup_.shells - 1, j / ratio);
        double const omega = star.trace_[id].omega;
        ffe::gr::Flux sum{};
        double poloidal = 0;
        for (int k = 0; k < grid.azimuth; ++k) {
            auto const f = input[std::size_t(j) * grid.azimuth + k];
            auto const flux = ffe::gr::outward(g, f);
            sum.power += flux.power;
            sum.torque += flux.torque;
            if (dynamic) {
                // The conductor replaces the electric update on a radial
                // half cell. After summing over a ring, skew longitude
                // differences vanish. These are the remaining curl terms.
                int const np = grid.azimuth;
                int const across = k < np / 2 ? k + np / 2 : k - np / 2;
                auto h = [&](int q, int p) {
                    auto const &a = mesh.point(0, q);
                    return a.c * a.alpha * input[std::size_t(q) * np + p].b.z;
                };
                double const hm = j == 0 ? h(j, across) : h(j - 1, k);
                double const hp = j + 1 == grid.polar ? h(j, across) : h(j + 1, k);
                auto const &g1 = mesh.point(1, j);
                auto const &f1 = input[(std::size_t(grid.polar) + j) * np + k];
                double const h0 = g.c * g.alpha * f.b.z;
                double const h1 = g1.c * g1.alpha * f1.b.z;
                double const e1 = g1.c * g1.alpha * f1.e.z;
                auto const b = g.density(f.b);
                load += b.x * (h0 - h1) + g.density(f.e).x * e1
                    - b.y * mesh.polarScale() * (hp - hm);
                poloidal += f.b.x * f.b.x + f.b.y * f.b.y;
            }
            if constexpr (Track) {
                result.workError += dt * weight * angle * std::abs(flux.power - omega * flux.torque);
            }
        }
        if (live) {
            auto &rate = star.rate_[id];
            rate.energy -= angle * sum.power;
            rate.angular -= angle * sum.torque;
            if (j % ratio == 0) {
                rate.twist += star.cells_[id].radial * (omega - star.setup_.omega);
            }
            if (dynamic) {
                inertia += g.volume() * g.c * g.c / g.alpha * poloidal;
            }
            if (dynamic && (j + 1) % ratio == 0) {
                // Differentiate the gamma-two Valencia recovery, holding
                // mass and the stellar poloidal field fixed. At fixed
                // angular speed the reaction has dK = Omega dJ.
                auto const &c = star.cells_[id];
                auto const &t = star.trace_[id];
                double const v = (omega + c.shift) * c.arm / c.alpha;
                double const z = t.impedance / c.arm;
                double const fluid = c.volume * z * z / c.alpha;
                double const heat = rate.energy - omega * rate.angular - t.tension * rate.twist;
                double const drive = rate.angular - (2 * v / (1 - v * v)) * (c.arm / c.alpha) * heat;
                double const torque = 0.5 * angle * load;
                double const field = 0.5 * angle * inertia;
                double const acceleration = (drive - torque) / (fluid + field);
                double const reaction = torque + field * acceleration;
                rate.angular -= reaction;
                rate.energy -= omega * reaction;
                if constexpr (Track) {
                    double const impulse = dt * weight * reaction;
                    result.reaction += {omega * impulse, impulse};
                    work += omega * impulse;
                    result.surface.angular += impulse;
                }
                load = inertia = 0;
            }
        }
        if constexpr (Track) {
            work += dt * weight * angle * sum.power;
            result.surface.angular += dt * weight * angle * sum.torque;
        }
    }
    if (live) {
        constexpr double w = Stage == 1 ? 1. : (Stage == 2 ? 0.25 : 2. / 3);
        for (std::size_t id = 0; id < star.state_.size(); ++id) {
            auto &u = star.state_[id];
            if constexpr (Stage == 1) {
                star.saved_[id] = u;
            }
            auto const &base = star.saved_[id];
            auto const &rate = star.rate_[id];
            u = {(1 - w) * base.energy + w * (u.energy + dt * rate.energy),
                (1 - w) * base.angular + w * (u.angular + dt * rate.angular),
                (1 - w) * base.twist + w * (u.twist + dt * rate.twist)};
            star.recover(id);
        }
    }
    return work;
}

// The same six stage specializations serve every exterior volume policy.
template double System::Boundary::advance<1, false>(
    ffe::gr::Mesh const &, std::span<ffe::Fields const>, double);
template double System::Boundary::advance<1, true>(
    ffe::gr::Mesh const &, std::span<ffe::Fields const>, double);
template double System::Boundary::advance<2, false>(
    ffe::gr::Mesh const &, std::span<ffe::Fields const>, double);
template double System::Boundary::advance<2, true>(
    ffe::gr::Mesh const &, std::span<ffe::Fields const>, double);
template double System::Boundary::advance<3, false>(
    ffe::gr::Mesh const &, std::span<ffe::Fields const>, double);
template double System::Boundary::advance<3, true>(
    ffe::gr::Mesh const &, std::span<ffe::Fields const>, double);

Diagnostics System::diagnostics() const {
    Diagnostics d{};
    d.initialFloor = floor_;
    d.field = exterior_.diagnostics();
    d.exterior.energy = d.field.killingEnergy;
    auto const &mesh = exterior_.mesh();
    auto const grid = mesh.grid();
    int const n = rings_;
    for (int i = 0; i < setup_.shells; ++i) {
        for (int j = 0; j < n; ++j) {
            auto const id = index(i, j);
            auto const &c = cells_[id];
            auto const &u = state_[id];
            d.change += {u.energy, u.angular};
            double const initialJ = c.arm * c.momentum;
            d.star += {c.volume * (c.alpha * (c.density + c.tau) - c.shift * initialJ) + u.energy,
                c.volume * initialJ + u.angular};
            double const low = i > 0 ? cells_[id - n].radial : (annulus_ ? c.radial : 0);
            double const bottom = j > 0 ? cells_[id - 1].polar : 0;
            d.maxFluxDefect = std::max(d.maxFluxDefect,
                std::abs(c.radial - low + c.polar - bottom));
            double const speed = trace_[id].omega;
            d.maxSpinChange = std::max(d.maxSpinChange, std::abs(speed - setup_.omega));
            double const b = c.arm * u.twist / c.volume;
            d.windingEnergy += 0.5 * c.volume * c.alpha * b * b;
            double const tau = c.tau + (u.energy + c.shift * u.angular) / (c.volume * c.alpha)
                - 0.5 * b * b;
            auto const p = primitive(c.density, tau,
                c.momentum + u.angular / (c.volume * c.arm), c.field);
            d.thermalExcess += c.volume * (p.pressure - c.entropy * p.rho * p.rho);
        }
    }
    for (int i = 0; i < grid.radial; ++i) {
        double const width = i == 0 || i == grid.radial - 1 ? 0.5 : 1.;
        double flux = 0;
        for (int j = 0; j < grid.polar; ++j) {
            auto const &g = mesh.point(i, j);
            for (int k = 0; k < grid.azimuth; ++k) {
                auto const f = exterior_.fields(i, j, k);
                d.exterior.angular += width * g.volume() * g.c * cross(f.e, f.b).z;
                if (i == 0) {
                    double const bn = g.density(f.b).x;
                    auto const e = g.covector(g.electric(f));
                    d.maxTangentialJump = std::max({d.maxTangentialJump,
                        std::abs(e.y + omega(j) * bn), std::abs(e.z)});
                    flux += bn;
                }
            }
            if (i == 0 && (j + 1) % setup_.polarRatio == 0) {
                auto const id = index(setup_.shells - 1, j / setup_.polarRatio);
                d.maxNormalJump = std::max(d.maxNormalJump,
                    std::abs(flux * mesh.solidAngleStep() - cells_[id].radial));
                flux = 0;
            }
        }
    }
    d.exterior.angular *= mesh.solidAngleStep();
    return d;
}

}    // namespace stellar
