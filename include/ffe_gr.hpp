// Time-dependent 3D force-free electrodynamics on a stationary circular metric.
#pragma once

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <utility>
#include <vector>

#include "ffe_metric.hpp"

namespace ffe::gr {

struct Dipole {
    double moment, inclination, phase = 0;    // radians, initial phase from +x towards +y
};

struct MichelWind {
    double flux;    // magnetic flux through a sphere divided by 4 pi
};

struct Flux {
    double power{}, torque{};    // positive outward, per unit coordinate time
};

inline Flux outward(Point const &g, Fields f) {
    // -sqrt(-g) T^s_t and sqrt(-g) T^s_phi per dtheta dphi, s = radial index.
    auto const e = g.covector(g.electric(f)), h = g.covector(g.magnetic(f));
    return {e.y * h.z - e.z * h.y, -g.density(f.e).x * e.z - g.density(f.b).x * h.z};
}

struct Budget {
    double injected{}, escaped{}, killingLoss{};
    Corrections local;
};

struct Diagnostics {
    double killingEnergy{}, maxDivB{}, maxEB{}, maxDrift2{};
    double minInvariant = std::numeric_limits<double>::infinity();
    std::size_t nulls{};
};

// Komissarov (2011), Eqs. 52-58. All vectors here are physical triad
// components. curlE and curlH include the lapse and shift INSIDE the curl.
// This is alpha*j - rho*beta. Do not add a second shift or K_ij term.
inline Vector transportCurrent(Point const &g, Fields f, double rho, Vector curlE, Vector curlH) {
    double const b2 = dot(f.b, f.b);
    if (b2 == 0) {
        return {};
    }
    double const parallel = dot(f.b, curlH) - dot(f.e, curlE);
    return (1 / b2) * (rho * cross(g.electric(f), f.b) + parallel * f.b);
}

class Magnetosphere {
    Mesh mesh_;
    Grid grid_;
    double omega_, time_{};
    std::size_t layer_;
    std::vector<Fields> data_, work_, plane_;

    std::size_t index(int i, int j, int k) const {
        return std::size_t(i) * layer_ + std::size_t(j) * grid_.azimuth + k;
    }

    struct Node {
        int i, j, k;
    };

    struct Stencil {
        Node l, h, m, p, w, e;
        double dr, dt, dp;

        Vector curl(
            Vector left, Vector right, Vector minus, Vector plus, Vector west, Vector east) const {
            return {dt * (plus.z - minus.z) - dp * (east.y - west.y),
                dp * (east.x - west.x) - dr * (right.z - left.z),
                dr * (right.y - left.y) - dt * (plus.x - minus.x)};
        }

        double div(
            Vector left, Vector right, Vector minus, Vector plus, Vector west, Vector east) const {
            return dr * (right.x - left.x) + dt * (plus.y - minus.y) + dp * (east.z - west.z);
        }
    };

    Stencil stencil(int i, int j, int k) const {
        int const last = grid_.radial - 1, top = grid_.polar - 1, n = grid_.azimuth;
        // Across a pole, covariant s,phi and densitized contravariant
        // theta need the half-turn in longitude with EVEN parity. These
        // are exactly the three components differentiated in theta.
        int const across = k < n / 2 ? k + n / 2 : k - n / 2;
        return {{std::max(i - 1, 0), j, k}, {std::min(i + 1, last), j, k},
            {i, j == 0 ? 0 : j - 1, j == 0 ? across : k},
            {i, j == top ? top : j + 1, j == top ? across : k}, {i, j, k == 0 ? n - 1 : k - 1},
            {i, j, k == n - 1 ? 0 : k + 1}, i == 0 || i == last ? 1. : 0.5, mesh_.polarScale(),
            mesh_.azimuthScale()};
    }

    struct Trace {
        Vector e, h, d;
    };

    Trace trace(Node n, std::vector<Fields> const &in) const {
        auto const &g = mesh_.point(n.i, n.j);
        auto const f = in[index(n.i, n.j, n.k)];
        return {g.covector(g.electric(f)), g.covector(g.magnetic(f)), g.density(f.e)};
    }

    Vector conductor(Point const &g, Vector b, double taper = 1) const {
        double const speed = taper * (omega_ * g.c + g.beta) / g.alpha;
        return {speed * b.y, -speed * b.x, 0};
    }

    Magnetosphere(Mesh mesh, double omega)
      : mesh_(std::move(mesh))
      , grid_(mesh_.grid())
      , omega_(omega)
      , layer_(std::size_t(grid_.polar) * grid_.azimuth) {
        if (!mesh_.timelikeEquator(omega)) {
            throw std::invalid_argument("Non-timelike FFE equator");
        }
        for (int j = 0; j < grid_.polar; ++j) {
            auto const &g = mesh_.point(0, j);
            if (!(std::abs(omega * g.c + g.beta) < g.alpha)) {
                throw std::invalid_argument("Non-timelike FFE conductor");
            }
        }
        data_.resize(layer_ * grid_.radial);
        work_.resize(data_.size());
        plane_.resize(layer_);
    }

    template <int Stage, bool Track>
    void stage(double dt, Budget &budget) {
        auto const &in = Stage == 1 ? data_ : work_;
        constexpr double fluxWeight = Stage == 3 ? 2. / 3 : 1. / 6;
        double const angle = mesh_.solidAngleStep();
        for (int i = 0; i < grid_.radial; ++i) {
            bool const outer = i == grid_.radial - 1;
            for (int j = 0; j < grid_.polar; ++j) {
                auto const &g = mesh_.point(i, j);
                double const weight =
                    g.volume() * angle * (outer ? 0.5 : 1.) * detail::lossWeight<Stage>;
                for (int k = 0; k < grid_.azimuth; ++k) {
                    auto const id = index(i, j, k);
                    auto const s = stencil(i, j, k);
                    Fields const f = in[id];
                    auto const l = trace(s.l, in), h = trace(s.h, in);
                    auto const m = trace(s.m, in), p = trace(s.p, in);
                    auto const w = trace(s.w, in), e = trace(s.e, in);
                    Vector const ce = g.physical(s.curl(l.e, h.e, m.e, p.e, w.e, e.e));
                    Vector de{};
                    if (i != 0) {
                        Vector const ch = g.physical(s.curl(l.h, h.h, m.h, p.h, w.h, e.h));
                        double const rho = s.div(l.d, h.d, m.d, p.d, w.d, e.d) / g.volume();
                        de = ch - transportCurrent(g, f, rho, ce, ch);
                        if (outer) {
                            // Incoming transverse vacuum characteristics. The outer
                            // boundary is spherical and the shift purely tangential.
                            double const speed = 2 * g.alpha / g.a;
                            de.y -= speed * (f.e.y - f.b.z);
                            de.z -= speed * (f.e.z + f.b.y);
                        }
                    }
                    if constexpr (Track) {
                        if (i == 0 || outer) {
                            auto &sum = outer ? budget.escaped : budget.injected;
                            sum += dt * fluxWeight * angle * outward(g, f).power;
                        }
                    }
                    Fields out = detail::advance<Stage>(data_[id], f, de, -1 * ce, dt);
                    if (i == 0) {
                        // The normal flux ADVECTS through Faraday's law. Never
                        // overwrite B after the curl, even on the moving pattern.
                        out.e = conductor(g, out.b);
                    } else {
                        Vector const before = out.e;
                        constrain<Track>(out.e, out.b, budget.local, weight);
                        if constexpr (Track) {
                            Vector const delta = before - out.e;
                            budget.killingLoss += weight *
                                (0.5 * g.alpha * dot(delta, before + out.e) -
                                    g.beta * cross(delta, out.b).z);
                        }
                    }
                    if constexpr (Stage == 2) {
                        // The radial neighbor is the last reader of the prior plane.
                        auto const slot = id - std::size_t(i) * layer_;
                        if (i > 0) {
                            work_[id - layer_] = plane_[slot];
                        }
                        plane_[slot] = out;
                    } else {
                        (Stage == 1 ? work_ : data_)[id] = out;
                    }
                }
            }
        }
        if constexpr (Stage == 2) {
            std::copy(plane_.begin(), plane_.end(), work_.end() - layer_);
        }
    }

public:
    Magnetosphere(Mesh mesh, double omega, Dipole dipole)
      : Magnetosphere(std::move(mesh), omega) {
        if (!(std::isfinite(dipole.moment) && dipole.moment != 0 && dipole.inclination >= 0 &&
                dipole.inclination <= std::numbers::pi && std::isfinite(dipole.phase))) {
            throw std::invalid_argument("Invalid dipole moment, inclination or phase");
        }
        // Pull back A = mu (m x r).dx/r^3. Store the covector in the
        // existing RK workspace only until its discrete curl has been taken.
        double const sx = std::sin(dipole.inclination), sz = std::cos(dipole.inclination);
        for (int j = 0; j < grid_.polar; ++j) {
            double const sine = std::sin(mesh_.theta(j)), cosine = std::cos(mesh_.theta(j));
            for (int k = 0; k < grid_.azimuth; ++k) {
                double const phase = mesh_.phi(k) - dipole.phase;
                Vector const basis{
                    0, -sx * std::sin(phase), sine * (sz * sine - sx * cosine * std::cos(phase))};
                for (int i = 0; i < grid_.radial; ++i) {
                    work_[index(i, j, k)].e = (dipole.moment / mesh_.point(i, j).r) * basis;
                }
            }
        }
        auto potential = [&](Node n) { return work_[index(n.i, n.j, n.k)].e; };
        for (int i = 0; i < grid_.radial; ++i) {
            for (int j = 0; j < grid_.polar; ++j) {
                auto const &g = mesh_.point(i, j);
                double const ratio = mesh_.point(0, j).r / g.r;
                double const taper = ratio * ratio;
                if (!(taper * std::abs(omega * g.c + g.beta) < g.alpha)) {
                    throw std::invalid_argument("Non-timelike initial dipole drift");
                }
                for (int k = 0; k < grid_.azimuth; ++k) {
                    auto const s = stencil(i, j, k);
                    Vector const b = g.physical(s.curl(potential(s.l), potential(s.h),
                        potential(s.m), potential(s.p), potential(s.w), potential(s.e)));
                    data_[index(i, j, k)] = {conductor(g, b, taper), b};
                }
            }
        }
    }

    // Analytic stationary wind for spherical backgrounds with constant
    // azimuthal shift. All fields subsequently use the full 3D evolution.
    Magnetosphere(Mesh mesh, double omega, MichelWind wind)
      : Magnetosphere(std::move(mesh), omega) {
        if (!std::isfinite(wind.flux) || wind.flux == 0) {
            throw std::invalid_argument("Invalid Michel flux");
        }
        for (int i = 0; i < grid_.radial; ++i) {
            for (int j = 0; j < grid_.polar; ++j) {
                auto const &g = mesh_.point(i, j);
                auto const &ref = mesh_.point(i, 0);
                auto const &first = mesh_.point(0, 0);
                auto equal = [](double a, double b) {
                    return std::abs(a - b) <= 1.e-12 * std::max({1., std::abs(a), std::abs(b)});
                };
                if (!equal(g.tilt, 0) || !equal(g.r, ref.r) || !equal(g.b, ref.b) ||
                    !equal(g.alpha, ref.alpha) || !equal(g.c, g.b * std::sin(mesh_.theta(j))) ||
                    !equal(g.beta / g.c, first.beta / first.c)) {
                    throw std::invalid_argument(
                        "Michel wind requires a spherical mesh and uniform shift rate");
                }
                double const br = wind.flux / (g.b * g.b);
                double const toroidal = -(omega * g.c + g.beta) * br / g.alpha;
                Fields const f{{0, toroidal, 0}, {br, 0, toroidal}};
                std::fill_n(data_.begin() + index(i, j, 0), grid_.azimuth, f);
            }
        }
    }

    Mesh const &mesh() const {
        return mesh_;
    }

    Fields const &fields(int i, int j, int k) const {
        assert(
            i >= 0 && i < grid_.radial && j >= 0 && j < grid_.polar && k >= 0 && k < grid_.azimuth);
        return data_[index(i, j, k)];
    }

    double time() const {
        return time_;
    }

    template <bool Track = false>
    Budget step(double dt) {
        if (!(dt > 0 && dt <= mesh_.maxStep() && time_ + dt > time_)) {
            throw std::invalid_argument("Invalid 3D FFE time step");
        }
        Budget budget;
        stage<1, Track>(dt, budget);
        stage<2, Track>(dt, budget);
        stage<3, Track>(dt, budget);
        time_ += dt;
        return budget;
    }

    Flux flux(int i) const {
        Flux sum;
        for (int j = 0; j < grid_.polar; ++j) {
            auto const &g = mesh_.point(i, j);
            for (int k = 0; k < grid_.azimuth; ++k) {
                auto const x = outward(g, fields(i, j, k));
                sum.power += x.power;
                sum.torque += x.torque;
            }
        }
        double const angle = mesh_.solidAngleStep();
        return {sum.power * angle, sum.torque * angle};
    }

    Diagnostics diagnostics() const {
        Diagnostics result;
        auto magnetic = [&](Node n) {
            return mesh_.point(n.i, n.j).density(fields(n.i, n.j, n.k).b);
        };
        for (int i = 0; i < grid_.radial; ++i) {
            double const width = i == 0 || i == grid_.radial - 1 ? 0.5 : 1.;
            for (int j = 0; j < grid_.polar; ++j) {
                auto const &g = mesh_.point(i, j);
                for (int k = 0; k < grid_.azimuth; ++k) {
                    Fields const f = fields(i, j, k);
                    double const b2 = dot(f.b, f.b), e2 = dot(f.e, f.e);
                    result.killingEnergy += width * g.volume() * g.killingEnergy(f);
                    result.minInvariant = std::min(result.minInvariant, b2 - e2);
                    if (b2 > 0) {
                        result.maxEB = std::max(result.maxEB, std::abs(dot(f.e, f.b)) / b2);
                        result.maxDrift2 = std::max(result.maxDrift2, e2 / b2);
                    } else {
                        ++result.nulls;
                    }
                    auto const s = stencil(i, j, k);
                    double const div = s.div(magnetic(s.l), magnetic(s.h), magnetic(s.m),
                                           magnetic(s.p), magnetic(s.w), magnetic(s.e)) /
                        g.volume();
                    result.maxDivB = std::max(result.maxDivB, std::abs(div));
                }
            }
        }
        result.killingEnergy *= mesh_.solidAngleStep();
        return result;
    }
};

}    // namespace ffe::gr
