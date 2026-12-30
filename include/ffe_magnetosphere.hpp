// Axisymmetric exterior of a rigid spherical conductor in flat spacetime.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <vector>

#include "ffe.hpp"

namespace ffe {

enum class Topology { monopole, dipole };

struct Star {
    Topology topology = Topology::dipole;
    double radius = 1, polarField = 1, omega = 0.25, rampTime = 1;

    // Quintic spin-up from rest. The domain begins with the static vacuum field.
    double rotation(double t) const {
        double const x = std::clamp(t / rampTime, 0., 1.);
        return omega * x * x * x * (10 + x * (6 * x - 15));
    }
};

struct Budget {
    Corrections losses;
    double injected{}, escaped{};    // integrated signed Poynting fluxes
};

struct Diagnostics {
    double energy{}, maxDivB{}, maxEB{}, maxDrift2{};
    double minInvariant = std::numeric_limits<double>::infinity();
    std::size_t nulls{};
};

struct Flux {
    double power{}, torque{};    // outward electromagnetic energy and axial angular momentum rates
};

class Magnetosphere {
    static constexpr double twoPi = 2 * std::numbers::pi;

    struct Angle {
        double sin, cos;
    };

    // The curl-free analytic field is never differenced. Store only E and
    // delta B. In this basis (x,y,z) means (r,theta,phi) in a local triad.
    Star star_;
    int nr_, nt_;
    double dr_, da_, time_{};
    std::vector<Angle> angle_;
    std::vector<Fields> data_, work_, row_;

    std::size_t index(int i, int j) const {
        return static_cast<std::size_t>(i) * nt_ + j;
    }

    Vector vacuum(double ratio, int j) const {
        double const radial = star_.polarField * ratio * ratio;
        if (star_.topology == Topology::monopole) {
            return {radial, 0, 0};
        }
        double const scale = radial * ratio;
        return {scale * angle_[j].cos, 0.5 * scale * angle_[j].sin, 0};
    }

    double width(int i) const {
        return i == 0 || i == nr_ - 1 ? 0.5 * dr_ : dr_;
    }

    // Centered differences with the two-point, first-order SBP boundary
    // rows. Polar centers avoid the coordinate singularity. Both F_r and
    // sin(theta) F_{theta,phi} are even under reflection across the pole.
    struct Stencil {
        double ir, radial, angular, lo, hi, sinLo, sinHi, invSin;

        Vector curl(Vector l, Vector h, Vector m, Vector p) const {
            return {angular * invSin * (sinHi * p.z - sinLo * m.z), -radial * (hi * h.z - lo * l.z),
                radial * (hi * h.y - lo * l.y) - angular * (p.x - m.x)};
        }

        double div(Vector l, Vector h, Vector m, Vector p) const {
            return ir * radial * (hi * hi * h.x - lo * lo * l.x) +
                angular * invSin * (sinHi * p.y - sinLo * m.y);
        }
    };

    struct Ring {
        double r, ir, lo, hi, radial, angular;
        int inner, outer;
    };

    Ring ring(int i) const {
        int const l = std::max(i - 1, 0), h = std::min(i + 1, nr_ - 1);
        double const r = radius(i), ir = 1 / r;
        return {r, ir, radius(l), radius(h), ir / (2 * width(i)), ir / (2 * da_), l, h};
    }

    Stencil stencil(Ring const &s, int j, int m, int p) const {
        return {
            s.ir, s.radial, s.angular, s.lo, s.hi, angle_[m].sin, angle_[p].sin, 1 / angle_[j].sin};
    }

    template <int Stage, bool Track>
    void stage(double dt, double omega, Budget &budget) {
        auto const &in = Stage == 1 ? data_ : work_;
        constexpr double fluxWeight = Stage == 3 ? 2. / 3 : 1. / 6;
        for (int i = 0; i < nr_; ++i) {
            auto const s = ring(i);
            double const area = twoPi * da_ * s.r * s.r;
            double const weight = area * width(i) * detail::lossWeight<Stage>;
            for (int j = 0; j < nt_; ++j) {
                auto const k = index(i, j);
                int const m = std::max(j - 1, 0), p = std::min(j + 1, nt_ - 1);
                auto const &l = in[index(s.inner, j)], &h = in[index(s.outer, j)];
                auto const &a = in[index(i, m)], &b = in[index(i, p)];
                auto const d = stencil(s, j, m, p);
                Fields const u = in[k];
                Vector const seed = vacuum(star_.radius * s.ir, j);
                Vector const field = u.b + seed;
                Vector const curlE = d.curl(l.e, h.e, a.e, b.e);
                double const sine = angle_[j].sin;
                Vector de{};
                if (i != 0) {
                    Vector const curlB = d.curl(l.b, h.b, a.b, b.b);
                    double const q = d.div(l.e, h.e, a.e, b.e);
                    de = curlB - current({u.e, field}, q, curlE, curlB);
                    if (i == nr_ - 1) {
                        // Weak incoming-wave penalty on E only. Leave Faraday's
                        // update a pure curl, including at both radial endpoints.
                        de.y -= (2 / dr_) * (u.e.y - u.b.z);
                        de.z -= (2 / dr_) * (u.e.z + u.b.y);
                    }
                }
                if constexpr (Track) {
                    if (i == 0 || i == nr_ - 1) {
                        auto &flux = i == 0 ? budget.injected : budget.escaped;
                        flux += dt * fluxWeight * area * sine * cross(u.e, field).x;
                    }
                }
                Fields out = detail::advance<Stage>(data_[k], u, de, -1 * curlE, dt);
                Vector const total = out.b + seed;
                if (i == 0) {
                    // E_phi=0 fixes B_r through Faraday's law. Keep the
                    // evolved tangential B and impose E = -v x B on the star.
                    double const speed = omega * s.r * sine;
                    out.e = {speed * total.y, -speed * total.x, 0};
                } else {
                    constrain<Track>(out.e, total, budget.losses, weight * sine);
                }
                if constexpr (Stage == 2) {
                    // The last reader of the previous radial row is this
                    // stencil. Delay overwriting it by exactly one ring.
                    if (i > 0) {
                        work_[k - nt_] = row_[j];
                    }
                    row_[j] = out;
                } else {
                    (Stage == 1 ? work_ : data_)[k] = out;
                }
            }
        }
        if constexpr (Stage == 2) {
            std::copy(row_.begin(), row_.end(), work_.end() - nt_);
        }
    }

public:
    Magnetosphere(Star star, double outerRadius, int radialNodes, int polarCells)
      : star_(star)
      , nr_(radialNodes)
      , nt_(polarCells) {
        if (nr_ < 3 || nt_ < 4 ||
            !(star.radius > 0 && outerRadius > star.radius && std::isfinite(outerRadius) &&
                std::abs(star.omega * star.radius) < 1 && star.rampTime > 0 &&
                std::isfinite(star.rampTime) && std::isfinite(star.polarField) &&
                star.polarField != 0)) {
            throw std::invalid_argument("Invalid FFE grid, field, spin or light cylinder");
        }
        dr_ = (outerRadius - star.radius) / (nr_ - 1);
        da_ = std::numbers::pi / nt_;
        if (!(maxStep() > 0) || index(nr_, 0) > data_.max_size()) {
            throw std::invalid_argument("Unrepresentable FFE grid");
        }
        angle_.reserve(nt_);
        for (int j = 0; j < nt_; ++j) {
            angle_.push_back({std::sin(theta(j)), std::cos(theta(j))});
        }
        data_.resize(index(nr_, 0));
        work_.resize(data_.size());
        row_.resize(nt_);
    }

    double time() const {
        return time_;
    }

    double radius(int i) const {
        return star_.radius + dr_ * i;
    }

    double theta(int j) const {
        return (j + 0.5) * da_;
    }

    double maxStep() const {
        return 0.4 / (1 / dr_ + 1 / (star_.radius * da_));
    }

    Fields fields(int i, int j) const {
        assert(i >= 0 && i < nr_ && j >= 0 && j < nt_);
        auto f = data_[index(i, j)];
        f.b = f.b + vacuum(star_.radius / radius(i), j);
        return f;
    }

    // Return this step's quadrature only when requested. No monitoring
    // reductions or additional passes in an uninstrumented evolution.
    template <bool Track = false>
    Budget step(double dt) {
        if (!(dt > 0 && dt <= maxStep() && time_ + dt > time_)) {
            throw std::invalid_argument("Invalid FFE time step");
        }
        Budget budget;
        stage<1, Track>(dt, star_.rotation(time_ + dt), budget);
        stage<2, Track>(dt, star_.rotation(time_ + 0.5 * dt), budget);
        stage<3, Track>(dt, star_.rotation(time_ + dt), budget);
        time_ += dt;
        return budget;
    }

    Flux flux(int i) const {
        assert(i >= 0 && i < nr_);
        double const r = radius(i);
        Flux result;
        for (int j = 0; j < nt_; ++j) {
            auto const f = fields(i, j);
            double const sine = angle_[j].sin;
            double const area = twoPi * da_ * r * r * sine;
            result.power += area * cross(f.e, f.b).x;
            result.torque -= area * r * sine * (f.b.x * f.b.z + f.e.x * f.e.z);
        }
        return result;
    }

    Diagnostics diagnostics() const {
        Diagnostics result;
        for (int i = 0; i < nr_; ++i) {
            auto const s = ring(i);
            double const volume = twoPi * da_ * s.r * s.r * width(i);
            for (int j = 0; j < nt_; ++j) {
                auto const f = fields(i, j);
                double const b2 = dot(f.b, f.b), e2 = dot(f.e, f.e);
                result.energy += volume * angle_[j].sin * energy(f);
                result.minInvariant = std::min(result.minInvariant, b2 - e2);
                if (b2 > 0) {
                    result.maxDrift2 = std::max(result.maxDrift2, e2 / b2);
                    result.maxEB = std::max(result.maxEB, std::abs(dot(f.e, f.b)) / b2);
                } else {
                    ++result.nulls;
                }
                // div B_vacuum is analytically zero. Use the same discrete
                // derivatives as in Faraday's law on the evolved perturbation.
                int const m = std::max(j - 1, 0), p = std::min(j + 1, nt_ - 1);
                double const div = stencil(s, j, m, p)
                                       .div(data_[index(s.inner, j)].b, data_[index(s.outer, j)].b,
                                           data_[index(i, m)].b, data_[index(i, p)].b);
                result.maxDivB = std::max(result.maxDivB, std::abs(div));
            }
        }
        return result;
    }
};

}    // namespace ffe
