#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <stdexcept>
#include <vector>

#include "bsk24.hpp"
#include "tov.hpp"

namespace stars {

struct Seed {
    double energy{};
    std::array<double, 3> S{};
    std::array<double, 6> A{}; // xx, xy, xz, yy, yz, zz
};

class Star {
    static constexpr std::size_t intervals = 4096;
    static constexpr double fourPi = 4.0 * std::numbers::pi;

    struct Node {
        double e{}; // psi_0^8 e
        double h{}; // psi_0^8 (e + p)
        double q{}; // 4 pi integral h r^2 dr
        double k{}; // 4 pi integral h r^4 dr
    };

    std::vector<Node> nodes_;
    double step_{};
    double invStep_{};
    double invNorm_{};

    // Integrate a linear interpolant with endpoint values l and u.
    static double moment2(double a, double b, double l, double u) {
        return (fourPi / 12.0) * (b - a) *
               ((3.0 * l + u) * a * a + 2.0 * (l + u) * a * b +
                   (l + 3.0 * u) * b * b);
    }

    static double moment4(double a, double b, double l, double u) {
        double const aa = a * a;
        double const ab = a * b;
        double const bb = b * b;
        return (fourPi / 30.0) * (b - a) *
               ((5.0 * l + u) * aa * aa + (4.0 * l + 2.0 * u) * aa * ab +
                   3.0 * (l + u) * aa * bb + (2.0 * l + 4.0 * u) * ab * bb +
                   (l + 5.0 * u) * bb * bb);
    }

public:
    double baryons{};
    double mass{};
    double radius{};

    explicit Star(double rhoC) : nodes_(intervals + 1) {
        tov::Profile star(valencia::Eos{1.75, true}, rhoC);
        radius = star.radius();
        if (!(radius > 0.0) || !std::isfinite(radius)) {
            throw std::runtime_error("Invalid isotropic TOV radius");
        }
        mass = star.mass();
        step_ = radius / static_cast<double>(intervals);
        invStep_ = 1.0 / step_;
        double previousBaryonDensity = 0.0;
        double previousRadius = 0.0;

        for (std::size_t i = 0; i <= intervals; ++i) {
            double const r = i == intervals ? radius : i * step_;
            Node & node = nodes_[i];
            double baryonDensity = 0.0;
            if (i < intervals) {
                auto const v = star.sample({r, 0.0, 0.0});
                if (v.rho > 0.0) {
                    auto const c = valencia::cold(v.rho);
                    double const psi2 = std::exp(-v.geometry[fo_ccz4::logPhi]);
                    double const psi4 = psi2 * psi2;
                    double const psi8 = psi4 * psi4;
                    node.e = psi8 * v.rho * (1.0 + c.epsilon);
                    node.h = std::fma(psi8, v.pressure, node.e);
                    baryonDensity = psi4 * psi2 * v.rho;
                }
            }
            // Terminate the compact source at the stellar surface.
            if (i != 0) {
                Node const & prev = nodes_[i - 1];
                node.q = prev.q + moment2(previousRadius, r, prev.h, node.h);
                node.k = prev.k + moment4(previousRadius, r, prev.h, node.h);
                baryons += moment2(previousRadius, r, previousBaryonDensity,
                    baryonDensity);
            }
            previousRadius = r;
            previousBaryonDensity = baryonDensity;
        }
        double const norm = nodes_.back().q;
        if (!(norm > 0.0) || !std::isfinite(norm) ||
            !(mass > 0.0) || !std::isfinite(mass) ||
            !(baryons > 0.0) || !std::isfinite(baryons)) {
            throw std::runtime_error("Invalid TOV source normalization");
        }
        invNorm_ = 1.0 / norm;
    }

    [[nodiscard]] Seed operator()(double x, double y, double z,
        double Px, double Py) const {
        Seed seed{};
        double const r2 = std::fma(x, x, std::fma(y, y, z * z));
        double const r = std::sqrt(r2);
        double a{};
        double c{};

        if (r < radius) {
            double const u = r * invStep_;
            std::size_t const i =
                std::min(static_cast<std::size_t>(u), intervals - 1);
            double const f = std::min(u - static_cast<double>(i), 1.0);
            Node const & left = nodes_[i];
            Node const & right = nodes_[i + 1];
            double const h = std::lerp(left.h, right.h, f);
            double const e = std::lerp(left.e, right.e, f);
            double const sigma = h * invNorm_;
            double const p2 = std::fma(Px, Px, Py * Py);
            double const t = p2 * invNorm_ * invNorm_;
            double const w2MinusOne =
                2.0 * t / (1.0 + std::sqrt(std::fma(4.0, t, 1.0)));
            seed.energy = std::fma(h, w2MinusOne, e);
            seed.S = {Px * sigma, Py * sigma, 0.0};
            if (r2 == 0.0 || p2 == 0.0) {
                return seed;
            }

            // a = 3 Q / (2 r^3), c = 3 C / r^5.
            // The first cell admits finite ratios directly on [0,1].
            if (i == 0) {
                a = 1.5 * invNorm_ * moment2(0.0, 1.0, left.h, h);
                c = 0.5 * invNorm_ * moment4(0.0, 1.0, left.h, h);
            } else {
                double const lo = static_cast<double>(i) * step_;
                double const q = left.q + moment2(lo, r, left.h, h);
                double const k = left.k + moment4(lo, r, left.h, h);
                double const scale = invNorm_ / (r2 * r);
                a = 1.5 * scale * q;
                c = 0.5 * scale * k / r2;
            }
        } else {
            if (Px == 0.0 && Py == 0.0) {
                return seed;
            }
            double const invR3 = 1.0 / (r2 * r);
            a = 1.5 * invR3;
            c = 0.5 * nodes_.back().k * invNorm_ * invR3 / r2;
        }

        // Eq. (51) expressed with the displacement rather than the unit normal.
        double const dot = std::fma(Px, x, Py * y);
        double const sum = a + c;
        double const diag = (c - a) * dot;
        double const radial = std::fma(-5.0, c, a) * (dot / r2);
        double const sx = sum * Px;
        double const sy = sum * Py;
        double const rx = radial * x;
        double const ry = radial * y;
        seed.A[0] = std::fma(2.0 * sx + rx, x, diag);
        seed.A[1] = std::fma(sx + rx, y, sy * x);
        seed.A[2] = (sx + rx) * z;
        seed.A[3] = std::fma(2.0 * sy + ry, y, diag);
        seed.A[4] = (sy + ry) * z;
        seed.A[5] = -(seed.A[0] + seed.A[3]);
        return seed;
    }
};

} // namespace stars
