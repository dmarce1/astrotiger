// Stationary axisymmetric Einstein-Euler system, Gourgoulhon (2010),
// arXiv:1003.5015, Eqs. (3.14)-(3.17), (3.32)-(3.39), (3.108).
#include <algorithm>
#include <array>
#include <cmath>
#include <memory>
#include <numbers>
#include <stdexcept>
#include <vector>

#include "rotating_star.hpp"
#include "tov_matter.hpp"

namespace tov {
namespace {

constexpr double pi = std::numbers::pi;
using Vector = std::array<double, 3>;

// Factoring the cylindrical radius out of the vector equations leaves
// axisymmetric flat Laplacians in dimension d.
enum Potential { nu, drag, b, shape, count };
constexpr int dimension[count] = {3, 5, 4, 2};
using Fields = std::array<double, count>; // ln N, omega, NB-1, angular part of ln(NA)
struct Point {
    Fields value{}, radial{}, polar{}; // derivatives wrt r and theta
};

constexpr int maxModes = 24;
struct Basis {
    Fields value, polar;
};

// Normalized zonal harmonics for d=2,3,4,5 are Chebyshev T, Legendre,
// Chebyshev U and Gegenbauer(3/2). Differentiate the recurrence directly
// so the symmetry axis never requires division by sin(theta).
void harmonics(double mu, double sine, int modes, Basis *out) {
    for (int f = 0; f < count; ++f) {
        double prev = 1, curr = mu, dp = 0, dc = -sine;
        out[0].value[f] = f == shape ? 0 : 1;
        out[0].polar[f] = 0;
        for (int l = 2; l <= 2 * (modes - 1); ++l) {
            double const t = double(l - 1) / (l + dimension[f] - 3);
            double const next = (1 + t) * mu * curr - t * prev;
            double const dn = (1 + t) * (mu * dc - sine * curr) - t * dp;
            if (l % 2 == 0) {
                out[l / 2].value[f] = next;
                out[l / 2].polar[f] = dn;
            }
            prev = curr;
            curr = next;
            dp = dc;
            dc = dn;
        }
    }
}

struct Ray {
    double sine, weight;
    std::vector<Basis> basis;
    std::vector<Fields> projection;
};

std::vector<Ray> quadrature(int modes) {
    int const n = 2 * modes;
    std::vector<Ray> rays(n);
    std::vector<Fields> norm(modes);
    for (int j = 0; j < n; ++j) {
        auto &ray = rays[j];
        double const theta = (j + 0.5) * pi / (2 * n);
        double const s = std::sin(theta);
        ray.sine = s;
        // Fejer's first rule on [0,1] in mu, using equatorial reflection.
        // Even dimensions use the midpoint rule in theta.
        double w = 1;
        for (int k = 1; k < n; ++k) {
            w -= 2 * std::cos(2 * k * theta) / (4 * k * k - 1);
        }
        ray.weight = w / n;
        Fields const weights{w, w * s * s, s * s, 1};
        ray.basis.resize(modes);
        ray.projection.resize(modes);
        harmonics(std::cos(theta), s, modes, ray.basis.data());
        for (int k = 0; k < modes; ++k) {
            for (int f = 0; f < count; ++f) {
                double const y = ray.basis[k].value[f];
                ray.projection[k][f] = weights[f] * y;
                norm[k][f] += weights[f] * y * y;
            }
            // Fix the monopole of ln(NA) by elementary flatness A=B on
            // the axis. Project in cos(l theta), evaluate ln(NA)-ln(NB_axis) in
            // cos(l theta)-1, so the axis is regular at every radius.
            if (k != 0) {
                ray.basis[k].value[shape] -= 1;
            }
        }
    }
    for (auto &ray : rays) {
        for (int k = 0; k < modes; ++k) {
            for (int f = 0; f < count; ++f) {
                if (k || f != shape) {
                    ray.projection[k][f] /= norm[k][f];
                }
            }
        }
    }
    return rays;
}

struct Metric {
    double lapse, azimuth, meridian; // N, B, A

    explicit Metric(Fields const &v)
      : lapse(std::exp(v[nu])), azimuth((1 + v[b]) / lapse),
        meridian(azimuth * std::exp(v[shape])) {}
};

double logEnthalpy(double gravity, double speed2) {
    if (!(speed2 < 1)) {
        throw std::domain_error("Rotating star reached the light cylinder before its surface");
    }
    return gravity - 0.5 * std::log1p(-speed2);
}

struct Integrals {
    double mass{}, momentum{};
};

Fields sources(Point const &u, double r, Ray const &ray, double omega,
    double central, bool hybrid, bool &outside, Integrals &sum) {
    auto const &v = u.value;
    Metric const g(v);
    double const a2 = g.meridian * g.meridian;
    double const lever = g.azimuth * ray.sine * r;
    double const scale = lever / g.lapse;
    double const diff = omega - v[drag];
    double const speed = scale * diff;
    double const speed2 = speed * speed;
    double p = 0, kinetic = 0, w = 0;
    if (!outside) {
        double const h = logEnthalpy(central - v[nu], speed2);
        outside = h <= 0;
        if (!outside) {
            auto const gas = detail::matter(h, hybrid);
            p = gas.pressure;
            w = (gas.energy + p) / (1 - speed2);
            kinetic = w * speed2;
            // Komar mass and angular momentum, Eqs. (4.16)-(4.18),
            // (4.39)-(4.41). The caller applies the radial quadrature.
            double const j = lever * w * speed;
            double const vol = ray.weight * a2 * g.azimuth;
            sum.mass += vol * (g.lapse * (w + kinetic + 2 * p) + 2 * v[drag] * j);
            sum.momentum += vol * j;
        }
    }
    auto dot = [&](int i, int j) {
        return u.radial[i] * u.radial[j] + u.polar[i] * u.polar[j] / (r * r);
    };
    double const q = scale * scale * dot(drag, drag);
    double const inv = 1 / (1 + v[b]);
    return {4 * pi * a2 * (w + kinetic + 2 * p) + 0.5 * q - inv * dot(nu, b),
        -16 * pi * a2 * w * diff + 4 * dot(drag, nu) - 3 * inv * dot(drag, b),
        16 * pi * a2 * (1 + v[b]) * p,
        8 * pi * a2 * (p + kinetic) + 0.75 * q - dot(nu, nu)};
}

} // namespace

struct RotatingStar::Table {
    valencia::Eos eos;
    double omega, scale, hc;
    int n, modes;
    std::vector<Fields> fields;
    Equilibrium result{};

    double radius(int i) const {
        return scale * i / (n - i);
    }

    // Slopes in units of one grid interval in x=r/(scale+r). Reuse
    // these as the nodal derivatives of the Hermite interpolant.
    double slope(int i, int k, int f) const {
        auto at = [&](int j) { return fields[j * modes + k][f]; };
        if (i == 0) {
            return 0;
        }
        if (i == n) {
            return f == nu && k == 0 ? 0.5 * at(n - 2) - 2 * at(n - 1) : 0;
        }
        if (i == n - 1 && f == drag) {
            return -3 * at(i); // join the cubic tail with a continuous derivative
        }
        if (i == 1 || i == n - 1) {
            return 0.5 * (at(i + 1) - at(i - 1));
        }
        return (8 * (at(i + 1) - at(i - 1)) - (at(i + 2) - at(i - 2))) / 12;
    }

    // Only store the harmonic coefficients and one shell of derivatives.
    Integrals assemble(std::vector<Ray> const &rays, std::vector<Fields> &rhs,
        detail::Center const &core) const {
        Integrals sum;
        std::array<bool, 2 * maxModes> outside{};
        Metric const g(fields[0]);
        double const c = 4 * pi * g.meridian * g.meridian;
        auto const &gas = core.core;
        rhs[0] = {c * (gas.energy + 3 * gas.pressure),
            -4 * c * (gas.energy + gas.pressure) * (omega - fields[0][drag]),
            4 * c * (1 + fields[0][b]) * gas.pressure, 0};
        double const central = hc + fields[0][nu];
        for (int i = 1; i < n; ++i) {
            double const r = radius(i);
            double const dx = double((n - i) * (n - i)) / (scale * n);
            auto const *v = &fields[i * modes];
            auto *s = &rhs[i * modes];
            std::array<Fields, maxModes> d;
            for (int k = 0; k < modes; ++k) {
                s[k] = {};
                for (int f = 0; f < count; ++f) {
                    d[k][f] = dx * slope(i, k, f);
                }
            }
            double axisB = 0;
            for (int k = 0; k < modes; ++k) {
                axisB += v[k][b]; // all normalized harmonics are 1 on the axis
            }
            Integrals shell;
            for (std::size_t j = 0; j < rays.size(); ++j) {
                auto const &ray = rays[j];
                Point u;
                for (int k = 0; k < modes; ++k) {
                    auto const &y = ray.basis[k];
                    for (int f = 0; f < count; ++f) {
                        u.value[f] += v[k][f] * y.value[f];
                        u.radial[f] += d[k][f] * y.value[f];
                        u.polar[f] += v[k][f] * y.polar[f];
                    }
                }
                // Convert ln(NA)-ln(NB_axis) to ln(A/B) at this angle.
                u.value[shape] += std::log1p((axisB - u.value[b]) / (1 + u.value[b]));
                auto const source = sources(u, r, ray, omega, central, eos.hybrid, outside[j], shell);
                for (int k = 0; k < modes; ++k) {
                    for (int f = 0; f < count; ++f) {
                        s[k][f] += ray.projection[k][f] * source[f];
                    }
                }
            }
            double const dr = 4 * pi * r * r / dx;
            sum.mass += dr * shell.mass;
            sum.momentum += dr * shell.momentum;
        }
        return sum;
    }

    // Solve r^2 Delta_d u = r^2 S per harmonic by tridiagonal elimination.
    // The endpoints are the regular origin and spatial infinity. Only the
    // monopole survives at r=0, where u(r)-u(0) = r^2 S(0)/(2d) + O(r^4).
    double update(std::vector<Fields> &rhs, std::vector<double> &upper, double relax) {
        double residual = 0;
        for (int k = 0; k < modes; ++k) {
            int const l = 2 * k;
            for (int f = 0; f < count; ++f) {
                if (k == 0 && f == shape) {
                    continue;
                }
                int const d = dimension[f];
                auto at = [&](int i) -> double & { return rhs[i * modes + k][f]; };
                // Solve for omega/(1-x)^2 so the decaying monopole has
                // a simple zero at infinity. Direct differencing of omega
                // reverses the sign of the last lower coefficient in d=5.
                auto factor = [&](int i) {
                    double const z = 1 - double(i) / n;
                    return f == drag ? z * z : 1.;
                };
                upper[0] = k == 0 ? -factor(1) : 0;
                at(0) = k == 0 ? -radius(1) * radius(1) * at(0) / (2 * d) : 0;
                for (int i = 1; i < n; ++i) {
                    double const x = double(i) / n;
                    double const a = i * (1 - x);
                    double const h = a * (0.5 * (d - 1) - (f == drag ? 3 : 1) * x);
                    double const lower = a * a - h;
                    double const diag = -2 * a * a - l * (l + d - 2)
                        + (f == drag ? x * (6 * x - 8) : 0);
                    double const inv = 1 / (diag - lower * upper[i - 1]);
                    upper[i] = inv * (a * a + h);
                    double const r = radius(i);
                    at(i) = inv * (r * r * at(i) / factor(i) - lower * at(i - 1));
                }
                for (int i = n - 1; i >= 0; --i) {
                    at(i) -= upper[i] * at(i + 1);
                    auto &v = fields[i * modes + k][f];
                    double const delta = factor(i) * at(i) - v;
                    residual = std::max(residual, std::abs(delta) * (f == drag ? scale : 1));
                    v += relax * delta;
                }
            }
        }
        return residual;
    }

    Point interpolate(double r, double mu, double sine) const;
    double surface(double mu, double sine) const;
    Table(double spin, Profile const &seed, int radial, int angular);
};

Point RotatingStar::Table::interpolate(double r, double mu, double sine) const {
    std::array<Basis, maxModes> basis;
    harmonics(mu, sine, modes, basis.data());
    double const x = n * (r / (scale + r));
    int const i = std::min(int(x), n - 1);
    double const t = x - i, u = 1 - t;
    double const dx = (n * scale / (scale + r)) / (scale + r);
    Point out;
    double axisB = 0, axisSlope = 0;
    for (int k = 0; k < modes; ++k) {
        if (k) {
            basis[k].value[shape] -= 1;
        }
        for (int f = 0; f < count; ++f) {
            double const a = fields[i * modes + k][f];
            if (i == n - 1 && f == drag) {
                // Evaluate the last Hermite polynomial in factored form,
                // including where x rounds to one in floating point.
                double const z = n * scale / (scale + r);
                double const w = a * z * z * z;
                out.value[f] += w * basis[k].value[f];
                out.radial[f] -= 3 * w / (scale + r) * basis[k].value[f];
                out.polar[f] += w * basis[k].polar[f];
                continue;
            }
            double const delta = fields[(i + 1) * modes + k][f] - a;
            double const p = slope(i, k, f), q = slope(i + 1, k, f);
            double const v = a + t * t * (1 + 2 * u) * delta + t * u * (u * p - t * q);
            double const d = 6 * t * u * delta + u * (1 - 3 * t) * p + t * (3 * t - 2) * q;
            if (f == b) {
                axisB += v;
                axisSlope += d * dx;
            }
            out.value[f] += v * basis[k].value[f];
            out.radial[f] += d * dx * basis[k].value[f];
            out.polar[f] += v * basis[k].polar[f];
        }
    }
    // The axis value of ln(NB) is a function of r alone. Retain
    // its derivative when reconstructing the Cartesian metric.
    double const inv = 1 / (1 + out.value[b]);
    out.value[shape] += std::log1p((axisB - out.value[b]) * inv);
    out.radial[shape] += axisSlope / (1 + axisB) - out.radial[b] * inv;
    out.polar[shape] -= out.polar[b] * inv;
    return out;
}

double RotatingStar::Table::surface(double mu, double sine) const {
    auto enthalpy = [&](double r) {
        auto const v = interpolate(r, mu, sine).value;
        Metric const g(v);
        double const speed = (omega - v[drag]) * r * sine * g.azimuth / g.lapse;
        return logEnthalpy(hc + fields[0][nu] - v[nu], speed * speed);
    };
    // Only the first root encloses the connected fluid. The centrifugal
    // term makes the formal enthalpy positive again outside the star.
    for (int i = 1; i < n; ++i) {
        double hi = radius(i);
        if (enthalpy(hi) <= 0) {
            double lo = radius(i - 1);
            for (int j = 0; j < 48; ++j) {
                double const mid = 0.5 * (lo + hi);
                if (enthalpy(mid) > 0) {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            return hi;
        }
    }
    throw std::domain_error("No closed rotating-star surface");
}

RotatingStar::Table::Table(double spin, Profile const &seed, int radial, int angular)
  : eos(seed.eos()), omega(spin), scale(seed.radius()), n(radial), modes(angular) {
    if (!(std::isfinite(spin) && std::abs(spin) * scale < 1) || radial < 32 ||
        radial > 8192 || angular < 2 || angular > maxModes) {
        throw std::invalid_argument("Invalid rotating-star spin or resolution");
    }
    auto const core = detail::center(seed.sample({}).rho, eos.hybrid);
    hc = core.logH;
    fields.resize((n + 1) * modes);
    for (int i = 0; i < n; ++i) {
        auto const g = seed.sample({radius(i), 0, 0}).geometry;
        auto &v = fields[i * modes];
        v[nu] = g[fo_ccz4::logAlpha];
        v[b] = std::expm1(v[nu] - g[fo_ccz4::logPhi]);
    }
    std::vector<Fields> rhs(fields.size());
    std::vector<double> upper(n);
    auto const rays = quadrature(modes);
    // Continue from the TOV seed. A sudden jump to rapid rotation can
    // open the trial surface before frame dragging has developed.
    int const steps = 1 + int(21 * scale * std::abs(spin));
    for (int step = 1; step <= steps; ++step) {
        double const left = double(steps - step) / steps;
        omega = spin * (1 - left * left);
        double const tolerance = step == steps ? 2e-11 : 1e-6;
        int it = 0;
        do {
            auto const sum = assemble(rays, rhs, core);
            result.mass = sum.mass;
            result.angularMomentum = sum.momentum;
            result.residual = update(rhs, upper, 0.35);
            ++result.iterations;
            if (++it > 300 || !(result.mass > 0 && std::isfinite(result.mass))) {
                throw std::domain_error("Rotating-star field iteration failed to converge");
            }
        } while (result.residual > tolerance);
    }
    result.equator = surface(0, 1);
    result.pole = surface(1, 0);
    auto const v = interpolate(result.equator, 0, 1).value;
    result.circumferentialRadius = result.equator * Metric(v).azimuth;
}

RotatingStar::RotatingStar(double omega, valencia::Eos eos, int radial, int modes)
  : RotatingStar(omega, eos, eos.hybrid ? valencia::bsk24CentralDensity : centralDensity,
        radial, modes) {}

RotatingStar::RotatingStar(double omega, valencia::Eos eos, double rhoC, int radial, int modes)
  : table_(std::make_shared<Table const>(omega, Profile(eos, rhoC), radial, modes)) {}

Equilibrium const &RotatingStar::equilibrium() const {
    return table_->result;
}

RotatingSample RotatingStar::sample(Vector const &x) const {
    double const s = std::hypot(x[0], x[1]);
    double const r = std::hypot(s, x[2]);
    if (!std::isfinite(r)) {
        throw std::invalid_argument("Invalid rotating-star coordinates");
    }
    double const mu = r ? x[2] / r : 1, sine = r ? s / r : 0;
    auto const &t = *table_;
    auto const u = t.interpolate(r, mu, sine);
    auto const &v = u.value;
    Metric const g(v);
    double const b2 = g.azimuth * g.azimuth;
    double const a2 = g.meridian * g.meridian;
    double const diff = -b2 * std::expm1(2 * v[shape]); // B^2 - A^2
    // chi = partial_phi, e = chi/s. On the axis all terms involving
    // e vanish by regularity. The shift derivative remains nonzero.
    Vector const chi{-x[1], x[0], 0};
    double const cx = s ? x[0] / s : 0, cy = s ? x[1] / s : 0;
    Vector const e{-cy, cx, 0};
    Vector const radial{sine * cx, sine * cy, mu}, polar{mu * cx, mu * cy, -sine};
    constexpr Vector dChi[3] = {{0, 1, 0}, {-1, 0, 0}, {}};
    fo_ccz4::AdmData adm;
    adm.lapse = g.lapse;
    Vector dw;
    for (int k = 0; k < 3; ++k) {
        auto gradient = [&](int f) {
            return radial[k] * u.radial[f] + (r ? polar[k] * u.polar[f] / r : 0);
        };
        dw[k] = gradient(drag);
        adm.shift[k] = -v[drag] * chi[k];
        adm.dLapse[k] = g.lapse * gradient(nu);
        double const db = gradient(b) / (1 + v[b]) - gradient(nu);
        double const da2 = 2 * a2 * (db + gradient(shape));
        double const dDiff = 2 * b2 * db - da2;
        double const ds = k == 0 ? cx : (k == 1 ? cy : 0);
        Vector de{};
        for (int i = 0; i < 3; ++i) {
            adm.dShift[k][i] = -dw[k] * chi[i] - v[drag] * dChi[k][i];
            de[i] = s ? (dChi[k][i] - ds * e[i]) / s : 0;
        }
        for (int i = 0; i < 3; ++i) {
            for (int j = i; j < 3; ++j) {
                adm.dSpatial[k][fo_ccz4::metric(i, j)] = (i == j ? da2 : 0) +
                    dDiff * e[i] * e[j] + diff * (de[i] * e[j] + e[i] * de[j]);
            }
        }
    }
    // Stationarity gives 2 N K_ij = Lie_beta gamma_ij. chi is Killing.
    for (int i = 0; i < 3; ++i) {
        for (int j = i; j < 3; ++j) {
            int const ij = fo_ccz4::metric(i, j);
            adm.spatial[ij] = (i == j ? a2 : 0) + diff * e[i] * e[j];
            adm.extrinsic[ij] = -0.5 * b2 / g.lapse * (chi[i] * dw[j] + chi[j] * dw[i]);
        }
    }
    RotatingSample out{{fo_ccz4::fromAdm(adm), 0, 0, 0}, {}};
    if (r < t.result.equator) {
        double const rate = (t.omega - v[drag]) / g.lapse;
        double const speed = rate * s * g.azimuth;
        double const h = logEnthalpy(t.hc + t.fields[0][nu] - v[nu], speed * speed);
        if (h > 0) {
            auto const gas = detail::matter(h, t.eos.hybrid);
            out.rho = gas.rho;
            out.pressure = gas.pressure;
            out.energy = gas.energy;
            out.velocity = {rate * chi[0], rate * chi[1], 0};
        }
    }
    return out;
}

} // namespace tov
