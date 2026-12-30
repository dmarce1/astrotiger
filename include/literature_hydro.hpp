// Published ideal-gas test data and cell-averaged reference solutions.
// See benchmark/literature_hydro.md for the source of each profile.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <ratio>
#include <stdexcept>
#include <string>
#include <string_view>

#include "dg/dg_matrices.hpp"
#include "euler_state.hpp"
#include "hydro_problems.hpp"

namespace problems::literature_hydro {

using Air = EulerState<double, 2, RiemannSolver::hllc, std::ratio<7, 5>>;
using Monatomic = EulerStateHLLC<double, 2>;
using VolumeAir = EulerState<double, 3, RiemannSolver::hllc, std::ratio<7, 5>>;
using VolumeMonatomic = EulerStateHLLC<double, 3>;
using std::numbers::pi;
using std::numbers::sqrt3;

struct Domain {
    std::string name;
    int nx, ny, nz;
    int ripples;
    double x0 = 0, y0 = 0, dx, dz;

    Domain(std::string_view problem, int n, int zCells = 0, int rippleCount = 1)
      : name(problem), nx(n), ny(n), nz(problem.ends_with("_3d") ? n : 1), ripples(rippleCount) {
        if (n < 4 || n > std::numeric_limits<int>::max() / 4) {
            throw std::invalid_argument("Hydro grid width must be at least four and fit the domain");
        }
        if (nz > 1) {
            name.resize(name.size() - 3);
        }
        dx = 1.0 / n;
        if (nz == 1 && (acoustic() || tube())) {
            ny = 1;
        }
        if (nz > 1 && acoustic()) {
            // One physical wavelength, with normal (1,1,1)/sqrt(3).
            dx = sqrt3 / n;
        } else if (name == "leblanc") {
            dx = 9.0 / n;
        } else if (name == "shu_osher") {
            dx = 10.0 / n;
            x0 = -5;
        } else if (name == "isentropic_vortex") {
            dx = 10.0 / n;
        } else if (name == "implosion") {
            dx = 0.3 / n;
        } else if (name == "double_mach") {
            nx = 4 * n;
        } else if (name == "keplerian_disk") {
            dx = 5.0 / n;
            x0 = y0 = -2.5;
        }
        dz = dx;
        if (zCells != 0) {
            if (nz == 1 || (name != "kelvin_helmholtz" && name != "rayleigh_taylor") || zCells < 4) {
                throw std::invalid_argument(
                    "A separate z width requires a 3D instability and at least four cells");
            }
            nz = zCells;
            dz = 1.0 / nz;
        }
        // At the Nyquist frequency the cosine averages to zero in every cell.
        if (ripples != 1 &&
            (nz == 1 || name != "rayleigh_taylor" || ripples < 1 || ripples > (nx - 1) / 2)) {
            throw std::invalid_argument("Use a resolved positive ripple count for 3D Rayleigh-Taylor");
        }
        if (size_t(nx) > std::numeric_limits<size_t>::max() / ny / nz) {
            throw std::length_error("Hydro cell count overflow");
        }
    }

    bool acoustic() const { return name.starts_with("acoustic_"); }
    bool square() const { return name.starts_with("advected_square"); }
    bool periodic() const {
        return acoustic() || square() || name == "isentropic_vortex" || name == "gresho" ||
            name == "kelvin_helmholtz";
    }
    bool periodic(int axis) const {
        return periodic() || (tube() && axis != 0) || (name == "rayleigh_taylor" && axis != 1) ||
            (axis == 2 && (name == "double_mach" || name == "keplerian_disk"));
    }
    bool monatomic() const {
        return acoustic() || name == "leblanc" || name == "keplerian_disk" || name == "noh" ||
            name == "noh_corner" || name == "noh_wall" || name == "rayleigh_taylor" ||
            name == "kelvin_helmholtz" || name == "gresho";
    }
    bool riemann() const { return name == "leblanc" || name == "double_rarefaction"; }
    bool tube() const {
        return riemann() || name == "noh_wall" || name == "shu_osher" || name == "interacting_blasts";
    }
    double x(int i) const { return x0 + (i + 0.5) * dx; }
    double y(int j) const { return ny == 1 ? 0 : y0 + (j + 0.5) * dx; }
    double z(int k) const { return nz == 1 ? 0 : (k + 0.5) * dz; }
    double volume() const { return nz != 1 ? dx * dx * dz : (ny == 1 ? dx : dx * dx); }
    size_t count() const { return size_t(nx) * ny * nz; }
    size_t index(int i, int j, int k = 0) const { return (size_t(k) * ny + j) * nx + i; }
    double waveCoordinate(double x, double y, double z) const {
        return nz > 1 ? (x + y + z) / sqrt3 : x;
    }
};

template <class State>
State gas(double rho, double u, double v, double p, double w = 0) {
    State s;
    s.setDensity(rho);
    s.setMomentum({rho * u, rho * v});
    if constexpr (State::kFields == 6) {
        s[2] = rho * w;
    }
    double const heat = p * State::kInverseGammaMinusOne;
    s.setEnergy(heat + 0.5 * rho * (u * u + v * v + w * w));
    s.setTau(State::entropyTracer(heat));
    return s;
}

template <class Sample>
auto average(double a, double b, Sample const& sample) {
    using Rule = dg_detail::Rule<4, Quadrature::gaussLegendre>;
    decltype(sample(a)) sum{};
    for (int q = 0; q < 4; ++q) {
        double const x = a + 0.5 * (b - a) * (1 + double(Rule::nodes[q]));
        sum += (0.5 * double(Rule::weights[q])) * sample(x);
    }
    return sum;
}

// Fraction of [0,1]^2 with X + slope * Y < cut, 0 < slope <= 1.
// Used for both diagonal discontinuities, including partially cut cells.
inline double cutFraction(double cut, double slope) {
    double const t = std::max(0.0, std::min(cut, 1 + slope - cut));
    double const f = t < slope ? 0.5 * t * t / slope : t - 0.5 * slope;
    return cut <= 0.5 * (1 + slope) ? f : 1 - f;
}

inline double squareOverlap(double x, double dx, double offset) {
    double const r = std::abs(std::remainder(x - 0.5 - offset, 1.0));
    return std::clamp(0.5 + (0.25 - r) / dx, 0.0, 1.0);
}

inline double machFront(double y, double time) {
    return 1.0 / 6 + (y + 20 * time) / sqrt3;
}

template <class State>
State machState(bool shocked) {
    return shocked ? gas<State>(8, 8.25 * sqrt3 / 2, -4.125, 701.0 / 6) :
                     gas<State>(1.4, 0, 0, 1);
}

template <class State>
State shuInflow() {
    // Rankine-Hugoniot jump for M=3 in the unperturbed upstream gas.
    return gas<State>(27.0 / 7, (20.0 / 9) * std::sqrt(1.4), 0, 31.0 / 3);
}

// Planar Noh wall shock. With unit inlet density and speed, the gas at
// rest behind the front satisfies (s - (gamma-1)/2)(1+s) = gamma*p_in.
// Retain the finite pressure used by the solver in the jump conditions.
inline double nohWallSpeed() {
    constexpr double g = Monatomic::kGamma;
    return 0.25 * (g - 3 + std::sqrt((g + 1) * (g + 1) + 16 * g * kNohPressure));
}

template <class State>
State nohWallInflow() {
    return gas<State>(1, -1, 0, kNohPressure);
}

template <class State>
State nohWallPost() {
    double const speed = nohWallSpeed();
    return gas<State>(1 + 1 / speed, 0, 0, kNohPressure + 1 + speed);
}

// Cylindrical cold-limit solution about (0,0). As for sphericalNoh,
// retain a small positive upstream pressure for the numerical gas.
template <class State>
State cornerNoh(double x, double y, double t) {
    double const r = std::sqrt(x * x + y * y);
    if (r < t / 3) {
        return gas<State>(16, 0, 0, 16.0 / 3);
    }
    if (r == 0) {
        return gas<State>(1, 0, 0, kNohPressure);
    }
    return gas<State>(1 + t / r, -x / r, -y / r, kNohPressure);
}

inline double omega(double x, double y) {
    // Softening length 0.1, with GM=1 and no disk self-gravity.
    return std::pow(x * x + y * y + 0.01, -0.75);
}

template <class State>
State disk(double x, double y) {
    double const r = std::sqrt(x * x + y * y);
    double const density = 0.01 + (r < 0.5 ? std::pow(2 * r, 3) :
        (r > 2 ? std::pow(1 + (r - 2) / 0.1, -3) : 1));
    double const w = omega(x, y);
    return gas<State>(density, -y * w, x * w, 1e-6);
}

template <class State>
State profile(Domain const& d, int i, int j, double time = 0) {
    double const x = d.x(i), y = d.y(j), h = d.dx;
    double const a = d.x0 + i * h, b = d.x0 + (i + 1) * h;
    auto const left = [&](double end) { return std::clamp((end - a) / h, 0., 1.); };
    if (d.name == "noh_corner") {
        return average(a, b, [&](double xx) {
            return average(j * h, (j + 1) * h, [&](double yy) {
                return cornerNoh<State>(xx, yy, time);
            });
        });
    }
    if (d.name == "isentropic_vortex") {
        return average(a, b, [&](double xx) {
            double const X = std::remainder(xx - 5 - time, 10.0);
            return average(j * h, (j + 1) * h, [&](double yy) {
                double const Y = std::remainder(yy - 5 - time, 10.0);
                double const w = 5 / (2 * pi) * std::exp(0.5 * (1 - X * X - Y * Y));
                double const T = 1 - State::kGammaMinusOne * w * w / (2 * State::kGamma);
                double const rho = std::pow(T, State::kInverseGammaMinusOne);
                return gas<State>(rho, 1 - w * Y, 1 + w * X, rho * T);
            });
        });
    }
    if (d.acoustic()) {
        double const u0 = d.name == "acoustic_standing" ? -1 : 0;
        double const sign = d.name == "acoustic_left" ? -1 : 1;
        return average(a, b, [&](double xx) {
            double const drho = 1e-6 * std::sin(2 * pi * (xx - (u0 + sign) * time));
            return gas<State>(1 + drho, u0 + sign * drho, 0, 0.6 + drho);
        });
    }
    if (d.square()) {
        bool const slow = d.name == "advected_square_slow";
        double const u = slow ? 1 : 142.3, v = slow ? -1 : -31.4;
        double const fraction = squareOverlap(x, h, u * time) * squareOverlap(y, h, v * time);
        return gas<State>(1 + 3 * fraction, u, v, 2.5);
    }
    if (d.name == "leblanc") {
        double const f = left(3);
        return f * gas<State>(1, 0, 0, 0.2 / 3) + (1 - f) * gas<State>(1e-3, 0, 0, 2e-10 / 3);
    }
    if (d.name == "noh_wall") {
        double const f = left(nohWallSpeed() * time);
        if (f == 0)
            return nohWallInflow<State>();
        if (f == 1)
            return nohWallPost<State>();
        State mean = f * nohWallPost<State>() + (1 - f) * nohWallInflow<State>();
        // Pressure from the exact conserved means must be independent of
        // the numerical dual-energy switch even for a tiny shocked fraction.
        mean.setTau(State::entropyTracer(mean.energyResidual(1 / mean.getDensity())));
        return mean;
    }
    if (d.name == "double_rarefaction") {
        double const f = left(0.5);
        return f * gas<State>(1, -2, 0, 0.4) + (1 - f) * gas<State>(1, 2, 0, 0.4);
    }
    if (d.name == "shu_osher") {
        if (b <= -4) {
            return shuInflow<State>();
        }
        double const lo = std::max(a, -4.);
        double const rho = 1 + 0.04 * (std::cos(5 * lo) - std::cos(5 * b)) / (b - lo);
        return left(-4) * shuInflow<State>() + (1 - left(-4)) * gas<State>(rho, 0, 0, 1);
    }
    if (d.name == "interacting_blasts") {
        return left(0.1) * gas<State>(1, 0, 0, 1000) +
            (left(0.9) - left(0.1)) * gas<State>(1, 0, 0, 0.01) +
            (1 - left(0.9)) * gas<State>(1, 0, 0, 100);
    }
    if (d.name == "implosion") {
        double const f = cutFraction(0.5 * d.nx - (i + j), 1);
        return f * gas<State>(0.125, 0, 0, 0.14) + (1 - f) * gas<State>(1, 0, 0, 1);
    }
    if (d.name == "double_mach") {
        double const f = cutFraction((machFront((j + 1) * h, 0) - a) / h, 1 / sqrt3);
        return f * machState<State>(true) + (1 - f) * machState<State>(false);
    }
    if (d.name == "keplerian_disk") {
        return disk<State>(x, y);
    }
    throw std::invalid_argument("Unknown hydro profile");
}

// Both tube solutions have a left rarefaction. The right wave is either
// its mirror image or the LeBlanc shock. Match pressure and velocity by
// intersecting the rarefaction integral curve with the shock Hugoniot.
template <class State>
struct Tube {
    bool const symmetric;
    double const x0, p0, u0, a0;
    double pStar, uStar, aStar, shock = 0, rhoShock = 0;
    static constexpr double g = State::kGamma, gm = State::kGammaMinusOne;
    static constexpr double pR = 2e-10 / 3, rhoR = 1e-3;

    explicit Tube(bool rarefaction)
      : symmetric(rarefaction), x0(symmetric ? 0.5 : 3), p0(symmetric ? 0.4 : 0.2 / 3),
        u0(symmetric ? -2 : 0), a0(std::sqrt(g * p0)) {
        if (symmetric) {
            uStar = 0;
            aStar = a0 + 0.5 * gm * u0;
            pStar = p0 * std::pow(aStar / a0, 2 * g / gm);
        } else {
            double const beta = gm / (g + 1);
            double lo = pR, hi = p0;
            for (int n = 0; n < 64; ++n) {
                pStar = 0.5 * (lo + hi);
                aStar = a0 * std::pow(pStar / p0, gm / (2 * g));
                uStar = 2 * (a0 - aStar) / gm;
                double const uR = (pStar - pR) * std::sqrt(2 / ((g + 1) * rhoR * (pStar + beta * pR)));
                if (uStar > uR) {
                    lo = pStar;
                } else {
                    hi = pStar;
                }
            }
            rhoShock = rhoR * (pStar + beta * pR) / (beta * pStar + pR);
            shock = rhoShock * uStar / (rhoShock - rhoR);
        }
    }

    // The LeBlanc fan can have larger face jumps than the contact.
    // Use the two star densities from Guermond et al. (2018), Table 4,
    // as in the adaptive line diagnostic, without assuming a density index.
    auto contactJump() const {
        double const mid = 0.5 * (sample(uStar).getDensity() + rhoShock);
        return [mid](State const& left, State const& right) {
            double const l = left.getDensity(), r = right.getDensity();
            return l >= mid && r < mid ? l - r : 0.;
        };
    }

    State sample(double xi) const {
        if (symmetric && xi > 0) {
            auto mirrored = sample(-xi);
            mirrored[0] = -mirrored[0];
            return mirrored;
        }
        if (xi <= u0 - a0) {
            return gas<State>(1, u0, 0, p0);
        }
        if (xi < uStar - aStar) {
            double const u = (2 * (a0 + xi) + gm * u0) / (g + 1);
            double const a = u - xi;
            double const rho = std::pow(a / a0, 2 / gm);
            return gas<State>(rho, u, 0, rho * a * a / g);
        }
        if (xi <= uStar) {
            return gas<State>(std::pow(pStar / p0, 1 / g), uStar, 0, pStar);
        }
        return xi < shock ? gas<State>(rhoShock, uStar, 0, pStar) : gas<State>(rhoR, 0, 0, pR);
    }

    State cell(Domain const& d, int i, double t) const {
        // As for the Noh wall, derive the pressure tracer from the conserved
        // cell average. Averaging the nonlinear tracer biases cut cells.
        auto const reference = [](State mean) {
            mean.setTau(State::entropyTracer(mean.energyResidual(1 / mean.getDensity())));
            return mean;
        };
        if (t == 0) {
            return reference(profile<State>(d, i, 0));
        }
        double const head = x0 + (u0 - a0) * t;
        double const tail = x0 + (uStar - aStar) * t;
        double const contact = x0 + uStar * t;
        double const right = x0 + shock * t;
        double const end = (i + 1) * d.dx;
        double a = i * d.dx;
        State result{};
        for (double stop : {head, tail, contact, symmetric ? 2 * x0 - tail : right,
                 symmetric ? 2 * x0 - head : right, end}) {
            double const b = std::min(stop, end);
            if (a < b) {
                result += ((b - a) / d.dx) * average(a, b, [&](double x) {
                    return sample((x - x0) / t);
                });
                a = b;
            }
        }
        return reference(result);
    }
};

}    // namespace problems::literature_hydro
