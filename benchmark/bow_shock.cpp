// Mach 20 flow over the front cap of a sphere. Compile against either
// historical header tree. Only the Euler flux and its detector differ.
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

#include "bow_shock_sensor.hpp"
#include "euler_state.hpp"

namespace {
using State = EulerStateHLLC<double, 3>;
using Vec = std::array<double, 3>;
constexpr double mach = 20;
constexpr double pin = 1 / (State::kGamma * mach * mach);
constexpr double extent = 1.25;    // r = 1 .. 2.25
constexpr double angle = std::numbers::pi / 3;

double scalar(Vec const& v, Vec const& w) {
    return v[0] * w[0] + v[1] * w[1] + v[2] * w[2];
}
Vec crossProduct(Vec const& a, Vec const& b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}
Vec unit(Vec const& v) {
    return (1 / std::sqrt(scalar(v, v))) * v;
}
Vec momentum(State const& u) {
    return {u[0], u[1], u[2]};
}

// R = 2 h h^T - I interchanges the face normal and the first Cartesian axis.
struct Face {
    Vec normal, h;
    double area;

    explicit Face(Vec const& areaVector)
      : normal(unit(areaVector))
      , h(unit(normal + Vec{1, 0, 0}))
      , area(std::sqrt(scalar(areaVector, areaVector))) {}

    State rotate(State u) const {
        double const s = 2 * scalar(momentum(u), h);
        for (int d = 0; d < 3; ++d)
            u[d] = s * h[d] - u[d];
        return u;
    }

    State flux(State const& l, State const& r, bool transverse) const {
#ifdef ORIGINAL_HLLC
        (void) transverse;
        return rotate(solveRiemannProblem(rotate(l), rotate(r), 0));
#else
        return rotate(solveRiemannProblem(rotate(l), rotate(r), 0, transverse));
#endif
    }

    // Slip wall. Use the pressure from the mirrored Riemann problem.
    State wall(State const& gas) const {
        State right = rotate(gas), left = right;
        left[0] = -right[0];
        double const p = solveRiemannProblem(left, right, 0)[0];
        State f;
        for (int d = 0; d < 3; ++d)
            f[d] = p * normal[d];
        return f;
    }
};

State incoming(double density) {
    State u;
    u.setDensity(density);
    u[0] = -density;
    double const e = pin * State::kInverseGammaMinusOne;
    u.setEnergy(e + 0.5 * density);
    u.setTau(State::entropyTracer(e));
    return u;
}

void run(int n, int duration, double noise, std::string const& prefix, int rate) {
    int const w = n + 2, rows = w * w, count = rows * w;
    double const dr = extent / n, dt = 1.0 / (rate * n);
    State const wind = incoming(1);
    std::vector<State> gas(count, wind), delta(count);
#ifndef ORIGINAL_HLLC
    std::vector<double> pressure(count, pin);
#endif
    std::vector<double> invVolume(rows), radial(n + 1), lateral(n + 1), volume(n + 1);
    std::array<std::vector<Face>, 3> faces;
    std::array<int, 3> const stride{w * w, w, 1};
    for (int k = 0; k <= n; ++k) {
        double const r = 1 + k * dr;
        radial[k] = r * r;
        lateral[k] = dr * (2 * r - dr);
        volume[k] = dr * (3 * r * (r - dr) + dr * dr);
    }
    auto const vertex = [&](int i, int j) {
        auto const t = [&](int a) { return std::tan(angle * ((2.0 * a - n) / n)); };
        return unit(Vec{1, t(i), t(j)});
    };
    // A cell (i,j,k) spans angular vertices (i-1,j-1) to (i,j) and radial
    // vertices k-1 to k. The two angular tables store the low faces.
    // Unit-radius oriented vector areas. Scale radial faces by r^2,
    // angular faces by the difference of the two bounding squared radii.
    for (int i = 0; i < w; ++i)
        for (int j = 0; j < w; ++j) {
            int const row = i * w + j;
            int const a = std::max(i - 1, 0), b = std::max(j - 1, 0);
            Vec const q = vertex(a, b), y = vertex(a + 1, b);
            Vec const z = vertex(a, b + 1), yz = vertex(a + 1, b + 1);
            faces[0].emplace_back(0.5 * crossProduct(z, q));
            faces[1].emplace_back(0.5 * crossProduct(q, y));
            Vec const area = 0.5 * crossProduct(yz - q, z - y);
            faces[2].emplace_back(area);
            // Split the outer quadrilateral into a fan about its vertex average.
            // Each cone volume is one third of vector area dotted with that point.
            invVolume[row] = 12 / scalar(q + y + z + yz, area);
        }
    auto const cells = [&](auto f) {
        for (int i = 1; i <= n; ++i)
            for (int j = 1; j <= n; ++j)
                for (int k = 1; k <= n; ++k) {
                    int const row = i * w + j;
                    f(row * w + k, row, k);
                }
    };
    auto const vectorArea = [&](int d, int row) {
        Face const& f = faces[d][row];
        return f.area * f.normal;
    };
    double closure = 0;
    std::mt19937 rng(12345);
    cells([&](int x, int row, int) {
        Vec const residual = vectorArea(2, row) + vectorArea(0, row + w) - vectorArea(0, row) +
            vectorArea(1, row + 1) - vectorArea(1, row);
        closure = std::max(closure, std::sqrt(scalar(residual, residual)) / faces[2][row].area);
        if (!(invVolume[row] > 0))
            throw std::runtime_error("inverted cell");
        gas[x] = incoming(1 + noise * (2.0 * rng() / rng.max() - 1));
    });
    if (closure > 1.e-11)
        throw std::runtime_error("open cell");

    auto const total = [&] {
        State sum;
        cells([&](int x, int row, int k) { sum += (volume[k] / invVolume[row]) * gas[x]; });
        return sum;
    };
    State const initial = total();
    State exchange;
    int const mid = (n + 1) / 2, axis = (mid * w + mid) * w;
    std::ofstream trace(prefix + ".csv");
    trace.exceptions(std::ios::failbit | std::ios::badbit);
    trace << "time,standoff,nose_p,mirror_rms,mass_error,energy_error,min_thermal_fraction\n";
    trace << std::setprecision(15);
    double minFraction = 1;
    // Track thermal resolution over completed steps. No step uses the
    // auxiliary entropy to recover pressure in this test.
    auto const report = [&](int step) {
        State const balance = total() - initial - exchange;
        double const p2 = pin + (1 - 1 / (mach * mach)) * 2 / (State::kGamma + 1);
        double const target = 0.5 * (p2 + pin);
        double stand = 0;
        for (int k = 1; k < n; ++k) {
            double const a = gas[axis + k].getPressure(), b = gas[axis + k + 1].getPressure();
            if (a >= target && b < target)
                stand = dr * (k - 0.5 + (a - target) / (a - b));
        }
        double err = 0, norm = 0;
        cells([&](int x, int row, int k) {
            if (faces[2][row].normal[0] < std::cos(std::numbers::pi / 12) || (k - 0.5) * dr > 0.35)
                return;
            int const i = row / w, j = row % w;
            double const rho = gas[x].getDensity();
            double const a = rho - gas[x + (n + 1 - 2 * i) * w * w].getDensity();
            double const b = rho - gas[x + (n + 1 - 2 * j) * w].getDensity();
            err += a * a + b * b;
            norm += 2 * rho * rho;
        });
        trace << step * dt << ',' << stand << ',' << gas[axis + 1].getPressure() << ','
              << std::sqrt(err / norm) << ',' << balance.getDensity() / initial.getDensity() << ','
              << balance.getEnergy() / initial.getEnergy() << ',' << minFraction << std::endl;
    };

#ifndef ORIGINAL_HLLC
    TransverseShocks<3> shocks;
#endif
    report(0);
    for (int step = 1; step <= duration * n * rate; ++step) {
#ifndef ORIGINAL_HLLC
        // Duplicate adjacent pressures in a one-cell halo. Periodic wrap
        // can only mark halo cells, which are never used in the stencil.
        cells([&](int x, int, int) { pressure[x] = gas[x].getPressure(); });
        for (int d = 0; d < 3; ++d) {
            int const s = stride[d];
            for (int a = 1; a <= n; ++a)
                for (int b = 1; b <= n; ++b) {
                    int const x = a * stride[(d + 1) % 3] + b * stride[(d + 2) % 3];
                    pressure[x] = pressure[x + s];
                    pressure[x + (n + 1) * s] = pressure[x + n * s];
                }
        }
        auto const velocity = [&](int x, int d) {
            int const row = x / w;
            // Two halo cells can have different copied pressures and no gas.
            if (gas[x].getDensity() == 0)
                return 0.;
            Vec const m = momentum(gas[x]);
            Vec const& r = faces[2][row].normal;
            if (d == 2)
                return scalar(m, r) / gas[x].getDensity();
            double const a = r[0], b = r[d + 1];
            return (a * m[d + 1] - b * m[0]) / (std::sqrt(a * a + b * b) * gas[x].getDensity());
        };
        auto const sound = [&](size_t x) {
            double const rho = gas[x].getDensity();
            return rho ? std::sqrt(State::kGamma * pressure[x] / rho) : 0.;
        };
        detectBowShocks(shocks, w, count, pressure, velocity, sound);
#endif
        State boundary;
        // Each interior face is evaluated once, with opposite signed
        // contributions to the two adjacent Cartesian conserved states.
        for (int i = 1; i <= n; ++i)
            for (int j = 1; j <= n; ++j) {
                int const row = i * w + j;
                for (int d = 0; d < 3; ++d) {
                    int const s = stride[d], offset = d == 0 ? w : d == 1 ? 1 : 0;
                    Face const &lo = faces[d][row], &hi = faces[d][row + offset];
                    for (int k = 1; k <= n; ++k) {
                        int const x = row * w + k;
                        int const pos = d == 0 ? i : d == 1 ? j : k;
                        double const factor = d == 2 ? radial[k] : lateral[k];
                        if (pos == 1) {
                            State const f = d == 2 ?
                                lo.area * lo.wall(gas[x]) :
                                (factor * lo.area) * lo.flux(gas[x], gas[x], false);
                            delta[x] += f;
                            boundary += f;
                        }
                        if (pos == n) {
                            State const f = (factor * hi.area) *
                                (d == 2 ? hi.flux(gas[x], wind, false) :
                                          hi.flux(gas[x], gas[x], false));
                            delta[x] -= f;
                            boundary -= f;
                        } else {
#ifdef ORIGINAL_HLLC
                            bool const transverse = false;
#else
                            bool const transverse = shocks.face<double>(x, d);
#endif
                            State const f =
                                (factor * hi.area) * hi.flux(gas[x], gas[x + s], transverse);
                            delta[x] -= f;
                            delta[x + s] += f;
                        }
                    }
                }
            }
        exchange += dt * boundary;
        cells([&](int x, int row, int k) {
            State& u = gas[x];
            u += (dt * invVolume[row] / volume[k]) * delta[x];
            delta[x] = State{};
            double const ratio = u.energyResidual(1.0 / u.getDensity()) / u.getEnergy();
            if (!(u.sanityCheck() && std::isfinite(ratio) &&
                    ratio > getOptions().dualEnergyPressureSwitch))
                throw std::runtime_error(
                    "nonphysical or unresolved thermal state at step " + std::to_string(step));
            minFraction = std::min(minFraction, ratio);
        });
        if (step % n == 0)
            report(step);
    }
    std::ofstream out(prefix + ".bin", std::ios::binary);
    out.exceptions(std::ios::failbit | std::ios::badbit);
    cells([&](int x, int, int) {
        out.write(reinterpret_cast<char const*>(gas[x].data()), State::kFields * sizeof(double));
    });
    std::cout << prefix << " closure=" << closure << " thermal_fraction=" << minFraction << '\n';
}
}    // namespace

int main(int argc, char** argv) {
    if (argc != 6) {
        std::cerr << "Usage: bow N flow_times noise_amplitude output_prefix steps_per_N\n";
        return 1;
    }
    int const n = std::stoi(argv[1]), duration = std::stoi(argv[2]), rate = std::stoi(argv[5]);
    if (n < 9 || n % 2 == 0 || n > 511 || duration < 1 || rate < 1)
        return 1;
    run(n, duration, std::stod(argv[3]), argv[4], rate);
}
