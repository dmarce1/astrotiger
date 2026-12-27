#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include "ader.hpp"
#include "dg.hpp"
#include "dg/dg_transforms.hpp"
#include "gravity.hpp"
#include "mms_study.hpp"
#include "spectral.hpp"

namespace manufactured::dg {
namespace {

using Vector = std::array<double, 3>;
using Complex = std::complex<double>;
constexpr double tau = 2 * std::numbers::pi;

// The original, unbroadened MMS has k_d in {-1,0,1} along each axis.
// The three-point DFT therefore resolves every spatial coefficient exactly.
// This reference is independent of the projection, stencil and Poisson solve.
struct Wave {
    struct Field {
        double phi{};
        Vector g{};
    };
    struct Mode {
        std::array<int, 3> k;
        Complex coefficient;
    };
    std::array<Mode, 13> modes;

    Wave(mms::Profile const& profile, double time) {
        std::array<double, 27> rho;
        for (int i = 0; i < 27; ++i)
            rho[i] = profile.valuesAt({(i / 9) / 3., (i / 3 % 3) / 3., (i % 3) / 3.}, time)[0];
        auto const coefficients = spectrum(rho);
        // Retain one member of each conjugate pair. The periodic mean is
        // omitted. With G=1 the inverse Laplacian scales by -1/(pi |k|^2).
        int m = 0;
        for (int i = 1; i < 27; ++i) {
            auto const frequency = [](int i) { return i % 3 == 2 ? -1 : i % 3; };
            int const a = frequency(i / 9), b = frequency(i / 3), c = frequency(i);
            if ((a ? a : b ? b : c) > 0) {
                double const k2 = a * a + b * b + c * c;
                modes[m++] = {{a, b, c}, -2. * coefficients[i] / (std::numbers::pi * k2)};
            }
        }
        // Check the spectrum and the sign of the periodic Poisson equation
        // against the analytic density away from the transform lattice.
        Vector const x{0.143, 0.712, 0.927};
        double recovered = coefficients[0].real();
        for (auto const& [k, a] : modes) {
            double const phase = tau * (x[0] * k[0] + x[1] * k[1] + x[2] * k[2]);
            int const k2 = k[0] * k[0] + k[1] * k[1] + k[2] * k[2];
            recovered -= std::numbers::pi * k2 * (a * std::polar(1., phase)).real();
        }
        if (!(std::abs(recovered - profile(x, time).value[0]) < 1.e-12))
            throw std::runtime_error("Unresolved periodic MMS density");
    }

    Field operator()(Vector const& x) const {
        Field result;
        std::array<std::array<Complex, 3>, 3> z;
        for (int d = 0; d < 3; ++d) {
            auto const phase = std::polar(1., tau * x[d]);
            z[d] = {std::conj(phase), 1., phase};
        }
        for (auto const& [k, a] : modes) {
            Complex const phi = a * z[0][1 + k[0]] * z[1][1 + k[1]] * z[2][1 + k[2]];
            result.phi += phi.real();
            for (int d = 0; d < 3; ++d)
                result.g[d] += tau * k[d] * phi.imag();
        }
        return result;
    }
};

template <int P>
class BodyForce final : public mms::GasSource<P> {
    using Base = mms::GasSource<P>;
    using Row = typename Base::Row;
    static constexpr int points = kNodeSize<1, P, kSolverQuadrature>;
    static constexpr int nodes = points * points * points;
    static constexpr int stencil = P <= 2 ? 3 : 5;
    using Weights = std::array<double, stencil>;
    int const n;
    mms::Profile const& profile;
    gravity::Solver solver;
    std::array<double, points> offsets;
    std::array<Weights, points> weights;
    std::vector<Vector> acceleration;

    Vector position(int cell, double x, double y, double z) const {
        return {(cell / n / n + x) / n, (cell / n % n + y) / n, (cell % n + z) / n};
    }

    // A center sample of the actual modal polynomial. In particular a
    // fourth-order gravity stencil must not be fed uncorrected cell means.
    static double center(auto const& read) {
        constexpr int origin = (5 * 5 * 5) / 2;
        auto const& basis = mms::measurementRule<P>().basis[origin];
        double rho = 0;
        for (std::size_t m = 0; m < basis.size(); ++m)
            rho += basis[m] * read(m);
        return rho;
    }

    void solve(Row const& rho) {
        auto rhs = solver.scalarSource();
        for (std::size_t cell = 0; cell < rhs.size(); ++cell)
            rhs[cell] = center([&](int m) { return rho[m][cell]; });
        solver.solve(rhs);
    }

    void measure(double time) {
        Wave const exact(profile, time);
        for (int cell = 0; cell < n * n * n; ++cell) {
            int const i = cell / n / n, j = cell / n % n, k = cell % n;
            auto const ref = exact(position(cell, 0.5, 0.5, 0.5));
            potential.add(solver.potential(i, j, k), ref.phi, 1);
            Vector const g = solver.acceleration(i, j, k);
            for (int d = 0; d < 3; ++d)
                force.add(g[d], ref.g[d], 1);
        }
    }

    // Symmetric tensor interpolation from periodic centers to the actual
    // Lobatto source nodes. Contract one axis at a time in cell-local scratch.
    auto interpolate(int cell) const {
        constexpr int h = stencil / 2;
        auto wrap = [&](int i, int l) { return (i + n + l - h) % n; };
        auto blend = [&](auto const& read, int node) {
            Vector sum{};
            for (int l = 0; l < stencil; ++l) {
                Vector const& v = read(l);
                for (int d = 0; d < 3; ++d)
                    sum[d] = std::fma(weights[node][l], v[d], sum[d]);
            }
            return sum;
        };
        std::array<Vector, stencil * stencil * points> z;
        for (int i = 0; i < stencil; ++i) {
            for (int j = 0; j < stencil; ++j) {
                int const base = (wrap(cell / n / n, i) * n + wrap(cell / n % n, j)) * n;
                auto const line = [&](int l) -> Vector const& {
                    return acceleration[base + wrap(cell % n, l)];
                };
                for (int k = 0; k < points; ++k)
                    z[(i * stencil + j) * points + k] = blend(line, k);
            }
        }
        std::array<Vector, stencil * points * points> yz;
        for (int i = 0; i < stencil; ++i) {
            for (int k = 0; k < points; ++k) {
                auto const line = [&](int l) -> Vector const& {
                    return z[(i * stencil + l) * points + k];
                };
                for (int j = 0; j < points; ++j)
                    yz[(i * points + j) * points + k] = blend(line, j);
            }
        }
        std::array<Vector, nodes> out;
        for (int jk = 0; jk < points * points; ++jk) {
            auto const line = [&](int l) -> Vector const& { return yz[l * points * points + jk]; };
            for (int i = 0; i < points; ++i)
                out[i * points * points + jk] = blend(line, i);
        }
        return out;
    }

public:
    Norm potential{"potential"}, force{"acceleration"};

    BodyForce(mms::Profile const& profile, int width)
      : n(width)
      , profile(profile)
      , solver(n, 1., {.boundary = gravity::Boundary::periodic, .order = P <= 2 ? 2 : 4,
                           .tolerance = 1.e-12}) {
        for (int q = 0; q < points; ++q) {
            double const x = 0.5 * getQuadraturePoint<double, 1, P, kSolverQuadrature>(q)[0];
            offsets[q] = 0.5 + x;
            for (int j = 0; j < stencil; ++j) {
                double w = 1;
                for (int k = 0; k < stencil; ++k)
                    if (k != j)
                        w *= (x + stencil / 2 - k) / (j - k);
                weights[q][j] = w;
            }
        }
    }

    // Isolated elliptic case. Project the analytic density with the same
    // interior Gauss rule as HyperSubgrid::initialize, without evolving gas.
    void isolated(double time) {
        constexpr auto rule = Quadrature::gaussLegendre;
        auto rhs = solver.scalarSource();
        for (std::size_t cell = 0; cell < rhs.size(); ++cell) {
            std::array<double, kNodeSize<3, P, rule>> values;
            for (std::size_t q = 0; q < values.size(); ++q) {
                auto const x = getQuadraturePoint<double, 3, P, rule>(q);
                auto const pos = position(cell, 0.5 * (1 + x[0]), 0.5 * (1 + x[1]), 0.5 * (1 + x[2]));
                values[q] = profile.valuesAt(pos, time)[0];
            }
            auto const modes = dgAnalyze<double, 3, P, rule>(values);
            rhs[cell] = center([&](int m) { return modes[m]; });
        }
        solver.solve(rhs);
        measure(time);
    }

    void finish(typename Base::State const& state, double time) override {
        solve(*state[3]);
        measure(time);
    }

    void add(typename Base::State const& state, typename Base::Increment const& increment,
        double time, double dt) override {
        solve(*state[3]);
        Wave const exact(profile, time);
        int const cells = n * n * n;
        acceleration.resize(cells);
        for (int i = 0; i < cells; ++i)
            acceleration[i] = solver.acceleration(i / n / n, i / n % n, i % n);

        for (int cell = 0; cell < cells; ++cell) {
            auto const g = interpolate(cell);
            std::array<std::array<double, nodes>, 4> fields;
            for (int f = 0; f < 4; ++f) {
                std::array<double, kModeSize<3, P>> modes;
                for (std::size_t m = 0; m < modes.size(); ++m)
                    modes[m] = (*state[f])[m][cell];
                fields[f] = dgSynthesize<double, 3, P, kSolverQuadrature>(modes);
            }
            // Add S(U_h,g_h) - S(U*,g*) to the already forced Euler balance.
            for (int q = 0; q < nodes; ++q) {
                Vector const x = position(cell, offsets[q / points / points],
                    offsets[q / points % points], offsets[q % points]);
                auto const ref = exact(x);
                auto const prim = profile.valuesAt(x, time);
                double work = 0;
                for (int d = 0; d < 3; ++d) {
                    double const forceRef = prim[0] * ref.g[d];
                    work += fields[d][q] * g[q][d] - prim[1 + d] * forceRef;
                    fields[d][q] = fields[3][q] * g[q][d] - forceRef;
                }
                fields[3][q] = work;
            }
            for (int f = 0; f < 4; ++f) {
                auto const modes = dgAnalyze<double, 3, P, kSolverQuadrature>(fields[f]);
                auto& target = *increment[f == 3 ? 4 : f];
                for (std::size_t m = 0; m < modes.size(); ++m)
                    target[m][cell] += dt * modes[m];
            }
        }
    }
};

Norm combine(mms::Norms const& src, std::string const& name, int first, int end) {
    Norm n{name};
    // mms::measure stores square roots, while Norm stores sums of squares.
    for (int f = first; f < end; ++f) {
        n.l1 += src.l1[f];
        n.l2 += src.l2[f] * src.l2[f];
        n.linf = std::max(n.linf, src.linf[f]);
        n.ref1 += src.referenceL1[f];
        n.ref2 += src.referenceL2[f] * src.referenceL2[f];
        n.refInf = std::max(n.refInf, src.referenceLinf[f]);
    }
    return n;
}

template <int P>
Result run(mms::Profile const& profile, std::string const& physics, int width, double time,
    double cfl) {
    std::optional<BodyForce<P>> gravity;
    if (physics.contains("gravity"))
        gravity.emplace(profile, width);
    auto* extra = gravity ? &*gravity : nullptr;
    Result result;
    if (physics == "gravity") {
        gravity->isolated(time);
    } else if (physics.contains("mhd")) {
        result = magnetic<P>(profile, width, time, cfl, extra);
    } else {
        bool const hydro = physics.contains("hydro");
        bool const radiation = physics.contains("radiation");
        auto const mode = !hydro ? mms::Mode::radiation :
            radiation ? mms::Mode::coupled : mms::Mode::hydro;
        auto const gas = mms::runWithSource<P>(profile, mode, width, time, mms::Integrator::rk, cfl, extra);
        result.steps = gas.steps;
        if (hydro)
            result.blocks.push_back(combine(gas.norms, "hydro", 0, 5));
        if (radiation)
            result.blocks.push_back(combine(gas.norms, "radiation", 5, 9));
    }
    if (gravity) {
        result.blocks.push_back(gravity->potential);
        result.blocks.push_back(gravity->force);
    }
    return result;
}

}    // namespace

Result newtonian(mms::Profile const& profile, std::string const& physics, int order, int width,
    double finalTime, double cfl) {
    constexpr std::array runs{run<1>, run<2>, run<3>, run<4>};
    return runs.at(order - 1)(profile, physics, width, finalTime, cfl);
}

}    // namespace manufactured::dg
