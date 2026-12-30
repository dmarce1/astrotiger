#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <functional>
#include <limits>
#include <numbers>
#include <numeric>
#include <span>
#include <stdexcept>
#include <type_traits>

#include "constants.hpp"
#ifdef OCTOII_CUDA
#include "cuda_backend.hpp"
#include "cuda_radiation.hpp"
#include "dg/dg_matrices.hpp"
#endif
#include "gray_exchange_step.hpp"
#include "gray_scattering.hpp"
#include "m2_transport.hpp"
#include "m3_transport.hpp"
#include "m4_transport.hpp"
#include "moment_exchange.hpp"
#include "radiation_exchange.hpp"
#include "thermal_root.hpp"
#include "transport_simd.hpp"

#ifdef OCTOII_CUDA
namespace astro_cuda {

template <int n>
static AngularRule angularTable() {
    using Rule = dg_detail::Rule<n, Quadrature::gaussLegendre>;
    static auto const table = [] {
        std::array<double, 3 * (n / 2) + 4 * n> values;
        int f = 0;
        for (int i = n / 2; i < n; ++i) {
            double const z = Rule::nodes[i];
            values[f++] = z;
            values[f++] = std::sqrt(1 - z * z);
            values[f++] = Rule::weights[i] / (4 * n);
        }
        for (int j = 0; j < 2 * n; ++j) {
            double const phi = (j + 0.5) * std::numbers::pi / n;
            values[f++] = std::cos(phi);
            values[f++] = std::sin(phi);
        }
        return values;
    }();
    return {n, table.data()};
}

AngularRule angularRule(int rank) {
    if (rank == 1) {
        return {};
    }
    return rank == 2 ? angularTable<OCTOII_M2_LATITUDES>() :
                       angularTable<OCTOII_M3_LATITUDES>();
}

}    // namespace astro_cuda
#endif

namespace radiation {

template <typename State>
static void transportGray(std::span<State const> input, std::span<State> output,
    std::array<std::size_t, 3> const shape, double const dx, double const dt, double const chi,
    double const clight_rsla, astro_cuda::GrayWorkspace *workspace = nullptr) {
    std::size_t count = 1;
    int dimensions = 0;
    for (auto const n : shape) {
        if (n == 0 || n > input.size() / count) {
            throw std::invalid_argument("Invalid gray grid shape");
        }
        count *= n;
        dimensions += n > 1;
    }
    std::less<State const*> const less;
    if (count != input.size() || count != output.size() ||
        (less(input.data(), output.data() + count) && less(output.data(), input.data() + count)) ||
        !(dx > 0 && dt >= 0 && chi >= 0 && clight_rsla >= 1 && std::isfinite(dx) &&
            std::isfinite(dt) && std::isfinite(chi) && std::isfinite(clight_rsla))) {
        throw std::invalid_argument("Invalid gray transport parameters");
    }
    double const cdt = getCodeConstants().c * dt / clight_rsla;
    double const courant = cdt / dx;
    double const center = 1 - dimensions * courant;
    if (!(center >= 0)) {
        throw std::invalid_argument("Gray transport exceeds the multidimensional CFL limit");
    }
#ifdef OCTOII_CUDA
    // The device kernels support M2 and M3 only.
    if constexpr (!std::is_same_v<State, M4>) {
        // Slabs use a different angular grid. Leave their specialized closure
        // and the zero-transport path on the host.
        if ((shape[1] > 1 || shape[2] > 1) && courant > 0 &&
            count <= std::numeric_limits<int>::max() && astro_cuda::enabled(count)) {
            constexpr int rank = std::is_same_v<State, M3> ? 3 : 2;
            static_assert(sizeof(State) == (rank + 1) * (rank + 1) * sizeof(double));
            astro_cuda::RadiationGrid const grid{
                {static_cast<int>(shape[0]), static_cast<int>(shape[1]), static_cast<int>(shape[2])}};
            auto const factors = scatteringFactors(chi * cdt);
            auto const rule = astro_cuda::angularRule(rank);
            if (workspace ?
                    workspace->step(rank, grid, input.data(), output.data(), courant, factors, rule) :
                    astro_cuda::radiationTransport(rank, grid, input.data(), output.data(), 1,
                        courant, factors, 0, rule)) {
                return;
            }
        }
    }
#endif
    // Each face uses (flux_L + flux_R + U_L - U_R)/2. Distribute the two
    // contributions separately so one angular inversion serves all six faces.
    for (std::size_t i = 0; i < count; ++i) {
        cell_simd::forEachPack<double, std::tuple_size_v<State>>([&]<typename V>(std::size_t f) {
            cell_simd::store(output[i].data() + f, center * cell_simd::load<V>(input[i].data() + f));
        });
    }
    if (dimensions && courant > 0) {
        bool const slab = shape[1] == 1 && shape[2] == 1;
        for (std::size_t i = 0; i < count; ++i) {
            auto const& u = input[i];
            auto const closure = [&] {
                if constexpr (std::is_same_v<State, M4>) {
                    return slab ? closeM4Slab(u) : closeM4(u);
                } else if constexpr (std::is_same_v<State, M3>) {
                    return slab ? closeM3Slab(u) : closeM3(u);
                } else {
                    return slab ? closeM2Slab(u) : closeM2(u);
                }
            }();
            std::size_t stride = 1;
            for (int d = 0; d < 3; ++d) {
                auto const n = shape[d];
                if (n == 1) {
                    continue;
                }
                auto const pos = (i / stride) % n;
                auto& minus = output[pos == 0 ? i + (n - 1) * stride : i - stride];
                auto& plus = output[pos + 1 == n ? i - (n - 1) * stride : i + stride];
                auto const flux = [&] {
                    if constexpr (std::is_same_v<State, M4>) {
                        return m4Flux(u, closure, d);
                    } else if constexpr (std::is_same_v<State, M3>) {
                        return m3Flux(u, closure, d);
                    } else {
                        return m2Flux(u, closure, d);
                    }
                }();
                detail::addSplit(minus, plus, u, flux, courant);
                stride *= n;
            }
        }
    }
    if (chi > 0) {
        // Damping applies to the traceless pressure and every odd moment.
        auto const factors = scatteringFactors(chi * cdt);
        for (auto& u : output) {
            cell_simd::forEachPack<double, std::tuple_size_v<State> - 1>([&]<typename V>(std::size_t f) {
                auto* field = u.data() + 1 + f;
                cell_simd::store(field, factors.damping * cell_simd::load<V>(field));
            });
            double const scattered = factors.fraction * u[0];
            double const isotropic = scattered / 3;
            u[4] += isotropic;
            u[7] += isotropic;
            if constexpr (std::is_same_v<State, M4>) {
                addIsotropicFourth(u, scattered);
            }
        }
    }
}

void transportM2(std::span<M2 const> input, std::span<M2> output, std::array<std::size_t, 3> shape,
    double dx, double dt, double chi, double clight_rsla, astro_cuda::GrayWorkspace *workspace) {
    transportGray(input, output, shape, dx, dt, chi, clight_rsla, workspace);
}

void transportM3(std::span<M3 const> input, std::span<M3> output, std::array<std::size_t, 3> shape,
    double dx, double dt, double chi, double clight_rsla, astro_cuda::GrayWorkspace *workspace) {
    transportGray(input, output, shape, dx, dt, chi, clight_rsla, workspace);
}

void transportM4(std::span<M4 const> input, std::span<M4> output, std::array<std::size_t, 3> shape,
    double dx, double dt, double chi, double clight_rsla) {
    transportGray(input, output, shape, dx, dt, chi, clight_rsla);
}

// Return either the updated moments and gas in place, or just the radiation
// rate (updatedGas == nullptr). Both paths use the final closure only once.
template <typename Moments>
static int exchangeMoments(Moments const& u, std::array<double, 4> const& gas, double const rho,
    double const mu, Opacities const opacity, double const gamma, double const dt, double* tau,
    double const clight_rsla, bool const slab, Moments& result, std::array<double, 4>* updatedGas) {
    using namespace moment_detail;
#ifndef NDEBUG
    detail::MomentStep(rho, mu, opacity, gamma, dt, clight_rsla);
#endif
    if ((dt == 0 && updatedGas) || (opacity.kappa == 0 && opacity.chi == 0)) {
        return 0;
    }
    // Scale as for M1, so conservation gives beta = beta0 + H0 - H directly.
    auto const c = getCodeConstants();
    double const gasUnit = rho * sqr(c.c), radUnit = gasUnit / clight_rsla;
    double const cdt = c.c * dt / clight_rsla;
    // The temperature conversion and its fourth power can be extreme
    // even at finite equilibrium energy. Keep the coefficient wide until
    // it is combined with the specific heat in both stage paths.
    long double const emission = opacity.kappa == 0 ? 0 :
        static_cast<long double>(c.aR) / radUnit *
            sqr(sqr((gamma - 1) * static_cast<long double>(mu) * c.amu / c.kB * sqr(c.c)));
    Moments initial;
    normalize(initial, u, radUnit);
    Vector const b0{gas[0] / (rho * c.c), gas[1] / (rho * c.c), gas[2] / (rho * c.c)};
    double const b02 = dot(b0, b0);
    double const kinetic = tau ? radiationGasKinetic(gas, rho) : gasUnit * (0.5 * b02);
    double const heat0 = radiationThermalEnergy(gas[3], kinetic, tau, gamma) / gasUnit;
    if (!(heat0 > 0 && b02 < 1)) {
        throw std::domain_error("Invalid initial material in radiation exchange");
    }
    Moments state = initial;
    constexpr int maxIterations = 64;
    for (int iteration = 1; iteration <= maxIterations; ++iteration) {
        auto const closure = closeForExchange(state, slab);
        Vector const h{state[1], state[2], state[3]};
        Vector b, dh;
        for (int d = 0; d < 3; ++d) {
            dh[d] = h[d] - initial[1 + d];
            b[d] = b0[d] - dh[d];
        }
        double const b2 = dot(b, b);
        if (!(b2 < 1)) {
            throw std::domain_error("Superluminal material in radiation exchange");
        }
        double const lorentz = 1 / std::sqrt(1 - b2);
        double const g = dot(b, h);
        double const path = cdt * lorentz;
        double const w = path * opacity.chi;
        double const k = path * opacity.kappa;
        Vector const pb = contract(state, b);
        auto const evaluateRate = [&](double const heat) {
            // Jiang (2021), eq. 6, integrated against the angular basis. Evaluate
            // the source directly even when the stage increment rounds to zero.
            // Form E - g - J without subtracting two large energies.
            double const shift = ((1 + b2) * g - b2 * state[0] - dot(b, pb)) / (1 - b2);
            double const J = state[0] - g - shift;
            double const B = weightedFourth(emission, heat);
            double const A = opacity.kappa * B + (opacity.chi - opacity.kappa) * J;
            double const scale = radUnit * (c.c / clight_rsla) * lorentz;
            result[0] = scale * (opacity.kappa * (B - J) - opacity.chi * shift);
            for (int d = 0; d < 3; ++d) {
                result[d + 1] = scale * (A * b[d] - opacity.chi * (h[d] - pb[d]));
            }
            angularTerms(closure, b, b2, [&](int const f, double const r, double const higher) {
                result[f] = scale * (A * r - opacity.chi * (state[f] - higher));
            });
        };
        if (dt == 0) {
            evaluateRate(heat0);
            return 0;
        }
        // Split the extinction with s = |beta|. The lagged angular mass
        // (s + n.beta) I is nonnegative even for a counter-propagating beam.
        double const s = std::sqrt(b2);
        double const denom = 1 + w * (1 + s);
        double const work = dot(b, dh);
        double const available = heat0 + 0.5 * dot(dh, dh);
        double offset, total;
        long double coeff;
        // (1 - b^2) J integrates (1 - n.b)^2 I, so it is bounded by
        // (1 + s) (E - g). When w >= k (1 + s), the extinction can cover
        // that absorption term in the contracted update. Below this bound
        // use the positive angular split, with scattering lagged as in
        // multigroup exchange. Preserve the Planck > Rosseland case (k > w).
        bool const split = k == w || (k < w && w - k < k * s);
        bool const scatterDominated = !split && k > 0 && k < w;
        double scattered = 0;
        if (split) {
            if (k < w) {
                double const J = (state[0] - 2 * g + dot(b, pb)) / (1 - b2);
                scattered = (w - k) * J;
            }
            offset = (initial[0] + w * (g + s * state[0]) + scattered) / denom;
            coeff = emission * (k / denom);
            total = available + work +
                (w / denom) * (initial[0] - g + s * (initial[0] - state[0])) - scattered / denom;
        } else {
            // Contract Jiang's gray collision operator (2021, eq. 6):
            // dE - beta.dH = c_hat dt kappa (B - J) / lorentz.
            // Cancel the work algebraically before adding it to cold gas.
            double const base = initial[0] + work;
            double const shift = 2 * g - dot(b, pb);
            if (scatterDominated && state[0] > 0) {
                // Hold the angular shape fixed in J. The nonnegative
                // factor (1 - beta^2) J/E = 1 - shift/E goes
                // into the diagonal even for a beam opposing the gas.
                double const a = k * (1 - shift / state[0]);
                offset = base / (1 + a);
                coeff = emission * (1 - b2) * (k / (1 + a));
                total = available + (a / (1 + a)) * base;
            } else {
                offset = (base + k * shift) / (1 + k);
                coeff = emission * (1 - b2) * (k / (1 + k));
                total = available + (k / (1 + k)) * (base - shift);
            }
        }
        double const heat = thermalRoot(total, coeff);
        Moments next;
        double const emitted = weightedFourth(coeff, heat);
        next[0] = offset + emitted;
        // As in the multigroup angular update, limit the lagged pressure
        // to the new energy during rapid cooling. At convergence scale = 1.
        double const scale = scatterDominated && next[0] < state[0] ? next[0] / state[0] : 1;
        double const scaledW = w * scale;
        double const weight = split ?
            denom * emitted + scattered :
            next[0] - initial[0] + w * (next[0] - scale * g + s * (next[0] - scale * state[0]));
        for (int d = 0; d < 3; ++d) {
            next[1 + d] = (initial[1 + d] + weight * b[d] + scaledW * (pb[d] + s * h[d])) / denom;
        }
        angularTerms(closure, b, b2, [&](int const f, double const r, double const higher) {
            next[f] = (initial[f] + weight * r + scaledW * (higher + s * state[f])) / denom;
        });
        // Even a moderate diagonal can halve a shear smaller than one
        // ulp of E. Test the initial change against each moment's own
        // scale to preserve stationary states up to conversion roundoff.
        constexpr double tolerance = 8 * std::numeric_limits<double>::epsilon();
        bool const stiff = std::max(w, k) > 1;
        auto const [change, within] = compareMoments(next, state, iteration == 1);
        if (iteration == 1 && (!within || (stiff && change != 0))) {
            state = next;
            continue;
        }
        // Accept the already closed state, so unresolved angular states
        // cannot escape from a final iteration or modify the caller's gas.
        // A radiation-dominated blast can alternate between adjacent
        // floating point values of E even after its thermal root converges.
        // For that case also require the heat implied by the accepted
        // moments and gas conservation to agree with the thermal root.
        double const roundoff = tolerance * state[0];
        double gain = initial[0] - state[0];
        bool converged = change <= 2e-13 * std::min(state[0], heat) ||
            (change <= roundoff && std::abs(heat - (available + work + gain)) <= 1e-10 * heat);
        // Preserve all previously converging solves, including the cold
        // gas energy update. Only recover a stalled final iteration.
        if (!converged && iteration == maxIterations && change <= roundoff && k == w) {
            // In cold, irradiated gas one ulp of E can exceed the tolerance
            // on heat. For equal opacities the same energy transfer follows
            // directly from absorption minus emission, before rounding E.
            double const transfer =
                (w / denom) * (initial[0] - g + s * gain) - emitted;
            if (std::abs(transfer - gain) <= roundoff &&
                std::abs(heat - (available + work + transfer)) <= 1e-10 * heat) {
                gain = transfer;
                converged = true;
            }
        }
        if (converged) {
            if (!updatedGas) {
                if (stiff) {
                    // The implicit stage equation gives dt*S = U - predictor.
                    // Re-evaluating S would amplify residuals by optical depth.
                    finishExchange(result, u, initial, state, radUnit, dt, true);
                } else {
                    evaluateRate(heat);
                }
                return iteration;
            }
            // Difference before converting units. A round trip of an unchanged
            // radiation energy can exceed the entire thermal content of cold gas.
            for (int d = 0; d < 3; ++d) {
                (*updatedGas)[d] -= rho * c.c * dh[d];
            }
            (*updatedGas)[3] += gasUnit * gain;
            finishExchange(result, u, initial, state, radUnit, dt, false);
            if (tau) {
                *tau = radiationUpdatedTau((*updatedGas)[3], radiationGasKinetic(*updatedGas, rho),
                    heat * gasUnit, gamma);
            }
            return iteration;
        }
        state = next;
    }
    throw std::runtime_error("Implicit radiation exchange failed to converge");
}

detail::MomentStep::MomentStep(double density, double weight, Opacities coefficients,
    double index, double step, double ratio)
  : MomentStep(density, coefficients, GrayStage(weight, index, step, ratio)) {}

detail::MomentStep::MomentStep(double density, Opacities coefficients, GrayStage const& stage)
  : rho(density), mu(stage.mu), opacity(coefficients), gamma(stage.gamma),
    dt(stage.dt), clight_rsla(stage.ratio) {
    if (!(rho > 0 && opacity.kappa >= 0 && opacity.chi >= opacity.scattering &&
            opacity.scattering >= 0 && !opacity.marshak && std::isfinite(rho) &&
            std::isfinite(opacity.kappa) && std::isfinite(opacity.chi))) {
        throw std::invalid_argument("Invalid radiation material parameters");
    }
}

template <class Moments>
int detail::MomentStep::solve(Moments& u, std::array<double, 4>& gas, double* tau, bool slab) const {
    return exchangeMoments(u, gas, rho, mu, opacity, gamma, dt, tau, clight_rsla, slab, u, &gas);
}

template <class Moments>
Moments detail::MomentStep::rate(Moments const& u, std::array<double, 4> const& gas, bool slab) const {
    Moments rate{};
    exchangeMoments(u, gas, rho, mu, opacity, gamma, dt, nullptr, clight_rsla, slab, rate, nullptr);
    return rate;
}

template int detail::MomentStep::solve(M2&, std::array<double, 4>&, double*, bool) const;
template M2 detail::MomentStep::rate(M2 const&, std::array<double, 4> const&, bool) const;
template int detail::MomentStep::solve(M3&, std::array<double, 4>&, double*, bool) const;
template M3 detail::MomentStep::rate(M3 const&, std::array<double, 4> const&, bool) const;
template int detail::MomentStep::solve(M4&, std::array<double, 4>&, double*, bool) const;
template M4 detail::MomentStep::rate(M4 const&, std::array<double, 4> const&, bool) const;

int solveImplicitM2(M2& u, std::array<double, 4>& gas, double const rho, double const mu,
    Opacities const opacity, double const gamma, double const dt, double* tau,
    double const clight_rsla, bool const slab) {
    return detail::MomentStep(rho, mu, opacity, gamma, dt, clight_rsla).solve(u, gas, tau, slab);
}

M2 m2StageRate(M2 const& u, std::array<double, 4> const& gas, double const rho, double const mu,
    Opacities const opacity, double const gamma, double const diagonalDt, double const clight_rsla,
    bool const slab) {
    return detail::MomentStep(rho, mu, opacity, gamma, diagonalDt, clight_rsla).rate(u, gas, slab);
}

int solveImplicitM3(M3& u, std::array<double, 4>& gas, double const rho, double const mu,
    Opacities const opacity, double const gamma, double const dt, double* tau,
    double const clight_rsla, bool const slab) {
    return detail::MomentStep(rho, mu, opacity, gamma, dt, clight_rsla).solve(u, gas, tau, slab);
}

M3 m3StageRate(M3 const& u, std::array<double, 4> const& gas, double const rho, double const mu,
    Opacities const opacity, double const gamma, double const diagonalDt, double const clight_rsla,
    bool const slab) {
    return detail::MomentStep(rho, mu, opacity, gamma, diagonalDt, clight_rsla).rate(u, gas, slab);
}

int solveImplicitM4(M4& u, std::array<double, 4>& gas, double const rho, double const mu,
    Opacities const opacity, double const gamma, double const dt, double* tau,
    double const clight_rsla, bool const slab) {
    return detail::MomentStep(rho, mu, opacity, gamma, dt, clight_rsla).solve(u, gas, tau, slab);
}

M4 m4StageRate(M4 const& u, std::array<double, 4> const& gas, double const rho, double const mu,
    Opacities const opacity, double const gamma, double const diagonalDt, double const clight_rsla,
    bool const slab) {
    return detail::MomentStep(rho, mu, opacity, gamma, diagonalDt, clight_rsla).rate(u, gas, slab);
}

}    // namespace radiation
