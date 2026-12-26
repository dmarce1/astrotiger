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
#ifdef ASTROTIGER_CUDA
#include "cuda_backend.hpp"
#include "cuda_radiation.hpp"
#include "dg/dg_matrices.hpp"
#endif
#include "m2_transport.hpp"
#include "m3_transport.hpp"
#include "radiation_exchange.hpp"
#include "thermal_root.hpp"

#ifdef ASTROTIGER_CUDA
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
    return rank == 2 ? angularTable<ASTROTIGER_M2_LATITUDES>() :
                       angularTable<ASTROTIGER_M3_LATITUDES>();
}

}    // namespace astro_cuda
#endif

namespace radiation {

template <typename State>
static void transportGray(std::span<State const> input, std::span<State> output,
    std::array<std::size_t, 3> const shape, double const dx, double const dt, double const chi,
    double const clight_rsla) {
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
        !(dx > 0 && dt >= 0 && chi >= 0 && clight_rsla >= 1 && std::isfinite(clight_rsla))) {
        throw std::invalid_argument("Invalid gray transport parameters");
    }
    double const cdt = getCodeConstants().c * dt / clight_rsla;
    double const courant = cdt / dx;
    double const center = 1 - dimensions * courant;
    if (!(center >= 0)) {
        throw std::invalid_argument("Gray transport exceeds the multidimensional CFL limit");
    }
#ifdef ASTROTIGER_CUDA
    // Slabs use a different angular grid. Leave their specialized closure
    // and the zero-transport path on the host.
    if ((shape[1] > 1 || shape[2] > 1) && courant > 0 &&
        count <= std::numeric_limits<int>::max() && astro_cuda::enabled(count)) {
        constexpr int rank = std::is_same_v<State, M3> ? 3 : 2;
        static_assert(sizeof(State) == (rank + 1) * (rank + 1) * sizeof(double));
        astro_cuda::RadiationGrid const grid{
            {static_cast<int>(shape[0]), static_cast<int>(shape[1]), static_cast<int>(shape[2])}};
        if (astro_cuda::radiationTransport(rank, grid, input.data(), output.data(), 1, courant,
                1 / (1 + chi * cdt), 0, astro_cuda::angularRule(rank))) {
            return;
        }
    }
#endif
    // Each face uses (flux_L + flux_R + U_L - U_R)/2. Distribute the two
    // contributions separately so one angular inversion serves all six faces.
    for (std::size_t i = 0; i < count; ++i) {
        for (std::size_t f = 0; f < input[i].size(); ++f) {
            output[i][f] = center * input[i][f];
        }
    }
    if (dimensions && courant > 0) {
        for (std::size_t i = 0; i < count; ++i) {
            auto const& u = input[i];
            bool const slab = shape[1] == 1 && shape[2] == 1;
            auto const closure = [&] {
                if constexpr (std::is_same_v<State, M3>) {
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
                    if constexpr (std::is_same_v<State, M3>) {
                        return m3Flux(u, closure, d);
                    } else {
                        return m2Flux(u, closure, d);
                    }
                }();
                for (std::size_t f = 0; f < u.size(); ++f) {
                    // A streaming beam has F = +/- U. Its half sum is
                    // representable even when the sum itself overflows.
                    minus[f] += courant * std::midpoint(u[f], -flux[f]);
                    plus[f] += courant * std::midpoint(u[f], flux[f]);
                }
                stride *= n;
            }
        }
    }
    if (chi > 0) {
        // Damping applies to the traceless pressure and every odd moment.
        double const damping = 1 / (1 + chi * cdt);
        for (auto& u : output) {
            for (std::size_t f = 1; f < u.size(); ++f) {
                u[f] *= damping;
            }
            double const isotropic = (1 - damping) * u[0] / 3;
            u[4] += isotropic;
            u[7] += isotropic;
        }
    }
}

void transportM2(std::span<M2 const> input, std::span<M2> output, std::array<std::size_t, 3> shape,
    double dx, double dt, double chi, double clight_rsla) {
    transportGray(input, output, shape, dx, dt, chi, clight_rsla);
}

void transportM3(std::span<M3 const> input, std::span<M3> output, std::array<std::size_t, 3> shape,
    double dx, double dt, double chi, double clight_rsla) {
    transportGray(input, output, shape, dx, dt, chi, clight_rsla);
}

namespace {

    using Vector = std::array<double, 3>;

    double dot(Vector const& x, Vector const& y) {
        return x[0] * y[0] + x[1] * y[1] + x[2] * y[2];
    }

    // In specific units the fourth power can vanish or overflow while
    // the blackbody energy is representable. Apply its weight first.
    double weightedFourth(double a, double x) {
        return a * x * x * x * x;
    }

    Vector contract(auto const& u, Vector const& b) {
        return {u[4] * b[0] + u[5] * b[1] + u[6] * b[2], u[5] * b[0] + u[7] * b[1] + u[8] * b[2],
            u[6] * b[0] + u[8] * b[1] + (u[0] - u[4] - u[7]) * b[2]};
    }

    auto closeForExchange(M2 const& u, bool const slab) {
        struct Closure {
            ThirdMoment q;
        };
        return Closure{slab ? closeM2Slab(u) : closeM2(u)};
    }

    auto closeForExchange(M3 const& u, bool const slab) {
        struct Closure {
            ThirdMoment q;
            FourthMoment r;
        };
        return Closure{thirdMoment(u), slab ? closeM3Slab(u) : closeM3(u)};
    }

    // Moments of 1/[gamma^4 (1 - n.beta)^3]. Polar integration gives
    // <nn> = I/3 + a STF(beta beta) and <mu^3> = |beta| (2a - 1).
    // With <n_i n_j n_j> = beta_i, the cubic coefficient is (5a - 4)/beta².
    struct Anisotropy {
        double quadratic, cubic;
    };

    Anisotropy emissionAnisotropy(double const b2) {
        if (b2 < 0.01) {
            double const delta = 4.0 / 35 +
                b2 * (4.0 / 105 + b2 * (4.0 / 231 + b2 * (4.0 / 429 + b2 * (4.0 / 715))));
            return {4.0 / 5 + b2 * delta, 5 * delta};
        }
        double const b = std::sqrt(b2);
        double const parallel = 2 + (sqr(1 - b2) * std::atanh(b) / b - 1) / b2;
        double const a = (3 * parallel - 1) / (2 * b2);
        return {a, (5 * a - 4) / b2};
    }

    // Both the stage solve and continuous rate need the emission tensor
    // and the next higher angular moment contracted with beta.
    void angularTerms(auto const& closure, Vector const& b, double const b2, auto const& apply) {
        auto const [a, cubic] = emissionAnisotropy(b2);
        auto const& q = closure.q;
        int f = 4;
        for (int i = 0; i < 2; ++i) {
            for (int j = i; j < 3; ++j, ++f) {
                double const diag = i == j ? 1.0 / 3 : 0;
                double const r = diag + a * (b[i] * b[j] - b2 * diag);
                double const qb = q(i, j, 0) * b[0] + q(i, j, 1) * b[1] + q(i, j, 2) * b[2];
                apply(f, r, qb);
            }
        }
        if constexpr (requires { closure.r; }) {
            auto const& r = closure.r;
            // Retain xxx, xxy, xxz, xyy, xyz, yyy, yyz. The three
            // components with two z indices follow from the H equations.
            for (int i = 0; i < 2; ++i) {
                for (int j = i; j < 2; ++j) {
                    for (int k = j; k < 3; ++k, ++f) {
                        double const trace =
                            (i == j ? b[k] : 0) + (i == k ? b[j] : 0) + (j == k ? b[i] : 0);
                        double const t = (1 - a) * trace + cubic * b[i] * b[j] * b[k];
                        double const rb =
                            r(i, j, k, 0) * b[0] + r(i, j, k, 1) * b[1] + r(i, j, k, 2) * b[2];
                        apply(f, t, rb);
                    }
                }
            }
        }
    }

}    // namespace

// Return either the updated moments and gas in place, or just the radiation
// rate (updatedGas == nullptr). Both paths use the final closure only once.
template <typename Moments>
static int exchangeMoments(Moments const& u, std::array<double, 4> const& gas, double const rho,
    double const mu, Opacities const opacity, double const gamma, double const dt, double* tau,
    double const clight_rsla, bool const slab, Moments& result, std::array<double, 4>* updatedGas) {
    if (!(rho > 0 && mu > 0 && gamma > 1 && dt >= 0 && opacity.kappa >= 0 &&
            opacity.chi >= opacity.scattering && opacity.scattering >= 0 && !opacity.marshak &&
            clight_rsla >= 1 && std::isfinite(clight_rsla))) {
        throw std::invalid_argument("Invalid radiation material parameters");
    }
    if ((dt == 0 && updatedGas) || (opacity.kappa == 0 && opacity.chi == 0)) {
        return 0;
    }
    // Scale as for M1, so conservation gives beta = beta0 + H0 - H directly.
    auto const c = getCodeConstants();
    double const gasUnit = rho * sqr(c.c), radUnit = gasUnit / clight_rsla;
    double const cdt = c.c * dt / clight_rsla;
    double const emission = opacity.kappa == 0 ? 0 :
        c.aR / radUnit * sqr(sqr((gamma - 1) * mu * c.amu / c.kB * sqr(c.c)));
    Moments initial;
    for (std::size_t f = 0; f < u.size(); ++f) {
        initial[f] = u[f] / radUnit;
    }
    Vector const b0{gas[0] / (rho * c.c), gas[1] / (rho * c.c), gas[2] / (rho * c.c)};
    double const b02 = dot(b0, b0);
    double const kinetic = tau ? radiationGasKinetic(gas, rho) : gasUnit * (0.5 * b02);
    double const heat0 = radiationThermalEnergy(gas[3], kinetic, tau, gamma) / gasUnit;
    if (!(heat0 > 0 && b02 < 1)) {
        throw std::domain_error("Invalid initial material in radiation exchange");
    }
    Moments state = initial;
    for (int iteration = 1; iteration <= 64; ++iteration) {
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
        double const w = cdt * lorentz * opacity.chi;
        double const k = cdt * lorentz * opacity.kappa;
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
        double offset, coeff, total;
        if (k == w) {
            // Isotropic comoving emission. Apply the same angular update
            // to E, H and P to keep a cold, attenuating beam on the cone.
            offset = (initial[0] + w * (g + s * state[0])) / denom;
            coeff = emission * (k / denom);
            total = available + work + (w / denom) * (initial[0] - g + s * (initial[0] - state[0]));
        } else {
            // Contract Jiang's gray collision operator (2021, eq. 6):
            // dE - beta.dH = c_hat dt kappa (B - J) / lorentz.
            // Cancel the work algebraically before adding it to cold gas.
            double const base = initial[0] + work;
            double const shift = 2 * g - dot(b, pb);
            offset = (base + k * shift) / (1 + k);
            coeff = emission * (1 - b2) * (k / (1 + k));
            total = available + (k / (1 + k)) * (base - shift);
        }
        double const heat = thermalRoot(total, coeff);
        Moments next;
        double const emitted = weightedFourth(coeff, heat);
        next[0] = offset + emitted;
        double const weight = k == w ?
            denom * emitted :
            next[0] - initial[0] + w * (next[0] - g + s * (next[0] - state[0]));
        for (int d = 0; d < 3; ++d) {
            next[1 + d] = (initial[1 + d] + weight * b[d] + w * (pb[d] + s * h[d])) / denom;
        }
        angularTerms(closure, b, b2, [&](int const f, double const r, double const higher) {
            next[f] = (initial[f] + weight * r + w * (higher + s * state[f])) / denom;
        });
        // Even a moderate diagonal can halve a shear smaller than one
        // ulp of E. Test the initial change against each moment's own
        // scale to preserve stationary states up to conversion roundoff.
        constexpr double tolerance = 8 * std::numeric_limits<double>::epsilon();
        bool const stiff = std::max(w, k) > 1;
        bool resolved = false;
        double change = 0;
        for (std::size_t j = 0; j < u.size(); ++j) {
            double const diff = std::abs(next[j] - state[j]);
            change = std::max(change, diff);
            if (iteration == 1 && diff > tolerance * std::abs(state[j])) {
                resolved = true;
            }
        }
        if (iteration == 1 && (resolved || (stiff && change != 0))) {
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
        if (change <= 2e-13 * std::min(state[0], heat) ||
            (change <= roundoff &&
                std::abs(heat - (available + work + (initial[0] - state[0]))) <= 1e-10 * heat)) {
            if (!updatedGas) {
                if (stiff) {
                    // The implicit stage equation gives dt*S = U - predictor.
                    // Re-evaluating S would amplify residuals by optical depth.
                    for (std::size_t j = 0; j < u.size(); ++j) {
                        result[j] = (state[j] - initial[j]) * radUnit / dt;
                    }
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
            (*updatedGas)[3] += gasUnit * (initial[0] - state[0]);
            for (std::size_t j = 0; j < u.size(); ++j) {
                if (state[j] != initial[j]) {
                    result[j] = state[j] * radUnit;
                }
            }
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

int solveImplicitM2(M2& u, std::array<double, 4>& gas, double const rho, double const mu,
    Opacities const opacity, double const gamma, double const dt, double* tau,
    double const clight_rsla, bool const slab) {
    return exchangeMoments(u, gas, rho, mu, opacity, gamma, dt, tau, clight_rsla, slab, u, &gas);
}

M2 m2StageRate(M2 const& u, std::array<double, 4> const& gas, double const rho, double const mu,
    Opacities const opacity, double const gamma, double const diagonalDt, double const clight_rsla,
    bool const slab) {
    M2 rate{};
    exchangeMoments(
        u, gas, rho, mu, opacity, gamma, diagonalDt, nullptr, clight_rsla, slab, rate, nullptr);
    return rate;
}

int solveImplicitM3(M3& u, std::array<double, 4>& gas, double const rho, double const mu,
    Opacities const opacity, double const gamma, double const dt, double* tau,
    double const clight_rsla, bool const slab) {
    return exchangeMoments(u, gas, rho, mu, opacity, gamma, dt, tau, clight_rsla, slab, u, &gas);
}

M3 m3StageRate(M3 const& u, std::array<double, 4> const& gas, double const rho, double const mu,
    Opacities const opacity, double const gamma, double const diagonalDt, double const clight_rsla,
    bool const slab) {
    M3 rate{};
    exchangeMoments(
        u, gas, rho, mu, opacity, gamma, diagonalDt, nullptr, clight_rsla, slab, rate, nullptr);
    return rate;
}

}    // namespace radiation
