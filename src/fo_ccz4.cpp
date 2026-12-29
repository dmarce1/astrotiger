#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <stdexcept>

#include "fo_ccz4.hpp"
#include "fo_ccz4_constraints.hpp"
#include "fo_ccz4_metric.hpp"
#include "fo_ccz4_speed.hpp"

namespace fo_ccz4 {
namespace {

using Vector = std::array<double, 3>;
using Matrix = std::array<Vector, 3>;
using Tensor = std::array<Matrix, 3>;

// Eqs. (14)-(28). Contract the connection derivatives directly into Ricci
// and dGamma to avoid storing either rank-four tensor. On faces only the
// derivative terms survive, evaluated with the 11 metric and gauge variables.
template <bool full>
struct Geometry : Metric {
    Tensor conformal{}, physical{}; // [upper][lower][lower]
    Vector gamma{}, z{}, twiceZup{}; // Zup here raised with the conformal metric
    Matrix ricci{}, dGamma{}; // dGamma[k][m] = derivative k of contracted Gamma tilde m

    Geometry(State const &u, Gradient const &du) : Metric(u) {
        Vector pUp{};
        if constexpr (full) {
            for (int m = 0; m < 3; ++m) {
                for (int l = 0; l < 3; ++l) {
                    pUp[m] += inv[m][l] * u[P + l];
                }
                for (int i = 0; i < 3; ++i) {
                    for (int j = i; j < 3; ++j) {
                        double t = 0;
                        for (int l = 0; l < 3; ++l) {
                            t += inv[m][l] * (u[D(i, j, l)] + u[D(j, i, l)] - u[D(l, i, j)]);
                        }
                        conformal[m][i][j] = conformal[m][j][i] = t;
                        gamma[m] += (i == j ? 1 : 2) * inv[i][j] * t;
                        physical[m][i][j] = physical[m][j][i] = t + g[i][j] * pUp[m]
                            - (m == i ? u[P + j] : 0) - (m == j ? u[P + i] : 0);
                    }
                }
                twiceZup[m] = u[gammaHat + m] - gamma[m];
            }
            for (int i = 0; i < 3; ++i) {
                for (int l = 0; l < 3; ++l) {
                    z[i] += 0.5 * g[i][l] * twiceZup[l];
                }
            }
        }

        auto const dp = [&](int k, int i) { return 0.5 * (du[k][P + i] + du[i][P + k]); };
        auto const dd = [&](int k, int l, int i, int j) {
            return 0.5 * (du[k][D(l, i, j)] + du[l][D(k, i, j)]);
        };
        for (int k = 0; k < 3; ++k) {
            Matrix raisedD{};
            if constexpr (full) {
                raisedD = raiseBoth(u, D(k, 0, 0));
            }
            Vector dPup{};
            for (int m = 0; m < 3; ++m) {
                for (int l = 0; l < 3; ++l) {
                    dPup[m] += inv[m][l] * dp(k, l);
                    if constexpr (full) {
                        dPup[m] -= 2 * raisedD[m][l] * u[P + l];
                    }
                }
            }
            for (int i = 0; i < 3; ++i) {
                for (int j = i; j < 3; ++j) {
                    Vector lower{};
                    for (int l = 0; l < 3; ++l) {
                        lower[l] = dd(k, i, j, l) + dd(k, j, i, l) - dd(k, l, i, j);
                        if constexpr (full) {
                            for (int n = 0; n < 3; ++n) {
                                lower[l] -= 2 * u[D(k, l, n)] * conformal[n][i][j];
                            }
                        }
                    }
                    for (int m = 0; m < 3; ++m) {
                        double t = 0;
                        for (int l = 0; l < 3; ++l) {
                            t += inv[m][l] * lower[l];
                        }
                        double contracted = inv[i][j] * t;
                        if constexpr (full) {
                            contracted -= 2 * raisedD[i][j] * conformal[m][i][j];
                            t += 2 * u[D(k, i, j)] * pUp[m];
                        }
                        dGamma[k][m] += (i == j ? 1 : 2) * contracted;
                        t += g[i][j] * dPup[m] - (m == i ? dp(k, j) : 0)
                            - (m == j ? dp(k, i) : 0);
                        // d_k Gamma^m_ij enters d_m Gamma^m_ij - d_j Gamma^m_im.
                        if (k == m) {
                            ricci[i][j] += t;
                            if (i != j) {
                                ricci[j][i] += t;
                            }
                        }
                        if (j == m) {
                            ricci[i][k] -= t;
                        }
                        if (i == m && i != j) {
                            ricci[j][k] -= t;
                        }
                    }
                }
            }
        }
        if constexpr (full) {
            for (int i = 0; i < 3; ++i) {
                for (int j = 0; j < 3; ++j) {
                    for (int m = 0; m < 3; ++m) {
                        for (int l = 0; l < 3; ++l) {
                            ricci[i][j] += physical[m][i][j] * physical[l][m][l]
                                - physical[m][i][l] * physical[l][j][m];
                        }
                    }
                }
            }
        }
    }
};

// Full volume derivative or the derivative-only part for a path quadrature node.
template <bool full>
State evaluate(State const &u, Gradient const &du, Parameters const &p) {
    Geometry<full> const h(u, du);
    auto const &g = h.g;
    auto const &inv = h.inv;
    double const alpha = std::exp(u[logAlpha]), phi2 = std::exp(2 * u[logPhi]);
    double const ag = p.harmonic ? alpha : 2; // alpha g(alpha)
    bool const shift = !p.frozenShift;
    State r{};
    auto const advect = [&](int field) {
        return u[beta] * du[0][field] + u[beta + 1] * du[1][field] + u[beta + 2] * du[2][field];
    };
    auto const db = [&](int k, int l, int i) {
        return 0.5 * (du[k][B(l, i)] + du[l][B(k, i)]);
    };

    Matrix raisedAt{};
    double trAt = 0, divBeta = 0, normAt = 0;
    Vector traceGradient{}, gradDiv{};
    if constexpr (full) {
        raisedAt = h.raiseBoth(u, at(0, 0));
        trAt = h.trace(u, at(0, 0));
        divBeta = u[B(0, 0)] + u[B(1, 1)] + u[B(2, 2)];
    }
    for (int k = 0; k < 3; ++k) {
        // T_k from Eq. (8), including the derivative of the inverse metric.
        traceGradient[k] = h.trace(du[k], at(0, 0));
        for (int i = 0; i < 3; ++i) {
            if (shift) {
                gradDiv[k] += db(k, i, i);
            }
            if constexpr (full) {
                normAt += u[at(k, i)] * raisedAt[k][i];
                for (int j = 0; j < 3; ++j) {
                    traceGradient[k] -= 2 * u[D(k, i, j)] * raisedAt[i][j];
                }
            }
        }
    }

    // (12a-d), including advection through the first-order auxiliary fields.
    double const slicing = u[K] - p.k0 - 2 * u[theta];
    if constexpr (full) {
        r[logAlpha] = -ag * slicing;
        r[logPhi] = (alpha * u[K] - divBeta) / 3;
        for (int i = 0; i < 3; ++i) {
            r[logAlpha] += u[beta + i] * u[A + i];
            r[logPhi] += u[beta + i] * u[P + i];
            if (shift) {
                r[beta + i] = p.f * u[driver + i];
                if (p.advectShift) {
                    for (int k = 0; k < 3; ++k) {
                        r[beta + i] += u[beta + k] * u[B(k, i)];
                    }
                }
            }
            for (int j = i; j < 3; ++j) {
                double rate = -2 * alpha * (u[at(i, j)] - g[i][j] * trAt / 3)
                    - g[i][j] * (2 * divBeta / 3 + p.invTau * (h.det - 1));
                for (int k = 0; k < 3; ++k) {
                    rate += 2 * u[beta + k] * u[D(k, i, j)] + g[k][i] * u[B(j, k)]
                        + g[k][j] * u[B(i, k)];
                }
                r[metric(i, j)] = rate;
            }
        }
    }

    // (12e-g): use the physical connection for both Hessian and Z derivative.
    Matrix dz{};
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            for (int l = 0; l < 3; ++l) {
                dz[i][j] += 0.5 * g[j][l] * (du[i][gammaHat + l] - h.dGamma[i][l]);
                if constexpr (full) {
                    dz[i][j] += u[D(i, j, l)] * h.twiceZup[l] - h.physical[l][i][j] * h.z[l];
                }
            }
        }
    }
    double curvature = 0, laplace = 0;
    for (int i = 0; i < 3; ++i) {
        for (int j = i; j < 3; ++j) {
            double const ricciZ = 0.5 * (h.ricci[i][j] + h.ricci[j][i]) + dz[i][j] + dz[j][i];
            double hessian = 0.5 * (du[i][A + j] + du[j][A + i]);
            if constexpr (full) {
                hessian += u[A + i] * u[A + j];
                for (int k = 0; k < 3; ++k) {
                    hessian -= h.physical[k][i][j] * u[A + k];
                }
            }
            double const weight = (i == j ? 1 : 2) * phi2 * inv[i][j];
            curvature += weight * ricciZ;
            laplace += weight * alpha * hessian;
            r[at(i, j)] = advect(at(i, j)) + phi2 * alpha * (ricciZ - hessian);
        }
    }
    double const trace = alpha * curvature - laplace;
    r[K] = advect(K) + trace;
    r[theta] = advect(theta) + 0.5 * alpha * p.e * p.e * curvature;
    if constexpr (full) {
        r[K] += alpha * (u[K] * (u[K] - 2 * u[theta]) - 3 * p.k1 * (1 + p.k2) * u[theta]);
        r[theta] += alpha * (0.5 * p.e * p.e * (2 * u[K] * u[K] / 3 - normAt)
            - u[theta] * (u[K] + p.k1 * (2 + p.k2)));
    }
    for (int i = 0; i < 3; ++i) {
        if constexpr (full) {
            r[theta] -= 0.5 * alpha * phi2 * h.twiceZup[i] * u[A + i];
        }
        for (int j = i; j < 3; ++j) {
            auto &rate = r[at(i, j)];
            rate -= g[i][j] * trace / 3;
            if constexpr (full) {
                rate += u[at(i, j)] * (alpha * (u[K] - 2 * u[theta]) - 2 * divBeta / 3)
                    - p.invTau * g[i][j] * trAt;
                for (int l = 0; l < 3; ++l) {
                    rate += u[at(l, i)] * u[B(j, l)] + u[at(l, j)] * u[B(i, l)];
                    for (int m = 0; m < 3; ++m) {
                        rate -= 2 * alpha * u[at(i, l)] * inv[l][m] * u[at(m, j)];
                    }
                }
            }
        }
    }

    // (12h-i). Keep the non-advective part for the shift driver.
    for (int i = 0; i < 3; ++i) {
        double rate = 0;
        if constexpr (full) {
            rate = 2 * divBeta / 3 * (h.gamma[i] + p.k3 * h.twiceZup[i])
                - alpha * p.k1 * h.twiceZup[i];
        }
        for (int k = 0; k < 3; ++k) {
            rate += 2 * alpha * inv[i][k] * (du[k][theta] - 2 * du[k][K] / 3);
            if (shift) {
                rate += inv[i][k] * (gradDiv[k] / 3 + 2 * alpha * traceGradient[k]);
                for (int l = 0; l < 3; ++l) {
                    rate += inv[k][l] * db(k, l, i);
                }
            }
            if constexpr (full) {
                rate -= (h.gamma[k] + p.k3 * h.twiceZup[k]) * u[B(k, i)]
                    + 2 * alpha * (raisedAt[i][k] * (3 * u[P + k] + u[A + k])
                        + inv[i][k] * (u[theta] * u[A + k] + 2 * u[K] * h.z[k] / 3));
                for (int l = 0; l < 3; ++l) {
                    rate += 2 * alpha * h.conformal[i][k][l] * raisedAt[k][l];
                }
            }
        }
        r[gammaHat + i] = advect(gammaHat + i) + rate;
        if (shift) {
            // The simplified driver uses the entire GammaHat time derivative.
            r[driver + i] = p.advectShift ? advect(driver + i) + rate : r[gammaHat + i];
            if constexpr (full) {
                r[driver + i] -= p.eta * u[driver + i];
            }
        }
    }

    // (12j-m). T_k in the D equation is essential even with frozen shift.
    for (int k = 0; k < 3; ++k) {
        double const t = shift ? traceGradient[k] : 0;
        r[A + k] = advect(A + k) - ag * (du[k][K] - 2 * du[k][theta] + t);
        r[P + k] = advect(P + k) + (alpha * (du[k][K] + t) - gradDiv[k]) / 3;
        if constexpr (full) {
            if (p.harmonic) {
                r[A + k] -= alpha * u[A + k] * slicing;
            }
            r[P + k] += alpha * u[A + k] * u[K] / 3;
            for (int l = 0; l < 3; ++l) {
                r[A + k] += u[B(k, l)] * u[A + l];
                r[P + k] += u[B(k, l)] * u[P + l];
            }
        }
        if (shift && !p.advectShift) {
            // Sec. IV.D: d_t beta^i = f b^i, so d_t B_k^i = f d_k b^i.
            for (int i = 0; i < 3; ++i) {
                r[B(k, i)] = p.f * du[k][driver + i];
            }
        } else if (shift) {
            Vector curl{};
            for (int j = 0; j < 3; ++j) {
                curl[j] = du[k][P + j] - du[j][P + k];
                for (int n = 0; n < 3; ++n) {
                    for (int l = 0; l < 3; ++l) {
                        curl[j] -= inv[n][l] * (du[k][D(l, j, n)] - du[l][D(k, j, n)]);
                    }
                }
            }
            for (int i = 0; i < 3; ++i) {
                auto &rate = r[B(k, i)];
                rate = advect(B(k, i)) + p.f * du[k][driver + i];
                for (int j = 0; j < 3; ++j) {
                    rate += alpha * alpha * p.mu * inv[i][j] * curl[j];
                    if constexpr (full) {
                        rate += u[B(k, j)] * u[B(j, i)];
                    }
                }
            }
        }
        for (int i = 0; i < 3; ++i) {
            for (int j = i; j < 3; ++j) {
                auto &rate = r[D(k, i, j)];
                rate = advect(D(k, i, j)) - alpha * du[k][at(i, j)]
                    + g[i][j] * (alpha * traceGradient[k] - gradDiv[k]) / 3;
                if constexpr (full) {
                    rate -= 2 * divBeta * u[D(k, i, j)] / 3
                        + alpha * u[A + k] * (u[at(i, j)] - g[i][j] * trAt / 3);
                }
                for (int l = 0; l < 3; ++l) {
                    if (shift) {
                        rate += 0.5 * (g[l][i] * db(k, j, l) + g[l][j] * db(k, i, l));
                    }
                    if constexpr (full) {
                        rate += u[B(k, l)] * u[D(l, i, j)] + u[B(j, l)] * u[D(k, l, i)]
                            + u[B(i, l)] * u[D(k, l, j)];
                    }
                }
            }
        }
    }
    return r;
}

void checkAxis(int axis) {
    if (axis < 0 || axis >= 3) {
        throw std::out_of_range("FO-CCZ4 axis must be 0, 1 or 2");
    }
}

} // namespace

void Parameters::validate() const {
    for (double value : {k1, k2, k3, eta, f, mu, e, invTau, k0}) {
        if (!std::isfinite(value)) {
            throw std::invalid_argument("Nonfinite FO-CCZ4 parameter");
        }
    }
    if (e <= 0 || invTau < 0 || k1 < 0 || eta < 0 || (!frozenShift && (mu <= 0 || f <= 0))) {
        throw std::invalid_argument("FO-CCZ4 needs positive speeds and nonnegative damping");
    }
}

State fromAdm(AdmData const &data) {
    if (!(data.lapse > 0 && std::isfinite(data.lapse))) {
        throw std::domain_error("FO-CCZ4 needs a positive finite lapse");
    }
    Metric const spatial(data.spatial);
    State u{};
    u[logAlpha] = std::log(data.lapse);
    u[logPhi] = -std::log(spatial.det) / 6;
    double const phi2 = std::exp(2 * u[logPhi]);
    u[K] = spatial.trace(data.extrinsic, 0);
    for (int f = 0; f < 6; ++f) {
        u[f] = phi2 * data.spatial[f];
        u[firstPde + f] = phi2 * data.extrinsic[f] - u[f] * u[K] / 3;
    }
    for (int k = 0; k < 3; ++k) {
        u[beta + k] = data.shift[k];
        u[A + k] = data.dLapse[k] / data.lapse;
        u[P + k] = -spatial.trace(data.dSpatial[k], 0) / 6;
        for (int i = 0; i < 3; ++i) {
            u[B(k, i)] = data.dShift[k][i];
        }
        for (int f = 0; f < 6; ++f) {
            u[D(k, 0, 0) + f] = 0.5 * phi2 * data.dSpatial[k][f] + u[P + k] * u[f];
        }
    }
    // Contract the first-kind conformal connection before raising its free index.
    double const scale = 1 / (phi2 * phi2);
    for (int l = 0; l < 3; ++l) {
        double lower = 0;
        for (int j = 0; j < 3; ++j) {
            for (int k = 0; k < 3; ++k) {
                lower += spatial.inv[j][k] * (2 * u[D(j, k, l)] - u[D(l, j, k)]);
            }
        }
        for (int i = 0; i < 3; ++i) {
            u[gammaHat + i] += scale * spatial.inv[i][l] * lower;
        }
    }
    return u;
}

void project(State &u) {
    Metric const h(u);
    // Removing the trace is invariant under constant rescaling of g.
    for (int start : {at(0, 0), D(0, 0, 0), D(1, 0, 0), D(2, 0, 0)}) {
        double const tr = h.trace(u, start) / 3;
        for (int i = 0; i < 6; ++i) {
            u[start + i] -= tr * u[i];
        }
    }
    double const scale = 1 / std::cbrt(h.det);
    for (int i = 0; i < 6; ++i) {
        u[i] *= scale;
    }
}

static Constraints geometricConstraints(State const &u, Gradient const &du) {
    Geometry<true> const h(u, du);
    auto const raised = h.raiseBoth(u, at(0, 0));
    double const phi2 = std::exp(2 * u[logPhi]);
    Constraints result{};
    result.hamiltonian = 2 * u[K] * u[K] / 3;
    for (int i = 0; i < 3; ++i) {
        result.momentum[i] = -2 * du[i][K] / 3;
        for (int j = 0; j < 3; ++j) {
            result.hamiltonian += phi2 * h.inv[i][j] * h.ricci[i][j] - raised[i][j] * u[at(i, j)];
            // Physical divergence of phi^(-2) A tilde, plus the K terms.
            for (int l = 0; l < 3; ++l) {
                double covariant = du[l][at(i, j)] - 2 * u[P + l] * u[at(i, j)];
                for (int m = 0; m < 3; ++m) {
                    covariant -= h.physical[m][l][i] * u[at(m, j)]
                        + h.physical[m][l][j] * u[at(i, m)];
                }
                result.momentum[i] += h.inv[j][l] * covariant;
            }
        }
    }
    return result;
}

// H and M have two inverse powers of length. In the extreme tail, change
// length units before taking any products, including those inside Ricci.
// This also allows a vacuum residual larger than double to cancel matter.
static Constraints scaledConstraints(State u, Gradient du, double energy, Vector const &momentum) {
    using std::numbers::pi;
    for (int f = firstPde; f < int(u.size()); ++f) {
        u[f] /= 16;
        for (auto &d : du) {
            d[f] /= 256;
        }
    }
    auto r = geometricConstraints(u, du);
    r.hamiltonian = 256 * (r.hamiltonian - 16 * pi * (energy / 256));
    for (int i = 0; i < 3; ++i) {
        r.momentum[i] = 256 * (r.momentum[i] - 8 * pi * (momentum[i] / 256));
    }
    return r;
}

Constraints detail::matterConstraints(State const &u, Gradient const &du, double energy,
    Vector const &momentum) {
    using std::numbers::pi;
    if (energy >= 0x1p1016 || std::abs(u[K]) >= 0x1p511) [[unlikely]] {
        return scaledConstraints(u, du, energy, momentum);
    }
    for (int i = 0; i < 3; ++i) {
        if (std::abs(momentum[i]) >= 0x1p1016 || std::abs(du[i][K]) >= 0x1p1022) [[unlikely]] {
            return scaledConstraints(u, du, energy, momentum);
        }
    }
    auto r = geometricConstraints(u, du);
    r.hamiltonian -= 16 * pi * energy;
    for (int i = 0; i < 3; ++i) {
        r.momentum[i] -= 8 * pi * momentum[i];
    }
    return r;
}

Constraints constraints(State const &u, Gradient const &du) {
    return detail::matterConstraints(u, du, 0., {});
}

State rhs(State const &u, Gradient const &du, Parameters const &p) {
    return evaluate<true>(u, du, p);
}

State normalProduct(State const &u, State const &jump, int axis, Parameters const &p) {
    checkAxis(axis);
    Gradient du{};
    du[axis] = jump;
    State product = evaluate<false>(u, du, p);
    for (std::size_t i = firstPde; i < product.size(); ++i) {
        product[i] = -product[i];
    }
    return product;
}

double maxSpeed(State const &u, int axis, Parameters const &p) {
    checkAxis(axis);
    double const speed = detail::characteristicSpeed(u, p);
    return detail::axisSpeed(u, Metric(u), speed, axis);
}

Fluctuations fluctuations(State const &left, State const &right, int axis, Parameters const &p,
    Viscosity viscosity) {
    checkAxis(axis);
    // Eqs. (35)-(40), midpoint quadrature on a straight path. The principal
    // matrices depend only on the first 11 fields, with zero principal columns.
    State midpoint{}, jump{};
    for (int i = 0; i < firstPde; ++i) {
        midpoint[i] = 0.5 * (left[i] + right[i]);
    }
    for (std::size_t i = firstPde; i < jump.size(); ++i) {
        jump[i] = right[i] - left[i];
    }
    auto const product = normalProduct(midpoint, jump, axis, p);
    double const speed = std::max(maxSpeed(left, axis, p), maxSpeed(right, axis, p));
    Fluctuations result{};
    if (viscosity == Viscosity::rusanov) {
        // Eq. (37) diffuses the 11 local fields too, unlike Eq. (40).
        for (int i = 0; i < firstPde; ++i) {
            result.right[i] = 0.5 * speed * (right[i] - left[i]);
            result.left[i] = -result.right[i];
        }
    }
    for (std::size_t i = firstPde; i < jump.size(); ++i) {
        if (p.frozenShift && ((i >= driver && i < A) || (i >= B(0, 0) && i < D(0, 0, 0)))) {
            continue;
        }
        result.left[i] = 0.5 * (product[i] - speed * jump[i]);
        result.right[i] = 0.5 * (product[i] + speed * jump[i]);
    }
    return result;
}

} // namespace fo_ccz4
