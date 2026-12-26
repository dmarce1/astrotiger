// Isolated 3D Euler-Poisson evolution on cubic LGL elements.
#pragma once

#include <algorithm>
#include <array>
#ifdef ASTROTIGER_NODAL_TIMING
#include <chrono>
#endif
#include <cmath>
#include <cstddef>
#ifdef ASTROTIGER_STELLAR_LIMITER_AUDIT
#include <functional>
#endif
#include <limits>
#include <optional>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include "nodal_gravity.hpp"
#include "nodal_hydro.hpp"
#include "options.hpp"
#include "stellar_profile.hpp"

namespace nodal::stellar {

using U = EulerState<double, 3>;
using V = std::array<double, 3>;
using I = std::array<int, 3>;
using Line = nodal::detail::Line<4>;
using HLLC = nodal::detail::FluxCorrection<3, 4, nodal::DensityBounds::sensor, RiemannSolver::hllc>;
using LLF = nodal::detail::FluxCorrection<3, 4>;
using Values = std::vector<double>;
using Gas = std::vector<U>;
constexpr int rho = 3, E = 4, tau = 5, N = 64;
constexpr double gammaGas = U::kGamma, gm = U::kGammaMinusOne;
constexpr I stride{16, 4, 1};
inline double norm2(auto const &a) {
    return a[0] * a[0] + a[1] * a[1] + a[2] * a[2];
}
inline double power32(double y) {
    return y * std::sqrt(y);
}
// A subnormal density can have a finite velocity but no representable
// reciprocal. Preserve the normal arithmetic for all other states.
inline double internalEnergy(U const &u) {
    if (u[rho] >= std::numeric_limits<double>::min())
        return u.energyResidual(1 / u[rho]);
    U const q = 0x1p64 * u;
    return 0x1p-64 * q.energyResidual(1 / q[rho]);
}
inline double pressure(U const &u) {
    return u[rho] > 0 ? gm * internalEnergy(u) : 0;
}
inline double waves(U const &u, int a) {
    return u[rho] > 0 ? std::abs(u[a] / u[rho]) + std::sqrt(gammaGas * pressure(u) / u[rho]) : 0;
}
inline U gas(double h) {
    U u{};
    if (h > 0) {
        u[rho] = power32(h);
        u[E] = u[rho] * h / gammaGas;
        u[tau] = U::entropyTracer(u[E]);
    }
    return u;
}
using Impulse = std::array<long double, 3>;
inline long double magnitude(Impulse const &x) {
    return std::sqrt(x[0] * x[0] + x[1] * x[1] + x[2] * x[2]);
}
template <class A, class B>
inline auto cross(A const &x, B const &y) {
    return std::array{
        x[1] * y[2] - x[2] * y[1], x[2] * y[0] - x[0] * y[2], x[0] * y[1] - x[1] * y[0]};
}
inline void addMoment(Impulse &sum, V const &x, Impulse const &p) {
    auto const moment = cross(x, p);
    for (int a = 0; a < 3; ++a)
        sum[a] += moment[a];
}

// Heat-weighted spatial moments. Accumulate all ten scalars in the
// existing momentum reduction. The tensor is symmetric.
struct RotationFit {
    using Tensor = std::array<Impulse, 3>;
    Impulse first{};
    Tensor second{};
    void add(V const &x, long double weight) {
        for (int i = 0; i < 3; ++i) {
            long double const z = weight * x[i];
            first[i] += z;
            for (int j = 0; j <= i; ++j)
                second[i][j] += z * x[j];
        }
    }
    // Symmetric pivoting leaves unconstrained rotations at zero.
    // Check the original equations, including any dependent rows.
    static Impulse solve(Tensor const &inertia, Impulse rhs, long double scale, long double raw) {
        auto j = inertia;
        auto const target = rhs;
        I order{0, 1, 2};
        long double const largest = std::max({j[0][0], j[1][1], j[2][2]});
        constexpr long double tol = 2048 * std::numeric_limits<long double>::epsilon();
        int rank = 0;
        for (int k = 0; k < 3; ++k) {
            for (int i = k + 1; i < 3; ++i)
                if (j[order[i]][order[i]] > j[order[k]][order[k]])
                    std::swap(order[k], order[i]);
            int const a = order[k];
            // A single off-center support can leave tiny positive diagonal entries
            // when the centroid term cancels the entire raw moment.
            if (j[a][a] <= tol * std::max(raw, largest))
                break;
            ++rank;
            for (int i = k + 1; i < 3; ++i) {
                int const b = order[i];
                long double const f = j[b][a] / j[a][a];
                rhs[b] -= f * rhs[a];
                for (int l = k + 1; l < 3; ++l)
                    j[b][order[l]] -= f * j[a][order[l]];
            }
        }
        Impulse z{}, residual = target;
        for (int k = rank - 1; k >= 0; --k) {
            int const a = order[k];
            for (int l = k + 1; l < rank; ++l)
                rhs[a] -= j[a][order[l]] * z[order[l]];
            z[a] = rhs[a] / j[a][a];
        }
        for (int i = 0; i < 3; ++i)
            for (int k = 0; k < 3; ++k)
                residual[i] -= inertia[i][k] * z[k];
        if (!(magnitude(residual) <= tol * (scale + largest * magnitude(z))))
            throw std::domain_error("infeasible angular impulse");
        return z;
    }
    Impulse fit(long double capacity, Impulse const &force, Impulse torque, V &center) const {
        Impulse c{};
        Tensor j{};
        for (int i = 0; i < 3; ++i) {
            c[i] = first[i] / capacity;
            center[i] = double(c[i]);
        }
        for (int i = 0; i < 3; ++i) {
            long double const diag = second[i][i] - first[i] * c[i];
            for (int k = 0; k < 3; ++k)
                if (i != k)
                    j[k][k] += std::max(0.L, diag);
            for (int k = 0; k < i; ++k)
                j[i][k] = j[k][i] = first[i] * c[k] - second[i][k];
        }
        auto const shift = cross(c, force);
        long double const scale = magnitude(shift) + magnitude(torque);
        for (int i = 0; i < 3; ++i)
            torque[i] = shift[i] - torque[i];
        return solve(j, torque, scale, second[0][0] + second[1][1] + second[2][2]);
    }
};
struct State {
    // The rotating frame must follow the RK stage, including a retried half step.
    double time = 0.;
    // Integrated physical impulse leaving the box. Mix with the gas in RK.
    Impulse escaped{}, escapedL{};
    long double escapedMass = 0, escapedEnergy = 0;
    void escape(U const &flux, double potential, double areaTime) {
        escapedMass += areaTime * flux[rho];
        escapedEnergy += areaTime * (flux[E] + potential * flux[rho]);
    }
    Gas u;
    Values phi;
    std::vector<V> g;
    explicit State(int n)
      : u(n)
      , phi(n)
      , g(n) {}

    void requireSize(std::size_t n) const {
        if (u.size() != n || phi.size() != n || g.size() != n)
            throw std::invalid_argument("Stellar state and mesh sizes differ");
    }
};
struct Shape {
    double w;
    V x;
};
struct Geometry {
    int M, cells, n;
    double h;
    I step;
    std::vector<Shape> geo;
    int center;

    static int volume(int side) {
        if (side < 2 || side % 2 || side > std::numeric_limits<int>::max() / N / side / side)
            throw std::invalid_argument("Expected an even stellar grid width with addressable nodes");
        return side * side * side;
    }
    Geometry(int side, double length)
      : M(side)
      , cells(volume(M))
      , n(cells * N)
      , h(length / M)
      , step{M * M, M, 1}
      , geo(n)
      , center((M / 2) * (step[0] + step[1] + 1) * N) {
        for (int i = 0; i < n; ++i) {
            auto &q = geo[i];
            q.w = 1;
            for (int a = 0; a < 3; ++a) {
                int const j = (i / N) / step[a] % M, k = (i % N) / stride[a] % 4;
                double const u = 1.5 * (1 + Line::nodes[k]);
                q.x[a] = h * (j - M / 2 + u / 3);
                q.w *= 0.5 * h * Line::weights[k];
            }
        }
    }
    int neighbor(int b, int a, int sign) const {
        int const j = b / step[a] % M + sign;
        return j < 0 || j >= M ? -1 : b + sign * step[a];
    }
};

struct IsolatedMesh : Geometry {
    nodal::IsolatedGravity gravity;
    bool outsideExpansion = false;
    IsolatedMesh(int side, double length, double gravitationalConstant, int cycles = 24,
        bool simdSmoother = true, HermiteOptions hermite = {})
      : Geometry(side, length)
      , gravity(side, length, gravitationalConstant, cycles, simdSmoother, hermite) {}

    template <bool force = true>
    void field(State &s) {
        s.requireSize(n);
        auto const density = [&](std::size_t i) { return s.u[i][rho]; };
        if constexpr (force)
            outsideExpansion |= gravity.solve(density, s.phi, s.g).outsideExpansion;
        else
            outsideExpansion |= gravity.solve(density, s.phi).outsideExpansion;
    }
};

// Lift an isentrope to a common potential. No division by a dry state.
inline U lift(U const &u, double rise) {
    if (rise <= 0 || !u[rho])
        return u;
    double const z = 1 - rise * gm * u[rho] / (gammaGas * pressure(u));
    if (z <= 0)
        return {};
    U v = u;
    v[E] -= (1 - z) * internalEnergy(u);
    v *= power32(z);
    return v;
}
// Exact single rarefaction at x/t = 0 when one side of HLLC is vacuum.
inline U fan(U const &u, int a, int sign) {
    double const un = sign * u[a] / u[rho], c = std::sqrt(gammaGas * pressure(u) / u[rho]);
    if (un >= c)
        return u.flux(a);
    if (gm * un + 2 * c <= 0)
        return {};
    double const sonic = (gm * un + 2 * c) / (gammaGas + 1), q = sonic / c;
    U v = u;
    v[a] = sign * sonic * u[rho];
    // Form velocity before squaring. A vacuum fan can carry resolved
    // kinetic energy even when the squared momentum underflows.
    v[E] = internalEnergy(u) * q * q;
    for (int d = 0; d < 3; ++d)
        v[E] += 0.5 * (v[d] / v[rho]) * v[d];
    // Scale after the flux if the fan would lose a representable reciprocal.
    double const factor = q * q * q;
    if (v[rho] * factor < std::numeric_limits<double>::min())
        return factor * v.flux(a);
    v *= factor;
    return v.flux(a);
}
// A steep hydrostatic pressure gradient and equal normal velocities
// make the compression switch sensitive to the last bit of the velocity.
// Use the same decision on each side of a flux subtraction.
using Face = EulerState<double, 3, RiemannSolver::hllc>;
inline Face::NormalShock normalShock(U const &l, U const &r, int a) {
    return {l[rho] > 0 && r[rho] > 0 && l[a] / l[rho] > r[a] / r[rho] &&
        strongPressureJump(pressure(l), pressure(r))};
}
inline U hllcFlux(U const &l, U const &r, int a, Face::NormalShock shock) {
    return solveRiemannProblem(Face(l), Face(r), a, shock);
}
inline U solveFace(U const &l, U const &r, int a, bool hllc, std::optional<Face::NormalShock> shock) {
    if (!l[rho] && !r[rho])
        return {};
    if (l[rho] && r[rho] && hllc && shock)
        return hllcFlux(l, r, a, *shock);
    if (l[rho] && r[rho])
        return hllc ? HLLC::lowFlux(l, r, a) : LLF::lowFlux(l, r, a);
    U const &u = l[rho] ? l : r;
    int const sign = l[rho] ? 1 : -1;
    return hllc ? fan(u, a, sign) : 0.5 * (u.flux(a) + (sign * waves(u, a)) * u);
}
inline U riemann(U const &l, U const &r, int a, bool hllc, std::optional<Face::NormalShock> shock = {}) {
    // Lifting can make a positive trace too small for 1/rho. Both
    // ideal-gas fluxes are homogeneous. Normalize by an exact power of
    // two and undo it on the flux, retaining the dilute state.
    auto const tiny = [](double r) { return r > 0 && r < std::numeric_limits<double>::min(); };
    if (tiny(l[rho]) || tiny(r[rho]))
        return 0x1p-64 * solveFace(0x1p64 * l, 0x1p64 * r, a, hllc, shock);
    return solveFace(l, r, a, hllc, shock);
}
inline U scatter(U f, double phi) {
    f[E] -= phi * f[rho];
    return f;
}
inline void check(U const &u, char const *where) {
    if (u[rho] == 0) {
        if (u == U{})
            return;
    } else if (u[rho] > 0 && u[tau] > 0 && std::isfinite(u[E]) && std::isfinite(u[rho]) &&
        std::isfinite(u[tau]) && internalEnergy(u) > 0)
        return;
    throw std::domain_error(where);
}
// The potential is fixed for this stage. Only gas energy may change.
// The optional face exchange runs only on a locally infeasible budget.
enum class HeatPhase { predictor, work, mixing };
struct InsufficientHeat : std::domain_error {
    HeatPhase phase;
    explicit InsufficientHeat(HeatPhase p)
      : std::domain_error("insufficient thermal energy")
      , phase(p) {}
};
enum class EnergyPolicy { original, quadratic, positive };
struct EnergyAudit {
    long long blocks = 0, deficits = 0, nonpositive = 0;
    long double moved = 0, imbalance = 0;
    long long exchanges = 0, rejected = 0;
    long double shared = 0, unmatched = 0;
    double minThermal = std::numeric_limits<double>::infinity();
    double minFraction = 1, maxDeficitDensity = 0;
};
// A stage that changes only energy can share heat with the six face
// neighbors. Delay this until all candidate states and reserves exist,
// including when the RK output aliases the second input.
struct HeatExchange {
    struct Request {
        int base;
        long double balance;
    };
    Values *reserve;
    std::vector<Request> pending;
    explicit HeatExchange(Values *scratch)
      : reserve(scratch) {}

    void settle(Geometry const &m, Gas &gas, EnergyAudit &audit, HeatPhase phase) const {
        for (auto const &request : pending) {
            long double const debt = request.balance;
            auto visit = [&](auto f) {
                for (int a = 0; a < 3; ++a)
                    for (int sign : {-1, 1}) {
                        int const b = m.neighbor(request.base / N, a, sign);
                        if (b < 0)
                            continue;
                        for (int i = b * N; i < (b + 1) * N; ++i)
                            if (gas[i][rho])
                                f(gas[i], (*reserve)[i], m.geo[i].w);
                    }
            };
            // Consume only slack left after local repairs and earlier requests.
            // For surplus from a dry element, cap heating to 10% of current heat.
            auto slack = [&](U const &u, double lower) -> long double {
                return debt > 0 ? static_cast<long double>(u[E]) - lower :
                                  0.1L * internalEnergy(u);
            };
            long double room = 0;
            visit([&](U const &u, double lower, long double w) { room += w * slack(u, lower); });
            if (!(room >= std::abs(debt)) || !std::isfinite(room))
                throw InsufficientHeat{phase};
            long double const fraction = debt / room;
            long double residual = debt;
            auto record = [&](U const &u) {
                check(u, "neighbor heat exchange");
                double const heat = internalEnergy(u);
                audit.minThermal = std::min(audit.minThermal, heat);
                audit.minFraction = std::min(audit.minFraction, heat / u[E]);
            };
            visit([&](U &u, double lower, long double w) {
                double const old = u[E];
                u[E] = std::max(lower, double(old - fraction * slack(u, lower)));
                residual += w * (static_cast<long double>(u[E]) - old);
                record(u);
            });
            // Roundoff in a dense donor may exceed the entire request.
            // Try to settle the remainder on a single, better resolved node.
            U *best = nullptr;
            long double error = std::abs(residual), change = 0;
            double value = 0;
            if (residual != 0)
                visit([&](U &u, double lower, long double w) {
                    double const trial = double(u[E] - residual / w);
                    if (trial < lower || trial > u[E] + 0.1 * internalEnergy(u))
                        return;
                    long double const delta = w * (static_cast<long double>(trial) - u[E]);
                    if (std::abs(residual + delta) < error) {
                        best = &u;
                        value = trial;
                        change = delta;
                        error = std::abs(residual + delta);
                    }
                });
            if (best) {
                (*best)[E] = value;
                residual += change;
                record(*best);
            }
            ++audit.exchanges;
            audit.shared += std::abs(debt);
            audit.unmatched += std::abs(residual);
            audit.imbalance += std::abs(residual);
        }
    }
};
struct InvalidPredictor : std::domain_error {
    InvalidPredictor()
      : std::domain_error("inadmissible predictor mass or tracer") {}
};
struct WorkBudget {
    std::array<double, N> floor;
    bool needed = false;
    // For the predictor the work from potential-energy transport is already
    // included in u. Use the advected tracer only to size a missing reserve.
    void propose(U &u, int j, double c, EnergyAudit &audit, bool predictor = false) {
        if (!std::isfinite(c))
            throw std::domain_error("invalid work correction");
        if (!u[rho]) {
            if (u != U{})
                throw std::domain_error("nonempty vacuum");
            floor[j] = 0;
            u[E] = c;
            needed |= c != 0;
            return;
        }
        if (predictor && (u[rho] <= 0 || u[tau] <= 0))
            throw InvalidPredictor{};
        if (!(u[rho] > 0 && u[tau] > 0 && std::isfinite(u[E]) && std::isfinite(u[rho]) &&
                std::isfinite(u[tau])))
            throw std::domain_error("invalid work input");
        double const before = internalEnergy(u);
        if (!std::isfinite(before))
            throw std::domain_error("invalid energy before correction");
        // Recover kinetic energy independently when the transported heat is
        // negative. Subtracting a large deficit can cancel the entire kinetic term.
        double kinetic = u[E] - before;
        if (!(before > 0)) {
            U q = u;
            q[E] = 0;
            kinetic = -internalEnergy(q);
        }
        // Match the 10% heat reserve of the DG limiter. Guard cancellation
        // without changing a valid, exceptionally cold state when c is zero.
        double const heat = before > 0 ? before : std::pow(u[tau], gammaGas);
        floor[j] =
            kinetic + std::max(0.1 * heat, 16 * std::numeric_limits<double>::epsilon() * kinetic);
        // A convex RK mix can lose its last thermal bit. Pay the smallest
        // representable reserve from the same conservative budget.
        if (floor[j] == kinetic)
            floor[j] = std::nextafter(kinetic, std::numeric_limits<double>::infinity());
        if (before > 0)
            floor[j] = std::min(floor[j], u[E]);
        if (!predictor)
            u[E] += c;
        if (!std::isfinite(u[E]) || !std::isfinite(floor[j]))
            throw std::domain_error("invalid energy target");
        if (u[E] < floor[j] || !(before > 0)) {
            needed = true;
            ++audit.deficits;
            audit.maxDeficitDensity = std::max(audit.maxDeficitDensity, u[rho]);
            audit.nonpositive += internalEnergy(u) <= 0;
        }
    }
    void finish(Geometry const &m, Gas &gas, int base, EnergyAudit &audit,
        HeatPhase phase = HeatPhase::predictor, HeatExchange *exchange = nullptr) const {
        bool const share = exchange && exchange->reserve;
        if (share)
            std::copy(floor.begin(), floor.end(), exchange->reserve->begin() + base);
        if (needed) {
            ++audit.blocks;
            long double need = 0, room = 0, mass = 0;
            for (int j = 0; j < N; ++j) {
                auto const &u = gas[base + j];
                long double const w = m.geo[base + j].w;
                long double const available = w * (static_cast<long double>(u[E]) - floor[j]);
                if (!u[rho] || available < 0)
                    need -= available;
                else
                    room += available;
                mass += w * u[rho];
            }
            bool const borrow = need > room || (need < 0 && !mass);
            if (borrow && !share)
                throw InsufficientHeat{phase};
            long double balance = 0, received = 0;
            for (int j = 0; j < N; ++j) {
                auto &u = gas[base + j];
                double const start = u[E];
                if (borrow)
                    u[E] = floor[j];
                else if (!u[rho])
                    u[E] = 0;
                else {
                    long double const margin =
                        std::max(0.L, static_cast<long double>(start) - floor[j]);
                    long double const cost = need < 0 ? need * u[rho] / mass :
                        room                          ? need * margin / room :
                                                        0;
                    u[E] = std::max(floor[j], double(std::max(floor[j], start) - cost));
                }
                long double const change =
                    (static_cast<long double>(u[E]) - start) * m.geo[base + j].w;
                balance += change;
                received += std::max(change, 0.L);
            }
            // If proportional debits round away, apply the remaining debit
            // where the rounded result leaves the smallest mismatch. Bound
            // any relative increase to avoid heating a trace of gas.
            if (balance != 0 && !borrow) {
                int best = -1;
                long double error = std::abs(balance), change = 0;
                double value = 0;
                for (int j = 0; j < N; ++j) {
                    auto const &u = gas[base + j];
                    if (!u[rho])
                        continue;
                    long double const w = m.geo[base + j].w;
                    double const trial = double(u[E] - balance / w);
                    if (trial < floor[j] || trial > 1.1 * u[E])
                        continue;
                    long double const delta = (static_cast<long double>(trial) - u[E]) * w;
                    if (std::abs(balance + delta) < error) {
                        error = std::abs(balance + delta);
                        best = j;
                        value = trial;
                        change = delta;
                    }
                }
                if (best >= 0) {
                    gas[base + best][E] = value;
                    balance += change;
                    received += std::max(change, 0.L);
                }
            }
            audit.moved += received;
            if (borrow && balance != 0)
                exchange->pending.push_back({base, balance});
            else
                audit.imbalance += std::abs(balance);
        }
        for (int j = 0; j < N; ++j) {
            auto const &u = gas[base + j];
            check(u, "limited work");
            if (!u[rho])
                continue;
            double const thermal = internalEnergy(u);
            audit.minThermal = std::min(audit.minThermal, thermal);
            audit.minFraction = std::min(audit.minFraction, thermal / u[E]);
        }
    }
};

struct MomentumAudit {
    long double peakDefect = 0, peakUsage = 0, peakTorque = 0;
    double minThermal = std::numeric_limits<double>::infinity(), minFraction = 1;
};
enum class Transport { original, local, pooled, directed };
struct TransportBudget {
    Impulse fv{}, dg{}, missing{}, right{}, left{}, wantRight{}, wantLeft{};
};
struct TransportAudit {
    Impulse before{}, dg{}, remaining{}, sent{};
    long double exchanged = 0;
    double peakShare = 0, minHeat = std::numeric_limits<double>::infinity();
};
struct Surface {
    V local{}, right{}, left{};
    int base;
};
struct Stats {
    std::size_t simdElements = 0;
    TransportAudit flux;
    MomentumAudit momentum;
    EnergyAudit work, mixing, transport;
    long long shortfalls = 0, fallbacks = 0, redistributions = 0;
    long double redistributed = 0;
    long long limitedSpeeds = 0, neighborTransfers = 0;
    long double returnedEnergy = 0, faceEnergy = 0, roundingEnergy = 0;
    long long faceReturns = 0, saturated = 0;
    long double residualHeat = 0;
    long double peakBindingCorrection = 0;
    double maxReserveCourant = 0, maxReserveSpecific = 0;
    double peakLimitedSpecific = 0;
    long long stages = 0, retries = 0, limited = 0, cuts = 0, interior = 0, surface = 0, active = 0;
};
struct Patch {
    int base;
    bool packed = false;
    std::array<U, HLLC::kInternalFaces> anti;
};
// A dry node cannot pay a negative incoming residual. Cancel the
// common outward mass flux using one factor on the full live flux.
// This keeps one conservative gas packet for both sides of the face.
inline void limitOutflow(U &flux, double outgoing) {
    if ((outgoing > 0 && flux[rho] > 0) || (outgoing < 0 && flux[rho] < 0)) {
        double const excess = flux[rho] - outgoing;
        flux *= std::max(0., excess / flux[rho]);
    }
}
// Galilean transform of a state or of the flux relative to a moving face.
template <class T>
inline T shiftNormal(T q, int axis, double speed) {
    q[E] += speed * (q[axis] + .5 * speed * q[rho]);
    q[axis] += speed * q[rho];
    return q;
}

// Nodal DG volume flux for uniform advection, divided by the drift speed.
// Only its mass component is needed. The donor supplies the other fields.
inline std::array<double, 3> advectiveDensity(Gas const &u, int first, int step) {
    std::array<double, 4> values;
    for (int j = 0; j < 4; ++j)
        values[j] = u[first + j * step][rho] - u[first][rho];
    auto const derivative = Line::strongDerivative(0, values);
    std::array<double, 3> result;
    double current = u[first][rho];
    for (int j = 0; j < 3; ++j) {
        current += Line::weights[j] * derivative[j];
        result[j] = current;
    }
    return result;
}

// A positive upwind packet on a *fixed* Cartesian subcell. The three faces
// are at cumulative LGL weights, not at the neighboring LGL nodes.
inline U driftPacket(U const &l, U const &r, double target, int j, double speed, double rise) {
    auto const &up = speed > 0 ? l : r;
    if (!up[rho])
        return {};
    double const face = j == 0 ? 1. / 12 : j == 1 ? .5 : 11. / 12;
    double const t = (2 * face - 1 - Line::nodes[j]) / (Line::nodes[j + 1] - Line::nodes[j]);
    double const cost = speed > 0 ? t * rise : -(1 - t) * rise;
    double const density = std::clamp(target, std::min(l[rho], r[rho]), std::max(l[rho], r[rho]));
    double const mass = std::min(density, lift(up, cost)[rho]);
    return (speed * (mass / up[rho])) * up;
}

struct FieldView {
    Gas const &u;
    Values const &phi;
    std::vector<V> const &g;
};

// The scalar control and SimdHydro share the same vacuum treatment,
// equilibrium reconstruction, gravitational work and conservative repairs.
template <class Mesh, class Kernel = void>
struct Evolution {
    Mesh &m;
    bool hllc, balanced, allFV;
    bool conserveMomentum = true, neighborHeat = false, conserveAngular = true;
    // Single-change controls for the standalone surface accuracy study.
    bool surfacePenalty = true, effectiveLift = true;
    bool simdSurface = !std::is_void_v<Kernel>;
    State const *reference = nullptr;
    V spin{};
    std::vector<unsigned char> modelSurface;
    V drift{};
    bool fitted = false;
    Gas moving;
    Impulse modelMomentum{};

    V arm(int i, double t) const {
        V x = m.geo[i].x;
        for (int d = 0; d < 3; ++d)
            x[d] -= t * drift[d];
        return x;
    }

    // Borrow the fixed profile for the lifetime of the evolution.
    void setReference(State const &&, V const &) = delete;
    void setReference(State const &model, V const &omega) {
        model.requireSize(m.n);
        reference = &model;
        spin = omega;
        fitted = false;
        drift = {};
        moving.clear();
        classify(model.u);
    }
    void classify(Gas const &gas) {
        modelSurface.resize(m.cells);
        for (int b = 0; b < m.cells; ++b) {
            double lo = std::numeric_limits<double>::max(), hi = 0;
            for (int i = b * N; i < (b + 1) * N; ++i) {
                lo = std::min(lo, gas[i][rho]);
                hi = std::max(hi, gas[i][rho]);
            }
            modelSurface[b] = lo <= .02 * hi;
        }
    }
    // The star starts centered on the origin. Rigid rotation vanishes there.
    // Average all eight coincident traces once. No prescribed boost or density
    // profile is needed, and a stationary model never seeds diffuse gas.
    void fitTranslation(State const &s) {
        fitted = true;
        Impulse momentum{};
        long double mass = 0;
        for (int corner = 0; corner < 8; ++corner) {
            int i = m.center;
            for (int a = 0; a < 3; ++a)
                if (corner & (1 << a))
                    i += 3 * stride[a] - N * m.step[a];
            auto const &u = s.u[i];
            mass += u[rho];
            for (int a = 0; a < 3; ++a)
                momentum[a] += u[a];
        }
        if (!mass || !reference->u[m.center][rho])
            return;
        for (int a = 0; a < 3; ++a)
            drift[a] = double(momentum[a] / mass);
        if (drift != V{})
            moving.resize(m.n);
    }

    // Reconstruct the rotating background at the stage center. Only the
    // Bernoulli level and the isentrope come from the recovered SCF model.
    // Use the live potential and gradient without a second Poisson solve.
    void track(State const &s) {
        if (!fitted)
            fitTranslation(s);
        if (moving.empty())
            return;
        auto const &c = reference->u[m.center];
        double const h0 = gammaGas * pressure(c) / (gm * c[rho]);
        double const level = h0 + reference->phi[m.center];
        double const ratio = c[tau] / c[rho];
        modelMomentum = {};
        for (int i = 0; i < m.n; ++i) {
            auto const v = cross(spin, arm(i, s.time));
            double const h = std::max(0., level - s.phi[i] + .5 * norm2(v));
            double const density = c[rho] * power32(h / h0);
            auto &u = moving[i];
            u[rho] = density;
            u[tau] = ratio * density;
            for (int d = 0; d < 3; ++d) {
                u[d] = density * v[d];
                if (density) {
                    if (std::abs(m.geo[i].x[d]) >= (m.M * m.h) / 2)
                        throw std::domain_error("moving model touches the box boundary");
                    modelMomentum[d] += m.geo[i].w * u[d];
                }
            }
            u[E] = density * (h / gammaGas + .5 * norm2(v));
        }
        classify(moving);
    }
    Transport transport = Transport::directed;
    std::vector<Surface> surface;
    EnergyPolicy policy = EnergyPolicy::positive;
    std::array<double, 4> invWidth;
    std::vector<Patch> patches;
    Values predicted;
    Stats stats;
#ifdef ASTROTIGER_STELLAR_LIMITER_AUDIT
    // Diagnostic builds only. Receive the same internal face and signed
    // correction in both kernels, before the independent positivity check.
    std::function<double(Patch const &, int, int, int, int, double, double)> densityAudit;
#endif
#ifdef ASTROTIGER_NODAL_TIMING
    // Count the work of rejected steps too. The physical statistics roll back.
    std::chrono::steady_clock::duration fieldTime{};
    std::size_t fieldSolves = 0;
#endif
    Evolution(Mesh &mesh, bool contact, bool wb, bool fv)
      : m(mesh)
      , hllc(contact)
      , balanced(wb)
      , allFV(fv)
      , predicted(m.n) {
        if (getOptions().hydro.dualEnergy.pressureSwitch != 0)
            throw std::invalid_argument(
                "Stellar equilibrium requires hydro.dualEnergy.pressureSwitch = 0");
        for (int j = 0; j < 4; j++)
            invWidth[j] = 2 / (m.h * Line::weights[j]);
        patches.reserve(m.cells / 10);
    }
    // A single local hydrostatic profile and cap per fully gas-filled element.
    void background(FieldView const &s, int base, std::array<U, N> &e) const {
        int a = base;
        for (int i = base + 1; i < base + N; i++)
            if (s.phi[i] > s.phi[a])
                a = i;
        U const &u = s.u[a];
        double const p = pressure(u), h = gammaGas * p / (gm * u[rho]),
                     t = U::entropyTracer(p / gm);
        double scale = 1;
        for (int j = 0; j < N; ++j) {
            int const i = base + j;
            double const z = 1 + (s.phi[a] - s.phi[i]) / h, y = power32(z);
            e[j][rho] = u[rho] * y;
            e[j][E] = (p / gm) * y * z;
            e[j][tau] = t * y;
            auto const &v = s.u[i];
            double const b = v[rho] * e[j][E], d = e[j][rho] * v[E];
            double const disc = (b - d) * (b - d) + 2 * e[j][rho] * e[j][E] * norm2(v);
            double const cap =
                2 * v[rho] * v.energyResidual(1 / v[rho]) / (b + d + std::sqrt(disc));
            scale = std::min({scale, cap, v[tau] / e[j][tau]});
        }
        for (auto &v : e)
            v *= scale;
    }
    // Allow for the smallest single RK weight (0.1) and rounding in the
    // mix with vacuum. Subnormal mixtures still use the scaled Riemann solve.
    static constexpr double mixDensity = (10 / std::numeric_limits<double>::max()) *
        (1 + 8 * std::numeric_limits<double>::epsilon());
    // Roll an inadmissible FV node back locally. The node with the largest
    // quadrature mass in the same element takes its signed increment. Move
    // E + Phi_old rho and include the displacement in the first-moment ledger.
    // Heat, force and torque are settled later against the actual update.
    void redistribute(State const &s, State &out, int base, int i, V &miss) {
        auto &bad = out.u[i];
        U const delta = bad - s.u[i];
        int best = -1;
        double mass = 0;
        for (int k = base; k < base + N; ++k) {
            auto const &v = out.u[k];
            double const weight = m.geo[k].w * v[rho];
            if (k != i && weight > mass && v[tau] > 0) {
                mass = weight;
                best = k;
            }
        }
        if (best >= 0) {
            U packet = (m.geo[i].w / m.geo[best].w) * delta;
            packet[E] += packet[rho] * (s.phi[i] - s.phi[best]);
            auto &v = out.u[best];
            // Test the actual rounded sums. Any heat debt is settled below.
            if (v[rho] + packet[rho] >= mixDensity && v[tau] + packet[tau] > 0) {
                v += packet;
                bad = s.u[i];
                double const amount = m.geo[i].w * delta[rho];
                for (int d = 0; d < 3; ++d)
                    miss[d] -= amount * (m.geo[best].x[d] - m.geo[i].x[d]);
                ++stats.redistributions;
                stats.redistributed += std::abs(amount);
                return;
            }
        }
        // An energy-only deficit can use the conservative heat budget.
        if (bad[rho] >= mixDensity && bad[tau] > 0 && std::isfinite(pressure(bad)))
            return;
        // Without a local receiver, move the entire signed predictor and
        // empty this node. Wait for all adjacent predictors before merging.
        pending.push_back({i, bad});
        bad = {};
    }
    struct Remainder {
        int i;
        U packet;
    };
    std::vector<Remainder> pending;
    // All local thermal budgets have settled. Only accept a complete
    // transfer if its recipient remains admissible. No new heat credit.
    void settleRemainders(State const &s, State &out, TransportBudget &sum) {
        for (auto const &[i, packet] : pending) {
            int best = -1;
            double mass = 0;
            U merged{};
            for (int d = 0; d < 3; ++d)
                for (int sign : {-1, 1}) {
                    int const b = m.neighbor(i / N, d, sign);
                    if (b < 0)
                        continue;
                    for (int k = N * b; k < N * (b + 1); ++k) {
                        double const weight = m.geo[k].w * out.u[k][rho];
                        if (weight <= mass)
                            continue;
                        U p = (m.geo[i].w / m.geo[k].w) * packet;
                        p[E] += p[rho] * (s.phi[i] - s.phi[k]);
                        p += out.u[k];
                        if (p[rho] >= mixDensity && p[tau] > 0 && pressure(p) > 0) {
                            best = k;
                            mass = weight;
                            merged = p;
                        }
                    }
                }
            if (best < 0)
                throw InvalidPredictor{};
            check(merged, "FV neighbor transfer");
            out.u[best] = merged;
            predicted[best] = merged[rho];
            double const amount = m.geo[i].w * packet[rho];
            for (int d = 0; d < 3; ++d) {
                double const diff = amount * (m.geo[best].x[d] - m.geo[i].x[d]);
                sum.missing[d] -= diff;
                sum.fv[d] -= diff;
            }
            ++stats.redistributions;
            stats.redistributed += std::abs(amount);
            ++stats.neighborTransfers;
            double const heat = internalEnergy(merged);
            stats.transport.minThermal = std::min(stats.transport.minThermal, heat);
            stats.transport.minFraction = std::min(stats.transport.minFraction, heat / merged[E]);
        }
    }
    FieldView gravityLive(State const &s) const {
        return {s.u, s.phi, s.g};
    }
    FieldView gravityModel(State const &s) const {
        auto const &source = reference && moving.empty() ? *reference : s;
        return {moving.empty() ? source.u : moving, source.phi, source.g};
    }
    bool gravityTransport() const {
        return transport != Transport::original;
    }

    // Packed DG elements always have neighbors. The penalty on two
    // surface elements is confined to the FV predictor.
    static U gravityFace(FieldView const &field, int l, int r, int axis) {
        return riemann(field.u[l], field.u[r], axis, true);
    }

    void finishPredictor(State &out, int base, HeatExchange &exchange) {
        WorkBudget budget;
        for (int i = base; i < base + N; ++i) {
            if (policy == EnergyPolicy::positive)
                budget.propose(out.u[i], i - base, 0, stats.transport, true);
            else
                check(out.u[i], "predictor");
            predicted[i] = out.u[i][rho];
        }
        if (policy == EnergyPolicy::positive)
            budget.finish(m, out.u, base, stats.transport, HeatPhase::predictor, &exchange);
    }

    // In dry and near-surface elements use FV with hydrostatic pressure
    // corrections on each side. The live state chooses the treatment every stage.
    void predictor(State const &s, State &out, int b, double dt, Impulse &boundary, Impulse &torque,
        TransportBudget &sum, HeatExchange &exchange) {
        int const base = N * b;
        STELLAR_REGION(classify);
        double lo = std::numeric_limits<double>::max(), hi = 0;
        for (int i = base; i < base + N; ++i) {
            lo = std::min(lo, s.u[i][rho]);
            hi = std::max(hi, s.u[i][rho]);
        }
        auto const model = gravityModel(s);
        auto const live = gravityLive(s);
        bool const dg = !allFV && lo > .02 * hi && !(reference && modelSurface[b]);
        if constexpr (!std::is_void_v<Kernel>) {
            // The scalar path records escape through any open exterior
            // face. Compact all other DG elements in lexicographic order.
            if (dg && b >= m.step[0] && b < m.cells - m.step[0] &&
                b / m.M % m.M != 0 && b / m.M % m.M != m.M - 1 &&
                b % m.M != 0 && b % m.M != m.M - 1) {
                ++stats.interior;
                auto &patch = patches.emplace_back();
                patch.base = base;
                patch.packed = true;
                return;
            }
        }
#ifdef ASTROTIGER_NODAL_PROFILE
        stellar_profile::emptyCell = hi == 0;
#endif
#ifdef ASTROTIGER_SURFACE_TIMING
        stellar_profile::SurfaceTimer surfaceTimer;
#endif
        STELLAR_REGION(fv_lines);
        V miss{};
        if constexpr (!std::is_void_v<Kernel>) {
            if (!dg && simdSurface && Kernel::width > 1) {
                if (hi)
                    ++stats.surface;
                bool const active =
                    Kernel::predictSurface(*this, s, out, b, dt, hi, miss, boundary, torque);
                // A dry element with no incoming trace has no work or heat to
                // exchange. Clear both scratch fields even on a reused stage.
                if (!active && std::all_of(s.u.begin() + base, s.u.begin() + base + N,
                                   [](U const &u) { return u == U{}; })) {
                    std::fill_n(predicted.begin() + base, N, 0.);
                    if (exchange.reserve)
                        std::fill_n(exchange.reserve->begin() + base, N, 0.);
                    return;
                }
                finishCell(s, out, base, false, hi, miss, sum, exchange);
                return;
            }
        }
        if (transport != Transport::original && (hi || reference))
            for (int i = base; i < base + N; ++i)
                for (int a = 0; a < 3; ++a)
                    miss[a] += dt * m.geo[i].w * (s.u[i][a] - (reference ? model.u[i][a] : 0.));
        if (dg) {
            ++stats.interior;
            patches.emplace_back().base = base;
        } else if (hi)
            ++stats.surface;
        std::array<U, N> equilibrium{}, rotating{};
        if (dg && balanced) {
            background(live, base, equilibrium);
            if (reference)
                background(model, base, rotating);
        }
        int edge = 0;
        auto const &livePhi = s.phi;
        HLLC::forEachLine([&](int a, int start, int step) {
            int const first = base + start, end = first + 3 * step;
            int const minus = m.neighbor(b, a, -1), plus = m.neighbor(b, a, 1);
            U const outside{};
            std::array<U, 4> refRate{};
            std::array<double, 3> refMass{}, refOut{};
            bool nonzero = false;
            // For a known rotating equilibrium subtract the reference
            // conservative flux (including Phi F_rho) before limiting.
            // Both scatter operations must use the LIVE nodal potential.
            auto line = [&](FieldView const &state, std::array<U, N> const &e, bool subtract) {
                auto const referenceP = [&](int i) {
                    if (!balanced)
                        return 0.;
                    return dg ? gm * e[i - base][E] : pressure(state.u[i]);
                };
                int const prev = N * minus + start + 3 * step, following = N * plus + start;
                U const &l = minus < 0 ? outside : state.u[prev];
                U const &r = plus < 0 ? outside : state.u[following];
                if (!dg && !l[rho] && !r[rho] &&
                    ((!reference && !hi) ||
                        !(state.u[first][rho] || state.u[first + step][rho] ||
                            state.u[end - step][rho] || state.u[end][rho])) &&
                    (subtract || !reference || !nonzero))
                    return;
                if (subtract)
                    nonzero = true;
                // A nearly tangential stream can still amplify trace jumps at
                // the free surface. Use the full model speed on FV/FV faces.
                // The two model traces at coincident LGL nodes can differ
                // by a last bit. Subtract each from its own gas trace first.
                // Both adjacent elements use the same oriented face flux.
                auto face = [&](U const &v, U const &w, int cell, int left, int right) {
                    STELLAR_REGION(fv_outer);
                    U f = riemann(v, w, a, true);
                    if (!subtract && reference && surfacePenalty && cell >= 0 && modelSurface[b] &&
                        modelSurface[cell]) {
                        auto const &q = model.u[left];
                        if (q[rho]) {
                            double const speed = std::sqrt(norm2(q)) / q[rho] +
                                std::sqrt(gammaGas * pressure(q) / q[rho]);
                            f += (.5 * speed) * ((v - q) - (w - model.u[right]));
                        }
                    }
                    STELLAR_REGION(fv_lines);
                    return f;
                };
                U left = face(l, state.u[first], minus, prev, first);
                // Count the actual open-boundary flux before subtracting hydrostatic
                // pressure. The normal sets the sign of all three components.
                if (!subtract && minus < 0) {
                    double const area = m.geo[first].w * invWidth[0];
                    Impulse impulse{};
                    for (int d = 0; d < 3; ++d) {
                        impulse[d] = -dt * area * left[d];
                        boundary[d] += impulse[d];
                    }
                    addMoment(torque, m.geo[first].x, impulse);
                    out.escape(left, state.phi[first], -dt * area);
                }
                left[a] -= referenceP(first);
                left[E] += state.phi[minus < 0 ? first : prev] * left[rho];
                std::array<U, 4> flux{}, pot{}, gflux{};
                std::array<U, 3> high{}, ph{};
                if (dg) {
                    for (int j = 0; j < 4; ++j) {
                        int const i = first + step * j;
                        flux[j] = state.u[i].flux(a);
                        flux[j][a] -= referenceP(i);
                        gflux[j] = flux[j];
                        gflux[j][E] += state.phi[i] * state.u[i][a];
                        pot[j][0] = state.phi[i];
                    }
                    high = nodal::detail::dgFluxes<3, 4>(gflux);
                    ph = nodal::detail::dgFluxes<3, 4>(pot);
                }
                double const bulk = subtract || dg ? 0. : drift[a];
                std::array<double, 3> target{};
                if (bulk)
                    target = advectiveDensity(state.u, first, step);
                for (int j = 0; j < 4; ++j) {
                    int const i = first + j * step, k = i + step;
                    U right, next;
                    if (j == 3) {
                        right = face(state.u[end], r, plus, end, following);
                        if (!subtract && plus < 0) {
                            double const area = m.geo[end].w * invWidth[3];
                            Impulse impulse{};
                            for (int d = 0; d < 3; ++d) {
                                impulse[d] = +dt * area * right[d];
                                boundary[d] += impulse[d];
                            }
                            addMoment(torque, m.geo[end].x, impulse);
                            out.escape(right, state.phi[end], dt * area);
                        }
                        right[a] -= referenceP(end);
                        right[E] += state.phi[end] * right[rho];
                    } else if (dg) {
                        auto const &u = state.u[i], &v = state.u[k], &eu = e[i - base],
                                   &ev = e[k - base];
                        if (hllc) {
                            auto const shock = normalShock(live.u[i], live.u[k], a);
                            right = hllcFlux(u, v, a, shock);
                            if (balanced && eu[rho] > 0 && ev[rho] > 0)
                                right -= hllcFlux(eu, ev, a, shock);
                        } else {
                            double const speed = std::max(waves(u, a), waves(v, a));
                            right = 0.5 * (flux[j] + flux[j + 1] - speed * ((v - ev) - (u - eu)));
                        }
                        right[E] += ph[j][0] * right[rho];
                        auto &anti = patches.back().anti[edge + j];
                        U const correction = high[j] - right;
                        anti = reference && !subtract ? correction - anti : correction;
                        next = right;
                    } else {
                        STELLAR_REGION(fv_lift);
                        double const phi = std::max(state.phi[i], state.phi[k]);
                        U const u = balanced ? lift(state.u[i], phi - state.phi[i]) : state.u[i];
                        U const v = balanced ? lift(state.u[k], phi - state.phi[k]) : state.u[k];
                        // At a model wet/dry edge lift the Riemann states
                        // through the effective potential. At equilibrium
                        // h_wet - (Psi_dry - Psi_wet) = C - Psi_dry <= 0.
                        // The physical pressure source and energy flux still
                        // use the original gravitational potential.
                        bool const edgeLift = reference && effectiveLift &&
                            bool(model.u[i][rho]) != bool(model.u[k][rho]);
                        double const rise = edgeLift || bulk ? (state.phi[k] - state.phi[i]) -
                                .5 *
                                    (norm2(cross(spin, arm(k, s.time))) -
                                        norm2(cross(spin, arm(i, s.time)))) :
                                                               0.;
                        auto const l = edgeLift ? lift(state.u[i], rise) : u;
                        auto const r = edgeLift ? lift(state.u[k], -rise) : v;
                        STELLAR_REGION(fv_riemann);
                        std::optional<Face::NormalShock> shock;
                        if (reference && hllc)
                            shock = normalShock(live.u[i], live.u[k], a);
                        if (bulk) {
                            // Solve relative to the moving core, transform back,
                            // then restore swept gas once. The combined mass flux
                            // below enters both work and the first moment.
                            auto const f = riemann(
                                shiftNormal(l, a, -bulk), shiftNormal(r, a, -bulk), a, hllc, shock);
                            right = shiftNormal(f, a, bulk) +
                                driftPacket(state.u[i], state.u[k], target[j], j, bulk, rise);
                        } else
                            right = riemann(l, r, a, hllc, shock);
                        STELLAR_REGION(fv_balance);
                        if (subtract && (!state.u[i][rho] || !state.u[k][rho])) {
                            refOut[j] = right[rho];
                            right = U{};
                        } else if (!subtract && refOut[j] != 0)
                            limitOutflow(right, refOut[j]);
                        // Diffuse the specific perturbation at internal FV
                        // interfaces. The harmonic density gives equal and
                        // opposite fluxes and vanishes at the vacuum edge.
                        // Include this mass flux in both work and transport.
                        if (!subtract && reference) {
                            auto const &l0 = model.u[i], &r0 = model.u[k];
                            if (l0[rho] && r0[rho]) {
                                double const speed = std::max(waves(l0, a), waves(r0, a));
                                double const factor = 2 * speed / (l0[rho] + r0[rho]);
                                right += factor *
                                    (r0[rho] * (state.u[i] - l0) - l0[rho] * (state.u[k] - r0));
                            }
                        }
                        right[E] += phi * right[rho];
                        next = right;
                        if (balanced) {
                            right[a] -= pressure(u);
                            next[a] -= pressure(v);
                        }
                    }
                    STELLAR_REGION(fv_rates);
                    // Duplicated endpoint traces have zero separation. Only
                    // internal subcell fluxes contribute to the volume moment.
                    if (transport != Transport::original && j < 3) {
                        if (subtract)
                            refMass[j] = right[rho];
                        else
                            miss[a] -= dt * m.geo[i].w * invWidth[j] *
                                (m.geo[k].x[a] - m.geo[i].x[a]) * (right[rho] - refMass[j]);
                    }
                    U rate = invWidth[j] * scatter(left - right, livePhi[i]);
                    if (dg || !balanced)
                        rate[a] += (state.u[i][rho] - e[i - base][rho]) * state.g[i][a];
                    if (subtract)
                        refRate[j] = rate;
                    else
                        out.u[i] += dt * (reference ? rate - refRate[j] : rate);
                    left = next;
                }
                STELLAR_REGION(fv_lines);
            };
            if (reference)
                line(model, rotating, true);
            line(live, equilibrium, false);
            if (dg)
                edge += 3;
        });
        finishCell(s, out, base, dg, hi, miss, sum, exchange);
    }
    void finishCell(State const &s, State &out, int base, bool dg, double hi, V &miss,
        TransportBudget &sum, HeatExchange &exchange) {
        STELLAR_REGION(fv_finish);
        if (!dg && !moving.empty() && policy == EnergyPolicy::positive) {
            for (int i = base; i < base + N; ++i) {
                auto const &u = out.u[i];
                if (!(u[rho] >= mixDensity && u[tau] > 0 && pressure(u) > 0) && u != U{})
                    redistribute(s, out, base, i, miss);
            }
        }
        finishPredictor(out, base, exchange);
        if (transport != Transport::original && (hi || reference || !moving.empty())) {
            if (dg)
                for (int a = 0; a < 3; ++a)
                    sum.dg[a] += miss[a];
            else if (hi)
                surface.push_back(Surface{.local = miss, .base = base});
            else
                for (int a = 0; a < 3; ++a) {
                    sum.missing[a] += miss[a];
                    sum.fv[a] += miss[a];
                }
        }
    }
    // All directions share one set of signed face budgets and one element factor.
    void correct(State const &s, State &out, Patch const &patch, double dt, TransportBudget &sum) {
        std::array<nodal::detail::DensityBudget<double>, N> budget{};
        std::array<U, N> delta{};
        int const base = patch.base;
        int edge = 0;
        HLLC::forEachLine([&](int, int start, int step) {
            bool const local = nodal::detail::troubled<4>(
                [&](int j) -> U const & { return s.u[base + start + step * j]; });
            stats.active += local;
            for (int j = 0; j < 3; ++j) {
                int const i = start + step * j;
                double const f = dt * patch.anti[edge++][rho];
                budget[i].add(-f * invWidth[j], local);
                budget[i + step].add(f * invWidth[j + 1], local);
            }
        });
        for (int j = 0; j < N; ++j) {
            auto &q = budget[j];
            if (!q.troubled) {
                q.plus = q.minus = 1;
                continue;
            }
            int const i = base + j;
            double lo = predicted[i], hi = lo;
            for (int a = 0; a < 3; ++a)
                for (int sign : {-1, 1}) {
                    int k = i + sign * stride[a];
                    if (j / stride[a] % 4 == (sign > 0 ? 3 : 0)) {
                        int const b = m.neighbor(base / N, a, sign);
                        if (b < 0)
                            continue;
                        k = b * N + j - 3 * sign * stride[a];
                    }
                    lo = std::min(lo, predicted[k]);
                    hi = std::max(hi, predicted[k]);
                }
            q.limit(predicted[i], lo, hi);
        }
        edge = 0;
        HLLC::forEachLine([&](int, int start, int step) {
            for (int j = 0; j < 3; ++j) {
                int const i = start + step * j, k = i + step;
                auto const &a = budget[i], &b = budget[k];
                auto const &f = patch.anti[edge++];
                double theta = f[rho] > 0 ? std::min(a.minus, b.plus) :
                    f[rho] < 0                  ? std::min(a.plus, b.minus) :
                                                  1.;
#ifdef ASTROTIGER_STELLAR_LIMITER_AUDIT
                if (theta < 1 && densityAudit)
                    theta = densityAudit(patch, edge - 1, i, step, j, dt, theta);
#endif
                stats.limited += theta < 1;
                delta[i] -= (dt * theta * invWidth[j]) * scatter(f, s.phi[base + i]);
                delta[k] += (dt * theta * invWidth[j + 1]) * scatter(f, s.phi[base + k]);
            }
        });
        double lambda = 1;
        for (int j = 0; j < N; ++j)
            lambda = nodal::detail::positivityFactor<3, double>(out.u[base + j], delta[j], lambda);
        stats.cuts += lambda < 1;
        if (transport != Transport::original)
            for (int j = 0; j < N; ++j)
                for (int a = 0; a < 3; ++a)
                    sum.dg[a] -= lambda * m.geo[base + j].w * m.geo[base + j].x[a] * delta[j][rho];
        for (int j = 0; j < N; ++j)
            out.u[base + j] += lambda * delta[j];
    }
    // Exchange gas only between wet neighbors in the FV surface elements.
    // Use the same face potential as in the hydrostatic flux. The donor
    // pays for a potential rise and the recipient keeps any released heat.
    double allowance(State const &s, State const &out, int i, int k) const {
        auto const &u = out.u[i];
        auto const &v = out.u[k];
        if (!u[rho] || !v[rho])
            return 0;
        double const heat = internalEnergy(u);
        double const rise = std::max(0., s.phi[k] - s.phi[i]);
        // At most one outgoing link per axis. Reserve 10% of the donor
        // even if all three directions exhaust their allowances.
        return 0.3 * std::min(m.geo[i].w * u[rho], m.geo[k].w * v[rho]) *
            (heat / (heat + u[rho] * rise));
    }
    void collect(State const &s, State const &out, int base, V const &miss, TransportBudget &sum) {
        surface.push_back(Surface{.local = miss, .base = base});
        collect(s, out, surface.back(), sum);
    }
    void scalarCapacity(State const &s, State const &out, Surface &q) const {
        int const base = q.base;
        HLLC::forEachLine([&](int a, int start, int step) {
            for (int j = 0; j < 3; ++j) {
                int const i = base + start + step * j, k = i + step;
                double const gap = m.geo[k].x[a] - m.geo[i].x[a];
                q.right[a] += gap * allowance(s, out, i, k);
                q.left[a] += gap * allowance(s, out, k, i);
            }
        });
    }
    void collect(State const &s, State const &out, Surface &q, TransportBudget &sum) {
        V const miss = q.local;
        if constexpr (!std::is_void_v<Kernel>) {
            if (simdSurface && Kernel::width > 1)
                Kernel::capacity(*this, s, out, q);
            else
                scalarCapacity(s, out, q);
        } else {
            scalarCapacity(s, out, q);
        }
        for (int a = 0; a < 3; ++a) {
            // Limit local preferences in very dilute cells. The pooled
            // remainder still has access to the full admissible interval.
            constexpr double preference = 0.04;
            q.local[a] = transport == Transport::pooled ?
                0. :
                std::clamp(miss[a], -preference * q.left[a], preference * q.right[a]);
            if (transport == Transport::directed) {
                sum.wantRight[a] += std::max(q.local[a], 0.);
                sum.wantLeft[a] += std::max(-q.local[a], 0.);
            }
            sum.missing[a] += miss[a] - q.local[a];
            sum.right[a] += q.right[a] - q.local[a];
            sum.left[a] += q.left[a] + q.local[a];
            sum.fv[a] += miss[a];
        }
    }
    void scalarTransfer(State const &s, State const &out, int base, V const &factor,
        std::array<U, N> &change) {
        auto &audit = stats.flux;
        HLLC::forEachLine([&](int a, int start, int step) {
            if (!factor[a])
                return;
            for (int j = 0; j < 3; ++j) {
                int i = base + start + j * step, k = i + step;
                if (factor[a] < 0)
                    std::swap(i, k);
                auto const &u = out.u[i];
                double const amount = std::abs(factor[a]) * allowance(s, out, i, k);
                if (!amount)
                    continue;
                U const packet = (amount / u[rho]) * u;
                U cost = packet, credit = packet;
                double const rise = s.phi[k] - s.phi[i];
                cost[E] += amount * std::max(0., rise);
                credit[E] += amount * std::max(0., -rise);
                change[i - base] -= (1 / m.geo[i].w) * cost;
                change[k - base] += (1 / m.geo[k].w) * credit;
                audit.sent[a] += 0.6L * amount * (m.geo[k].x[a] - m.geo[i].x[a]);
                audit.exchanged += 0.6L * amount;
            }
        });
    }
    void transportMass(State const &s, State &out, TransportBudget const &sum) {
        V share{}, preferred{};
        // The directed scheme uses only edges aligned with the net
        // transport defect. It cannot create canceling currents in an
        // expanding or stationary star whose net defect vanishes.
        auto &audit = stats.flux;
        for (int a = 0; a < 3; ++a) {
            long double rem = sum.missing[a];
            long double room = rem > 0 ? sum.right[a] : sum.left[a];
            if (transport == Transport::directed) {
                long double const net = sum.fv[a] + sum.dg[a];
                long double const wanted = net > 0 ? sum.wantRight[a] : sum.wantLeft[a];
                long double const used = std::min(wanted, std::abs(net));
                preferred[a] = wanted ? std::copysign(double(used / wanted), double(net)) : 0.;
                rem = std::copysign(std::abs(net) - used, net);
                // sum.right and sum.left already account for all signed
                // preferences. Remove the opposite sign from the budget.
                room = net > 0 ? sum.right[a] - sum.wantLeft[a] : sum.left[a] - sum.wantRight[a];
            }
            if (std::abs(rem) > room)
                throw std::domain_error("insufficient FV moment capacity");
            share[a] = rem ? double(rem / room) : 0;
            audit.peakShare = std::max(audit.peakShare, std::abs(share[a]));
            audit.remaining[a] += 0.6L * rem;
            audit.before[a] += 0.6L * sum.fv[a];
            audit.dg[a] += 0.6L * sum.dg[a];
        }
        for (auto const &q : surface) {
            int const base = q.base;
            std::array<U, N> change{};
            V factor{};
            for (int a = 0; a < 3; ++a) {
                double const b = share[a];
                double const first = transport != Transport::directed ? q.local[a] :
                    preferred[a] * q.local[a] > 0 ? std::abs(preferred[a]) * q.local[a] :
                                                    0.;
                double const target = first + b * (b > 0 ? q.right[a] - first : q.left[a] + first);
                double const available = target > 0 ? q.right[a] : q.left[a];
                factor[a] = available ? std::clamp(target / available, -1., 1.) : 0.;
            }
            if constexpr (!std::is_void_v<Kernel>) {
                if (simdSurface && Kernel::width > 1)
                    Kernel::transfer(*this, s, out, base, factor, change);
                else
                    scalarTransfer(s, out, base, factor, change);
            } else {
                scalarTransfer(s, out, base, factor, change);
            }
            for (int j = 0; j < N; ++j) {
                auto &u = out.u[base + j];
                u += change[j];
                check(u, "FV moment transfer");
                if (u[rho])
                    audit.minHeat = std::min(audit.minHeat, internalEnergy(u));
            }
        }
    }
    // Write e = E/rho. Cauchy-Schwarz gives (sum |v_d| + 3c)^2
    // <= (6 + 9 gamma (gamma-1)) e = 16 e for this gas. Use the
    // narrowest LGL subcell in each direction and the Euler stage dt.
    double specificEnergyLimit(double dt) const {
        double const lambda = dt * invWidth[0];
        constexpr double courant = .9;
        return (courant * courant) / (16 * lambda * lambda);
    }

    struct Reservoir {
        long double room = 0, deposit = 0, mass = 0, extra = 0;
    };
    std::vector<Reservoir> reservoirs;
    // Every element reserves its own capacity first. Transfer any remainder
    // once to adjacent elements, never forwarding heat from a neighbor.
    void settleHeat(double reserve) {
        for (int b = 0; b < m.cells; ++b) {
            auto &r = reservoirs[b];
            if (r.deposit <= r.room)
                continue;
            long double const need = r.deposit - r.room;
            std::array<int, 6> targets;
            int count = 0;
            long double available = 0, neighborMass = 0;
            for (int d = 0; d < 3; ++d)
                for (int sign : {-1, 1}) {
                    int const k = m.neighbor(b, d, sign);
                    if (k >= 0 && reservoirs[k].mass > 0) {
                        targets[count++] = k;
                        neighborMass += reservoirs[k].mass;
                        available += std::max(0.L, reservoirs[k].room - reservoirs[k].deposit);
                    }
                }
            // Use only headroom left after every element has paid itself.
            // If the first tier fills, split the rest by wet mass over the
            // source and its faces. This spends a separate, strictly bounded
            // reserve, shared by all requests touching each recipient.
            long double const tx = std::min(need, available);
            long double const fraction = tx ? tx / available : 0;
            long double const rest = need - tx;
            long double const extra = rest / (r.mass + neighborMass);
            if (rest > 0) {
                ++stats.saturated;
                stats.residualHeat += rest;
                r.extra += extra;
                if (r.extra > reserve)
                    throw std::domain_error("Courant capacity");
            }
            for (int j = 0; j < count; ++j) {
                auto &v = reservoirs[targets[j]];
                if (v.room > v.deposit)
                    v.deposit = std::min(v.room, v.deposit + fraction * (v.room - v.deposit));
                v.extra += extra;
                if (v.extra > reserve)
                    throw std::domain_error("Courant capacity");
            }
            r.deposit = r.room;
            stats.faceEnergy += tx + extra * neighborMass;
            if (count)
                ++stats.faceReturns;
        }
    }

    void project(State const &s, State &out, Impulse defect, Impulse torque = {}, double dt = 0.) {
        bool const limit = dt > 0 && !moving.empty() && policy == EnergyPolicy::positive;
        double const ceiling = limit ? specificEnergyLimit(dt) : 0.;
        // Leave 10% of the specific-energy ceiling for saturated patches.
        double const bound = .9 * ceiling;
        if (limit) {
            reservoirs.resize(m.cells);
            std::fill(reservoirs.begin(), reservoirs.end(), Reservoir{});
        }
        RotationFit fit;
        auto &audit = stats.momentum;
        long double capacity = 0;
        // The density limiter has finished using this workspace.
        auto &slack = predicted;
        for (int i = 0; i < m.n; ++i) {
            auto &u = out.u[i];
            auto const &v = s.u[i];
            if (!u[rho] && !v[rho])
                continue;
            long double const w = m.geo[i].w;
            if (limit && u[rho]) {
                reservoirs[i / N].mass += w * u[rho];
                double const cap = bound * u[rho];
                if (u[E] > cap) {
                    // At fixed density scaling (m,E) by f < 1 scales
                    // kinetic energy by f^2. The resulting heat is positive.
                    ++stats.limitedSpeeds;
                    stats.peakLimitedSpecific = std::max(stats.peakLimitedSpecific, u[E] / u[rho]);
                    reservoirs[i / N].deposit += w * (static_cast<long double>(u[E]) - cap);
                    double const f = cap / u[E];
                    for (int d = 0; d < 3; ++d)
                        u[d] *= f;
                    u[E] = cap;
                } else
                    reservoirs[i / N].room += w * (static_cast<long double>(cap) - u[E]);
            }
            Impulse change{};
            for (int d = 0; d < 3; ++d) {
                change[d] = w * (static_cast<long double>(u[d]) - v[d]);
                defect[d] += change[d];
            }
            if (conserveAngular)
                addMoment(torque, m.geo[i].x, change);
            if (!u[rho])
                continue;
            // A ball of radius 0.9 I / sqrt(2 E / rho) around m is contained
            // in |m'|^2 <= 2 rho (E - 0.1 I). Cold nodes get less impulse.
            double const internal = internalEnergy(u);
            slack[i] = 0.9 * internal * std::sqrt(0.5 * u[rho] / u[E]);
            capacity += w * slack[i];
            if (conserveAngular)
                fit.add(m.geo[i].x, w * slack[i]);
        }
        if (limit) {
            for (auto const &r : reservoirs)
                stats.returnedEnergy += r.deposit;
            settleHeat(ceiling - bound);
        }
        long double const size = magnitude(defect);
        if (!(size <= capacity && std::isfinite(capacity)))
            throw std::domain_error("insufficient momentum capacity");
        audit.peakDefect = std::max(audit.peakDefect, size);
        if (conserveAngular)
            audit.peakTorque = std::max(audit.peakTorque, magnitude(torque));
        if (capacity == 0) {
            if (limit)
                for (auto const &r : reservoirs)
                    if (r.deposit || r.extra)
                        throw std::domain_error("Courant capacity");
            if (conserveAngular && magnitude(torque) != 0)
                throw std::domain_error("no angular capacity");
            return;
        }
        audit.peakUsage = std::max(audit.peakUsage, size / capacity);
        V direction{}, center{}, spin{};
        if (conserveAngular) {
            auto const omega = fit.fit(capacity, defect, torque, center);
            for (int d = 0; d < 3; ++d)
                spin[d] = double(omega[d]);
        }
        for (int d = 0; d < 3; ++d)
            direction[d] = double(-defect[d] / capacity);
        double heatFraction = 0, extra = 0;
        long double residual = 0;
        for (int i = 0; i < m.n; ++i) {
            if (limit && i % N == 0) {
                stats.roundingEnergy += std::abs(residual);
                auto const &r = reservoirs[i / N];
                residual = r.deposit + r.extra * r.mass;
                heatFraction = r.deposit ? double(r.deposit / r.room) : 0.;
                extra = double(r.extra);
            }
            auto &u = out.u[i];
            if (!u[rho])
                continue;
            // The impulse budget used the pre-deposit thermal reserve.
            if (heatFraction || extra) {
                double const old = u[E], cap = bound * u[rho];
                u[E] = std::min(cap, old + heatFraction * (cap - old)) + extra * u[rho];
                if (extra && u[E] > ceiling * u[rho])
                    throw std::domain_error("Courant capacity");
                residual -= m.geo[i].w * (static_cast<long double>(u[E]) - old);
            }
            V correction = direction;
            if (conserveAngular) {
                V arm{};
                for (int d = 0; d < 3; ++d)
                    arm[d] = m.geo[i].x[d] - center[d];
                auto const turn = cross(spin, arm);
                for (int d = 0; d < 3; ++d)
                    correction[d] += turn[d];
                double const fraction = std::sqrt(norm2(correction));
                if (!(fraction <= 1.))
                    throw std::domain_error("insufficient rotational heat reserve");
                audit.peakUsage = std::max(audit.peakUsage, static_cast<long double>(fraction));
            }
            for (int d = 0; d < 3; ++d)
                u[d] += slack[i] * correction[d];
            double const heat = internalEnergy(u);
            if (!(heat > 0))
                throw std::domain_error("momentum projection");
            if (extra) {
                stats.maxReserveSpecific = std::max(stats.maxReserveSpecific, u[E] / u[rho]);
                double const speed = dt * invWidth[0] *
                    ((std::abs(u[0]) + std::abs(u[1]) + std::abs(u[2])) / u[rho] +
                        3 * std::sqrt(gammaGas * gm * heat / u[rho]));
                stats.maxReserveCourant = std::max(stats.maxReserveCourant, speed);
            }
            audit.minThermal = std::min(audit.minThermal, heat);
            audit.minFraction = std::min(audit.minFraction, heat / u[E]);
        }
        stats.roundingEnergy += std::abs(residual);
    }
    // Midpoint mass work leaves half the antisymmetric pairing of the two
    // fields in gas + binding energy. It vanishes for reciprocal gravity.
    // For the multipole solve, share just this defect in proportion to
    // resolved heat. Preserve vacuum, momentum and the entropy tracer.
    void balanceBinding(State const &s, State &out) {
        long double correction = 0, heat = 0;
        for (int i = 0; i < m.n; ++i) {
            long double const r = s.u[i][rho], p = s.phi[i], w = m.geo[i].w;
            correction += w * ((out.u[i][rho] - r) * p - r * (out.phi[i] - p));
            if (out.u[i][rho] > 0)
                heat += w * internalEnergy(out.u[i]);
        }
        if (correction == 0)
            return;
        if (!(heat > 0))
            throw InsufficientHeat(HeatPhase::work);
        double const fraction = double(0.5L * correction / heat);
        if (!(fraction > -1))
            throw InsufficientHeat(HeatPhase::work);
        stats.peakBindingCorrection =
            std::max(stats.peakBindingCorrection, std::abs(correction) / 2);
        for (auto &u : out.u) {
            if (u[rho] > 0) {
                u[E] += fraction * internalEnergy(u);
                check(u, "Hermite binding work");
            }
        }
    }

    void fe(State const &s, State &out, double dt) {
        s.requireSize(m.n);
        out.requireSize(m.n);
        if (&out == &s || &out == reference)
            throw std::invalid_argument("Euler stage requires a distinct output state");
        STELLAR_REGION(hydro_other);
        if (!reference)
            return stage(s, out, dt);
        track(s);
        auto const saved = stats;
        try {
            stage(s, out, dt);
        } catch (InvalidPredictor const &) {
            // A rotating residual can drain a node which is still wet
            // in the model. Restart from the unchanged stage input.
            // Withdraw the subtraction on the whole mesh so every face
            // has a single flux, with a consistent gravitational work term.
            stats = saved;
            ++stats.fallbacks;
            auto const *model = reference;
            reference = nullptr;
            try {
                stage(s, out, dt);
            } catch (...) {
                reference = model;
                throw;
            }
            reference = model;
        }
    }
    void stage(State const &s, State &out, double dt) {
        ++stats.stages;
        out.time = s.time + dt;
        patches.clear();
        surface.clear();
        pending.clear();
        TransportBudget sum;
        // The offset rotating profile on this grid can have nonzero net
        // momentum. The centroid must follow the full physical momentum.
        if (reference && !moving.empty())
            for (int d = 0; d < 3; ++d)
                sum.dg[d] = dt * modelMomentum[d];
        out.u = s.u;
        out.escapedMass = s.escapedMass;
        out.escapedEnergy = s.escapedEnergy;
        Impulse boundary{}, torque{};
        // The destination potential is scratch until field(out). Resolve heat
        // debts before measuring FV donor capacity or limiting DG fluxes.
        HeatExchange predictorHeat(neighborHeat ? &out.phi : nullptr);
        for (int b = 0; b < m.cells; ++b)
            predictor(s, out, b, dt, boundary, torque, sum, predictorHeat);
        if constexpr (!std::is_void_v<Kernel>) {
            STELLAR_REGION(dg_predict);
            Kernel::predict(*this, s, out, dt, sum, predictorHeat);
            STELLAR_REGION(hydro_other);
            // Neighbors can draw on the same heat reserve. Restore the
            // scalar donor order after batching the DG requests separately.
            auto &requests = predictorHeat.pending;
            std::sort(requests.begin(), requests.end(),
                [](auto const &x, auto const &y) { return x.base < y.base; });
        }
        predictorHeat.settle(m, out.u, stats.transport, HeatPhase::predictor);
        settleRemainders(s, out, sum);
        STELLAR_REGION(fv_capacity);
        {
#ifdef ASTROTIGER_SURFACE_TIMING
            stellar_profile::SurfaceTimer capacityTimer;
#endif
            for (auto &q : surface)
                collect(s, out, q, sum);
        }
        if constexpr (!std::is_void_v<Kernel>) {
            STELLAR_REGION(dg_correct);
            Kernel::correct(*this, s, out, dt, sum);
        } else {
            for (auto const &p : patches)
                correct(s, out, p, dt, sum);
        }
        if (transport != Transport::original) {
            for (int a = 0; a < 3; ++a)
                sum.missing[a] += sum.dg[a];
            STELLAR_REGION(fv_transport);
#ifdef ASTROTIGER_SURFACE_TIMING
            stellar_profile::SurfaceTimer transportTimer;
#endif
            transportMass(s, out, sum);
        }
#ifdef ASTROTIGER_NODAL_TIMING
        auto const fieldStart = std::chrono::steady_clock::now();
#endif
        STELLAR_REGION(deposit);
        m.field(out);
#ifdef ASTROTIGER_NODAL_TIMING
        fieldTime += std::chrono::steady_clock::now() - fieldStart;
        ++fieldSolves;
#endif
        STELLAR_REGION(gas_work);
        // The density limiter is done. Reuse its scratch space for the reserves.
        HeatExchange exchange(neighborHeat ? &predicted : nullptr);
        for (int base = 0; base < m.n; base += N) {
            WorkBudget budget;
            auto const apply = [&](int j, double c) {
                auto &u = out.u[base + j];
                if (policy != EnergyPolicy::original)
                    budget.propose(u, j, c, stats.work);
                else {
                    u[E] += c;
                    check(u, "gravity work");
                }
            };
            if constexpr (!std::is_void_v<Kernel>) {
                Kernel::work(s, out, base, apply);
            } else {
                for (int j = 0; j < N; ++j) {
                    int const i = base + j;
                    apply(j, -0.5 * (out.u[i][rho] - s.u[i][rho]) * (out.phi[i] - s.phi[i]));
                }
            }
            if (policy != EnergyPolicy::original)
                budget.finish(m, out.u, base, stats.work, HeatPhase::work, &exchange);
        }
        exchange.settle(m, out.u, stats.work, HeatPhase::work);
        if constexpr (requires { m.gravity.reciprocal(); }) {
            if (!m.gravity.reciprocal())
                balanceBinding(s, out);
        }
        for (int d = 0; d < 3; ++d) {
            out.escaped[d] = s.escaped[d] + boundary[d];
            out.escapedL[d] = s.escapedL[d] + torque[d];
        }
        STELLAR_REGION(projection);
        if (conserveMomentum)
            project(s, out, boundary, torque, dt);
    }
    void mix(State const &a, State const &b, double t, State &out) {
        STELLAR_REGION(rk_mix);
        out.time = a.time + t * (b.time - a.time);
        out.escapedMass = a.escapedMass + t * (b.escapedMass - a.escapedMass);
        out.escapedEnergy = a.escapedEnergy + t * (b.escapedEnergy - a.escapedEnergy);
        HeatExchange exchange(neighborHeat ? &predicted : nullptr);
        for (int d = 0; d < 3; ++d) {
            out.escaped[d] = a.escaped[d] + t * (b.escaped[d] - a.escaped[d]);
            out.escapedL[d] = a.escapedL[d] + t * (b.escapedL[d] - a.escapedL[d]);
        }
        for (int base = 0; base < m.n; base += N) {
            WorkBudget budget;
            auto const apply = [&](int j, double c) {
                auto &u = out.u[base + j];
                if (policy != EnergyPolicy::original)
                    budget.propose(u, j, c, stats.mixing);
                else {
                    u[E] += c;
                    check(u, "RK mix");
                }
            };
            if constexpr (!std::is_void_v<Kernel>) {
                Kernel::mixFields(a, b, t, out, base, apply);
            } else {
                for (int j = 0; j < N; ++j) {
                    int const i = base + j;
                    // out may alias b at the fifth Euler stage.
                    U const du = b.u[i] - a.u[i];
                    double const dp = b.phi[i] - a.phi[i];
                    out.u[i] = a.u[i] + t * du;
                    apply(j, 0.5 * t * (1 - t) * du[rho] * dp);
                    out.phi[i] = a.phi[i] + t * dp;
                    for (int d = 0; d < 3; ++d)
                        out.g[i][d] = a.g[i][d] + t * (b.g[i][d] - a.g[i][d]);
                }
            }
            if (policy != EnergyPolicy::original)
                budget.finish(m, out.u, base, stats.mixing, HeatPhase::mixing, &exchange);
        }
        exchange.settle(m, out.u, stats.mixing, HeatPhase::mixing);
    }
    void advance(State &s, double dt, State &a, State &b, State &anchor, int level = 0) {
        if (level == 0) {
            if (!(dt > 0 && std::isfinite(dt)))
                throw std::invalid_argument("Expected a finite positive time step");
            anchor.requireSize(m.n);
            b.requireSize(m.n);
            if (&s == &a || &s == &b || &s == &anchor || &a == &b || &a == &anchor ||
                &b == &anchor || reference == &s || reference == &a || reference == &b ||
                reference == &anchor)
                throw std::invalid_argument("SSPRK states and equilibrium must be distinct");
        }
        Stats const saved = stats;
        try {
            fe(s, a, dt / 6);
            for (int j = 2; j <= 10; ++j) {
                fe(a, b, dt / 6);
                std::swap(a, b);
                if (j == 5) {
                    mix(s, a, 0.9, anchor);
                    mix(s, a, 0.4, a);
                }
            }
            mix(anchor, a, 0.6, b);
            std::swap(s, b);
        } catch (std::domain_error const &error) {
            if (level >= 8)
                throw;
            stats = saved;
            ++stats.retries;
            if (auto const *e = dynamic_cast<InsufficientHeat const *>(&error)) {
                ++stats.shortfalls;
                auto &audit = e->phase == HeatPhase::mixing ? stats.mixing :
                    e->phase == HeatPhase::work             ? stats.work :
                                                              stats.transport;
                ++audit.rejected;
            }
            advance(s, 0.5 * dt, a, b, anchor, level + 1);
            advance(s, 0.5 * dt, a, b, anchor, level + 1);
        }
    }
};

}    // namespace nodal::stellar
