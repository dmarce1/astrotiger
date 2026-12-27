// Mesh and gas state, numerical fluxes and budgets for isolated stellar evolution.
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
#include "rotation_fit.hpp"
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
using rigid_motion::addMoment;
using rigid_motion::cross;
using rigid_motion::Impulse;
using rigid_motion::magnitude;
using rigid_motion::RotationFit;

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
    // Doubling the sound speed is exact. Round gm * un as before.
    double const head = std::fma(2., c, gm * un);
    if (head <= 0)
        return {};
    double const sonic = head / (gammaGas + 1), q = sonic / c;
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

}    // namespace nodal::stellar
