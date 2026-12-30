#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <type_traits>

#include <boost/numeric/odeint/stepper/runge_kutta_dopri5.hpp>

#include "cosmology.hpp"

namespace cosmology {
namespace {

    void checkScale(auto a) {
        if (!(a > 0 && std::isfinite(a))) {
            throw std::domain_error("Scale factor must be finite and positive");
        }
    }

    void validate(ScaleFactor const& model) {
        auto const& [initial, rate, h0, radiation, matter, curvature, lambda, contracting] = model;
        checkScale(initial);
        if (!(std::isfinite(rate) && std::isfinite(h0) && h0 >= 0)) {
            throw std::invalid_argument("grid.scale needs finite rate and nonnegative finite H0");
        }
        if (h0 == 0) {
            ScaleFactor const linear{.initial = initial, .rate = rate};
            if (model != linear) {
                throw std::invalid_argument(
                    "Cosmological parameters require grid.scale.hubbleConstant > 0");
            }
        } else if (rate != 0 ||
            !(radiation >= 0 && matter >= 0 &&
                std::abs(radiation + matter + curvature + lambda - 1) <= 1e-10)) {
            throw std::invalid_argument(
                "Friedmann evolution requires zero linear rate, nonnegative radiation and matter, "
                "and density parameters summing to one");
        }
    }

    // With curvature alone the Friedmann equation gives |da/dt| = H0.
    // Neither a^2 nor an instantaneous derivative in another clock has
    // to fit in double for a finite linear interval to exist.
    bool curvatureOnly(ScaleFactor const& model) {
        return model.omegaCurvature == 1 && model.omegaMatter == 0 &&
            model.omegaRadiation == 0 && model.omegaLambda == 0;
    }

    // Leave exponent headroom for a^4, the clock derivatives and the RK stages.
    // Keep the common range on the original double precision path.
    bool needsWide(double magnitude) {
        return magnitude < 0x1p-192 || magnitude > 0x1p192;
    }

    // CosmicTiger's dimensionless Friedmann variable u = a da/dt / H0 satisfies u^2 = P(a).
    // The unsigned sum gives a local scale even when signed components nearly cancel.
    template <typename Real>
    struct Polynomial {
        Real value;
        Real amplitude;
    };

    template <typename Real>
    Polynomial<Real> polynomial(ScaleFactor const& model, Real a) {
        Real const positive = model.omegaRadiation + model.omegaMatter * a;
        Real const k = model.omegaCurvature * a * a;
        Real const vacuum = model.omegaLambda * a * a * a * a;
        Real const amplitude = positive + std::abs(k) + std::abs(vacuum);
        if (!(amplitude > 0 && std::isfinite(amplitude))) {
            throw std::overflow_error("Friedmann components out of range");
        }
        return {positive + k + vacuum, amplitude};
    }

    // Keep the frequency wide until after taking its reciprocal. A finite
    // synchronization interval can have a frequency above double range.
    long double frequency(ScaleFactor const& model, double a) {
        validate(model);
        checkScale(a);
        if (model.hubbleConstant == 0)
            return std::abs(static_cast<long double>(model.rate)) / a;
        if (curvatureOnly(model))
            return static_cast<long double>(model.hubbleConstant) / a;
        auto const u = needsWide(a) ?
            std::sqrt(polynomial(model, static_cast<long double>(a)).amplitude) :
            std::sqrt(polynomial(model, a).amplitude);
        return static_cast<long double>(model.hubbleConstant) * u / a / a;
    }

    double checked(auto value) {
        if (!(std::abs(value) <= std::numeric_limits<double>::max())) {
            throw std::overflow_error("Scale factor conversion out of range");
        }
        return static_cast<double>(value);
    }

    // Compute the end scale directly in the chosen clock. Near collapse, converting
    // to dt first and then adding rate*dt to a can erase the entire residual scale.
    Interval linearInterval(State start, double elapsed, Clock clock) {
        auto const [a, rate] = start;
        if (rate == 0) {
            // Convert one factor of a at a time. Its square need not fit.
            double const eta = clock == Clock::physical ? elapsed / a :
                clock == Clock::supercomoving ? elapsed * a : elapsed;
            double const dt = clock == Clock::physical ? elapsed : eta * a;
            double const drift = clock == Clock::supercomoving ? elapsed : eta / a;
            return {start, checked(dt), checked(eta), checked(drift)};
        }
        long double dt = elapsed;
        double end;
        if (clock == Clock::conformal) {
            long double const exponent = static_cast<long double>(rate) * elapsed;
            end = a * std::exp(exponent);
            dt = a * (std::expm1(exponent) / rate);
        } else if (clock == Clock::supercomoving) {
            long double const product = static_cast<long double>(rate) * a;
            long double denominator = 1 - product * elapsed;
            // At the expansion horizon the rounding error in rate*a can
            // be as large as the remaining distance. Recover both products.
            if (std::abs(denominator) < .5L) {
                denominator = std::fma(-product, elapsed, 1.L) -
                    std::fma(static_cast<long double>(rate), a, -product) * elapsed;
            }
            if (!(denominator > 0)) {
                throw std::domain_error("Supercomoving interval reaches the expansion horizon");
            }
            end = a / denominator;
            dt = static_cast<long double>(a) * end * elapsed;
        } else {
            end = std::fma(rate, elapsed, a);
        }
        checkScale(end);
        double eta = elapsed;
        if (clock != Clock::conformal) {
            long double const change = rate * dt / a;
            eta = (change < -0.5 ? std::log(static_cast<long double>(end) / a) :
                                    std::log1p(change)) / rate;
        }
        double const drift = clock == Clock::supercomoving ? elapsed : dt / a / end;
        return {{end, rate}, checked(dt), checked(eta), checked(drift)};
    }

}    // namespace

State ScaleFactor::state(double a) const {
    validate(*this);
    checkScale(a);
    if (hubbleConstant == 0) {
        return {a, rate};
    }
    if (curvatureOnly(*this))
        return {a, contracting ? -hubbleConstant : hubbleConstant};
    auto const derivative = [&]<typename Real>(Real scale) {
        auto const [p, amplitude] = polynomial(*this, scale);
        if (p < -32 * std::numeric_limits<double>::epsilon() * amplitude) {
            throw std::domain_error("Scale outside the Friedmann solution");
        }
        return static_cast<long double>(hubbleConstant) * std::sqrt(std::max(Real(0), p)) / scale;
    };
    double const speed =
        checked(needsWide(a) ? derivative(static_cast<long double>(a)) : derivative(a));
    return {a, contracting ? -speed : speed};
}

double ScaleFactor::acceleration(double a) const {
    validate(*this);
    checkScale(a);
    if (hubbleConstant == 0) {
        return 0;
    }
    long double const scale = a;
    return checked(static_cast<long double>(hubbleConstant) * hubbleConstant *
        (omegaLambda * scale - (0.5L * omegaMatter + omegaRadiation / scale) / scale / scale));
}

State ScaleFactor::at(double physicalTime) const {
    auto const start = state(initial);
    return physicalTime == 0 ? start : advance(start, physicalTime).end;
}

template <typename Real>
static Interval friedmannInterval(ScaleFactor const& model, State start, Real elapsed, Clock clock) {
    // Evolve signed u using the acceleration equation, including at u=0. A
    // square-root RHS for da/dt alone would stick at a maximum of expansion.
    using Variables = std::array<Real, 5>;
    long double const h0 = model.hubbleConstant;
    Real const u = static_cast<long double>(start.a) * start.adot / h0;
    Variables y{start.a, u, 0, 0, 0};
    auto const initialP = polynomial(model, y[0]);
    if (!(std::abs(y[1] * y[1] - initialP.value) <= 1e-10 * initialP.amplitude)) {
        throw std::domain_error("Initial expansion rate violates Friedmann constraint");
    }
    auto const rhs = [&](Variables const& x, Variables& dx, Real) {
        Real const a = x[0];
        Real const dt = clock == Clock::physical ? 1 : clock == Clock::conformal ? a : a * a;
        Real const deta = dt / a;
        dx = {model.hubbleConstant * deta * x[1],
            model.hubbleConstant * deta *
                (Real(0.5) * model.omegaMatter +
                    a * (model.omegaCurvature + Real(2) * model.omegaLambda * a * a)),
            dt, deta, deta / a};
    };

    boost::numeric::odeint::runge_kutta_dopri5<Variables, Real> integrator;
    Real t = 0;
    Real h = elapsed;
    for (int attempts = 0; t != elapsed; ++attempts) {
        if constexpr (std::is_same_v<Real, double>) {
            // A long expansion or contraction can leave the initial range.
            if (needsWide(y[0]))
                return friedmannInterval(model, start, static_cast<long double>(elapsed), clock);
        }
        Variables dy, next, slope, error;
        rhs(y, dy, t);
        Real const uScale = std::sqrt(polynomial(model, y[0]).amplitude);
        // Limit fractional changes even in contraction, before evaluating any RK stages.
        Real const limit = ScaleFactor::maxStepFraction / (model.hubbleConstant * dy[4] * uScale);
        h = std::copysign(std::min({std::abs(h), std::abs(elapsed - t), limit}), elapsed);
        if (attempts == 100000 || t + h == t) {
            throw std::domain_error("Friedmann integration stalled or reached a singularity");
        }
        integrator.do_step(rhs, y, dy, t, next, slope, h, error);
        checkScale(next[0]);
        Real norm = 0;
        for (size_t i = 0; i < y.size(); ++i) {
            Real const scale = i == 1 ? uScale : std::max(std::abs(y[i]), std::abs(next[i]));
            Real const relative = error[i] == 0 ? 0 : std::abs(error[i]) / scale;
            if (!std::isfinite(relative) || !std::isfinite(next[i])) {
                throw std::overflow_error("Friedmann integration out of range");
            }
            norm = std::max(norm, relative);
        }
        constexpr Real tolerance = 2e-13;
        if (norm <= tolerance) {
            // Remove small constraint drift away from the ill-conditioned turning point.
            auto const p = polynomial(model, next[0]);
            if (p.value > 0) {
                Real const projected = std::copysign(std::sqrt(p.value), next[1]);
                if (std::abs(projected - next[1]) <= tolerance * uScale) {
                    next[1] = projected;
                }
            }
            t = h == elapsed - t ? elapsed : t + h;
            y = next;
        }
        h *= norm == 0 ? 4 : std::clamp(Real(0.9) * std::pow(tolerance / norm, Real(0.2)),
            Real(0.2), Real(4));
    }
    auto const finalP = polynomial(model, y[0]);
    if (!(std::abs(y[1] * y[1] - finalP.value) <= 1e-10 * finalP.amplitude)) {
        throw std::runtime_error("Integration lost the Friedmann constraint");
    }
    double const end = checked(y[0]);
    if constexpr (!std::is_same_v<Real, double>)
        checkScale(end);
    return {{end, checked(h0 * y[1] / y[0])}, checked(clock == Clock::physical ? elapsed : y[2]),
        checked(clock == Clock::conformal ? elapsed : y[3]),
        checked(clock == Clock::supercomoving ? elapsed : y[4])};
}

Interval ScaleFactor::advance(State start, double elapsed, Clock clock) const {
    validate(*this);
    checkScale(start.a);
    if (clock != Clock::physical && clock != Clock::conformal && clock != Clock::supercomoving) {
        throw std::invalid_argument("Unknown cosmological clock");
    }
    if (!std::isfinite(elapsed) || !std::isfinite(start.adot)) {
        throw std::invalid_argument("Scale evolution needs finite time and derivative");
    }
    if (hubbleConstant == 0) {
        if (start.adot != rate) {
            throw std::invalid_argument("Inconsistent linear expansion rate");
        }
        return linearInterval(start, elapsed, clock);
    }

    if (curvatureOnly(*this)) {
        long double const u = static_cast<long double>(start.adot) / hubbleConstant;
        if (std::abs(u * u - 1) > 1.e-10L)
            throw std::domain_error("Initial expansion rate violates Friedmann constraint");
        return linearInterval({start.a, std::copysign(hubbleConstant, start.adot)}, elapsed, clock);
    }

    // Bound |a * adot / H0| before squaring even for inconsistent input rates.
    if (needsWide(start.a) || needsWide(hubbleConstant) || std::abs(start.adot) > 0x1p127 ||
        (elapsed != 0 && needsWide(std::abs(elapsed))))
        return friedmannInterval(*this, start, static_cast<long double>(elapsed), clock);
    return friedmannInterval(*this, start, elapsed, clock);
}

double ScaleFactor::stepFrequency(double a) const {
    return frequency(*this, a);
}

// Choose a common synchronization interval. The Euler CFL is in supercomoving
// time, whereas requested output and checkpoint times are physical.
Interval ScaleFactor::step(State start, double remaining, double cflLimit) const {
    // A stationary mesh can supply an infinite CFL limit. The requested
    // physical interval must still be finite before either cap is applied.
    if (!(remaining >= 0 && std::isfinite(remaining) && cflLimit >= 0)) {
        throw std::invalid_argument("Invalid cosmological step bounds");
    }
    double const a = start.a;
    long double const limit = frequency(*this, a);
    double const dt = limit == 0 ? remaining : std::min<long double>(remaining, maxStepFraction / limit);
    // Try the likely limiting clock first. The fractional change cap keeps
    // either trial away from collapse or the finite drift horizon.
    if (static_cast<long double>(cflLimit) * a * a < dt) {
        auto const trial = advance(start, cflLimit, Clock::supercomoving);
        return trial.physical <= dt ? trial : advance(start, dt);
    }
    auto const trial = advance(start, dt);
    return trial.supercomoving <= cflLimit ? trial : advance(start, cflLimit, Clock::supercomoving);
}

}    // namespace cosmology
