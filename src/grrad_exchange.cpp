#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "grrad.hpp"
#include "grrad_validated.hpp"

namespace grrad {
namespace {

using Matrix = std::array<State, 4>;

double norm(State const &u) {
    return std::max({std::abs(u[0]), std::abs(u[1]), std::abs(u[2]), std::abs(u[3])});
}

State solve(Matrix a, State b) {
    for (int k = 0; k < 4; ++k) {
        int pivot = k;
        for (int i = k + 1; i < 4; ++i) {
            if (std::abs(a[i][k]) > std::abs(a[pivot][k])) {
                pivot = i;
            }
        }
        std::swap(a[k], a[pivot]);
        std::swap(b[k], b[pivot]);
        if (!(std::abs(a[k][k]) > 0)) {
            throw std::runtime_error("Singular GR radiation exchange Jacobian");
        }
        for (int i = k + 1; i < 4; ++i) {
            double const m = a[i][k] / a[k][k];
            for (int j = k + 1; j < 4; ++j) {
                a[i][j] -= m * a[k][j];
            }
            b[i] -= m * b[k];
        }
    }
    for (int i = 3; i >= 0; --i) {
        for (int j = i + 1; j < 4; ++j) {
            b[i] -= a[i][j] * b[j];
        }
        b[i] /= a[i][i];
    }
    return b;
}

void validateExchange(Opacity const &opacity, double dt) {
    if (!(dt >= 0 && std::isfinite(dt))) {
        throw std::invalid_argument("Invalid GR radiation exchange timestep");
    }
    detail::validateOpacity(opacity.absorption, opacity.scattering);
}

// Eliminate the gas unknowns by conservation. Solve in an orthonormal
// frame so all four rows have the same units, including on skew grids.
template <class Point, class Gas>
int exchangeStep(fo_ccz4::State const &g, State &u, Gas &gas, Opacity const &opacity, double dt) {
    Frame const frame(g);
    auto const initial = frame.m1(u);
    auto const material = [&](Gas const &trial) {
        Point const point(g, trial, opacity.gamma);
        auto const &v = point.primitive;
        auto const m = detail::thermalMaterial(opacity, frame, {v.rho, v.velocity, v.pressure});
        detail::validateThermal(m);
        return m;
    };
    auto const matter = material(gas);
    double const h = dt * frame.adm.lapse;
    if (h == 0 || matter.absorption + matter.scattering == 0) {
        return 0;
    }
    State const old{initial.energy, initial.flux[0], initial.flux[1], initial.flux[2]};
    auto const packed = [&](State const &x) {
        return frame.pack(x[0], {x[1], x[2], x[3]});
    };
    auto const remaining = [&](State const &next) {
        Gas trial = gas;
        trial[valencia::tau] += u[0] - next[0];
        for (int i = 0; i < 3; ++i) {
            trial[i] += u[i + 1] - next[i + 1];
        }
        return trial;
    };
    auto const evaluate = [&](State const &x, Gas const &trial, State &r) {
        try {
            auto const m = m1(x[0], {x[1], x[2], x[3]});
            Force const f = detail::interactionValidated(m, material(trial));
            r[0] = x[0] - old[0] - h * f.energy;
            for (int i = 0; i < 3; ++i) {
                r[i + 1] = x[i + 1] - old[i + 1] - h * f.momentum[i];
            }
            return std::ranges::all_of(r, [](double a) { return std::isfinite(a); });
        } catch (std::domain_error const &) {
            return false;
        }
    };
    auto const residual = [&](State const &x, State &r) {
        return evaluate(x, remaining(packed(x)), r);
    };
    double const scale = std::max(old[0], gas[valencia::tau] / frame.volume);
    State x = old, r{};
    if (!residual(x, r)) {
        throw std::domain_error("Inadmissible GR radiation exchange data");
    }
    double const eps = std::numeric_limits<double>::epsilon();
    bool restarted = false;
    for (int iteration = 0; iteration < 50; ++iteration) {
        double const err = norm(r);
        double const tol = 128 * eps * (scale + h * (matter.absorption + matter.scattering) * x[0]);
        if (err <= tol) {
            if (iteration > 0) {
                auto const next = packed(x);
                gas = remaining(next);
                u = next;
            }
            return iteration;
        }
        // At vacuum and on the streaming boundary take derivatives from
        // inside the realizable cone, including the transverse columns.
        State center = x, rc = r;
        double step = 1.e-7 * std::max(x[0], std::min(scale, err));
        Matrix a{};
        for (int trial = 0; ; ++trial, step *= 0.25) {
            if (trial == 30 || !(step > 0)) {
                throw std::runtime_error("GR radiation exchange has no physical Jacobian stencil");
            }
            center[0] = std::max(x[0], std::hypot(x[1], x[2], x[3]) + 2 * step);
            if (!residual(center, rc)) {
                continue;
            }
            bool valid = true;
            for (int j = 0; j < 4; ++j) {
                State test = center, side{};
                test[j] += step;
                if (!residual(test, side)) {
                    valid = false;
                    break;
                }
                for (int i = 0; i < 4; ++i) {
                    a[i][j] = (side[i] - rc[i]) / step;
                }
            }
            if (valid) {
                break;
            }
        }
        State const correction = solve(a, r);
        double fraction = 1;
        for (; fraction >= 1.e-10; fraction *= 0.5) {
            State trial{}, value{};
            for (int i = 0; i < 4; ++i) {
                trial[i] = x[i] - fraction * correction[i];
            }
            // A sub-ulp Newton step in radiation energy can still resolve a
            // change in the much smaller gas energy. Check all four equations
            // on that pair before committing either state.
            if (fraction == 1 && trial == x) {
                auto const next = packed(x);
                auto balanced = remaining(next);
                balanced[valencia::tau] += frame.volume * correction[0];
                if (evaluate(x, balanced, value) && norm(value) <= tol) {
                    gas = balanced;
                    u = next;
                    return iteration + 1;
                }
                throw std::runtime_error("GR radiation exchange line search failed");
            }
            if (residual(trial, value) && norm(value) < err) {
                x = trial;
                r = value;
                break;
            }
        }
        if (fraction < 1.e-10) {
            // A Newton direction can run into the streaming boundary. Retry
            // once from a flux damped at fixed energy. Only the initial guess
            // changes, never the old state or the full backward Euler step.
            if (!restarted && matter.scattering > 0) {
                restarted = true;
                x = old;
                double const damping = 1 / (1 + h * (matter.absorption + matter.scattering));
                for (int i = 1; i < 4; ++i) {
                    x[i] *= damping;
                }
                if (residual(x, r) && norm(r) < err) {
                    continue;
                }
            }
            throw std::runtime_error("GR radiation exchange line search failed");
        }
    }
    throw std::runtime_error("GR radiation exchange failed to converge");
}

} // namespace

Material detail::thermalMaterial(Opacity const &opacity, Frame const &frame,
    valencia::Primitive const &gas) {
    if (!(gas.rho > 0 && gas.pressure > 0 && opacity.gamma > 1 && opacity.gamma <= 2)) {
        throw std::domain_error("GR thermal exchange requires a physical gamma-law gas");
    }
    double const t = gas.pressure / gas.rho;
    return {frame.toLocal(gas.velocity), opacity.absorption, opacity.scattering,
        opacity.radiationConstant * t * t * t * t};
}

Material Opacity::at(Frame const &frame, valencia::Primitive const &gas) const {
    auto const m = detail::thermalMaterial(*this, frame, gas);
    m.validate();
    return m;
}

int exchange(fo_ccz4::State const &g, State &u, valencia::Conserved &gas,
    Opacity const &opacity, double dt) {
    validateExchange(opacity, dt);
    return detail::exchangeValidated(g, u, gas, opacity, dt);
}

int detail::exchangeValidated(fo_ccz4::State const &g, State &u, valencia::Conserved &gas,
    Opacity const &opacity, double dt) {
    return exchangeStep<valencia::Point>(g, u, gas, opacity, dt);
}

namespace detail {

void validateGrayOpacity(Opacity const &opacity) {
    validateOpacity(opacity.absorption, opacity.scattering);
}

int exchangeValidated(fo_ccz4::State const &g, State &u, grmhd::Conserved &gas,
    Opacity const &opacity, double dt) {
    return exchangeStep<grmhd::Point>(g, u, gas, opacity, dt);
}

} // namespace detail

int exchange(fo_ccz4::State const &g, State &u, grmhd::Conserved &gas,
    Opacity const &opacity, double dt) {
    validateExchange(opacity, dt);
    return detail::exchangeValidated(g, u, gas, opacity, dt);
}

} // namespace grrad
