// Finite-flight, local single-photon conversion. See docs/kinetic_magnetic_pairs.md.
#pragma once

#include <cmath>
#include <numbers>
#include <stdexcept>
#include <utility>

#include "kinetic_magnetic_pairs_rates.hpp"

namespace radiation::magnetic {

// Dimensionless momenta (m_e c). The longitudinal axis is +B, the first
// transverse axis points along the incident photon's projection.
struct Lepton {
    double parallel, perpendicular;
    int level;

    double gamma() const {
        return std::sqrt(1 + parallel * parallel + perpendicular * perpendicular);
    }
};

struct Secondary {
    double energy, parallel, transverse1, transverse2;
};

struct Pair {
    Lepton electron, positron;
    double weight;    // number of each species
    double distanceCm;
    double recoil1, recoil2;    // impulse per incident photon on the field
};

namespace detail {

inline double unit(double u) {
    if (!(u >= 0 && u < 1)) {
        throw std::invalid_argument("Expected a uniform deviate in [0,1)");
    }
    return u;
}

// Conditional branching uses local rates at the interaction, never the
// integrated channel fractions over an optically thick step.
inline Channel select(double w, double b, double epsilon, Mode mode, double u) {
    double const total = rate(w, w, b, epsilon, mode);
    if (!(total > 0)) {
        throw std::domain_error("No active channel at conversion point");
    }
    double target = u * total;
    Channel result{};
    channels(w, b, mode, [&](Channel c) {
        if (target >= 0) {
            double const opacity = point(c, w, b, epsilon, mode);
            if (opacity > 0) {
                result = c;
                target -= opacity;
            }
        }
    });
    return result;
}

// A moving ray can convert within one ulp of its initial angle. In that
// case integrate the leading 1/sqrt(w-threshold) term analytically.
inline double prefix(double start, double at, double change, double b, double epsilon, Mode mode) {
    if (at != start) {
        return rate(start, at, b, epsilon, mode);
    }
    double sum = 0;
    channels(start, b, mode, [&](Channel c) {
        if (start != c.threshold) {
            sum += point(c, start, b, epsilon, mode);
        } else if (change > 0) {
            sum += 2 * numerator(c, start, b, epsilon, mode) /
                (std::sqrt(change) * momentumScale(c, start));
        }
    });
    return sum;
}

inline Pair daughters(Channel c, double w, double b, double epsilon, double count,
    double distance, int along, double choice) {
    double const sine = w / epsilon;
    double const cosine = along * std::sqrt((1 - sine) * (1 + sine));
    double const p = std::sqrt(w - c.threshold) * momentumScale(c, w);
    double const offset = (c.j - c.k) * b / w;
    double const signedP = choice < .5 ? p : -p;
    auto const boost = [&](int level, double energy, double momentum) {
        return Lepton{(momentum + cosine * energy) / sine, std::sqrt(2 * level * b), level};
    };
    auto const high = boost(c.j, .5 * w + offset, signedP);
    auto const low = boost(c.k, .5 * w - offset, -signedP);
    bool const swap = (choice >= .25 && choice < .5) || choice >= .75;
    return {swap ? low : high, swap ? high : low, count, distance, w, 0};
}

}    // namespace detail

// Use only when the fundamental radiative lifetime is short on the
// resolved scales. No second cooling of the resulting ground state.
// Baring, Gonthier & Harding (2005), Eqs. (2)-(7), in the excited
// particle's zero-parallel-momentum frame. Spin averaged, uniform azimuth.
template <class Uniform>
[[nodiscard]] inline Secondary decayFundamental(Pair &pair, bool electron, Uniform &&uniform) {
    Lepton &l = electron ? pair.electron : pair.positron;
    if (l.level != 1 || !(l.perpendicular > 0)) {
        throw std::domain_error("Expected a first excited lepton");
    }
    double const twoB = l.perpendicular * l.perpendicular;
    double const m2 = 1 + twoB, m = std::sqrt(m2);
    for (int trial = 0; trial < 128; ++trial) {
        double const mu = 2 * detail::unit(uniform()) - 1;
        double const xi = std::sqrt((1 + twoB * mu * mu) / m2);
        double const f = 1 / (1 + xi);
        // exp[-(1-xi)/(1+xi)]/(1+xi)^2 <= 1/e, and m^2-1/xi <= 2b.
        double const acceptance = (m2 - 1 / xi) / twoB * f * f * std::exp(2 * xi * f);
        if (detail::unit(uniform()) >= acceptance) {
            continue;
        }
        double const phi = (2 * std::numbers::pi) * detail::unit(uniform());
        double const omega = twoB * f / m;
        double const transverse = omega * std::sqrt((1 - mu) * (1 + mu));
        // Boost light-cone components to resolve backward photons even
        // when gamma and |p_parallel| round to the same number.
        double const sign = std::copysign(1., l.parallel);
        double const doppler = (l.gamma() + std::abs(l.parallel)) / m;
        double const forward = .5 * omega * (1 + sign * mu) * doppler;
        double const backward = .5 * omega * (1 - sign * mu) / doppler;
        Secondary const photon{forward + backward, sign * (forward - backward),
            transverse * std::cos(phi), transverse * std::sin(phi)};
        l = {l.parallel - photon.parallel, 0, 0};
        pair.recoil1 -= photon.transverse1;
        pair.recoil2 -= photon.transverse2;
        return photon;
    }
    throw std::runtime_error("Cyclotron emission sampler exhausted");
}

// One independent ray packet. Sample its optical budget with -log(U),
// U uniform in (0,1). A mixed beam uses separate weights in the two modes.
class Ray {
public:
    Ray(double epsilon, Mode mode, double weight, double opticalBudget)
      : epsilon_(epsilon), mode_(mode), weight_(weight), remaining_(opticalBudget) {
        detail::validate(epsilon, mode, {0, 0, 0, 0, 0, 1});
        if (!(weight > 0 && std::isfinite(weight) && opticalBudget > 0 && std::isfinite(opticalBudget))) {
            throw std::invalid_argument("Invalid photon count or interaction depth");
        }
    }

    Ray(Ray &&other) noexcept
      : epsilon_(other.epsilon_), mode_(other.mode_), weight_(std::exchange(other.weight_, 0)),
        remaining_(std::exchange(other.remaining_, 0)), distance_(other.distance_) {}

    Ray(Ray const &) = delete;
    Ray &operator=(Ray const &) = delete;

    double weight() const {
        return weight_;
    }
    double distanceCm() const {
        return distance_;
    }
    double elapsedSeconds() const {
        return distance_ / lightSpeed;
    }
    double remainingDepth() const {
        return remaining_;
    }

    // Returns true only on conversion. Supply an independent [0,1) generator
    // and an atomic sink. Rejection by a throwing sink leaves the ray intact.
    template <class Uniform, class Sink>
    [[nodiscard]] bool advance(Segment const &s, Uniform &&uniform, Sink &&sink) {
        if (weight_ == 0) {
            throw std::logic_error("Photon already converted");
        }
        detail::validate(epsilon_, mode_, s);
        if (s.seconds == 0) {
            return false;
        }
        double const length = s.seconds * lightSpeed;
        double const b = s.gauss / criticalGauss;
        double const start = epsilon_ * s.sineBegin, finish = epsilon_ * s.sineEnd;
        double const limit = detail::ceiling(b);
        if (b > 0 && (start > limit || (start == limit && finish == start))) {
            throw std::domain_error("Ray starts outside resolved Landau levels");
        }
        // An increasing-angle step may convert before reaching the limit.
        bool const clipped = b > 0 && finish > limit;
        double const end = clipped ? limit : finish;
        double const path = clipped ? length * ((end - start) / (finish - start)) : length;
        double const depth = path * detail::rate(start, end, b, epsilon_, mode_);
        if (depth < remaining_) {
            if (clipped) {
                throw std::domain_error("Unconverted ray exits resolved Landau levels");
            }
            remaining_ -= depth;
            distance_ += length;
            return false;
        }

        double fraction = remaining_ / depth;
        double w = start;
        if (start != end) {
            // Invert the monotone accumulated hazard. The upper bracket
            // remains on the absorbing side even at a very sharp onset.
            double lo = 0, hi = 1;
            w = end;
            for (int i = 0; i < 64; ++i) {
                double const mid = .5 * (lo + hi);
                double const t = mid * mid;
                double const at = std::lerp(start, end, t);
                if (mid == lo || mid == hi) {
                    break;
                }
                double const rate = detail::prefix(start, at, (end - start) * t, b, epsilon_, mode_);
                if (path * t * rate < remaining_) {
                    lo = mid;
                } else {
                    hi = mid;
                    w = at;
                }
            }
            fraction = hi * hi;
            // At equality use the one-sided rate from the occupied path.
            double const toward = w == start ? end : start;
            detail::channels(w, b, mode_, [&](detail::Channel c) {
                if (w == c.threshold) {
                    w = std::nextafter(w, toward);
                }
            });
        }
        auto const channel = detail::select(w, b, epsilon_, mode_, detail::unit(uniform()));
        double const distance = distance_ + path * fraction;
        sink(detail::daughters(channel, w, b, epsilon_, weight_, distance, s.along, detail::unit(uniform())));
        distance_ = distance;
        remaining_ = weight_ = 0;
        return true;
    }

private:
    double epsilon_;
    Mode mode_;
    double weight_, remaining_, distance_ = 0;
};

}    // namespace radiation::magnetic
