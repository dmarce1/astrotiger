// Uniform expansion of a periodic box. All clocks use the caller's time unit.
#pragma once

namespace cosmology {

enum class Clock { physical, conformal, supercomoving };

struct State {
    double a;
    double adot;    // da/dt in physical time

    double hubble() const {
        return adot / a;
    }
    double conformalDerivative() const {
        return a * adot;
    }
};

struct Interval {
    State end;
    double physical;         // integral dt
    double conformal;        // integral dt/a
    double supercomoving;    // integral dt/a^2
};

struct ScaleFactor {
    double initial = 1;
    double rate = 0;    // Constant da/dt when H0 is zero.
    double hubbleConstant = 0;
    double omegaRadiation = 0;
    double omegaMatter = 0.3;
    double omegaCurvature = 0;
    double omegaLambda = 0.7;
    bool contracting = false;

    bool operator==(ScaleFactor const&) const = default;
    bool enabled() const {
        return *this != ScaleFactor{};
    }

    // Choose the initial branch once. Subsequent evolution can pass through turnaround.
    State at(double physicalTime) const;
    State state(double a) const;
    double acceleration(double a) const;
    // Absolute Friedmann components bound the variation even at turnaround.
    static constexpr double maxStepFraction = 0.1;
    double stepFrequency(double a) const;
    Interval advance(State start, double elapsed, Clock clock = Clock::physical) const;
    Interval step(State start, double remaining, double cflLimit) const;
};

}    // namespace cosmology
