// A change of angular velocity about the binary's fixed z axis.
#pragma once

namespace problems::self_gravity {

struct FrameChange {
    double omega, delta;

    // An unresolved pair supplies no new frequency. A resolved orbit can
    // have zero or even negative angular velocity.
    FrameChange(double previous, double separation, double orbital)
      : omega(separation > 0 ? orbital : previous)
      , delta(omega - previous) {}

    // Inertial momentum is unchanged. Including the centrifugal potential,
    // the energy in this frame is E_inertial - omega * J_inertial.
    double work(double angular) const {
        return -delta * angular;
    }

    // FARGO3D, Eq. (44), in Cartesian coordinates relative to the axis.
    // Transform gas energy by the kinetic difference at fixed internal energy.
    void apply(auto &cell, double x, double y) const {
        double const vx = delta * y, vy = -delta * x;
        cell[4] += vx * cell[0] + vy * cell[1] + 0.5 * cell[3] * (vx * vx + vy * vy);
        cell[0] += cell[3] * vx;
        cell[1] += cell[3] * vy;
    }
};

}    // namespace problems::self_gravity
