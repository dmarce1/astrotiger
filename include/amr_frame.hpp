// Expansion and rotation of the 3D AMR hierarchy at one physical time.
#pragma once

#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>

#include "cosmology.hpp"
#include "face.hpp"
#include "options.hpp"

class AmrFrame {
public:
    using Vector = std::array<double, 3>;

    explicit AmrFrame(double time, Options::Grid const& grid = getOptions().grid)
      : length_(grid.boxLength)
      , omega_{grid.omega.x, grid.omega.y, grid.omega.z}
      , identity_(time == 0 || !grid.omega.rotating()) {
        if (!(length_ > 0 && std::isfinite(length_) && std::isfinite(time))) {
            throw std::invalid_argument("AMR needs finite time and positive finite grid.boxLength");
        }
        constexpr double max = std::numeric_limits<double>::max();
        auto const interval = grid.scale.advance(grid.scale.state(grid.scale.initial), time);
        scale_ = interval.end;
        long double const length = length_;
        if (!(scale_.a * length <= max && std::abs(scale_.adot) * length <= max &&
                scale_.a * length_ > 0)) {
            throw std::invalid_argument("AMR scale must give finite lengths and velocities");
        }
        if (!grid.omega.rotating()) {
            return;
        }
        if (!(std::isfinite(omega_[0]) && std::isfinite(omega_[1]) && std::isfinite(omega_[2]))) {
            throw std::invalid_argument("AMR grid.omega components must be finite");
        }
        // Form the norm in wider precision before normalizing even tiny angular velocities.
        long double const rate =
            std::hypot(static_cast<long double>(omega_[0]), omega_[1], omega_[2]);
        bool const driftClock = grid.omega.clock == RotationClock::supercomoving;
        long double const a = scale_.a;
        long double const perTime = driftClock ? 1 / (a * a) : 1;
        if (
#ifndef NDEBUG
            !std::isfinite(rate) ||
#endif
            rate * perTime * boxLength() > max ||
            (driftClock && rate * perTime > max)) {
            throw std::invalid_argument("AMR grid.omega must give finite mesh velocities");
        }
        // The integrated angle uses s(t), but the instantaneous velocity uses ds/dt.
        if (driftClock) {
            for (double& w : omega_) {
                w *= perTime;
            }
        }
        if (identity_) {
            return;
        }
        // The furthest rotated corner lies at most half a diagonal from the center.
        if (0.5 * std::numbers::sqrt3 * boxLength() > max - 0.5 * length_) {
            throw std::invalid_argument("AMR grid.boxLength can overflow rotated coordinates");
        }
        // Rodrigues' formula. The half angle avoids cancellation in 1 - cos(theta).
        long double const halfAngle = rate * (driftClock ? interval.supercomoving : time) / 2;
        double const sine = std::sin(halfAngle);
        double const s = 2 * sine * std::cos(halfAngle);
        double const h = 2 * sine * sine;
        double const c = 1 - h;
        double const x = grid.omega.x / rate;
        double const y = grid.omega.y / rate;
        double const z = grid.omega.z / rate;
        rows_[0] = {c + h * x * x, h * x * y - s * z, h * x * z + s * y};
        rows_[1] = {h * y * x + s * z, c + h * y * y, h * y * z - s * x};
        rows_[2] = {h * z * x - s * y, h * z * y + s * x, c + h * z * z};
    }

    double boxLength() const {
        return scale_.a * length_;
    }

    cosmology::State scale() const {
        return scale_;
    }

    // Factors for momentum, density, total energy and entropy tracer, in Euler field order.
    static std::array<double, 6> supercomovingFactors(double a) {
        // Check the largest exponent before forming a^5 or its inverse in double.
        long double const fifth = static_cast<long double>(a) * a * a * a * a;
        constexpr double max = std::numeric_limits<double>::max();
        if (!(fifth > 1.0L / max && fifth <= max)) {
            throw std::overflow_error("AMR supercomoving units out of range");
        }
        double const volume = a * a * a;
        double const momentum = volume * a;
        return {momentum, momentum, momentum, volume, static_cast<double>(fifth), volume};
    }

    // Preserve x, y, z accumulation order for both frame transforms and
    // Silo momentum output. Keep the antisymmetric products separate.
    static double component(Vector const &row, double x, double y, double z) {
        return std::fma(row[2], z, std::fma(row[1], y, row[0] * x));
    }

    Vector toInertialVector(Vector const& v) const {
        if (identity_) {
            return v;
        }
        Vector result;
        for (int d = 0; d < 3; ++d) {
            result[d] = component(rows_[d], v[0], v[1], v[2]);
        }
        return result;
    }

    Vector toGridVector(Vector const& v) const {
        if (identity_) {
            return v;
        }
        Vector result;
        for (int d = 0; d < 3; ++d) {
            result[d] = component({rows_[0][d], rows_[1][d], rows_[2][d]}, v[0], v[1], v[2]);
        }
        return result;
    }

    Vector toInertialPosition(Vector const& gridPoint) const {
        if (identity_ && scale_.a == 1) {
            return gridPoint;
        }
        auto r = toInertialVector(shift(gridPoint, -1));
        for (double& x : r) {
            x *= scale_.a;
        }
        return shift(r, 1);
    }

    Vector toGridPosition(Vector const& point) const {
        if (identity_ && scale_.a == 1) {
            return point;
        }
        auto r = toGridVector(shift(point, -1));
        for (double& x : r) {
            x /= scale_.a;
        }
        return shift(r, 1);
    }

    Vector normal(Face<3> face) const {
        Vector n{};
        n[face.dimension()] = face.direction();
        return toInertialVector(n);
    }

    // Physical point and velocity in the inertial basis.
    Vector meshVelocity(Vector const& point) const {
        auto const r = shift(point, -1);
        auto velocity = rotationVelocity(r);
        // The Hubble rate may exceed double range even when all physical
        // mesh velocities are finite, including zero at the center.
        long double const expansion = static_cast<long double>(scale_.adot) / scale_.a;
        for (int d = 0; d < 3; ++d) {
            velocity[d] += expansion * r[d];
        }
        return velocity;
    }

    Vector toGridVelocity(Vector const& point, Vector velocity) const {
        auto const mesh = meshVelocity(point);
        for (int d = 0; d < 3; ++d) {
            // The difference can exceed double range before division by a.
            constexpr double halfMax = std::numeric_limits<double>::max() / 2;
            if (scale_.a > 1 && (std::abs(velocity[d]) > halfMax || std::abs(mesh[d]) > halfMax))
                velocity[d] = (0.5 * velocity[d] - 0.5 * mesh[d]) / (0.5 * scale_.a);
            else
                velocity[d] = (velocity[d] - mesh[d]) / scale_.a;
        }
        return toGridVector(velocity);
    }

    Vector toInertialVelocity(Vector const& gridPoint, Vector gridVelocity) const {
        // Keep the rotated displacement centered. Translating it to the
        // box center and back can erase a small but fast-moving offset.
        auto const r = toInertialVector(shift(gridPoint, -1));
        auto const spin = rotationVelocity({scale_.a * r[0], scale_.a * r[1], scale_.a * r[2]});
        auto velocity = toInertialVector(gridVelocity);
        for (int d = 0; d < 3; ++d) {
            double const mesh = spin[d] + scale_.adot * r[d];
            // A large product can cancel against the mesh velocity. Fuse
            // only where the two factors could produce an overflowing product.
            if (scale_.a >= 0x1p512 || std::abs(velocity[d]) >= 0x1p512)
                velocity[d] = std::fma(scale_.a, velocity[d], mesh);
            else
                velocity[d] = scale_.a * velocity[d] + mesh;
        }
        return velocity;
    }

private:
    Vector rotationVelocity(Vector const& r) const {
        return {omega_[1] * r[2] - omega_[2] * r[1], omega_[2] * r[0] - omega_[0] * r[2],
            omega_[0] * r[1] - omega_[1] * r[0]};
    }

    Vector shift(Vector point, double sign) const {
        for (double& x : point) {
            x += sign * (0.5 * length_);
        }
        return point;
    }

    double length_;
    cosmology::State scale_;
    Vector omega_;
    bool identity_;
    std::array<Vector, 3> rows_{};
};
