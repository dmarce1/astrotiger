#pragma once

#include <numbers>
#include <stdexcept>

#include "mcfld/radiation_frame.hpp"

namespace mcfld {
namespace moving_interface {

    struct Coefficients {
        Velocity leakage;
        double acceptance;
    };

    inline void validateNormal(Vec3 const& normal) {
#ifndef NDEBUG
        for (double component : normal) {
            if (!std::isfinite(component)) {
                throw std::invalid_argument("interface normal must be finite and unit length");
            }
        }
#endif
        double const norm = std::sqrt(radiation_frame::dot(normal, normal));
        if (!std::isfinite(norm) || std::abs(norm - 1.0) > 1.0e-12) {
            throw std::invalid_argument("interface normal must be finite and unit length");
        }
    }

    inline Vec3 axisNormal(int axis, int side) {
        if (axis < 0 || axis >= 3 || (side != -1 && side != 1)) {
            throw std::invalid_argument("interface axis/side must identify a Cartesian face");
        }
        Vec3 result{};
        result[axis] = static_cast<double>(side);
#ifndef NDEBUG
        validateNormal(result);
#endif
        return result;
    }

namespace detail {

    // Fixed-grid-face currents normalized to the Newtonian reservoir E_com/gamma.
    // The current upwind advective closure remains admissible at large tau*v/c.
    // For clipped cells width=2*normalDistance and sigma is the P1 segment average,
    // so sigma*width equals twice the integrated owner normal optical resistance.
    inline Coefficients coefficients(VelocityVector const& velocity, Velocity lightSpeed,
        Extinction sigma, Length width, Vec3 const& outwardNormal) {
        double const gamma = radiation_frame::lorentzFactor(velocity, lightSpeed);
        double const b = gamma * radiation_frame::dot(velocity, outwardNormal) / lightSpeed;
        double const a = std::sqrt(1.0 + b * b);
        Velocity const outgoing = lightSpeed * (a + b) * (a + b) / (4.0 * a * gamma);
        Velocity const incoming = lightSpeed * (a - b) * (a - b) / (4.0 * a * gamma);
        Velocity const k = 2.0 * lightSpeed / (3.0 * sigma * width);
        Velocity const currentVelocity = radiation_frame::dot(velocity, outwardNormal);
        Velocity const outwardVelocity = std::max(currentVelocity, Velocity{});
        Velocity const inwardVelocity = std::min(currentVelocity, Velocity{});
        Velocity const denominator = k + outgoing + incoming - inwardVelocity;
        return {(outgoing + incoming) * (k + outwardVelocity) / denominator,
            2.0 * (k - inwardVelocity) / denominator};
    }

    // Sample comoving photon directions by their positive energy current through
    // a fixed lab face. Boosting a plain cosine hemisphere would incorrectly omit
    // directions swept across that face by material motion.
    inline Vec3 direction(VelocityVector const& velocity, Velocity lightSpeed,
        Vec3 const& outwardNormal, double radialSample, double azimuthSample) {
        double const gamma = radiation_frame::lorentzFactor(velocity, lightSpeed);
        Vec3 beta{};
        for (int d = 0; d < 3; ++d) {
            beta[d] = velocity[d] / lightSpeed;
        }
        double const normalBeta = radiation_frame::dot(beta, outwardNormal);
        double const b = gamma * normalBeta;
        double const a = std::sqrt(1.0 + b * b);
        Vec3 normal{};
        double const coefficient = gamma * gamma / (gamma + 1.0) * normalBeta;
        for (int d = 0; d < 3; ++d) {
            normal[d] = coefficient * beta[d] + outwardNormal[d];
        }
        for (double& component : normal) {
            component /= a;
        }
        Vec3 tangent{};
        int const pivot = std::abs(normal[0]) < 0.8 ? 0 : 1;
        tangent[pivot] = 1.0;
        double const projection = normal[pivot];
        for (int d = 0; d < 3; ++d) {
            tangent[d] -= projection * normal[d];
        }
        double const inverseNorm = 1.0 / std::sqrt(radiation_frame::dot(tangent, tangent));
        for (double& component : tangent) {
            component *= inverseNorm;
        }
        Vec3 const bitangent{normal[1] * tangent[2] - normal[2] * tangent[1],
            normal[2] * tangent[0] - normal[0] * tangent[2],
            normal[0] * tangent[1] - normal[1] * tangent[0]};
        double const minimum = -b / a;
        double const mu = minimum + (1.0 - minimum) * std::sqrt(radialSample);
        double const sine = std::sqrt(std::max(0.0, 1.0 - mu * mu));
        Angle const phi = units::make<Angle>(2.0 * std::numbers::pi) * azimuthSample;
        auto const cosinePhi = units::cos(phi);
        auto const sinePhi = units::sin(phi);
        Vec3 result{};
        for (int d = 0; d < 3; ++d) {
            result[d] = mu * normal[d] + sine * (cosinePhi * tangent[d] + sinePhi * bitangent[d]);
        }
        return result;
    }

    inline Vec3 meanDirection(
        VelocityVector const& velocity, Velocity lightSpeed, Vec3 const& outwardNormal) {
        double const gamma = radiation_frame::lorentzFactor(velocity, lightSpeed);
        double const normalBeta = radiation_frame::dot(velocity, outwardNormal) / lightSpeed;
        double const b = gamma * normalBeta;
        double const a = std::sqrt(1.0 + b * b);
        double const coefficient = gamma * gamma / (gamma + 1.0) * normalBeta;
        double const meanMu = (2.0 - b / a) / 3.0;
        Vec3 result{};
        for (int d = 0; d < 3; ++d) {
            result[d] = coefficient * velocity[d] / lightSpeed + outwardNormal[d];
        }
        for (double& component : result) {
            component *= meanMu / a;
        }
        return result;
    }

}    // namespace detail

    // Check arbitrary normals at entry. The Cartesian overloads construct an
    // exact unit vector from the checked axis and side.
    inline Coefficients coefficients(VelocityVector const& velocity, Velocity lightSpeed,
        Extinction sigma, Length width, Vec3 const& outwardNormal) {
        validateNormal(outwardNormal);
        return detail::coefficients(velocity, lightSpeed, sigma, width, outwardNormal);
    }

    inline Vec3 direction(VelocityVector const& velocity, Velocity lightSpeed,
        Vec3 const& outwardNormal, double radialSample, double azimuthSample) {
        validateNormal(outwardNormal);
        return detail::direction(velocity, lightSpeed, outwardNormal, radialSample, azimuthSample);
    }

    inline Vec3 meanDirection(
        VelocityVector const& velocity, Velocity lightSpeed, Vec3 const& outwardNormal) {
        validateNormal(outwardNormal);
        return detail::meanDirection(velocity, lightSpeed, outwardNormal);
    }

    inline Coefficients coefficients(VelocityVector const& velocity, Velocity lightSpeed,
        Extinction sigma, Length width, int axis, int side) {
        return detail::coefficients(velocity, lightSpeed, sigma, width, axisNormal(axis, side));
    }

    inline Vec3 direction(VelocityVector const& velocity, Velocity lightSpeed, int axis, int side,
        double radialSample, double azimuthSample) {
        return detail::direction(
            velocity, lightSpeed, axisNormal(axis, side), radialSample, azimuthSample);
    }

    inline Vec3 meanDirection(
        VelocityVector const& velocity, Velocity lightSpeed, int axis, int side) {
        return detail::meanDirection(velocity, lightSpeed, axisNormal(axis, side));
    }

}    // namespace moving_interface
}    // namespace mcfld
