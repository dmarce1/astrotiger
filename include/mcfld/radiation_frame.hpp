#pragma once

#include <stdexcept>

#include "mcfld/core.hpp"

namespace mcfld {
namespace radiation_frame {

    // Packet positions and propagation directions are measured in the grid frame.
    // Material opacities, thermal emission and scattering are defined in the local
    // rest frame. These photon transforms are exact; the gas remains Newtonian.
    inline VelocityVector velocity(Conserved const& gas) {
        return {gas.momentum[0] / gas.density, gas.momentum[1] / gas.density,
            gas.momentum[2] / gas.density};
    }

    template <class A, class B>
    inline auto dot(Vector3<A> const& a, Vector3<B> const& b) {
        return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    }

    inline double lorentzFactor(VelocityVector const& velocity, Velocity lightSpeed) {
        double const betaSquared = dot(velocity, velocity) / (lightSpeed * lightSpeed);
        if (!(betaSquared >= 0.0 && betaSquared < 1.0)) {
            throw std::runtime_error("radiation requires a finite material speed below c");
        }
        return 1.0 / std::sqrt(1.0 - betaSquared);
    }

    // nu_comoving / nu_lab; the same factor transforms photon-bundle energies.
    inline double doppler(
        Vec3 const& labDirection, VelocityVector const& velocity, Velocity lightSpeed) {
        return lorentzFactor(velocity, lightSpeed) *
            (1.0 - dot(labDirection, velocity) / lightSpeed);
    }

    struct Photon {
        Energy energy;
        Vec3 direction;
    };

    inline Photon toLab(Energy comovingEnergy, Vec3 const& comovingDirection,
        VelocityVector const& velocity, Velocity lightSpeed) {
        double const gamma = lorentzFactor(velocity, lightSpeed);
        Vec3 const beta{
            velocity[0] / lightSpeed, velocity[1] / lightSpeed, velocity[2] / lightSpeed};
        double const projection = dot(beta, comovingDirection);
        double const factor = gamma * (1.0 + projection);
        // (gamma - 1) / beta^2 = gamma^2 / (gamma + 1), including beta = 0.
        double const coefficient = gamma + gamma * gamma / (gamma + 1.0) * projection;
        Photon result{comovingEnergy * factor, {}};
        for (int axis = 0; axis < 3; ++axis) {
            result.direction[axis] = (comovingDirection[axis] + coefficient * beta[axis]) / factor;
        }
        return result;
    }

    inline Photon toComoving(Energy labEnergy, Vec3 const& labDirection,
        VelocityVector const& velocity, Velocity lightSpeed) {
        return toLab(
            labEnergy, labDirection, {-velocity[0], -velocity[1], -velocity[2]}, lightSpeed);
    }

    // This is a stress-energy moment on a fixed grid-time slice, not the energy of
    // an individual photon bundle. The second Doppler factor must not be omitted.
    inline Energy comovingCensusEnergy(
        Packet const& packet, Conserved const& gas, Velocity lightSpeed) {
        double const factor = doppler(packet.direction, velocity(gas), lightSpeed);
        return packet.energy * factor * factor;
    }

}    // namespace radiation_frame
}    // namespace mcfld
