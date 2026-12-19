// Radiation moments, M1 characteristic speeds and HLL fluxes.
/******************************************************************************
 Copyright (C) 2024  Dominic C. Marcello
*******************************************************************************/

#ifndef INCLUDE_RADIATIONSTATE_HPP_
#define INCLUDE_RADIATIONSTATE_HPP_

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <experimental/simd>
#include <limits>
#include <string>
#include <utility>
#include <vector>

#include "container_arithmetic.hpp"
#include "eigenvalues.hpp"
#include "util.hpp"

template <typename T, int dimensions = 3>
struct RadiationState : public std::array<T, 1 + dimensions> {
    static constexpr int kFluxIndex = 0;
    static constexpr int kFluxYIndex = 1;
    static constexpr int kFluxZIndex = 2;
    static constexpr int kEnergyIndex = dimensions;
    static constexpr int kFields = 1 + dimensions;
    using BaseType = std::array<T, kFields>;
    using value_type = T;
    using Speeds = Eigenvalues<T, kFields>;
    static constexpr int dimCount() noexcept {
        return dimensions;
    }
    static constexpr int fieldCount() noexcept {
        return kFields;
    }
    RadiationState() {}
    RadiationState(BaseType const& other) {
        ((BaseType&) (*this)).operator=(other);
    }
    RadiationState(RadiationState const& other) {
        *this = other;
    }
    RadiationState(T const& other) {
        for (auto& u : *this) {
            u = other;
        }
    }
    RadiationState(RadiationState&& other) {
        *this = std::move(other);
    }
    RadiationState& operator=(RadiationState const& other) {
        static_cast<BaseType&>(*this) = static_cast<BaseType const&>(other);
        return *this;
    }
    RadiationState& operator=(RadiationState&& other) {
        static_cast<BaseType&>(*this) = std::move(static_cast<BaseType&&>(other));
        return *this;
    }
    // Minus and plus waves have unit energy. The intervening transverse
    // waves each have unit flux along their own tangential axis.
    struct EigensysType {
        Speeds speeds;
        std::array<T, dimensions> beta;
        T minusOffset, plusOffset, invWidth;
        T normalFactor, transverse2, toEnergy, fromEnergy;
        decltype(T(0) == T(0)) streaming;
        int axis;

        BaseType con2char(BaseType const& jump) const {
            BaseType waves;
            T const normal = jump[axis] - beta[axis] * jump[kEnergyIndex];
            T energy = jump[kEnergyIndex];
            if constexpr (dimensions > 1) {
                // Eliminate the transverse energy contribution from the two outer waves.
                T const scaled = energy - normalFactor * normal;
                T dot(0);
                for (int i = 1; i < dimensions; ++i) {
                    int const d = i == axis ? 0 : i;
                    dot += beta[d] * jump[d];
                }
                T const transverse = fromEnergy * (dot - transverse2 * scaled);
                energy -= transverse;
                for (int i = 1; i < dimensions; ++i) {
                    int const d = i == axis ? 0 : i;
                    waves[i] = jump[d] - beta[d] * (scaled - transverse);
                }
            }
            waves.back() = (normal - minusOffset * energy) * invWidth;
            waves.front() = energy - waves.back();
            useConservedAtBeam(waves, jump);
            return waves;
        }

        RadiationState char2con(BaseType const& waves) const {
            RadiationState jump;
            T const normal = plusOffset * waves.back() + minusOffset * waves.front();
            T energy = waves.front() + waves.back();
            if constexpr (dimensions > 1) {
                T const scaled = energy - normalFactor * normal;
                T dot(0);
                for (int i = 1; i < dimensions; ++i) {
                    int const d = i == axis ? 0 : i;
                    dot += beta[d] * waves[i];
                    jump[d] = waves[i] + beta[d] * scaled;
                }
                energy += toEnergy * dot;
            }
            jump.setEnergy(energy);
            jump.setFlux(axis, normal + beta[axis] * energy);
            useConservedAtBeam(jump, waves);
            return jump;
        }

    private:
        // At exact free streaming the eigenbasis is singular. Limit those lanes
        // in conserved variables, preserving arbitrary jumps in either direction.
        void useConservedAtBeam(BaseType& output, BaseType const& input) const {
            if (std::experimental::any_of(streaming)) {
                for (int i = 0; i < kFields; ++i) {
                    std::experimental::where(streaming, output[i]) = input[i];
                }
            }
        }
    };

    Speeds eigenvalues(int const dim) const {
        return waveData(dim).speeds;
    }

    EigensysType eigenSystem(int const dim) const {
        using std::experimental::where;
        auto const data = waveData(dim);
        auto const streaming = data.g == T(0);
        T g = data.g;
        T width = T(2) * data.halfWidth;
        where(streaming, g) = T(1);
        where(streaming, width) = T(1);
        T const normal = g + data.transverse2;
        return {data.speeds, data.beta, data.shift - data.halfWidth, data.shift + data.halfWidth,
            T(1) / width, data.beta[dim] / normal, data.transverse2,
            T(2) / (normal + data.transverse2), T(2) / g, streaming, dim};
    }

    RadiationState flux(int const dim) const noexcept {
        using std::sqrt;
        T const energy = getEnergy();
        T const s = sqrt(T(4) - T(3) * (fluxSquared() / sqr(energy)));
        // Rationalizing 2 - s removes the singular direction vector at zero flux.
        T const beta = T(3) * getFlux(dim) / ((T(2) + s) * energy);
        RadiationState result;
        result.setEnergy(getFlux(dim));
        for (int d = 0; d < dimensions; ++d) {
            result[d] = beta * getFlux(d);
        }
        result[dim] += (s - T(1)) * energy / T(3);
        return result;
    }
    bool sanityCheck() const {
        return getEnergy() > T(0) && fluxSquared() <= sqr(getEnergy());
    }
    friend T findPositivityPreservingTheta(
        RadiationState const& uBar, RadiationState const& uNode) {
        using std::max;
        using std::min;
        using std::sqrt;
        if (uNode.sanityCheck()) {
            return T(1);
        }
        T const e0 = uBar.getEnergy();
        T const de = uNode.getEnergy() - e0;
        T a = de * de;
        T b = e0 * de;
        T const c = e0 * e0 - uBar.fluxSquared();
        for (int d = 0; d < dimensions; ++d) {
            T const df = uNode[d] - uBar[d];
            a -= df * df;
            b -= df * uBar[d];
        }
        T theta = uNode.getEnergy() <= T(0) ? -e0 / de : T(1);
        T const disc = sqrt(max(T(0), b * b - a * c));
        if (b < T(0)) {
            theta = min(theta, c / (disc - b));
        } else if (a < T(0)) {
            theta = min(theta, -(disc + b) / a);
        }
        T const almostOne = T(1.0 - std::cbrt(std::numeric_limits<double>::epsilon()));
        return almostOne * theta;
    }
    friend RadiationState solveRiemannProblem(RadiationState const& uL, RadiationState const& uR,
        int const dim, T const& tau) noexcept {
        using std::max;
        using std::min;
        using std::experimental::where;
        auto const fL = uL.flux(dim);
        auto const fR = uR.flux(dim);
        auto const lambdaL = uL.eigenvalues(dim);
        auto const lambdaR = uR.eigenvalues(dim);
        T sR = max(T(0), max(lambdaL.upper(), lambdaR.upper()));
        T const sL = min(T(0), min(lambdaL.lower(), lambdaR.lower()));
        // Equal bounds are both zero. Select fL in just those lanes.
        where(sR == sL, sR) = T(1);
        T const invWidth = T(1) / (sR - sL);
        // Suppress excess HLL diffusion in thick cells without changing the pressure traces.
        T const invTau = T(1) / max(T(1), tau);
        auto jump = uR - uL;
        jump[kEnergyIndex] *= invTau * invTau;
        return (sR * fL - sL * fR + sR * sL * jump) * invWidth;
    }
    friend RadiationState solveRiemannProblem(
        RadiationState const& uL, RadiationState const& uR, int const dim) noexcept {
        return solveRiemannProblem(uL, uR, dim, T(0));
    }
    constexpr T const& getEnergy() const {
        return (*this)[dimensions];
    }
    constexpr T const& getFlux(int d) const {
        return (*this)[d];
    }
    constexpr void setEnergy(T const& value) {
        (*this)[dimensions] = value;
    }
    constexpr void setFlux(int d, T const& value) {
        (*this)[d] = value;
    }
    static std::vector<std::string> getFieldNames() {
        static std::vector<std::string> const fieldNames = []() {
            std::vector<std::string> names;
            for (int d = 0; d < dimensions; d++) {
                std::string const name = std::string("F") + std::string(1, 'x' + d);
                names.push_back(name);
            }
            names.push_back("E");
            return names;
        }();
        return fieldNames;
    }

private:
    struct WaveData {
        Speeds speeds;
        std::array<T, dimensions> beta;
        T g, transverse2, shift, halfWidth;
    };

    WaveData waveData(int const dim) const {
        using std::sqrt;
        T const f = sqrt(fluxSquared()) / getEnergy();
        if (!std::experimental::all_of(f >= T(0) && f <= T(1))) {
            std::abort();
        }
        // beta = 3 F / (E (2+s)). Rationalize g = 1 - |beta|² to retain
        // the small wave separation as the reduced flux approaches unity.
        T const gap = (T(1) - f) * (T(1) + f);
        T const s = sqrt(T(1) + T(3) * gap);
        T const invH = T(3) / ((T(2) + s) * getEnergy());
        T const g = T(12) * gap / ((T(1) + s) * (T(2) + s));
        std::array<T, dimensions> beta;
        T transverse2(0);
        for (int d = 0; d < dimensions; ++d) {
            beta[d] = getFlux(d) * invH;
            if (d != dim) {
                transverse2 += sqr(beta[d]);
            }
        }
        T const inv = T(1) / (T(2) + g);
        // One code time unit is the light-crossing time of one code length.
        T const center = T(2) * beta[dim] * inv;
        T const halfWidth = sqrt(g * (T(3) * g + T(2) * transverse2)) * inv;
        // Compute center - beta_n before rounding the two nearly equal speeds.
        T const shift = -beta[dim] * g * inv;
        return {{center - halfWidth, beta[dim], center + halfWidth},
            beta, g, transverse2, shift, halfWidth};
    }

    T fluxSquared() const {
        T sum = T(0);
        for (int d = 0; d < dimensions; ++d) {
            sum += sqr((*this)[d]);
        }
        return sum;
    }
};

template <typename T, int dimensions>
struct CanDoArithmetic<RadiationState<T, dimensions>> {
    static constexpr bool value = true;
};

#endif /* INCLUDE_RADIATIONSTATE_HPP_ */
