// Radiation moments, M1 characteristic speeds and interface fluxes.
/******************************************************************************
 Copyright (C) 2024  Dominic C. Marcello
*******************************************************************************/

#ifndef INCLUDE_RADIATIONSTATE_HPP_
#define INCLUDE_RADIATIONSTATE_HPP_

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <experimental/simd>
#include <limits>
#include <string>
#include <utility>
#include <vector>

#include "container_arithmetic.hpp"
#include "eigenvalues.hpp"
#include "riemann_solver.hpp"
#include "util.hpp"

template <typename T, int dimensions = 3, RiemannSolver riemannSolver = RiemannSolver::hll>
struct RadiationState : public std::array<T, 1 + dimensions> {
    static constexpr bool kM1 = true;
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

    // The scaled M1 norm and isotropic pressure are common to all axes.
    // Reuse only for the same state, before updating any of its moments.
    struct FluxTerms {
        T scale, denominator, diagonal;
    };

    FluxTerms fluxTerms() const noexcept {
        using std::sqrt;
        T const energy = getEnergy();
        T const scale = squareScale(energy);
        T const e = scale * energy;
        T const s = sqrt(T(4) - T(3) * (fluxSquared(scale) / sqr(e)));
        return {scale, (T(2) + s) * e, (s - T(1)) * energy / T(3)};
    }

    RadiationState fluxWithTerms(int dim, FluxTerms const& terms) const noexcept {
        // Rationalizing 2 - s removes the singular direction vector at zero flux.
        T const beta = T(3) * (terms.scale * getFlux(dim)) / terms.denominator;
        RadiationState result;
        result.setEnergy(getFlux(dim));
        for (int d = 0; d < dimensions; ++d) {
            result[d] = beta * getFlux(d);
        }
        result[dim] += terms.diagonal;
        return result;
    }

    RadiationState flux(int const dim) const noexcept {
        return fluxWithTerms(dim, fluxTerms());
    }

    auto realizable(T const &margin = T(0)) const {
        using std::abs;
        T const energy = getEnergy() - margin;
        if constexpr (dimensions == 1) {
            return energy > T(0) && abs(getFlux(0)) <= energy;
        } else {
            T const scale = squareScale(maxMoment(energy));
            return energy > T(0) && fluxSquared(scale) <= sqr(scale * energy);
        }
    }
    bool sanityCheck() const {
        return std::experimental::all_of(realizable());
    }
    friend T findPositivityPreservingTheta(
        RadiationState const& uBar, RadiationState const& uNode) {
        using Scalar = typename ElementType<T>::type;
        using std::abs;
        using std::max;
        using std::min;
        using std::sqrt;
        using std::experimental::any_of;
        using std::experimental::where;
        auto const valid = uNode.realizable();
        if (std::experimental::all_of(valid)) {
            return T(1);
        }
        // Intersect the segment with E(theta)^2 - |F(theta)|^2 = a theta^2 + 2 b theta + c.
        // The mean is realizable, so its energy bounds all of its flux components.
        T const factor = squareScale(max(uBar.getEnergy(), uNode.maxMoment(uNode.getEnergy())));
        T const e0 = factor * uBar.getEnergy();
        T const de = factor * uNode.getEnergy() - e0;
        T a = de * de;
        T b = e0 * de;
        T c = max(T(0), e0 * e0 - uBar.fluxSquared(factor));
        for (int d = 0; d < dimensions; ++d) {
            T const f0 = factor * uBar[d];
            T const df = factor * uNode[d] - f0;
            a -= df * df;
            b -= df * f0;
        }
        // The discriminant is fourth order in the moments. Normalize its coefficients.
        T const scale = T(1) / max(T(std::numeric_limits<Scalar>::min()), max(c, max(abs(a), abs(b))));
        a *= scale;
        b *= scale;
        c *= scale;
        T const disc = sqrt(max(T(0), b * b - a * c));
        // Rationalize for b < 0, including a linear crossing. A tangent or
        // outward perturbation of a streaming mean has its first root at zero.
        T numerator = disc + b;
        T denominator = -a;
        where(b < T(0), numerator) = c;
        where(b < T(0), denominator) = disc - b;
        auto const crossing = denominator > numerator;
        where(!crossing, denominator) = T(1);
        T theta(1);
        where(crossing, theta) = numerator / denominator;
        // A beam directed through the origin can have a = b = c = 0.
        auto const vacuum = uNode.getEnergy() <= T(0);
        if (any_of(vacuum)) {
            denominator = T(1);
            where(vacuum, denominator) = -de;
            where(vacuum, theta) = min(theta, e0 / denominator);
        }
        theta *= Scalar(1) - std::cbrt(std::numeric_limits<Scalar>::epsilon());
        where(valid, theta) = T(1);
        return theta;
    }
    friend RadiationState solveRiemannProblem(
        RadiationState const& uL, RadiationState const& uR, int const dim, T const& tau) noexcept {
        using Scalar = typename ElementType<T>::type;
        using std::max;
        using std::experimental::where;
        auto const left = uL.waveData(dim);
        auto const right = uR.waveData(dim);
        // The jump and the contact coefficients can overflow even for zero
        // net flux. Scale only affected lanes by an exact power of two.
        auto const large = max(uL.getEnergy(), uR.getEnergy()) >
            T(std::numeric_limits<Scalar>::max() / 16);
        if (std::experimental::any_of(large)) {
            T scale(1), restore(1);
            where(large, scale) = T(0.0625f);
            where(large, restore) = T(16);
            auto result = restore * interfaceFlux(uL, uR, dim, tau, left, right, scale);
            if constexpr (riemannSolver != RiemannSolver::llf) {
                // A large downstream state must not scale a tiny incoming
                // beam to zero. Use the physical flux on one-sided lanes.
                auto const upwind = [&](auto mask, RadiationState const& state) {
                    if (std::experimental::any_of(mask)) {
                        auto const flux = state.flux(dim);
                        for (int f = 0; f < kFields; ++f) {
                            where(mask, result[f]) = flux[f];
                        }
                    }
                };
                auto const fromLeft = left.speeds.lower() >= T(0) && right.speeds.lower() >= T(0);
                upwind(large && fromLeft, uL);
                upwind(large && !fromLeft && left.speeds.upper() <= T(0) &&
                        right.speeds.upper() <= T(0), uR);
            }
            return result;
        }
        return interfaceFlux(uL, uR, dim, tau, left, right, T(1));
    }

private:
    static RadiationState interfaceFlux(RadiationState const& rawL, RadiationState const& rawR,
        int dim, T const& tau, auto const& left, auto const& right, T const& scaleFactor) noexcept {
        using std::max;
        using std::min;
        using std::sqrt;
        using std::experimental::all_of;
        using std::experimental::none_of;
        using std::experimental::where;
        auto const uL = scaleFactor * rawL;
        auto const uR = scaleFactor * rawR;
        T const sL = min(T(0), min(left.speeds.lower(), right.speeds.lower()));
        T const sR = max(T(0), max(left.speeds.upper(), right.speeds.upper()));
        auto const twoWaveFlux = [&]() {
            auto const fL = scaleFactor * rawL.flux(dim);
            auto const fR = scaleFactor * rawR.flux(dim);
            // Suppress excess diffusion in thick cells without changing the pressure traces.
            T const invTau = T(1) / max(T(1), tau);
            auto jump = uR - uL;
            jump[kEnergyIndex] *= invTau * invTau;
            if constexpr (riemannSolver == RiemannSolver::llf) {
                return T(0.5f) * (fL + fR - max(-sL, sR) * jump);
            } else {
                // Equal bounds are both zero. Select fL in just those lanes.
                T upper = sR;
                where(sR == sL, upper) = T(1);
                return (upper * fL - sL * fR + upper * sL * jump) * (T(1) / (upper - sL));
            }
        };
        if constexpr (riemannSolver != RiemannSolver::hllc) {
            return twoWaveFlux();
        } else {
            // Melon Fuksman & Mignone (2019), section 3.3. Separating beams have
            // a vacuum between them and no uniquely determined contact speed.
            T const betaL = left.beta[dim];
            T const betaR = right.beta[dim];
            auto const vacuum = left.g == T(0) && right.g == T(0) && betaL <= betaR;
            auto const inside = sL < T(0) && sR > T(0) && tau <= T(1) && !vacuum;
            if (none_of(inside)) {
                return twoWaveFlux();
            }

            // Equations (53)-(54). Use F_n = (E + Pi) beta_n so both
            // coefficients vanish exactly for a beam moving at the outer speed.
            T const pL = left.pressure(uL.getEnergy());
            T const pR = right.pressure(uR.getEnergy());
            T const aL = (sL - betaL) * uL.getEnergy() - betaL * pL;
            T const aR = (sR - betaR) * uR.getEnergy() - betaR * pR;
            T const bL = (sL - betaL) * uL[dim] - pL;
            T const bR = (sR - betaR) * uR[dim] - pR;

            // Scale (52) by A_R - A_L before squaring. An outgoing beam can
            // have arbitrarily large energy while contributing zero to this scale.
            using Scalar = typename ElementType<T>::type;
            T const scale = T(1) / max(aR - aL, T(std::numeric_limits<Scalar>::min()));
            T const b = ((aR - aL) + (sL * bR - sR * bL)) * scale;
            // Sum of nonnegative terms even for unequal, head-on beams.
            T const disc = sqr(((aR + aL) - (sL * bR + sR * bL)) * scale) +
                T(4) * ((sL * bL - aL) * scale) * ((aR - sR * bR) * scale);
            // The rationalized minus root also covers a linear equation.
            T den = b + sqrt(max(T(0), disc));
            auto const valid = inside && disc >= T(0) && den > T(0);
            where(!valid, den) = T(1);
            T speed = T(2) * ((bR - bL) * scale) / den;
            auto const useStar = valid && sL <= speed && speed <= sR;
            where(!useStar, speed) = T(0);

            // Only the sampled side of (50)-(51) is needed. On that side
            // s and speed have opposite signs, so 1 - s * speed >= 1.
            auto const fromRight = speed < T(0);
            auto const select = [&](T l, T const& r) {
                where(fromRight, l) = r;
                return l;
            };
            T const s = select(sL, sR);
            T const a = select(aL, aR);
            T const pressure = (a * speed - select(bL, bR)) / (T(1) - s * speed);
            T width = s - speed;
            where(!useStar, width) = T(1);
            T const ratio = speed / width;
            T const normal = ratio * (a + s * pressure);
            T const transverse = ratio * (s - select(betaL, betaR));
            RadiationState result;
            result.setEnergy(normal);
            for (int d = 0; d < dimensions; ++d) {
                result[d] =
                    d == dim ? pressure + speed * normal : transverse * select(uL[d], uR[d]);
            }
            if (!all_of(useStar)) {
                auto const fallback = twoWaveFlux();
                for (int k = 0; k < kFields; ++k) {
                    where(!useStar, result[k]) = fallback[k];
                }
            }
            return result;
        }
    }

public:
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

        T pressure(T const& energy) const {
            // E + Pi = 4 Pi / g in the radiation fluid, g = 1 - |beta|².
            return g * energy / (T(4) - g);
        }
    };

    WaveData waveData(int const dim) const {
        using std::sqrt;
        T const scale = squareScale(getEnergy());
        T const energy = scale * getEnergy();
        T const f = sqrt(fluxSquared(scale)) / energy;
        assert(std::experimental::all_of(f >= T(0) && f <= T(1)) &&
            "M1 reduced flux outside [0, 1]");
        // beta = 3 F / (E (2+s)). Rationalize g = 1 - |beta|² to retain
        // the small wave separation as the reduced flux approaches unity.
        T const gap = (T(1) - f) * (T(1) + f);
        T const s = sqrt(T(1) + T(3) * gap);
        T const invH = T(3) / ((T(2) + s) * energy);
        T const g = T(12) * gap / ((T(1) + s) * (T(2) + s));
        std::array<T, dimensions> beta;
        T transverse2(0);
        for (int d = 0; d < dimensions; ++d) {
            beta[d] = (scale * getFlux(d)) * invH;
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

public:
    // Exact powers of two keep the squared norm and the cone coefficients in range.
    // Leave room for differences of two states and sums over three components.
    static T squareScale(T const& magnitude) {
        using Scalar = typename ElementType<T>::type;
        using std::experimental::where;
        constexpr int range = std::numeric_limits<Scalar>::max_exponent;
        constexpr int threshold = range / 2 - 4;
        constexpr int shift = 3 * range / 4;
        T scale(1);
        auto const large = magnitude > T(std::ldexp(Scalar(1), threshold));
        if (std::experimental::any_of(large)) {
            // Scale to the actual exponent. A fixed large shift can erase the
            // smaller state in the cone intersection even when its square fits.
            using std::ilogb;
            using std::ldexp;
            T high(1);
            where(large, high) = magnitude;
            where(large, scale) = ldexp(T(1), 2 - ilogb(high));
        }
        where(magnitude < T(std::ldexp(Scalar(1), -threshold)), scale) =
            T(std::ldexp(Scalar(1), shift));
        return scale;
    }

private:
    T maxMoment(T const& energy) const {
        using std::abs;
        using std::max;
        T magnitude = abs(energy);
        for (int d = 0; d < dimensions; ++d) {
            magnitude = max(magnitude, abs(getFlux(d)));
        }
        return magnitude;
    }

    T fluxSquared(T const& scale) const {
        T sum(0);
        for (int d = 0; d < dimensions; ++d) {
            sum += sqr(scale * getFlux(d));
        }
        return sum;
    }
};

template <typename T, int dimensions, RiemannSolver solver>
struct CanDoArithmetic<RadiationState<T, dimensions, solver>> {
    static constexpr bool value = true;
};

template <typename T, int dimensions = 3>
using RadiationStateLLF = RadiationState<T, dimensions, RiemannSolver::llf>;

template <typename T, int dimensions = 3>
using RadiationStateHLL = RadiationState<T, dimensions, RiemannSolver::hll>;

template <typename T, int dimensions = 3>
using RadiationStateHLLC = RadiationState<T, dimensions, RiemannSolver::hllc>;

#endif /* INCLUDE_RADIATIONSTATE_HPP_ */
