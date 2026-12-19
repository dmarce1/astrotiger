// Conserved Euler states, characteristic decomposition and interface fluxes.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <experimental/simd>
#include <limits>
#include <string>
#include <vector>

#include "container_arithmetic.hpp"
#include "eigenvalues.hpp"
#include "options.hpp"
#include "util.hpp"

enum class RiemannSolver : int {
    llf,    // Local Lax–Friedrichs flux.
    hll,    // Two-wave Harten–Lax–van Leer flux.
    hllc    // HLL with a resolved contact wave.
};

template <typename T, int dimensions, RiemannSolver riemannSolver = RiemannSolver::llf>
struct EulerState : public std::array<T, 3 + dimensions> {
    static_assert(dimensions <= 3);
    using EleType = typename ElementType<T>::type;
    static constexpr int kFields = 3 + dimensions;
    static constexpr EleType kZero = EleType(0);
    static constexpr EleType kOne = EleType(1);
    static constexpr EleType kTwo = EleType(2);
    static constexpr EleType kThree = EleType(3);
    static constexpr EleType kFour = EleType(4);
    static constexpr EleType kFive = EleType(5);
    static constexpr EleType kThird = kOne / kThree;
    static constexpr EleType kHalf = kOne / kTwo;
    static constexpr EleType kGamma = kFive * kThird;
    static constexpr EleType kGammaMinusOne = kGamma - kOne;
    static constexpr EleType kInverseGammaMinusOne = kOne / kGammaMinusOne;
    using BaseType = std::array<T, kFields>;
    using value_type = T;
    using Speeds = Eigenvalues<T, kFields>;
    static int dimCount() noexcept {
        return dimensions;
    }
    static constexpr int fieldCount() noexcept {
        return kFields;
    }
    EulerState()
      : BaseType{} {}
    EulerState(BaseType const& other)
      : BaseType(other) {}
    EulerState(T const& other) {
        this->fill(other);
    }
    // The residual can be unresolved even when the advected entropy is accurate.
    T energyResidual(T const& irho) const {
        T kinetic(kZero);
        for (int d = 0; d < dimensions; ++d) {
            kinetic += kHalf * irho * (*this)[d] * (*this)[d];
        }
        return getEnergy() - kinetic;
    }

    auto useTau(T const& residual) const {
        return residual <= EleType(getOptions().dualEnergyPressureSwitch) * getEnergy();
    }

    T recoverInternalEnergy(T residual) const {
        using std::pow;
        using std::experimental::where;
        auto const fallback = useTau(residual);
        if (std::experimental::any_of(fallback)) {
            T tau(kOne);
            where(fallback, tau) = getTau();
            where(fallback, residual) = pow(tau, kGamma);
        }
        return residual;
    }

    T getPressure(T const& irho) const {
        return kGammaMinusOne * recoverInternalEnergy(energyResidual(irho));
    }

    T getPressure() const {
        return getPressure(kOne / getDensity());
    }

    static T entropyTracer(T const& internal) {
        using std::pow;
        return pow(internal, kOne / kGamma);
    }

    T synchronizedTau(T const& neighborhoodEnergy) const {
        using std::max;
        using std::experimental::where;
        T const residual = energyResidual(kOne / getDensity());
        auto const update = residual >
            EleType(getOptions().dualEnergyUpdateSwitch) * max(neighborhoodEnergy, getEnergy());
        T tau = getTau();
        if (std::experimental::any_of(update)) {
            T internal(kOne);
            where(update, internal) = residual;
            where(update, tau) = entropyTracer(internal);
        }
        return tau;
    }

    // Minus acoustic, D-1 shear waves, contact, entropy or energy, plus acoustic.
    struct EigensysType {
        Speeds speeds;
        std::array<T, dimensions> velocity;
        T kinetic, sound, invSound, enthalpy, specificTau, invAcoustic;
        decltype(T{} <= kZero) fallback;
        int axis;

        BaseType con2char(BaseType const& jump) const {
            BaseType waves;
            T const density = jump[dimensions];
            T internal = jump[dimensions + 1] - kinetic * density;
            for (int d = 0; d < dimensions; ++d) {
                waves[d + 1] = jump[d] - velocity[d] * density;
                internal -= velocity[d] * waves[d + 1];
            }
            T const difference = waves[axis + 1] * invSound;
            // The pressure-independent variable supplies the extra advected wave.
            using std::experimental::where;
            T const tau = jump.back();
            T acoustic = internal;
            where(fallback, acoustic) = tau;
            T const sum = acoustic * invAcoustic;
            waves[dimensions + 1] = tau - specificTau * sum;
            where(fallback, waves[dimensions + 1]) = internal - enthalpy * sum;
            waves[axis + 1] = waves[dimensions];
            waves.front() = kHalf * (sum - difference);
            waves[dimensions] = density - sum;
            waves.back() = kHalf * (sum + difference);
            return waves;
        }

        EulerState char2con(BaseType const& waves) const {
            T const sum = waves.front() + waves.back();
            T const density = waves[dimensions] + sum;
            EulerState jump;
            jump.setDensity(density);
            using std::experimental::where;
            T energy = kinetic * density + enthalpy * sum;
            T tau = specificTau * sum;
            where(fallback, energy) += waves[dimensions + 1];
            where(!fallback, tau) += waves[dimensions + 1];
            jump.setTau(tau);
            for (int d = 0; d < dimensions; ++d) {
                T const residual = d == axis ? sound * (waves.back() - waves.front()) :
                    waves[1 + (d == dimensions - 1 ? axis : d)];
                jump[d] = velocity[d] * density + residual;
                energy += velocity[d] * residual;
            }
            jump.setEnergy(energy);
            return jump;
        }
    };

    Speeds eigenvalues(int const dim) const {
        using std::sqrt;
        T const irho = kOne / getDensity();
        T const v = getMomentum(dim) * irho;
        T const p = getPressure(irho);
        T const a = sqrt(kGamma * p * irho);
        return {v - a, v, v + a};
    }

    EigensysType eigenSystem(int const dim) const {
        using std::sqrt;
        T const irho = kOne / getDensity();
        std::array<T, dimensions> velocity;
        T kinetic(kZero);
        for (int d = 0; d < dimensions; ++d) {
            velocity[d] = getMomentum(d) * irho;
            kinetic += kHalf * sqr(velocity[d]);
        }
        T const residual = energyResidual(irho);
        T const p = kGammaMinusOne * recoverInternalEnergy(residual);
        T const sound = sqrt(kGamma * p * irho);
        // The energy flux always carries E + p, even on a tau-pressure lane.
        T const enthalpy = (residual + p) * irho;
        T const specificTau = getTau() * irho;
        auto const fallback = useTau(residual);
        T acoustic = enthalpy;
        std::experimental::where(fallback, acoustic) = specificTau;
        T const v = velocity[dim];
        return {{v - sound, v, v + sound}, velocity, kinetic, sound, kOne / sound, enthalpy,
            specificTau, kOne / acoustic, fallback, dim};
    }

    EulerState flux(int d1) const {
        T const irho = kOne / getDensity();
        T const p = getPressure(irho);
        return flux(d1, getMomentum(d1) * irho, p);
    }

private:
    EulerState flux(int d1, T const& u, T const& p) const {
        EulerState F;
        F[dimensions] = (*this)[d1];
        F[dimensions + 1] = u * (getEnergy() + p);
        F.setTau(u * getTau());
        for (int d2 = 0; d2 < dimensions; d2++) {
            F[d2] = u * (*this)[d2];
        }
        F[d1] += p;
        return F;
    }

public:
    friend EulerState solveRiemannProblem(EulerState const& uL, EulerState const& uR, int dim) {
        using std::abs;
        using std::isfinite;
        using std::max;
        using std::min;
        using std::signbit;
        using std::sqrt;
        using std::experimental::where;
        EulerState F;
        T const irhoR = kOne / uR.getDensity();
        T const irhoL = kOne / uL.getDensity();
        T const vR = irhoR * uR[dim];
        T const vL = irhoL * uL[dim];
        T const pR = uR.getPressure(irhoR);
        T const pL = uL.getPressure(irhoL);
        T const a2R = kGamma * pR * irhoR;
        T const a2L = kGamma * pL * irhoL;
        T const aR = sqrt(a2R);
        T const aL = sqrt(a2L);
        EulerState const fL = uL.flux(dim, vL, pL);
        EulerState const fR = uR.flux(dim, vR, pR);
        if constexpr (riemannSolver == RiemannSolver::llf) {
            T const sStar = max(aL + abs(vL), aR + abs(vR));
            for (int fi = 0; fi < kFields; fi++) {
                F[fi] = (fL[fi] + fR[fi] - sStar * (uR[fi] - uL[fi])) * kHalf;
            }
        } else if constexpr (riemannSolver == RiemannSolver::hll) {
            T const sL = min(T(kZero), min(vL - aL, vR - aR));
            T const sR = max(T(kZero), max(vL + aL, vR + aR));
            T const w = EleType(1) / (sR - sL);
            for (int fi = 0; fi < kFields; fi++) {
                F[fi] = w * (sR * fL[fi] - sL * fR[fi] + sL * sR * (uR[fi] - uL[fi]));
            }
        } else {
            T const rootL = sqrt(uL.getDensity());
            T const rootR = sqrt(uR.getDensity());
            T const invSum = kOne / (rootL + rootR);
            T const wL = rootL * invSum;
            T const wR = rootR * invSum;
            T const vRoe = wL * vL + wR * vR;
            // Evaluate the Roe sound speed without subtracting the bulk kinetic energy.
            T jump2(kZero);
            for (int d = 0; d < dimensions; ++d) {
                jump2 += sqr(irhoR * uR[d] - irhoL * uL[d]);
            }
            T const aRoe = sqrt(wL * a2L + wR * a2R + kHalf * kGammaMinusOne * wL * wR * jump2);
            T const sL = min(vL - aL, vRoe - aRoe);
            T const sR = max(vR + aR, vRoe + aRoe);

            T const qL = uL.getDensity() * (sL - vL);
            T const qR = uR.getDensity() * (sR - vR);
            auto const inside = sL < kZero && sR > kZero;
            auto const contact = inside && qL < kZero && qR > kZero;
            T den = qL - qR;
            where(!contact, den) = kOne;
            T sStar = (pR - pL + qL * vL - qR * vR) / den;
            where(!contact, sStar) = kZero;
            T const pLR = kHalf * (pR + pL + qL * (sStar - vL) + qR * (sStar - vR));
            auto const useStar =
                contact && sL < sStar && sStar < sR && pLR > kZero && isfinite(pLR);
            auto const useRight = sR <= kZero || signbit(sStar);
            T sK = sL;
            where(useRight, sK) = sR;
            T denominator = sK - sStar;
            where(!useStar, denominator) = kOne;
            // Normalize the speeds before multiplying by energy or pressure.
            T iden = kOne / denominator;
            where(!useStar, iden) = kZero;
            T const waveWeight = sK * iden;
            T const fluxWeight = sStar * iden;
            T const stateWeight = sStar * waveWeight;
            T const pressureFlux = waveWeight * pLR;
            for (int fi = 0; fi < kFields; fi++) {
                T uK = uL[fi];
                where(useRight, uK) = uR[fi];
                F[fi] = fL[fi];
                where(useRight, F[fi]) = fR[fi];
                T star = stateWeight * uK - fluxWeight * F[fi];
                if (fi == dim) {
                    star += pressureFlux;
                } else if (fi == dimensions + 1) {
                    star += sStar * pressureFlux;
                }
                where(useStar, F[fi]) = star;
            }

            // HLLE uses the same Einfeldt bounds, independently on each failed face.
            auto const fallback = inside && !useStar;
            if (std::experimental::any_of(fallback)) {
                T lower(kZero), upper(kOne);
                where(fallback, lower) = sL;
                where(fallback, upper) = sR;
                T const invWidth = kOne / (upper - lower);
                T const leftWeight = upper * invWidth;
                T const rightWeight = -lower * invWidth;
                T const jumpWeight = lower * leftWeight;
                for (int fi = 0; fi < kFields; ++fi) {
                    where(fallback, F[fi]) = leftWeight * fL[fi] + rightWeight * fR[fi] +
                        jumpWeight * (uR[fi] - uL[fi]);
                }
            }
        }
        return F;
    }
    bool sanityCheck() const {
        T const total = getDensity() * getEnergy();
        T internal = total;
        for (int d = 0; d < dimensions; ++d) {
            internal -= kHalf * sqr((*this)[d]);
        }
        auto const resolved = internal > EleType(getOptions().dualEnergyPressureSwitch) * total;
        return std::experimental::all_of(getDensity() > kZero && getEnergy() > kZero &&
            getTau() >= kZero && (resolved || getTau() > kZero));
    }

    static T positiveTheta(T const& mean, T const& node) {
        using std::experimental::where;
        auto const limit = mean > kZero && node <= kZero;
        T theta(kOne);
        if (std::experimental::any_of(limit)) {
            T denominator(kOne);
            where(limit, denominator) = mean - node;
            where(limit, theta) =
                (kOne - std::sqrt(std::numeric_limits<EleType>::epsilon())) * mean / denominator;
        }
        return theta;
    }
    friend T findPositivityPreservingTheta(EulerState const& u0, EulerState const& uh) {
        using std::max;
        using std::min;
        using std::sqrt;
        using std::experimental::any_of;
        using std::experimental::where;
        constexpr EleType kEpsRho = EleType(1e-13);
        T const rho = u0.getDensity();
        T const drho = uh.getDensity() - rho;
        T const energy = u0.getEnergy();
        T const de = uh.getEnergy() - energy;
        T theta(kOne);
        auto const limitDensity = drho < kZero && rho + drho < kEpsRho;
        if (any_of(limitDensity)) {
            T denominator(kOne);
            where(limitDensity, denominator) = drho;
            where(limitDensity, theta) = max(T(kZero), (kEpsRho - rho) / denominator);
        }
        theta = min(theta, positiveTheta(u0.getTau(), uh.getTau()));
        // A cancellation-dominated residual cannot bound the pressure slope.
        // In cold cells constrain total energy and tau independently instead.
        T a = de * drho;
        T b = energy * drho + de * rho;
        T c = energy * rho;
        for (int d = 0; d < dimensions; ++d) {
            T const delta = uh[d] - u0[d];
            a -= kHalf * sqr(delta);
            b -= u0[d] * delta;
            c -= kHalf * sqr(u0[d]);
        }
        auto const cold = c <= EleType(getOptions().dualEnergyPressureSwitch) * energy * rho;
        if (any_of(cold)) {
            where(cold, theta) = min(theta, positiveTheta(energy, uh.getEnergy()));
        }
        auto const limitPressure = !cold && !((a * theta + b) * theta + c >= kZero);
        if (any_of(limitPressure)) {
            // A valid lane can have a large b whose square would overflow.
            where(!limitPressure, a) = kZero;
            where(!limitPressure, b) = kZero;
            where(!limitPressure, c) = kZero;
            T const disc = sqrt(max(T(kZero), b * b - kFour * a * c));
            // Select the stable root before dividing, including the linear case a == 0.
            T numerator = -(disc + b);
            T denominator = kTwo * a;
            where(b < kZero, numerator) = kTwo * c;
            where(b < kZero, denominator) = disc - b;
            where(!limitPressure, denominator) = kOne;
            where(limitPressure, theta) = numerator / denominator;
        }
        return theta;
    }

    T const& getDensity() const {
        return (*this)[dimensions];
    }
    T const& getEnergy() const {
        return (*this)[dimensions + 1];
    }
    T const& getTau() const {
        return this->back();
    }
    T& getTau() {
        return this->back();
    }
    std::array<T, dimensions> getMomentum() const {
        std::array<T, dimensions> result;
        std::copy_n(this->begin(), dimensions, result.begin());
        return result;
    }
    T const& getMomentum(int d) const {
        return (*this)[d];
    }
    void setDensity(T const& value) {
        (*this)[dimensions] = value;
    }
    void setEnergy(T const& value) {
        (*this)[dimensions + 1] = value;
    }
    void setTau(T const& value) {
        this->back() = value;
    }
    void setMomentum(std::array<T, dimensions> const& value) {
        std::copy(value.begin(), value.end(), this->begin());
    }
    void setMomentum(int d, T const& value) {
        (*this)[d] = value;
    }
    static std::vector<std::string> getFieldNames() {
        static std::vector<std::string> const fieldNames = []() {
            std::vector<std::string> names;
            for (int d = 0; d < dimensions; d++) {
                std::string const name = std::string("s_") + std::string(1, 'x' + d);
                names.push_back(name);
            }
            names.push_back("rho");
            names.push_back("eg");
            names.push_back("tau");
            return names;
        }();
        return fieldNames;
    }
};

template <typename T, int dimensions, RiemannSolver solver>
struct CanDoArithmetic<EulerState<T, dimensions, solver>> {
    static constexpr bool value = true;
};

template <typename T, int dimensions>
EulerState<T, dimensions> initSodShockTube(std::array<T, dimensions> x) {
    using EleType = typename ElementType<T>::type;
    static constexpr EleType kHalf = EleType(0.5);
    /*********************************************************/
    static constexpr T kRhoL = EleType(1.000);
    static constexpr T kPL = EleType(1.000);
    static constexpr T kVL = EleType(0.000);
    static constexpr T kRhoR = EleType(0.125);
    static constexpr T kPR = EleType(0.100);
    static constexpr T kVR = EleType(0.000);
    /*********************************************************/
    static constexpr T kC0 = EulerState<T, dimensions>::kInverseGammaMinusOne;
    static constexpr T kEL = kC0 * kPL + kHalf * kRhoL * sqr(kVL);
    static constexpr T kER = kC0 * kPR + kHalf * kRhoR * sqr(kVR);
    EulerState<T, dimensions> u;
    T const r = x[0];
    u.setMomentum(zeroArray<T, dimensions>());
    if (r < 0.25 || 0.75 < r) {
        u.setDensity(kRhoL);
        u.setEnergy(kEL);
        u.setTau(u.entropyTracer(kC0 * kPL));
        u.setMomentum(0, kVL * kRhoL);
    } else {
        u.setDensity(kRhoR);
        u.setEnergy(kER);
        u.setTau(u.entropyTracer(kC0 * kPR));
        u.setMomentum(0, kVR * kRhoR);
    }
    return u;
}

template <typename T, int dimensions>
using EulerStateLLF = EulerState<T, dimensions, RiemannSolver::llf>;

template <typename T, int dimensions>
using EulerStateHLL = EulerState<T, dimensions, RiemannSolver::hll>;

template <typename T, int dimensions>
using EulerStateHLLC = EulerState<T, dimensions, RiemannSolver::hllc>;
