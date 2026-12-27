// Conserved Euler states, characteristic decomposition and interface fluxes.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <experimental/simd>
#include <limits>
#include <ratio>
#include <span>
#include <string>
#include <type_traits>
#include <vector>

#include "container_arithmetic.hpp"
#include "eigenvalues.hpp"
#include "hllc_adc.hpp"
#include "options.hpp"
#include "riemann_solver.hpp"
#include "transverse_shocks.hpp"
#include "util.hpp"

template <typename T, int dimensions, RiemannSolver riemannSolver = RiemannSolver::llf,
    typename Gamma = std::ratio<5, 3>>
struct EulerState : public std::array<T, 3 + dimensions> {
    static_assert(dimensions <= 3);
    static_assert(Gamma::num > Gamma::den);
    using EleType = typename ElementType<T>::type;
    static constexpr int kFields = 3 + dimensions;
    static constexpr EleType kZero = EleType(0);
    static constexpr EleType kOne = EleType(1);
    static constexpr EleType kTwo = EleType(2);
    static constexpr EleType kThree = EleType(3);
    static constexpr EleType kFive = EleType(5);
    static constexpr EleType kThird = kOne / kThree;
    static constexpr EleType kHalf = kOne / kTwo;
    // Keep the original rounding of 5 * (1 / 3) for the default gas.
    static constexpr EleType kGamma = EleType(Gamma::num) * (kOne / EleType(Gamma::den));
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
        return residual <= EleType(getOptions().hydro.dualEnergy.pressureSwitch) * getEnergy();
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

    // T = (P/rho) mu m_u/k_B. At fixed gamma, mu converts energy to
    // temperature but cancels out of P = (gamma - 1) rho e.
    double temperature(std::span<double const> species, size_t cell) const
        requires std::is_same_v<T, double>
    {
        auto const& h = getOptions().hydro;
        double const mu = h.composition.meanMolecularWeight(species, cell);
        constexpr double gasConstant = 8.314462618e7;    // erg/(mol K)
        return (getPressure() / getDensity()) * mu * h.velocityUnit * h.velocityUnit / gasConstant;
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
            EleType(getOptions().hydro.dualEnergy.updateSwitch) *
                max(neighborhoodEnergy, getEnergy());
        T tau = getTau();
        if (std::experimental::any_of(update)) {
            T internal(kOne);
            where(update, internal) = residual;
            where(update, tau) = entropyTracer(internal);
        }
        return tau;
    }

    // Freeze the primitive Jacobian at the central mean for the whole stencil.
    // Kuzmin, JCP 257 (2014), Eqs. (71)-(72) in the author manuscript,
    // https://www.mathematik.tu-dortmund.de/lsiii/cms/papers/Kuzmin2013.pdf#page=21
    // Limit rho*dv, the energy residual and tau independently. The residual
    // jump remains d(E - K) even when tau supplies the pressure.
    struct PrimitiveJumps {
        std::array<T, dimensions> velocity;
        T kinetic;

        explicit PrimitiveJumps(EulerState const& mean)
          : kinetic(kZero) {
            T const inverse = kOne / mean.getDensity();
            for (int d = 0; d < dimensions; ++d) {
                velocity[d] = mean[d] * inverse;
                kinetic += kHalf * sqr(velocity[d]);
            }
        }

        EulerState decompose(EulerState const& du) const {
            EulerState jump;
            T const rho = du.getDensity();
            T thermal = du.getEnergy() - kinetic * rho;
            jump.setDensity(rho);
            for (int d = 0; d < dimensions; ++d) {
                jump[d] = du[d] - velocity[d] * rho;
                thermal -= velocity[d] * jump[d];
            }
            jump.setEnergy(thermal);
            jump.setTau(du.getTau());
            return jump;
        }

        EulerState recompose(EulerState const& jump) const {
            EulerState du;
            T const rho = jump.getDensity();
            T energy = jump.getEnergy() + kinetic * rho;
            du.setDensity(rho);
            for (int d = 0; d < dimensions; ++d) {
                du[d] = jump[d] + velocity[d] * rho;
                energy += velocity[d] * jump[d];
            }
            du.setEnergy(energy);
            du.setTau(jump.getTau());
            return du;
        }
    };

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

    // The dual-energy decision and sound speed are common to all axes at one node.
    struct Acoustics {
        T inverseDensity;
        T sound;
    };

private:
    // The squared speed can underflow even for a normal sound speed.
    static T soundSpeed(T const& square, T const& p, T const& irho) {
        using std::sqrt;
        T result = sqrt(square);
        auto const tiny = square < std::numeric_limits<EleType>::min();
        if (std::experimental::any_of(tiny))
            std::experimental::where(tiny, result) = sqrt(kGamma * p) * sqrt(irho);
        return result;
    }

public:
    Acoustics acoustics() const {
        T const irho = kOne / getDensity();
        T const p = getPressure(irho);
        return {irho, soundSpeed(kGamma * p * irho, p, irho)};
    }

    Speeds eigenvalues(int const dim, Acoustics const &gas) const {
        T const v = getMomentum(dim) * gas.inverseDensity;
        return {v - gas.sound, v, v + gas.sound};
    }

    Speeds eigenvalues(int const dim) const {
        return eigenvalues(dim, acoustics());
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
        T const sound = soundSpeed(kGamma * p * irho, p, irho);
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

    // The local DG predictor needs both fluxes of the same state. Use
    // one thermodynamic recovery while retaining the directional products.
    std::array<EulerState, 2> planarFluxes() const
        requires(dimensions == 2)
    {
        T const irho = kOne / getDensity();
        T const p = getPressure(irho);
        return {flux(0, getMomentum(0) * irho, p), flux(1, getMomentum(1) * irho, p)};
    }

    EulerState flux(int d1) const {
        T const irho = kOne / getDensity();
        T const p = getPressure(irho);
        return flux(d1, getMomentum(d1) * irho, p);
    }

    // F - w U in inertial conserved variables (Springel 2010, Eq. 42).
    EulerState movingFlux(int dim, T const& meshSpeed) const {
        T const irho = kOne / getDensity();
        return flux(dim, getMomentum(dim) * irho, getPressure(irho), meshSpeed);
    }

    // Reuse one thermodynamic recovery for the physical flux and the
    // spectral radius needed by local Lax-Friedrichs.
    EulerState fluxAndSpeed(int axis, T &speed) const {
        using std::abs;
        using std::sqrt;
        T const irho = kOne / getDensity();
        T const p = getPressure(irho);
        T const v = getMomentum(axis) * irho;
        speed = abs(v) + soundSpeed(kGamma * p * irho, p, irho);
        return flux(axis, v, p);
    }

private:
    template <typename Speed = std::nullptr_t>
    EulerState flux(int d1, T const& u, T const& p, Speed const& meshSpeed = nullptr) const {
        EulerState F;
        T transport = u;
        if constexpr (std::is_same_v<Speed, std::nullptr_t>) {
            F[dimensions] = (*this)[d1];
            // E + p can overflow in nearly stationary gas. Only scale
            // those lanes, preserving the ordinary enthalpy sum elsewhere.
            constexpr EleType halfMax = std::numeric_limits<EleType>::max() / 2;
            auto const large = getEnergy() > halfMax || p > halfMax;
            if (std::experimental::any_of(large)) {
                T scale(kOne), restore(kOne);
                std::experimental::where(large, scale) = kHalf;
                std::experimental::where(large, restore) = kTwo;
                F[dimensions + 1] = u * (scale * getEnergy() + scale * p) * restore;
            } else {
                F[dimensions + 1] = u * (getEnergy() + p);
            }
        } else {
            transport -= meshSpeed;
            F[dimensions] = (*this)[d1] - meshSpeed * getDensity();
            F[dimensions + 1] = transport * getEnergy() + u * p;
        }
        F.setTau(transport * getTau());
        for (int d2 = 0; d2 < dimensions; d2++) {
            F[d2] = transport * (*this)[d2];
        }
        F[d1] += p;
        return F;
    }

public:
    // A balanced flux difference must select the same Riemann branch
    // for both the evolving state and its reference on this face.
    struct NormalShock {
        decltype(T{} < T{}) active;
    };

    template <typename Mask = bool, typename Speed = std::nullptr_t>
    friend EulerState solveRiemannProblem(EulerState const& uL, EulerState const& uR, int dim,
        Mask const& transverseShock = false, Speed const& meshSpeed = nullptr) {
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
        T vR = irhoR * uR[dim];
        T vL = irhoL * uL[dim];
        T const pR = uR.getPressure(irhoR);
        T const pL = uL.getPressure(irhoL);
        T const a2R = kGamma * pR * irhoR;
        T const a2L = kGamma * pL * irhoL;
        T const aR = soundSpeed(a2R, pR, irhoR);
        T const aL = soundSpeed(a2L, pL, irhoL);
        EulerState const fL = uL.flux(dim, vL, pL, meshSpeed);
        EulerState const fR = uR.flux(dim, vR, pR, meshSpeed);
        // Sample the fan in the moving face frame. Recover pressure above in
        // the original frame so the dual-energy switch stays unchanged.
        if constexpr (!std::is_same_v<Speed, std::nullptr_t>) {
            vL -= meshSpeed;
            vR -= meshSpeed;
        }
        if constexpr (riemannSolver == RiemannSolver::llf) {
            T const sStar = max(aL + abs(vL), aR + abs(vR));
            for (int fi = 0; fi < kFields; fi++) {
                auto const large = max(abs(fL[fi]), abs(fR[fi])) >
                    std::numeric_limits<EleType>::max() / 2;
                if (std::experimental::any_of(large)) {
                    T before(kOne), after(kHalf);
                    where(large, before) = kHalf;
                    where(large, after) = kOne;
                    F[fi] = (before * fL[fi] + before * fR[fi] -
                        (before * sStar) * (uR[fi] - uL[fi])) * after;
                } else {
                    F[fi] = (fL[fi] + fR[fi] - sStar * (uR[fi] - uL[fi])) * kHalf;
                }
            }
        } else if constexpr (riemannSolver == RiemannSolver::hll) {
            T const sL = min(T(kZero), min(vL - aL, vR - aR));
            T const sR = max(T(kZero), max(vL + aL, vR + aR));
            // Normalize before multiplying by pressure, as in the HLLC fallback.
            T const invWidth = kOne / (sR - sL);
            T const leftWeight = sR * invWidth;
            T const rightWeight = -sL * invWidth;
            T const jumpWeight = sL * leftWeight;
            for (int fi = 0; fi < kFields; fi++) {
                F[fi] = leftWeight * fL[fi] + rightWeight * fR[fi] + jumpWeight * (uR[fi] - uL[fi]);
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
            constexpr bool widen = std::is_same_v<Mask, AdcWeight<T, true>>;
            constexpr bool adc = widen || std::is_same_v<Mask, AdcWeight<T>>;
            constexpr bool normalControl = dimensions > 1 && (!adc || widen);
            using Flag = decltype(vL > vR);
            auto const solve = [&](Flag normal, EulerState& result) {
                T sL = min(vL - aL, vRoe - aRoe);
                T sR = max(vR + aR, vRoe + aRoe);
                Flag shock(false);
                if constexpr (adc) {
                    static_assert(dimensions == 2);
                } else if constexpr (!std::is_same_v<Mask, NormalShock>) {
                    shock = Flag(transverseShock);
                }
                if constexpr (normalControl) {
                    // A stationary shock can have a vanishing Roe wave speed.
                    // Include both acoustic cones across the compression itself.
                    where(normal, sL) = min(sL, vR - aR);
                    where(normal, sR) = max(sR, vL + aL);
                    if constexpr (!adc) {
                        shock = shock || normal;
                    }
                }

                // After wave widening, HLLC and HLLE both use the upwind flux
                // outside the fan. Lanes may select opposite sides of the face.
                auto const inside = sL < kZero && sR > kZero;
                if (!std::experimental::any_of(inside)) {
                    auto const useRight = sR <= kZero;
                    for (int fi = 0; fi < kFields; ++fi) {
                        result[fi] = fL[fi];
                        where(useRight, result[fi]) = fR[fi];
                    }
                    return;
                }
                T const qL = uL.getDensity() * (sL - vL);
                T const qR = uR.getDensity() * (sR - vR);
                auto const contact = inside && !shock && qL < kZero && qR > kZero;
                T den = qL - qR;
                where(!contact, den) = kOne;
                T sStar = (pR - pL + qL * vL - qR * vR) / den;
                where(!contact, sStar) = kZero;
                // Both jump relations give the same pressure. Use the side on which
                // rounding the contact speed produces the smaller pressure error.
                // Averaging can bury the dilute pressure in a dense-side cancellation.
                T pLR = pL + qL * (sStar - vL);
                where(-qL > qR, pLR) = pR + qR * (sStar - vR);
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
                    result[fi] = fL[fi];
                    where(useRight, result[fi]) = fR[fi];
                    T star = stateWeight * uK - fluxWeight * result[fi];
                    if (fi == dim) {
                        star += pressureFlux;
                    } else if (fi == dimensions + 1) {
                        // Pressure work uses the inertial contact velocity.
                        if constexpr (std::is_same_v<Speed, std::nullptr_t>) {
                            star += sStar * pressureFlux;
                        } else {
                            star += (sStar + meshSpeed) * pressureFlux;
                        }
                    }
                    where(useStar, result[fi]) = star;
                }

                // Reuse the outer bounds for both shock stabilization and invalid stars.
                auto const fallback = inside && !useStar;
                auto twoWave = fallback;
                if constexpr (adc) {
                    twoWave = twoWave || (useStar && transverseShock.omega < kOne);
                }
                if (std::experimental::any_of(twoWave)) {
                    T lower(kZero), upper(kOne);
                    where(twoWave, lower) = sL;
                    where(twoWave, upper) = sR;
                    T const invWidth = kOne / (upper - lower);
                    T const leftWeight = upper * invWidth;
                    T const rightWeight = -lower * invWidth;
                    T const jumpWeight = lower * leftWeight;
                    for (int fi = 0; fi < kFields; ++fi) {
                        T const hlle = leftWeight * fL[fi] + rightWeight * fR[fi] +
                            jumpWeight * (uR[fi] - uL[fi]);
                        where(fallback, result[fi]) = hlle;
                        if constexpr (adc) {
                            // For a y face the controlled entries are rho*v and
                            // rho*u*v (the x momentum carried through that face).
                            if (fi == dimensions || fi == 1 - dim) {
                                where(twoWave && useStar, result[fi]) =
                                    hlle + transverseShock.omega * (result[fi] - hlle);
                            }
                        }
                    }
                }
            };

            if constexpr (normalControl && std::is_same_v<Mask, NormalShock>) {
                solve(transverseShock.active, F);
            } else if constexpr (normalControl) {
                // Blend the complete normal-off and normal-on fluxes around Q = 2.
                // Test reciprocal bounds first so extreme pressure ratios never overflow.
                constexpr EleType halfWidth = EleType(0.02);
                T const low = min(pL, pR), high = max(pL, pR);
                auto const compress = strongCompression(vL, vR, aL, aR);
                auto const full = compress && low <= high * (kOne / (kTwo + halfWidth));
                solve(full, F);
                auto const blend = compress && !full && low < high * (kOne / (kTwo - halfWidth));
                if (std::experimental::any_of(blend)) {
                    T numerator(kTwo), denominator(kOne);
                    where(blend, numerator) = high;
                    where(blend, denominator) = low;
                    T const t = kHalf + (numerator / denominator - kTwo) / (kTwo * halfWidth);
                    T const weight = max(T(kZero), min(T(kOne), t));
                    EulerState controlled;
                    solve(full || blend, controlled);
                    for (int fi = 0; fi < kFields; ++fi)
                        where(blend, F[fi]) = F[fi] + weight * (controlled[fi] - F[fi]);
                }
            } else {
                solve(Flag(false), F);
            }
        }
        return F;
    }
    bool sanityCheck() const {
        return std::experimental::all_of(
            getDensity() > kZero && getEnergy() > kZero && getTau() > kZero);
    }

    // A positive tracer supplies pressure even when the thermal residual is unresolved.
    static T positiveTheta(T const &mean, T const &minimum,
        EleType fraction = std::sqrt(std::numeric_limits<EleType>::epsilon())) {
        using std::experimental::where;
        T const margin = fraction * mean;
        auto const limit = minimum < margin;
        T theta(kOne);
        if (std::experimental::any_of(limit)) {
            T denominator(kOne);
            where(limit, denominator) = mean - minimum;
            where(limit, theta) = (mean - margin) / denominator;
        }
        return theta;
    }

    friend T findPositivityPreservingTheta(EulerState const &mean, EulerState const &lower,
        EleType densityFraction = std::sqrt(std::numeric_limits<EleType>::epsilon())) {
        using std::min;
        return min(positiveTheta(mean.getDensity(), lower.getDensity(), densityFraction),
            min(positiveTheta(mean.getEnergy(), lower.getEnergy()),
                positiveTheta(mean.getTau(), lower.getTau())));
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

template <typename T, int dimensions, RiemannSolver solver, typename Gamma>
struct CanDoArithmetic<EulerState<T, dimensions, solver, Gamma>> {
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
