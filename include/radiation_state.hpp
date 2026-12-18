// Radiation moments, M1 characteristic speeds and HLL fluxes.
/******************************************************************************
 Copyright (C) 2024  Dominic C. Marcello
*******************************************************************************/

#ifndef INCLUDE_RADIATIONSTATE_HPP_
#define INCLUDE_RADIATIONSTATE_HPP_

#include <vector>

#include "constants.hpp"
#include "matrix.hpp"

template <typename T, int dimensions = 3>
struct RadiationState : public std::array<T, 1 + dimensions> {
    static constexpr int kFluxIndex = 0;
    static constexpr int kFluxYIndex = 1;
    static constexpr int kFluxZIndex = 2;
    static constexpr int kEnergyIndex = dimensions;
    static constexpr int kFields = 1 + dimensions;
    using BaseType = std::array<T, kFields>;
    using value_type = T;
    using EigensysType = std::pair<std::array<T, kFields>, SquareMatrix<T, kFields>>;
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
    std::array<T, kFields> eigenvalues(int dim) const {
        std::array<T, kFields> lambda{};
        auto const cons = getCodeConstants();
        using std::sqrt;
        auto const& U = *this;
        T const F = sqrt(fluxSquared());
        T const f = F / U[kEnergyIndex];
        if ((1 > f) && (f > 0)) {
            T const finv = T(1) / F;
            T const mu = U[dim] * finv;
            T const sqrt4m3f2 = sqrt(T(4.0) - T(3.0) * sqr(f));
            T const lambda1 = T(cons.c) * f * mu / sqrt4m3f2;
            T const lambda2 = T(cons.c) *
                sqrt((T(2.0) / T(3.0) * (T(4.0) - T(3.0) * sqr(f) - sqrt4m3f2)) +
                    T(2.0) * (T(2.0) - sqr(f) - sqrt4m3f2) * sqr(mu)) /
                sqrt4m3f2;
            lambda.front() = lambda1 + lambda2;
            lambda.back() = lambda1 - lambda2;
            for (int i = 1; i < kFields - 1; i++) {
                lambda[i] = T(cons.c) * T(3) * f * mu / (T(2) + sqrt4m3f2);
            }
        } else if (f == 1) {
            T const finv = T(1) / F;
            T const mu = U[dim] * finv;
            lambda.front() = T(cons.c) * mu;
            lambda.back() = T(cons.c) * mu;
            for (int i = 1; i < kFields - 1; i++) {
                lambda[i] = T(cons.c) * mu;
            }
        } else if (f == 0) {
            lambda.front() = T(cons.c) * sqrt(T(1.0 / 3.0));
            lambda.back() = -T(cons.c) * sqrt(T(1.0 / 3.0));
            for (int i = 1; i < kFields - 1; i++) {
                lambda[i] = T(0.0);
            }
        } else {
            printf("\n%e\n", f - 1.0);
            assert(false);
            abort();
        }
        return lambda;
    }
    EigensysType eigenSystem(int d) const {
        EigensysType rc;
        auto& lambda = rc.first;
        auto& R = rc.second;
        std::fill(R.begin(), R.end(), T(0));
        lambda = eigenvalues(d);
        R(d, 0) = lambda.front();
        R(dimensions, 0) = T(1);
        R(d, dimensions) = lambda.back();
        R(dimensions, dimensions) = T(1);
        if constexpr (dimensions > 1) {
            using std::sqrt;
            T const invE = T(1) / getEnergy();
            T const s = sqrt(T(4) - T(3) * fluxSquared() * invE * invE);
            T const invH = T(3) * invE / (T(2) + s);
            T const beta = getFlux(d) * invH;
            T const normal = T(1) - sqr(beta);
            T const transverse = (T(4) - s) / T(3) - beta * getFlux(d) * invE;
            for (int i = 1; i < dimensions; ++i) {
                int const j = i == d ? 0 : i;
                R(j, i) = T(1);
                if (getFlux(j) == T(0) || normal <= T(0) || transverse <= T(0)) {
                    continue;
                }
                // Differentiate P_jd = F_j beta_d + p delta_jd. The transverse modes have dp = 0.
                T const betaJ = getFlux(j) * invH;
                R(j, 0) = betaJ * (T(1) - beta * lambda.front()) / normal;
                R(j, dimensions) = betaJ * (T(1) - beta * lambda.back()) / normal;
                R(dimensions, i) = getFlux(j) * invE / transverse;
                R(d, i) = beta * R(dimensions, i);
            }
        }
        return rc;
    }
    RadiationState flux(int d1) const noexcept {
        auto const& U = *this;
        RadiationState flux;
        T const F2 = fluxSquared();
        T const F = sqrt(F2);
        if (F) {
            T const f2inv = T(1) / F2;
            T const f = F / U[kEnergyIndex];
            T const Xi = (T(5.0) - T(2.0) * sqrt(T(4.0) - T(3.0) * sqr(f))) / T(3.0);
            T const cd = (T(1.0) - Xi) / T(2.0);
            T const cs = (T(3.0) * Xi - T(1.0)) / T(2.0);
            flux[kEnergyIndex] = U[kFluxIndex + d1];
            for (int d2 = 0; d2 < dimensions; d2++) {
                flux[kFluxIndex + d2] =
                    cs * U[kFluxIndex + d1] * U[kFluxIndex + d2] * f2inv * U[kEnergyIndex];
            }
            flux[kFluxIndex + d1] += cd * U[kEnergyIndex];
        } else {
            flux.fill(T(0));
            flux[kFluxIndex + d1] = T(1.0 / 3.0) * U[kEnergyIndex];
        }
        return flux;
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
    friend RadiationState solveRiemannProblem(
        RadiationState const& uL, RadiationState const& uR, int dim) noexcept {
        RadiationState fR, fL;
        fL = uL.flux(dim);
        fR = uR.flux(dim);
        auto lambdaL = uL.eigenvalues(dim);
        auto lambdaR = uR.eigenvalues(dim);
        T sR = T(0);
        T sL = T(0);
        for (int l = 0; l < kFields; l++) {
            sR = std::max(sR, lambdaR[l]);
            sR = std::max(sR, lambdaL[l]);
            sL = std::min(sL, lambdaR[l]);
            sL = std::min(sL, lambdaL[l]);
        }
        if (sR == sL) {
            return fL;
        }
        return (sR * fL - sL * fR + sR * sL * (uR - uL)) / (sR - sL);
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
