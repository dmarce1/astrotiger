// Conserved Euler states, characteristic decomposition and interface fluxes.
#pragma once

#include <array>
#include <cmath>
#include <string>
#include <vector>

#include "container_arithmetic.hpp"
#include "matrix.hpp"
#include "util.hpp"

enum class RiemannSolver : int {
    llf,    // Local Lax–Friedrichs flux.
    hll,    // Two-wave Harten–Lax–van Leer flux.
    hllc    // HLL with a resolved contact wave.
};

template <typename T, int dimensions, RiemannSolver riemannSolver = RiemannSolver::llf>
struct EulerState : public std::array<T, 2 + dimensions> {
    static_assert(dimensions <= 3);
    using EleType = typename ElementType<T>::type;
    static constexpr int kFields = 2 + dimensions;
    static constexpr EleType kZero = EleType(0);
    static constexpr EleType kOne = EleType(1);
    static constexpr EleType kTwo = EleType(2);
    static constexpr EleType kThree = EleType(3);
    static constexpr EleType kFour = EleType(4);
    static constexpr EleType kFive = EleType(5);
    static constexpr EleType kQuarter = kOne / kFour;
    static constexpr EleType kThird = kOne / kThree;
    static constexpr EleType kHalf = kOne / kTwo;
    static constexpr EleType kGamma = kFive * kThird;
    static constexpr EleType kGammaMinusOne = kGamma - kOne;
    static constexpr EleType kGammaPlusOneOverTwoGamma = (kGamma + kOne) / (kTwo * kGamma);
    static constexpr EleType kInverseGammaMinusOne = kOne / kGammaMinusOne;
    using BaseType = std::array<T, kFields>;
    using value_type = T;
    using EigensysType = std::pair<std::array<T, kFields>, SquareMatrix<T, kFields>>;
    static int dimCount() noexcept {
        return dimensions;
    }
    static constexpr int fieldCount() noexcept {
        return kFields;
    }
    EulerState() = default;
    EulerState(BaseType const& other)
      : BaseType(other) {}
    EulerState(T const& other) {
        this->fill(other);
    }
    std::array<T, kFields> eigenvalues(int dim) const {
        std::array<T, kFields> lambda;
        T const irho = kOne / getDensity();
        T const v = (*this)[dim] * irho;
        T ek = kHalf * irho * (*this)[0] * (*this)[0];
        for (int d2 = 1; d2 < dimensions; d2++) {
            ek += kHalf * irho * (*this)[d2] * (*this)[d2];
        }
        T const ei = getEnergy() - ek;
        T const p = kGammaMinusOne * ei;
        T const a = sqrt(kGamma * p * irho);
        std::fill(lambda.begin(), lambda.end(), v);
        lambda[dimensions - 1] -= a;
        lambda[dimensions + 1] += a;
        return lambda;
    }
    EigensysType eigenSystem(int dim) const {
        EigensysType rc;
        auto& eigenvalues = rc.first;
        auto& eigenvectors = rc.second;
        for (int r = 0; r < kFields; r++) {
            eigenvalues[r] = allocateLike((*this)[0]);
            for (int c = 0; c < kFields; c++) {
                eigenvectors(r, c) = allocateLike((*this)[0]);
            }
        }
        T const irho = kOne / getDensity();
        std::array<T, dimensions> u;
        for (int d2 = 0; d2 < dimensions; d2++) {
            u[d2] = (*this)[d2] * irho;
        }
        if (dim != dimensions - 1) {
            std::swap(u[dim], u[dimensions - 1]);
        }
        T ek = kHalf * u[0] * u[0];
        for (int d2 = 1; d2 < dimensions; d2++) {
            ek += kHalf * u[d2] * u[d2];
        }
        T const ei = getEnergy() * irho - ek;
        T const p = kGammaMinusOne * getDensity() * ei;
        T const a = sqrt(kGamma * p * irho);
        T const h = (p + getEnergy()) * irho;
        T const v = u[dimensions - 1];
        std::fill(eigenvalues.begin(), eigenvalues.end(), v);
        eigenvalues[dimensions - 1] -= a;
        eigenvalues[dimensions + 1] += a;
        for (int r = 0; r < dimensions; r++) {
            for (int c = 0; c < dimensions - 1; c++) {
                eigenvectors(r, c) = (r == c) ? kOne : kZero;
            }
            eigenvectors(r, dimensions - 1) = u[r];
            eigenvectors(r, dimensions) = u[r];
            eigenvectors(r, dimensions + 1) = u[r];
        }
        for (int c = 0; c < dimensions - 1; c++) {
            eigenvectors(dimensions, c) = kZero;
            eigenvectors(dimensions + 1, c) = u[c];
        }
        for (int c = dimensions - 1; c <= dimensions + 1; c++) {
            eigenvectors(dimensions, c) = kOne;
        }
        eigenvectors(dimensions - 1, dimensions - 1) -= a;
        eigenvectors(dimensions - 1, dimensions + 1) += a;
        eigenvectors(dimensions + 1, dimensions - 1) = h - a * v;
        eigenvectors(dimensions + 1, dimensions) = ek;
        eigenvectors(dimensions + 1, dimensions + 1) = h + a * v;
        if (dim != dimensions - 1) {
            for (int c = 0; c < kFields; c++) {
                std::swap(eigenvectors(dimensions - 1, c), eigenvectors(dim, c));
            }
        }
        return rc;
    }
    EulerState flux(int d1) const {
        EulerState F;
        T const irho = kOne / getDensity();
        std::array<T, dimensions> v;
        for (int d2 = 0; d2 < dimensions; d2++) {
            v[d2] = (*this)[d2] * irho;
        }
        T ek = kHalf * v[0] * (*this)[0];
        for (int d2 = 1; d2 < dimensions; d2++) {
            ek += kHalf * v[d2] * (*this)[d2];
        }
        T const ei = getEnergy() - ek;
        T const p = kGammaMinusOne * ei;
        T const u = v[d1];
        F[dimensions] = (*this)[d1];
        F[dimensions + 1] = u * (getEnergy() + p);
        for (int d2 = 0; d2 < dimensions; d2++) {
            F[d2] = u * (*this)[d2];
        }
        F[d1] += p;
        return F;
    }
    friend EulerState solveRiemannProblem(EulerState const& uL, EulerState const& uR, int dim) {
        using namespace math;
        EulerState F;
        T const irhoR = kOne / uR.getDensity();
        T const irhoL = kOne / uL.getDensity();
        T const vR = irhoR * uR[dim];
        T const vL = irhoL * uL[dim];
        T ekR, ekL;
        ekR = kHalf * irhoR * uR[0] * uR[0];
        ekL = kHalf * irhoL * uL[0] * uL[0];
        for (int d2 = 1; d2 < dimensions; d2++) {
            ekR += kHalf * irhoR * uR[d2] * uR[d2];
            ekL += kHalf * irhoL * uL[d2] * uL[d2];
        }
        T const eiR = uR.getEnergy() - ekR;
        T const eiL = uL.getEnergy() - ekL;
        T const pR = kGammaMinusOne * eiR;
        T const pL = kGammaMinusOne * eiL;
        T const aR = sqrt(kGamma * pR * irhoR);
        T const aL = sqrt(kGamma * pL * irhoL);
        EulerState const fL = uL.flux(dim);
        EulerState const fR = uR.flux(dim);
        if constexpr (riemannSolver == RiemannSolver::llf) {
            T const sStar = max(aL + abs(vL), aR + abs(vR));
            for (int fi = 0; fi < kFields; fi++) {
                F[fi] = (fL[fi] + fR[fi] - sStar * (uR[fi] - uL[fi])) * kHalf;
            }
        } else if constexpr (riemannSolver == RiemannSolver::hll) {
            T const sL = min(kZero, min(T(vL - aL), T(vR - aR)));
            T const sR = max(kZero, max(T(vL + aL), T(vR + aR)));
            T const w = EleType(1) / (sR - sL);
            for (int fi = 0; fi < kFields; fi++) {
                F[fi] = w * (sR * fL[fi] - sL * fR[fi] + sL * sR * (uR[fi] - uL[fi]));
            }
        } else {
            EulerState fStar, uK, fK;
            T const pStar = max(kZero,
                T(kHalf *
                    (pR + pL -
                        kQuarter * (vR - vL) * (aR + aL) * (uR.getDensity() + uL.getDensity()))));
            T const qL = sqrt(kOne + kGammaPlusOneOverTwoGamma * max(kZero, T(pStar / pL - kOne)));
            T const qR = sqrt(kOne + kGammaPlusOneOverTwoGamma * max(kZero, T(pStar / pR - kOne)));
            T const sL = vL - qL * aL;
            T const sR = vR + qR * aR;
            T const num =
                pR - pL + vL * uL.getDensity() * (sL - vL) - vR * uR.getDensity() * (sR - vR);
            T const den = uL.getDensity() * (sL - vL) - uR.getDensity() * (sR - vR);
            T const sStar = num / den;
            T const pLR = kHalf *
                (pR + pL + uL.getDensity() * (sL - vL) * (sStar - vL) +
                    uR.getDensity() * (sR - vR) * (sStar - vR));
            T const wL = kHalf + copysign(kHalf, sStar);
            T const wR = kHalf - copysign(kHalf, sStar);
            T const sK = wL * sL + wR * sR;
            for (int fi = 0; fi < kFields; fi++) {
                uK[fi] = wL * uL[fi] + wR * uR[fi];
                fK[fi] = wL * fL[fi] + wR * fR[fi];
            }
            T const iden = kOne / (sK - sStar);
            for (int fi = 0; fi < kFields; fi++) {
                fStar[fi] = sStar * (sK * uK[fi] - fK[fi]) * iden;
            }
            T const tmp = sK * pLR * iden;
            fStar[dim] += tmp;
            fStar.back() += sStar * tmp;
            T const sStarK = sStar * sK;
            T const wD = (kHalf - copysign(kHalf, T(kHalf * sStar * sK)));
            for (int fi = 0; fi < kFields; fi++) {
                F[fi] = wD * fStar[fi] + (kOne - wD) * fK[fi];
            }
        }
        return F;
    }
    bool sanityCheck() const {
        auto const valid = [&](auto const& at) {
            EleType const rho = at(getDensity());
            EleType internal = rho * at(getEnergy());
            for (int d = 0; d < dimensions; ++d) {
                internal -= kHalf * sqr(at((*this)[d]));
            }
            return rho > kZero && internal > kZero;
        };
        if constexpr (HasSize<T>) {
            for (size_t i = 0; i < getDensity().size(); ++i) {
                if (!valid([i](T const& v) { return v[i]; })) {
                    return false;
                }
            }
            return true;
        } else {
            return valid([](T v) { return v; });
        }
    }
    friend T findPositivityPreservingTheta(EulerState const& u0, EulerState const& uh) {
        auto const limit = [&](auto const& at) {
            using std::max;
            using std::sqrt;
            constexpr EleType kEpsRho = EleType(1e-13);
            EleType const rho = at(u0.getDensity());
            EleType const drho = at(uh.getDensity()) - rho;
            EleType const energy = at(u0.getEnergy());
            EleType const de = at(uh.getEnergy()) - energy;
            EleType const theta =
                drho < kZero && rho + drho < kEpsRho ? max(kZero, (kEpsRho - rho) / drho) : kOne;
            // Positive pressure requires rho * E - |S|^2 / 2 >= 0 along the segment.
            EleType a = de * drho;
            EleType b = energy * drho + de * rho;
            EleType c = energy * rho;
            for (int d = 0; d < dimensions; ++d) {
                EleType const momentum = at(u0[d]);
                EleType const delta = at(uh[d]) - momentum;
                a -= kHalf * sqr(delta);
                b -= momentum * delta;
                c -= kHalf * sqr(momentum);
            }
            if ((a * theta + b) * theta + c >= kZero) {
                return theta;
            }
            EleType const disc = sqrt(max(kZero, b * b - kFour * a * c));
            return b < kZero ? kTwo * c / (disc - b) : -(disc + b) / (kTwo * a);
        };
        if constexpr (HasSize<T>) {
            T theta(u0.getDensity().size());
            for (size_t i = 0; i < theta.size(); ++i) {
                theta[i] = limit([i](T const& v) { return v[i]; });
            }
            return theta;
        } else {
            return limit([](T v) { return v; });
        }
    }
    T const& getDensity() const {
        return (*this)[dimensions];
    }
    T const& getEnergy() const {
        return (*this)[dimensions + 1];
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
        u.setMomentum(0, kVL * kRhoL);
    } else {
        u.setDensity(kRhoR);
        u.setEnergy(kER);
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
