// Conserved Euler states, characteristic decomposition and interface fluxes.
#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <experimental/simd>
#include <string>
#include <vector>

#include "box.hpp"
#include "container_arithmetic.hpp"
#include "matrix.hpp"
#include "simd.hpp"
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
    static constexpr EleType kThird = kOne / kThree;
    static constexpr EleType kHalf = kOne / kTwo;
    static constexpr EleType kGamma = kFive * kThird;
    static constexpr EleType kGammaMinusOne = kGamma - kOne;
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
    std::array<T, kFields> eigenvalues(int dim) const
        requires(!cell_simd::isStorage<T>)
    {
        using std::sqrt;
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
    EigensysType eigenSystem(int dim) const
        requires(!cell_simd::isStorage<T>)
    {
        using std::sqrt;
        EigensysType rc;
        auto& eigenvalues = rc.first;
        auto& eigenvectors = rc.second;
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
    EulerState flux(int d1) const
        requires(!cell_simd::isStorage<T>)
    {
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
    friend EulerState solveRiemannProblem(EulerState const& uL, EulerState const& uR, int dim)
        requires(!cell_simd::isStorage<T>)
    {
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
        T const a2R = kGamma * pR * irhoR;
        T const a2L = kGamma * pL * irhoL;
        T const aR = sqrt(a2R);
        T const aL = sqrt(a2L);
        EulerState const fL = uL.flux(dim);
        EulerState const fR = uR.flux(dim);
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
    bool sanityCheck() const
        requires(!cell_simd::isStorage<T>)
    {
        T internal = getDensity() * getEnergy();
        for (int d = 0; d < dimensions; ++d) {
            internal -= kHalf * sqr((*this)[d]);
        }
        return std::experimental::all_of(getDensity() > kZero && internal > kZero);
    }
    friend T findPositivityPreservingTheta(EulerState const& u0, EulerState const& uh)
        requires(!cell_simd::isStorage<T>)
    {
        using std::max;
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
        // Positive pressure requires rho * E - |S|^2 / 2 >= 0 along the segment.
        T a = de * drho;
        T b = energy * drho + de * rho;
        T c = energy * rho;
        for (int d = 0; d < dimensions; ++d) {
            T const delta = uh[d] - u0[d];
            a -= kHalf * sqr(delta);
            b -= u0[d] * delta;
            c -= kHalf * sqr(u0[d]);
        }
        auto const limitPressure = !((a * theta + b) * theta + c >= kZero);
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

    template <typename V>
    EulerState<V, dimensions, riemannSolver> loadPack(size_t i) const
        requires cell_simd::isStorage<T>
    {
        return cell_simd::load<V>(*this, i);
    }
    BaseType eigenvalues(int dim) const
        requires cell_simd::isStorage<T>
    {
        return mapFields<BaseType>([dim](auto const& u) { return u.eigenvalues(dim); });
    }
    EigensysType eigenSystem(int dim) const
        requires cell_simd::isStorage<T>
    {
        EigensysType result;
        size_t const count = getDensity().size();
        for (auto& row : result.first) {
            row.resize(count);
        }
        for (auto& row : result.second) {
            row.resize(count);
        }
        forEachSimd<EleType>(Box<1, size_t>(count), [&]<typename V>(auto const& point) {
            size_t const i = point[0];
            auto const system = loadPack<V>(i).eigenSystem(dim);
            cell_simd::store(result.first, i, system.first);
            for (int r = 0; r < kFields; ++r) {
                for (int c = 0; c < kFields; ++c) {
                    cell_simd::store(result.second(r, c), i, system.second(r, c));
                }
            }
        });
        return result;
    }
    EulerState flux(int dim) const
        requires cell_simd::isStorage<T>
    {
        return mapFields<EulerState>([dim](auto const& u) { return u.flux(dim); });
    }
    friend EulerState solveRiemannProblem(EulerState const& uL, EulerState const& uR, int dim)
        requires cell_simd::isStorage<T>
    {
        return uL.template mapFields<EulerState>(
            [dim](auto const& l, auto const& r) { return solveRiemannProblem(l, r, dim); }, uR);
    }
    bool sanityCheck() const
        requires cell_simd::isStorage<T>
    {
        bool valid = true;
        forEachSimd<EleType>(
            Box<1, size_t>(getDensity().size()), [&]<typename V>(auto const& point) {
                valid = valid && loadPack<V>(point[0]).sanityCheck();
            });
        return valid;
    }
    friend T findPositivityPreservingTheta(EulerState const& u0, EulerState const& uh)
        requires cell_simd::isStorage<T>
    {
        T theta(u0.getDensity().size());
        forEachSimd<EleType>(Box<1, size_t>(theta.size()), [&]<typename V>(auto const& point) {
            size_t const i = point[0];
            cell_simd::store(theta, i,
                findPositivityPreservingTheta(
                    u0.template loadPack<V>(i), uh.template loadPack<V>(i)));
        });
        return theta;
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

private:
    template <typename Result, typename... Others>
    Result mapFields(auto operation, Others const&... others) const
        requires cell_simd::isStorage<T>
    {
        Result result;
        size_t const count = getDensity().size();
        for (auto& row : result) {
            row.resize(count);
        }
        forEachSimd<EleType>(Box<1, size_t>(count), [&]<typename V>(auto const& point) {
            size_t const i = point[0];
            cell_simd::store(
                result, i, operation(loadPack<V>(i), others.template loadPack<V>(i)...));
        });
        return result;
    }
};

template <typename T, int dimensions, RiemannSolver solver>
struct CanDoArithmetic<EulerState<T, dimensions, solver>> {
    static constexpr bool value = !cell_simd::isStorage<T>;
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
