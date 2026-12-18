#pragma once

#include "ContainerArithmetic.hpp"
#include "Matrix.hpp"
#include "Util.hpp"
#include <array>
#include <cmath>
#include <vector>
#include <string>

enum class RiemannSolver : int {
	LLF, HLL, HLLC
};

template<typename T, int D, RiemannSolver riemannSolver = RiemannSolver::LLF>
struct EulerState: public std::array<T, 2 + D> {
	static_assert(D <= 3);
	using EleType = typename ElementType<T>::type;
	static constexpr int NF = 2 + D;
	static constexpr EleType zero = EleType(0);
	static constexpr EleType one = EleType(1);
	static constexpr EleType two = EleType(2);
	static constexpr EleType three = EleType(3);
	static constexpr EleType four = EleType(4);
	static constexpr EleType five = EleType(5);
	static constexpr EleType quarter = one / four;
	static constexpr EleType third = one / three;
	static constexpr EleType half = one / two;
	static constexpr EleType gamma = five * third;
	static constexpr EleType gamm1 = gamma - one;
	static constexpr EleType gamp1o2gam = (gamma + one) / (two * gamma);
	static constexpr EleType igamm1 = one / gamm1;
	using base_type = std::array<T, NF>;
	using value_type = T;
	using eigensys_type = std::pair<std::array<T, NF>, SquareMatrix<T, NF>>;
	static int dimCount() noexcept {
		return D;
	}
	static constexpr int fieldCount() noexcept {
		return NF;
	}
	EulerState() = default;
	EulerState(base_type const &other) : base_type(other) {
	}
	EulerState(T const &other) {
		this->fill(other);
	}
	std::array<T, NF> eigenvalues(int dim) const {
		std::array<T, NF> lambda;
		T const irho = one / getDensity();
		T const v = (*this)[dim] * irho;
		T ek = half * irho * (*this)[0] * (*this)[0];
		for(int d2 = 1; d2 < D; d2++) {
			ek += half * irho* (*this)[d2] * (*this)[d2];
		}
		T const ei = getEnergy() - ek;
		T const p = gamm1 * ei;
		T const a = sqrt(gamma * p * irho);
		std::fill(lambda.begin(), lambda.end(), v);
		lambda[D - 1] -= a;
		lambda[D + 1] += a;
		return lambda;

	}
	eigensys_type eigenSystem(int dim) const {
		eigensys_type rc;
		auto& eigenvalues = rc.first;
		auto& eigenvectors = rc.second;
		for(int r = 0; r < NF; r++) {
			eigenvalues[r] = allocateLike((*this)[0]);
			for(int c = 0; c < NF; c++) {
				eigenvectors(r, c) = allocateLike((*this)[0]);
			}
		}
		T const irho = one / getDensity();
		std::array<T, D> u;
		for(int d2 = 0; d2 < D; d2++) {
			u[d2] = (*this)[d2] * irho;
		}
		if(dim != D - 1) {
			std::swap(u[dim], u[D - 1]);
		}
		T ek = half * u[0] * u[0];
		for(int d2 = 1; d2 < D; d2++) {
			ek += half * u[d2] * u[d2];
		}
		T const ei = getEnergy() * irho - ek;
		T const p = gamm1 * getDensity() * ei;
		T const a = sqrt(gamma * p * irho);
		T const h = (p + getEnergy()) * irho;
		T const v = u[D - 1];
		std::fill(eigenvalues.begin(), eigenvalues.end(), v);
		eigenvalues[D - 1] -= a;
		eigenvalues[D + 1] += a;
		for(int r = 0; r < D; r++) {
			for(int c = 0; c < D - 1; c++) {
				eigenvectors(r, c) = (r == c) ? one : zero;
			}
			eigenvectors(r, D - 1) = u[r];
			eigenvectors(r, D) = u[r];
			eigenvectors(r, D + 1) = u[r];
		}
		for(int c = 0; c < D - 1; c++) {
			eigenvectors(D, c) = zero;
			eigenvectors(D + 1, c) = u[c];
		}
		for(int c = D - 1; c <= D + 1; c++) {
			eigenvectors(D, c) = one;
		}
		eigenvectors(D - 1, D - 1) -= a;
		eigenvectors(D - 1, D + 1) += a;
		eigenvectors(D + 1, D - 1) = h - a * v;
		eigenvectors(D + 1, D) = ek;
		eigenvectors(D + 1, D + 1) = h + a * v;
		if( dim != D - 1 ) {
			for(int c = 0; c < NF; c++) {
				std::swap(eigenvectors(D - 1, c), eigenvectors(dim, c));
			}
		}
		return rc;
	}
	EulerState flux(int d1) const {
		EulerState F;
		T const irho = one / getDensity();
		std::array<T, D> v;
		for(int d2 = 0; d2 < D; d2++) {
			v[d2] = (*this)[d2] * irho;
		}
		T ek = half * v[0] * (*this)[0];
		for(int d2 = 1; d2 < D; d2++) {
			ek += half * v[d2] * (*this)[d2];
		}
		T const ei = getEnergy() - ek;
		T const p = gamm1 * ei;
		T const u = v[d1];
		F[D] = (*this)[d1];
		F[D + 1] = u * (getEnergy() + p);
		for(int d2 = 0; d2 < D; d2++) {
			F[d2] = u * (*this)[d2];
		}
		F[d1] += p;
		return F;
	}
	friend EulerState solveRiemannProblem(const EulerState &uL, const EulerState &uR, int dim) {
		using namespace Math;
		EulerState F;
		T const irhoR = one / uR.getDensity();
		T const irhoL = one / uL.getDensity();
		T const vR = irhoR * uR[dim];
		T const vL = irhoL * uL[dim];
		T ekR, ekL;
		ekR = half * irhoR * uR[0] * uR[0];
		ekL = half * irhoL * uL[0] * uL[0];
		for(int d2 = 1; d2 < D; d2++) {
			ekR += half * irhoR * uR[d2] * uR[d2];
			ekL += half * irhoL * uL[d2] * uL[d2];
		}
		T const eiR = uR.getEnergy() - ekR;
		T const eiL = uL.getEnergy() - ekL;
		T const pR = gamm1 * eiR;
		T const pL = gamm1 * eiL;
		T const aR = sqrt(gamma * pR * irhoR);
		T const aL = sqrt(gamma * pL * irhoL);
		EulerState const fL = uL.flux(dim);
		EulerState const fR = uR.flux(dim);
		if constexpr(riemannSolver == RiemannSolver::LLF) {
			T const sStar = max(aL + abs(vL), aR + abs(vR));
			for(int fi = 0; fi < NF; fi++) {
				F[fi] = (fL[fi] + fR[fi] - sStar * (uR[fi] - uL[fi])) * half;
			}
		} else if constexpr(riemannSolver == RiemannSolver::HLL) {
			T const sL = min(zero, min(T(vL - aL), T(vR - aR)));
			T const sR = max(zero, max(T(vL + aL), T(vR + aR)));
			T const w = EleType(1) / (sR - sL);
			for(int fi = 0; fi < NF; fi++) {
				F[fi] = w * (sR * fL[fi] - sL * fR[fi] + sL * sR * (uR[fi] - uL[fi]));
			}
		} else/*if constexpr(riemannSolver == RiemannSolver::HLLC)*/{
			EulerState fStar, uK, fK;
			T const pStar = max(zero, T(half * (pR + pL - quarter * (vR - vL) * (aR + aL) * (uR.getDensity() + uL.getDensity()))));
			T const qL = sqrt(one + gamp1o2gam * max(zero, T(pStar / pL - one)));
			T const qR = sqrt(one + gamp1o2gam * max(zero, T(pStar / pR - one)));
			T const sL = vL - qL * aL;
			T const sR = vR + qR * aR;
			T const num = pR - pL + vL * uL.getDensity() * (sL - vL) - vR * uR.getDensity() * (sR - vR);
			T const den = uL.getDensity() * (sL - vL) - uR.getDensity() * (sR - vR);
			T const sStar = num / den;
			T const pLR = half * (pR + pL + uL.getDensity() * (sL - vL) * (sStar - vL) + uR.getDensity() * (sR - vR) * (sStar - vR));
			T const wL = half + copysign(half, sStar);
			T const wR = half - copysign(half, sStar);
			T const sK = wL * sL + wR * sR;
			for(int fi = 0; fi < NF; fi++) {
				uK[fi] = wL * uL[fi] + wR * uR[fi];
				fK[fi] = wL * fL[fi] + wR * fR[fi];
			}
			T const iden = one / (sK - sStar);
			for(int fi = 0; fi < NF; fi++) {
				fStar[fi] = sStar * (sK * uK[fi] - fK[fi]) * iden;
			}
			T const tmp = sK * pLR * iden;
			fStar[dim] += tmp;
			fStar.back() += sStar * tmp;
			T const sStarK = sStar * sK;
			T const wD = (half - copysign(half, T(half * sStar * sK)));
			for(int fi = 0; fi < NF; fi++) {
				F[fi] = wD * fStar[fi] + (one - wD) * fK[fi];
			}
		}
		return F;
	}
	bool sanityCheck() const {
		auto const valid = [&](auto const& at) {
			EleType const rho = at(getDensity());
			EleType internal = rho * at(getEnergy());
			for (int d = 0; d < D; ++d) {
				internal -= half * sqr(at((*this)[d]));
			}
			return rho > zero && internal > zero;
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
	friend T findPositivityPreservingTheta(EulerState const &u0, EulerState const &uh) {
		auto const limit = [&](auto const& at) {
			using std::max;
			using std::sqrt;
			constexpr EleType epsRho = EleType(1e-13);
			EleType const rho = at(u0.getDensity());
			EleType const drho = at(uh.getDensity()) - rho;
			EleType const energy = at(u0.getEnergy());
			EleType const de = at(uh.getEnergy()) - energy;
			EleType const theta = drho < zero && rho + drho < epsRho ? max(zero, (epsRho - rho) / drho) : one;
			// Positive pressure requires rho * E - |S|^2 / 2 >= 0 along the segment.
			EleType a = de * drho;
			EleType b = energy * drho + de * rho;
			EleType c = energy * rho;
			for (int d = 0; d < D; ++d) {
				EleType const momentum = at(u0[d]);
				EleType const delta = at(uh[d]) - momentum;
				a -= half * sqr(delta);
				b -= momentum * delta;
				c -= half * sqr(momentum);
			}
			if ((a * theta + b) * theta + c >= zero) {
				return theta;
			}
			EleType const disc = sqrt(max(zero, b * b - four * a * c));
			return b < zero ? two * c / (disc - b) : -(disc + b) / (two * a);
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
		return (*this)[D];
	}
	T const& getEnergy() const {
		return (*this)[D + 1];
	}
	std::array<T, D> getMomentum() const {
		std::array<T, D> result;
		std::copy_n(this->begin(), D, result.begin());
		return result;
	}
	T const& getMomentum(int d) const {
		return (*this)[d];
	}
	void setDensity(T const& value) {
		(*this)[D] = value;
	}
	void setEnergy(T const& value) {
		(*this)[D + 1] = value;
	}
	void setMomentum(std::array<T, D> const& value) {
		std::copy(value.begin(), value.end(), this->begin());
	}
	void setMomentum(int d, T const& value) {
		(*this)[d] = value;
	}
	static std::vector<std::string> getFieldNames() {
		static std::vector<std::string> const fieldNames = []() {
			std::vector<std::string> names;
			for(int d = 0; d < D; d++) {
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

template<typename T, int D, RiemannSolver solver>
struct CanDoArithmetic<EulerState<T, D, solver>> {
	static constexpr bool value = true;
};

template<typename T, int D>
EulerState<T, D> initSodShockTube(std::array<T, D> x) {
	using EleType = typename ElementType<T>::type;
	static constexpr EleType half = EleType(0.5);
	/*********************************************************/
	static constexpr T rhoL = EleType(1.000);
	static constexpr T pL = EleType(1.000);
	static constexpr T vL = EleType(0.000);
	static constexpr T rhoR = EleType(0.125);
	static constexpr T pR = EleType(0.100);
	static constexpr T vR = EleType(0.000);
	/*********************************************************/
	static constexpr T c0 = EulerState<T, D>::igamm1;
	static constexpr T eL = c0 * pL + half * rhoL * sqr(vL);
	static constexpr T eR = c0 * pR + half * rhoR * sqr(vR);
	EulerState<T, D> u;
	T const r = x[0];
	u.setMomentum(zeroArray<T, D>());
	if (r < 0.25 || 0.75 < r) {
		u.setDensity(rhoL);
		u.setEnergy(eL);
		u.setMomentum(0, vL * rhoL);
	} else {
		u.setDensity(rhoR);
		u.setEnergy(eR);
		u.setMomentum(0, vR * rhoR);
	}
	return u;
}

template<typename T, int D>
using EulerStateLLF = EulerState<T, D, RiemannSolver::LLF>;

template<typename T, int D>
using EulerStateHLL = EulerState<T, D, RiemannSolver::HLL>;

template<typename T, int D>
using EulerStateHLLC = EulerState<T, D, RiemannSolver::HLLC>;

