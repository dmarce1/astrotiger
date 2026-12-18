/******************************************************************************
 Copyright (C) 2024  Dominic C. Marcello
*******************************************************************************/

#ifndef INCLUDE_RADIATIONSTATE_HPP_
#define INCLUDE_RADIATIONSTATE_HPP_

#include "Constants.hpp"
#include "Matrix.hpp"

#include <vector>


template<typename T, int D = 3>
struct RadiationState: public std::array<T, 1 + D> {
	static constexpr int fx_i = 0;
	static constexpr int fy_i = 1;
	static constexpr int fz_i = 2;
	static constexpr int er_i = D;
	static constexpr int NF = 1 + D;
	using base_type = std::array<T, NF>;
	using value_type = T;
	using eigensys_type = std::pair<std::array<T, NF>, SquareMatrix<T, NF>>;
	static constexpr int dimCount() noexcept {
		return D;
	}
	static constexpr int fieldCount() noexcept {
		return NF;
	}
	RadiationState() {
	}
	RadiationState(base_type const &other) {
		((base_type&) (*this)).operator=(other);
	}
	RadiationState(RadiationState const &other) {
		*this = other;
	}
	RadiationState(T const &other) {
		for (auto &u : *this) {
			u = other;
		}
	}
	RadiationState(RadiationState &&other) {
		*this = std::move(other);
	}
	RadiationState& operator=(RadiationState const &other) {
		static_cast<base_type&>(*this) = static_cast<base_type const&>(other);
		return *this;
	}
	RadiationState& operator=(RadiationState &&other) {
		static_cast<base_type&>(*this) = std::move(static_cast<base_type&&>(other));
		return *this;
	}
	std::array<T, NF> eigenvalues(int dim) const {
		std::array<T, NF> lambda { };
		auto const cons = getCodeConstants();
		using std::sqrt;
		auto const &U = *this;
		T const F = sqrt(fluxSquared());
		T const f = F / U[er_i];
		if ((1 > f) && (f > 0)) {
			T const Finv = T(1) / F;
			T const mu = U[dim] * Finv;
			T const sqrt4m3f2 = sqrt(T(4.0) - T(3.0) * sqr(f));
			T const lambda1 = T(cons.c) * f * mu / sqrt4m3f2;
			T const lambda2 =
					T(cons.c) * sqrt((T(2.0) / T(3.0) * (T(4.0) - T(3.0) * sqr(f) - sqrt4m3f2)) + T(2.0) * (T(2.0) - sqr(f) - sqrt4m3f2) * sqr(mu)) / sqrt4m3f2;
			lambda.front() = lambda1 + lambda2;
			lambda.back() = lambda1 - lambda2;
			for (int i = 1; i < NF - 1; i++) {
				lambda[i] = T(cons.c) * T(3) * f * mu / (T(2) + sqrt4m3f2);
			}
		} else if (f == 1) {
			T const Finv = T(1) / F;
			T const mu = U[dim] * Finv;
			lambda.front() = T(cons.c) * mu;
			lambda.back() = T(cons.c) * mu;
			for (int i = 1; i < NF - 1; i++) {
				lambda[i] = T(cons.c) * mu;
			}
		} else if (f == 0) {
			lambda.front() = T(cons.c) * sqrt(T(1.0 / 3.0));
			lambda.back() = -T(cons.c) * sqrt(T(1.0 / 3.0));
			for (int i = 1; i < NF - 1; i++) {
				lambda[i] = T(0.0);
			}
		} else {
			printf("\n%e\n", f - 1.0);
			assert(false);
			abort();
		}
		return lambda;

	}
	eigensys_type eigenSystem(int d) const {
		eigensys_type rc;
		auto &lambda = rc.first;
		auto &R = rc.second;
		std::fill(R.begin(), R.end(), T(0));
		lambda = eigenvalues(d);
		R(d, 0) = lambda.front();
		R(D, 0) = T(1);
		R(d, D) = lambda.back();
		R(D, D) = T(1);
		if constexpr (D > 1) {
			using std::sqrt;
			T const invE = T(1) / getEnergy();
			T const s = sqrt(T(4) - T(3) * fluxSquared() * invE * invE);
			T const invH = T(3) * invE / (T(2) + s);
			T const beta = getFlux(d) * invH;
			T const normal = T(1) - sqr(beta);
			T const transverse = (T(4) - s) / T(3) - beta * getFlux(d) * invE;
			for (int i = 1; i < D; ++i) {
				int const j = i == d ? 0 : i;
				R(j, i) = T(1);
				if (getFlux(j) == T(0) || normal <= T(0) || transverse <= T(0)) {
					continue;
				}
				// Differentiate P_jd = F_j beta_d + p delta_jd. The transverse modes have dp = 0.
				T const betaJ = getFlux(j) * invH;
				R(j, 0) = betaJ * (T(1) - beta * lambda.front()) / normal;
				R(j, D) = betaJ * (T(1) - beta * lambda.back()) / normal;
				R(D, i) = getFlux(j) * invE / transverse;
				R(d, i) = beta * R(D, i);
			}
		}
		return rc;
	}
	RadiationState flux(int d1) const noexcept {
		auto const &U = *this;
		RadiationState flux;
		T const F2 = fluxSquared();
		T const F = sqrt(F2);
		if (F) {
			T const F2inv = T(1) / F2;
			T const f = F / U[er_i];
			T const Xi = (T(5.0) - T(2.0) * sqrt(T(4.0) - T(3.0) * sqr(f))) / T(3.0);
			T const cd = (T(1.0) - Xi) / T(2.0);
			T const cs = (T(3.0) * Xi - T(1.0)) / T(2.0);
			flux[er_i] = U[fx_i + d1];
			for (int d2 = 0; d2 < D; d2++) {
				flux[fx_i + d2] = cs * U[fx_i + d1] * U[fx_i + d2] * F2inv * U[er_i];
			}
			flux[fx_i + d1] += cd * U[er_i];
		} else {
			flux.fill(T(0));
			flux[fx_i + d1] = T(1.0 / 3.0) * U[er_i];
		}
		return flux;
	}
	bool sanityCheck() const {
		return getEnergy() > T(0) && fluxSquared() <= sqr(getEnergy());
	}
	friend T findPositivityPreservingTheta(RadiationState const &uBar, RadiationState const &uNode) {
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
		for (int d = 0; d < D; ++d) {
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
	friend RadiationState solveRiemannProblem(const RadiationState &uL, const RadiationState &uR, int dim) noexcept {
		RadiationState fR, fL;
		fL = uL.flux(dim);
		fR = uR.flux(dim);
		auto lambdaL = uL.eigenvalues(dim);
		auto lambdaR = uR.eigenvalues(dim);
		T sR = T(0);
		T sL = T(0);
		for (int l = 0; l < NF; l++) {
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
		return (*this)[D];
	}
	constexpr T const& getFlux(int d) const {
		return (*this)[d];
	}
	constexpr void setEnergy(T const &value) {
		(*this)[D] = value;
	}
	constexpr void setFlux(int d, T const &value) {
		(*this)[d] = value;
	}
	static std::vector<std::string> getFieldNames() {
		static std::vector<std::string> const fieldNames = []() {
			std::vector<std::string> names;
			for (int d = 0; d < D; d++) {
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
		for (int d = 0; d < D; ++d) {
			sum += sqr((*this)[d]);
		}
		return sum;
	}
};

template<typename T, int D>
struct CanDoArithmetic<RadiationState<T, D>> {
	static constexpr bool value = true;
};

#endif /* INCLUDE_RADIATIONSTATE_HPP_ */
