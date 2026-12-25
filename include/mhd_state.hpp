// Conservative Newtonian ideal MHD with Dedner GLM cleaning, mu_0 = 1.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <experimental/simd>
#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include "container_arithmetic.hpp"
#include "eigenvalues.hpp"
#include "hydro_scaling.hpp"
#include "options.hpp"

template <typename T, int dimensions>
struct MHDState : std::array<T, 9> {
    static_assert(dimensions >= 1 && dimensions <= 3);
    static constexpr bool kMHD = true;
    static constexpr int kPsi = 8;
    using Scalar = typename ElementType<T>::type;
    static constexpr Scalar kDamping = Scalar(0.18);
    using Vector = std::array<T, 3>;

    static constexpr int fieldCount() {
        return 9;
    }
    static Scalar adiabaticIndex() {
        return Scalar(getOptions().hydro.gamma);
    }
    static std::vector<std::string> getFieldNames() {
        return {"mx", "my", "mz", "rho", "E", "Bx", "By", "Bz", "psi"};
    }
    T const &getMomentum(int d) const {
        return (*this)[d];
    }
    T const &getDensity() const {
        return (*this)[3];
    }
    T const &getEnergy() const {
        return (*this)[4];
    }
    T const &getMagnetic(int d) const {
        return (*this)[5 + d];
    }
    T const &getPsi() const {
        return (*this)[kPsi];
    }

    struct ComponentBasis {
        MHDState con2char(MHDState const &u) const {
            return u;
        }
        MHDState char2con(MHDState const &u) const {
            return u;
        }
    };

    struct Primitive {
        T rho;
        Vector velocity;
        T pressure;
        Vector magnetic;
        T psi;
    };

    static MHDState fromPrimitive(
        T rho, Vector const &v, T pressure, Vector const &b, T psi = T(0)) {
        if (!(adiabaticIndex() > 1 && std::experimental::all_of(rho > 0 && pressure > 0))) {
            throw std::domain_error("MHD requires gamma > 1, rho > 0 and p > 0");
        }
        MHDState u;
        u[3] = rho;
        u[4] = pressure / (adiabaticIndex() - 1);
        for (int d = 0; d < 3; ++d) {
            u[d] = rho * v[d];
            u[5 + d] = b[d];
            u[4] += Scalar(0.5) * (u[d] * v[d] + b[d] * b[d]);
        }
        u[kPsi] = psi;
        return u;
    }

    T magneticSquared() const {
        return (*this)[5] * (*this)[5] + (*this)[6] * (*this)[6] + (*this)[7] * (*this)[7];
    }
    T momentumSquared() const {
        return (*this)[0] * (*this)[0] + (*this)[1] * (*this)[1] + (*this)[2] * (*this)[2];
    }

    // Twice rho times internal energy. Avoid division even at a nonphysical
    // Bernstein control with zero or negative density.
    T margin() const {
        return getDensity() * (2 * getEnergy() - magneticSquared()) - momentumSquared();
    }
    auto realizable() const {
        return getDensity() > 0 &&
            hydro_detail::withSafeScale(*this, [](auto const& u, T) { return u.margin() > 0; });
    }
    bool sanityCheck() const {
        return std::experimental::all_of(realizable());
    }
    auto interior(MHDState const &mean) const {
        Scalar const eps = std::sqrt(std::numeric_limits<Scalar>::epsilon());
        return getDensity() > eps * mean.getDensity() &&
            hydro_detail::withSafeScale(*this, [eps](auto const& u, T) {
                return u.margin() > (2 * eps) * u.getDensity() * u.getEnergy();
            });
    }

    // The admissible set is convex. Bisect only troubled controls, preserving
    // the mean and using the same factor on all nine fields in each SIMD lane.
    friend T findPositivityPreservingTheta(MHDState const &mean, MHDState const &control) {
        using std::experimental::where;
        auto const good = control.interior(mean);
        T lo(0), hi(1);
        for (int iteration = 0; iteration < 24; ++iteration) {
            T const theta = Scalar(0.5) * (lo + hi);
            MHDState trial;
            for (int f = 0; f < kPsi; ++f) {
                trial[f] = mean[f] + theta * (control[f] - mean[f]);
            }
            auto const valid = trial.interior(mean);
            where(valid, lo) = theta;
            where(!valid, hi) = theta;
        }
        where(good, lo) = 1;
        return lo;
    }

    T getPressure() const {
        return hydro_detail::withSafeScale(*this, [](auto const& u, T factor) {
            return ((adiabaticIndex() - 1) * Scalar(0.5)) * u.margin() / u.getDensity() / factor;
        });
    }
    Primitive primitive() const {
        if (!sanityCheck()) {
            throw std::domain_error("Inadmissible MHD conserved state");
        }
        Primitive gas;
        gas.rho = getDensity();
        gas.pressure = getPressure();
        gas.psi = getPsi();
        for (int d = 0; d < 3; ++d) {
            gas.velocity[d] = getMomentum(d) / gas.rho;
            gas.magnetic[d] = getMagnetic(d);
        }
        return gas;
    }

    // Fast magnetosonic bounds only. The discriminant is evaluated as a sum
    // of nonnegative terms, including in the parallel-field degeneracy.
    Eigenvalues<T, 2> eigenvalues(int dim, T const &pressure) const {
        using std::sqrt;
        T const a = adiabaticIndex() * pressure;
        T const bt1 = getMagnetic((dim + 1) % 3);
        T const bt2 = getMagnetic((dim + 2) % 3);
        T const bt2sum = bt1 * bt1 + bt2 * bt2;
        T const b2 = bt2sum + getMagnetic(dim) * getMagnetic(dim);
        auto const fastPressure = [](T a, T b2, T bt2sum) {
            using std::sqrt;
            T const disc = (a - b2) * (a - b2) + 4 * a * bt2sum;
            return Scalar(0.5) * (a + b2 + sqrt(disc));
        };
        // The fast pressure is homogeneous of degree one. Scale before
        // squaring only when the discriminant could overflow or underflow.
        using std::max;
        using std::experimental::all_of;
        using std::experimental::where;
        T scale = max(a, b2);
        T pressureFast;
        if (all_of(scale >= std::sqrt(std::numeric_limits<Scalar>::min()) &&
                scale <= std::sqrt(std::numeric_limits<Scalar>::max()) / 4)) {
            pressureFast = fastPressure(a, b2, bt2sum);
        } else {
            where(scale == 0, scale) = 1;
            pressureFast = scale * fastPressure(a / scale, b2 / scale, bt2sum / scale);
        }
        T const invRho = 1 / getDensity();
        T const fast = sqrt(pressureFast * invRho);
        T const v = getMomentum(dim) * invRho;
        return {v - fast, v, v + fast};
    }
    Eigenvalues<T, 2> eigenvalues(int dim) const {
        return eigenvalues(dim, getPressure());
    }

    MHDState flux(int dim, Scalar ch, T const &pressure) const {
        MHDState f;
        T const invRho = 1 / getDensity();
        T const vn = getMomentum(dim) * invRho;
        T const bn = getMagnetic(dim);
        T const total = pressure + Scalar(0.5) * magneticSquared();
        T mb(0);
        for (int d = 0; d < 3; ++d) {
            f[d] = getMomentum(d) * vn - getMagnetic(d) * bn;
            f[5 + d] = getMagnetic(d) * vn - getMomentum(d) * (bn * invRho);
            mb += getMomentum(d) * getMagnetic(d);
        }
        f[dim] += total;
        f[3] = getMomentum(dim);
        f[4] = (getEnergy() + total) * vn - mb * (bn * invRho);
        f[5 + dim] = getPsi();
        f[kPsi] = (ch * ch) * bn;
        return f;
    }
    MHDState flux(int dim, Scalar ch) const {
        return flux(dim, ch, getPressure());
    }

    friend MHDState solveRiemannProblem(MHDState left, MHDState right, int dim, Scalar ch) {
        using std::max;
        using std::min;
        // Mignone & Tzeferacos (2010), eqs. 23-25. Solve the two GLM
        // waves exactly, then supply a single normal field to the HLL fan.
        T const bl = left.getMagnetic(dim), br = right.getMagnetic(dim);
        T const bn = Scalar(0.5) * (bl + br - (right.getPsi() - left.getPsi()) / ch);
        T const psi = Scalar(0.5) * (left.getPsi() + right.getPsi() - ch * (br - bl));
        T const pl = left.getPressure(), pr = right.getPressure();
        // Change only the normal magnetic energy, holding gas pressures fixed.
        left[4] += Scalar(0.5) * (bn - bl) * (bn + bl);
        right[4] += Scalar(0.5) * (bn - br) * (bn + br);
        left[5 + dim] = right[5 + dim] = bn;
        auto const sl = left.eigenvalues(dim, pl);
        auto const sr = right.eigenvalues(dim, pr);
        T const lo = min(T(0), min(sl.lower(), sr.lower()));
        T const hi = max(T(0), max(sl.upper(), sr.upper()));
        auto const fl = left.flux(dim, ch, pl);
        auto const fr = right.flux(dim, ch, pr);
        T const inverse = 1 / (hi - lo);
        MHDState f;
        for (int i = 0; i < kPsi; ++i) {
            f[i] = (hi * fl[i] - lo * fr[i] + (lo * hi) * (right[i] - left[i])) * inverse;
        }
        f[5 + dim] = psi;
        f[kPsi] = (ch * ch) * bn;
        return f;
    }
};

template <typename T, int dimensions>
struct CanDoArithmetic<MHDState<T, dimensions>> : std::true_type {};
