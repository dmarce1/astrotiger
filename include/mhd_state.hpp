// Conservative Newtonian ideal MHD with CT or Dedner GLM cleaning, mu_0 = 1.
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

#include "constrained_transport.hpp"
#include "container_arithmetic.hpp"
#include "eigenvalues.hpp"
#include "hydro_scaling.hpp"
#include "options.hpp"
#include "riemann_solver.hpp"

template <typename T, int dimensions>
struct MHDState : std::array<T, 9> {
    static_assert(dimensions >= 1 && dimensions <= 3);
    static constexpr bool kMHD = true;
    template <int W, int N, Degree degree, int stages>
    using Transport = mhd::ConstrainedTransport<T, dimensions, W, N, degree, stages>;
    static bool useCT() {
        return getOptions().hydro.mhdCleaning == MhdCleaning::ct;
    }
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
        Scalar const low = std::sqrt(std::numeric_limits<Scalar>::min());
        Scalar const high = std::sqrt(std::numeric_limits<Scalar>::max()) / 4;
        T fast, v;
        if (all_of(scale >= low && scale <= high && getDensity() >= low && getDensity() <= high)) {
            T const invRho = 1 / getDensity();
            fast = sqrt(fastPressure(a, b2, bt2sum) * invRho);
            v = getMomentum(dim) * invRho;
        } else {
            // The speed may fit even when its square or 1/rho does not.
            where(scale == 0, scale) = 1;
            fast = sqrt(fastPressure(a / scale, b2 / scale, bt2sum / scale)) *
                (sqrt(scale) / sqrt(getDensity()));
            v = getMomentum(dim) / getDensity();
        }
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
        T const bnOverRho = bn * invRho;
        T const total = pressure + Scalar(0.5) * magneticSquared();
        T mb(0);
        for (int d = 0; d < 3; ++d) {
            f[d] = getMomentum(d) * vn - getMagnetic(d) * bn;
            f[5 + d] = getMagnetic(d) * vn - getMomentum(d) * bnOverRho;
            mb += getMomentum(d) * getMagnetic(d);
        }
        f[dim] += total;
        f[3] = getMomentum(dim);
        f[4] = (getEnergy() + total) * vn - mb * bnOverRho;
        f[5 + dim] = getPsi();
        f[kPsi] = cleaningFlux(ch, bn);
        return f;
    }
    MHDState flux(int dim, Scalar ch) const {
        return flux(dim, ch, getPressure());
    }

    // The uniform CT timestep uses both side bounds, including outside the fan.
    static MHDState ctFlux(MHDState const &left, MHDState const &right, int dim, T &speed) {
        T const pl = left.getPressure(), pr = right.getPressure();
        auto const sl = left.eigenvalues(dim, pl), sr = right.eigenvalues(dim, pr);
        speed = std::max({speed, -sl.lower(), sl.upper(), -sr.lower(), sr.upper()});
        return fanFlux(left, right, dim, 0, getOptions().hydro.mhdSolver,
            left.getMagnetic(dim), T(0), pl, pr, sl, sr);
    }

    friend MHDState solveRiemannProblem(MHDState left, MHDState right, int dim, Scalar ch,
        RiemannSolver solver = getOptions().hydro.mhdSolver) {
        // CT already supplies one normal trace and has no cleaning waves.
        T bn = left.getMagnetic(dim), psi(0);
        T const pl = left.getPressure(), pr = right.getPressure();
        if (ch != 0) {
            // Mignone & Tzeferacos (2010), eqs. 23-25. Solve the two GLM
            // waves exactly and preserve gas pressures in the corrected states.
            T const bl = bn, br = right.getMagnetic(dim);
            bn = Scalar(0.5) * (bl + br - (right.getPsi() - left.getPsi()) / ch);
            psi = Scalar(0.5) * (left.getPsi() + right.getPsi() - ch * (br - bl));
            left[4] += Scalar(0.5) * (bn - bl) * (bn + bl);
            right[4] += Scalar(0.5) * (bn - br) * (bn + br);
            left[5 + dim] = right[5 + dim] = bn;
        }
        auto const sl = left.eigenvalues(dim, pl);
        auto const sr = right.eigenvalues(dim, pr);
        return fanFlux(left, right, dim, ch, solver, bn, psi, pl, pr, sl, sr);
    }

private:
    static MHDState fanFlux(MHDState const &left, MHDState const &right, int dim, Scalar ch,
        RiemannSolver solver, T bn, T psi, T pl, T pr, Eigenvalues<T, 2> const &sl,
        Eigenvalues<T, 2> const &sr) {
        using std::max;
        using std::min;
        using std::experimental::all_of;
        using std::experimental::any_of;
        using std::experimental::where;
        T const lower = min(sl.lower(), sr.lower());
        T const upper = max(sl.upper(), sr.upper());

        // The clipped HLL bounds also give the upwind physical flux outside
        // the fast waves. Compute HLL only if at least one lane needs it.
        auto const hll = [&] {
            T const lo = min(T(0), lower);
            T const hi = max(T(0), upper);
            auto const fl = left.flux(dim, ch, pl);
            auto const fr = right.flux(dim, ch, pr);
            MHDState f;
            // Normalize the wave weights before multiplying large speeds
            // by fluxes or by each other. Retain the ordinary rounding path.
            T const speed = max(hi, -lo);
            constexpr int limit = std::numeric_limits<Scalar>::max_exponent / 3 - 2;
            if (any_of(speed < std::ldexp(Scalar(1), -limit) ||
                    max(speed, max(left.getEnergy(), right.getEnergy())) >
                        std::ldexp(Scalar(1), limit))) {
                T const a = hi / speed, b = -lo / speed;
                T const inverse = 1 / (a + b);
                T const l = a * inverse, r = b * inverse, jump = lo * l;
                for (int i = 0; i < kPsi; ++i)
                    f[i] = l * fl[i] + r * fr[i] + jump * (right[i] - left[i]);
            } else {
                T const inverse = 1 / (hi - lo), jump = lo * hi;
                for (int i = 0; i < kPsi; ++i)
                    f[i] = (hi * fl[i] - lo * fr[i] + jump * (right[i] - left[i])) * inverse;
            }
            f[5 + dim] = psi;
            f[kPsi] = cleaningFlux(ch, bn);
            return f;
        };
        auto valid = lower < 0 && upper > 0;
        if (solver == RiemannSolver::hll || !any_of(valid)) {
            return hll();
        }

        MHDState f;
        f[5 + dim] = psi;
        f[kPsi] = cleaningFlux(ch, bn);
        hlldFlux(f, valid, left, right, dim, lower, upper, pl, pr);
        if (!all_of(valid)) {
            auto const fallback = hll();
            for (int i = 0; i < kPsi; ++i) {
                where(!valid, f[i]) = fallback[i];
            }
        }
        return f;
    }

    static T cleaningFlux(Scalar ch, T const &bn) {
        // ch can fit when ch^2 cannot, even for a zero normal field.
        return std::abs(ch) > std::sqrt(std::numeric_limits<Scalar>::max()) ?
            ch * (ch * bn) : (ch * ch) * bn;
    }

    // Miyoshi & Kusano (2005), eqs. 38-48 and 59-63. Only the two tangential
    // components differ across the rotational waves at fixed density and SM.
    static void hlldFlux(MHDState &f, auto &valid, MHDState const &left, MHDState const &right,
        int dim, T const &sl, T const &sr, T const &pl, T const &pr) {
        using std::abs;
        using std::sqrt;
        using std::experimental::any_of;
        using std::experimental::where;
        T const bn = left.getMagnetic(dim), bn2 = bn * bn;
        T const ul = left.getMomentum(dim) / left.getDensity();
        T const ur = right.getMomentum(dim) / right.getDensity();
        T const ptl = pl + Scalar(0.5) * left.magneticSquared();
        T const ptr = pr + Scalar(0.5) * right.magneticSquared();
        T const al = left.getDensity() * (sl - ul), ar = right.getDensity() * (sr - ur);
        valid = valid && al < 0 && ar > 0;
        T jump = ar - al;
        where(!valid, jump) = 1;
        T sm = (ar * ur - al * ul + (ptl - ptr)) / jump;
        where(!valid, sm) = 0;
        T const pt = ptl + al * (sm - ul);
        valid = valid && sl < sm && sm < sr && pt > 0;

        struct Star {
            T rho, energy;
            std::array<T, 2> v, b;
        };
        auto const star = [&](MHDState const &state, T const &speed, T const &u, T const &a,
                              T const &total) {
            Star q;
            T gap = speed - sm;
            where(!valid, gap) = 1;
            T const invGap = 1 / gap;
            q.rho = a * invGap;
            valid = valid && q.rho > 0;
            where(!valid, q.rho) = 1;

            // D >= 0 orders each Alfven wave inside its fast wave. At a
            // parallel-field degeneracy retain the incident tangential state.
            T const product = a * gap;
            T const tol = (64 * std::numeric_limits<Scalar>::epsilon()) * (abs(product) + bn2);
            T denom = product - bn2;
            auto const regular = valid && denom > tol;
            valid = valid && denom >= -tol;
            where(!regular, denom) = 1;
            T factor = (sm - u) / denom;
            where(!regular, factor) = 0;

            T const fieldRatio = 1 + a * factor;
            T dotChange = (u - sm) * bn;
            T v2 = sm * sm, b2 = bn2;
            T const invRho = 1 / state.getDensity();
            for (int j = 0; j < 2; ++j) {
                int const d = (dim + j + 1) % 3;
                T const v = state.getMomentum(d) * invRho, b = state.getMagnetic(d);
                valid = valid && (regular || b * b <= tol);
                q.v[j] = v - bn * b * factor;
                q.b[j] = b * fieldRatio;
                dotChange += v * b - q.v[j] * q.b[j];
                v2 += q.v[j] * q.v[j];
                b2 += q.b[j] * q.b[j];
            }
            Scalar const high = std::sqrt(std::numeric_limits<Scalar>::max()) / 4;
            Scalar const low = std::sqrt(std::numeric_limits<Scalar>::min());
            if (any_of(abs(speed - u) > high || state.getEnergy() > high ||
                    abs(speed - u) < low || state.getEnergy() < low)) {
                // Form the ratios first when speed times energy can leave the normal range.
                q.energy = ((speed - u) * invGap) * state.getEnergy() - total * (u * invGap) +
                    pt * (sm * invGap) + bn * (dotChange * invGap);
            } else {
                q.energy =
                    ((speed - u) * state.getEnergy() - total * u + pt * sm + bn * dotChange) * invGap;
            }
            valid = valid && 2 * q.energy > q.rho * v2 + b2;
            return q;
        };
        auto const l = star(left, sl, ul, al, ptl);
        auto const r = star(right, sr, ur, ar, ptr);
        auto const upwind = [&](T a, T const &b) {
            where(sm < 0, a) = b;
            return a;
        };
        T const wl = sqrt(l.rho), wr = sqrt(r.rho);
        T const weight = upwind(wl, wr);
        // At Bn = 0 both Alfven waves collapse onto the contact. The single
        // star flux still resolves a tangential discontinuity in this limit.
        auto const inner = valid && abs(sm) * weight < abs(bn);
        T energy = upwind(l.energy, r.energy);
        T const mass = sm * upwind(l.rho, r.rho);
        T dot = sm * bn;
        T sign(1);
        where(bn < 0, sign) = -1;
        T const inverse = 1 / (wl + wr);
        for (int j = 0; j < 2; ++j) {
            int const d = (dim + j + 1) % 3;
            T v = upwind(l.v[j], r.v[j]), b = upwind(l.b[j], r.b[j]);
            if (any_of(inner)) {
                T const before = v * b;
                where(inner, v) = (wl * l.v[j] + wr * r.v[j] + sign * (r.b[j] - l.b[j])) * inverse;
                where(inner, b) =
                    (wr * l.b[j] + wl * r.b[j] + sign * wl * wr * (r.v[j] - l.v[j])) * inverse;
                where(inner, energy) += sign * upwind(-wl, wr) * (before - v * b);
            }
            dot += v * b;
            f[d] = mass * v - bn * b;
            f[5 + d] = sm * b - bn * v;
        }
        // Use the common auxiliary total pressure, not an EOS evaluation
        // of the intermediate energy, to satisfy the jump conditions.
        f[dim] = mass * sm + pt - bn2;
        f[3] = mass;
        f[4] = (energy + pt) * sm - bn * dot;
    }
};

template <typename T, int dimensions>
struct CanDoArithmetic<MHDState<T, dimensions>> : std::true_type {};
