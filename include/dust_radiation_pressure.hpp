// Gray pressure in the stationary-scatterer limit. M1 stores H = F/c.
#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <span>
#include <stdexcept>
#include <vector>

#include "amr_dust_order.hpp"
#include "constants.hpp"
#include "dust_drag.hpp"
#include "radiation_state.hpp"

namespace dust {

// Dimensionless efficiencies for a single grain and frequency band.
// The gray driver assumes immediate isotropic re-emission.
struct Optics {
    double scattering;
    double asymmetry = 0;
    double absorption = 0;
};

// Both the local and resident solvers use these same source equations.
// The five dust moments are additive under volume restriction. Their size
// and the size of a reply are independent of the number of grain bins.
class RadiationPressure {
public:
    using Moments = std::array<double, 5>;
    using Light = RadiationState<double>;
    struct Relaxation {
        double damping, duration;
    };
    struct Kick {
        Vector impulse;    // Time-integrated H, before multiplication by rho_i kappa_i
        double damping;
        Vector work;       // Dot with the original H for the M1 energy debit
    };

private:
    grain_order::Materials order_;
    std::vector<double> opacity_;
    double ratio_, c_;
    bool active_ = false;

    // The quadratic moment Q = sum rho*kappa^2 can underflow even when
    // Q*dt^2 is normal. Reserve the unused sign bit for a scaled value
    // so a remote fine leaf still sends five doubles. Leave headroom for
    // a cubic volume weight on a lattice with up to 31 bits per axis.
    // Power-of-two scaling follows Anderson, doi:10.1145/3061665.
    static constexpr double small = 0x1p-900;

    static double packSquare(long double q) {
        return q < small ? double(-q * 0x1p1536L) : double(q);
    }

    static long double squareValue(double q) {
        return q < 0 ? -q * 0x1p-1536L : q;
    }

public:
    static double pressureOpacity(Grain grain, Optics optics) {
        auto const [a, density] = grain;
        auto const [scatter, g, absorb] = optics;
        double const column = a * density;
        if (!(a > 0 && density > 0 && column > 0 && std::isfinite(column) &&
                scatter >= 0 && std::isfinite(scatter) && g >= -1 && g <= 1 &&
                absorb >= 0 && std::isfinite(absorb)))
            throw std::invalid_argument("Invalid grain radius, density or optical efficiency");
        // McKinnon et al. (2021), Eq. 12, per unit grain mass.
        long double const q = (1.L - g) * scatter + absorb;
        double const opacity = double(.75L * q / column);
        if (!std::isfinite(opacity) || (q && !opacity))
            throw std::range_error("Unrepresentable grain pressure opacity");
        return opacity;
    }

    RadiationPressure(std::span<Grain const> sizes, std::span<Optics const> optics,
        double ratio = 1)
      : ratio_(ratio), c_(getCodeConstants().c) {
        if (sizes.empty() || sizes.size() != optics.size() ||
            !(ratio >= 1 && std::isfinite(ratio) && c_ > 0 && std::isfinite(c_)))
            throw std::invalid_argument("Invalid grain optics or reduced light speed");
        opacity_.reserve(sizes.size());
        for (std::size_t k = 0; k < sizes.size(); ++k) {
            double const opacity = pressureOpacity(sizes[k], optics[k]);
            active_ |= opacity > 0;
            opacity_.push_back(opacity);
        }
        order_.bind(sizes, [&](auto k) { return optics.subspan(k, 1); });
    }

    std::size_t bins() const { return opacity_.size(); }
    double ratio() const { return ratio_; }
    double opacity(std::size_t k) const { return opacity_.at(k); }
    grain_order::Fingerprint signature() const {
        auto result = order_.signature();
        result.real(ratio_);
        result.real(c_);
        return result;
    }
    bool active() const { return active_; }

    // Match the owner moment's fused dot product in canonical material
    // order without evaluating momentum or work on the first local pass.
    double extinction(std::span<State const> cells) const {
        if (cells.size() != bins())
            throw std::invalid_argument("Expected one optical model per dust bin");
        double sum = 0;
        for (std::size_t j = 0; j < cells.size(); ++j) {
            auto const k = order_[j];
            sum = std::fma(opacity_[k], cells[k].rho, sum);
        }
        return sum;
    }

    Moments moments(std::span<State const> cells) const {
        if (cells.size() != bins())
            throw std::invalid_argument("Expected one optical model per dust bin");
        Moments m{};
        for (std::size_t j = 0; j < cells.size(); ++j) {
            auto const k = order_[j];
            auto const &u = cells[k];
            validate(u);
            double const a = opacity_[k];
            if (!u.rho || !a) continue;
            double const chi = a * u.rho;
            m[0] = std::fma(a, u.rho, m[0]);
            for (int d = 0; d < 3; ++d)
                m[d + 1] = std::fma(a, u.momentum[d], m[d + 1]);
            m[4] = std::fma(a, chi, m[4]);
        }
        if (m[4] < small && m[0] > 0) [[unlikely]] {
            long double q = 0;
            for (std::size_t j = 0; j < cells.size(); ++j) {
                auto const k = order_[j];
                long double const a = opacity_[k];
                q += a * (a * cells[k].rho);
            }
            m[4] = packSquare(q);
        }
#ifndef NDEBUG
        for (double value : m)
            if (!std::isfinite(value))
                throw std::overflow_error("Unrepresentable grain opacity moment");
#endif
        return m;
    }

    static void accumulate(Moments &sum, Moments const &part, double weight = 1.) {
        for (int d = 0; d < 4; ++d)
            sum[d] = std::fma(weight, part[d], sum[d]);
        if (sum[4] < 0 || part[4] < 0) [[unlikely]]
            sum[4] = packSquare(squareValue(sum[4]) + weight * squareValue(part[4]));
        else
            sum[4] = std::fma(weight, part[4], sum[4]);
    }

    // One backward-Euler denominator for ALL scatterers in this M1 cell.
    // Form the duration directly, even when the flux decrement rounds away
    // in thin gas or dt * chi overflows in an optically thick cell.
    Relaxation relax(double chi, double dt) const {
        if (!(chi >= 0 && std::isfinite(chi) && dt >= 0 && std::isfinite(dt)))
            throw std::domain_error("Invalid grain optical depth");
        if (!chi || !dt) return {1., 0.};
        double const depth = (c_ * dt / ratio_) * chi;
        if (std::isnormal(depth)) {
            double const damping = 1. / (1. + depth);
            return {damping, dt * damping};
        }
        long double const denominator = 1.L + static_cast<long double>(dt) * c_ * chi / ratio_;
        return {double(1.L / denominator), double(dt / denominator)};
    }

    // The midpoint velocity must use the total kick to this dust cell,
    // including opposing rays from different radiation leaves.
    Vector work(Moments const &m, Vector const &impulse, double duration) const {
        Vector result;
        for (int d = 0; d < 3; ++d) {
            if (m[4] < 0) [[unlikely]] {
                long double const mid = m[d + 1] + .5L * squareValue(m[4]) * impulse[d];
                result[d] = double((static_cast<long double>(duration) / ratio_) * mid);
            } else {
                double const mid = std::fma(.5 * m[4], impulse[d], m[d + 1]);
                result[d] = (duration / ratio_) * mid;
            }
#ifndef NDEBUG
            if (!std::isfinite(result[d]))
                throw std::overflow_error("Unrepresentable dust radiation work");
#endif
        }
        return result;
    }

    Kick solve(Moments const &m, Vector const &flux, double dt) const {
        auto const [damping, duration] = relax(m[0], dt);
        Vector impulse;
        for (int d = 0; d < 3; ++d) {
            impulse[d] = duration * flux[d];
#ifndef NDEBUG
            if (!std::isfinite(impulse[d]))
                throw std::overflow_error("Unrepresentable radiation impulse");
#endif
        }
        return {impulse, damping, work(m, impulse, duration)};
    }

    Vector momentum(State const &u, std::size_t k, Vector const &impulse) const {
        if (!u.rho || !opacity_[k]) return u.momentum;
        double const chi = u.rho * opacity_[k];
        Vector p;
        for (int d = 0; d < 3; ++d)
            p[d] = std::fma(chi, impulse[d], u.momentum[d]);
        validate(State{u.rho, p});
        return p;
    }

    static void check(Light const &u) {
        for (double value : u)
            if (!std::isfinite(value)) throw std::domain_error("Nonfinite dust M1 state");
        if (!u.sanityCheck()) throw std::domain_error("Nonrealizable dust M1 state");
    }

    Light radiation(Light const &u, double damping, Vector const &debit) const {
        check(u);
        Light result = u;
        double work = 0.;
        for (int d = 0; d < 3; ++d) {
            work = std::fma(debit[d], u[d], work);
            result[d] *= damping;
        }
        result[3] -= work;
        check(result);
        return result;
    }
};

}    // namespace dust
