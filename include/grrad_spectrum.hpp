// Eulerian frequency transport and implicit local collisions in the Eulerian triad.
#pragma once

#include <array>
#include <cstddef>
#include <span>
#include <stdexcept>

#include "grrad.hpp"
#include "grrad_pair.hpp"
#include "grrad_transport.hpp"
#include "multigroup.hpp"
#include "valencia.hpp"

namespace grrad {

// Each flat span stores band-integrated angular projections, group-major.
// For each moment m, supply integrals of m I_nu times max(dln(nu)/dt,0)
// and min(dln(nu)/dt,0), respectively. Split BEFORE angular projection.
// Add only the frequency divergence to the existing coordinate-time RHS.
// Retain the gray gravitational source. The spans must not overlap.
void redshift(std::span<radiation::FrequencyGroup const> groups, std::span<double const> positive,
    std::span<double const> negative, std::span<double> rate);

// Sufficient spectral CFL bound for the upwind operator. Multiply by the
// maximum absolute dln(nu)/dt over directions to obtain an inverse step.
double spectralFactor(std::span<radiation::FrequencyGroup const> groups);

namespace detail {

// spectralFactor already checked the band edges for this stage.
void redshiftValidated(std::span<radiation::FrequencyGroup const> groups,
    std::span<double const> positive, std::span<double const> negative, std::span<double> rate);

inline radiation::MultigroupStage spectralStage(bool full, double mu, double gamma) {
    if (!full) {
        throw std::invalid_argument("GR spectral collisions require Compton::full");
    }
    return {mu, gamma, 1};
}

inline std::array<double, 4> spectralGas(Frame const &frame, valencia::Conserved const &gas) {
    Vec const local = frame.fromCov({gas[0], gas[1], gas[2]});
    double const scale = 1 / frame.volume;
    return {local[0] * scale, local[1] * scale, local[2] * scale, gas[valencia::tau] * scale};
}

// Local Eulerian moments, undensitized and band-integrated. The gas stores
// sqrt(gamma) (S_i, D, E-D), including pair energy in E. Bins count pairs
// per net electron. Code units G=c=1, no reduced speed of light. The normal
// observer's elapsed time is alpha dt. Bulk motion is handled by the kernel.
template <int rank>
int exchangeSpectrum(Frame const &frame, radiation::MultigroupExchange<rank> &solver,
    std::span<typename radiation::MultigroupExchange<rank>::Moments> moments,
    valencia::Conserved &gas, radiation::MultigroupStage const &stage, double dt,
    std::span<double> bins = {}) {
    auto local = spectralGas(frame, gas);
    auto const before = local;
    radiation::MultigroupStep const step(gas[valencia::mass] / frame.volume,
        dt * frame.adm.lapse, stage);
    int const iterations = solver.solve(moments, local, step, false, bins);
    // Transform just the increment, preserving S_i exactly on a null step.
    Vec const delta = frame.lower(
        {local[0] - before[0], local[1] - before[1], local[2] - before[2]});
    for (int i = 0; i < 3; ++i) {
        gas[i] += frame.volume * delta[i];
    }
    gas[valencia::tau] += frame.volume * (local[3] - before[3]);
    return iterations;
}

// Replace the radiation and abundance predictors by coordinate-time rates
// at an IMEX stage and return the corresponding densitized Valencia rate.
// A zero diagonal gives the instantaneous source.
template <int rank>
valencia::Conserved spectrumRate(Frame const &frame, radiation::MultigroupExchange<rank> &solver,
    std::span<typename radiation::MultigroupExchange<rank>::Moments> moments,
    valencia::Conserved const &gas, radiation::MultigroupStage const &stage, double diagonalDt,
    std::span<double> bins = {}) {
    auto const local = spectralGas(frame, gas);
    double const alpha = frame.adm.lapse;
    radiation::MultigroupStep const step(gas[valencia::mass] / frame.volume, diagonalDt * alpha, stage);
    solver.stageRate(moments, local, step, false, bins);
    Force gain{};
    for (auto &band : moments) {
        for (double &rate : band) {
            rate *= alpha;
        }
        gain.energy -= band[0];
        for (int i = 0; i < 3; ++i) {
            gain.momentum[i] -= band[i + 1];
        }
    }
    for (double &rate : bins) {
        rate *= alpha;
    }
    auto const packed = frame.pack(gain.energy, gain.momentum);
    return {packed[1], packed[2], packed[3], 0, packed[0]};
}

template <int rank>
void checkPairSpectrum(Transport const &transport, radiation::MultigroupExchange<rank> const &solver,
    std::size_t bands) {
    if (!solver.full() || transport.pn() || transport.degree() != rank ||
        bands != solver.groups().size() || !solver.pairGammas().empty() ||
        solver.pairModel().bins() != 1) {
        throw std::invalid_argument("Expected matching GR moments, scratch and thermal free pairs");
    }
}

// Convert Q to the comoving abundance only for the duration of the solve.
// D is unchanged and the conservative gas update already includes pair rest energy.
template <bool pairs, int rank>
void collideSpectrum(Transport const &transport, double dt, std::span<Cell> next,
    std::span<double> updated, radiation::MultigroupExchange<rank> &solver,
    std::span<typename radiation::MultigroupExchange<rank>::Moments> scratch,
    double mu, double gamma, std::span<double> current = {}) {
    auto const groups = solver.groups();
    if (dt == 0) {
        return;
    }
    auto const stage = spectralStage(solver.full(), mu, gamma);
    std::size_t const fields = transport.fields();
    for (Cell &cell : next) {
        Frame const frame(cell.geometry);
        for (std::size_t b = 0; b < groups.size(); ++b) {
            transport.unpack(frame, updated.subspan(b * fields, fields), scratch[b]);
        }
        if constexpr (pairs) {
            double const d = cell.gas[valencia::mass];
            double z = current.front() / d;
            // The full solve commits only on convergence. On iteration failure
            // halve the remaining source intervals locally, keeping the accepted
            // state. Input and realizability errors propagate without retry.
            double step = dt;
            int cuts = 0;
            for (int left = 1; left != 0;) {
                try {
                    exchangeSpectrum(frame, solver, scratch, cell.gas, stage, step, {&z, 1});
                    --left;
                } catch (std::runtime_error const &) {
                    step *= .5;
                    if (++cuts > 4 || !(step * frame.adm.lapse > 0)) throw;
                    left *= 2;
                }
            }
            current.front() = d * z;
            current = current.subspan(1);
        } else {
            exchangeSpectrum(frame, solver, scratch, cell.gas, stage, dt);
        }
        for (std::size_t b = 0; b < groups.size(); ++b) {
            transport.pack(frame, scratch[b], updated.subspan(b * fields, fields));
        }
        updated = updated.subspan(fields * groups.size());
    }
}

} // namespace detail

// Scalar callers validate their own solver and thermodynamics at entry.
template <int rank>
int exchangeSpectrum(Frame const &frame, radiation::MultigroupExchange<rank> &solver,
    std::span<typename radiation::MultigroupExchange<rank>::Moments> moments,
    valencia::Conserved &gas, double mu, double gamma, double dt, std::span<double> bins = {}) {
    return detail::exchangeSpectrum(frame, solver, moments, gas,
        detail::spectralStage(solver.full(), mu, gamma), dt, bins);
}

template <int rank>
valencia::Conserved spectrumRate(Frame const &frame, radiation::MultigroupExchange<rank> &solver,
    std::span<typename radiation::MultigroupExchange<rank>::Moments> moments,
    valencia::Conserved const &gas, double mu, double gamma, double diagonalDt,
    std::span<double> bins = {}) {
    return detail::spectrumRate(frame, solver, moments, gas,
        detail::spectralStage(solver.full(), mu, gamma), diagonalDt, bins);
}

// One operator-split multi-band step for a gamma-law Valencia fluid. The
// source and the transport use exactly the same frequency grid. Supply one
// band block of scratch per worker, reused for every cell. For pair chemistry
// use the PairCurrent overload below.
template <int rank>
void advanceSpectral(Transport &transport, Shape shape, Vec const &dx, double dt,
    std::span<Cell const> current, std::span<double const> radiation, std::span<Cell> next,
    std::span<double> updated, radiation::MultigroupExchange<rank> &solver,
    std::span<typename radiation::MultigroupExchange<rank>::Moments> scratch,
    double mu, double gamma, bool fixedMetric = true, fo_ccz4::Parameters const &gravity = {}) {
    auto const groups = solver.groups();
    if (!solver.full() || transport.pn() || transport.degree() != rank ||
        scratch.size() != groups.size() || !solver.pairGammas().empty()) {
        throw std::invalid_argument("Expected matching GR moments, full thermal solver and scratch");
    }
    advanceCoupled(transport, shape, dx, dt, current, radiation, next, updated,
        Opacity{0, 0, 1, gamma}, fixedMetric, gravity, groups);
    detail::collideSpectrum<false>(transport, dt, next, updated, solver, scratch, mu, gamma);
}

// Explicit periodic FV and optional FO-CCZ4 followed by implicit local
// production, annihilation and Compton exchange. Swap all three buffers together.
template <int rank>
void advanceSpectral(Transport &transport, Shape shape, Vec const &dx, double dt,
    std::span<Cell const> current, std::span<double const> radiation, std::span<Cell> next,
    std::span<double> updated, radiation::MultigroupExchange<rank> &solver,
    std::span<typename radiation::MultigroupExchange<rank>::Moments> scratch,
    PairCurrent const &pairs, bool fixedMetric = true, fo_ccz4::Parameters const &gravity = {}) {
    detail::checkPairSpectrum(transport, solver, scratch.size());
    advanceCoupled(transport, shape, dx, dt, current, radiation, next, updated, pairs,
        fixedMetric, gravity, solver.groups());
    detail::collideSpectrum<true>(transport, dt, next, updated, solver, scratch,
        pairs.eos.mu, pairs.eos.gamma, pairs.next);
}

} // namespace grrad
