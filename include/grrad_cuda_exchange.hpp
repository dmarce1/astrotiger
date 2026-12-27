// Batched local exchange. All spans reside on the host. Launches use
// the calling thread's current device. A failed batch leaves inputs intact.
#pragma once

#include <algorithm>
#include <cstddef>
#include <span>
#include <stdexcept>
#include <vector>

#include "grrad_transport.hpp"

namespace grrad::gpu {

struct MagneticCell {
    fo_ccz4::State geometry = fo_ccz4::minkowski();
    grmhd::Conserved gas{};
};

// Four densitized M1 fields per cell in Transport::pack order. Both overloads
// return the largest Newton iteration count in the batch.
int exchange(std::span<Cell> cells, std::span<double> packed, Opacity const &opacity, double dt);
int exchange(std::span<MagneticCell> cells, std::span<double> packed, Opacity const &opacity, double dt);

namespace collisions {

using Reaction = int (*)(void *, double *, double *, double *, std::size_t, double, double);

int spectrum(std::span<Cell const> cells, std::span<double> packed, std::span<double> bins,
    std::span<Cell> output, std::span<valencia::Conserved> gasRate,
    std::span<radiation::FrequencyGroup const> frequencies, radiation::PairModel const &model,
    double mu, double gamma, int fields, bool rate, double dt, Reaction reaction, void *context);

// Only specialized lepton transport, cooling and bound/three-photon models
// use the host solver. Do not allocate its staging buffer on the device path.
template <int rank>
struct ExtendedReactions {
    using Solver = radiation::MultigroupExchange<rank>;
    using Band = typename Solver::Moments;
    Solver &solver;
    double mu, gamma;
    bool rate;
    std::vector<Band> local;

    ExtendedReactions(Solver &s, double mass, double adiabatic, bool rates)
      : solver(s), mu(mass), gamma(adiabatic), rate(rates) {
        if (!s.full()) {
            throw std::invalid_argument("GR spectral collisions require Compton::full");
        }
    }

    static int apply(void *ctx, double *moments, double *material, double *pairs,
        std::size_t count, double density, double h) {
        auto &m = *static_cast<ExtendedReactions *>(ctx);
        m.local.resize(m.solver.groups().size());
        typename Solver::Gas gas{material[0], material[1], material[2], material[3]};
        std::span<double> bins(pairs, count);
        auto *p = moments;
        for (auto &band : m.local) {
            std::copy_n(p, band.size(), band.begin());
            p += band.size();
        }
        int iterations = 0;
        if (m.rate) {
            m.solver.stageRate(m.local, gas, density, m.mu, m.gamma, h, 1, false, bins);
        } else {
            iterations = m.solver.solve(m.local, gas, density, m.mu, m.gamma, h, 1, false, bins);
            std::copy(gas.begin(), gas.end(), material);
        }
        for (auto const &band : m.local) {
            moments = std::copy(band.begin(), band.end(), moments);
        }
        return iterations;
    }
};

} // namespace collisions

// Cell, then band, then densitized angular component. Optional pair bins
// have one abundance block per cell. The gas includes pair energy in tau.
template <int rank>
int exchangeSpectrum(std::span<Cell> cells, std::span<double> packed,
    radiation::MultigroupExchange<rank> &solver, double mu, double gamma, double dt,
    std::span<double> bins = {}) {
    collisions::ExtendedReactions<rank> kernel(solver, mu, gamma, false);
    return collisions::spectrum(cells, packed, bins, cells, {}, solver.groups(),
        solver.pairModel(), mu, gamma, (rank + 1) * (rank + 1), false, dt, kernel.apply, &kernel);
}

// Replace packed radiation and pair abundances by coordinate-time rates.
// Store the opposite densitized four-momentum transfer in gasRate.
template <int rank>
void spectrumRate(std::span<Cell const> cells, std::span<double> packed,
    std::span<valencia::Conserved> gasRate, radiation::MultigroupExchange<rank> &solver,
    double mu, double gamma, double diagonalDt, std::span<double> bins = {}) {
    collisions::ExtendedReactions<rank> kernel(solver, mu, gamma, true);
    collisions::spectrum(cells, packed, bins, {}, gasRate, solver.groups(),
        solver.pairModel(), mu, gamma, (rank + 1) * (rank + 1), true, diagonalDt, kernel.apply, &kernel);
}

} // namespace grrad::gpu
