// Batched local exchange. All spans reside on the host. Launches use
// the calling thread's current device. A failed batch leaves inputs intact.
#pragma once

#include <cstddef>
#include <span>
#include <stdexcept>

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

int spectrum(std::span<Cell const> cells, std::span<double> packed, std::span<double> bins,
    std::span<Cell> output, std::span<valencia::Conserved> gasRate,
    std::span<radiation::FrequencyGroup const> frequencies, radiation::PairModel const &model,
    double mu, double gamma, int fields, bool rate, double dt);

} // namespace collisions

// Cell, then band, then densitized angular component. Optional pair bins
// have one abundance block per cell. The gas includes pair energy in tau.
template <int rank>
int exchangeSpectrum(std::span<Cell> cells, std::span<double> packed,
    radiation::MultigroupExchange<rank> &solver, double mu, double gamma, double dt,
    std::span<double> bins = {}) {
    if (!solver.full()) {
        throw std::invalid_argument("GR spectral collisions require Compton::full");
    }
    return collisions::spectrum(cells, packed, bins, cells, {}, solver.groups(),
        solver.pairModel(), mu, gamma, (rank + 1) * (rank + 1), false, dt);
}

// Replace packed radiation and pair abundances by coordinate-time rates.
// Store the opposite densitized four-momentum transfer in gasRate.
template <int rank>
void spectrumRate(std::span<Cell const> cells, std::span<double> packed,
    std::span<valencia::Conserved> gasRate, radiation::MultigroupExchange<rank> &solver,
    double mu, double gamma, double diagonalDt, std::span<double> bins = {}) {
    if (!solver.full()) {
        throw std::invalid_argument("GR spectral collisions require Compton::full");
    }
    collisions::spectrum(cells, packed, bins, {}, gasRate, solver.groups(),
        solver.pairModel(), mu, gamma, (rank + 1) * (rank + 1), true, diagonalDt);
}

} // namespace grrad::gpu
