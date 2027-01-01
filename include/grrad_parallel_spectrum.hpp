// Collective local exchange and split transport. All cells and bands in
// a point belong to one locality. Use separate trial buffers and discard
// the trial on any collective failure, including failures on another site.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <span>
#include <stdexcept>

#include "grrad_cuda_exchange.hpp"
#include "grrad_parallel.hpp"
#include "grrad_spectrum.hpp"

namespace grrad {
namespace detail {

inline void checkBatch(Parallel const &domain, std::size_t points, std::size_t fields,
    std::size_t values, double dt) {
    // Local source stages also accept a whole number of DG nodes per cell.
    if (!points || points % domain.size() || values % points || values / points != fields ||
        !(dt >= 0 && std::isfinite(dt))) {
        throw std::invalid_argument("Inconsistent local GR exchange fields or timestep");
    }
#ifndef GRRAD_CUDA
    if (domain.device()) {
        throw std::logic_error("GR CUDA exchange support is disabled");
    }
#endif
}

// The batch owns validation of the common timestep and opacities.
void validateGrayOpacity(Opacity const &opacity);
int exchangeValidated(fo_ccz4::State const &geometry, State &radiation,
    valencia::Conserved &gas, Opacity const &opacity, double dt);
int exchangeValidated(fo_ccz4::State const &geometry, State &radiation,
    grmhd::Conserved &gas, Opacity const &opacity, double dt);

template <class Site>
int grayExchange(Parallel const &domain, std::span<Site> cells, std::span<double> packed,
    Opacity const &opacity, double dt) {
    Parallel::Vote vote{};
    auto const all = domain.checked([&] {
        checkBatch(domain, cells.size(), 4, packed.size(), dt);
#ifdef GRRAD_CUDA
        if (domain.device()) {
            vote[0] = gpu::exchange(cells, packed, opacity, dt);
            return;
        }
#endif
        validateGrayOpacity(opacity);
        for (Site &cell : cells) {
            State u;
            std::copy_n(packed.begin(), 4, u.begin());
#ifndef NDEBUG
            int const steps = grrad::exchange(cell.geometry, u, cell.gas, opacity, dt);
#else
            int const steps = exchangeValidated(cell.geometry, u, cell.gas, opacity, dt);
#endif
            vote[0] = std::max(vote[0], double(steps));
            std::copy(u.begin(), u.end(), packed.begin());
            packed = packed.subspan(4);
        }
    }, vote);
    return static_cast<int>(all[0]);
}

template <int rank>
radiation::MultigroupStage checkSpectrum(Transport const &tr,
    radiation::MultigroupExchange<rank> const &solver,
    std::size_t scratch, double mu, double gamma) {
    if (tr.pn() || tr.degree() != rank || scratch != solver.groups().size() || !(gamma <= 2)) {
        throw std::invalid_argument("Expected matching GR moments, full collision solver and scratch");
    }
    return spectralStage(solver.full(), mu, gamma);
}

template <bool rate, int rank>
int spectralExchange(Parallel const &domain, Transport const &tr, std::span<Cell const> cells,
    std::span<Cell> output, std::span<double> packed, std::span<valencia::Conserved> gasRate,
    radiation::MultigroupExchange<rank> &solver,
    std::span<typename radiation::MultigroupExchange<rank>::Moments> scratch,
    double mu, double gamma, double dt, std::span<double> bins) {
    Parallel::Vote vote{};
    auto const all = domain.checked([&] {
        auto const stage = checkSpectrum(tr, solver, scratch.size(), mu, gamma);
        auto const fields = tr.fields();
        checkBatch(domain, cells.size(), solver.groups().size() * fields, packed.size(), dt);
        if (bins.size() % cells.size() || (rate ? gasRate.size() : output.size()) != cells.size()) {
            throw std::invalid_argument("Invalid local GR spectral material layout");
        }
#ifdef GRRAD_CUDA
        if (domain.device()) {
            if constexpr (rate) {
                gpu::spectrumRate(cells, packed, gasRate, solver, mu, gamma, dt, bins);
            } else {
                vote[0] = gpu::exchangeSpectrum(output, packed, solver, mu, gamma, dt, bins);
            }
            return;
        }
#endif
        auto const n = bins.size() / cells.size();
        for (std::size_t i = 0; i < cells.size(); ++i) {
            Frame const frame(cells[i].geometry);
            for (std::size_t b = 0; b < scratch.size(); ++b) {
                tr.unpack(frame, packed.subspan(b * fields, fields), scratch[b]);
            }
            auto const pairs = bins.subspan(i * n, n);
            if constexpr (rate) {
                gasRate[i] = detail::spectrumRate(frame, solver, scratch, cells[i].gas,
                    stage, dt, pairs);
            } else {
                int const steps = detail::exchangeSpectrum(frame, solver, scratch, output[i].gas,
                    stage, dt, pairs);
                vote[0] = std::max(vote[0], double(steps));
            }
            if (rate || dt != 0) {
                for (std::size_t b = 0; b < scratch.size(); ++b) {
                    tr.pack(frame, scratch[b], packed.subspan(b * fields, fields));
                }
            }
            packed = packed.subspan(fields * scratch.size());
        }
    }, vote);
    return static_cast<int>(all[0]);
}

} // namespace detail

// Return the maximum iteration count over all participating sites.
inline int exchange(Parallel const &domain, std::span<Cell> cells, std::span<double> packed,
    Opacity const &opacity, double dt) {
    return detail::grayExchange(domain, cells, packed, opacity, dt);
}

inline int exchange(Parallel const &domain, std::span<gpu::MagneticCell> cells,
    std::span<double> packed, Opacity const &opacity, double dt) {
    return detail::grayExchange(domain, cells, packed, opacity, dt);
}

template <int rank>
int exchangeSpectrum(Parallel const &domain, Transport const &tr, std::span<Cell> cells,
    std::span<double> packed, radiation::MultigroupExchange<rank> &solver,
    std::span<typename radiation::MultigroupExchange<rank>::Moments> scratch,
    double mu, double gamma, double dt, std::span<double> bins = {}) {
    return detail::spectralExchange<false>(domain, tr, cells, cells, packed, {}, solver, scratch,
        mu, gamma, dt, bins);
}

// Replace packed radiation and optional pair data by coordinate-time rates.
// Each gas rate is the opposite four-momentum transfer at fixed baryon mass.
template <int rank>
void spectrumRate(Parallel const &domain, Transport const &tr, std::span<Cell const> cells,
    std::span<double> packed, std::span<valencia::Conserved> gasRate,
    radiation::MultigroupExchange<rank> &solver,
    std::span<typename radiation::MultigroupExchange<rank>::Moments> scratch,
    double mu, double gamma, double diagonalDt, std::span<double> bins = {}) {
    detail::spectralExchange<true>(domain, tr, cells, {}, packed, gasRate, solver, scratch,
        mu, gamma, diagonalDt, bins);
}

// One pair-free FV step. Use PairCurrent below for thermal pair chemistry.
template <int rank>
void advanceSpectral(Parallel const &domain, Transport &tr, Vec const &dx, double dt,
    std::span<Cell const> current, std::span<double const> radiation, std::span<Cell> next,
    std::span<double> updated, radiation::MultigroupExchange<rank> &solver,
    std::span<typename radiation::MultigroupExchange<rank>::Moments> scratch,
    double mu, double gamma, bool fixedMetric = true, fo_ccz4::Parameters const &gravity = {}) {
    domain.checked([&] {
        detail::checkSpectrum(tr, solver, scratch.size(), mu, gamma);
        if (!solver.pairGammas().empty()) {
            throw std::invalid_argument("GR coupled transport requires gamma-law material");
        }
    });
    domain.advanceCoupled(tr, dx, dt, current, radiation, next, updated,
        Opacity{0, 0, 1, gamma}, fixedMetric, gravity, solver.groups());
    if (dt != 0) {
        exchangeSpectrum(domain, tr, next, updated, solver, scratch, mu, gamma, dt);
    }
}

// Thermal pairs share the fluid velocity. Each site solves its own complete
// spectra, with collective failure before returning the trial to the caller.
template <int rank>
void advanceSpectral(Parallel const &domain, Transport &tr, Vec const &dx, double dt,
    std::span<Cell const> current, std::span<double const> radiation, std::span<Cell> next,
    std::span<double> updated, radiation::MultigroupExchange<rank> &solver,
    std::span<typename radiation::MultigroupExchange<rank>::Moments> scratch,
    PairCurrent const &pairs, bool fixedMetric = true, fo_ccz4::Parameters const &gravity = {}) {
    domain.checked([&] { detail::checkPairSpectrum(tr, solver, scratch.size()); });
    domain.advanceCoupled(tr, dx, dt, current, radiation, next, updated, pairs,
        fixedMetric, gravity, solver.groups());
    if (dt != 0) {
        domain.checked([&] {
            detail::collideSpectrum<true>(tr, dt, next, updated, solver, scratch,
                pairs.eos.mu, pairs.eos.gamma, pairs.next);
        });
    }
}

} // namespace grrad
