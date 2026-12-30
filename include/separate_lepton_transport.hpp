// Periodic finite-volume multigroup radiation and independent kinetic
// electrons and positrons. Uniform background density, local CPU grid.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <span>
#include <stdexcept>
#include <vector>

#include "compton_gas.hpp"
#include "lepton_stream.hpp"
#include "multigroup.hpp"

namespace radiation::leptons {

// Lab numbers per background ion, charge per e n0 and current per
// e n0 c. The comoving thermal electron and ion currents cancel.
struct ChargeState {
    double electrons = 0, positrons = 0, charge = 0;
    Vector current{};
};

inline ChargeState chargeState(PairModel const &model, std::span<double const> electrons,
    std::span<double const> positrons) {
    if (!model.leptonTransport || model.gammas.empty() || electrons.size() != model.bins() ||
        positrons.size() != model.bins()) {
        throw std::invalid_argument("Expected two kinetic lepton populations");
    }
    ChargeState result;
    for (std::size_t k = 0; k < model.freeBins(); ++k) {
        result.electrons += electrons[k];
        result.positrons += positrons[k];
        result.charge += positrons[k] - electrons[k];
        double const speed = momentum(model.gammas[k]) / model.gammas[k];
        for (int d = 0; d < 3; ++d) {
            auto const j = model.index(k, 1 + d);
            result.current[d] += speed * (positrons[j] - electrons[j]);
        }
    }
    return result;
}

// Add the kinetic stress exactly once to background-only gas.
inline void addKineticStress(State &gas, PairModel const &model, double rho, double mu,
    std::span<double const> electrons, std::span<double const> positrons) {
    if (!model.leptonTransport || model.gammas.empty() || model.positronium ||
        !(rho > 0 && mu > 0 && std::isfinite(rho) && std::isfinite(mu)) ||
        !admissible(electrons, model) || !admissible(positrons, model)) {
        throw std::invalid_argument("Invalid kinetic initialization");
    }
    auto const c = getCodeConstants();
    double const unit = rho * pairMassUnit(mu, c) * c.c;
    for (auto species : {electrons, positrons}) {
        auto const u = stress(species, species.subspan(model.counts()), model, .5 * unit);
        for (int d = 0; d < 3; ++d) {
            gas[d] += u[d];
        }
        gas[3] += u[3] * c.c;
    }
}

// Cell-major source blocks. Reuse one shell's transport buffers for
// both charges and all photon groups. The rest shell stays in place.
template <int dimensions, int rank>
class SeparateTransport {
    static_assert(dimensions >= 1 && dimensions <= 3);
    using Exchange = MultigroupExchange<rank>;

public:
    using Gas = typename Exchange::Gas;
    using Moments = typename Exchange::Moments;

    SeparateTransport(std::size_t width, std::span<FrequencyGroup const> groups, PairModel const &pairs)
      : exchange_(groups, Redistribution::none, Compton::full, pairs)
      , width_(width) {
        if (!width || !pairs.leptonTransport || pairs.positronium || pairs.cutoff != 0) {
            throw std::invalid_argument("Expected a nonempty two-photon lepton grid");
        }
        auto const limit = std::min({bins_.max_size() / model().bins() / 2,
            photons_.max_size() / groups.size(), scratch_.max_size() / 2});
        std::size_t cells = 1;
        for (int d = 0; d < dimensions; ++d) {
            if (cells > limit / width) {
                throw std::length_error("Lepton grid too large");
            }
            cells *= width;
        }
        gas_.resize(cells);
        bins_.resize(2 * model().bins() * cells);
        photons_.resize(groups.size() * cells);
        if (cells > 1) {
            scratch_.resize(2 * cells);
        }
    }

    PairModel const &model() const {
        return exchange_.pairModel();
    }
    std::size_t size() const {
        return gas_.size();
    }
    Gas &gas(std::size_t cell) {
        return gas_.at(cell);
    }
    std::span<Moments> photons(std::size_t cell) {
        checkCell(cell);
        auto const n = exchange_.groups().size();
        return std::span(photons_).subspan(cell * n, n);
    }
    std::span<double> electrons(std::size_t cell) {
        return population(cell, 0);
    }
    std::span<double> positrons(std::size_t cell) {
        return population(cell, 1);
    }
    ChargeState diagnose(std::size_t cell) {
        return chargeState(model(), electrons(cell), positrons(cell));
    }

    // First-order splitting. The local exchange API also supports IMEX rates.
    void advance(MultigroupStep const &step, double dx) {
        stream(step, dx);
        for (std::size_t i = 0; i < size(); ++i) {
            exchange_.solveSeparate(photons(i), gas_[i], step, dimensions == 1, electrons(i), positrons(i));
        }
    }

    void stream(MultigroupStep const &step, double dx) {
        auto const c = getCodeConstants();
        double const fastest = model().gammas.back();
        double const speed = std::max(1 / step.ratio, momentum(fastest) / fastest);
        if (!(dx > 0 && std::isfinite(dx) && dimensions * speed * c.c * step.dt <= (1 + 1e-13) * dx)) {
            throw std::invalid_argument("Invalid cell spacing or separate transport CFL");
        }
        if (size() == 1 || step.dt == 0) {
            return;
        }
        double const nu = c.c * step.dt / dx;
        auto before = std::span(scratch_).first(size());
        auto after = std::span(scratch_).last(size());
        auto const groups = exchange_.groups().size();
        for (std::size_t g = 0; g < groups; ++g) {
            for (std::size_t i = 0; i < size(); ++i) {
                before[i] = photons_[i * groups + g];
            }
            streamRank<dimensions, rank>(before, after, width_, nu / step.ratio);
            for (std::size_t i = 0; i < size(); ++i) {
                photons_[i * groups + g] = after[i];
            }
        }
        double const unit = step.rho * pairMassUnit(step.mu, c) * c.c;
        auto const stride = model().bins();
        for (std::size_t k = 1; k < model().freeBins(); ++k) {
            double const g = model().gammas[k], p = momentum(g);
            for (std::size_t sign : {0u, 1u}) {
                for (std::size_t i = 0; i < size(); ++i) {
                    auto const *u = bins_.data() + (2 * i + sign) * stride;
                    for (std::size_t f = 0; f < before[i].size(); ++f) {
                        before[i][f] = u[model().index(k, f)];
                    }
                }
                streamRank<dimensions, rank>(before, after, width_, nu * (p / g));
                for (std::size_t i = 0; i < size(); ++i) {
                    auto *u = bins_.data() + (2 * i + sign) * stride;
                    for (int d = 0; d < 3; ++d) {
                        gas_[i][d] += unit * p * (after[i][1 + d] - before[i][1 + d]);
                    }
                    gas_[i][3] += unit * (g * c.c) * (after[i][0] - before[i][0]);
                    for (std::size_t f = 0; f < after[i].size(); ++f) {
                        u[model().index(k, f)] = after[i][f];
                    }
                }
            }
        }
    }

private:
    void checkCell(std::size_t cell) const {
        if (cell >= size()) {
            throw std::out_of_range("Invalid lepton cell");
        }
    }
    std::span<double> population(std::size_t cell, std::size_t sign) {
        checkCell(cell);
        auto const n = model().bins();
        return std::span(bins_).subspan((2 * cell + sign) * n, n);
    }

    Exchange exchange_;
    std::size_t width_;
    std::vector<Gas> gas_;
    std::vector<double> bins_;
    std::vector<Moments> photons_, scratch_;
};

}    // namespace radiation::leptons
