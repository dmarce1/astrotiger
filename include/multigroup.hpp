// Local multigroup radiation exchange. Frequencies are specified by photon
// energy divided by kB. Bands start at zero and end at positive infinity.
#pragma once

#include <array>
#include <cstddef>
#include <limits>
#include <span>
#include <vector>

namespace problems {
template <int order, int dimensions, int rank>
struct MultigroupDG;
}

namespace radiation {

// A GR sweep shares the equation of state and light ratio. Density and
// proper duration still vary with each cell, its metric and any local retry.
struct MultigroupStage {
    double const mu, gamma, ratio;
    MultigroupStage(double weight, double index, double lightRatio);
};

// Shared by a cell sweep or one diagonal stage. Composition, pair bins and
// the radiation and gas predictors remain local to a quadrature point.
struct MultigroupStep {
    double const rho, mu, gamma, dt, ratio;
    MultigroupStep(double density, double step, MultigroupStage const& stage);
    MultigroupStep(double density, double weight, double index, double step, double lightRatio);
};

enum class Compton { none, kompaneets, relativistic, full };

enum class Redistribution { none, doppler };

// Empty grid selects thermal pairs. Otherwise z_i counts positrons per
// net electron. Kinetic nodes are comoving unless leptonTransport is on.
struct PairModel {
    std::vector<double> gammas;
    double cutoff = 0;    // Minimum resolved COM photon fraction, 0 disables 3γ.
    bool positronium = false;
    bool inverseThreePhoton = false;
    bool cooling = false;
    bool excitedPositronium = false;
    bool photoionization = false;
    bool anisotropicThreePhoton = false;
    bool higherPositronium = false;
    bool relativisticPositronium = false;
    bool anisotropicLeptons = false;
    bool leptonTransport = false;
    double leptonScattering = 0.;    // Transport opacity for pitch-angle relaxation.

    std::size_t boundBins() const {
        return higherPositronium ? 12 : excitedPositronium ? 6 : positronium ? 2 : 0;
    }

    std::size_t freeBins() const {
        return gammas.empty() ? 1 : gammas.size();
    }
    std::size_t counts() const {
        return freeBins() + boundBins();
    }
    // The exchange sets this from its radiation order. Preserve the
    // count and dipole prefix, then store independent tensor components
    // in field-major order. Only counts enter the dense reaction matrix.
    int leptonOrder = 1;
    std::size_t bins(int order) const {
        return counts() + (leptonTransport ? order * (order + 2) * freeBins() : 0);
    }
    std::size_t bins() const {
        return bins(leptonOrder);
    }
    std::size_t index(std::size_t k, int field) const {
        return field == 0 ? k : counts() +
            (field < 4 ? 3 * k + field - 1 : (field - 1) * freeBins() + k);
    }
};

struct FrequencyGroup {
    double upper;                     // h nu / kB in code temperature units
    double absorption, scattering;    // Inverse code lengths

    double extinction() const {
        return absorption + scattering;
    }
};

// All ranks use E, Hx, Hy, Hz followed by the independent components of P
// and Q, then R for M4. H = F/c. The solver owns its bands and reuses scratch
// across cells, O(G) or O(G²) for the full relativistic kernel.
// Use one instance per concurrently executing worker.
template <int rank>
class MultigroupExchange {
    static_assert(rank >= 1 && rank <= 4);

public:
    using Moments = std::array<double, (rank + 1) * (rank + 1)>;
    // Full mode uses lab density D, SR momentum S and gas energy minus D c².
    using Gas = std::array<double, 4>;    // mx, my, mz, total gas energy

    explicit MultigroupExchange(std::span<FrequencyGroup const> groups,
        Redistribution redistribution = Redistribution::doppler, Compton compton = Compton::none,
        PairModel const& model = {});

    MultigroupExchange(
        std::span<FrequencyGroup const> groups, Redistribution redistribution, bool compton)
      : MultigroupExchange(groups, redistribution, compton ? Compton::kompaneets : Compton::none) {}

    std::span<FrequencyGroup const> groups() const {
        return groups_;
    }

    std::span<double const> pairGammas() const {
        return model_.gammas;
    }

    // The DG face solver takes a single representative optical depth per
    // group. Evaluate the spontaneous cross section at the grid mean T.
    bool relativistic() const {
        return !kernel_.bins.empty();
    }
    bool full() const {
        return !angular_.empty();
    }
    PairModel const& pairModel() const {
        return model_;
    }
    bool cooling() const {
        return model_.cooling;
    }
    std::size_t ionizingBins() const {
        return model_.photoionization ? model_.boundBins() : 0;
    }
    void updateTransport(double temperature, double pairs = 0,
        std::span<double const> kinetic = {}, std::span<double const> atoms = {});
    double transportExtinction(std::size_t g) const {
        return relativistic() ? groups_[g].absorption + kernel_.bins[g].transport :
                                groups_[g].extinction();
    }

    // Backward Euler at a common material temperature and velocity. Return the
    // iteration count. Neither array is committed until all groups converge.
    // In full mode pass the positron abundance z=n+/(n- - n+) to enable
    // two-photon pairs. Gas energy includes the created rest mass. solve
    // returns z in place. stageRate replaces the predictor z with dz/dt.
    int solve(std::span<Moments> state, Gas& gas, double rho, double mu, double gamma, double dt,
        double ratio, bool slab = false, double* pairs = nullptr) {
        return exchange(state, gas, {rho, mu, gamma, dt, ratio}, slab, &gas,
            std::span(pairs, pairs ? 1u : 0u));
    }

    // Replace predictors with dU/dt at the diagonal IMEX stage. A zero
    // diagonal requests the instantaneous rates. The caller owns the gas.
    void stageRate(std::span<Moments> state, Gas const& gas, double rho, double mu, double gamma,
        double diagonalDt, double ratio, bool slab = false, double* pairs = nullptr) {
        exchange(state, gas, {rho, mu, gamma, diagonalDt, ratio}, slab, nullptr,
            std::span(pairs, pairs ? 1u : 0u));
    }

    // For a kinetic PairModel pass one nonnegative abundance per gamma.
    // For positronium append the para and ortho abundances after all
    // free bins (one free abundance for thermal pairs). For excited Ps
    // append four more in the order 2S para, 2S ortho, 2P para, 2P ortho.
    // For higher Ps append six more in 3S, 3P, 3D order, para then ortho.
    // In transport mode append one lab number dipole (Hx,Hy,Hz) per free
    // bin, in gamma order. Higher orders also carry raw moments in the
    // radiation basis through the same rank. Use pairModel().bins() to
    // allocate and pairModel().index(k,field) to locate components.
    // The stage overload replaces these values with the corresponding rates.
    int solve(std::span<Moments> state, Gas& gas, double rho, double mu, double gamma, double dt,
        double ratio, bool slab, std::span<double> bins) {
        return exchange(state, gas, {rho, mu, gamma, dt, ratio}, slab, &gas, bins);
    }

    void stageRate(std::span<Moments> state, Gas const& gas, double rho, double mu, double gamma,
        double diagonalDt, double ratio, bool slab, std::span<double> bins) {
        exchange(state, gas, {rho, mu, gamma, diagonalDt, ratio}, slab, nullptr, bins);
    }

    int solve(std::span<Moments> state, Gas& gas, MultigroupStep const& step,
        bool slab = false, std::span<double> bins = {}) {
        return exchange(state, gas, step, slab, &gas, bins);
    }

    void stageRate(std::span<Moments> state, Gas const& gas, MultigroupStep const& step,
        bool slab, std::span<double> bins) {
        exchange(state, gas, step, slab, nullptr, bins);
    }

    // CPU kinetic transport with independent charges. Each span uses the
    // ordinary single-species PairModel layout. Electrons exclude the
    // neutral comoving background. No bound states or three-photon channels.
    int solveSeparate(std::span<Moments> state, Gas &gas, MultigroupStep const &step,
        bool slab, std::span<double> electrons, std::span<double> positrons) {
        return exchangeSeparate(state, gas, step, slab, &gas, electrons, positrons);
    }
    void stageRateSeparate(std::span<Moments> state, Gas const &gas, MultigroupStep const &step,
        bool slab, std::span<double> electrons, std::span<double> positrons) {
        exchangeSeparate(state, gas, step, slab, nullptr, electrons, positrons);
    }

private:
    template <int order, int dimensions, int momentRank>
    friend struct problems::MultigroupDG;
    int exchangeValidatedPairs(std::span<Moments>, Gas const&, MultigroupStep const&, bool slab,
        Gas* updated, std::span<double> pairs);
    int exchangeSeparate(std::span<Moments>, Gas const &, MultigroupStep const &, bool, Gas *,
        std::span<double>, std::span<double>);
    PairModel model_;
    struct Work {
        Moments initial, state;
        double offset, weight, blackbody, edge;
    };
    // Axial moments about the local velocity. Only allocate for scattering
    // spectra with at least one interior edge. Reuse the LU factors for heat.
    struct Transfer {
        std::array<double, rank + 1> down, up, net;
        double diagonal, projection, lower, inverse, carry, response, energy;
    };
    struct ThermalBand {
        double photon;    // Fixed representative h nu / kB
        double up, down, power;
    };
    // Per-worker cache and scratch. All arrays stay empty for coherent
    // scattering and Kompaneets diffusion.
    struct KleinNishina {
        struct Bin {
            double scattering, loss, scale, logWeight, occupation, transport, frame;
        };
        std::vector<Bin> bins;
        std::vector<double> low, high, matrix, shell;
        double index = -std::numeric_limits<double>::infinity();
    } kernel_;
    std::vector<ThermalBand> thermal_;
    // Full mode integrates pairs of directions. Cache a small slab stencil
    // only. For wide spectra and general 3D flow stream one pair at a time.
    struct Directional {
        struct Table {
            double rapidity = 0, temperature = 0;
            std::vector<double> rates;
        };
        struct Node {
            double fraction, emission, loss, x, logWeight, occupation;
        };
        struct Count {
            double energy, inverse;    // Photon or lepton count and inverse pivot
        };
        struct PairBin {
            double decay, extra, rate;
        };
        struct Spectrum {
            std::array<double, 32> weight{};
            bool ready = false;
        };
        struct ColdTable {
            double rapidity = 0;
            std::vector<double> rates;
        };
        std::array<ColdTable, 2> cold;
        std::vector<double> transitions;
        std::vector<double> flux, trialFlux, fluxRate;
        using AngularGain = std::array<double, (rank + 1) * (rank + 1) - 1>;
        std::vector<AngularGain> photonFlux, photoFlux;
        std::vector<double> inverseRates, fluidCounts, fluidLoss;
        std::vector<Count> counts;
        std::vector<Node> nodes;
        std::vector<PairBin> leptons;
        std::vector<double> abundance, trial, injection, output, knots, spectrum;
        std::vector<Spectrum> triple;
        std::array<Table, 4> slabs;
        std::vector<double> pair, annihilation;
        std::vector<Moments> gain, rates;
    };
    std::vector<Directional> angular_;
    bool doppler_;
    std::vector<Transfer> transfer_;
    std::vector<FrequencyGroup> groups_;
    std::vector<Work> work_;

    int lowSpeed(std::span<Moments>, Gas const&, double rho, double mu, double gamma, double dt,
        double ratio, bool slab, Gas* updated) requires (rank <= 3);
    int exchange(std::span<Moments>, Gas const&, MultigroupStep const&, bool slab, Gas* updated, std::span<double> pairs);
};

}    // namespace radiation
