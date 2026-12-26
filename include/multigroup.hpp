// Local multigroup radiation exchange. Frequencies are specified by photon
// energy divided by kB. Bands start at zero and end at positive infinity.
#pragma once

#include <array>
#include <span>
#include <vector>

namespace radiation {

enum class Redistribution { none, doppler };

struct FrequencyGroup {
    double upper;                     // h nu / kB in code temperature units
    double absorption, scattering;    // Inverse code lengths

    double extinction() const {
        return absorption + scattering;
    }
};

// All ranks use E, Hx, Hy, Hz followed by the independent components of P
// and Q as in M2 and M3. H = F/c. The solver owns its bands and reuses O(G)
// scratch across cells. Use one instance per concurrently executing worker.
template <int rank>
class MultigroupExchange {
    static_assert(rank >= 1 && rank <= 3);

public:
    using Moments = std::array<double, (rank + 1) * (rank + 1)>;
    using Gas = std::array<double, 4>;    // mx, my, mz, total gas energy

    explicit MultigroupExchange(std::span<FrequencyGroup const> groups,
        Redistribution redistribution = Redistribution::doppler, bool compton = false);

    std::span<FrequencyGroup const> groups() const {
        return groups_;
    }

    // Backward Euler at a common material temperature and velocity. Return the
    // iteration count. Neither array is committed until all groups converge.
    int solve(std::span<Moments> state, Gas& gas, double rho, double mu, double gamma, double dt,
        double ratio, bool slab = false) {
        return exchange(state, gas, rho, mu, gamma, dt, ratio, slab, &gas);
    }

    // Replace predictors with dU/dt at the diagonal IMEX stage. A zero
    // diagonal requests the instantaneous rates. The caller owns the gas.
    void stageRate(std::span<Moments> state, Gas const& gas, double rho, double mu, double gamma,
        double diagonalDt, double ratio, bool slab = false) {
        exchange(state, gas, rho, mu, gamma, diagonalDt, ratio, slab, nullptr);
    }

private:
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
    std::vector<ThermalBand> thermal_;
    bool doppler_;
    std::vector<Transfer> transfer_;
    std::vector<FrequencyGroup> groups_;
    std::vector<Work> work_;

    int exchange(std::span<Moments>, Gas const&, double rho, double mu, double gamma, double dt,
        double ratio, bool slab, Gas* updated);
};

}    // namespace radiation
