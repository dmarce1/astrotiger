// Classical, incoherent local emission. See docs/curvature_synchrotron.md
// for trajectory assumptions, units, validity and split-step coupling.
#pragma once

#include <array>
#include <span>
#include <vector>

#include "multigroup.hpp"

namespace radiation::emission {

// Powers in electron rest energies per second, photon rates per second.
// The same pair of integrals is used for both emission mechanisms.
struct Rate {
    double power = 0, photons = 0;
};

struct Spectrum {
    Rate below, above;
    double loss = 0;        // Bolometric -d gamma / dt, per second
    double critical = 0;    // Maximum critical energy over phase, in m_e c^2
};

class Orbit {
public:
    // Radius of the actual track, including any gyration already resolved.
    static Orbit curvature(double radiusCm);
    // Uniform magnetic field, prescribed sine of the pitch to B.
    static Orbit synchrotron(double gauss, double sinPitch);
    // Small gyrations about a smooth drift path. betaPerp is relative
    // to the drift, not to B. Average one spectrum over gyrophase.
    static Orbit mixed(double driftRadiusCm, double gauss, double betaPerp, int phases = 16);

    // Edges in m_e c^2, including lower and upper endpoints (0 and +inf
    // allowed). Overwrite one rate per interval. No angular quadrature.
    [[nodiscard]] Spectrum spectrum(
        double gamma, std::span<double const> edges, std::span<Rate> bands) const;

    // Lowest gamma in the adopted continuum regime.
    double minimumGamma() const {
        return minimum_;
    }

private:
    template <int rank>
    friend class Cooling;

    Orbit(double bend, double field, double transverse, int phases);
    void validate(double gamma) const;
    Spectrum integrate(double gamma, std::span<double const> edges, std::span<Rate> bands) const;

    double bend_, gyro_, field_, minimum_;
    int phases_;
};

// Integrated changes in local code units. All photon counts are per
// background ion. Escape includes only photons outside the supplied window.
struct Escape {
    double energy = 0, photons = 0;
    std::array<double, 3> momentum{};
};

struct Budget {
    Escape below, above;
    double energy = 0, photons = 0;     // All emitted photons, including escape
    std::array<double, 3> impulse{};    // Momentum-density residual owed to external support
};

// One reusable O(K + G) instance per worker. No changes to existing
// solvers or their state. Construct after selecting the code length unit.
template <int rank>
class Cooling {
    static_assert(rank >= 1 && rank <= 4);
    using Exchange = MultigroupExchange<rank>;

public:
    using Moments = typename Exchange::Moments;
    using Gas = typename Exchange::Gas;

    // As in FrequencyGroup, lower and each upper are h nu / k_B.
    Cooling(PairModel const &model, std::span<FrequencyGroup const> groups, double lower = 0);

    // Local orthonormal frame, physical c, proper dt in code units.
    // Gas already includes kinetic stress. All writable spans are disjoint.
    // If provided, add the integrated photon counts to emittedByBand.
    [[nodiscard]] Budget advance(std::span<Moments> photons, Gas &gas, double density, double mu,
        std::span<double> electrons, std::span<double> positrons, Orbit const &orbit, double dt,
        std::span<double> emittedByBand = {});

private:
    PairModel model_;
    std::vector<double> edges_;
    std::vector<Rate> bands_;
};

}    // namespace radiation::emission
