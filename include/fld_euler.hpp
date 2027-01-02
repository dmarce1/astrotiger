// Periodic, optically thick radiation hydrodynamics on the gas leaves.
#pragma once

#include <cstddef>
#include <functional>
#include <memory>
#include <span>
#include <string>
#include <vector>

#include "amr_hydro.hpp"
#include "fld_amr.hpp"
#include "multigroup.hpp"

namespace fld {

struct EulerMedium {
    double absorption, scattering; // Constant inverse lengths in code units.
    double molecularWeight;
    bool fixedMaterial = false;
    // Empty selects gray. Otherwise set both scalar opacities to zero
    // and provide ordered, fixed edges through positive infinity.
    std::vector<radiation::FrequencyGroup> bands{};
};

struct EulerStep {
    double dt;
    Result diffusion;
    std::size_t faceBytes, haloBytes; // Local outgoing payload, before HPX framing.
};

class Euler {
public:
    using Gas = amr::Hydro3D;
    using Initial = std::function<double(int, amr::PointD<3> const &)>;

    using GroupInitial = std::function<void(int, amr::PointD<3> const &, std::span<double>)>;

    // Collective on all localities, including those with no leaves. Use the
    // same geometry, coefficients and options throughout a synchronized step.
    Euler(Layout const &layout, int width, EulerMedium medium,
        Gas::Initial const &gas, Initial const &radiation, Options options = {});
    Euler(Layout const &layout, int width, EulerMedium medium,
        Gas::Initial const &gas, GroupInitial const &radiation, Options options = {});
    ~Euler();

    Gas const &gas() const;
    std::size_t groups() const;
    // Owned patch data in cell-major, then increasing frequency order.
    std::span<double const> radiation(std::size_t patch) const;
    EulerMedium medium() const;
    std::size_t ownedCells() const;
    double time() const;
    std::size_t steps() const;

    // Collective on all owners before changing candidateGas(). Returns the
    // radiation timestep bound in code units, or infinity for fixed material.
    double radiationStepLimit() const;

    // Advance one accepted gas interval. The gas may subcycle internally.
    // A source, diffusion or acceptance failure rolls back both media.
    EulerStep advance(double stop, amr::TimeStepping stepping = amr::TimeStepping::synchronized,
        bool accept = true);

    // For integration with another gas stepper. Advance the candidate gas
    // in place exactly once, then supply its accepted interval. On failure
    // the caller discards its gas trial. No FLD increment has been published.
    Gas &candidateGas();
    EulerStep couple(double start, double dt, bool accept = true);

    // Collective jump tagging on a moving mesh. An empty result means
    // that the current patch layout already covers the selected tiles.
    Layout taggedLayout();

    // Project the gas modes and radiation together. Return outgoing payload
    // bytes of the joint donor rows, excluding votes and gas moment repair.
    std::size_t regrid(Layout const &next, bool accept = true);

    // Synchronized state only. One file, independent of the HPX owner cut.
    void save(std::string const &path) const;
    static std::unique_ptr<Euler> restore(std::string const &path, bool cuda = false);

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
    explicit Euler(std::unique_ptr<Impl> state);
};

}    // namespace fld
