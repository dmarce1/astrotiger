#pragma once

#include <cstddef>
#include <memory>
#include <span>
#include <vector>

#include "amr_layout.hpp"
#include "fld.hpp"

namespace fld {

namespace gpu { struct Access; }

using Layout = std::vector<amr::PatchBox<3>>;

// The console holds a synchronized mesh at regrid boundaries. Per-cell
// fields are band energies followed by the material internal energy.
Layout initialLayout(int width);
bool adapt(Layout &layout, std::vector<double> &values, int width, std::size_t fields);

// One reusable composite hierarchy per owner and layout. In distributed
// mode all HPX owners, including empty ones, call advance in lockstep.
// Pass only owned cells in partition order (layout order within each
// owner, then box.flatten), with the same interleaved fields as adapt.
class Composite {
public:
    Composite(Layout const &layout, int width, double length, bool distributed, Options opts = {});
    ~Composite();

    // Supply one constant extinction per band. Only radiation is updated.
    // Completed bands remain committed on a later convergence failure.
    Result advance(std::span<double> values, std::span<double const> extinction, double lightTravel);

    // Outbound halo payload, excluding reductions and driver transfers.
    std::size_t bytes() const;
    std::size_t packets() const;

private:
    friend struct gpu::Access;
    friend class GroupOwner;

    // A controlled group solve supplies the local radiation range while
    // copying its trial field. Validation returns global extrema and the
    // tolerance used for this step, leaving the configured ceiling intact.
    struct StepRange {
        double low, high;
        double scaledTarget;    // zero keeps the fixed tolerance
        double tolerance;
    };
    Result advanceImpl(std::span<double> values, std::span<double const> extinction,
        double lightTravel, StepRange *range);
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

}    // namespace fld
