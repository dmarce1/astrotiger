#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <memory>
#include <stdexcept>
#include <vector>

#include "amr_collectives.hpp"
#include "fld_euler.hpp"
#include "fld_material.hpp"

namespace fld {

namespace euler_detail {
namespace dist = amr::distributed;

void splitCube(Layout &layout, int width);

// Finish the local phase before voting. Empty owners must vote too.
inline void checked(auto const &work) {
    std::exception_ptr error;
    try {
        work();
    } catch (...) {
        error = std::current_exception();
    }
    if (dist::maximum({double(bool(error)), 0., 0., 0.})[0]) {
        if (error) std::rethrow_exception(error);
        throw std::runtime_error("Peer rejected the FLD gas interval");
    }
}

using Index = std::uint32_t;
using Trace = std::array<double, 4>; // Velocity xyz and radiation energy.
struct Face {
    Index left, right;
    int axis;
    double leftScale, rightScale; // Subface area / cell volume, zero for remote.
};
struct Peer {
    std::vector<Index> send, receive;
};
}    // namespace euler_detail

struct Euler::Impl {
    Gas gas;
    EulerMedium medium;
    Options options;
    Composite diffusion;
    double time = 0;
    std::size_t steps = 0, faceBytes = 0;
    std::vector<std::size_t> offsets;
    std::size_t groups = 1;
    bool absorbs = false;
    struct Shift { double down, up; };
    std::vector<Shift> shift;
    struct Thermal { double emit, retain, blackbody; };
    std::vector<Thermal> thermal;
    std::vector<gpu::MaterialBand> deviceBands;
    std::vector<double> extinction;
    // G energies per cell followed by ghost rows for multigroup. The
    // trial holds G energies plus internal energy for owned cells only.
    std::vector<double> light, trial;
    std::vector<euler_detail::Trace> trace, change;
    std::vector<euler_detail::Face> faces;
    std::vector<euler_detail::Peer> peers;
    std::vector<Gas::Fields> backup;

    Impl(Layout const &, int, EulerMedium, Options);
    static std::unique_ptr<Impl> create(Layout const &, int, EulerMedium, Options);
    void plan();
    void mechanics(double dt);
    void groupedMechanics(double dt);
    void thermalGroups(double travel);
    void publish();
    double total(std::size_t i) const {
        double sum = light[i * groups];
        for (std::size_t g = 1; g < groups; ++g) sum += light[i * groups + g];
        return sum;
    }

    void interiorFaces(double dt, auto const &flux) const;
    void boundaryFaces(double dt, auto const &flux) const;
    double stepLimit() const;
    std::size_t project(Impl &next);

    void cells(auto const &visit) const {
        for (std::size_t p = 0; p < gas.size(); ++p)
            for (std::size_t i = offsets[p]; i < offsets[p + 1]; ++i)
                visit(p, i - offsets[p], i);
    }
};

}    // namespace fld
