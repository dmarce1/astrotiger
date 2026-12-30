#pragma once

#include <cmath>
#include <cstddef>
#include <span>
#include <stdexcept>

#include "grrad.hpp"

namespace grrad::detail {

// Keep the fixed coefficients separate from the state recovered on each trial.
inline void validateOpacity(double absorption, double scattering) {
    if (!(absorption >= 0 && scattering >= 0 && std::isfinite(absorption + scattering))) {
        throw std::domain_error("Invalid radiation material");
    }
}

inline void validateThermal(Material const &m) {
    lorentz(m.velocity);
    if (!(m.equilibrium >= 0 && std::isfinite(m.equilibrium))) {
        throw std::domain_error("Invalid radiation material");
    }
}

// The caller validates the resulting material before using it.
Material thermalMaterial(Opacity const &opacity, Frame const &frame, valencia::Primitive const &gas);
Force interactionValidated(Moments const &m, Material const &matter);
// Mesh or Parallel::stage checked dt and the coupled driver checked the opacities.
int exchangeValidated(fo_ccz4::State const &g, State &u, valencia::Conserved &gas,
    Opacity const &opacity, double dt);

// A single supplied ADM state broadcasts to all points. Construct its frame once.
inline void forEachFrame(std::size_t count, std::span<fo_ccz4::State const> geometry, auto const &visit) {
    if (geometry.size() == 1) {
        Frame const frame(geometry.front());
        for (std::size_t i = 0; i < count; ++i) visit(i, frame);
    } else {
        for (std::size_t i = 0; i < count; ++i) visit(i, Frame(geometry[i]));
    }
}

inline void forEachPoint(std::size_t count, std::span<fo_ccz4::State const> geometry,
    std::span<Material const> matter, auto const &visit) {
    if (matter.size() == 1) matter.front().validate();
    forEachFrame(count, geometry, [&](std::size_t i, Frame const &frame) {
        Material const mat = matter.empty() ? Material{} : matter[matter.size() == 1 ? 0 : i];
        if (matter.size() > 1) mat.validate();
        visit(i, frame, mat);
    });
}

} // namespace grrad::detail
