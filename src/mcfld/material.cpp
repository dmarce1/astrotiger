#include <limits>
#include <span>
#include <stdexcept>
#include <vector>

#include "mcfld/reconstruction.hpp"

namespace mcfld {

namespace {

    Opacity evaluateValidatedOpacity(
        MaterialOpacity const& material, Density density, Temperature temp) {
        if (!isfinite(density) || density <= Density{} || !isfinite(temp) ||
            temp <= Temperature{}) {
            throw std::invalid_argument("opacity requires finite positive density and temperature");
        }
        Opacity result{{}, material.scattering};
        if (material.kramersCoefficient > KramersCoefficient{}) {
            result.absorption = material.kramersCoefficient * density /
                pow<boost::units::static_rational<7, 2>>(temp);
        }
        if (!isfinite(result.absorption) || result.absorption < MassOpacity{}) {
            throw std::runtime_error("nonfinite material absorption opacity");
        }
        return result;
    }

}    // namespace

void validateMaterialOpacity(MaterialOpacity const& material) {
    if (material.model != OpacityModel::problemDefault &&
        material.model != OpacityModel::prescribed && material.model != OpacityModel::kramers) {
        throw std::invalid_argument("unknown material opacity model");
    }
    if (!isfinite(material.kramersCoefficient) ||
        material.kramersCoefficient < KramersCoefficient{} || !isfinite(material.scattering) ||
        material.scattering < MassOpacity{}) {
        throw std::invalid_argument("opacity coefficients must be finite and nonnegative");
    }
}

Opacity evaluateOpacity(MaterialOpacity const& material, Density density, Temperature temp) {
    validateMaterialOpacity(material);
    return evaluateValidatedOpacity(material, density, temp);
}

Extinction ExtinctionPolynomial::at(Vec3 const& normalizedOffset) const {
    Extinction value = mean;
    for (int axis = 0; axis < 3; ++axis) {
        value += slope[axis] * normalizedOffset[axis];
    }
    // The slope limiter guarantees nonnegativity inside the cube; allow endpoint roundoff.
    return std::max(Extinction{}, value);
}

namespace {

    // Full-cell differences on balanced octrees. Average the four fine
    // centers on a split face. To align a coarser sample with a fine
    // center, subtract the two transverse half-cell offsets using the
    // adjacent siblings. Cf. face-gradient corrections in
    // https://basilisk.fr/sandbox/ghigo/src/myembed-tree-moving.h
    // Apply the same monotonized-central limiter as on the uniform mesh.
    template <class Sample>
    auto leafSlope(Grid const& grid, size_t i, int axis, Sample sample) {
        auto const center = sample(i);
        using Value = decltype(sample(i));
        auto aligned = [&](std::span<int const> face) -> Value {
            if (face.size() == 1)
                return sample(face.front()) - center;
            Value delta{};
            for (int j : face)
                delta += .25 * (sample(j) - center);
            // The four fine centers lie three quarters of a local
            // cell width away. Their transverse offsets cancel.
            return delta / .75;
        };
        auto change = [&](int side) -> Value {
            auto const face = grid.adjacent(i, axis, side);
            if (face.front() < 0)
                return {};
            if (grid.level(face.front()) >= grid.level(i))
                return aligned(face);
            auto const index = grid.coordinates(i);
            Value delta = sample(face.front()) - center;
            for (int d = 0; d < 3; ++d) {
                if (d == axis)
                    continue;
                int const sibling = (index[d] & 1) ? -1 : 1;
                delta -= .5 * aligned(grid.adjacent(i, d, sibling));
            }
            return delta / 1.5;
        };
        auto const back = -change(-1), front = change(1);
        return detail::minmod(2. * back, .5 * (back + front), 2. * front);
    }

    void limitExtinction(ExtinctionPolynomial& polynomial) {
        if (!isfinite(polynomial.mean) || polynomial.mean < Extinction{}) {
            throw std::runtime_error("nonfinite material extinction");
        }
        Extinction excursion{};
        for (Extinction slope : polynomial.slope) {
#ifndef NDEBUG
            if (!isfinite(slope)) {
                throw std::runtime_error("nonfinite material opacity gradient");
            }
#endif
            excursion += 0.5 * abs(slope);
        }
        // A nonfinite slope also makes the sum of absolute slopes nonfinite.
        if (!isfinite(excursion)) {
            throw std::runtime_error("material opacity gradient overflow");
        }
        Extinction const allowed =
            polynomial.mean * (1.0 - 16.0 * std::numeric_limits<double>::epsilon());
        if (excursion > allowed) {
            double const factor = allowed / excursion;
            for (Extinction& slope : polynomial.slope) {
                slope *= factor;
            }
        }
    }

}    // namespace

void updateMaterialOpacity(Grid& grid, Config const& config) {
    if (!usesMaterialOpacity(config)) {
        return;
    }
    validateMaterialOpacity(config.materialOpacity);
    // Build all fields before publishing them so invalid material cannot leave
    // half-updated coefficients, including on failed adaptive radiation trials.
    std::vector<MassOpacity> absorption(grid.size()), scattering(grid.size());
    std::vector<ExtinctionPolynomial> absorptionField(grid.size()), scatteringField(grid.size());
    {
        Conserved const* gas = grid.gas.data();
        MassOpacity* absorptionValues = absorption.data();
        MassOpacity* scatteringValues = scattering.data();
        for (size_t cell = 0; cell < grid.size(); ++cell) {
            Opacity const opacity = evaluateValidatedOpacity(
                config.materialOpacity, gas[cell].density, temperature(gas[cell], config.cv));
            absorptionValues[cell] = opacity.absorption;
            scatteringValues[cell] = opacity.scattering;
        }
    }
    // Avoid storing four full hydro states per leaf for AMR. Only the
    // cut-cell path needs gradients, and only density and pressure enter.
    HydroReconstruction const reconstruction =
        grid.mesh ? HydroReconstruction{} : reconstructHydro(grid, config);
    std::vector<Pressure> pressureField;
    if (grid.mesh && config.subcellInterface) {
        pressureField.reserve(grid.size());
        for (auto const& gas : grid.gas)
            pressureField.push_back(pressure(gas, config.gamma));
    }
    for (size_t cell = 0; cell < grid.size(); ++cell) {
        auto const density = grid.gas[cell].density;
        auto const p = !grid.mesh ? reconstruction.states[cell].pressure :
            (config.subcellInterface ? pressureField[cell] : pressure(grid.gas[cell], config.gamma));
        if (!isfinite(p) || p <= Pressure{}) {
            throw std::runtime_error("opacity reconstruction requires finite positive pressure");
        }
        auto& sigmaA = absorptionField[cell];
        auto& sigmaS = scatteringField[cell];
        sigmaA.mean = density * absorption[cell];
        sigmaS.mean = density * scattering[cell];
        for (int axis = 0; axis < 3 && (!grid.mesh || config.subcellInterface); ++axis) {
            auto const drho = grid.mesh ?
                leafSlope(grid, cell, axis, [&](size_t i) { return grid.gas[i].density; }) :
                reconstruction.slopes[cell][axis].density;
            auto const dp = grid.mesh ?
                leafSlope(grid, cell, axis, [&](size_t i) { return pressureField[i]; }) :
                reconstruction.slopes[cell][axis].pressure;
            double const densityChange = drho / density;
            double const pressureChange = dp / p;
            // T=P/((gamma-1) rho cv): sigma_a proportional to rho^(11/2) P^(-7/2).
            sigmaA.slope[axis] = sigmaA.mean * (5.5 * densityChange - 3.5 * pressureChange);
            sigmaS.slope[axis] = scattering[cell] * drho;
        }
        // Hydro limits axis faces; radiation rays visit the entire cell cube.
        limitExtinction(sigmaA);
        limitExtinction(sigmaS);
    }
    grid.kappaAbsorption.swap(absorption);
    grid.kappaScattering.swap(scattering);
    grid.absorptionExtinction.swap(absorptionField);
    grid.scatteringExtinction.swap(scatteringField);
}

}    // namespace mcfld
