#include <limits>
#include <stdexcept>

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

    void limitExtinction(ExtinctionPolynomial& polynomial) {
        if (!isfinite(polynomial.mean) || polynomial.mean < Extinction{}) {
            throw std::runtime_error("nonfinite material extinction");
        }
        Extinction excursion{};
        for (Extinction slope : polynomial.slope) {
            if (!isfinite(slope)) {
                throw std::runtime_error("nonfinite material opacity gradient");
            }
            excursion += 0.5 * abs(slope);
        }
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
    HydroReconstruction const reconstruction = reconstructHydro(grid, config);
    for (size_t cell = 0; cell < grid.size(); ++cell) {
        HydroPrimitive const& center = reconstruction.states[cell];
        if (!isfinite(center.pressure) || center.pressure <= Pressure{}) {
            throw std::runtime_error("opacity reconstruction requires finite positive pressure");
        }
        auto& sigmaA = absorptionField[cell];
        auto& sigmaS = scatteringField[cell];
        sigmaA.mean = center.density * absorption[cell];
        sigmaS.mean = center.density * scattering[cell];
        for (int axis = 0; axis < 3; ++axis) {
            HydroPrimitive const& slope = reconstruction.slopes[cell][axis];
            double const densityChange = slope.density / center.density;
            double const pressureChange = slope.pressure / center.pressure;
            // T=P/((gamma-1) rho cv): sigma_a proportional to rho^(11/2) P^(-7/2).
            sigmaA.slope[axis] = sigmaA.mean * (5.5 * densityChange - 3.5 * pressureChange);
            sigmaS.slope[axis] = scattering[cell] * slope.density;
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
