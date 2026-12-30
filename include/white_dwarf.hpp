#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <stdexcept>
#include <type_traits>
#include <vector>

#include "nuclear.hpp"
#include "scf.hpp"

namespace white_dwarf {

struct Atmosphere {
    double density = 1.e-5;       // g/cm^3
    double temperature = 1.e5;    // K
};

struct Material {
    double temperature, pressure, internal;    // K, code pressure and internal energy density
    nuclear::Fractions partial;                // Code densities in hydro transport order
};

struct Cell {
    std::array<double, 5> conserved;    // Inertial Sx, Sy, Sz, rho, Eg
    Material material;
};

struct Data {
    scf::Model model;    // Stellar gas only, on the unit cube
    double lengthUnit, densityUnit, velocityUnit, gravitationalConstant;
    double pressureError, virialError, atmosphereMass;
    Cell background;
    struct Entry {
        std::size_t index;
        Material material;
    };
    std::vector<Entry> occupied;    // Independent octant or quadrant only

    Cell cell(int i, int j, int k) const;
    void checkConfiguration() const;
    std::array<unsigned char, nuclear::count> slot;
};

// Prepare the active nuclear hydro configuration first. The MESA mass columns
// set the component masses. size sets the initial binary separation only.
Data solve(int width, scf::Parameters parameters,
    gravity::Options gravity = {.order = 4}, Atmosphere atmosphere = {});

// Fresh, unpartitioned amr::HydroImpl<amr::Hydro::RK, 3, HelmholtzState>.
// Install both cell means in one pass, before any limiting or refinement.
void initialize(auto& mesh, Data const& data) {
    using Mesh = std::remove_reference_t<decltype(mesh)>;
    static_assert(Mesh::isHelmholtz && Mesh::dimensions == 3);
    data.checkConfiguration();
    if (mesh.baseWidth() != data.model.width || mesh.partitioned() || !mesh.size())
        throw std::invalid_argument("Expected a local base mesh matching the SCF grid");
    for (auto const& patch : mesh.layout())
        if (patch.level)
            throw std::invalid_argument("Initialize the white dwarf before refining");
    mesh.allocateSpecies(nuclear::count);
    for (std::size_t p = 0; p < mesh.size(); ++p) {
        auto const& box = mesh.region(p).box;
        auto const stride = box.strides();
        auto& gas = mesh.state(p);
        auto& species = mesh.speciesField(p);
        for (auto& field : gas)
            for (std::size_t m = 1; m < field.size(); ++m)
                std::ranges::fill(field[m], 0.);
        for (std::size_t i = 0; i < species.cells; ++i) {
            auto const pos = [&](int d) {
                return box.lowerBound(d) + int(i / stride[d] % box.span(d));
            };
            auto const cell = data.cell(pos(0), pos(1), pos(2));
            for (int f = 0; f < 5; ++f)
                gas[f][0][i] = cell.conserved[f];
            for (std::size_t s = 0; s < nuclear::count; ++s)
                species.density[s * species.cells + i] = cell.material.partial[s];
        }
    }
}

}    // namespace white_dwarf
