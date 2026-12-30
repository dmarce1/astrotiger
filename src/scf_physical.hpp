#pragma once

#include <array>
#include <memory>
#include <string>
#include <vector>

#include "scf.hpp"

namespace scf::detail {

// Optional reader for a tabulated stellar EOS derived from the zone data.
// Keep the gravity library independent of nuclear and Helmholtz providers.
struct ThermalColumns {
    virtual ~ThermalColumns() = default;
    virtual int columns(std::vector<std::string> const& names) = 0;
    virtual bool uses(int column) const = 0;
    virtual void set(int column, double value) = 0;
    virtual double pressure(double rho, double mass) = 0;
    double radiusCm = 0;
    bool reversed = false;
};

struct Physical {
    double densityUnit, energyUnit;
    std::array<double, 2> radius{};
    std::array<std::shared_ptr<MesaProfile const>, 2> profile{};
};

Model solvePhysical(int width, double totalMass, Parameters const& p,
    gravity::Options const& g, Physical const& physical);

}    // namespace scf::detail
