#pragma once

#include <span>

struct Options;

namespace nuclear {

// Keep network-dependent headers out of the transport templates.
void prepareHydro(Options& options);
char const* hydroNetwork();

// Inputs in hydro units, partial densities in native network order.
// Return the energy-density increment or throw before publishing a bad state.
double burnNode(double rho, double internal, double dt, std::span<double> partial);

}    // namespace nuclear
