#pragma once

namespace problems {

struct Run;

// Fixed mixed slab of constant-density parcels. The native one-zone
// driver remains the reference for each leaf.
void amrNuclearBurn(Run const &run);

}    // namespace problems
