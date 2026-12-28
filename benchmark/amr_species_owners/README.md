# Owner-local nuclear source on a refined gas mesh

On MrCharlie, the one- and two-locality checks passed twice on the candidate
based on `df2c7b9`. The repeated [budget lines](results.txt) were identical.
All resident gas and isotope coefficients agreed bit for bit with serial
execution after each accepted step, rejection and regrid. The two localities
were on one host, on CPUs 14 and 16 with one HPX thread each.

This pilot isolates constant-density self-heating on synchronized leaves.
It leaves the `nuclear_burn` one-zone problem unchanged. It does not advance
hydrodynamics, advection, subcycling or reflux, or expose a new runtime mode.

## Controls

[CASTRO §6.2.1](https://arxiv.org/pdf/1005.0114#page=16) describes replacing
covered coarse data with volume averages of conserved fine data. Its
[reaction update](https://arxiv.org/pdf/1005.0114#page=8) accounts for
composition and energy changes together. [Plewa and Müller](https://arxiv.org/pdf/astro-ph/9807241#page=3)
explain why normalizing composition can compromise individual species
conservation. Here we integrate each isotope before and after each remap,
both globally and within each of the 64 base cells. Source budgets are
checked separately.

The [test](../../tests/check_amr_species_owners.cpp) uses the resident gas
registry, a 2D Helmholtz RK mesh, 2 × 2 blocks and one level of refinement
above an 8 × 8 unit square. Field order is reversed relative to aprox13.
The uniform mesh begins refined in one tile. The mixed mesh refines before
the source. Both coarsen afterwards.

For each distinct initial state, the test calls the same self-heating
`nuclear::Network::burn` used for the one-zone control directly at 10⁹ K
for 10⁻⁸ s. It compares every active cell and the integrated source to these
values. This tests the conserved-state conversion and coupling using the
same physics library. The density unit is 10⁷ g/cm³ and the velocity unit
is 2 × 10⁸ cm/s.

| Case | Density | x velocity | Initial mass fractions |
| --- | ---: | ---: | --- |
| Uniform | 1 | 0 | He-4 1 |
| Mixed, base cell (1,1) | 1.5 | 0.125 | He-4 0.98, C-12 0.02 |
| Mixed, remaining left half | 1 | −0.125 | He-4 0.75, O-16 0.25 |
| Mixed, right half | 1 | 0.125 | He-4 0.875, C-12 0.125 |

Each [owner](../../include/amr_species_owners.hpp) calls `nuclear::react`
only on its selected patches, saving their energy and species modes for
rollback. Density and momentum require no backup. Each attempt includes a
four-double HPX maximum for failure and interval agreement. The test checks
NaN intervals, stale mesh keys, a heat limit violation on the last owner
and inconsistent intervals across owners. No rejected step changed the
fields. Sixteen coarse cells in the mixed upper-right quadrant remained
inactive and unchanged during the source.

## Results

| Two-owner case | Ratio | Leaves | Active | On second owner | Donor rows | Logical bytes | Peer buffers |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Uniform | 2 | 76 | 76 | 36 | 4 | 3,264 | 1 |
| Mixed | 2 | 100 | 84 | 32 | 32 | 26,112 | 2 |
| Uniform | 3 | 96 | 96 | 48 | 16 | 13,056 | 1 |
| Mixed | 3 | 160 | 144 | 64 | 70 | 57,120 | 2 |

Donor counts are inferred from the ownership maps before and after each
remap. Each distinct source cell sent to a peer contributes 17 fields ×
6 modes × 8 bytes = 816 bytes. Each directed peer pair contributes one
buffer per remap. Single-locality counts are zero. These estimates exclude
metadata, votes, scheduling, source replies, transport overhead and the
console's validation reads. Wire bytes and message counts were not measured.
The source itself returns heat, isotope changes and work counts in an HPX
worker reply. It requires no donor transfers.

| Case | Integrated heat | Max. heat error vs parcels | Max. isotope source error |
| --- | ---: | ---: | ---: |
| Uniform | 0.0002057872333888 | 7.56e−16 | 2.55e−17 |
| Mixed | 0.000211430803309656 | 2.82e−15 | 3.59e−16 |

All budgets use area-weighted code units. Parent checks use averages within
each base cell. Absolute tolerances are 5e−14 for mass, both momenta and
each isotope budget, 3e−13 for energy balance, and 2e−13 for closure of
nonnegative partial densities. The separate one-zone comparisons allow
3e−13 for each isotope and 3e−12 for energy. The mixed `Z` and `A` rows
in the log give integrated post-source mass and source change before
coarsening. The test covers one isolated step with piecewise constant
initial states. Longer evolutions, file restart, other networks and
performance remain untested.

## Reproduce

Use the project dependencies and set `HPX_TWO_SITE_LAUNCHER` to the site's
two-locality HPX launcher command. Omitting it registers only the single
locality check. The optional hook leaves the default build unchanged.

```sh
build=/var/tmp/octoII_species_owners
cmake -S . -B "$build" -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CXX_FLAGS_RELEASE="-O1 -g0 -DNDEBUG -fno-fast-math -ffp-contract=off" \
  -DOCTOII_BUILD_MMS=OFF -DOCTOII_HELMHOLTZ=ON -DOCTOII_NUCLEAR_NETWORK=aprox13 \
  -DBUILD_TESTING=ON -DOCTOII_CUDA=OFF \
  -DCMAKE_PROJECT_octoII_INCLUDE="$PWD/benchmark/amr_species_owners/pilot.cmake" \
  -DOCTOII_AMR_LAUNCHER="$HPX_TWO_SITE_LAUNCHER"
cmake --build "$build" -j 2 --target check_amr_species_owners
ctest --test-dir "$build" -R '^AmrSpecies\.' --no-tests=error --output-on-failure -V
```
