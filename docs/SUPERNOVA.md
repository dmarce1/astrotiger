# Type Ia tracer replay and observables

Use this library to record a **local**, reacting OctoII run, then replay its
trajectories offline. Use the synthetic example below without a merger run.

[Pakmor et al. (2012), §§2–4](https://arxiv.org/pdf/1201.5123#page=3)
followed a 1.1 + 0.9 solar mass merger to about 100 s, replayed a million
temperature and density histories with 384 isotopes, and supplied the
3D ejecta to ARTIS. Their 0.61 solar masses of Ni-56 are specific to that
explosion. The calculation here uses 160 isotopes at fixed electron fraction,
spherical velocity shells, grey transport and an optional ARTIS file export.
It does not predict the outcome of that binary from its two masses.

## Run the example

With NumPy, SciPy and the [pinned Microphysics tree](../tools/supernova/NETWORK.md)
available, run from the repository root. Choose a fresh output directory.

```sh
export TMPDIR=/var/tmp OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export OCTOII_MICROPHYSICS=/path/to/Microphysics
out=$(mktemp -d /var/tmp/octoii_supernova.XXXXXXXX)
python3 -B -m tools.supernova.example "$out/shells" --artis
```

The [fixture](../tools/supernova/example.py) prescribes three ejecta shells
containing 0.65, 0.45 and 0.25 solar masses with peak temperatures of
5, 3.4 and 1 GK, plus a bound 0.05 solar mass remnant. Initial mass fractions
are equal parts C-12 and O-16. Each expanding trajectory samples the rms
speed of its constant-density shell. These thermal and mechanical histories
are controlled independently for testing. They are not a hydrodynamical
solution. The shell edges are 0, 6,000, 10,000 and 15,000 km/s.

| Output | Interpretation |
| --- | --- |
| `ejecta.json` | Integrated ejected and bound isotope masses in g, shell edges in cm/s, shell masses and isotope inventories in g, expansion and kinetic-energy diagnostics |
| `light_curve.csv` | Day, instantaneous powers in erg/s, photosphere radius in cm and temperature in K where present, chain masses in g and cumulative energies in erg |
| `continuum.csv` | Emergent thermal spectral luminosity per Å. No rows for optically thin epochs |
| `co56.csv` | Escaping unscattered Co-56 847 keV line photons per second in 2 keV bins from 740 to 956 keV, extended as needed to cover the fastest shell containing Ni-56 or Co-56 |
| `artis/` | Optional 1D model and abundance files, before external spectral synthesis |

The [network](../tools/supernova/NETWORK.md) uses the strong and electromagnetic
REACLIB rates in the pinned sn160 source. The [transport model](../tools/supernova/TRANSPORT.md)
evolves a Ni-56 → Co-56 → Fe-56 chain, solves grey gamma transfer, then
evolves trapped radiation with diffusion and expansion work. The deposition
column includes trapped positrons. The luminosity column measures the
diffusive output. The Co line is a separate diagnostic of the decay power.
The [ARTIS workflow](../tools/supernova/ARTIS.md) gives a detailed external
alternative with atomic data. Optical line spectra require this additional
step. The exporter alone produces no spectra.

The synthetic example gave 8.6941 × 10⁵⁰ erg of kinetic energy and a
sampled bolometric maximum of 1.4415 × 10⁴³ erg/s on day 15. The ejected
Ni-56 mass was 0.61135 solar masses. The inner two shells contained
0.611325 and 0.0000242 solar masses, respectively, and the outer shell
contained negligible nickel. The numerical proximity of the total to
Pakmor et al. is coincidental. Neither the mass profile nor the thermal
trajectories came from their merger.

## Record a reacting mesh

Use the setup in [WHITE_DWARF.md](WHITE_DWARF.md) with `aprox13`,
`OCTOII_HELMHOLTZ=ON` and `OCTOII_JAMES=ON`. Set
`globalOptions.gravity.isolated = true` and construct the **isolated**
James field with the matching G. A periodic potential has the wrong
additive constant for an escape test. Do not rotate or expand the code
coordinates. Use a stationary box large enough to avoid periodic gas
wraparound. This example begins just after initial gas and fuel setup.

```cpp
#include <span>

#include "amr_gravity.hpp"
#include "amr_hydro.hpp"
#include "helmholtz_state.hpp"
#include "supernova_hydro.hpp"

using Mesh = amr::HydroImpl<amr::Hydro::RK, 3, HelmholtzState>;

double record(Mesh &mesh, double gravityConstant, double end, double atmosphere) {
    amr::PeriodicGravity field(mesh, 1., gravityConstant,
        std::span<dark_matter::Particle>{}, gravity::Method::multigrid, true);
    supernova::Tracers history("ejecta.bin", supernova::hydroUnits());
    double const excludedGrams = supernova::seedLeaves(history, mesh, atmosphere);
    double time = 0.;
    supernova::captureHydro(history, mesh, field, time);
    while (time < end) {
        auto const step = field.advanceBatch(time, end, 1, amr::TimeStepping::subcycle);
        time = step.time;
        supernova::captureHydro(history, mesh, field, time);
    }
    return excludedGrams;
}
```

The adapter samples one tracer per selected active cell at its center.
Its mass is ρΔx³. The optional cut excludes **whole cells** at or below
the supplied cgs density. Use zero to include everything. Audit the returned
mass and any atmosphere mixed into retained cells against the initial
stellar budgets. The cut cannot recover stellar material in discarded
cells. Seed before burning. Initial composition comes from the cell's
transported partial densities via `burn.slot`, independent of the ordering
of the network. The local plasma and Helmholtz inversion use the evolving
composition and specific internal energy after subtracting bulk motion.
Positions are relative to the box center. With hydro scales D, V and
`burn.timeUnit` t, use length Vt, energy per mass V² and density D.

Capture each accepted synchronized endpoint. Perform any regrids through
the gravity object. No action runs inside rejected trials or between
subcycled levels. The previous velocity predicts the end location and the
new flow there corrects the position by the trapezoidal rule. The corrected
point is located again on the current leaves. The field reconstruction is
piecewise constant in space. Even though the time rule is second order for
smooth prescribed velocities, shock sampling and tracer drift require
resolution tests. A tracer or predictor leaving the box raises an error.
A fixed box can become inadequate well before 100 s. There is no expanding
mesh, detonation ignition or binary driver added here.

For other producers, `Tracers::seed` accepts cm, grams and native-order X.
`capture` uses seconds, a predictor velocity callback and an endpoint
`Sample` callback, all cgs. A planar detonation profile needs an explicit
cross section for weights, a consistent location map, and specific thermal
energy from its EOS. Accumulated nuclear heat cannot substitute for thermal
energy. A planar slab alone cannot establish a stellar escape velocity.

### Checkpoints and interchange

Use a separate tracer file for each run. A capture flushes a frame. Pair
that exact file prefix with the matching hydro checkpoint and keep a copy
before advancing further. To continue, restore the gas and gravity, then
construct `supernova::Tracers history(path, supernova::hydroUnits(),
savedCodeTime * getOptions().burn.timeUnit)`. Skip seeding and the duplicate
capture. The constructor checks the network, scales, seeds, frame boundaries,
clock and last sample. It refuses an incomplete frame or a file ahead of
the hydro clock. Discard a failed writer and restore a matched pair. The
two files are not an atomic checkpoint and are not checksummed.

Version `O2TRAC01` is little endian with 64-bit unsigned integers and binary64
reals. Each particle's immutable zero-based seed row is its ID.

1. Eight ASCII magic bytes, integer particle count N and isotope count K,
   three real scales D,V,t, then K integer values 1000 Z + A in native order.
2. N seed rows each contain a real mass in g and K initial mass fractions.
3. Each frame starts with one real physical time in seconds followed by N
   rows in seed order. Each row has x,y,z in cm, vx,vy,vz in cm/s, density
   in g/cm³, temperature in K, specific internal energy and isolated potential
   in erg/g.

The writer keeps only six doubles per tracer between steps. Each frame
costs 8 + 80 N bytes. The reader maps the file read-only and integrates
one trajectory at a time. At a million particles each frame is 80 MB.
Budget snapshot storage and resolve the hot phase before attempting a
large run. The offline stiff solves are serial.

## Check expansion and process recorded data

```sh
python3 -B -m tools.supernova.example "$out/recorded" --history ejecta.bin \
  --explosion-s 0 --origin 0 0 0 --bulk 0 0 0 --edges 0 6e8 1e9 1.5e9 2e9 3e9
```

Set the explosion time, position at explosion and constant frame velocity
in cgs. For a moving remnant choose its rest frame. Use `--freeze-cold`
only after verifying that reactions below 10⁷ K can be ignored. By default
any sample outside 10⁷–6×10⁹ K or 0 < ρ ≤ 10⁸ g/cm³ fails. This approximation
omits electron captures, screening and equilibrium corrections. It is
unsuitable for strongly neutronizing fuel. Replay all material including
the remnant before comparing inventories.

Following [Röpke (2005), §2](https://www.aanda.org/articles/aa/pdf/2005/12/aa1700.pdf),
check velocity proportional to radius and small energy corrections to
ballistic motion. The [remapper](../tools/supernova/ejecta.py) tests the
final age t against the latest available positive age s ≤ 0.9 t. A tracer
is mechanically unbound if |v|²/2 + Φ > 0, using the full specific
potential relative to infinity. Positive-energy inward flow is rejected.
The bound inventory, including any nickel, stays out of the radiation model.
Near the binding threshold, internal energy, further heating and changes
in the potential can all alter this classification.

The default acceptance limit of 0.05 applies separately to the following
dimensionless quantities. This choice is an engineering tolerance, not a
universal supernova criterion.

* The rms norms of v − r/t and v(t) − v(s), each divided by the rms speed.
* The mass-weighted mean of |ρ(t)t³/(ρ(s)s³) − 1|.
* The summed internal energy and summed m|Φ|, each divided by kinetic energy.
* Fractions of total mass that changed binding sign or remain mechanically
  bound but would escape if thermal energy were fully convertible.

The first three checks use the final unbound mass. Compare successive
snapshots and tighten the tolerance. Tracers deposit their full isotope
masses into speed bins closed on the left. The final bin also includes
its upper edge. Overflow is an error. The unbinned total of each isotope
must equal the shell sum plus bound inventory. The transport profile has
constant density in each shell, so check `binned_kinetic_erg` against the
original `kinetic_erg` and refine the velocity grid as needed.

## Reproduce the tests

Use CMake 3.25+, a C++23 compiler, Python 3 with NumPy and SciPy, and
mathlib. This small standalone project selects production chemistry,
the embedded Helmholtz table, the aprox13 source and the AMR exchange
index. Run from the checkout root. Set the mathlib include path and
use a fresh scratch build. CMake fetches pinned AMReX and Microphysics
if the local source overrides are omitted.

```sh
export TMPDIR=/var/tmp OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
work=$(mktemp -d /var/tmp/octoii_supernova_test.XXXXXXXX)
for mode in Debug Release; do
  cmake -S tests/supernova -B "$work/$mode" \
    -DCMAKE_BUILD_TYPE="$mode" -DMATHLIB_INCLUDE_DIR="$HOME/workspace/mathlib/include"
  cmake --build "$work/$mode" --target check_supernova -j1
  ctest --test-dir "$work/$mode" -V
done
export OCTOII_MICROPHYSICS="$work/Release/_deps/microphysics-src"
```

For offline builds add `-DFETCHCONTENT_SOURCE_DIR_AMREX_HEADERS=/path/to/amrex`
and `-DFETCHCONTENT_SOURCE_DIR_MICROPHYSICS=/path/to/Microphysics` to CMake,
and set `OCTOII_MICROPHYSICS` to that same Microphysics path.

The native test uses real `nuclear::prepareHydro`, `nuclear::burnNode`,
Helmholtz inversion and `amr::ExchangePlanD` with controlled arrays and
a prescribed potential. It checks the short helium burn in [NUCLEAR.md](NUCLEAR.md),
reversed slots, refinement and coarsening, identical restart bytes and
second-order time convergence in prescribed smooth flow. Debug also
checks rejection of a negative sample temperature. The test exercises
the reader and a replay of actual source-step temperatures. An additional
controlled case with eight unequal cell masses and distinct local Ni-56
fractions passes through OctoII's cell-mean EOS projection, file exchange,
sn160 replay, shell mapping and light curve calculation. It should carry
1.8 × 10³³ g of ejecta, 1.02 × 10³³ g of Ni-56 and 6.75 × 10⁵⁰ erg
of kinetic energy. The full reactive gravity evolution is a separate integration check.

[Seitenzahl et al. (2010)](https://arxiv.org/abs/1005.5071) studied the effect
of tracer number and varying tracer masses on global and spatial yields.
Our controlled convergence test samples X(Ni-56) = (v/vmax)² in uniform
density with 4, 8 and 16 weighted tracers, checking both integrated and
inner-shell results. Repeat with more tracers, more hydro cells and finer
time samples on any actual merger. The network, transport and ARTIS notes
describe their independent published comparisons and limitations.

In the standalone CPU tests, the integrated Ni-56 mass error decreased
from 0.02578 to 0.00649 to 0.00163 solar masses. The inner half in speed
gave errors of 0.00313, 0.000806 and 0.000203 solar masses. In the separate
Ne-22 enriched burn, tightening the ODE tolerance from 10⁻⁷ to 10⁻⁸
changed the final fractions by 4.59 × 10⁻⁸ in L¹. The grey transport
benchmark peaked at 15.625 days versus 15.3 days in
[Lucy (2005), Fig. 2](https://arxiv.org/pdf/astro-ph/0409249#page=11).
