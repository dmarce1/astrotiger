# Cosmological light-cone views

Use `--lightcone.enabled=true` on a standalone `dark_matter` run to record
what reaches a comoving observer at the origin. The same code runs on the
local and HPX-distributed particle paths. For a cosmological realization
use [2LPT](BOLTZMANN.md). For example, with local FFTW enabled,

```sh
./build/octoII --run.problem=dark_matter --run.mode=2lpt \
  --grid.cellsPerAxis=32 --initial.particleCount=32768 \
  --grid.boxLength=100 --grid.scale.initial=0.02 --run.finalTime=4 \
  --lightcone.enabled=true --lightcone.mapSize=16 --lightcone.directory=sky
```

A small example that also works without FFTW uses a linear expansion law.

```sh
./build/octoII --run.problem=dark_matter --run.mode=wave \
  --grid.cellsPerAxis=4 --initial.particleCount=64 --initial.totalMass=.0001 \
  --grid.boxLength=1 --grid.scale.initial=.5 --grid.scale.rate=.5 \
  --run.finalTime=.4 --lightcone.enabled=true --lightcone.mapSize=8
```

The coupled `cosmology_3d` solver freezes the initial epoch and evolves gas
and particles in a physical box. This view supports the expanding particle
solver. Halo finding and equal-time snapshot output are separate analyses.

| Option | Default | Meaning |
| --- | --- | --- |
| `lightcone.enabled` | false | Accumulate sky maps during particle drifts. The global `output.enabled=false` switch suppresses all maps. |
| `lightcone.directory` | lightcone | Each locality must be able to write its own files here. |
| `lightcone.mapSize` | -1 | HEALPix Nside, a power of two from 1 to 8192. Automatic resolution rounds √(π N / 480000) up to a power of two, at least 1, using the actual global particle count N. |
| `lightcone.observerTime` | 0 | Physical observation time, at least the run end time. Zero selects the run end. |
| `lightcone.interval` | 0 | Additional flushes every N synchronized steps. Zero leaves only checkpoints and the run endpoint. |

## What the map measures

For a particle at comoving position **x** and a periodic image **n**,
a crossing satisfies

```text
|x + L n + f Δx| = (1 − f) R₀ + f R₁,    0 < f ≤ 1
R(t) = ∫[t,t_obs] dt′ / a(t′)
Δx = p_half ∫[t₀,t₁] dt / a(t)²
```

OctoII uses c = 1. The shell radii use the signed expansion state and the
same conformal clock as the kicks. The drift uses the **unwrapped** displacement
from the first kick. As in CosmicTiger, the interpolation is linear in
conformal time. It uses both KDK drift endpoints, so the effective velocity
is Δx / (R₀ − R₁). An expanding background makes the true drift nonlinear
between endpoints. A shorter timestep reduces that interpolation error.
The crossing test requires subluminal drift and excludes the observer itself,
where a direction is undefined. A crossing exactly on a timestep boundary
belongs to the step ending there.

The aperture includes periodic replicas out to one comoving box length L.
Every crossing adds the particle's actual mass divided by its squared
comoving distance to the pixel containing its direction. The result has
units of code mass per squared code length. To express it per steradian
divide by the solid angle 4π / (12 Nside²). This is a projected matter
map without a lensing kernel, velocity correction or smoothing.

## Files and restart

Each owner accumulates in double precision and writes
`lc.healpix.<starting-cycle>.<locality>`. No particle or map gather is
needed. The binary layout matches CosmicTiger's native-endian NESTED maps.

1. Three signed 32-bit integers give Nside, first occupied pixel and last
   occupied pixel. An empty shard has bounds 0 and −1.
2. Inclusive consecutive float32 values follow, with zeros in gaps.
   Pixels outside the interval are zero.

Sum corresponding pixels across localities and nonoverlapping epochs for
one cone. A fresh run begins at cycle 0. A checkpoint closes the current
map before publishing the particle state, so the next map starts at the
checkpoint cycle. A restart can use a different locality count. Preserve
the earlier shards and use the same observer time and Nside. For a run split
across different `run.finalTime` values, specify the eventual observation
time from the first invocation. Use a clean directory for each continuation
to avoid stale files from a previous trajectory. A restart alone contains
no emission history before its saved cycle.

For a modest map, this example combines one run directory and displays the
sky using NumPy, healpy and Matplotlib.

```python
from pathlib import Path
import healpy as hp
import matplotlib.pyplot as plt
import numpy as np

sky = None
for path in sorted(Path("sky").glob("lc.healpix.*.*")):
    if path.suffix in (".tmp", ".lock"):
        continue
    with path.open("rb") as f:
        nside, lo, hi = map(int, np.fromfile(f, dtype="=i4", count=3))
        if sky is None:
            sky = np.zeros(hp.nside2npix(nside))
        assert len(sky) == hp.nside2npix(nside)
        sky[lo:hi+1] += np.fromfile(f, dtype="=f4", count=hi+1-lo)
hp.mollview(sky, nest=True, title="Past light cone", unit="code mass / length²")
plt.show()
```

## Method and checks

The reference implementation is CosmicTiger's `src/particles/drift_cpu.cpp`,
`src/analysis/lightcone.cpp` and `cosmictiger/analysis/lightcone_map.hpp`.
[GADGET-4](https://wwwmpa.mpa-garching.mpg.de/gadget4/09_special_modules/)
interpolates crossings along particle trajectories. [SWIFT](https://swift.strw.leidenuniv.nl/docs/LightCones/algorithm_description.html)
selects periodic images and projects quantities into radial shells.
[Górski et al. (2005)](https://arxiv.org/abs/astro-ph/0409513) describe the
HEALPix projection and hierarchical pixel numbering.

Run `ctest --test-dir build -R Lightcone --output-on-failure` after building
`octoII` and `dark_matter_tests`. The CLI check reconstructs shell weights
by bisection from independently written particle snapshots. Configure
`OCTOII_AMR_LAUNCHER` to include the two-locality comparison.
