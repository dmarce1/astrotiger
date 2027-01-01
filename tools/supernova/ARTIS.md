# From homologous shells to ARTIS

[Kromer & Sim (2009), §§2–3](https://arxiv.org/pdf/0906.3152) propagate
energy packets in homologous ejecta, following gamma deposition, thermal
reprocessing and line interactions to escape. [Pakmor et al. (2012),
§§3–4](https://arxiv.org/pdf/1201.5123#page=3) combine tracer yields and the
three-dimensional density field at about 100 s to predict angle-dependent
light curves and spectra. This interface uses the spherical option of
[ARTIS v2026.11.9](https://github.com/artis-mcrt/artis/releases/tag/v2026.11.9).
Spherical averaging loses viewing angles, clumping and correlations within
each shell. The handoff is two files. OctoII runs no external solver.

## Export a snapshot

Use the [sn160 environment](NETWORK.md) from the repository root. After
checking for homologous expansion and separating bound material, supply the
age in **days since explosion** and the composition at that age.

```python
from tools.supernova.artis import export

export("model", edges, masses, isotopes, day=age_seconds / 86400)
```

The new directory holds [the two ARTIS inputs](https://github.com/artis-mcrt/artis/blob/v2026.11.9/docs/inputfiles.md#modeltxt).

* `model.txt` gives the number of shells, age, column names and one row per
  shell. With edges in cm/s beginning at zero, the outer velocity becomes
  km/s. For mass in g, the density is
  `3 M / (4 π t³ (v_outer³ − v_inner³))` with t in seconds. The file gives
  log₁₀ of this cgs density and −99 for a vacuum shell. The exporter
  checks the velocities after converting back from km/s. Like the
  [ARTIS volume calculation](https://github.com/artis-mcrt/artis/blob/v2026.11.9/grid.cc#L994-L998),
  it subtracts the rounded velocity cubes for this check. If the implied
  mass differs from the input by more than 10⁻⁹ in relative terms, export
  stops before writing any files. Use wider velocity bins in that case.
  The 10⁻⁹ check covers the velocity conversion and volume calculation.
  [ARTIS stores the starting density in single precision](https://github.com/artis-mcrt/artis/blob/v2026.11.9/grid.cc#L2076-L2083)
  after diluting the snapshot density by the cube of the ratio of snapshot
  age to start time. The exporter rejects any occupied shell whose density
  would round to zero even at the snapshot age. A later start can still
  empty a tenuous shell. Check the imported mass at the actual start time.
* Each isotope dictionary gives grams under lowercase sn160 names. The
  exporter divides by the total represented nuclear mass. It writes
  `X_Ni56`, `X_Co56`, `X_Fe52`, `X_Cr48` and named columns for all other
  populated nuclides. Here `X_Fegroup` is the sum for Ti through Ni,
  Z = 22–28. `abundances.txt` repeats the same zero-based shell IDs and
  gives elemental fractions in order from hydrogen, including the mass
  of every isotope already in `model.txt`.
* Both files retain vacuum rows. The exporter rejects inconsistent masses,
  unknown isotopes, existing directories and free neutron fractions above
  10⁻¹² in any shell. Smaller positive neutron residues trigger a warning
  and normalization over charged nuclei because elemental columns start at
  Z = 1. The shell masses remain unchanged.

[ARTIS's decay solver](https://github.com/artis-mcrt/artis/blob/v2026.11.9/decay.cc#L978-L1005)
treats a supplied nuclide absent from its decay data as stable. Review the
important chains before interpreting a run. Its clock starts at the model
age. In a strong-reaction-only replay, treating the abundances at freeze-out
as the initial ARTIS abundances neglects decays up to that age. Revisit
short-lived species and any earlier heating for later snapshots. There is
no initial trapped energy column or second injection of OctoII's decay
power. The supplied age must precede or equal the first ARTIS timestep.

## Check the handoff

With `OCTOII_MICROPHYSICS` set, run the checks and optionally write a fresh
example for an external run.

```sh
export TMPDIR=/var/tmp OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -B tests/check_supernova_artis.py
run=$(mktemp -d /var/tmp/octoii_artis.XXXXXXXX)
python3 -B tests/check_supernova_artis.py --write-reference "$run/model"
cd "$run/model"
```

The test reproduces the [ARTIS tutorial, §2](https://github.com/artis-mcrt/artis/blob/v2026.11.9/docs/ownmodel.md#2-write-the-model-files).
Its 20 shells at one day extend to 15,000 km/s, with a 3,000 km/s
exponential scale and 70% Ni-56 out to 6,000 km/s. It uses the tutorial
solar mass of 1.989 × 10³³ g. An independent reader reconstructs shell
volumes and inventories from the text and checks 1.000 M☉ total and
0.260 M☉ Ni-56 to the published precision. Other cases check isotope
and element columns, empty shells and rejected inputs. These checks
validate the file conversion only. The external solver and any synthetic
line spectra remain unverified.

## Optional external calculation

Use a separate, authorized environment with a local single-process ARTIS
installation or its [build prerequisites](https://github.com/artis-mcrt/artis/blob/v2026.11.9/docs/installation.md)
including GCC 14 or newer, an upstream-compatible Open MPI installation
with singleton support, libzstd development files, zstd, Make, Git, curl,
sed, tar and xz. The following recipe
starts in the new example directory above. It uses the classic preset,
10⁵ packets, the template seed 1281360349, 20 timesteps over days 2–30
and the first three steps in LTE with a grey optical depth threshold of 3.

```sh
git clone --branch v2026.11.9 --depth 1 https://github.com/artis-mcrt/artis.git artis
curl -fLO https://github.com/artis-mcrt/artis/releases/download/v2026.5.15/atomicdata_feconi.tar.xz
tar -xf atomicdata_feconi.tar.xz
sed 's/NUM_PACKETS = 5e8/NUM_PACKETS = 1e5/' artis/artisoptions_classic.h > artis/artisoptions.h
sed -e '2s/^30 /20 /' -e '3s/^000 030 /000 020 /' -e '4s/^3 8 /2 30 /' \
    -e '19s/^5 /3 /' -e '20s/^3.0 999 /3.0 3 /' artis/scripts/input-template.txt > input.txt
make -C artis -j1 REPRODUCIBLE=ON ZSTD=ON sn3d
artis/sn3d -c
```

Require `input check: complete` and inspect `inputcheck/output_0-0.txt`
for missing ions, dropped cells and the mass budgets. Then run
`artis/sn3d` in that directory. Require completion of timestep 19 in
`output_0-0.txt`. In the [output files](https://github.com/artis-mcrt/artis/blob/v2026.11.9/docs/outputfiles.md#the-spectra),
use `zstdcat light_curve.out.zst` to read the escaped rest-frame
luminosity in solar units in column 2, distinct from deposition in
`deposition.out.zst`. In `zstdcat spec.out.zst` the
header gives observer times in days. Each subsequent row gives frequency
in Hz followed by flux densities in erg s⁻¹ cm⁻² Hz⁻¹ at 1 Mpc.

The tutorial database covers only Fe, Co and Ni. For merger ejecta,
replace it with [atomic data](https://github.com/artis-mcrt/artis/blob/v2026.11.9/docs/data.md)
for the relevant elements and ion stages. ARTIS can empty an occupied
shell if none of its elements has ions in that database. Repeat with
finer shells, timesteps and more packets to check spectral convergence.
