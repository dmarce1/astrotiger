# ROCKSTAR halo catalogues

Enable `--rockstar.enabled=true` on `dark_matter` (including `--run.mode=2lpt`)
or `cosmology_3d`. Analysis follows the particle CSV schedule, including
the initial or restarted state, intermediate `output.interval` snapshots,
and the final synchronized step. It defaults off. `output.enabled=false`
suppresses analysis and all catalogue output.

```sh
./build/octoII --hpx:threads=1 --run.problem=dark_matter --run.mode=2lpt \
  --grid.cellsPerAxis=32 --grid.boxLength=100 --initial.particleCount=32768 \
  --grid.scale.initial=0.02 --run.finalTime=4 --rockstar.enabled=true
```

This short example exercises the 2LPT output path. An early, nearly uniform
distribution will usually yield an empty catalogue. For build requirements
and simulation units see [2LPT initial conditions](BOLTZMANN.md).

## Physics

This CPU implementation adapts the snapshot finder in
CosmicTiger (source revision `62522bf3d`, `src/analysis/rockstar*.cpp`)
under the [Boost Software License](../LICENSE_1_0.txt). It follows
[Behroozi, Wechsler & Wu (2013), §§ III.1–III.5 and Appendix B](https://arxiv.org/html/1110.4372v3).

* Periodic spatial friends-of-friends (FOF) uses a strict link shorter
  than `rockstar.linkingLength` times the mean spacing $L/N^{1/3}$
  (default 0.28). Each particle is unwrapped relative to its linking
  neighbor. Only components with at least 20 particles proceed.
* The phase-space tree renormalizes positions and velocities in each
  component, refines using the 0.7 nearest-neighbor quantile down to ten
  particles, merges indistinguishable seeds (squared significance below
  200), and assigns the residual particles with the dynamical radius
  and velocity dispersion. The peak minimizes the estimated Poisson
  center uncertainty. The core velocity averages exclusive members
  inside $0.1 R_\mathrm{vir}$ with a nearest-member fallback.
* The nearest larger phase-space candidate defines the internal parent.
  Core history can preserve a host across an exchange in particle counts.
  The binding test freezes each source system before stripping, shares
  a potential and bulk velocity for mergers at or above 1:3, and can
  reconsider stripped particles in the enclosing system. Each retained
  halo needs at least ten bound particles and half its candidate count.
  Unresolved spherical-overdensity (SO) subhalos donate their exclusive
  particles to a retained ancestor.
* Binding uses the isolated specific potential
  $\Phi_i=-(Gm/a)\sum_{j\ne i}K(|x_i-x_j|)$ and peculiar kinetic
  energy relative to the system bulk. The Barnes–Hut opening criterion
  targets 4% monopole potential error. The compact degree-four Ferrers
  potential has support `rockstar.softening` in mean spacings
  (default 0.02815482685430301). For $u=(r/h)^2\le1$,
  $K=(35-35u+21u^2-5u^3)/(16h)$, with $1/r$ outside.
  This parameter only affects analysis. The production Poisson solve
  and particle evolution are unchanged.
* SO measurements use complete tied shells and the outermost qualifying
  shell. Host masses include internal descendants inside the aperture.
  A halo's host is the nearest halo in the same outer FOF group with
  greater virial mass and a virial radius strictly larger than the
  distance between their centers. A halo in another FOF group cannot
  be its host, even if its virial sphere encloses the center.
  The virial density follows
  [Bryan & Norman (1998), Eq. 6](https://arxiv.org/html/astro-ph/9710107v1)
  for flat nonnegative-Lambda or open zero-Lambda models. M200, M500 and
  M2500 then refer to critical density. Radiation and matter fractions
  below 0.1 extrapolate the fit. Other cosmologies use 200 times the mean
  matter density for the virial definition and the mean for all SO masses.
  As in CosmicTiger, the box mean number density is $N/L^3$. A prescribed
  background and an arbitrary particle mass need not be self-consistent.
* Standalone input is comoving position and canonical momentum $p=a v$.
  The coupled solver holds the epoch fixed, so the finder divides physical
  positions by `grid.scale.initial`, uses the stored peculiar velocities
  directly and rescales cold masses by $\Omega_m/\Omega_c$. The finder
  requires equal dark matter masses. Mesh gas does not participate in
  linking or unbinding. No separate gas or stellar aperture is measured.

## Files

For a particle file `<base>.<cycle>.csv` use the prefix
`<base>.rockstar.<cycle>`. Consume the catalogue only when its
`.complete` file exists. It gives the format version, scale factor,
box size, counts, link and support parameters and density conventions.
Empty catalogues have column headers and a completion file.

| Suffix | Contents |
| --- | --- |
| `.csv` | One row per halo, including subhalos. |
| `.members.csv` | Exclusive particle ID and halo ID pairs. Omitted particles have no bound assignment. |
| `.descendants.csv` | Previous halo ID, descendant ID, and exclusive overlap count. Largest overlap wins, with smaller ID breaking ties. Missing descendants have ID −1 and zero overlap. |
| `.complete` | Snapshot metadata published after the three CSVs close successfully. |

Particle IDs are the zero-based snapshot row IDs. Halo and FOF IDs are
the minimum particle IDs of the exclusive halo and spatial component,
respectively. `host=-1` denotes a distinct halo. The minimum ID can change
as membership changes. Use the descendant file to track successive outputs.
History belongs to the running simulation. A new process, including a
checkpoint restart, starts a fresh history at its first output. It never
loads unverified catalogues from the working directory.

The CSV uses double precision in OctoII code units. Positions and radii
are comoving, velocities are peculiar. The columns include the following.

| Fields | Convention |
| --- | --- |
| `n_exclusive,system` | Exclusive bound count before the virial cut and whether the internal candidate has children. |
| `time,a,z_snapshot` | Solver elapsed time, scale factor and $1/a-1$. |
| `x,y,z`, `vx,vy,vz`, `v*_bulk` | Wrapped peak, core and virial bulk velocity. |
| `mvir,rvir,m200,m500,m2500` | Inclusive SO measurements, in total matter units. |
| `vmax,rmax,rvmax,rs,rkly` | Peak circular speed, outermost measured radius inside the virial aperture, radius at peak speed, NFW and Klypin scale radii. Zero indicates an unresolved estimate. |
| `jx,jy,jz` | Physical angular momentum about the peak relative to bulk motion. |
| `kinetic,potential,energy,T_over_abs_U` | Final virial kinetic and pair potential energies, their sum, and $T/|U|$. |
| `lambda,lambda_B,xoff,voff,sigma_x,sigma_v,sigma_bulk` | Peebles and Bullock spin, position and velocity offsets and 3D RMS dispersions about the peak, core velocity and bulk velocity. |
| `b_a,c_a,ax,ay,az` and `*_500` | Exclusive shape ratios and major-axis vector at the virial and 500-density cuts. |

## Execution and limits

Local runs read particle storage directly. HPX runs reuse the existing
ordered output stream on the console and add no inter-locality messages.
When enabled, the console holds a compact six-double row per particle
during distributed analysis. The finder uses a cell list, per-particle
labels, and scratch for one spatial group at a time. It retains only
the previous catalogue and exclusive labels between outputs. Very large
runs must fit that working set on the console. The analysis uses CPU
code even when the evolution uses an accelerator. A single spatial group
and the number of halos each have a 32-bit indexing limit.

The [finder](../include/rockstar.hpp) can also analyze a caller's ordered
particle span or compact block without file I/O. The CSV format differs
from CosmicTiger's native binary records. Light-cone crossings are outside
the snapshot interface. SO masses are limited to the outer FOF candidate
set. Synthetic tests cover algorithmic cases and snapshot handling.
A cosmological mass-function or clustering comparison requires a resolved
simulation and a reference catalogue.

```sh
ctest --test-dir build --output-on-failure -R 'DarkMatter\.rockstar|Problems\.Rockstar'
```
