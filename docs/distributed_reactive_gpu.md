# Distributed Double_Det evolution

Use the [merger driver](../DWD_MERGER.md) with the James, Helmholtz and
aprox13 options enabled. Add `-DOCTOII_CUDA=ON` for device support.
Set `-DOCTOII_WITH_APEX=ON` with an APEX-enabled HPX build to collect
the action and phase labels below.

## Run a reduced case

Build `dwd_merger` and `dwd_hot`. Run from the source tree and choose a
fresh output directory. For example, on a machine with two assigned GPUs,
use the site's HPX launcher and its per-process GPU binding. An HPX MPI
parcelport installation can use a launcher such as

```sh
export OCTOII_CUDA=1 OCTOII_AMR_PROFILE=1
mpiexec -n 2 path/to/dwd_merger --hpx:localities=2 --hpx:threads=1 \
    --hpx:ini=hpx.parcel.bootstrap=mpi \
    --run.configFile=benchmark/dwd_merger/smoke.ini \
    --dwd.directory=smoke_pair
```

Bind each process to its assigned visible GPU before startup. Both processes
can share one visible card for a correctness check. Sharing divides its
memory and can add contention. HPX handles all locality communication.
The driver derives ownership from the HPX locality count. Use the `dwd.*`
options for resolution, regridding, stopping and restart. The generic
`--amr.distributed` switch is outside the merger's accepted option set.

The default `OCTOII_CUDA=0` uses the CPU. The `auto` setting applies each
kernel's existing work threshold, so small patches may stay on the host.
Use `1` to require device work. A missing device, failed CUDA API call or
unsupported guarded network is an error. Enabling this route leaves
the ideal-gas CUDA Euler integrator disabled for Helmholtz matter.

## What each owner does

The console creates or restores the synchronized DG state. It sends one
HPX action per remote owner per coarse interval, with a compact layout
and the owner's gas and isotope coefficients. Each owner advances through
both source halves and all fine RK steps before replying. The synchronized
mesh is still required on the console for the orbit update, tagging,
regridding, tracer history and checkpoint publication. Budget for that
mesh, the gravity hierarchy and the in-flight buffers there.

* The first kick uses the existing corrected acceleration and potential.
  After transport each remote owner returns just the density mean and three
  linear modes per cell. The console projects these onto one isolated
  hierarchy. The CUDA solver performs the grounded and screened multigrid
  passes. James boundary screening and the affine correction use the host.
  Owners receive the new force and potential for the second kick. These
  three logical payloads cost 12 doubles per remote cell per step.
* A synchronized sensor exchanges pressure and three velocity components in
  interface order. Both sides apply the same compression and pressure-jump
  tests, including coarse–fine subfaces. Shock-vetoed cells are omitted
  from both the burn batch and its writeback. Active cells share one bound
  across their quadrature nodes. Device retries start from the original
  composition and use the CPU energy and composition limits.
* RK volume-node closure sends density, specific internal energy, mean
  atomic mass and mean charge to the device and returns pressure and sound
  speed. The host handles flux assembly, pressure fallback, mortars and
  reflux. The existing species kernels handle patch volume and face work.
  Each locality caches one immutable Helmholtz table per device.
* The endpoint work halo includes the adjacent density alongside the
  midpoint potential. Each owner updates its own side of the mass flux.
  A thermal limiter that erases a density slope also changes the mass
  centroid. The synchronized field then recomputes the force correction
  using the same grid solution as before. This makes a rebuilt checkpoint
  field consistent with uninterrupted evolution.
* The owner replies carry heat, escaped mass, escaped energy and escaped
  angular momentum along with the updated modes. No mask or trial state
  survives a retry or repartition. Regridding occurs only after acceptance.

## Verification

The mixed-level test places 32 coarse and 256 fine cells on opposite
sides of a compressing jump. It compares each gas and isotope mode, the
three force components, potential, elapsed time, nuclear heat and boundary
integrals. Run it with a one- and two-locality HPX launcher, for example

```sh
python3 -B tests/check_dwd_distributed.py path/to/dwd_hot \
    --launcher "mpiexec -n 2" --cuda --apex --merger path/to/dwd_merger
```

A launcher wrapper may supply site-specific affinity, localities and
parcelport settings. Pass `--single` for a separate one-locality prefix.
Omit `--cuda` or `--apex` when that backend is unavailable. CMake's
`OCTOII_AMR_LAUNCHER` enables the two-locality CPU regression.
The test also tightens the heat limit to reject a trial, then repeats the
interval directly at the accepted step and compares both snapshots exactly.
The optional `--merger` case builds a small binary, writes a checkpoint
after the first cycle, and resumes it with each requested backend and
locality count. It checks the interrupted history prefix, tracer frames,
stellar diagnostics and conservation budgets. It uses a temporary directory.

`OCTOII_AMR_PROFILE=1` reports logical halo and field payloads and
completed GPU work per owner. Source counts include successfully processed
cold-screened points and any later discarded trials. Check the hot case's
nonzero nuclear heat independently. The console reports the Poisson work.
APEX records `octoII.actions.dwd_reactive_interval.us` only on a remote
owner. Neither the hot check nor the underresolved merger smoke run tests
ignition convergence or establishes whether this binary detonates.

## Prior work

[Castro](https://amrex-astro.github.io/Castro/about.html) combines AMR,
self-gravity, stellar equations of state and reaction networks with GPU
support. [Daiß et al.](https://arxiv.org/abs/2210.06438) aggregate fine
HPX tasks to improve GPU utilization in Octo-Tiger. The crossing-time
constraint follows the rationale of [Kushnir and Katz](https://arxiv.org/abs/1912.06151).
OctoII preserves its existing duration-shortening rule. The literature search found no close
precedent for this exact combination of DG mortars, owner-side source
limits and a synchronized James solve.
