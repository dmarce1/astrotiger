# Shadow hierarchy refinement

Use `--amr.shadow=true` to select a solution-based refinement indicator for
periodic modal ideal-gas Euler runs. For example, to follow both waves in
the periodic Sod problem with a two-cycle regrid interval, run

```sh
./build/octoII --run.problem=sod --grid.cellsPerAxis=48 \
  --amr.layout=octree --amr.levels=1 --amr.shadow=true \
  --amr.threshold=0.0005 --amr.regridInterval=2 \
  --run.finalTime=0.01 --output.enabled=false
```

Both patch and octree layouts work in two and three dimensions. Use
at least one refinement level and a positive regrid interval. For integer
`r = amr.ratio` (default 2), the base width must be divisible by `r` and
at least `2r`. Shadow patches retain their production owners, so their
production block size must be even, divisible by `r`, and divide the base
width. The default stays four when compatible. Otherwise the solver uses
the smallest even multiple of `r`. For instance, add
`--amr.ratio=3` to the example for a 16 × 16 shadow base and six-cell
production blocks. The ordinary finest-width limit still applies.
The option excludes WENO, species, reactions,
self-gravity and other physics drivers. Jump tagging remains the default.

A fresh shadow run refines the initial data by density and energy jumps
before the first output or timestep. It uses the default jump threshold
(0.08), stopping when the layout stabilizes or the requested number of
refinement passes is reached. The shadow threshold `--amr.threshold` applies
only at scheduled regrids. In the example above, the initial mesh uses 0.08
and subsequent shadow comparisons use 0.0005.

For jump-only runs, `--amr.threshold` continues to govern both startup and
later regrids. A restart retains its saved mesh and regrid phase. Set
`--amr.regridInterval=1` to compare with the shadow after one cycle.

## What the threshold measures

At the start of the last cycle before a scheduled regrid, the solver forms
a temporary hierarchy with the same physical patch boundaries and `r` times
the cell width on every level, including the base. It projects all
Legendre coefficients using the conservative child restriction and limits
higher modes for positivity. The shadow and the production mesh then use
the same hydro integrator, periodic interfaces and stepping policy. The
accepted production step determines the end time. The shadow takes as many
CFL-limited steps as necessary to reach it.

For each shadow cell and field $q$ (density or total energy), let $R q_h$
be the volume average of its $r^D$ production children. At the common
endpoint the indicator is

$$
e = \max_{q\in\{\rho,E\}}
\frac{|R q_h-q_{rh}|}{\max(R q_h,q_{rh})}.
$$

A tile refines when any cell reaches `amr.threshold`. At half the
threshold, it retains its present level. Weaker signals permit coarsening
subject to the existing buffer, balance and conservative remap checks.
The shadow contributes no fields back to the simulation. The indicator
depends on the accepted timestep, so a short final step may reduce it.

This follows the independent shadow hierarchy in
[Pretorius and Choptuik, Appendix B.1](https://arxiv.org/pdf/gr-qc/0508110#page=25).
[Puckett and Saltzman, p. 89](https://www.math.ucdavis.edu/~egp/PUBLICATIONS/JOURNAL_ARTICLES/APPEARED/1992/EGP-JSS-1992.pdf#page=6)
compare two fine steps with one coarse step at matched CFL. OctoII samples
one accepted synchronization cycle and uses the raw relative discrepancy.
The timestep ratio can vary and shocks can reduce the order of convergence.
The threshold therefore has no fixed conversion to a Richardson error
bound or to the jump threshold.

## Cost and restart

During a sample, the shadow adds one interior cell per $r^D$ production
cells in $D$ dimensions, plus stage storage, patch metadata and
halos. The solver releases this storage before remapping. Every shadow
patch stays with the production owner. Restriction and comparison are
local. HPX handles the shadow's own halo traffic and the owners return
compact tile IDs with the batch reply. Halo counters include both meshes.
`fine_steps` and `cell_updates` count accepted production work only.
For work comparisons, `amr::shadow::advance` also returns the number of
accepted shadow cell updates in `Sample::shadowUpdates`.

Checkpoints save the refinement choice. Resume with the same choice and
threshold. Older files without the shadow attribute use jump tagging.
The reader checks that all patch bounds align with groups of `r` cells
before replacing the live state. No shadow fields are needed across
restarts, output events or batch splits.

The `AmrShadow.*` unit tests cover the transfer, tagging and time evolution.
The `euler2_shadow_regrid` and `euler2_shadow_r3` cases in
[`check_hpx_patches.py`](../benchmark/check_hpx_patches.py) compare full
mixed-level checkpoints. Use `--restart` to repeat the comparison from a
saved state or `--batch-cycles=1` to split the distributed intervals.
