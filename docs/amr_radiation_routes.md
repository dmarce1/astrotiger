# Fixed radiation meshes

These CPU runs use a single fixed 2:1 refinement level and synchronized steps.
Select `--amr.levels=1 --amr.ratio=2 --amr.subcycle=false --amr.regridInterval=0`.
On multiple HPX localities add `--amr.distributed=true`. For a single locality omit it.
Keep batching off, leave the mode empty and use the default ideal gas and gray opacities.
Checkpoint restart and periodic checkpoint output are unavailable. Leave the checkpoint
interval at its default or set it to zero. To run the original uniform problem, omit
the AMR flags.

The finite-volume runs use `--grid.order=1` and `--amr.partition=level`.
For patch layout omit `--amr.blockSize` (the internal width is four).
For octree layout select an even block size dividing the base width.

## Moving gray slab

Select `--run.problem=radiation_p1 --grid.cellsPerAxis=48 --run.finalTime=0.047`.
Use `--amr.threshold=0.1` with four-cell octree blocks or `--amr.threshold=0.5` on patches.
Use at most 16384 base cells with one level. An octree with zero levels
runs the unrefined finite-volume comparison. Only degree 1 of the `radiation_pN`
family supports AMR. Its gas exchanges both energy and momentum with radiation.
The Gaussian P1 pulse tests scattering instead. Uniform slabs keep their
third-order spatial default and allow other angular degrees.

## Optically thick diffusion

Select `--run.problem=radiation_diffusion --amr.partition=morton --amr.layout=patch`.
This case uses periodic third-order modal DG with IMEX scattering, a 16³ base grid,
four-cell patches and `--radiation.clightRsla=1`. Keep the default `hydro.integrator=rk`
and omit `amr.blockSize`. A positive threshold at or below one refines the first
patch into 8³ fine cells. Larger thresholds leave the mesh unrefined. The uniform
cosine test retains its original solver and backend selection.

## Radial dusty shell

Select `--run.problem=dusty_shell_m1 --grid.cellsPerAxis=24 --amr.threshold=0.35`.
The radial shell supports M1 through M3, with `dusty_shell` selecting M1.
Use 4 to 16384 base cells. For a short full-speed run, set
`--radiation.clightRsla=1 --run.finalTime=3.4e-7` in sound-crossing units.
Omitting the speed option preserves the reduced speed of the uniform problem.
A threshold of two leaves the mesh unrefined.

## Cartesian shells and blasts

Select `dusty_shell_3d_m1` or `radiating_blast_3d_m1`. Both support M1 through
M3 on 4 to 64 cells per axis. Omitting the moment suffix selects M1. The
Cartesian solver evolves all three axes. The dusty shell receives continuous
power. The blast begins with a thermal deposit and has no continuing source.

For a mixed mesh use `--amr.threshold=0.5 --radiation.clightRsla=1` with
`--amr.layout=octree --grid.cellsPerAxis=10 --amr.blockSize=2` or
`--amr.layout=patch --grid.cellsPerAxis=12`. Try `--run.finalTime=4e-6`
for the shell or `--run.finalTime=100` for the blast. Thresholds above one
leave the grid unrefined. The shell keeps its native reduced speed if the
speed option is omitted.
