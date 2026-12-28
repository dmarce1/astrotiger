# DG M1 owner pilots

## Gaussian pulse

This is a private CPU test for `gaussian_pulse_m1`. It registers no public
driver. The production reference is `gaussian<RadiationState>` in
`src/radiation_run.cpp`. The default unit-periodic slab has 256 base cells, order
3 DG, zero initial flux and stationary scattering with extinction 5.
`RadiationState<double, 1>` stores flux before energy. There are six
coefficients per cell. This test uses unit light speed through t = 0.2.

[Rosdahl et al.](https://arxiv.org/abs/1304.7126) used M1 transport on AMR
with first-order Godunov updates. [DG-IMEX two-moment work](https://arxiv.org/abs/2309.04429)
couples a DG spatial discretization to implicit-explicit stages.
The pilot keeps `Scattering<3, 1>`, its four IMEX stages, the matched
Bernstein M1 cone limiter, Lobatto flux quadrature and the HLL solve.
The static mixed mesh refines [1/4, 3/4) by two. All leaves advance
synchronously. Each interior patch face carries one positive-x numerical
flux. A remote boundary exchanges one two-component endpoint trace in
each direction. Both owners solve the same oriented interface with the
centre-to-centre optical depth. Stage messages carry no volume modes or neighbor addresses. The geometry and placement must agree across participants.

The references are test-only. A serial owner covers the same leaves in
canonical order for bit comparisons. A separate `HyperSubgrid` runs the
original periodic discretization. On the uniform mesh this is the
original Gaussian M1 problem. On the mixed mesh the independent control
uses a piecewise affine coordinate map, advancing 384 computational cells
at the fine spacing and halving the transport increment for each physical
coarse cell. Scattering is applied in physical time. All faces are thin
in this case, so the HLL optical-depth correction is identically one.
The catalog's P1 telegraph comparison describes a different closure.

The tests check every accepted step, all modes, energy, signed flux,
reflection parity including odd Legendre modes, and the independent
[longitudinal pressure law](https://www.astro.umd.edu/sites/default/files/theses/people/2013Skinner.pdf#page=32).
They also minimize the quadratic polynomials
E and E ± F over each entire cell. The two-site run reverses owner labels
as a second check and exercises a failed one-sided initialization and
inconsistent step sizes.

## Static meshes on MrCharlie

We tested this pilot on 0534c80 using GCC 13.3 with contraction disabled
and one HPX worker per locality. The table gives maximum absolute differences over
initial conditions and every accepted step. The serial owner comparison
checks the bit patterns of all six coefficients. The mixed tests include
the natural 320/64 cell split and its reversal.

| Mesh | Steps | Bit mismatches | HyperSubgrid | Reflection | Energy |
| --- | ---: | ---: | ---: | ---: | ---: |
| Uniform 256 | 427 | 0 | 0 | 1.499e-15 | 4.441e-16 |
| Mixed 384 | 854 | 0 | 2.776e-15 | 2.276e-15 | 3.886e-16 |

The final two-owner sums, checked separately for both placements, cover
384 cells. The energy error was −1.388e-16 and the net flux was −1.55e-17.
The largest error in the independent angular pressure check was 1.665e-16.

Each mixed run has 3,416 stages. One coarse–fine face and the periodic
seam cross owners. At each stage, each owner sends two traces together
in a 32-byte buffer. Both owners together send 218,624 trace bytes in
6,832 nonempty peer buffers. The stepper calls 3,416 HPX exchanges and
5,124 four-double maximum reductions per locality for stage acceptance
and clock checks. These are logical counts. They exclude framework
overhead, initialization and test diagnostics including the separate
final owner budget. No wire measurement or speedup is claimed.

## Moving DG mesh

The moving case starts with a fine patch on [3/8, 5/8). Every 64 accepted
steps it compares absolute mean fluxes on the right half of the slab,
averaging siblings first. It rounds the peak position to the nearest
four base cells and mirrors a 32-base-cell band about the slab midpoint.
Both fine bands stay inside the domain. The central coarse strip uses
patches of at most 16 cells, so the natural load-balancing cut can move.
These are pilot choices for this symmetric pulse. All 320 active leaves
advance together. This is separate from the FV driver.

Following [Schaal et al.](https://arxiv.org/abs/1506.06140), the remap uses
the existing Legendre child expansion and mass-adjoint L² projection.
Coarsening happens at the donor and refinement at the destination. Each
peer sends just the overlapping rows it loses, batched in physical order.
Each transferred row contains all three modes of F and E, with no indices.
Equal-level transfers copy all six doubles. The receiver applies the
existing mean-preserving M1 limiter, consistent with the approach of
[Hunter et al.](https://arxiv.org/abs/2501.06388). One negative vote after
exchange discards the candidate everywhere. Retrying the remap preserves
the accepted transport step.

The independent moving control runs a mapped 320-cell `HyperSubgrid`.
It computes the peak separately and integrates the old polynomial against
each receiving Legendre mode using three-point Gauss quadrature over the
physical overlap. Three points integrate the degree-four products exactly
in exact arithmetic. The test compares the initial state, every accepted
step and every committed move. It also checks both means on each base
footprint across remaps.

A private HDF5 checkpoint stores the accepted clock, band geometry,
schema and 320 × 6 values in increasing physical order. The console
streams the rows in bounded batches and maps contiguous slabs to the
new owners. The two-locality test writes at step 704, rejects a copy
with a negative final energy mean and reloads the intact file with
reversed ownership. A separate one-locality test restarts that same file.
Both compare every mode against uninterrupted serial evolution through
step 854, including subsequent regridding.

### Moving case on MrCharlie

All three CTests passed twice on base `0c7e0cf` with this private target.
The 31 sorted diagnostic rows agreed exactly. The one- and two-locality
runs each checked 274,880 leaf states through t = 0.2. Each state has
six coefficients. Both runs made four mesh changes, refined 32 parent
footprints and coarsened 32. The natural two-owner partition migrated
64 leaves without changing their level. The veto and retry of the first
move contributed to traffic but counted as one committed change.

| Check | Maximum absolute error or count |
| --- | ---: |
| Serial owner bit mismatches | 0 |
| Full-cell cone violations | 0 |
| Independent moving grid | 2.665e-15 |
| Base-cell mean change across remaps | 1.388e-17 |
| Reflection parity | 2.442e-15 |
| Energy | 1.074e-14 |
| Signed flux | 3.157e-17 |
| Pressure law | 1.665e-16 |
| Restart bit mismatches per 48,320 leaf states | 0 |

The two owners together sent 5,952 bytes in five nonempty remap buffers,
including the veto. Each joined five remap exchanges and 33 maximum
reductions for peak selection and acceptance. Across both owners, the
3,416 transport stages sent 218,624 trace bytes in 6,832 buffers. Per
owner, 2,816 traces crossed a coarse–fine cut. These logical counts
exclude HPX framing, file I/O and test diagnostics. The pilot covers a
periodic 1D slab with one dyadic refinement level. Public DG dispatch,
subcycling and other closures remain outside its scope.

## Asymmetric DG refinement

`MovingPulse::adaptive` accepts a pulse profile and a positive threshold.
The test uses three Gaussian peaks of heights 1, 0.65 and 0.35 at
x = 0.055, 0.41 and 0.73. The first pulse crosses the periodic seam.
The initial 256-cell line advances with the fine time step from the
outset. Every 64 accepted steps, neighboring energy means drive the
same unit-height jump criterion as `Radiation::adapt` for a Gaussian slab.
A coarse leaf tags at 0.008. A fine leaf retains refinement at 0.004.
These thresholds are test inputs. [RAMSES-RT](https://arxiv.org/abs/1304.7126)
also uses radiation gradients for adaptive refinement.

At a remote face the two owners exchange one scalar mean each. Each
owner marks its own four-base-cell tiles and includes one adjacent tile
at each end, with periodic wrap. At the fine time step a signal travels
up to 3.84 base cells between decisions. At width 256, one HPX bitwise OR
combines 64 tag bits. Adjacent tiles at the same level form patches
of at most 32 leaves. The number, positions and shapes of fine bands
are unrestricted within this one-level tile geometry. The periodic
seam is treated like an internal face. The existing partitioner chooses
new cuts and the DG remap transfers only rows changing owners.
If all cuts are unchanged, the remap skips the payload exchange.

Following the processor-independent restart principle described in the
[FLASH user guide, §9.9](https://flash.rochester.edu/site/flashcode/user_support/flash_ug_devel.pdf#page=201),
HDF5 stores the geometry and all six coefficients in physical order.
The tagged header adds the threshold and exact tile mask. Complement
words detect a changed mask even when the number of fine cells is
unchanged. They provide a consistency check for this metadata only. Both formats
now stream at most 64 rows (3,072 bytes of mode payload) per exchange
with the console. Neither driver nor restart collects a full grid.
Only the tests maintain full reference solutions.

The test rebuilds tags from a separate periodic scan of the serial
leaves. It compares bit patterns to the serial adaptive run and checks
the cone on entire cells. A separate, uniformly fine 512-cell
`HyperSubgrid` evolves the same initial data. For coarse comparisons,
three-point Gauss integration projects both reference siblings onto
the parent. The reported errors are the maximum over sampled times of
the volume-weighted absolute difference of each mode. The grids have
different truncation errors.

A second `HyperSubgrid` reproduces the variable layout with the same
inverse-Jacobian scaling and independent overlap quadrature as the
symmetric test. It fills two periodic ghost cells before the transport
residual on partially filled grids, following the periodic boundary
treatment in [Clawpack](https://www.clawpack.org/v5.5.x/amr_algorithm.html).
Any remaining unused capacity is inert. For the resolution comparison,
we project the uniform 512-cell and adaptive solutions onto the same
256 base footprints and compare their means to a separate 256-cell run.

### Choice of refinement threshold

The preliminary threshold 0.012 without a buffer gave a peak mode
error of 1.1566e-4. Adding one tile of buffer reduced that to
2.0152e-5, still above the 1e-5 target. Of the buffered thresholds tested
(0.012, 0.008, 0.006, 0.004, 0.002), 0.008 met the target with the
smallest peak leaf count. This choice applies to the three-peak test only.

| Maximum L¹ error against the fine control | Flux | Energy |
| --- | ---: | ---: |
| Fixed base means | 4.2272e-5 | 1.3955e-4 |
| Adaptive base means | 1.6594e-7 | 7.4435e-7 |
| Leaf constant mode | 3.6577e-7 | 1.5276e-6 |
| Leaf linear mode | 8.2821e-7 | 3.5969e-6 |
| Leaf quadratic mode | 1.0264e-6 | 3.7157e-6 |

### Asymmetric validation on MrCharlie

With the focused target based on `9337c2b`, all four CTests passed twice
and the 53 sorted diagnostic rows were identical. The changing mesh
matched the independent mapped solution within 5.0376e-15. The maximum
energy error was 4.4409e-16 and the maximum change in either base-cell
mean across a remap was 8.6736e-19. There were no cone violations or
serial bit mismatches. Every leaf check covers all six coefficients.

| Quantity | Two owners | Restart on three owners |
| --- | ---: | ---: |
| Step interval | 0–854 | 384–854 |
| Leaf checks | 360,656 | 190,096 |
| Leaves after mesh changes | 352–480 | 352–440 |
| Maximum separate fine bands | 4 | 3 |
| Committed changes | 13 | 7 |
| Refined / coarsened parents | 284 / 188 | 40 / 116 |
| Unchanged-level leaves migrated | 96 | 48 |
| Remote coarse–fine traces | 3,248 | 5,472 |
| Tag mean bytes / buffers | 448 / 28 | 336 / 42 |
| Remap bytes / buffers | 5,760 / 9 | 3,648 / 8 |
| Stage trace bytes / buffers | 218,624 / 6,832 | 180,480 / 11,280 |
| Checkpoint bytes / buffers | 10,560 / 4 sent to console | 13,056 / 6 sent by console |

These logical payload totals exclude self copies, collective reductions
and test diagnostics. The checkpoint took seven batches each way.
The first receiving owner vetoed the two-owner remap after unpacking,
then retried from the same state. Counts include the failed transfer.
Tests also reject inconsistent thresholds and placements, negative
tail energy, and a swap of one coarse and one fine tile in the saved
mask that preserves the row count.

## Configurable asymmetric meshes

Pass the base width as the fourth argument to
`MovingPulse::adaptive(profile, threshold, placement, width)` and to
`PulseCheckpoint::load(path, placement, traffic, width)`. Both default to
256. This pilot uses one factor-two refinement and the existing hierarchy
limit of 32,768 fine cells. The mirrored profile keeps its original grid.

As in [RAMSES](https://ramses-organisation.readthedocs.io/en/latest/dev_docs/lecture/refinement.html),
extend the flagged region by a physical buffer. A partial last tile may
require the buffer to reach through it and past the periodic seam.
The mask uses one bit per four base cells, rounding up the last tile.
[Lu et al.](https://www.mcs.anl.gov/papers/P5226-1114.pdf#page=2) used
bitmaps to reduce distributed graph traffic. Here one HPX bitwise OR
combines the packed tile words. Each owner contributes
`8 * ceil(width / 256)` bytes per decision. `RemapTraffic::tagBytes`
counts logical contributions to this collective, including retries.
The actual network traffic depends on HPX. Read the packed result with
`tileWords()`. The original `mask()` accessor rejects multiword masks.

At width 256, checkpoints retain both original formats. Other widths
use `gaussian_pulse_m1_dg_tiles_v2`, a ten-value header plus a
`refined_tiles` dataset of 64-bit words and their complements. With
the hierarchy limit, the dataset takes at most 1,024 bytes. Mode
payloads still stream through the console in batches of at most 64 rows.
The owners agree on width and placement before reading. Tests reject
a 304-cell file requested as 303 cells and nonzero padding with an
otherwise matching complement. Both preserve the dataset dimensions.
Two restored clocks also test refusal before any stage when a positive
step would leave the timestamp unchanged or advance beyond the last
restartable cycle. All saved modes and the clock must remain unchanged.

### Wider pulse on MrCharlie

The three-peak case uses 304 base cells, 76 tiles and two words.
The coarse jump input is 0.006 for the smaller cell-to-cell differences
at this resolution. The fine threshold is 0.003. We kept the same
accuracy limits and compared to independent 304- and 608-cell controls
and a mapped solution. The largest mapped discrepancy was 4.205e-15.
Peak energy drift was 7.7716e-16 and the largest change in a base
mean across a remap was 2.7756e-17.

| Maximum L¹ error against 608 cells | Flux | Energy |
| --- | ---: | ---: |
| Fixed base means | 4.1248e-5 | 1.1081e-4 |
| Adaptive base means | 8.7104e-8 | 4.211e-7 |
| Leaf constant mode | 1.7951e-7 | 7.3049e-7 |
| Leaf linear mode | 3.9966e-7 | 1.7092e-6 |
| Leaf quadratic mode | 6.1367e-7 | 1.8955e-6 |

| Quantity | Two owners | Restart on three owners |
| --- | ---: | ---: |
| Step interval | 0–1,014 | 384–1,014 |
| Leaf checks | 515,240 | 312,960 |
| Leaves after mesh changes | 424–572 | 424–556 |
| Committed changes | 15 | 9 |
| Refined / coarsened parents | 336 / 216 | 56 / 204 |
| Unchanged-level leaves migrated | 136 | 88 |
| Remote coarse–fine traces | 2,560 | 5,472 |
| Collective tag input bytes per owner | 256 | 144 |
| Tag mean bytes / buffers | 512 / 32 | 432 / 54 |
| Remap bytes / buffers | 8,640 / 13 | 5,760 / 11 |
| Stage trace bytes / buffers | 259,584 / 8,112 | 241,920 / 15,120 |
| Checkpoint bytes / buffers | 14,400 / 5 | 19,008 / 8 |

The checkpoint took nine batches in each direction. The two-owner
counts include a veto after receiving remote modes and a successful
retry. Both runs matched the uninterrupted serial solution bit for bit
with no violations of the polynomial cone.

The three peaks put both ends of the periodic slab at the same level.
Separate 257- and 513-cell tests place a narrow pulse 15 cells from
the left boundary and use a jump threshold of 0.004. Each end owner
sent 12 traces across the mixed periodic seam in three steps. Moving
the initial peak to seven cells from the right boundary also exercised
refinement of the one-cell tail. Independent single-tag scans check
buffering and wrap through the maximum width of 16,384 base cells.

On MrCharlie, the focused build based on `cf0e788` passed all four
tests twice, with identical results for 97 sorted diagnostic rows.

## Thick 3D cosine mode

The separate `Diffusion.*` tests reproduce the physical setup of
`problems::runDiffusion` in `src/radiation_run.cpp`. This private pilot
uses the periodic unit cube, the default light speed ratio of one and
physical time through 0.05. It rejects other speed ratios. The named
uniform grid is 16³, with optical depth 10,000 per base cell and
extinction χ = 160,000. The resolution study holds χ fixed. The initial
energy is 1 + 0.1 cos φ and each flux component is 0.1 k sin φ / (3χ),
where k = 2π and φ = k(x + y + z). Both paths call
`problems::diffusion::initialize` and `Scattering<3,3>`. The independent
uniform `HyperSubgrid` check compares all 40 coefficients per cell after
initialization and every accepted step.

The spatial operator uses total degree two, Lobatto volume and face
quadrature, and the existing thick HLL flux with centre-to-centre optical
depth. [Bloch et al.](https://arxiv.org/abs/2011.13926) treat the
optically thick M1 limit with finite volumes.
[DG-IMEX two-moment calculations](https://arxiv.org/abs/2309.04429)
also separate explicit transport and implicit collisions. This test
keeps the native four-stage method. A stage outside the interior of
the Bernstein realizability cone fails collectively before transport.

Each patch spans 4³ base cells. One prescribed patch contains 8³ fine
cells. At width 16, the other 63 retain their 4³ coarse cells. All axes participate
in the flux solve. Each owner sends its 24 face coefficients once per
remote face and stage, grouped by peer. On refinement boundaries, one
coarse trace supplies the four fine subfaces. Following
[Schaal et al.](https://arxiv.org/abs/1506.06140), the fine-side
integration and the coarse-side mass adjoint account for the face area
exactly once. Each owner recomputes the same oriented flux.

The schedule moves the refined patch from the low corner to the high
corner after step 6, then back after step 12. This prescribed change
tests both projections and migration. It does not model a moving peak.
The Morton partition is recomputed after each move. Only patches
changing owner transfer volume coefficients. The sender coarsens and
the receiver refines when needed. A rejected move discards the trial
field everywhere and the next attempt starts from the same modes.

A two-locality run saves step 9 to HDF5. The reader repartitions the
physical patches on three localities. No runtime owner labels are
stored. The header records the unit speed, order, opacity, grid and
accepted clock. A redundant patch index checks the location of the
refined volume. Each transfer contains up to 512 rows, or 163,840 bytes
of coefficients. This is a bound on logical row data per batch.
HPX framing, HDF5 metadata and allocator overhead are excluded.

### Diffusion diagnostics

The continuum diffusion limit predicts decay rate k²/χ and a flux
amplitude k/(3χ) times the energy amplitude for each component.
We project the cell means onto the cosine and sine as in
`benchmark/radiation_diffusion.cpp`. On a mixed mesh the volume weights
are the actual cell volumes. Decay is measured only between states on
the same grid. The reference is the diffusion limit of M1 at large χ.
The separate full-field check directly evaluates all ten Legendre modes,
including xy, xz and yz, at six Gauss points per axis. It integrates
the squared error against the decaying wave over physical volume.
Flux errors are scaled by 3χ/k.

### MrCharlie checks for the 3D case

Directly integrating the initial profile on each leaf gave a total
energy error of 4.35469e-12. A separate product of one-dimensional
Gauss sums over the refined corner predicts a shift of 4.35462e-12
before the first step. The solver now projects each base cell as in
the named uniform run, then splits the initial refined patch with the
conservative DG transfer. The initial error dropped to 1.01e-17 and
the peak error over all 18 steps was 8.41e-17 or less. The absolute
energy tolerance stayed at 5e-13. The largest change in any of the
four parent means across either move was 2.23e-16 or less.

On the unrefined 16³ run the maximum coefficient discrepancy with the
native solver was 4.45e-16 or less. Each row below reaches t = 0.05
with a shortened final step. Decay ratios are relative to k²/χ.
The later interval starts after step 1. The last column shows the
maximum scaled L² error over the three flux components.

| Mesh | Steps | First decay ratio | Later decay ratio | Energy L² | Scaled flux L² |
| --- | ---: | ---: | ---: | ---: | ---: |
| 8³ | 5 | 1.00452125 | 1.00451960 | 1.18775e-3 | 4.58720e-3 |
| 12³ | 7 | 1.00094350 | 1.00094236 | 3.59884e-4 | 2.16479e-3 |
| 16³ | 9 | 1.00030430 | 1.00030349 | 1.53019e-4 | 1.24526e-3 |

Halving all 18 mixed-grid steps, including the final shortened one,
kept the moves at the same physical times. Across all final modes the
largest absolute changes were 1.60e-12 for energy and 2.26e-5 for
scaled flux. This is a step sensitivity check at fixed spatial resolution.

On the moving grid, the first ratio was 1.00016329 and the maximum
subsequent single-step ratio error was 1.633e-4. The largest relative
flux amplitude error was 6.724e-5. Full-field errors at the end were
1.53017e-4 for energy and 1.27993e-3 for scaled flux. These are
separate diagnostics. A small error in a single Fourier projection
does not establish full-field convergence.

| Moving case | Two localities | Restart on three |
| --- | ---: | ---: |
| Steps | 0–18 | 9–18 |
| Bitwise leaf comparisons with serial evolution | 86,336 | 45,440 |
| Committed moves / vetoes | 2 / 1 | 1 / 1 |
| Parents refined / coarsened | 128 / 128 | 64 / 64 |
| Unchanged-level leaves migrated | 896 | 896 |
| Remote mixed subfaces counted at both ends | 9,216 | 9,216 |
| Stage bytes / peer buffers | 18,358,272 / 144 | 15,704,064 / 216 |
| Migration bytes / peer buffers | 430,080 / 3 | 573,440 / 4 |
| Checkpoint bytes / peer buffers | 716,800 / 9 | 962,560 / 11 |

Every local coefficient matched the uninterrupted serial run bitwise.
Communication totals sum the logical numeric payloads sent by owners,
including failed moves. Each owner independently reconstructs the
expected numbers from its patch neighbors, partition cuts and checkpoint
batches in the test. The tests reject mismatched widths, an altered
patch index and negative energy in the last remote checkpoint row.
They also check for unchanged accepted fields after an invalid time
step, inconsistent regrid, or one-sided veto.

On MrCharlie, the focused build based on `1b750ac` passed all seven
tests. The three diffusion tests passed again with the same 20 sorted
diagnostic rows.

## Reproduce

Use an HPX installation with the MPI parcelport enabled and TCP disabled.
Set `HPX_DIR` and supply two- and three-locality HPX launchers with one
worker per process. Each process must have its assigned CPU mask.

```sh
cmake -S benchmark/amr_radiation_moments -B "$build" \
  -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_FLAGS_RELEASE="-O2 -DNDEBUG -march=native" \
  -DHPX_DIR="$HPX_DIR" \
  -DOCTOII_AMR_LAUNCHER="$launcher" -DOCTOII_AMR_THREE="$three"
cmake --build "$build" --target check_amr_moment_owners check_amr_moment_diffusion
ctest --test-dir "$build" -V --no-tests=error -R '^(Moments|Diffusion)[.]'
```
