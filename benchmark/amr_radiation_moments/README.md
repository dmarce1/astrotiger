# M1, M2 and M3 owner checks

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

### Reusing the M1 pressure calculation in a volume step

The three fluxes at a Lobatto point use the same scaled norm. The diffusion
owner now computes its scale, pressure denominator and diagonal term once
per point. The face solve, directional accumulation order and divisors
are unchanged. This follows the loop-invariant code motion discussed for
finite element kernels by [Luporini et al., §3.2](https://arxiv.org/pdf/1407.0904#page=7).
The extra 64 triples take 1,536 bytes per worker for a single element.
GCC's largest reported `interiors` frame rose from 6,816 to 8,320 bytes.
The change adds no heap allocation, persistent state or wire fields.

Against `cbdc4d0a`, time and all 40 coefficients per leaf matched byte
for byte after every step of the three runs below, including each remap.
The two 47,022,400-byte records had SHA-256
`d077f57e389c2f7ef2e49262a2fe6d68c6673cff1edcded42803fa3f2b6c9cea`.
Both builds passed the one-, two- and three-locality HPX checks. The
step-9 restart from two localities onto three, collective veto, retry
and traffic counts reproduced the table above. The new directional test
also compares signed zeros, streaming and energies from 2⁻¹⁰³⁰ to 2¹⁰¹⁴
against the original scalar expression.

The [paired measurements](diffusion_steps.csv) used CPU 2 on shared
MrCharlie with sibling 26 reserved, GCC 13, `-O3 -DNDEBUG -march=native`
and `-fno-fast-math -ffp-contract=off -fstack-usage`. Each fresh serial process
started `DiffusionCube::start(width, focus, true)` for each row in order,
using focus 0 on mixed grids and −1 on the uniform grid. It summed
steady-clock time inside `step(min(maxStep(), .05 - time()))` through
physical time 0.05. Mixed grids moved the refined patch to the last patch
after step 6 and back to the first after step 12. Only the complete step
calls were timed. Initialization, regrids, I/O and distributed execution
are outside these measurements.

One warmup pair preceded 16 alternating pairs. Times are medians in ms
for the indicated number of steps. Ratios are medians of paired baseline
time divided by reuse time. The next two columns split by execution order.
Peak RSS covers all three cases in a process and reached 28564 KiB for
the baseline and 28656 KiB for reuse.

| Case | Steps | Baseline ms | Reuse ms | Ratio | Baseline first | Reuse first | Reuse wins |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| dg12_1 | 13 | 1346.70 | 1173.24 | 1.1497 | 1.1506 | 1.1497 | 16/16 |
| dg16_0 | 9 | 1760.36 | 1520.34 | 1.1574 | 1.1574 | 1.1567 | 16/16 |
| dg16_1 | 18 | 3918.14 | 3400.52 | 1.1524 | 1.1514 | 1.1531 | 16/16 |

Here `dgW_0` denotes the uniform grid at width W and `dgW_1` the mixed grid.

## Periodic Cartesian FV1 M1

The focused `VolumeM1` tests cover `radiation_front_3d_m1` and
`gaussian_pulse_3d_m1`. These use the native finite-volume solver's
state order (E, Hx, Hy, Hz), cell averages and unit-periodic box.
The front streams in vacuum with a nonzero x flux. Its hot energy
uses the radiation constant in local code units. The initially stationary
pulse scatters at extinction 5. Both have zero gas fields.

[RAMSES-RT](https://arxiv.org/pdf/1304.7126#page=8) discusses GLF
transport with the M1 closure. [Clawpack's AMR algorithm](https://www.clawpack.org/v5.5.x/amr_algorithm.html)
describes using the fine-grid flux integral on the coarse side of a
refinement interface. Here both levels step together. At a coarse/fine
face, the four oriented fine subfaces enter the coarse update with
one-quarter weight each. Every update uses its own physical cell width.
Subtracting each cell's physical flux on all its outward faces leaves
the sum unchanged and cancels equal states exactly. The native isotropic
jump correction uses the distance between centers times the extinction
and the native donating half-state test. Scattering follows transport.
For ratio r = c / c_hat the physical step limit is 0.8 r h_min / 3.
The scattering depth is dt times the extinction divided by r.

This CPU path uses a fixed ratio-two hierarchy with one allowed fine
level. A jump in adjacent initial x energies at least `amr.threshold`
times the peak tags both tiles, including across the periodic seam.
The existing patch or octree builder determines the actual leaves.
The focused mixed cases use 24 base cells per axis, block size 2 and
threshold 0.08. Each runs 11 steps to t = 0.06 at r = 1 and compares
output to t = 0.12 at r = 2. A 32-cell octree put all coarse/fine
subfaces on the same owner as their neighbor in the two-owner test.
That case alone could not verify remote coarse/fine transport.
There is no regridding, subcycling, migration or checkpoint support here.

The solver advances all three directions on owner-local volumes. A peer
packet holds four doubles per distinct donor cell. The final CSV and
sections use averages on the base mesh. At each requested output, each
owner checks transverse symmetry and supplies one (E, Hx) pair per occupied
(level, x) plane. The root checks cross-owner copies and combines the
two x children of each refined base cell. The final packet from each
non-root owner also holds six diagnostic counts. No global leaf field
is assembled by the solver. The tests alone keep a full serial reference.
`remote_mixed` counts unique subfaces across levels and owners.
`active_mixed` counts their unequal-state evaluations across steps.
Byte counts sum the logical double payloads and packet counts count
nonempty peer buffers. They exclude reductions, HPX framing and routing.

For both problems the tests compare all four components at every step
to the original uniform transport and scattering code, including
nonplanar perturbations. A width-four Gaussian activates the thick-cell
correction. Mixed cases require bitwise agreement with all accepted
serial leaf values, transverse symmetry, the flux cone, energy and
signed momentum balance, and independently counted donor traffic.
In a separate nonplanar test all faces are optically thin. It compares
a mixed step against the native uniform solver at twice the resolution,
copying each coarse state to its eight children before the step and
averaging their results afterward. The internal child fluxes cancel
and the constant linear scattering factor commutes with the average.
The tests also exercise inconsistent setup and times, a local
initialization error, a rejected trial and an output exception, followed
by successful reuse. These checks cover solver decisions after working
collectives and assume functioning HPX communication and allocation.

### MrCharlie results

With the focused Release flags below and one HPX worker per site, all
three `VolumeM1` tests passed. The largest uniform difference normalized
by peak magnitude was 1.17e-15. The nonplanar mixed step differed from
the restricted native step by at most 8.89e-16 in absolute units.
The largest mixed energy or momentum residual relative to initial
energy was 5.69e-16.

The following counts cover the 11 accepted steps at r = 2, without
the separate injected rejection. Each row had 22 halo packets on two
sites or 66 on three sites. Reports at steps 0, 5, 10 and 11 sent 4 or
8 additional packets respectively.

| Problem | Layout | Sites | Remote coarse/fine subfaces | Unequal evaluations | Halo bytes | Report bytes |
|---|---|---:|---:|---:|---:|---:|
| Front | patch | 2 | 2304 | 6912 | 1419264 | 176 |
| Front | octree | 2 | 256 | 1792 | 2287296 | 2096 |
| Pulse | patch | 2 | 2304 | 25344 | 1419264 | 432 |
| Pulse | octree | 2 | 256 | 2816 | 2416832 | 2096 |
| Front | patch | 3 | 4608 | 13824 | 2433024 | 2784 |
| Front | octree | 3 | 560 | 3920 | 3003616 | 4192 |
| Pulse | patch | 3 | 4608 | 50688 | 2433024 | 2016 |
| Pulse | octree | 3 | 1024 | 11264 | 3259520 | 4192 |

A separate direct call to the production AMR driver used the patch
layout at r = 1 and the octree at r = 2. Across one, two and three sites
the 36 final CSVs, slice CSVs and binary movie frames per run had identical
contents. Silent runs wrote no files. Public option parsing and catalog
activation are checked separately.

## Periodic Cartesian FV1 M2 Gaussian pulse

`VolumeM2` covers `gaussian_pulse_3d_m2`. The owner grid shares the M1
geometry, synchronous GLF update and fixed-mesh scope above. The nine
evolved moments are E, Hx, Hy, Hz, Pxx, Pxy, Pxz, Pyy and Pyz. The trace
determines Pzz. The native rank-two setup supplies exact initial cell
averages. The native `closeM2Slab` uses the axial inversion only when
the state has that symmetry. Other states use the full angular solve
with x as the polar axis. A per-level, per-x cache reuses a successful
closure only when all nine inputs agree. The thick-cell correction
transfers energy and one third of that amount to each stored diagonal
pressure. The corrected donor must pass the native realizability check.
Scattering damps flux and relaxes the pressure toward isotropy.

[Alldredge et al.](https://epubs.siam.org/doi/10.1137/11084772X) discuss
realizability and convergence of the entropy inversion in slab geometry.
Here both the continuous covariance and the native discrete closure
must succeed before committing a state. The tests include a negative
covariance and a realizable pressure outside the polar grid's support.
A veto retains the previous fields, physical time and packet format.
The setup vote also checks moment order, code length and reduced light speed.

[Parthenon](https://parthenon-hpc-lab.github.io/parthenon/develop/src/boundary_communication.html)
uses sparse communication for unallocated fields. Here all fields stay
allocated on the owner. The initialization or step vote checks whether
Hy, Hz, Pxy, Pxz and Pyz are all positive zero throughout the mesh. In
that case the next halo carries E, Hx, Pxx and Pyy, without a separate
format message. Any nonzero bit pattern in the five omitted fields
selects all nine components on every owner. The test perturbs one
interface donor by the smallest positive subnormal, rejects a trial,
and checks both a full retry and a return to compact data. Output
profiles also retain Pyy independently after checking every plane.

The uniform comparison uses the original native 3D transport and source
on a 16-cell-wide pulse and two optically thick width-four cases. One
of those breaks axial symmetry with transverse fluxes and shear. For
the mixed pulse, an independent native check evolves one transverse
copy on a uniformly fine x grid, re-averaging each pair of children
representing a coarse cell after every step. This uses periodicity,
planarity, optically thin cells and constant linear scattering. The
owner grid evolves the entire 3D mesh. Each accepted step must match
the serial mesh bitwise in all nine moments.

### M2 verification on MrCharlie

The focused tests use the same 24-cell base width, block size 2 and
threshold 0.08 as the M1 mixed controls. The following logical halo
counts cover the 11 accepted steps to t = 0.12 at r = 2. Both formats
send the same number of packets. The smaller packets save 55.6% of the
halo payload for this pulse.

| Layout | Sites | Remote coarse/fine subfaces | Nine-field bytes | Compact bytes | Packets |
|---|---:|---:|---:|---:|---:|
| Patch | 2 | 2304 | 3193344 | 1419264 | 22 |
| Octree | 2 | 256 | 5437872 | 2416832 | 22 |
| Patch | 3 | 4608 | 5474304 | 2433024 | 66 |
| Octree | 3 | 1024 | 7333920 | 3259520 | 66 |

The largest uniform error normalized by peak magnitude was 4.32e-16,
including the asymmetric case. The mixed comparison with the independent
fine reference differed by at most 3.43e-16 on the same scale. The
largest energy or signed flux residual relative to initial energy was
3.64e-16. On one, two and three sites the direct AMR driver produced
identical final CSVs, slice CSVs and movie frames with both packet
formats. These file checks used the patch layout at r = 1 and the
octree at r = 2.

An initial test expected the native closure to accept a state in which
the entire flux was one transverse subnormal. With double precision at
unit energy the native relative flux tolerance underflows for that input.
The test now compares the acceptance decision against `closeM2Slab`.
The packet check keeps Hx = 0.1 and perturbs Hy at only one donor by
the smallest positive double. The other four transverse fields are zero.

## Periodic Cartesian FV1 front and pulse with higher moments

The same fixed, one-level owner solver now covers `radiation_front_3d_m2`,
`radiation_front_3d_m3` and `gaussian_pulse_3d_m3`. The front uses
the native directed initial flux and zero opacity. The pulse starts at
rest and scatters with extinction 5. The rank-three state adds Qxxx,
Qxxy, Qxxz, Qxyy, Qxyz, Qyyy and Qyyz to the nine M2 fields.
The native `closeM3Slab` returns the fourth moment used by `m3Flux`
along all three axes. The polar axis is x, including for the full
angular solve. Each cache entry compares all 16 inputs.

For a planar M3 profile, halos and plane reports retain Qxxx and Qxyy
in addition to the four M2 components. This uses 48 bytes per donor,
saving 62.5% of the full payload at the same packet count.
A nonzero bit in any omitted field selects the full format collectively.
The test changes Qxyz at one remote donor by one subnormal and checks
the packet sizes across a veto and a successful retry. Full angular
transport supports nonplanar data. The two named problems and their
output reduction require planar data.

The uniform checks compare all components to native 3D transport,
including transparent and optically thick nonplanar perturbations.
For the mixed checks, the serial mesh and the independent fine-grid
control above use the same native initial averages and closure.
Each accepted step must match the serial mesh bitwise. For M3, two
additional determinant checks test the axial moment matrices weighted
by 1 + μ and 1 − μ, following the slab realizability conditions reviewed
by [Schneider, section 3](https://doi.org/10.1016/j.jcp.2016.02.080).
These are additional checks on the projected moments. The solver still
requires the native full-state tests and a successful closure. A separate
exact check sends two opposing unit beams into one vacuum cell and
verifies cancellation of the odd moments and preservation of the
remaining vacuum. The collective rejection test sets isotropic pressure,
unit energy, zero flux, Qxxx = 1/4 and Qxyy = −1/8 on one owner.
The 1 − μ determinant is then −1/36. All owners must retain their prior
state.

### Higher-moment checks on MrCharlie

The table gives upper bounds rounded up from the measured errors
on three localities for the added profiles.
Uniform and mixed errors are maximum component differences relative
to peak energy, measured against the native uniform update and the
independent fine-grid control respectively. The last column gives the
largest change in integrated energy or signed flux relative to initial
energy on either mixed layout.

| Case | Uniform | Mixed | Conservation residual |
|---|---:|---:|---:|
| M2 front | 1.07e-15 | 1.46e-15 | 4.30e-16 |
| M3 front | 1.66e-15 | 1.27e-15 | 4.17e-16 |
| M3 pulse | 4.32e-16 | 3.43e-16 | 4.07e-16 |

The traffic below covers 11 accepted steps with base width 24, block
size 2, threshold 0.08 and r = 2 at t = 0.12 on three localities.
Each run sent 66 halo packets and 8 report packets. Byte counts are
logical application payloads. The injected veto runs separately.

| Case | Layout | Remote coarse/fine subfaces | Unequal evaluations | Halo bytes | Report bytes |
|---|---|---:|---:|---:|---:|
| M2 front | Patch | 4608 | 13824 | 2433024 | 5472 |
| M2 front | Octree | 560 | 3920 | 3003616 | 8288 |
| M3 front | Patch | 4608 | 13824 | 3649536 | 8160 |
| M3 front | Octree | 560 | 3920 | 4505424 | 12384 |
| M3 pulse | Patch | 4608 | 50688 | 3649536 | 5856 |
| M3 pulse | Octree | 1024 | 11264 | 4889280 | 12384 |

A direct driver check used the patch layout at r = 1 and octree
at r = 2. On each of one, two and three HPX localities, the six
front and pulse cases produced the same 108 files in total. These
include final CSVs with all components, slice CSVs and binary movie
frames at steps 0, 5, 10 and 11. Silent calls wrote no files. The M1
cases and Gaussian M2 matched the previous files byte for byte. This
check called `adaptiveMoments` directly. The combined command-line
dispatch and catalog have a separate integration test.

## Periodic Cartesian FV1 moving material

`radiation_3d_m1`, `radiation_3d_m2` and `radiation_3d_m3` use
the native `Material::exchange` problem on the same fixed periodic
one-level mesh. The initial radiation energy is the cell average of
`1e-4 (1 + 0.25 cos(2πx))`, with zero initial radiation flux. Gas
density is one, velocity is (0.01, 0, 0), thermal energy is 0.01 and
total gas energy is 0.01005. Absorption, extinction and scattering
are 10, 40 and 30 per code length respectively. This problem exchanges
momentum and heat locally and has no gas advection step.

[Wibking and Krumholz](https://www.mso.anu.edu.au/~krumholz/publications/2022/wibking22a.pdf#page=6)
describe explicit moment transport followed by implicit gas and
radiation source updates on AMR with reduced light speed. The code here
keeps the native unsplit GLF update, optical correction and the existing
M1, M2 or M3 implicit solve. The source receives the physical timestep,
the local gas momentum, density, total energy and entropy tracer,
the original material parameters and the requested light speed ratio r.
The periodic budgets are the volume means of `gas_energy + r E` and
`gas_momentum + r H` in units with c = 1.

Each owner keeps accepted and trial gas fields only for its own cells.
The implicit exchange may reuse a solved cell on the same level and x
during the current trial only if every radiation and gas input agrees
bitwise. A collective veto discards the trial for both fields. One test
vetoes after the exchange and retries at a different timestep. Another
breaks transverse symmetry only in the gas, keeping the radiation inputs
identical across each plane. The halo still carries radiation alone.
Final planar reports add two doubles per reported plane for x momentum
and total gas energy, after checking density and the two transverse
momenta. Earlier radiation-only snapshots need no material data.

The uniform reference uses native Cartesian transport in three
dimensions. The mixed reference orders the true leaf intervals along
x and forms one complete GLF flux at each interface with the physical
centre spacing. It checks the optically thick correction on the donating
half-state. Each interval receives its own implicit source update after
transport. Both references call the native source solvers independently
of the AMR adapter. They compare all radiation components and all six
gas components, including the entropy tracer. A second comparison checks
every accepted leaf against a single-owner mesh bit for bit.

### Moving-material checks on MrCharlie

Use base width 24, block size 2, threshold 0.0515 and refinement ratio
2. The cosine has a smaller relative jump than the pulse or front.
This threshold marks the two steepest interfaces at base indices 6
and 18. The patch check runs to t = 0.06 at r = 1 and the octree
check to t = 0.12 at r = 2. Each takes 11 accepted steps.

The single-owner controls use width 8 for the native profile and
width 4 for the asymmetric perturbations. The largest component
differences were 4.07e-16 for radiation and 5.30e-21 for gas, scaled
by 1e-4 and 0.01 respectively. The mixed-grid table uses those same
scales. The budget column gives the maximum absolute deviation of the
volume means of total energy and x momentum from their initial values
over the run. Each bound is rounded upward from the test diagnostics.

| Order | Layout | Radiation | Gas | Budget |
|---|---|---:|---:|---:|
| M1 | Patch | 8.14e-16 | 0 | 3.38e-18 |
| M1 | Octree | 6.78e-16 | 0 | 3.61e-18 |
| M2 | Patch | 5.43e-16 | 0 | 4.16e-18 |
| M2 | Octree | 6.78e-16 | 1.39e-15 | 4.73e-18 |
| M3 | Patch | 5.43e-16 | 0 | 4.51e-18 |
| M3 | Octree | 6.78e-16 | 0 | 3.53e-18 |

Across all six runs, peak material momentum changes exceeded 2.78e-6
and peak material energy changes exceeded 1.07e-5.

All 12 volume checks passed across one, two and three localities.
All mixed layouts matched the serial control bitwise after each accepted
step, including a retry at twice the vetoed timestep. The table counts
logical bytes for the 11 accepted steps without the separate injected
veto. Two sites sent 22 halo packets and four report packets. Three
sites sent 66 and eight respectively. The last column lists the report
payloads in component order M1, M2, M3.

| Sites | Layout | Remote coarse/fine subfaces | Unequal evaluations | M1 or M2 halo bytes | M3 halo bytes | Report bytes |
|---:|---|---:|---:|---:|---:|---|
| 2 | Patch | 2304 | 25344 | 1419264 | 2128896 | 208, 336, 464 |
| 2 | Octree | 256 | 2816 | 2287296 | 3430944 | 2608, 4656, 6704 |
| 3 | Patch | 4608 | 50688 | 2433024 | 3649536 | 3456, 6144, 8832 |
| 3 | Octree | 560 | 6160 | 3003616 | 4505424 | 5216, 9312, 13408 |

A direct `adaptiveMoments` check on each locality count produced 162
byte-identical files, including 54 new material outputs and the previous
108 front and pulse files. It checked the final radiation and gas fields,
budgets, slice times and binary frame values. Silent runs wrote no files.
The public command-line checks run separately.

## Cartesian Marshak walls on a fixed mixed mesh

The volume cases `marshak_3d_m1`, `marshak_3d_m2` and `marshak_3d_m3`
use physical x faces and periodic y and z faces. The unit cube starts
with radiation and stationary material energies of 1e-12 each. The
left and right bath energies are 4 and 1e-12 respectively. The initial
wall jumps relative to the peak including the baths tag the hot end.
The normal AMR buffer respects both physical faces. This is a fixed
level-one FV1 mesh with refinement ratio two.

[Su and Olson](https://www.sciencedirect.com/science/article/abs/pii/0022407396845249)
tabulate radiation energy and material temperature separately in a
non-equilibrium diffusion problem. Here the reference uses OctoII's
angular transport and half-range Marshak flux at each wall. The
diffusion solution does not specify the M1, M2 or M3 transient.
Absorption and total opacity are both 100 in code units. With
`r = c / c_hat`, the local backward Euler exchange conserves
`heat + r E`. Each owner stores accepted and trial heat only for
its own cells. Radiation halos carry no material or wall values.

The diagnostic `boundary_left` or `boundary_right` is the accumulated
signed energy **entering** through that wall. Each outward energy flux
contributes `-dt F_out / n²` at its own level width n. There is no
extra factor r in this integral. The volume budget is
`material_integral + r radiation_integral = (1+r) 1e-12 + boundary_left + boundary_right`.
Final report packets add one heat scalar per reported x plane and two
wall integrals per sending owner. Earlier snapshots carry radiation alone.

### Marshak checks on MrCharlie

The test compares every radiation component and heat to native unsplit
Cartesian transport on a width-12 grid and to a width-4 perturbation
varying in all three axes. The nonplanar check covers parity with the
native axial wall law. A separate half-sphere integral checks each
incoming coefficient for both wall orientations. The mixed reference
evaluates a single oriented GLF flux per physical x interface with
the actual cell widths and the thick-cell donor check. Both references
solve the two coupled energy equations independently in long double
and damp each angular deviation from isotropy. Each accepted mixed leaf
is also compared to the serial mesh bit for bit. The test rejects
inconsistent wall settings, invalid heat on one owner and a late veto
after the source update. It checks both wall accumulators and the state
before retrying at twice the rejected timestep.

Use base width 12, block size 2 and threshold 0.08. The patch case
takes 23 steps to t = 0.25 at r = 1 and the octree takes 23 steps to
t = 0.5 at r = 2. Reports cover steps 0, 5, 10, 15, 20 and 23.

The largest absolute errors across the two uniform controls were
6.67e-16 for radiation and 2.23e-16 for heat. In an initial test the
cold uniform profile was incorrectly required to activate the donor
correction. It had zero corrected faces. The final check requires zero
there and positive counts on the asymmetric and mixed grids.
On the mixed mesh all accepted fields matched the serial mesh bitwise.
The maxima below cover all steps. The wall column compares cumulative
gains on each wall separately between the serial mesh and the line.
The budget column is the absolute energy balance error.

| Order | Mesh | Radiation | Heat | Wall | Budget |
|---|---|---:|---:|---:|---:|
| M1 | Patch | 2.23e-16 | 2.23e-16 | 2.23e-18 | 5.02e-17 |
| M1 | Octree | 8.89e-16 | 4.45e-16 | 4.03e-18 | 1.25e-16 |
| M2 | Patch | 2.23e-16 | 2.23e-16 | 1.84e-17 | 4.11e-17 |
| M2 | Octree | 2.23e-16 | 2.23e-16 | 1.14e-17 | 3.99e-17 |
| M3 | Patch | 2.23e-16 | 2.23e-16 | 4.97e-18 | 6.79e-17 |
| M3 | Octree | 4.45e-16 | 4.45e-16 | 6.86e-18 | 7.50e-17 |

Logical payloads below cover the six reports and 23 accepted steps.
The injected veto runs separately. The last column gives M1, M2 and
M3 report bytes in order. The patch mesh has only two patches. On
three sites the empty owner participates in all votes and contributes
only a final statistics packet with zero wall gains. The octree uses
all three owners. The tests count distinct donor cells per destination
and reported planes per owner.

| Sites | Mesh | Remote coarse/fine subfaces | Unequal evaluations | M1 or M2 halo bytes | M3 halo bytes | Halo packets | Report packets | Report bytes |
|---:|---|---:|---:|---:|---:|---:|---:|---|
| 2 | Patch | 576 | 8640 | 529920 | 794880 | 46 | 6 | 896, 1664, 2432 |
| 2 | Octree | 16 | 304 | 869952 | 1304928 | 46 | 6 | 1520, 2864, 4208 |
| 3 | Patch | 576 | 8640 | 529920 | 794880 | 46 | 7 | 960, 1728, 2496 |
| 3 | Octree | 12 | 228 | 1081920 | 1622880 | 138 | 12 | 3040, 5728, 8416 |

All 15 volume checks passed on one, two and three HPX localities.
The direct driver produced 240 byte-identical files per locality count,
including 78 Marshak files and the 162 previous outputs. The wall
diagnostics sum signed partials in long double, with one double per
remote wall contribution. The different partitions can change the last
bit of a printed wall gain and the residual at roundoff. For example,
the M2 octree right gain was -2.9064557935640602e-13 or
-2.9064557935640607e-13. The field comparisons remain bitwise.

## Cartesian Su–Olson source on a fixed mixed mesh

[Su and Olson (1997)](https://www.sciencedirect.com/science/article/pii/S0306454996001004)
solve infinite-medium transfer with a finite-duration isotropic source.
The OctoII cases `su_olson_3d_m1`, `su_olson_3d_m2` and
`su_olson_3d_m3` use the native finite cube of side 30. Both x faces
are reflecting. The y and z directions are periodic. The controls here
target this finite-volume model and its closure at each order.

Initially E and heat each equal 1e-10. Absorption and total opacity
are both one. The unit volumetric source occupies 0 ≤ x < 0.5 until
t = 10. The AMR indicator compares adjacent initial source averages
relative to the peak and uses the normal level-one buffer. Each owner
keeps only the illuminated x-column coefficients at the two resolutions.
It uses the native cell average even when the source covers just part of
a cell. After transport, the radiation increment is isotropic and uses
the overlap of the physical step with the active time interval divided
by `r = c / c_hat`. The linear implicit material exchange still uses
the full physical step.

`source_integral` accumulates the applied dose over actual leaf volumes.
The integral changes only on acceptance. Each owner verifies zero
energy transfer through each reflecting wall before reporting. A
single double in the final packet carries its integrated source, with
no new halo fields or per-step reductions. The profile and slices use
the native spatial and temporal coordinates. The energy balance is

```text
material_integral + r * radiation_integral
    = 27000 * (1 + r) * 1e-10 + 450 * min(t, 10)
```

### Su–Olson checks on MrCharlie

Use base width 12, block size 2, threshold 0.08, ratio 2 between mesh
levels and final time 11.125. Patch at r = 1 takes 34 steps. Octree
at r = 1.6 takes 21 steps. The first fine cell is 40% illuminated.
Octree step 19 starts at t = 9.6. Its source acts for 0.4 of the
physical 8/15 step. A late veto of that step must leave radiation,
heat, wall integrals, deposited energy and clock unchanged. The retry
is checked against a serial mesh without a veto. On the patch mesh a
half-step trial is rejected and retried with the full step.

The uniform checks use native 3D transport on a width-12 grid and a
width-4 asymmetric perturbation. The reflecting reference selects
the flux components odd under x reflection by index, including the
mixed moments. The mixed reference forms one complete GLF flux per
physical x interface, clips the source geometrically in space and
time and solves the two energy equations in long double. The test
checks every radiation component and heat after each accepted step,
including after shutoff. It also integrates the illuminated volume
owned by each locality independently of the source table.

All 18 volume checks passed on one, two and three HPX localities.
The largest absolute difference on the uniform grids was 6.67e-16
in radiation and 2.23e-16 in heat. Each mixed leaf matched the
serial mesh bitwise. Mixed-grid entries below bound the maximum
absolute errors over the full evolution. The budget error uses the
volume mean of heat plus r E. The deposited energy column compares
the cumulative volume integral to 450 times the active duration.

| Order | Mesh | Radiation | Heat | Budget | Deposited energy |
|---|---|---:|---:|---:|---:|
| M1 | Patch | 4.45e-16 | 4.45e-16 | 3.73e-17 | 1.55e-12 |
| M1 | Octree | 2.23e-16 | 2.23e-16 | 3.68e-17 | 5.86e-13 |
| M2 | Patch | 6.67e-16 | 4.45e-16 | 4.08e-17 | 1.55e-12 |
| M2 | Octree | 2.23e-16 | 1.12e-16 | 1.91e-17 | 5.86e-13 |
| M3 | Patch | 4.45e-16 | 2.23e-16 | 3.61e-17 | 1.55e-12 |
| M3 | Octree | 4.45e-16 | 4.45e-16 | 3.74e-17 | 5.86e-13 |

The table gives logical payloads for accepted steps, with reports every
five steps and at the end. The patch layout uses two patches. With
three localities the extra peer votes and sends final counters and a
zero source contribution. The octree uses all three owners.

| Sites | Mesh | Remote coarse/fine subfaces | Unequal evaluations | M1 or M2 halo bytes | M3 halo bytes | Halo packets | Report packets | Report bytes M1, M2, M3 |
|---:|---|---:|---:|---:|---:|---:|---:|---|
| 2 | Patch | 576 | 14976 | 783360 | 1175040 | 68 | 8 | 1144, 2168, 3192 |
| 2 | Octree | 16 | 272 | 794304 | 1191456 | 42 | 6 | 1512, 2856, 4200 |
| 3 | Patch | 576 | 14976 | 783360 | 1175040 | 68 | 9 | 1200, 2224, 3248 |
| 3 | Octree | 12 | 204 | 987840 | 1481760 | 126 | 12 | 3024, 5712, 8400 |

The direct driver wrote 330 byte-identical files per locality count,
including 90 new files and all 240 from the previous run. An initial
version multiplied opacity by an already rounded cell width. That
changed six moving-material files at roundoff. Computing interior
optical depth as `(chi * length) / n` restored the unit-box operation
order. The final Su–Olson field means balanced to 2.78e-17. Both
wall gains were exactly zero. The accumulated source printed as 4500
or 4500.0000000000009 depending on grouping of the partial integrals.

## Cartesian emitting sphere on a fixed mixed mesh

`VolumeSphere` exercises `emitting_sphere_3d_m1`, `emitting_sphere_3d_m2`
and `emitting_sphere_3d_m3`. The physical problem follows the homogeneous
sphere in vacuum described by
[Noebauer and Sim (2019), p. 94](https://link.springer.com/content/pdf/10.1007/s41115-019-0004-9.pdf#page=94).
They derive the steady intensity along rays through constant material.
These tests check the transient discrete evolution from the native
vacuum initial state. They do not measure convergence to steady state.

The cube spans −2 to 2 along each axis. A leaf emits if its center
has radius less than one. The bath has unit equilibrium energy with
opacity 8 by default or 7500 in `opaque` mode. The initial radiation
has no gradients. To produce a fixed hierarchy, the inner half-radius
of the source tags tiles at threshold up to one, followed by the
existing layout buffer or octree split. Selecting a threshold above
one retains the base mesh. There is no subcycling, regridding or restart.

The solver advances all 4, 9 or 16 moments with the native Cartesian
GLF stencil. One higher tensor per cell supplies all spatial fluxes
for M2 and M3. The donor correction uses the full angular realizability
test and the smaller opacity on the two sides. Each coarse face uses
four equal-area fluxes with optical depth based on the center spacing.
Each of the six physical boundaries admits zero incoming intensity.
The implicit bath solve damps the angular deviations from isotropy and
updates energy to `(E + z)/(1 + z)` with `z = dt chi / R`, where
`R = c / chat`. The accepted volume integrals satisfy
`R radiation_integral + escape_integral = source_integral`.
The source integral is the net energy supplied by the bath. A rejected
step publishes neither the trial radiation nor the source or escape.

Owners exchange just the full angular state of deduplicated interface
donors. They reconstruct stationary density from cell coordinates.
Each owner averages the eight refined children before sending any
base-grid output. Intermediate reports send only the energies on the
requested sections. Final reports send all angular components for CSV
or the energy and z flux for diagnostics. Packet counts and bytes
refer to logical payloads, excluding serialization, transport and
collective votes.

The test compares every angular component with the native uniform
transport at width 8 in both opacity modes. The mixed reference builds
a separate finest-grid index and distributes donor half-states over
face pixels. It uses the native angular closure, solves the bath update
component by component, checks all six escaping fluxes, and checks
every restricted density and moment. A single owner rejects a trial
after two accepted steps. The test checks the entire accepted state,
retries and compares the result to uninterrupted evolution. It also
exercises a bad block size, an inconsistent opacity mode, a bad step
and a failed console report.

On MrCharlie the one-, two- and three-locality runs matched the
uniform stencil to 2.23e-16 and the independent mixed-grid update to
5.56e-16 in maximum absolute error over all fields and steps. On the
width 12, block 2 mixed meshes, six accepted steps gave the following
M3 results. The patch used default opacity, R = 1 and t = 0.25.
The octree used opaque mode, R = 2 and t = 0.5. For all orders and
placements, the absolute energy imbalance stayed below 7e-16.

| Mesh | Total leaves | Fine leaves | Net bath input | Escape | Peak absolute z flux |
|---|---:|---:|---:|---:|---:|
| Patch | 5312 | 4096 | 3.82670245483 | 4.0967263e-6 | 0.053209368 |
| Octree | 2176 | 512 | 13.7220153661 | 0.0011329861 | 0.078605145 |

The test counters include one intentionally rejected trial in addition
to the six accepted steps. An active subface evaluation means unequal
states. The independent calculation also found nonzero numerical energy
flux across remote coarse–fine faces for every distributed case.

| Sites | Mesh | Remote subfaces at level changes | Active evaluations | Halo bytes M1, M2, M3 | Halo packets | Final report bytes M1, M2, M3 |
|---:|---|---:|---:|---|---:|---|
| 2 | Patch | 768 | 444 | 247744, 557424, 990976 | 14 | 19520, 43840, 77888 |
| 2 | Octree | 192 | 996 | 115808, 260568, 463232 | 14 | 34880, 78400, 139328 |
| 3 | Patch | 1536 | 888 | 457408, 1029168, 1829632 | 42 | 35968, 80768, 143488 |
| 3 | Octree | 176 | 916 | 189280, 425880, 757120 | 42 | 39968, 89768, 159488 |

Each nonconsole owner sent one final report packet. The transport
checks use the full angular solve on each owner and in the independent
reference.

A direct production-driver check at width 12 used snapshots every
step and ran through two steps (t = 0.08 for patch, 0.16 for octree).
All 42 files per locality count were byte-identical at one, two and
three localities. The checks included full CSV coordinates, the three
central sections, binary xy movies and silent diagnostics. These short
output checks are separate from the six-step mixed flux tests.

## Fourth moments for the Cartesian emitting sphere

`emitting_sphere_3d_m4` and its alias `emitting_sphere_m4_3d` use the
same fixed two-level FV1 mesh, bath, six vacuum faces and CPU-only
options as M1 through M3. The slab and uniform drivers keep their
existing routes. This change does not enable M4 for other AMR problems.

[Hauck (2011)](https://doi.org/10.4310/CMS.2011.v9.n1.a9) describes
higher-order entropy closure and the difficulty of inverting moments
near the edge of realizability in slab geometry. This sphere uses
OctoII's native full-angle gray photon inversion, including its
quadrature and beam handling. The three spatial fluxes use the same
21-component fifth tensor at each cell. An owner exchanges the 25
independent state components of each shared donor (200 logical bytes)
and reconstructs that tensor locally. Sending it as well would add
168 bytes per donor. Stationary density still needs no halo fields.

A positive-energy state must have finite components and admit the
native full M4 fit with a finite result. This fit is also the general
realizability test in `m4Realizable`, so the cache avoids running the
inversion twice. A vacuum state must have all components zero. The
optical correction tests its modified donor separately. The reference
checks every accepted leaf with `m4Realizable` and compares all 25
components after every step. It uses the isotropic bath values 1/5
for Rxxxx and Ryyyy and 1/15 for Rxxyy. The other independent fourth
moments have zero isotropic source. Additional checks contract the
fifth tensor back to the third, exercise a positive off-axis distribution
and pole beams, and verify the reflection signs of Rxxxy and Rxxxz.

On MrCharlie the width-8 uniform tests agreed with the native stencil
to within 2.23e-16. At width 12, block size 2 and threshold 0.08, the
patch used the default opacity and ratio 1 through t = 0.25. The octree
used the opaque profile and ratio 2 through t = 0.50. Each run accepted
six steps. After step two the last owner vetoed one trial. All owners
preserved their fields, time and energy accounts and retried the step.

| Mesh | HPX localities | Max absolute leaf error | Active remote coarse–fine faces | Halo bytes | Halo packets | Final report bytes |
|---|---:|---:|---:|---:|---:|---:|
| Patch | 1 | 4.44e-16 | 0 | 0 | 0 | 0 |
| Patch | 2 | 4.44e-16 | 444 | 1,548,400 | 14 | 121,664 |
| Patch | 3 | 4.44e-16 | 888 | 2,858,800 | 42 | 224,128 |
| Octree | 1 | 3.89e-16 | 0 | 0 | 0 | 0 |
| Octree | 2 | 3.89e-16 | 996 | 723,800 | 14 | 217,664 |
| Octree | 3 | 3.89e-16 | 916 | 1,183,000 | 42 | 249,128 |

Face counts accumulate over exchanges, including the rejected trial.
Bytes count logical payloads. Each nonconsole owner sent one final
report. The absolute energy residual stayed below 1.6e-15. These
short runs check the discrete update and distributed exchange. They
do not measure convergence to a continuum solution.

Run the three M4 checks separately with
`ctest --test-dir "$build" -V --no-tests=error -R '^VolumeSphereM4[.]'`.
They share the sphere executable and select M4 with `--m4`.

## Cartesian equilibrium sphere

The Cartesian `equilibrium_sphere_3d_m1`, `equilibrium_sphere_3d_m2`
and `equilibrium_sphere_3d_m3` cases illuminate a cube of side 2 with a
normalized Gaussian of width 0.2 and power 0.01. The native Cartesian
setup initializes radial radiation moments and leaves all gas columns
zero. The extinction of 5 is pure scattering. There is no absorption,
imposed thermal bath or evolution of the gas.

The fixed 2:1 mesh tags each tile whose peak cell-averaged source reaches
the selected fraction of the global peak. Radial monotonicity lets us
sample just the cell closest to the origin in each tile. The patch and
octree builders apply their usual buffering and balancing. Initial states
and powers come from the native setup at each leaf's own resolution.
Each owned leaf stores one source scalar. The fixed exterior states are
evaluated one cell outside the mesh at the local spacing. Only their
incoming half-states are stored, one per exterior leaf face.

The solver uses the existing unsplit GLF face update with the same
full-angle closures and admissible-donor optical correction. For the
GLF flux in an AMR radiation solver see
[Rosdahl et al. (2013), §3.2](https://arxiv.org/pdf/1304.7126#page=8).
Interior and coarse–fine faces share a conservative flux. At an exterior
face the outward energy flux is half the difference between the outward
and incoming half-states. The scalar `escape_integral` accumulates that
signed flux times area and step duration. Isotropic source injection
precedes backward Euler scattering. With R equal to c divided by the
reduced speed of light, the physical balance is

```text
R × radiation_integral + escape_integral = initial_integral + source_integral
initial_integral = R × integral of the initial leaf energies
source_integral = 0.01 × elapsed time
```

Only the angular state crosses a halo. The equilibrium final report adds
one double per remote owner for the initial energy. The zero gas fields
need no messages. There is no periodic wrap, dynamic regrid, subcycling,
checkpoint or M4 route for this configuration.

### Focused checks on MrCharlie

Run `ctest --test-dir "$build" -V -R '^VolumeEquilibrium[.]'` with the
two HPX launchers configured below. The three tests exercise one, two
and three localities for each closure. At width 8 with a threshold of
2, R = 1.5 and end time 0.16 the reference uses the native uniform
stencil with analytic fixed ghosts. The largest absolute component
difference was 8.89e-16 or less. This case exercised 2,304 optical
corrections per run.

The mixed-grid reference indexes neighbors independently on a finest-cell
map, distributes each outgoing half-state across fine face pixels and
damps deviations from isotropy directly. It compares all components of
every owned leaf after each step and all restricted fields at the end.
At width 12 the focused tests construct both layouts directly with
two-cell tiles and a threshold of 0.08. The command line allows explicit
`amr.blockSize` only for the octree. The patch test uses R = 1 through
t = 0.06 and the octree uses R = 2 through t = 0.12. In both cases one
owner vetoes the third step, the accepted fields and energy accounts
remain unchanged, and the retry succeeds.

| Mesh | Localities | Leaves | Active remote coarse–fine faces | M1 halo bytes | M2 halo bytes | M3 halo bytes | Halo packets |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Patch | 2 | 5,312 | 3,072 | 141,568 | 318,528 | 566,272 | 8 |
| Patch | 3 | 5,312 | 6,144 | 261,376 | 588,096 | 1,045,504 | 24 |
| Octree | 2 | 2,176 | 768 | 66,176 | 148,896 | 264,704 | 8 |
| Octree | 3 | 2,176 | 704 | 108,160 | 243,360 | 432,640 | 24 |

These logical halo totals include the vetoed attempt and exclude the
single final report from each remote owner. One locality sends no
messages. The patch and octree source integrals were 0.0006 and 0.0012.
Across all three closures and locality counts the maximum absolute leaf
difference was below 1.8e-15 and the absolute energy imbalance below
4.5e-15. The tests also reject inconsistent case selection and an opaque
equilibrium request. They retain the M4 angular and extreme-depth checks
for the emitting sphere.

## Cartesian optical point and line sources

The fixed FV1 solver covers `point_source_3d_m1` through
`point_source_3d_m4` and `line_source_3d_m1` through
`line_source_3d_m3`. As in the native optical driver, these are
initial-value problems. No energy is injected after initialization.
For background on the line-source test across moment closures see
[The Line Source Benchmark](https://doi.org/10.1080/00411450.2014.910226).
[Rosdahl et al. (2013), §3.2](https://arxiv.org/pdf/1304.7126#page=8)
describe GLF on an AMR mesh with reduced light speed. Here the native
OctoII angular closures and scattering update apply at every order.

The cube spans [−2, 2] in each dimension. The point starts in the
central two cells along each axis with density 1/(2h)³. The line uses
the same central cross section in x and y over the full periodic z
extent with density 1/(4(2h)²). Here h is the leaf spacing. All other
exterior faces are vacuum. Tags select the nonzero initial support
when the threshold relative to peak energy is at most one. The patch
builder adds its usual buffer and clustering. A higher threshold
keeps the base mesh uniform.

For R = c / ĉ the internal clock advances to `finalTime / R`.
Transport uses the physical duration R times the reduced step.
The native unit scattering depth per reduced time damps the angular
deviations from isotropy after transport and leaves E unchanged.
There is no thick-cell flux correction or gas state. The energy check
is R × ∫E dV + escape_integral = initial_integral = R.
Snapshot times are physical, and the output fields are the native
optical moments in Cartesian coordinates. The final owner report
uses the same nine diagnostic scalars as the equilibrium sphere.
The halo carries the full angular state of each requested face donor.
A donor shared by several subfaces is sent only once to each peer.

### Optical checks on MrCharlie

Run `ctest --test-dir "$build" -V -R '^VolumeOptical[.]'` with both
HPX launchers below. A single unrefined patch of width 4 leaves the
other owners idle and reaches the vacuum faces. This checks each
closure against the native unsplit transport stencil with the same
periodic axes and scattering, including the integrated escape.
On mixed grids the checker independently routes outgoing half-states
across a finest-cell map and applies backward Euler scattering
component by component. Each owner checks every moment of its own
leaves after each accepted step. The console checks the restricted
fields and energy balance. The last step is first vetoed on one
owner and then retried after checking all accepted fields, time,
step count and energy accounts. M4 line and mismatched point/line
requests must fail collectively.

The one-, two- and three-locality runs used R = 1.5 and t = 0.90
for the uniform control. The maximum absolute component difference
from the native stencil was below 2.09e-17. Integrated escape was
positive for both sources. The mixed tests used a threshold of 0.08,
two-cell tiles and the following inputs.

| Layout | Width | R | End time | Accepted steps | Point leaves | Line leaves |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Octree | 12 | 1 | 0.20 | 5 | 2,176 | 3,072 |
| Patch | 10 | 2 | 0.70 | 7 | 2,512 | 3,520 |

The patch test passes its tile width directly to the private driver.
The public patch interface uses its default block size. In the mixed
tests the pulse reached the coarse–fine interfaces before it reached
the vacuum boundaries. The largest absolute component difference
on the leaves was below 3.56e-15 for the point and below 4.45e-16
for the line. The largest absolute energy imbalance was below 6.5e-16.
The line remained invariant along z to the field tolerance of 2e-11.

| Source | Layout | Localities | Active remote coarse–fine updates | Halo bytes | Halo packets |
| --- | --- | ---: | ---: | ---: | ---: |
| Point M4 | Octree | 2 | 108 | 620,400 | 12 |
| Point M4 | Octree | 3 | 90 | 1,014,000 | 36 |
| Point M4 | Patch | 2 | 108 | 1,049,600 | 16 |
| Point M4 | Patch | 3 | 216 | 1,884,800 | 48 |
| Line M3 | Octree | 2 | 240 | 679,680 | 12 |
| Line M3 | Octree | 3 | 280 | 996,864 | 36 |
| Line M3 | Patch | 2 | 400 | 665,600 | 16 |
| Line M3 | Patch | 3 | 800 | 1,269,760 | 48 |

Counts include the rejected attempt. Bytes and packets are logical
halo payloads only. Separate console reports and HPX overhead are
excluded. One locality has no remote traffic. Each distributed
closure had nonzero active coarse–fine flux in both layouts.

## Cartesian radiation hydrodynamics on a fixed mixed mesh

`VolumeHydro` exercises the periodic advected pulse and radiative acoustic
wave for M1 through M3. The radiation and gas use the same Cartesian
owner and the same face graph. Each HLLC and GLF face uses the old
states. The optical depth uses the lesser old extinction and the center
spacing. The implicit exchange uses the density after HLLC transport.
The pressure, entropy and thermal solve are the native ones. This follows
the separation of transport and local matter coupling used in
[RAMSES-RT](https://arxiv.org/abs/1304.7126) and
[Quokka](https://arxiv.org/abs/2407.18304). The existing Cartesian
thick-face donor rule is unchanged. See also
[Rosdahl and Teyssier](https://arxiv.org/abs/1411.6440) for the
optically thick limit.

A coarse face contributes a quarter of its area per fine subface. Each
side subtracts its own physical gas flux from the numerical flux. These
terms cancel on the closed cell surface and preserve a constant state.
Each owner checks its trial gas and moments before committing the fields,
the global speed for the next timestep and the packet format together.
Gas adds four doubles per unique planar donor, or six for general
data, in the existing peer packet. The byte counts are logical payloads.
Only the final planar report needs density, x momentum and gas energy.

Tags use the initial density deficit from its maximum divided by its
range. The test uses threshold 0.98, W12 B2 octree at R=1 and two
patch cases at R=2 (pulse W10 B2 and wave W20 B4), with R the light speed
reduction factor. The pulse evolves
to 1e-9 seconds on the octree and 1e-8 seconds on
patches in a cube of side 1024. The wave evolves to
R times 0.026 in a unit cube. Budgets use the actual coarse or fine
initial values and final volume averages. Total energy includes R times
the radiation energy. The CLI reports physical integrals and mass.

### Hydro checks on MrCharlie

All 21 cases passed on each of one, two and three HPX localities.
The uniform reference uses the native radiation stencil with an
independent gas face loop, including a nonplanar acoustic perturbation
at R=12. The mixed reference solves one variable-width line with
unshifted fluxes and direct calls to the native implicit solvers.
After every accepted mixed step all local gas and radiation fields
were bitwise equal to a serial Cartesian solve. An inconsistent
request, invalid entropy on one owner and a late veto exercised
collective rejection. The retry matched clean evolution.

The largest normalized discrepancies from the two references were
2.14e-15 for moments (scaled by E) and 1.86e-15 for gas (scaled by
density, energy or tracer). The largest mass, energy or x momentum
budget error was below 4.7e-16, with momentum scaled by total mass.
The table gives maxima over owners for M3. Each case includes one
vetoed exchange. The test also checks the exact number of peer packets
and the bytes computed from unique donor cells for each order.

| Mesh and problem | Sites | Steps | Remote coarse–fine faces | Unequal face visits | Halo bytes |
|---|---:|---:|---:|---:|---:|
| W12 octree, either | 2 | 3 | 64 | 256 | 268160 |
| W12 octree, either | 3 | 3 | 256 | 1024 | 272000 |
| W10 patch, pulse | 2 | 11 | 400 | 3600 | 480000 |
| W10 patch, pulse | 3 | 11 | 800 | 7200 | 768000 |
| W20 patch, wave | 2 | 4 | 1600 | 8000 | 800000 |
| W20 patch, wave | 3 | 4 | 3200 | 16000 | 1280000 |

The first pulse patch control at W20 B4, R=2 and 2e-9 seconds failed
the activity requirement. Its 1600 remote coarse–fine faces on two
owners still had identical moments after five steps. The W10 test above
keeps the positive activity requirement and runs longer. The production
solver was identical in both trials.

## Cartesian pressure tube and radiative shocks

`VolumeHydroWalls` adds M1 through M3 for the pressure tube and both
Ensman shocks on a fixed synchronous FV1 mesh. It uses the same
three-dimensional HLLC, GLF and implicit gas exchange as the periodic
controls. The tube balances gas and radiation pressure using the
native profile based on [Wibking and Krumholz, section 3.3.1](https://arxiv.org/abs/2110.01792).
The shock tests use the native Ensman data and velocities of −6 and
−20 km/s directed into a reflecting wall. See the wall setup in
[Kolb et al., section 4.5](https://www.aanda.org/articles/aa/pdf/2013/11/aa21499-13.pdf).
OctoII fixes the upstream reservoir at 10 K. The tube has two fixed
reservoirs. All three cases are periodic in y and z only.

Refinement tags select the hot end using initial E divided by its peak.
For a fixed face, each level uses its own native exterior state and
outgoing and incoming angular half states. At the reflecting face
the gas ghost reverses normal momentum and radiation mirrors the
entire outgoing distribution. The native optical donor correction
is interior only. During a trial every physical face contributes to
its adjacent cell. A veto discards both fields and the pending
wall rates.

Each side reports gas energy, radiation energy and mass, signed positive
into the domain. The final planar report reuses the existing packet,
adding three doubles per physical side touched by a remote owner.
Each owner checks all copies of the instantaneous rates on that side
and the root checks the signed time integrals across owners. Only
then does the driver scale by the full face area. This compression is
limited to planar reporting. The energy change is the signed sum of
the four energy transfers. The stored energy is gas energy plus
R times radiation energy. The wall terms already include the
cancellation of the reduced speed factor. Length, mass, energy and
time are reported in cm, g, erg and s.

### Fixed-mesh checks on MrCharlie

The reference uses the uniform native radiation stencil and an
independent gas loop, plus a variable-width line of unshifted numerical
fluxes for the mixed mesh. It checks all six gas fields, every
radiation component, mass, total energy, x momentum, both signed
wall triples, no x wrap, profile restriction and exact retries. The
nonplanar controls perturb gas alone for the tube and both gas and
moments for the shocks. The initial ratio must be set explicitly
when reproducing the short runs, especially for the tube.

| Control | Width | Block | Threshold | R | Tube end (s) | Shock end (s) |
|---|---:|---:|---:|---:|---:|---:|
| Uniform | 8 | 2 | 2 | 1 | 1.2e-10 | 0.06 |
| Nonplanar | 4 | 2 | 2 | 12 | 1.2e-10 | 0.06 |
| Octree | 12 | 2 | 0.98 | 1 | 1.2e-10 | 0.06 |
| Patch | 20 | 4 | 0.98 | 2 | 2.4e-10 | 0.12 |

These short runs test the owner implementation, boundary fluxes
and early evolution. They do not establish convergence at the
late physical times of the shock benchmarks.

All 36 cases passed at each of one, two and three localities, along
with all 21 periodic controls at each count. Mixed gas and radiation
fields matched forced serial evolution bit for bit at every accepted
step. The largest reference discrepancies were below 1.14e-13 for
gas, 1.51e-14 for radiation and 1.49e-16 for face transfers. Gas and
radiation use the scales in the periodic tests. Each face error is
normalized by duration times the initial edge cell's corresponding
energy or density. The largest mixed budget error was below 3.46e-16.

The following M3 figures are maxima over owners. Counts include the
single rejected trial. Bytes are the logical halo payload, excluding
the final report. The test also checks the packet count against the
number of peers times the number of attempted steps.

| Mesh | Sites | Accepted steps | Remote coarse–fine faces | Active visits | Halo bytes |
|---|---:|---:|---:|---:|---:|
| W12 octree, all | 2 | 3 | 16 | 64 | 193600 |
| W12 octree, all | 3 | 3 | 12 | 48 | 180800 |
| W20 patch, tube | 2 or 3 | 5 | 1600 | 9600 | 768000 |
| W20 patch, shocks | 2 or 3 | 4 | 1600 | 8000 | 640000 |

The first uniform control assumed every optically thick shock would
use at least one corrected face. Some M2 and M3 donor half states
fail the native angular admissibility test. The control now computes
that eligibility independently. A second run injected invalid entropy
on the last locality, which held no patches on the three-site W20
layout. The valid replacement profile was accepted and invalidated
the subsequent comparisons. The test now targets the owner of patch
zero for the invalid field and still requests a late veto from the
last locality. Neither change modified the solver or error thresholds.

## Reproduce

Use an HPX installation with the MPI parcelport enabled and TCP disabled.
Set `HPX_DIR` and supply two- and three-locality HPX launchers with one
worker per process. Each process must have its assigned CPU mask.

```sh
cmake -S benchmark/amr_radiation_moments -B "$build" \
  -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_FLAGS_RELEASE="-O2 -DNDEBUG -march=native" \
  -DHPX_DIR="$HPX_DIR" \
  -DOCTOII_AMR_LAUNCHER="$launcher" -DOCTOII_AMR_THREE="$three"
cmake --build "$build" --target check_amr_moment_owners check_amr_moment_diffusion \
  check_amr_volume_m1 check_amr_volume_m2 check_amr_volume_m3 check_amr_volume_material \
  check_amr_volume_marshak check_amr_volume_sphere check_amr_volume_hydro
ctest --test-dir "$build" -V --no-tests=error -R '^(Moments|Diffusion|VolumeM([123]|aterial|arshak)|VolumeSuOlson|VolumeSphere(M4)?|VolumeEquilibrium|VolumeOptical|VolumeHydro(Walls)?)[.]'
```
