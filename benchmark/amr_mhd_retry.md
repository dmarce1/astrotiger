# Private 3D CT pressure recovery diagnostic

This experiment runs only in [check_amr_mhd_volume](../tests/check_amr_mhd_volume.cpp).
The solver, public problem list, defaults and uniform finite-volume cases
are unchanged. The original [sustained failures](amr_mhd_rotor.md) remain
reproducible with the diagnostic's default settings. The
[current-sheet follow-up](amr_mhd_sheet.md) adds a separate
`--sheet-retry` control and checks both localities at terminal rejection.

## Motivation and scope

[Wu and Shu](https://arxiv.org/abs/1807.00246) combine a locally
divergence-free DG formulation, a positivity limiter and strong stability
preserving time integration. [Yan, Cao and Wu](https://arxiv.org/abs/2508.08913)
explain how changing the magnetic modes in individual cells can break normal
continuity. Their central DG scheme handles positivity and the magnetic
constraint together. Neither result proves positivity for this DG3 CT update.

The diagnostic follows the idea of checking a failed step before a local
correction, as in [Vilar's a posteriori DG work](https://vilar.perso.math.cnrs.fr/docs/papiers/DG_FR.pdf).
[Zala, Kirby and Narayan](https://arxiv.org/abs/2106.08316) express bounds
as constraints on polynomial coefficients and discuss preserving a mean.
Here the constraints are on pressure at the actual flux nodes. No close
precedent was found for this precise retry with OctoII's fixed 3D curl.

The original Orszag–Tang calculation first exhausts the solver's physical
retries at t = 0.438383. The last attempted state has a positive mean gas
pressure of 0.177 in the failing cell and pressure −8.56 × 10⁻⁷ at one
volume node. Refining the time step alone has already failed at this point.

## Local correction

The [test helper](../tests/amr_mhd_retry.hpp) acts only after the solver
has rejected the step and restored its last synchronized state. It recognizes
the specific terminal timestep error. All other exceptions propagate.

1. Require admissible cell means and inspect only finest-level cells for
   edits. Their 4³ Lobatto nodes include all native face values. Coarse
   cells also provide subface samples, so this diagnostic leaves their
   coefficients untouched. Evaluate the full tensor-product magnetic curl
   from the original vector potential, including the modes outside the
   total-degree fluid basis.
2. Select a cell only if the minimum of ρ/ρ̄ and p/p̄ across its nodes is at
   most 10⁻⁴ and at least one node has a weak pressure anchor. The anchor
   uses the mean conserved fluid variables and that node's magnetic field.
   A nonphysical anchor or pressure below 10⁻⁴ p̄ qualifies. The two tests
   may be triggered at different nodes. Here p̄ is the pressure evaluated
   from the mean conserved state.
3. Fix all coefficients of density, momentum and magnetic field. At a
   node q, changing the nine nonconstant coefficients e of total energy
   by δe changes pressure by (γ − 1) φ(q)·δe, where φ is the vector of
   nonconstant total-degree Legendre products. For the lowest pressure
   node, take the orthogonal projection in coefficient space

   ```math
   \delta e = \frac{p_* - p(q)}{(\gamma - 1)\,\|\phi(q)\|^2}\,\phi(q),
   \qquad p_* = \bar p / 8 .
   ```

   Re-evaluate at all nodes. Allow up to 32 iterations, requiring a
   minimum pressure of at least 99% of the target and both normalized minima
   above 10⁻⁴. Skip any candidate that fails. The trigger, target and
   iteration bound are experimental choices. The projection redistributes
   energy inside a cell and leaves its integral unchanged.
4. Swap only the accepted nonconstant energy modes into the restored
   state. Retry the normal advance once, retaining its existing CFL,
   positivity tests and rollback. If there are no eligible edits, propagate
   the original rejection. If the retry fails, swap the saved modes back
   and propagate the failure. The recovery keeps one energy vector and
   cell location per edited cell. It adds no exchange of correction data.

## Reproduce

Use a CPU build with `BUILD_TESTING` and the project's HPX
`OCTOII_AMR_LAUNCHER` set. The short CTest injects a veto on an analytic
linear field, checks exactly which coefficients change, aborts a retry
and compares all restored fields bitwise. It also checks rejection of an
invalid mean, bitwise agreement for a smooth fast wave and one refined
step with no recovery for each of the five magnetic profiles.

```sh
cmake --build build --target check_amr_mhd_volume
ctest --test-dir build -R '^AmrDistributed.MhdVolume$' --output-on-failure
./build/check_amr_mhd_volume --sustain=orszag_tang_3d --solver=hlld --hpx:threads=1 --retry-ct
./build/check_amr_mhd_volume --sustain=mhd_rotor_3d --solver=hll --hpx:threads=1 --retry-ct
```

Run the Orszag–Tang command again with the two-locality HPX launcher,
one worker per locality and `--sites=2`. This also advances an independent
serial reference at each step. The two negative controls below should
exit unsuccessfully on the reference build.

```sh
./build/check_amr_mhd_volume --sustain=orszag_tang_3d --solver=hlld --hpx:threads=1
./build/check_amr_mhd_volume --sustain=current_sheet_3d --solver=hlld --hpx:threads=1 --retry-ct
```

## Reference configuration and controls

The MrCharlie CPU build used GCC 13.3, C++23, `-O1 -march=native`,
`-fno-fast-math -ffp-contract=off` and HPX with one worker per locality.
All profiles used synchronized modal DG3 RK with CT on the unit periodic
cube. The initial width was eight, octree blocks had width two and the
refinement ratio was two with one extra level. The code checks the mesh
every four accepted steps. For Orszag–Tang the threshold was 0.30 and
γ = 5/3. The rotor used threshold 0.08 and γ = 1.4. The current sheet
used explicit tags on both reversals with γ = 5/3.

* The smooth fast wave had identical coefficients and potential after one
  step with and without recovery enabled. The HLL rotor completed t = 0.15
  in 230 steps and seven layout changes with zero corrections. The maximum
  drift of the eight conserved totals was 7.11 × 10⁻¹⁵, as in the
  [original rotor check](amr_mhd_rotor.md).
* The HLLD sheet stopped at t = 0.01770636097 after six steps without
  recovery. With recovery, 16 finest cells changed on a mesh with 1,024
  coarse/fine faces. This shows a successful retry on a mixed mesh. The
  face count alone cannot locate the edits relative to those faces. The
  run still failed after ten steps at t = 0.01948426724, far short of
  t = 10. The two-locality check matched all ten accepted steps, including
  the recovery. In this original test at `1b750ac`, the serial reference
  rejected the next step before the peer call. The sheet stays excluded
  from public AMR.

## Why limit the correction to energy?

Private one-locality pilots first relaxed higher density and momentum
modes and blended higher energy modes toward the linear magnetic-energy
term from the existing 2D limiter. Restricting edits to strictly inadmissible
anchors failed at t = 0.47149. Allowing weak anchors reached t = 0.47740,
where two proposed states failed the actual nodal check. Broad relaxation
of 308 cells at the first rejection made progress very slow and was
stopped near t = 0.44677. A replay combining relaxation and projection
reached t = 0.5, as did projection alone. The latter preserves the entire
density and momentum polynomials and needs only energy modes for undo.
These exploratory comparisons used the state saved at the first rejection.

## Orszag–Tang from the initial data

The unmodified HLLD path again rejected its next step after 346 accepted
steps at t = 0.4383830096. With the energy projection, the one-locality
run completed t = 0.5 in 469 steps and made 12 layout changes, counting
the initial refinement. The mesh ended with 4,096 fine cells. The test
recovered after steps 346, 386, 397, 405, 414, 417, 422, 430, 436, 451
and 459. Across those 11 events it edited 30 cells cumulatively, with
at most six per event. These edits occurred after the mesh had become
fully refined. This case tests earlier mixed-level evolution and later
recovery separately.

The minimum of the two normalized nodal ratios among edited cells was
1.505 × 10⁻⁸ before correction and 0.125 after correction. Over accepted
steps and remaps, the minimum mean density and gas pressure were 0.05218
and 0.01264. The maximum absolute drift across the eight conserved totals
was 7.78 × 10⁻¹⁶. Maximum modal divergence and normal field jump were
7.44 × 10⁻¹⁵ and 6.06 × 10⁻¹⁵ respectively.

The two-locality run matched all nine modal fields and the CT potentials
bitwise against serial after every accepted step and changed mesh. It
also matched the timestep sequence, accepted update counts, layout and
recovery history. Both paths used the same experimental correction.
These checks establish execution parity at this resolution. They provide
no bound between nodes and leave convergence and accuracy open.

| Logical traffic for the complete interval | Bytes | Buffers |
|---|---:|---:|
| One locality | 0 | 0 |
| Two localities, total | 16,910,111,832 | 7,992 |
| Included in the total from the 11 rejected calls | 1,153,060,128 | 528 |

The total counts requests and replies recorded by the MHD solver, excluding
HPX overhead. It includes 3,956,160 remote cell evaluations, 5,962,320
remote face evaluations and 11,256 mixed-level edge visits across owners.
The current-sheet diagnostic now reports terminal failed traffic on
a separate line. Keep this correction experimental
pending stronger controls for cold states and convergence through shocks.
