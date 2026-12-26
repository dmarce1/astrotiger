# Ensman sphere convergence for M1, M2 and M3

[Open the 16-page study](ensman_convergence.pdf). Start with **pages 13–16** for temperatures in the last dense shell, a layer of fixed thickness, grid-to-grid changes and profiles around the density jump. Pages 1–6 show the exterior and surface comparisons through 10,240 shells. Pages 7–12 cover the numerical flux, time step, central source and standard driver.

## Have surface temperatures converged?

**The surface radiation temperature still changes substantially at 10,240 shells.** In all six sequences, doubling the number of shells from 5,120 to 10,240 lowers the radiation temperature in a fixed layer immediately inside the surface. The drop is larger than on the preceding refinement and more than twice the spread across the three models on the finest grid.

| Sphere | Model | 1,280 (K) | 2,560 (K) | 5,120 (K) | 10,240 (K) | Last change (K) |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Heating | M1 | 617.0 | 712.1 | 692.7 | 665.1 | −27.6 |
| Heating | M2 | 605.1 | 699.1 | 680.4 | 654.4 | −26.0 |
| Heating | M3 | 608.3 | 701.9 | 682.2 | 655.1 | −27.1 |
| Cooling | M1 | 1,455.6 | 1,673.2 | 1,633.6 | 1,569.8 | −63.8 |
| Cooling | M2 | 1,427.1 | 1,642.3 | 1,604.2 | 1,544.4 | −59.9 |
| Cooling | M3 | 1,434.8 | 1,649.0 | 1,608.6 | 1,545.9 | −62.7 |

The table uses radiation energy averaged by volume over the same 1.953125 × 10¹¹ cm just inside the surface. Changes are computed before rounding. On the finest grid the radiation temperature spans 10.66 K across models in heating and 25.43 K in cooling. M2 and M3 differ by only 0.65 K and 1.54 K in this layer.

The gas temperature in that layer changes by at most 0.067 K (heating) and 1.49 K (cooling) on the last refinement. All three models agree within 0.02 K. The last dense shell samples progressively closer to the surface and still shows much larger changes. Its gas temperature drops by about 5.7 K in heating and 55 K in cooling, and its radiation temperature drops by 56–57 K and 130–133 K respectively.

Across the wider surface region, the latest refinement changes the radiation temperature by **24.7–26.6 K RMS** for heating and **57.5–62.0 K RMS** for cooling, or 2.17–2.35% of the coarser profile RMS. These exceed the preceding changes of 21.1–21.7 K and 47.0–48.3 K. The largest local changes occur in the first exterior bin and reach 53.2 K and 124.3 K. Both grids in this last comparison have less than one optical depth per dense cell, so the thick-cell correction is inactive throughout both runs.

## What persists between closures?

The three radiation profiles shift together. On the original 80-shell comparison partition, the M1–M3 surface radiation temperature gap falls from 19.12 to 17.13 K RMS for heating and from 44.94 to 40.29 K RMS for cooling. The RMS changes in the signed difference profiles are 2.01 and 4.69 K. The analogous M2–M3 gaps fall from 4.30 to 4.09 K and from 10.14 to 9.65 K, with changes in the difference profiles of 0.24 and 0.58 K. Shared numerical errors can cancel in the differences, so these measurements cannot assign a unique percentage of a temperature gap to closure.

| Matched 10,240-shell RMS difference | M1–M2 | M1–M3 | M2–M3 |
| --- | ---: | ---: | ---: |
| Heating, exterior F/(cE) | 0.10430 | 0.11612 | 0.01227 |
| Cooling, exterior F/(cE) | 0.10430 | 0.11612 | 0.01227 |
| Heating, surface radiation temperature (K) | 13.15 | 17.13 | 4.09 |
| Cooling, surface radiation temperature (K) | 30.92 | 40.29 | 9.65 |

At 10,240 shells, changing M1 from its default HLL flux to the same nominal Lax–Friedrichs flux as M2 and M3 reduces the M1–M3 surface RMS gap from 29.98 to 17.13 K in heating and from 70.81 to 40.29 K in cooling. The exterior reduced-flux gap retains 97.7% of its HLL value in each sphere. The flux scheme still matters for surface temperatures.

M1 continues to predict more radial radiation outside the material. Evaluating the lower closures on the same M3 exterior states at 10,240 shells gives an 11.03% relative RMS pressure mismatch for M1 and a 0.73% third-moment mismatch for M2 in each sphere. These tests compare different moments. A transport reference would be needed to rank model accuracy.

## Measuring the surface

The density changes at R = 2 × 10¹⁴ cm, on a mesh face at every resolution. Gas and radiation temperatures are distinct. All radiation temperatures derive from E = aᵣT⁴. No value is interpolated across the jump.

- **Adjacent shells.** Record the last dense shell and first exterior shell on the native grid, centered at R ± Δr/2. These temperatures approach the surface from either side as the mesh changes. The distance to R therefore varies with resolution.
- **Fixed layers.** For the last four grids, average the conserved fields over the same 1.953125 × 10¹¹ cm on each side of R. This includes one, two, four or eight cells and spans 2.324 dense mean free paths. For comparison, the same construction on the 80-shell partition spans 37.188 mean free paths on the inner side. It can hide changes in the surface profile.
- **Successive grids.** [Surface refinement](surface_refinement.csv) uses the surface region from 1.875 to 2.125 × 10¹⁴ cm. Restrict each fine solution to the preceding mesh first. Compute the volume-weighted RMS and L1 temperature changes, the relative RMS change (normalized by the coarser temperature RMS), and the largest cell change in that region. This resolves more of the layer at each step. The earlier [comparison](comparison.csv) and [refinement](refinement.csv) tables retain their fixed 80-shell projection for direct comparison with the first study.

| Shells | Δr (cm) | Dense optical depth per cell | Thick-cell jump multiplier |
| ---: | ---: | ---: | ---: |
| 640 | 3.90625 × 10¹¹ | 4.648 | 0.0463 |
| 1,280 | 1.953125 × 10¹¹ | 2.324 | 0.1851 |
| 2,560 | 9.765625 × 10¹⁰ | 1.162 | 0.7405 |
| 5,120 | 4.8828125 × 10¹⁰ | 0.581 | 1.0000 |
| 10,240 | 2.44140625 × 10¹⁰ | 0.291 | 1.0000 |

For the matched Lax–Friedrichs runs the energy jump is multiplied by min(1, 1/τ²), subject to a realizability check. Here τ is the cell width times the smaller opacity at the face. The material interface therefore sees the thin-side flux at all resolutions. In the dense interior the coefficient of numerical diffusion scales as Δr times the jump multiplier, which first rises and then falls with refinement. The last two grids are both below unit optical depth. One refinement in that regime is insufficient to estimate an asymptotic convergence rate or extrapolate the surface temperature. See [Rosdahl and Teyssier, equations 16–17](https://arxiv.org/pdf/1411.6440#page=4) on numerical diffusion and [NASA’s grid refinement guidance](https://www.grc.nasa.gov/www/wind/valid/tutorial/spatconv.html) on testing for an asymptotic regime.

## Experimental design

All runs use the AstroTiger sphere implementation at `81d0eba17517364ae7d726c6d2618567e9bc4817`, first-order radial finite volumes, physical light speed, the outgoing-hemisphere vacuum face and the documented [AstroTiger sphere setup](../radiation_campaign.md). Heating runs to 160,000 s and cooling to 980,000 s. The gas remains at rest. The source switches off for cooling, but its radius still enters the initial solution. See [Ensman (1994)](https://ntrs.nasa.gov/citations/19950034539) for the original problems.

| Series | Shells | Models | Runs | Purpose |
| --- | --- | --- | ---: | --- |
| standard | 40, 80, 160, 320 | M1–M3 | 24 | Unmodified driver. The source fills the first shell. M1 uses HLL. |
| fixed | 80, 160, 320, 640, 1280, 2560, 5120, 10240 | M1–M3 | 48 | Fixed core, shared unit-speed Lax–Friedrichs transport. |
| hll | 80, 160, 320, 640, 1280, 2560, 5120, 10240 | M1 | 16 | Fixed core with the default M1 flux. |
| half | 160 | M1–M3 | 6 | Same as fixed, with the Courant number reduced from 0.25 to 0.125. |

The controlled radius is 3.125 × 10¹² cm, the original 80-shell source size. It covers one to 128 whole shells as the resolution doubles. Both the initial flux and potential use this radius. The heating power of 10³⁸ erg/s is distributed uniformly per unit volume throughout the core. Gas temperature is initialized from the shell-averaged radiation energy as in the standard driver. This leaves a small projection dependence on the mesh. The 80-shell native profiles are checked against the controls with the same flux.

The fixed and half-step calculations use the same wave speed and thick-cell energy jump scaling for all models. Each model retains its own realizability condition and outgoing-hemisphere closure. The number of times the full jump was needed on optically thick faces is recorded for the controlled Lax–Friedrichs runs. HLL fallback counts were not measured. [Rosdahl & Teyssier (2015), equations 16–17](https://arxiv.org/pdf/1411.6440#page=4) discuss the relationship between flux diffusion and optical depth.

## Comparing closures on a common grid

- Profiles in the upper panels use native shell centers. For mesh comparisons, sum the fine-grid conserved fields weighted by shell volume and divide by the total volume of the common shell. Then form radiation temperature, gas temperature, reduced flux f = F/(cE), pressure factor p = P/E and shell-center luminosity L = 4πr²F. The common grid has 80 shells for controlled comparisons and 40 for the standard sequence. The source, flux and time controls always use 80.
- The interior spans 0–1.875, the surface window spans 1.875–2.125, and the outer window spans 2.125–2.5 in units of 10¹⁴ cm. The density jump at 2 lies at a face on every mesh. Extra diagnostics include just the dense side of the transition (1.875–2), all of the exterior (2–2.5), and the entire domain.
- RMS differences use shell volumes as weights. Each refinement change compares N with N/2. The observed slope is log₂ of the preceding change divided by the current change. A negative slope indicates a growing change. The two models’ individual mesh changes can be large but correlated. We show both their sum and the RMS change of their signed difference profile. Neither provides a rigorous continuum bound.
- The matched-flux ratio divides the fixed M1–M2 or M1–M3 RMS gap by the corresponding gap with HLL for M1, holding the physical source fixed. It can exceed unity if the flux error cancels another difference. It cannot assign a unique fraction of the observed gap to closure.
- For a separate local test, evaluate the M1 pressure law on M2 or M3 energy and flux. Evaluate the gray M2 third moment on M3 energy, flux and pressure using a 64-node positive Gauss–Legendre fit. Compare with the moment evolved by the higher model in the very same native shell. Page 6 divides RMS differences of these normalized moments by the RMS of the evolved normalized moment. See [Monreal & Frank, equation 30](https://arxiv.org/pdf/0812.3063). These are constitutive mismatches on the computed states. An independent transport solution would be needed to rank accuracy.

## Acceleration and verification

The finest cooling calculation advances 10,240 shells through 4,813,564 steps. Direct gray entropy inversions dominate the cost. [Monreal and Frank, section 4](https://arxiv.org/pdf/0812.3063#page=9) interpolate the normalized angular moment to reduce this cost. [Pope (1997)](https://tcg.mae.cornell.edu/pubs/Pope_CTM_97.pdf) describes local reuse of nonlinear maps in a different physical application. We found no published verification of this particular optimization for the two Ensman spheres.

For fourteen extended M2 and M3 runs, [cache.patch](tools/cache.patch) stores one quadratic Taylor expansion per shell. It uses the production 64-node entropy solve at the expansion point. For moment order N, define b = (1, μ, …, μᴺ), s = bᵀα and let brackets denote the polar quadrature. The normalized inputs u = ⟨b s⁻⁴⟩ have fixed first entry 1. For changes δu with zero first entry, the cached next moment is

- G = 4⟨b bᵀ s⁻⁵⟩ and g = G⁻¹ 4⟨b μᴺ⁺¹ s⁻⁵⟩
- M(u + δu) ≈ M(u) + gᵀδu + 10⟨(μᴺ⁺¹ − gᵀb) s⁻⁶ (bᵀG⁻¹δu)²⟩

This comes from differentiating the quadrature constraints twice. The expansion radius in the largest absolute normalized input change is 3 × 10⁻⁶ for |F/(cE)| below 0.2 and 3 × 10⁻⁷ otherwise. Outside that radius the code calls the original closure again. It disables reuse near the boundary of realizability, when a multiplier is unavailable, and on a failed Gram solve. The outgoing boundary flux is always evaluated directly. The original source update, time step, 64 nodes and all energy and face checks remain in place.

The [validation table](cache_validation.csv) compares whole runs with direct closure at every step against the accelerated solver, for both models at 1,280 shells during heating and 160 shells during cooling. The main dataset keeps the direct solutions at those sizes. For each accelerated run, every 32,749th reuse is checked against the original angular solve at that exact state. A normalized moment mismatch of 2 × 10⁻¹² or larger aborts the calculation. These checks sample the approximation and do not provide an error bound on every shell.

The acceleration was used at 1,280 shells for cooling and at 2,560, 5,120 and 10,240 for both spheres, for M2 and M3 only. Across these fourteen runs, 4,629,513 sampled comparisons had a largest absolute error below 1.48 × 10⁻¹³ in the normalized moment. Over all four validation repeats the largest radiation-temperature difference was below 4.54 × 10⁻¹¹ K and the largest gas-temperature difference was below 1.68 × 10⁻¹⁰ K. The benchmark uses the pinned sphere code throughout and does not validate subsequent production changes.

## Reproducing the study

Use the pinned source revision above. Build the standard executable and, in a separate copy, apply [controls.patch](tools/controls.patch) with `git apply` and rebuild the `astrotiger` target. For the faster runs build a third copy with both controls.patch and [cache.patch](tools/cache.patch), in that order. Every build uses the same settings. This study used Sagan, GCC 15.2 Release with native optimization, 64 polar nodes for each higher model, a single HPX worker per process and the HPX process mask. The benchmark patches are separate from the production code.

With the complete archive, leave `STUDY` and `RESULTS` unset and run `python3 tools/plot.py` from this directory. The scripts use NumPy and Matplotlib. They check solver end times, step counts, energy budgets, angular realizability, initial data, the matching 80-shell controls, face counts and the cache diagnostics.

To regenerate the profiles in an empty directory and then plot them, run

```bash
export ASTROTIGER=/absolute/path/to/standard/astrotiger
export TEST_DRIVER=/absolute/path/to/controlled/astrotiger
export CACHE_DRIVER=/absolute/path/to/cached/astrotiger
export STUDY="$(mktemp -d)"
export RESULTS="$STUDY/runs"
bash tools/run.sh
python3 tools/plot.py
```

The default schedule above runs 94 scientific cases and four validation repeats. Omit `CACHE_DRIVER` for a slower direct-only schedule without the four repeats. To run an individual case pass a tuple such as `fixed:10240:3:cooling` to the shell script. Full runs use physical light speed. The prescribed source, gas and radiation energies are all included in the energy accounting.

### Files

- [Surface temperatures](surface.csv) include the inner and outer averages, signed jump, and changes of each fixed layer with refinement. Native shells move with refinement, so their fixed-layer changes are blank. [Surface refinement](surface_refinement.csv) uses pairwise restriction.
- [Run diagnostics](runs.csv) include net escaped energy inferred from input and the change in total energy. The [closure verification](cache_validation.csv) compares accelerated and direct profiles.
- [Refinement](refinement.csv), [model differences](comparison.csv), [controls](controls.csv), [flux comparison](flux.csv), [local closure tests](closure.csv) and [selected shells](shells.csv) preserve the earlier diagnostics. The selected dense shell is the second-to-last dense bin of the fixed 80-shell partition. Use `surface.csv` for measurements directly beside the interface.
- The distribution archive includes all 98 CSV profiles and console logs. The repository keeps the report, summary tables, scripts and isolated driver patches.
