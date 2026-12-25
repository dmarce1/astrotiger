# Ensman sphere convergence for M1, M2 and M3

[Open the 12-page comparison](ensman_convergence.pdf). Pages 1–4 compare the three models and their mesh sensitivity. Pages 5–9 check refinement, the local closure laws, the numerical flux, the time step and the source. Pages 10–12 show the original solver sequence.

## What persists under refinement?

In both spheres M1 predicts more radial radiation outside the material. M2 and M3 agree much more closely. At 640 shells, matching the numerical flux leaves **86.7%** of the M1–M3 exterior reduced-flux gap in both problems. For the surface radiation temperature, the corresponding ratios are 59.8% for heating and 61.6% for cooling. These ratios measure sensitivity to changing the flux scheme. They do not measure a pure closure fraction.

| Matched 640-shell RMS difference | M1–M2 | M1–M3 | M2–M3 |
| --- | ---: | ---: | ---: |
| Heating, exterior F/(cE) | 0.10552 | 0.11370 | 0.00891 |
| Cooling, exterior F/(cE) | 0.10552 | 0.11374 | 0.00895 |
| Heating, surface radiation temperature (K) | 15.99 | 19.53 | 3.98 |
| Cooling, surface radiation temperature (K) | 38.28 | 46.81 | 10.04 |

- In each sphere the M1–M3 exterior gap is about four times the sum of the models’ last mesh changes. The signed difference profile changes by only 0.0034 RMS from 320 to 640 shells. The smaller M2–M3 difference also stabilizes, changing by about 0.0002 RMS, although the individual solutions are still moving together.
- Evaluating the lower closure on the same 640-shell M3 exterior states gives a **12.18%** relative RMS pressure mismatch for M1 and **0.87%** relative RMS third-moment mismatch for M2 in both problems. These direct tests support a genuine closure contribution to the exterior discrepancy. They compare different moments and do not determine the error against exact transport.
- The surface temperatures remain sensitive to resolution. From 320 to 640 shells, the M1–M3 gap falls from 28.1 to 19.5 K for heating and from 71.2 to 46.8 K for cooling. The corresponding sums of the individual mesh changes are 77.8 K and 205.7 K. A continuum temperature split is still unresolved.

## Experimental design

All runs use AstroTiger `81d0eba17517364ae7d726c6d2618567e9bc4817`, first-order radial finite volumes, physical light speed, the outgoing-hemisphere vacuum face and the published [AstroTiger sphere setup](../radiation_campaign.md). Heating runs to 160,000 s and cooling to 980,000 s. The gas remains at rest. The source switches off for cooling, but its radius still enters the initial solution. See [Ensman (1994)](https://ntrs.nasa.gov/citations/19950034539) for the original problems.

| Series | Shells | Models | Runs | Purpose |
| --- | --- | --- | ---: | --- |
| standard | 40, 80, 160, 320 | M1–M3 | 24 | Unmodified driver. The source fills the first shell. M1 uses HLL. |
| fixed | 80, 160, 320, 640 | M1–M3 | 24 | Fixed core, shared unit-speed Lax–Friedrichs transport. |
| hll | 80, 160, 320, 640 | M1 | 8 | Fixed core with the default M1 flux. |
| half | 160 | M1–M3 | 6 | Same as fixed, with the Courant number reduced from 0.25 to 0.125. |

The controlled radius is 3.125 × 10¹² cm, the original 80-shell source size. It covers one, two, four or eight whole shells. Both the initial flux and potential use this radius. The heating power of 10³⁸ erg/s is distributed uniformly per unit volume throughout the core. Gas temperature is initialized from the shell-averaged radiation energy as in the standard driver. This leaves a small projection dependence on the mesh. The 80-shell native profiles are checked against the controls with the same flux.

The controlled calculations use the same wave speed and thick-cell energy jump scaling for all models. Each model retains its own realizability condition and outgoing-hemisphere closure. The number of times the full jump was needed on optically thick faces is recorded for the controlled Lax–Friedrichs runs. HLL fallback counts were not measured. [Rosdahl & Teyssier (2015), equations 16–17](https://arxiv.org/pdf/1411.6440#page=4) discuss the relationship between flux diffusion and optical depth.

## Measuring convergence

- Profiles in the upper panels use native shell centers. For mesh comparisons, sum the fine-grid conserved fields weighted by shell volume and divide by the total volume of the common shell. Then form radiation temperature, gas temperature, reduced flux f = F/(cE), pressure factor p = P/E and shell-center luminosity L = 4πr²F. The common grid has 80 shells for controlled comparisons and 40 for the standard sequence. The source, flux and time controls always use 80.
- The interior spans 0–1.875, the surface window spans 1.875–2.125, and the outer window spans 2.125–2.5 in units of 10¹⁴ cm. The density jump at 2 lies at a face on every mesh. Extra diagnostics include just the dense side of the transition (1.875–2), all of the exterior (2–2.5), and the entire domain.
- RMS differences use shell volumes as weights. Each refinement change compares N with N/2. The observed slope is log₂ of the preceding change divided by the current change. A negative slope indicates a growing change. The two models’ individual mesh changes can be large but correlated. We show both their sum and the RMS change of their signed difference profile. Neither provides a rigorous continuum bound.
- The matched-flux ratio divides the fixed M1–M2 or M1–M3 RMS gap by the corresponding gap with HLL for M1, holding the physical source fixed. It can exceed unity if the flux error cancels another difference. It cannot assign a unique fraction of the observed gap to closure.
- For a separate local test, evaluate the M1 pressure law on M2 or M3 energy and flux. Evaluate the gray M2 third moment on M3 energy, flux and pressure using a 64-node positive Gauss–Legendre fit. Compare with the moment evolved by the higher model in the very same native shell. Page 6 divides RMS differences of these normalized moments by the RMS of the evolved normalized moment. See [Monreal & Frank, equation 30](https://arxiv.org/pdf/0812.3063). These are constitutive mismatches on the computed states. An independent transport solution would be needed to rank accuracy.
- The interior optical depth per shell is 2975/N, or 4.65 even at 640 shells. Given the sharp opacity jump, the unresolved layer and the observed nonmonotone trends, we avoid extrapolating a continuum temperature. [NASA’s grid refinement guidance](https://www.grc.nasa.gov/www/wind/valid/tutorial/spatconv.html) describes the asymptotic check needed for extrapolation.

## Reproducing the study

Build the standard executable at the revision above. In a separate clean source copy of the same revision, apply [controls.patch](tools/controls.patch) with `git apply` and build the `astrotiger` target with the same configuration. The patch is an experimental driver for this benchmark only. It requires an aligned multiple of 80 shells and uses `ENSMAN_STUDY` to select the control. The shipped solver is unchanged. The measurements used a GCC 15.2 Release build on Sagan with native optimization, 64 polar nodes, one worker and the HPX process mask. No timings are inferred.

From this comparison directory, with NumPy and Matplotlib installed, run

```bash
export ASTROTIGER=/absolute/path/to/standard/astrotiger
export TEST_DRIVER=/absolute/path/to/patched/astrotiger
export STUDY="$(mktemp -d)"
export RESULTS="$STUDY/runs"
bash tools/run.sh
python3 tools/plot.py
```

The default run covers all 62 cases. For an individual calculation pass a tuple such as `fixed:160:3:cooling` to the shell script. With the raw runs in the distribution, leave both output variables unset and run the plotting command alone. It validates end times, step counts, energy budgets, admissibility, common initial states and the 80-shell controls before writing the report.

The [run diagnostics](runs.csv) include net escaped energy inferred from the change in total energy plus input. The [refinement table](refinement.csv), [model differences](comparison.csv), [controls](controls.csv), [flux comparison](flux.csv), [local closure tests](closure.csv) and [selected shells](shells.csv) contain the plotted comparisons and extra quantities. The complete raw CSV profiles and console logs are supplied in the study archive.
