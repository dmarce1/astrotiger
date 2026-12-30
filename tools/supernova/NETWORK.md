# Replaying an OctoII tracer with 160 isotopes

[Pakmor et al. (2012), §3](https://arxiv.org/pdf/1201.5123#page=3)
recorded temperature and density on a million tracers and postprocessed
them with 384 isotopes. [Boos et al. (2024), §2](https://doi.org/10.3847/1538-4357/ad5da2)
also used a small `aprox13` network in the detonation calculation and
postprocessed the trajectories separately. This tool makes that separation
explicit. Hydro sets the thermodynamic history. The larger network evolves
composition along it without feeding heat back into hydro.

## Setup

Use Python with NumPy and SciPy. Set `OCTOII_MICROPHYSICS` to the
Microphysics source tree fetched for an OctoII `aprox13` build, or the
directory supplied as `FETCHCONTENT_SOURCE_DIR_MICROPHYSICS`. For example,
from the repository root, with `build` pointing to the CMake build directory
and the default FetchContent location, run

```sh
export OCTOII_MICROPHYSICS="$build/_deps/microphysics-src"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -B tests/check_supernova_network.py
```

The code checks both input hashes against
[the pinned sn160 source](https://github.com/AMReX-Astro/Microphysics/tree/99b9b47cdb6d0d459deefeacdd4d78639bbd5f93/networks/sn160)
and reads only `pynucastro.net` and `reaclib_rates.H`. It requires no
runtime download or pynucastro installation.

```python
from tools.supernova.network import network, postprocess, replace_carbon

fuel = {network().by_za[6, 12]: 0.5, network().by_za[8, 16]: 0.5}
fuel = replace_carbon(fuel, 0.025)
history = [(0., 1.e7, 5.e9), (.05, 1.e7, 5.e9), (1., 8.e4, 1.e9)]
history.extend((t, 8.e4 / t**3, 1.e9 / t) for t in (2, 4, 10, 30, 100))
x = postprocess(history, fuel)
print(x["ni56"], x["fe54"], x["ni58"])
```

The example uses an imposed hot plateau followed by cooling. Its explicit
replacement of 2.5% of total mass from carbon by neon reproduces the
**initial mixture** of Pakmor et al. It lowers the electron fraction by
0.025/22. Omit that line for the tracer's actual fuel. Never infer the
initial metallicity from the final hydro ash. Missing species start at zero.
Unknown isotopes, negative fractions or a sum differing from one by more
than 10⁻¹² are errors. Use `network().by_za[Z, A]` for unambiguous mapping,
including `h1` and `n`. The result gives all 160 final mass fractions.

## Equations and limits

Samples are strictly ordered triples of seconds, g cm⁻³ and kelvin. Each
segment has linear density and temperature in time. Keep enough knots
to resolve the temperature peak and cooling. The integration never steps
across a knot. Restarting BDF with local time avoids subtracting large
absolute times during a fast burn.

The [REACLIB equations of Cyburt et al. (2010)](https://doi.org/10.1088/0067-0049/189/1/240)
give the reaction flux in mol g⁻¹ s⁻¹ for each of 1,442 strong and
electromagnetic channels, including reverse rates. With reactant
multiplicities ν and molar abundances Y = X/A, the flux is

```text
F = ρ^(sum ν - 1) × λ(T) × product_i (Y_i^ν_i / ν_i!)
λ = sum_sets exp(a₀ + a₁/T₉ + a₂/T₉^(1/3) + a₃ T₉^(1/3)
                 + a₄ T₉ + a₅ T₉^(5/3) + a₆ ln T₉)
dY/dt = S F,    S_ij = products_ij - reactants_ij,    T₉ = T / 10⁹ K
```

As in [pynucastro's Python networks](https://pynucastro.github.io/pynucastro/python-network.html),
SciPy integrates the stiff system with an analytic Jacobian. The sparse
stoichiometry satisfies AᵀS = ZᵀS = 0. At each knot the solver rejects a
raw mass error above 10⁻⁹ or any X below −10⁻¹¹, clips smaller negative
noise, normalizes and requires the electron fraction to stay within 10⁻⁹
of its initial value. The absolute tolerance in X is 10⁻¹⁴.

Use this approximation for short explosive burns with negligible weak
interactions. The enforced domain is 10⁷ ≤ T ≤ 6 × 10⁹ K and
0 < ρ ≤ 10⁸ g cm⁻³. These are replay limits chosen for this model.
Accuracy also depends on the particular reaction, temperature history and
timescale. By default every sample must lie inside the limits. For cold
initial fuel or late tails, `freeze_cold=True` explicitly assumes zero
reactions below 10⁷ K. It splits intervals at each linear crossing and
retains the last abundance until reheating. This is a modeling assumption
for short supernova trajectories. Verify negligible burning in the omitted
intervals before use. Density and high temperature limits remain in force.

No weak tables are loaded or extrapolated. The model excludes electron
capture, beta decay, screening, partition-function corrections to inverse
fits and switching to nuclear statistical equilibrium. Avoid neutronizing
dense cores, prolonged hot equilibrium, strongly screened regimes and
long-term decay evolution. Radioactive power is handled separately. The
outputs are approximate pre-decay inventories. A stable-isotope yield or
precision ⁵⁶Ni prediction requires testing these physical approximations,
thermal sampling, hydro resolution and tracer convergence.

## Checks

The test compares nine channel fluxes to the published
[pynucastro Pure ReacLib example](https://pynucastro.github.io/pynucastro/alternate-rates.html)
at 1 GK and 10⁶ g cm⁻³ with equal masses of H-1, He-4, C-12, O-16,
Ne-20, Na-23 and Mg-24. This checks the coefficient parser, density
powers, branching and identical-particle factors against an independent
implementation of the same rate library. The test also checks reverse
photodisintegrations and a Jacobian directional derivative.

The controlled trajectory above must produce ⁵⁶Ni and neutron-rich
iron-group material and conserve mass and charge. Tightening relative
tolerance from 10⁻⁷ to 10⁻⁸ must change the combined final mass fractions
by less than 10⁻⁵ in L¹. This measures solver convergence on fixed knots.
An actual merger requires independent convergence in trajectory sampling
and a comparison using a larger network with the appropriate weak physics.
