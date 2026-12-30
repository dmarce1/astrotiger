# Replaying dense white-dwarf fuel

[Mehta et al., §III.1.2](https://arxiv.org/html/2602.23414v1#S3.SS1.SSS2)
report compression from 1.6 × 10⁷ to 1.1 × 10⁸ g cm⁻³ and successive
temperatures near 10⁷, 6 × 10⁸ and 5.5 × 10⁹ K. Those extrema do not
define a trajectory. Use the measured knots, including every resolved peak,
and retain the initial mass fractions. No heating from replay feeds back
into OctoII. The live network and the default [fixed-Ye
replay](../tools/supernova/NETWORK.md) are unchanged.

## Method

[Bravo (2020), §6](https://arxiv.org/pdf/2002.08486#page=9) examined
switching between a kinetic network and nuclear statistical equilibrium
(NSE), including uncertainty about entry and exit conditions. Here we
retain kinetic evolution during both heating and cooling. A short spike
can burn fuel without establishing NSE. We test the asymptotic composition
separately, following the [pynucastro kinetic and equilibrium
comparison](https://pynucastro.github.io/pynucastro/NSE-direct-integration.html).

For Y = X/A, each net forward stoichiometric column S subtracts reactants
and adds products. The forward flux coefficient includes density powers
and inverse factorials for identical reactants. With atomic masses m,
ground-state degeneracies g, normalized partition functions G, and
positive binding energies B, use the ideal molar weights

    Wᵢ = (mᵢ / (Aᵢ ρ)) gᵢ Gᵢ (mᵢ kT / (2π ℏ²))^(3/2) exp(Bᵢ / kT)
    C_reverse = C_forward exp(−Sᵀ log W).

The proton and neutron chemical potentials cancel because both charge
and baryon number are conserved in each strong reaction. Compute log W
directly. Each pair uses the exothermic REACLIB fit. Derive the inverse
by [detailed balance](https://pynucastro.github.io/pynucastro/derived-rates.html)
in place of the independently fitted reverse. The network evolves through
the approach to equilibrium and freeze-out without resetting any X.
Pair the entire reactant and product lists, keeping spectators. For
example, d + p ⇌ n + p + p and d ⇌ n + p have equal stoichiometric
changes but distinct rates. Subtract each inverse flux before summing.

Apply [Kushnir (2019), Eq. 17](https://arxiv.org/pdf/1806.01286#page=8)
to each direction independently. For reactant charges Z, the log enhancement
is Σ f(Z) − f(Σ Z) with the Chabrier–Potekhin 1998 liquid free energy
in units of kT. This includes the three-body triple-alpha reaction.
Recompute the electron number density from ρ Nₐ Σ Zᵢ Yᵢ. There is no
quantum screening correction.

The pinned [Microphysics sn160](https://github.com/AMReX-Astro/Microphysics/tree/99b9b47cdb6d0d459deefeacdd4d78639bbd5f93/networks/sn160)
provides 168 tabular weak transitions including free nucleons. These use
FFN and Langanke–Martínez-Pinedo with [the latter taking
precedence](https://pynucastro.github.io/pynucastro/tabulated-weak-rates.html).
Interpolate log₁₀ λ and log₁₀ neutrino energy loss per parent bilinearly
in log₁₀(ρ Ye) and log₁₀ T. Integrate both the energy loss and the
independent charge increment Σ (Zdaughter − Zparent) λ Yparent.
Require the latter to match the change in Σ Zᵢ Yᵢ within 10⁻⁹.
Only the approximate Newton matrix holds Ye constant. The right-hand
side updates screening and weak rates on each evaluation.

Report energy in erg/g. The mass defect uses atomic masses including
electrons, subtracting a common mass per baryon before differencing.
Subtract the time-integrated escaping weak neutrino energy for the net
nuclear source. This excludes plasma neutrino cooling, changes in the
thermal electron EOS, hydrodynamic work and subsequent radioactive
power. The 16 additional analytic REACLIB weak channels lacking tabulated
neutrino losses are omitted. Treat this as short-duration fuel replay,
unsuitable for following long-lived decays or a neutronizing remnant.
Here the iron group means 22 ≤ Z ≤ 30, inclusive.

## Usage and data contract

Use the [same Microphysics source](../tools/supernova/NETWORK.md#setup)
as fixed-Ye replay. Install [pynucastro 3.2.0](https://pypi.org/project/pynucastro/3.2.0/)
in the Python environment with NumPy and SciPy. The dense solver streams
the hash-checked low-temperature FRDM partition function table from that
distribution. It interpolates log G with a cubic spline in T₉. G = 1
for nuclei without a tabulated partition function. The independent
reference script imports the full package.

For an all-matter inventory in grams and ergs, run

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -B -m tools.supernova.dense run/tracers.bin --freeze-cold
```

This command reads one tracer at a time. It reports the mass-weighted
mean Ye, its change, and integrated totals only after all seeds succeed.
For individual tracer diagnostics, use

```python
from tools.supernova.dense import replay
from tools.supernova.ejecta import History

data = History("tracers.bin")
for trace in data:
    knots = zip(data.times, trace.rows[:, 6], trace.rows[:, 7])
    burn = replay(knots, trace.initial, freeze_cold=True)
    print(trace.id, trace.mass, burn.frozen_s, burn.ye, burn.heating_erg_g,
          burn.x["ni56"], burn.iron_group)
```

Preserve the O2TRAC01 row order and seed fractions. Use `dense=True` on
`ejecta.replay` or `ejecta.remap` to opt in for every tracer, including
bound matter. Those functions return the same isotope mapping or shell
model as before. Use `dense.replay` above for per-tracer energy and
charge diagnostics. Always treat a failed tracer as an incomplete run.
Never total a partially replayed file. Multiply mass fractions by tracer
grams before summing and integrate on the full clock before classifying
ejecta. A hot inventory still includes material subject to further burning.

Accept finite increasing seconds, 25 ≤ ρ ≤ 1.1 × 10⁸ g cm⁻³, and
10⁷ ≤ T ≤ 6 × 10⁹ K for active burning. Limit elapsed time to 100 s and
cumulative time at or above 5 GK to 1 s. Also require the weak table
bounds and Γ ≤ 160 for every compound charge used in screening.
These are conservative engineering limits for the controls below.
They do not imply uniform accuracy across that box. In particular,
hot diluted histories, long burning times and fast unresolved compression
require independent controls. Reject an unmeasured tail or missing shock
samples during data preparation. The solver cannot detect a peak that
was never recorded. Resolve shocks and late reheating with additional
accepted measurements, and refine the sampling separately from solver
steps and tolerances.

Use initial He/C/O mass fractions with at most 0.025 additional ²²Ne
within the normalized total. `freeze_cold=True` explicitly permits a
pristine cold start at positive density and temperature. Only this
inactive prefix can lie below the lower density or temperature limit.
Check the interpolated crossing before evaluating rates. With no helium, keep the initial
composition through 200 MK. In helium-bearing fuel use 100 MK and
require ρ ≤ 10⁷ g cm⁻³ throughout the frozen interval. Split the first
upward crossing by linear interpolation. Freeze no later cold material,
including unstable ash. A cold or dilute point outside the subsequent
rate coverage is an error. The defaults do not freeze any segment.

As in the original solver, each accepted knot restarts BDF with local
time and linear ρ and T. The absolute tolerance is 10⁻¹⁴ in X. Reject
raw mass drift above 10⁻⁹ or X below −10⁻¹¹ before removing smaller
negative noise and normalizing. No sample is moved to a table edge.

## Reproducing the controls

With the pinned inputs available, run from the source root

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -BXdev tests/check_supernova_dense.py -v
python3 -BO tests/check_supernova_dense.py -v
NUMBA_DISABLE_JIT=1 python3 -B tests/reference_supernova_dense.py
python3 -B tests/check_supernova_network.py -v
```

The dense suite exercises the [published nickel and cobalt weak-rate
example](https://pynucastro.github.io/pynucastro/electron-capture-example.html),
a cold start and a crossing, clocks and coverage errors, complete-mass
accounting, and the repository's existing cooling control. An error in
a late tracer invalidates the whole inventory. The hot tests are
constant baths with equal initial carbon and oxygen by mass. Holding
temperature fixed exchanges energy with the bath. These tests measure
the nuclear source at prescribed conditions.

The independent calculation uses pynucastro's screened `NSENetwork`.
It augments sn160 with nuclei of known spin and mass at 20 ≤ Z ≤ 32,
2Z − 1 ≤ A ≤ 2Z + 10, links tabular weak rates on that set, and solves
for equilibrium at each explicit midpoint weak step. It uses the full
composition to evaluate the weak source and neutrino loss, with two
and four steps over 50 ms. The reference shares nuclear data and the
Coulomb model. Its equilibrium solver, isotope set, weak interpolation,
charge integration and energy accounting are independent of the BDF
replay. This comparison tests approach to equilibrium, with a finite
induction time in the kinetic calculation. It cannot establish an
independent uncertainty in the underlying reaction data.

## Measured scope

At 1.1 × 10⁸ g cm⁻³, 5.5 GK, 50 ms, starting at Ye = 0.5, the
following are **hot endpoint mass fractions**. Neither the peak
coincidence nor the duration is inferred from the binary. The two
switch-off rows change one feature of the dense model at a time.
The original fixed-Ye solver rejects this density.

| Calculation | Ye | Net heat (erg/g) | Weak ν loss (erg/g) | X(⁵⁶Ni) | X(iron group) |
|---|---:|---:|---:|---:|---:|
| Screened kinetic sn160 | 0.499889688 | 6.833004e17 | 2.74358e14 | 0.429044 | 0.951001 |
| Screened NSE, 227 nuclei, 250 weak rates | 0.499887027 | 6.832592e17 | 2.84668e14 | 0.429105 | 0.951333 |
| Weak reactions off | 0.500000000 | 6.824553e17 | 0 | 0.431798 | 0.950775 |
| Screening off | 0.499891751 | 6.726695e17 | 2.69398e14 | 0.387757 | 0.932257 |

* The kinetic calculation differs from the NSE reference by +2.66 × 10⁻⁶
  in Ye, +0.0060% in heat, −3.62% in neutrino losses, −0.0000617 in
  nickel and −0.000333 in the iron group. The four-step reference changes
  Ye by −1.83 × 10⁻¹⁰ and nickel by −4.61 × 10⁻⁹ relative to two steps.
  The largest |forward − reverse| / (forward + reverse) over 721 pairs
  at the reference composition is 1.785 × 10⁻⁵.
* Including weak reactions lowers Ye by 0.0001103 and nickel by 0.002755
  (0.64% relative), raises iron-group X by 0.000226 and adds 0.124% to
  net heat. In this bath a fixed Ye estimate suffices for a 1% heat
  or bulk nickel budget. It misses a 0.1% nickel target and cannot
  measure neutronization. Including screening adds 1.58% to heat,
  0.04129 to nickel and 0.01874 to iron-group X. These effects far
  exceed the integration differences.
* Changing relative tolerance from 10⁻⁷ to 10⁻⁸, imposing 100 µs maximum
  internal steps, and restarting at the midpoint give respective
  Σ|ΔX| of 1.12 × 10⁻⁸, 1.36 × 10⁻⁸ and 1.76 × 10⁻⁹. Across all three,
  |ΔYe| < 10⁻¹² and fractional heat changes are below 8 × 10⁻¹⁰.
* At the upper guard of 6 GK for 1 s at the same density, the endpoint
  Ye is 0.4972581, heat 6.024 × 10¹⁷ erg/g and X(⁵⁶Ni) 0.14823.
  This is a numerical boundary test. Do not extrapolate the 50 ms
  reference error to this much longer exposure.

For a separate published equilibrium check, [Kushnir (2019), Tables 2
and 5](https://arxiv.org/pdf/1806.01286#page=10) gives a C/O
Chapman–Jouguet state with upstream density 3 × 10⁷ g cm⁻³,
compression 1.6743 and T = 5.866 GK. At that **downstream** density,
holding Ye = 0.5 for 50 ms gives release 5.19583 × 10¹⁷ erg/g and
1/ΣY = 17.0654, against 5.197 × 10¹⁷ erg/g and 17.07. This tests energy
and mean mass at the specified state. No detonation speed is calculated.

### Cold fuel, cooling and recorded samples

At 1.1 × 10⁸ g cm⁻³ the unfrozen C/O control at 200 MK over 100 s
has unchanged Ye and release below 1 erg/g. At 600 MK over 50 ms it
gives about 7.47 × 10⁶ erg/g with unchanged Ye to 10⁻¹⁰. For pure
helium at 10⁷ g cm⁻³ and 100 MK over 100 s, full integration consumes
2.25 × 10⁻⁸ in X(He) and releases 1.31 × 10¹⁰ erg/g. Freezing this
case omits that small but finite source. Use active integration when
the omitted energy matters and the rates cover the trajectory.

The existing cooling control starts at 10⁷ g cm⁻³ and 5 GK with
C/O/²²Ne = 0.475/0.5/0.025. At its 10 s test knot the
dense calculation gives Ye 0.49883581, net heat 7.78721 × 10¹⁷ erg/g,
X(⁵⁶Ni) 0.886406 and X(iron group) 0.984016. Turning off weak rates
gives 0.49886364, 7.78662 × 10¹⁷, 0.887950 and 0.983975 respectively.
The dense solver explicitly **rejects the full control** at 30 s
(ρ ≈ 2.96 g cm⁻³, outside active weak coverage). The original solver
still completes the full 100 s and gives X(⁵⁶Ni) 0.876819. These
different endpoint times preclude using their difference to infer
the effect of weak reactions.

On the reduced cold DWD inputs at driver revision `a4a85ef4`, each
of six O2TRAC01 files retained all 96 seeds, totaling
3.181552000069135 × 10³³ g per file. The 20 ns restart matched its
continuous file byte for byte. The 20 µs runs at 10, 5 and 2.5 µs
steps all retained the seed composition to Σ|ΔX| ≤ 5.56 × 10⁻¹⁷ per
tracer with the explicit cold option. The highest sampled temperature
was 45.23 MK. All inventories had zero heat, ΔYe, ⁵⁶Ni and iron-group
mass. This verifies the cold path, including dilute seeds down to
0.00422 g cm⁻³. It does not resolve a burning front.

A measured shock, expansion and late reheating sequence has yet to
be supplied. A production yield needs those complete trajectories,
a comparison against an independent time-dependent calculation through
freeze-out, and separate convergence of tracer mass, sampling cadence
and hydro resolution. The bath and cold controls alone cannot justify
production yields or any extension through unvalidated low-density ash.
