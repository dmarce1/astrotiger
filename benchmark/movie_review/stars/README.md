# Three neutron-star experiments with BSk24

This single-process movie driver evolves an isolated star, a head-on binary
and a close eccentric binary. The mass labels refer to **isolated** stars.
The binary calculations evolve the matter and geometry together. None of
the stars is moved by hand.

## Physical assumptions

* In units G = c = M☉ = 1, OctoII's central rest density 0.00109478934
  gives an isolated gravitational mass of 1.4, isotropic radius 7.04666
  and baryon mass 1.53823. The circumferential radius is about 12.58 km.
  The spherical TOV solution has a Schwarzschild exterior. We use the
  [CompOSE PCP(BSk24) cold table](https://compose.obspm.fr/eos/253)
  as imported by OctoII. See also [Pearson et al.](https://arxiv.org/abs/1903.04981).
* Thermal pressure is (Γₜₕ − 1) ρ (ε − εcold) with Γₜₕ = 1.75.
  [Figura et al.](https://arxiv.org/abs/2005.08691) test this type of
  approximation against other finite-temperature EOSs.
  [Bauswein et al.](https://arxiv.org/pdf/1302.6530#page=9) include
  BSk20 and BSk21 in a merger survey. These precedents do not calibrate
  Γₜₕ for BSk24. The inset includes numerical dissipation and shock
  heating. It is a pressure map. No temperature, composition evolution,
  magnetic field, viscosity prescription or neutrino transport is inferred.
* [Clark & Laguna, Eqs. 43–45, 51, 57–60 and 66](https://arxiv.org/abs/1606.04881)
  give the extended Bowen–York solution. We integrate the radial moments of
  the isolated conformal enthalpy density on each linear segment. We add
  the two compact energy and momentum sources and their full trace-free
  tensors, including exterior tails. With zero initial K, we solve
  Δψ = −Â²/(8ψ⁷) − 2πÊ/ψ³ by nonlinear relaxation on the actual stretched
  mesh, with reflection and a monopole Robin outer condition. The metric
  starts conformally flat with W = ψ⁻², Ã = ψ⁻⁶ Â and zero shift.
  The initial lapse is the product of the two isolated lapse profiles.
  The recovered cold fluid satisfies e(ρ) + S²/(E+p(ρ)) = E.
  We vary the seed density to match the target baryons per star to 10⁻⁵
  relative, excluding the atmosphere, and check the elliptic residual on
  a frozen iterate. The binary data are approximate. They include an
  initial transient and are not a solution of helical equilibrium.
* The initial momentum points along ±y for centers at ±x. The two binaries
  use zero or equal and opposite transverse momenta, with no radial kick.
  [Gold et al.](https://arxiv.org/abs/1109.5128) discuss encounters between
  the limits of head-on infall and circular inspiral. This setup targets
  a short eccentric merger. It cannot predict a circular waveform,
  remnant lifetime or prompt-collapse threshold.

## Discretization and diagnostics

The [puncture driver](../mergers/README.md) supplies the shared Cartesian
mesh, symmetry rules, derivative operators and FO-CCZ4 reduction. We call
OctoII's Einstein RHS, Valencia stress and geometric source operators at
each SSPRK3 stage. The fluid is cell centered. A common face metric,
limited piecewise-linear reconstruction of rest density, Eulerian velocity
and thermal pressure, and a shared HLL flux advance the five densitized
conserved variables. The isolated star evolves freely without subtracting
its equilibrium residual. This is a separate finite-volume experiment from
the DG equilibrium tests. The binary and isolated runs have fixed outer
metric ghosts and copied fluid primitives. The exterior is coarsely
resolved. Equatorial reflection and either two more reflections or a
half-turn restrict the allowed modes.

The atmosphere has ρ = 10⁻¹⁰. Below a conserved-density threshold of
1.01 times that floor in the local volume element the state is reset.
The recovery repairs an energy deficit at fixed conserved mass and
momentum only when the cold lower bound requires it. A failed update
aborts. The ledger weights input repairs by 1, 1/6 and 2/3, and fluxes by
1/6, 1/6 and 2/3. The history columns are step, time, peak density,
minimum lapse, baryon mass including atmosphere, cumulative signed mass
repair, net outward mass, signed energy repair, volume-weighted RMS
Hamiltonian and momentum constraints, the real and imaginary parts of
∫(x+iy)² dM, integrated excess thermal energy and density of the first
cell next to the origin. The constraint box has half-width 9 + separation/2.
The last two integrals exclude fluid at or below 100 times the floor.
The quadrupole angle is coordinate dependent. Density near the midpoint
is a contact diagnostic and cannot establish the presence of a horizon.

Each slice starts with seven native doubles (n, low x index, h, outer edge,
time, separation and momentum) followed by seven doubles per cell (ρ,
thermal pressure, α, vˣ, vʸ, K, W), x fastest, at the first positive z.
The renderer restores exact symmetry, interpolates in space for display,
and uses the same recorded times and fixed color scales for both cuts.
The grid overlay draws the true faces x(q) = hq + (L − nh)(q/n)⁹ for
integer q, brightening every fourth face. This is a single fixed mesh.

## Reproduce the cuts

From the repository root, with four allocated CPU cores and a recent GCC,
set `OMP_PLACES` to the assigned cores. One worker also works.
The renderer uses Python 3.10+, NumPy, Pillow, DejaVu Sans and FFmpeg with
libx264 and ffprobe. Run all commands in Bash on the same host.

```bash
m=benchmark/movie_review/stars
mkdir -p fine
common=(g++ -std=c++23 -flto=1 -fopenmp -O3 -march=native -fno-fast-math
        -ffp-contract=off -ffunction-sections -fdata-sections -Wl,--gc-sections
        -Wall -Wextra -Isrc -Iinclude -Idata/bsk24 src/{fo_ccz4,tov,bsk24,valencia}.cpp data/bsk24/bsk24_segments.cpp)
"${common[@]}" "$m/check.cpp" -o fine/check
fine/check
"${common[@]}" "$m/evolve.cpp" -o fine/ns
export OMP_NUM_THREADS=4 OMP_DYNAMIC=FALSE OMP_PROC_BIND=TRUE
# Arguments after prefix give n, h, edge, separation, |Py|, steps,
# output interval in steps and dt/h. There are 2n cells per full axis.
fine/ns fine/t 46 .285 72 0 0 304 2 .32 >fine/tov
fine/ns fine/h 46 .61 130 20 0 495 3 .32 >fine/head
fine/ns fine/p 48 .60 200 20 .29 960 5 .32 >fine/orb
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for case in "t tov" "h head" "p orb"; do
    read -r prefix stats <<<"$case"
    python3 "$m/render.py" "fine/$prefix" "fine/$stats" bundle --fps 12
    python3 "$m/verify.py" "fine/$prefix" "fine/$stats" bundle
done
python3 benchmark/movie_review/build.py bundle/gallery.html bundle/movies --mesh bundle/mesh
```

The C++ test compares cold and hot fluid states, fluxes and wave speeds
with the library on a nontrivial metric. It checks slope behavior at both
kinds of extrema, the TOV normalization, and ∂ⱼÂⁱʲ = 8πŜⁱ inside and
outside the star. The renderer checks every recorded field, mass closure,
initial exterior lapse for the isolated star and two consecutive samples
of a dense center for both binaries. The verification script decodes both
complete streams, checks matching durations, compares the central frame
with the poster and requires corrupted histories to fail.

## Resolution check

The pilot grids used the same EOS, mass, separation, momentum and box.
Their arguments after the prefix were `24 .54 72 0 0 160 2 .32`,
`28 .98 130 20 0 312 2 .32` and `28 .98 200 20 .29 580 3 .32`.
The peak-density drift of the isolated star is measured against its
initial sampled maximum. A dense center is the first of two consecutive
outputs where the cell beside the origin exceeds 90% of the instantaneous
maximum. This coordinate diagnostic is distinct from first surface contact.

| Measured quantity | Pilot | Finer cut |
| --- | ---: | ---: |
| Isolated maximum peak-density drift through ≈0.136 ms | 3.77% | 2.37% |
| Head-on dense center (ms) | 0.343 | 0.332 |
| Orbital dense center (ms) | 0.663 | 0.653 |
| Orbital quadrupole angle at dense center | 125.7° | 122.7° |

The finer runs ended at 0.1366, 0.4759 and 0.9079 ms respectively.
Maximum RMS Hamiltonian / momentum residuals in code units were
1.02e-4 / 3.86e-5, 1.04e-4 / 8.95e-5 and 1.01e-4 / 7.06e-5.
The largest accumulated mass repair in absolute value was 8.20e-6 M☉
or less. After accounting for repairs and boundary fluxes the mass
budget closed within 3.4e-13 M☉. Cumulative signed energy repairs reached
up to 4.75e-4 in mass units. The corrected budget tests bookkeeping.
Two grids give a sensitivity check, insufficient to claim a converged
merger time or a physically stable long-duration remnant.
