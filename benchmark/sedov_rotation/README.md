# 3D Sedov blast on fixed and rotating AMR grids

The grid makes a quarter turn about the (1, 1, 1) axis by $t=0.01$.
Each panel compares the spherical mean density with a nonrotating control
at the same allowed refinement depth. The lower panels show rotating
minus fixed at each radius. The panels show the blast out to $r=0.307$.
The [eight-curve overlay](overlay.png) covers the full sampled range to $r=0.5$.

![Mean density and signed differences at one through four refinement levels](sedov_rotation.png)

| Finest spacing | Steps, fixed / rotating | Final cells, fixed / rotating | Fixed peak | Rotating peak | Peak deficit | Max. absolute difference |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1/32 | 140 / 309 | 18,432 / 18,432 | 1.63969 | 1.48705 | 9.31% | 0.17252 |
| 1/64 | 326 / 490 | 54,272 / 72,192 | 2.15676 | 1.97972 | 8.21% | 0.17913 |
| 1/128 | 701 / 977 | 219,136 / 237,952 | 2.67865 | 2.57428 | 3.90% | 0.10437 |
| 1/256 | 1,359 / 1,948 | 900,096 / 953,856 | 2.96916 | 2.92478 | 1.49% | 0.05018 |

With four levels, both profiles peak at the same sampled radius, 0.1775.
The rotating peak is 1.49% lower, down from 3.90% with three levels.
The largest absolute difference occurs just outside the peak at $r=0.185$,
where the rotating profile is higher by 0.05018.
All eight solutions conserve mass 1 and energy 1.00015 to roundoff.

The peak deficit is $1 - \max_r \bar{\rho}_{rot} / \max_r \bar{\rho}_{fixed}$,
expressed as a percentage. The peaks are maxima over the 200 sampled radii.
At level four the radial sample interval is 0.64 times the finest cell width.
The last column compares the two solutions at
the **same** radius. A change in one measure need not imply the same
change in the other. Each solution selects its own steps and mesh.
Spherical averaging can hide angular structure, and the comparison
does not establish a spatial convergence rate.

## Matched conditions

* The periodic unit cube starts with density 1, pressure $10^{-4}$, gas
  at rest and $\gamma=5/3$. The eight central cells of the 16³ base grid
  receive a total of one unit of explosion energy **before** refinement.
* Octree blocks contain 4³ cells. The jump threshold is 0.08. Refinement
  is checked at startup and every four steps. The third-order RK DG
  calculation advances all levels synchronously. The finest spacings in
  the table apply locally.
* The rotation axis passes through the center. Each component of the
  angular velocity is $50\pi/\sqrt{3}$, so $|\Omega|t=\pi/2$ at the final time.
  The control has zero angular velocity.
* The [run table](runs.csv) records the number of leaf blocks at every
  level, cell updates, steps and conserved totals. The
  [profiles](profiles.csv) have 200 radii per resolution at spacing 0.0025.
  At each radius, the [radial reader](../../paper/radial.cpp) evaluates the
  ten quadratic Legendre density modes of the containing leaf in 262,144
  equal-weight spherical Fibonacci directions. A rotation preserves the
  sphere and its area, so each run uses its own grid basis.

Increasing the number of directions from 32,768 to 262,144 changed the
difference curves by at most 0.000234823, 0.000205435, 0.000486355 and
0.000689216 for levels one through four, respectively, rounded to nine
decimal places. This checks angular sampling only.

## Reproduce the comparison

All eight cases use solver revision `bf5a487776076ba541f9ad528776d979a5e29c0a`,
Release (`-O3 -DNDEBUG -march=native`), James enabled, MMS and Helmholtz
disabled, with one HPX worker per case. Each pair used a single executable.

| Refinements | Host | Compiler | Executable SHA-256 |
| --- | --- | --- | --- |
| 1–3, archived | Sagan | GCC 15.2 | `ec6cef77c72fa7f95ae097cfa30704344280b6f870fbe59e012dfa92e1ffd13e` |
| 4 | MrCharlie | GCC 13.3 | `a284a50c5f410fb0f3967a3157f49747935a081d9641ea65c6c9c7771734c8f8` |

As a check on the change of machine and build, we repeated the one-level
pair on MrCharlie. The step and cell counts matched the archived pair.
The maximum absolute changes in mean density over 200 radii were 0.00477
(fixed) and 0.00000608 (rotating), rounded up. The peak deficit changed
from 9.3089% to 9.2965%. This check applies only to the one-level pair.
The plots retain the original one- through three-level profiles.

From the repository root, redraw the archived profiles using Python,
NumPy and Matplotlib.

```sh
python3 benchmark/sedov_rotation/plot.py --output figures
```

To regenerate the data, provide a fresh working directory and the solver
executable. The reduction compiles the repository's HDF5 readers using
`h5c++` with C++20. It checks the final time, angle, mesh coverage, finest
active level, conservation and sensitivity to angular sampling.

```sh
python3 benchmark/sedov_rotation/compare.py scratch results --solver /path/to/astrotiger
python3 benchmark/sedov_rotation/plot.py --csv results/profiles.csv --output results
```

Add `--from-level 4` to the comparison command to use the bundled CSVs for
levels 1–3 and run only the fourth pair. Omit `--solver` to read completed
cases from `scratch/level{1,2,3,4}/{fixed,rotating}/`.
Each directory must contain `solver.log` and the corresponding final
`sedov_3d.<step>.chk.h5`. Checkpoints and Silo files stay in the run directory.
