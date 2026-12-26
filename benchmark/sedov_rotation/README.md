# 3D Sedov blast on fixed and rotating AMR grids

The grid makes a quarter turn about the (1, 1, 1) axis by $t=0.01$.
Each panel compares the spherical mean density with a nonrotating control
at the same allowed refinement depth. The lower panels show rotating
minus fixed at each radius. The plots below focus on the blast.
The [six-curve overlay](overlay.png) covers the full sampled range to $r=0.5$.

![Density and signed differences with one, two and three refinement levels](sedov_rotation.png)

| Finest spacing | Steps, fixed / rotating | Final cells, fixed / rotating | Fixed peak | Rotating peak | Peak deficit | Max. absolute difference |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1/32 | 140 / 309 | 18,432 / 18,432 | 1.63969 | 1.48705 | 9.31% | 0.17252 |
| 1/64 | 326 / 490 | 54,272 / 72,192 | 2.15676 | 1.97972 | 8.21% | 0.17913 |
| 1/128 | 701 / 977 | 219,136 / 237,952 | 2.67865 | 2.57428 | 3.90% | 0.10437 |

With three levels, both profiles peak at the same sampled radius, 0.1775.
The rotating peak is 3.90% lower, down from 8.21% with two levels.
All six solutions conserve mass 1 and energy 1.00015 to roundoff.

The peak deficit is $1 - \max_r \bar{\rho}_{rot} / \max_r \bar{\rho}_{fixed}$,
expressed as a percentage. The last column compares the two solutions at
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

The maximum change in the difference curve between 32,768 and 262,144
directions was 0.000234823, 0.000205435 and 0.000486355 at one, two and three
levels, respectively. This checks angular sampling only.

## Reproduce the comparison

All six snapshots came from a single AstroTiger executable built from
`bf5a487776076ba541f9ad528776d979a5e29c0a` with GCC 15.2, Release
(`-O3 -DNDEBUG`), James enabled, MMS and Helmholtz disabled, one HPX worker
per run. Its SHA-256 is
`ec6cef77c72fa7f95ae097cfa30704344280b6f870fbe59e012dfa92e1ffd13e`.
The one- and two-level snapshots were saved earlier and reprocessed with
the new three-level pair. Use this revision of the solver to reproduce the
archived experiment. A later solver can give different results.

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

Omit `--solver` to read completed cases from `scratch/level{1,2,3}/{fixed,rotating}/`.
Each directory must contain `solver.log` and the corresponding final
`sedov_3d.<step>.chk.h5`. Checkpoints and Silo files stay in the run directory.
