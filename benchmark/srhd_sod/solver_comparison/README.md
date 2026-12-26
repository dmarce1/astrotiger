# Relativistic Sod · HLLC versus HLL on each mesh

HLLC reached a given density error in **11.4–17.5% less time on the
uniform grid** and **12.4–13.8% less time with patch AMR**. HLL took
less time to reach a given velocity or pressure error on both meshes.

## Runtime at equal L₁ error

![HLLC divided by HLL median wall time at equal error](runtime_ratio.png)

## L₁ error at equal runtime

![HLLC divided by HLL error at equal median wall time](error_ratio.png)

The figures use the [same five-run medians](../AMR.md#matched-measurements)
and exact-solution errors as the mesh comparison. Both solvers and meshes
ran on Sagan CPU 8 at AstroTiger `49e4a5e`, with finest equivalent widths
64, 128 and 256 at t = 0.125. Each panel holds the mesh type fixed and
divides HLLC by HLL. Values below one favor HLLC.

For each solver and field, interpolate linearly in log wall time and
log L₁ error between adjacent widths. Compare only within the two
solvers' overlap. The geometric mean is the pointwise cube root of the
product of the density, velocity and pressure ratios on the interval
shared by all three fields. At equal error each field is matched separately.

| Geometric mean | Mesh | Shared interval | Ratio range |
| --- | --- | ---: | ---: |
| Runtime | Uniform | L₁ 0.00513021–0.01496013 | 1.00343–1.04448 |
| Runtime | Patch AMR | L₁ 0.00513024–0.01496013 | 1.00628–1.01688 |
| Error | Uniform | 1.1546–76.9692 s | 0.99987–1.01721 |
| Error | Patch AMR | 0.9923–35.3071 s | 1.00233–1.00707 |

An unrelated process used the SMT sibling during the first two rounds.
All five trials count toward each median. Small differences near one
are within the observed timing variation. In particular, the uniform
error mean falls only 0.013% below one at the longest shared runtime.

The [runtime ratios](runtime_ratio.csv) and [error ratios](error_ratio.csv)
include every endpoint and change of slope. Regenerate both tables and
figures from the [uniform](../mesh_comparison/uniform) and
[AMR](../mesh_comparison/amr) archives from the repository root.

```sh
python3 benchmark/srhd_sod/mesh_ratio.py --hllc-over-hll benchmark/srhd_sod/solver_comparison
```
