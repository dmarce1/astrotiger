# Mixed-mesh floating-point trials

The timing runs used one MrCharlie core (Xeon Gold 5118, CPU 15)
with GCC 13.3.0, C++23, `-O3 -DNDEBUG -march=native -fno-fast-math
-ffp-contract=off`. The host is shared. The driver and affinity observer
share CPU 15 with its sibling reserved. All exchange between
localities in the separate production checks goes through HPX.

## Corner Noh

[Ranocha, step 3](https://ranocha.de/blog/Optimizing_EC_Trixi/) passes a
weight separately to fuse flux accumulation in a DG kernel. The
[IEEE 754 discussion in NVIDIA's guide](https://docs.nvidia.com/cuda/floating-point/index.html)
explains why a fused update can change rounding. Here only the second and
subsequent subfaces use `std::fma`, keeping traversal order and the initial
product unchanged.

We rejected this change before timing. Across 2,208,400 stored components,
1,053,988 changed, with a maximum absolute difference of 1.8233e-11.
The maximum difference divided by max(1, |old|, |trial|) was 6.443e-12,
above the 2e-12 trial threshold. The largest scaled difference was between
−2.8179490275205876 and −2.817949027538743. The first change in time
was one ULP at step 56 with refinement ratio three and order one.
34 of those 90 output times changed. The output times of the other
three cases, patch layouts, updates, retries and fallback counts all matched.
Conservation errors stayed below 4.56e-15. Each binary repeated all
17,667,200 bytes exactly. The text segment grew by 64 bytes.

## Binary puncture

Both compiles of `src/binary_puncture.cpp`, before and after explicitly
sharing `term / r2` across its three gradient FMAs, produced identical
objects. The SHA-256 was
`97982f1cc6407ff3426277ca6d209c5de23a5f8c98b6f3feaf3015facf62b5bb`.
No additional benchmark was warranted. See [GCC's description of common
subexpression elimination](https://gcc.gnu.org/onlinedocs/gcc/Optimize-Options.html).

## Emitting sphere

The radial solver visits a core with constant opacity and a transparent
exterior. The trial computes the core depth and its denominator once
per step, preserving divisions and curvature terms from the old moments.
[Athena++](https://arxiv.org/pdf/1511.00943#page=12) precomputes separable
geometric factors. Here the two opacity values allow reuse without
storing per-cell data.

The first test exposed an independent range problem. With `chi = 7500`,
`dt = 3e304` and `R = 3e306`, both baseline and trial rejected the
finite depth 75 because `chi * dt` overflowed. The fix applies `dt / R`
first on extreme steps and keeps the original order on ordinary steps.
The uniform reference also scales all terms of its energy budget together.
The timed comparison uses
the range correction in both binaries. All 2,421,504 bytes of ordinary
states matched between original, fixed and reuse builds and repeated
exactly. The two corrected binaries also matched each other on the large
step and its unit-speed control.

We timed full shell updates, including closure, face solves, source
application and diagnostics. Setup, file I/O and final budget checks
are outside the clock. M1 used 256 coarse shells and 256 steps.
M2 and M3 used 64 coarse shells and 24 steps. The octree has ratio
two, opacity 8 and unit light-speed ratio. The patch has ratio three,
opacity 7500 and reduced-light ratio two. These cases differ in several
ways, so a comparison between rows does not isolate the effect of
refinement ratio.

Each executable warmed up once. We alternated the starting executable
in [24 matched pairs](pairs.csv). Each entry is the median
of the within-pair baseline-to-trial time ratios. A value above one favors reuse.

| Order | Mesh | All pairs | Fixed first | Reuse first | Faster pairs |
|---|---|---:|---:|---:|---:|
| M1 | Octree | 1.02248 | 1.02401 | 1.02218 | 20/24 |
| M1 | Patch | 1.03555 | 1.04511 | 1.01403 | 14/24 |
| M2 | Octree | 0.96074 | 0.97215 | 0.94861 | 10/24 |
| M2 | Patch | 0.97232 | 1.00125 | 0.94365 | 12/24 |
| M3 | Octree | 0.99804 | 0.99801 | 0.99912 | 11/24 |
| M3 | Patch | 0.99967 | 1.00170 | 0.96976 | 12/24 |

We rejected the general variant. It shrank executable text by 5,792
bytes, but its M2 medians regressed
on both meshes and the M3 medians stayed close to parity.

### Reuse restricted to M1

The second trial changed only the M1 expression. We recompiled all
three orders on the same newer headers for the control and trial. All
ordinary state bytes matched the first control twice, and the scaled
cases matched the corrected solver. The text segment shrank by 1,876
bytes. We timed another [24 alternating pairs](m1.csv) per mesh and
order on the same shared core. Each row compares the two builds from
this second run.

| Order | Mesh | All pairs | Control first | Trial first | Faster pairs |
|---|---|---:|---:|---:|---:|
| M1 | Octree | 1.01530 | 1.01863 | 1.01130 | 18/24 |
| M1 | Patch | 1.02069 | 1.00149 | 1.04313 | 16/24 |
| M2 | Octree | 1.00370 | 1.00454 | 1.00310 | 15/24 |
| M2 | Patch | 1.00195 | 0.99367 | 1.00582 | 14/24 |
| M3 | Octree | 0.99816 | 0.99540 | 0.99964 | 11/24 |
| M3 | Patch | 1.00222 | 1.00362 | 0.99867 | 15/24 |

The M1-only change won 34 of 48 M1 pairs. Both starting orders favored
it on both meshes, although the control-first patch median was close to
parity. The other orders stayed within 0.4% of parity in aggregate by
case. This supports restricting reuse to M1. The small differences and
order dependence limit this conclusion to these single-core sweeps.
We did not measure a distributed speedup.

## Reproduction

For the corner and all-order trials use [da6d4bc8](https://github.com/dmarce1/octoII/tree/da6d4bc82d18e5a7664ec7cb6f48322ee4b78abb)
with `study` set to this folder’s absolute path. The single-owner drivers use the serial
path of the production HPX solver. Keep measurement separate from the
distributed regression in `tests/check_amr_emitting_sphere.py`.
In a fresh scratch directory set `root` to the absolute source root and
`HPX` to the installation prefix. Use a strict Release build and one
reserved physical core. These commands assume Bash on the MrCharlie host.

```bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 HPX_NUM_THREADS=1 APEX_DISABLE=1
mkdir fixed reuse
cp "$study"/{sphere.cpp,corner.cpp,pairs.py,compare.py} .
cp "$root/src/amr_emitting_sphere.hpp" fixed/
cp fixed/amr_emitting_sphere.hpp reuse/
patch reuse/amr_emitting_sphere.hpp "$study/reuse.patch"
cp "$root/include/amr_corner_fv.hpp" reuse/
patch reuse/amr_corner_fv.hpp "$study/corner.patch"
flags=(-std=c++23 -O3 -DNDEBUG -march=native -fno-fast-math -ffp-contract=off
       -pthread -DSTDEXEC_NO_CUDA_STD_ATOMIC -D_GLIBCXX_USE_TBB_PAR_BACKEND=0
       -DOCTOII_DISTRIBUTED_GRAVITY -DOCTOII_GRAVITY_FFTW -DOCTOII_POISSON_FFTW
       -DOCTOII_JAMES -isystem "$HPX/include" -isystem /usr/include/hdf5/serial
       -I"$root/include" -I"$root/src" -ffunction-sections -fdata-sections
       -Wall -Wno-comma-subscript)
libs=(-Wl,--gc-sections -L"$HPX/lib" -Wl,-rpath,"$HPX/lib"
      -lhpx -lhpx_core -lhwloc -ldl -lrt)
for s in amr_collectives amr_parallel amr_corner_mesh m2_closure m3_slab m3_closure
do
    c++ "${flags[@]}" -c "$root/src/$s.cpp" -o "$s.o"
done
for v in fixed reuse
do
    c++ -I"$v" "${flags[@]}" sphere.cpp amr_collectives.o amr_parallel.o \
        m2_closure.o m3_slab.o m3_closure.o "${libs[@]}" -o "$v/sphere"
    c++ -I"$v" "${flags[@]}" corner.cpp amr_collectives.o amr_parallel.o \
        amr_corner_mesh.o "${libs[@]}" -o "$v/corner"
    ( cd "$v" && ./sphere scale && mv sphere.bin scale.bin &&
      ./sphere >sphere.log && ./corner >corner.log )
done
ln -s fixed base
ln -s reuse trial
python3 compare.py sphere
cmp fixed/sphere.bin reuse/sphere.bin
cmp fixed/scale.bin reuse/scale.bin
python3 pairs.py 24 >repeat.csv
python3 pairs.py repeat.csv
# This independent negative control intentionally fails the 2e-12 check.
python3 compare.py corner
```

Each state file is a sequence of native-endian doubles in step, patch,
cell and component order. Compare `corner.log` for clock and mesh changes.
The benchmark never enables automatic contraction.

For the M1-only trial use the same setup in a fresh directory, with
`root` pointing at [e5aa301d](https://github.com/dmarce1/octoII/tree/e5aa301d5736a41af35cc36bb4344b9a1b116526).
Repeat the environment, flag and library settings above. Recompile
the object files as shown below. The header lookup selects the unchanged
solver for `control` and the private copy for `m1`. The M2 and M3 runs measure the effect of recompiling that template.

```bash
for s in amr_collectives amr_parallel
do
    c++ "${flags[@]}" -DOCTOII_M2_LATITUDES=64 -DOCTOII_M3_LATITUDES=64 \
        -DOCTOII_M4_LATITUDES=64 -c "$root/src/$s.cpp" -o "$s.o"
done
for s in m2_closure m3_slab m3_closure
do
    c++ "${flags[@]}" -c "$root/src/$s.cpp" -o "$s.o"
done
mkdir control m1
cp "$study/sphere.cpp" .
cp "$root/src/amr_emitting_sphere.hpp" m1/
patch m1/amr_emitting_sphere.hpp "$study/m1.patch"
sed 's/fixed/control/g;s/reuse/m1/g' "$study/pairs.py" >narrow.py
for v in control m1
do
    c++ -I"$v" "${flags[@]}" sphere.cpp amr_collectives.o amr_parallel.o \
        m2_closure.o m3_slab.o m3_closure.o "${libs[@]}" -o "$v/sphere"
    ( cd "$v" && ./sphere scale && mv sphere.bin scale.bin && ./sphere )
done
cmp control/sphere.bin m1/sphere.bin
cmp control/scale.bin m1/scale.bin
python3 narrow.py 24 >repeat.csv
python3 narrow.py repeat.csv
```

To repeat the binary puncture check, use the source from
[a0caa9a0](https://github.com/dmarce1/octoII/tree/a0caa9a0c447d4b652e545d51f4129cac608933f)
and set `root` accordingly.

```bash
mkdir punc_base punc_reuse
cp "$root/src/binary_puncture.cpp" punc_base/
cp punc_base/binary_puncture.cpp punc_reuse/
patch punc_reuse/binary_puncture.cpp "$study/puncture.patch"
for dir in punc_base punc_reuse
do
    c++ -std=c++23 -O3 -march=native -DNDEBUG -fno-fast-math -ffp-contract=off \
        -I"$root/include" -c "$dir/binary_puncture.cpp" -o "$dir/binary.o"
done
cmp punc_base/binary.o punc_reuse/binary.o
```
