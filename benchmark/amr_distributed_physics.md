# Distributed AMR physics on MrCharlie

## What was checked

On 2026-12-26 we tested MrCharlie with the following configuration.
The solver on `hpx_patches` at `593edef` includes local main `e912c52`.
The [benchmark harness](bench_distributed.py) at `661deb6` adds a non-timed
workload check. The build uses Release, GCC 13.3, native CPU instructions,
Helmholtz enabled, and CUDA and MMS disabled. Two or three Open MPI 4.1.6
processes on one host communicate through the HPX MPI parcelport.
This exercises serialization and remote work within one machine.

All comparisons use serial patch loops on one locality as the reference.
The [comparison records](amr_distributed_physics_checks.csv) give the file,
patch count, occupied levels and compared payload size for each case.
Multiple checkpoints from the same case have separate rows.

| Candidate | Cases passed |
| --- | ---: |
| One locality, four HPX workers | 58/58 |
| Two localities, one worker each | 58/58 |
| Two localities, two workers each, gather every cycle | 58/58 |
| Three localities, one worker each, gather every cycle | 13/13 |
| Two localities continuing a serial checkpoint | 9/9 |

The [comparator](compare_patch_fields.cpp) checks all numeric HDF5 attributes,
dataset types, shapes and values bit for bit. This includes CT potentials and
backgrounds. Radiation checks compare the 17-digit CSV files byte for byte.
Those profiles contain geometry, energy and flux. They omit internal higher
moments. All runs also compare the printed work counts and solver diagnostics.

The matrix covers synchronous and subcycled advances, RK and ADER where
supported, both rotation clocks with expansion, HLL and HLLC for SRHD,
Helmholtz, constrained transport and GLM, split periodic gravity, and slab
and cube radiation transport. The 3D subcycled HLLC Sedov case caught a
stale remote state when owner-side admissibility scaling followed a halo
exchange. The fix moved the second RK exchange past that scaling, preserving
the exchange count. The small four-patch slab case verifies exactly 128 bytes
in four halo buffers over two steps and checks the number of interval gathers.

The focused CTest run passed 247/247 tests, including Noh and Euler moment
checks. After the CMake argument fix at `01e7f5d`, the separate
`AmrDistributed.Checkpoints` test passed in 107.17 seconds. With Helmholtz
enabled, the generated launcher selected 58 cases and passed no empty
argument. With it disabled, the launcher passed `--skip-helmholtz` and
listed 56 cases. The disabled configuration received syntax checks on four
affected translation units. The distributed runtime matrix used the enabled
configuration.

Ten additional two-locality runs with serial patch loops on each
site matched their reference checkpoints. They covered an idle gravity peer,
Friedmann expansion with rotation, self-gravitating Sod, both Jeans modes,
the gravitating slab, and Gresho and Kelvin–Helmholtz with SRHD and Helmholtz.
Short comparisons establish execution parity over the tested intervals.
They do not establish long-time stability of highly refined MHD waves.

## Timing method

The [raw samples](amr_distributed_physics.csv) compare serial patch loops
on one worker, a single locality with four HPX workers, and two localities
with two workers each. The CPU mask allowed the same four physical
cores (12, 13, 18, 19) on the Xeon Gold 5118 host,
with each MPI rank pinned to one pair. SMT siblings stayed idle.
The machine was reserved for these comparisons. The script rotated run order,
performed one warm-up per configuration, then measured three fresh processes
per configuration. Every sample had identical work counts and printed solver
diagnostics to its reference. Timings include initial conditions, adaptation,
transport, communication and diagnostics in `problems::run`. File output was
disabled. The CSV also records end-to-end process time including startup
and shutdown.

The table gives median problem time in milliseconds. The speedup column
divides the single-locality four-worker median by the two-locality median.
Values above one favor two localities.

| Case | Steps | Serial | 1 × 4 | 2 × 2 | Speedup |
| --- | --- | ---: | ---: | ---: | ---: |
| 2D Euler, RK | 2:1 | 1676.92 | 701.36 | 1173.44 | 0.60× |
| 3D rotation and expansion, ADER | 2:1 | 151.89 | 58.16 | 106.10 | 0.55× |
| 2D SRHD, RK | 2:1 | 587.59 | 200.79 | 368.65 | 0.54× |
| 2D Helmholtz, RK | Sync | 375.84 | 117.33 | 220.79 | 0.53× |
| 3D self-gravity, RK | 2:1 | 157.20 | 81.32 | 139.42 | 0.58× |
| 2D Orszag–Tang, CT RK | Sync | 48.82 | 32.82 | 45.66 | 0.72× |
| 3D Alfvén, GLM ADER | 2:1 | 27.17 | 17.00 | 22.03 | 0.77× |
| M1 Gaussian diffusion | Sync | 23.10 | 21.39 | 37.54 | 0.57× |
| M2 streaming front | 2:1 | 38.63 | 45.69 | 50.08 | 0.91× |
| M3 streaming wave | Sync | 17.70 | 13.72 | 18.91 | 0.73× |

On these small meshes the single locality with four workers finished faster
in every comparison. Two localities took 1.10–1.88 times as long for the
same work. Against serial execution the two localities won seven of ten
comparisons, with a maximum speedup of 1.70× for Helmholtz. The three
radiation cases were faster in serial. The M2 front only needs x faces,
and this partition required zero remote halo data. The M3 wave finished
entirely at level one.

For this machine and these problem sizes, use a single locality first.
These are three-sample medians. They do not establish a crossover size
or predict scaling across hosts. Locality zero retains the synchronized
mesh and performs the periodic Poisson solve. MHD delegates the interior
work and retains shared interfaces, CT synchronization and limiting on
locality zero. See the [ownership guide](amr_distributed.md) for details.

## Gather interval

The [second set of samples](amr_distributed_batch.csv) adds a gather after
every complete coarse step (`--amr.batchCycles=1`). The default
(`--amr.batchCycles=0`) waits for a regrid, checkpoint, output or final time.
Both columns use two localities with two workers each. Payload sums halo,
transfer and gravity bytes in MiB. Counts sum the corresponding nonempty
logical buffers. Neither includes transport framing, routing or collective
control traffic. MHD depends on per-stage replies and has no interval sweep.

| Case | MiB, default | MiB, every step | Buffers, default | Buffers, every step | ms, default | ms, every step |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 2D Euler, RK | 17.56 | 29.78 | 352 | 360 | 1173.44 | 1276.43 |
| 2D SRHD, RK | 3.44 | 6.08 | 86 | 90 | 368.65 | 390.09 |
| 3D self-gravity, RK | 10.87 | 12.08 | 68 | 72 | 139.42 | 149.77 |
| M1 Gaussian diffusion | 0.58 | 1.15 | 14 | 20 | 37.54 | 48.27 |

Waiting for events reduced both payload and buffer count in all four cases.
Median problem times fell by 5.5–22.2% relative to gathering every step.
For Euler the two policies sent the same 348 halo buffers, and waiting
for events cut the number of request and reply buffers from 12 to 4.
Frequent scheduled events can reduce this benefit.

## Reproduce the timing runs

From the source root with the Release binary in `build`, use the CPU IDs
for the reserved cores on your host. Adjust both the outer CPU set and the
rank masks together. The harness disables APEX and limits OpenMP and
OpenBLAS to one thread.

```bash
cat >physics_rank <<'RANK'
#!/bin/bash
set -eu
case "$OMPI_COMM_WORLD_LOCAL_RANK" in
    0) mask=12,13 ;;
    1) mask=18,19 ;;
    *) exit 2 ;;
esac
exec taskset -c "$mask" "$@"
RANK
chmod u+x physics_rank

launcher="mpiexec -n 2 --bind-to none $PWD/physics_rank"
common=(taskset -c 12,13,18,19 python3 benchmark/bench_distributed.py
        ./build/astrotiger --threads 4 --localities 2 --launcher "$launcher"
        --warmups 1 --repeats 3)
"${common[@]}" --serial > physics.csv
"${common[@]}" --batch-cycles 1 --case euler2 --case srhd2 \
    --case gravity3 --case rad_gaussian_m1 > batch.csv
```

For output comparisons, use the [checkpoint instructions](amr_distributed.md)
and the [case definitions](check_hpx_patches.py). The tests exercise existing
AMR solvers. Uniform-only physics drivers retain their original execution
paths.
