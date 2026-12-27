# Historical Alfvén wave timings

These files preserve the Sagan measurements of 26 December 2026 for OctoII `ae79442d0906ab1cf2473db85340a04eed5000f0`. That revision merged MHD subcycling from `5dee6d0822c75fd8a57e16c56e3b44b6c4b159f9`. The measured executable predates subsequent MHD fixes and vectorization. Use these times only for comparisons within this experiment.

## Records

- [runs.csv](runs.csv) contains every timed launch, 36 in total. Each mesh has three pairs of synchronized and subcycled runs. The order alternates by repetition and mesh. The four short warm-ups end at time 0.01 and are excluded.
- [summary.csv](summary.csv) has one row per mesh. The wall times are medians and full ranges in seconds. The signed time change is 100 times the ratio of the subcycled median to the synchronized median minus 100. Speedup is the reciprocal time ratio. The paired speedup extrema instead use the three individual within-pair ratios.
- [time_wave.py](time_wave.py), [topo.c](topo.c), [summarize.py](summarize.py) and [plot.py](plot.py) are the original timing, affinity, reduction and plotting sources. The CSV files retain all original fields and values with Unix line endings. The scripts are unchanged. The original machine record is summarized below.

## Measured configuration

Sagan used an AMD Ryzen 9 3900X and one HPX worker on logical CPU 9. GCC 15.2.0 compiled the Release build with `-O2 -DNDEBUG -march=native` for the MHD library and an additional `-O3` for the application driver. Manufactured solutions were disabled. The recorded executable SHA-256 was `6f3005fea293b7af48d360f11335d66552aeecb8ff81f283252e218523187279`.

Each invocation advances a periodic circularly polarized wave over one period, 1/√2 in two dimensions or 1/√3 in three. Both runs in a pair use the same binary, third-order DG and Runge–Kutta, HLLD, constrained transport and one level of 2-to-1 refinement. The driver tags a crest during initialization. Setting `--amr.regridInterval=0` freezes the clustered patches after that refinement. Only `--amr.subcycle` changes within each pair. There is no snapshot or checkpoint output.

The elapsed clock includes process launch, HPX startup, mesh setup, evolution, conservation checks, final diagnostics, collecting the output and shutdown. It excludes compilation and writing the captured logs. The timing script also records child CPU time and samples the activity of logical CPU 21, which shares the physical core. The sibling was 0.101–36.807% busy across individual trials. Other work could affect clock frequency and memory traffic. The three pairs give observed variation only. At 10³ the direction of the time difference changed between pairs.

## Interpretation

The fraction of active cells on the fine level differs from the fraction of physical volume refined. Given L active leaves and B base cells in d dimensions, the number of covered base cells is (L − B)/(2ᵈ − 1). The reduction checks that each run's update count equals coarse leaves times cycles plus fine leaves times fine steps. A subcycled final cycle still takes two fine steps even when the final time shortens it. Update counts omit differences in work per cell, coarse prediction and interface corrections.

The comparison fixes the mesh and final time. The volume-weighted wave error averages absolute errors of transverse momentum and magnetic field cell means. It uses the z component in 2D and the projection onto (−1, −1, 2)/√6 in 3D. The two stepping modes attain different errors. The final divergence and normal jump columns measure the largest absolute modal divergence coefficient and the largest normal-field mismatch at face quadrature nodes. These diagnostics give no timing estimate for moving patches or for a prescribed error tolerance.

## Reproducing the comparisons

With these files as the working directory, reduce the archived data in a fresh directory using Python 3 with assertions enabled. Plotting also requires Matplotlib.

```sh
scripts=$(pwd)
mkdir reduction
cp runs.csv reduction/
(
  cd reduction
  python3 "$scripts/summarize.py"
  python3 "$scripts/plot.py"
)
```

For fresh measurements, use an isolated source tree at the revision above with the project dependencies available. From that source tree the recorded build configuration was

```sh
project=$(sed -nE 's/^project\(([[:alnum:]_]+).*/\1/p' ./CMakeLists.txt)
prefix=$(printf '%s' "$project" | tr '[:lower:]' '[:upper:]')
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CXX_FLAGS_RELEASE="-O2 -DNDEBUG" "-D${prefix}_BUILD_MMS"=OFF
cmake --build build --target "$project" -j1
export BINARY="$PWD/build/$project"
```

In the directory containing the scripts, set `CPU` to the selected logical CPU number. The timing script uses Linux CPU accounting and the topology helper needs hwloc. The helper restricts HPX discovery to the assigned CPU. Use a fresh output directory to preserve the archive.

```sh
scripts=$(pwd)
mkdir rerun
(
  cd rerun
  cc "$scripts/topo.c" -lhwloc -o topo
  taskset -c "$CPU" ./topo "$PWD/cpu.xml"
  export HWLOC_XMLFILE="$PWD/cpu.xml" HWLOC_THISSYSTEM=1
  taskset -c "$CPU" python3 "$scripts/time_wave.py" "$BINARY"
  taskset -c "$CPU" python3 "$scripts/summarize.py"
)
```
