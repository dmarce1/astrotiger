# Seven additional films

The standalone recorders use the same initial conditions and update
functions as the project benchmarks. The generated observer copies are
private build products. They add samples without editing the shared
solvers. The two radiation source adapters and the Euler–Poisson adapter
check the insertion points and stop if the solver layout changes.

## Build

The production snapshot is local main at `838e544`. For the dusty shell
we reused the matching Cartesian radiation build from `b35e57d`.
Keep headers and all objects within each executable consistent. The
commands below use the directory containing this document for the movie
tools and an exported physics snapshot for the solver sources. In a
checkout that has since changed, obtain that snapshot using
`git archive 838e544 include src` and extract it to an empty directory.
Set `root` to that directory. The tools require the same Python packages
and FFmpeg as the other review movies. The serial gravity runs also need
FFTW3.

```bash
tools=$(realpath benchmark/movie_review)
work=$(mktemp -d "$HOME/astrotiger-scenes.XXXXXXXX")
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export UCX_VFS_ENABLE=n APEX_DISABLE=1 CUDA_VISIBLE_DEVICES=""
cd "$root"
flags=(-std=c++23 -DNDEBUG -O2 -march=native -ffp-contract=off -Iinclude -Isrc
       -ffunction-sections -fdata-sections -Wl,--gc-sections)
g++ "${flags[@]}" "$tools/wavefronts.cpp" -o "$work/wavefronts"
gravity=(src/gravity{,_fmm,_multipole}.cpp)
g++ "${flags[@]}" "$tools/fold.cpp" src/{dark_matter,cosmology}.cpp "${gravity[@]}" -o "$work/fold"
python3 "$tools/gravity_observer.py" src/self_gravity_run.cpp "$work/self_gravity_frames.inc"
g++ "${flags[@]}" -DASTROTIGER_JAMES -I"$work" "$tools/gravity_movie.cpp" \
    "${gravity[@]}" src/gravity_james.cpp -lfftw3 -o "$work/gravity_movie"
```

Use the HPX installation and include paths from a CPU project build.
An HPX installation with CUDA support may need CUDA and CCCL header
paths even for a single-process CPU job. On Sagan the HDF5 include
directory is `/usr/include/hdf5/serial`.

```bash
hpx="$HOME/local/hpx/Release"
includes=(-isystem "$hpx/include" -isystem /usr/include/hdf5/serial
          -isystem /usr/local/cuda/targets/x86_64-linux/include
          -isystem /usr/local/cuda/targets/x86_64-linux/include/cccl
          -D_GLIBCXX_USE_TBB_PAR_BACKEND=0)
libraries=(-L"$hpx/lib" -Wl,-rpath,"$hpx/lib" -lhpx -lhpx_core -pthread)
common=(src/{constants,opacities,m2_closure,m3_closure,m3_slab,m4_closure,m4_slab,m2_transport,radiation,random,gaussian_pulse}.cpp)
python3 "$tools/make_shell.py" > "$work/shell.cpp"
g++ "${flags[@]}" "${includes[@]}" "$work/shell.cpp" src/volume_radiation_setup.cpp \
    "${common[@]}" src/amr_parallel.cpp "${libraries[@]}" -o "$work/shell"
python3 "$tools/make_pairs.py" > "$work/pairs.cpp"
g++ "${flags[@]}" "${includes[@]}" "$work/pairs.cpp" src/{multigroup,planck}.cpp \
    "${common[@]}" "${libraries[@]}" -o "$work/pairs"
```

## Record and assemble

Use a fresh working directory for a new grid or different settings. Run
each command to completion before consuming its output. The three
observer programs use the production conservation checks. The binary
driver retains the short unforced preflight before the driven evolution.

```bash
cd "$work"
./fold . 32 64
./wavefronts mach
./wavefronts sheet
./gravity_movie radial 1024 1
./gravity_movie evrard 64 1
./gravity_movie control 64 .025
./gravity_movie driven 64 .025
./pairs 80
./shell 64 .125 24
python3 "$tools/premieres.py" --input . --output "$work/review.html" \
    fold mach sheet bounce binary pairs shell
```

Each case may be rendered separately. Include the existing
`--originals` directories on every call to keep the other clips in
the HTML. All cuts have independent review IDs. A published movie
adds a link to its corresponding idea. Optionally supply
`--selections choices.json` to the builder or either campaign script
with a mapping such as `{"fold":"Make it","binary":"Maybe"}`.
Valid decisions are `Make it`, `Maybe` and `Pass`. As with revision
notes, a previously saved browser decision takes precedence, including
an explicitly cleared choice. The choices and notes become part of
the private HTML.

## What the images measure

* **The first fold** uses a fixed periodic box and follows the ordering
  of the original particle labels. The central row's first negative
  nearest-image gap brackets the crossing. The log uses each step and
  the film uses the adjacent saved frames. The interval between samples
  shrinks sixfold near that event. This is the project's cold wave at
  rest. [Myers et al., section 3](https://arxiv.org/pdf/1503.05969#page=5)
  discuss the cosmological pancake test.
* **Mach 10 at the wall** shows density above and log-scaled gradient
  magnitude below. The fine grid's last wall cell with density above
  three sets the camera position for both runs. The apertures are
  rounded to cell boundaries. See [Hu et al., figure 6](https://arxiv.org/pdf/1210.3544#page=25).
* **A reversal of fields** shows the y field and magnetic pressure,
  each divided by the corresponding initial magnitude. A central
  section rotates up to 30 degrees about x. The traces use all cells.
  In ideal MHD any reconnection is numerical. See [Guillet et al.,
  section 5.4.2](https://arxiv.org/pdf/1806.02343#page=27).
* **When light moves matter** starts with a lit shell of radius 5 pc.
  The fields share a fixed camera. Each has its own fixed square root
  scale. The radius weights cells by density above the floor. The
  reduced speed of light is 860 times the sound speed. See [Skinner
  and Ostriker](https://arxiv.org/pdf/1306.0010#page=26).
* **When light becomes matter** uses two periodic slabs with full
  Compton coupling and pair reactions. Photon energies are in units
  of kT at 5 billion kelvin. Each band shows relative change from its
  own initial local energy. The mean number of positrons per net
  electron is z. Compare the different powers of ten beneath the two
  spectra. The stepwise budget includes photon and pair count,
  momentum and energy. The slab is simpler than the corona studied by
  [Poutanen and Svensson](https://arxiv.org/abs/astro-ph/9605073).
* **Gravity’s rebound** shows the code's 1,024-shell spherical
  reference and shell averages from a separate Cartesian run, with
  nearest recorded times labeled. Compression is tracked by the
  strongest decrease in radial velocity inside radius 0.75. A marker
  appears when the jump across seven shell spacings exceeds 0.25 and
  the inner entropy proxy exceeds the outer one by 15%. This display
  criterion does not change the simulation. See [Springel, section
  9.1](https://arxiv.org/pdf/0901.4107#page=53).
* **First contact?** compares synchronized stars with and without the
  imposed logarithmic angular momentum loss of 1% per initial orbit.
  The camera turns with the pair. The signed mass flux across the
  mesh face nearest the initial L1 point includes the atmosphere.
  Positive values indicate net flow toward the heavier star.
  The two runs have independent time steps, and their sample times
  appear above the images. A fixed half-space budget alone cannot
  establish sustained physical transfer. The 64³ unforced control
  stalled after about 0.05585 orbit, with rapidly growing energy
  corrections. The driven run stalled near 0.03054 orbit. Use fresh output directories for the matched 0.025
  orbit diagnostic. The camera turns into the rotating frame as the
  colors fade to the base-two log of density relative to the starting
  cell. The inset continues to show the driven density. See [Marcello et al.,
  equation 44](https://arxiv.org/pdf/2101.08226#page=23).
