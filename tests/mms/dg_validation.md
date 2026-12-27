# 3D DG refinement measurements

[Full block errors](dg_results.csv) · [Solver setup, options and equations](dg.md)

The table gives the observed relative L2 order, log₂(error on the coarser
mesh / error on the finer mesh). Width is cells per axis. Read **a → b**
as a³ and b³ cells. The degree is one less than the DG order.
The acceptance test compares every block with its own exact solution and
requires at least 0.50, 1.50, 2.50 and 3.50, respectively. A dagger marks
a rate below that threshold using the unrounded value.

## Individual modules

| Physics | Block | Width | DG1 | DG2 | DG3 | DG4 |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| hydro | hydro | 4 → 8 | 0.921 | 1.784 | 2.792 | 3.793 |
| hydro | hydro | 8 → 16 | 0.965 | 1.875 | 2.966 | 3.869 |
| radiation | radiation | 4 → 8 | 0.920 | 1.812 | 2.782 | 3.634 |
| radiation | radiation | 8 → 16 | 0.962 | 1.865 | 2.886 | 3.895 |
| mhd | mhd\_fluid | 4 → 8 | 0.859 | 1.833 | 2.649 | 3.841 |
| mhd | mhd\_fluid | 8 → 16 | 0.932 | 1.954 | 2.536 | 4.021 |
| mhd | mhd\_magnetic | 4 → 8 | 0.900 | 2.063 | 2.673 | 4.112 |
| mhd | mhd\_magnetic | 8 → 16 | 0.953 | 2.051 | 2.840 | 4.032 |
| gravity | potential | 4 → 8 | 2.140 | 2.064 | 3.837 | 3.832 |
| gravity | potential | 8 → 16 | 2.034 | 2.016 | 3.946 | 3.945 |
| gravity | acceleration | 4 → 8 | 2.047 | 1.942 | 3.712 | 3.714 |
| gravity | acceleration | 8 → 16 | 2.011 | 1.986 | 3.916 | 3.917 |
| gr | gr | 2 → 4 | 0.318† | 0.861† | 2.819 | 3.758 |
| gr | gr | 4 → 8 | 0.844 | 1.677 | 2.905 | 3.670 |
| nuclear | heat | 2 → 4 | 0.538 | 1.157† | 2.501 | 2.768† |
| nuclear | heat | 4 → 8 | 0.850 | 1.814 | 2.800 | 3.692 |
| nuclear | partial | 2 → 4 | 0.543 | 1.144† | 2.562 | 2.753† |
| nuclear | partial | 4 → 8 | 0.851 | 1.823 | 2.824 | 3.835 |
| nuclear | delta\_rhoX | 2 → 4 | 0.538 | 1.157† | 2.502 | 2.768† |
| nuclear | delta\_rhoX | 4 → 8 | 0.850 | 1.814 | 2.800 | 3.692 |

## Combined modules

| Physics | Block | Width | DG1 | DG2 | DG3 | DG4 |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| hydro+radiation | hydro | 4 → 8 | 0.922 | 1.782 | 2.793 | 3.794 |
| hydro+radiation | hydro | 8 → 16 | 0.966 | 1.877 | 2.965 | 3.869 |
| hydro+radiation | radiation | 4 → 8 | 0.920 | 1.810 | 2.782 | 3.636 |
| hydro+radiation | radiation | 8 → 16 | 0.965 | 1.865 | 2.886 | 3.893 |
| hydro+gravity | hydro | 4 → 8 | 0.921 | 1.790 | 2.867 | 3.911 |
| hydro+gravity | hydro | 8 → 16 | 0.965 | 1.880 | 2.979 | 3.990 |
| hydro+gravity | potential | 4 → 8 | 1.904 | 2.057 | 3.711 | 3.812 |
| hydro+gravity | potential | 8 → 16 | 1.463 | 1.992 | 3.575 | 3.910 |
| hydro+gravity | acceleration | 4 → 8 | 1.796 | 1.941 | 3.714 | 3.719 |
| hydro+gravity | acceleration | 8 → 16 | 1.416 | 1.996 | 3.978 | 3.932 |
| mhd+gravity | mhd\_fluid | 4 → 8 | 0.859 | 1.840 | 2.705 | 3.919 |
| mhd+gravity | mhd\_fluid | 8 → 16 | 0.932 | 1.958 | 2.543 | 4.023 |
| mhd+gravity | mhd\_magnetic | 4 → 8 | 0.900 | 2.063 | 2.673 | 4.111 |
| mhd+gravity | mhd\_magnetic | 8 → 16 | 0.953 | 2.051 | 2.840 | 4.037 |
| mhd+gravity | potential | 4 → 8 | -0.655† | 1.749 | 3.581 | 3.802 |
| mhd+gravity | potential | 8 → 16 | 0.562 | 1.908 | 3.061 | 3.905 |
| mhd+gravity | acceleration | 4 → 8 | 1.152 | 1.984 | 3.682 | 3.724 |
| mhd+gravity | acceleration | 8 → 16 | 1.116 | 2.017 | 3.832 | 3.935 |
| hydro+gravity+radiation | hydro | 4 → 8 | 0.922 | 1.788 | 2.867 | 3.911 |
| hydro+gravity+radiation | hydro | 8 → 16 | 0.966 | 1.881 | 2.977 | 3.989 |
| hydro+gravity+radiation | radiation | 4 → 8 | 0.920 | 1.810 | 2.782 | 3.636 |
| hydro+gravity+radiation | radiation | 8 → 16 | 0.965 | 1.865 | 2.886 | 3.893 |
| hydro+gravity+radiation | potential | 4 → 8 | 1.902 | 2.060 | 3.712 | 3.813 |
| hydro+gravity+radiation | potential | 8 → 16 | 1.461 | 1.993 | 3.576 | 3.910 |
| hydro+gravity+radiation | acceleration | 4 → 8 | 1.796 | 1.940 | 3.713 | 3.719 |
| hydro+gravity+radiation | acceleration | 8 → 16 | 1.417 | 1.996 | 3.978 | 3.932 |
| hydro+gr | gr | 2 → 4 | 0.318† | 0.861† | 2.819 | 3.758 |
| hydro+gr | gr | 4 → 8 | 0.844 | 1.677 | 2.905 | 3.670 |
| hydro+gr | hydro | 2 → 4 | -1.106† | 0.869† | 2.888 | 3.917 |
| hydro+gr | hydro | 4 → 8 | 0.833 | 1.695 | 3.070 | 3.969 |
| mhd+gr | gr | 2 → 4 | 0.318† | 0.861† | 2.819 | 3.758 |
| mhd+gr | gr | 4 → 8 | 0.844 | 1.677 | 2.905 | 3.670 |
| mhd+gr | mhd | 2 → 4 | -3.274† | 0.863† | 2.870 | 3.856 |
| mhd+gr | mhd | 4 → 8 | 0.785 | 1.688 | 3.020 | 3.829 |
| hydro+nuclear | hydro | 4 → 8 | 0.922 | 1.815 | 2.812 | 3.820 |
| hydro+nuclear | partial\_density | 4 → 8 | -0.616† | -0.573† | 1.258† | 2.805† |
| hydro+gr+nuclear | gr | 2 → 4 | 0.304† | 0.863† | 2.851 | 3.850 |
| hydro+gr+nuclear | gr | 4 → 8 | 0.832 | 1.690 | 3.022 | 3.878 |
| hydro+gr+nuclear | hydro | 2 → 4 | -1.131† | 0.874† | 2.885 | 3.916 |
| hydro+gr+nuclear | hydro | 4 → 8 | 0.797 | 1.695 | 3.049 | 3.971 |
| hydro+gr+nuclear | nuclear\_DX | 2 → 4 | -1.923† | 0.869† | 2.885 | 3.919 |
| hydro+gr+nuclear | nuclear\_DX | 4 → 8 | 0.794 | 1.695 | 3.050 | 3.973 |
| hydro+gr+nuclear | nuclear\_X | 2 → 4 | 0.501 | 1.096† | 2.956 | 3.860 |
| hydro+gr+nuclear | nuclear\_X | 4 → 8 | 0.795 | 1.695 | 3.045 | 3.966 |

## Follow-up refinements

All 14 rates in the [extra gravity and GR measurements](dg_refined.csv)
met their thresholds. The DG1 MHD + gravity potential error was nonmonotone.
It rose from 0.05131 on 4³ to 0.08078 on 8³, decreased to 0.05472 on
16³ and fell to 0.03100 on 32³. The last rate was 0.820. GR and its
fluid couplings at DG1 and DG2 recovered on 4³ → 8³. An additional
8³ → 16³ check for the nonreacting GR cases gave rates of 0.967–0.979
at DG1 and 1.870–1.920 at DG2.

### Reacting hydro

The [reacting shear diagnosis](dg_reacting.csv) separates density and
mass fraction at the same points where partial densities were measured.
The exact solution has uniform density and composition. At DG2 on 8³ the
relative L2 errors were 3.526 × 10⁻⁴ in density and 1.789 × 10⁻⁹ in mass
fractions. Partial density therefore follows the compression error almost
exactly. The rates of mass fractions alone also fall short at DG2 and DG4
on 8³ → 16³, with final errors of 1.017 × 10⁻⁹ and 1.983 × 10⁻¹¹.
A [matched no-burn control and first-stage analysis](dg_shear.md) locate
the leading density error in the face flux of the projected shear. They
also show how the observed rate changes with the end time.

| Physics | Block | Width | DG1 | DG2 | DG3 | DG4 |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| hydro+nuclear | hydro | 4 → 8 | 0.922 | 1.815 | 2.812 | 3.820 |
| hydro+nuclear | hydro | 8 → 16 | 0.978 | 1.924 | 2.919 | 3.910 |
| hydro+nuclear | partial\_density | 4 → 8 | -0.616† | -0.573† | 1.258† | 2.805† |
| hydro+nuclear | partial\_density | 8 → 16 | 0.865 | 0.842† | 2.046† | 3.073† |
| hydro+nuclear | density | 4 → 8 | -0.616† | -0.573† | 1.258† | 2.805† |
| hydro+nuclear | density | 8 → 16 | 0.865 | 0.842† | 2.046† | 3.073† |
| hydro+nuclear | nuclear\_X | 4 → 8 | 0.818 | 0.893† | 3.217 | 3.998 |
| hydro+nuclear | nuclear\_X | 8 → 16 | 1.026 | 0.816† | 2.567 | 1.778† |

## Interpretation

The initial sweep measured 388 block errors. Of the 256 adjacent-grid
rates, 228 met the order threshold. All 28 misses are marked above.
On the last doubling in each initial series, all six individual cases
and seven of eight coupled cases passed for every block and order.
The exception was hydro + nuclear. On the extra 16³ mesh, all its errors
decreased and the five-component gas block met all four targets.
Density and partial densities remained below target at orders 2–4.
The reacting shear uses only one to three outer steps per mesh at this
short final time. The measurements establish neither asymptotic order
nor a general order of accuracy for the split burn.

The gravity columns are cell-center diagnostics for a second-order
periodic multigrid stencil at DG1–2 and a fourth-order stencil at DG3–4.
GR uses an oblique wave. DG1 measures a cell-center value while DG2–4
interpolate the Lobatto solution to Gauss points. Compare errors within
an order when estimating rates. The nuclear-only case measures spatial
error for one fixed burn. The hydro + nuclear case measures a reacting
shear wave with native species transport and a split burn. The relativistic
burn case uses the test adapter described in [dg.md](dg.md).

These are smooth, periodic, uniform-grid checks. The gravity stage coupling
and relativistic species and heat sources are specific to the test.
They do not verify AMR transfers, shocks, or a complete stellar evolution.

## Reproduce

MrCharlie, double precision, one HPX worker on one locality, CPU only,
Helmholtz and aprox13. Build with the [3D DG instructions](dg.md#run),
adding `-DCMAKE_CXX_FLAGS_RELEASE="-O1 -DNDEBUG"` and
`-DCMAKE_C_FLAGS_RELEASE="-O1 -DNDEBUG"`. The hpxfft and nested FFTW
commits were `f562349` and `a7b679c`. The baseline source is `7837fbe`. The extra diagnostic
quantities are from `tests/mms/dg_reacting_hydro.cpp` in `a3eb2fe`,
tested on the baseline solver using Sagan, GCC 15.2, `-O2 -DNDEBUG`,
one HPX worker, and a focused executable for that operator alone.
All 48 overlapping L1, L2 and Linf values agreed within 1.1 × 10⁻¹⁵
in absolute value. The current driver also prints density and nuclear_X.

Run in the order below. A failed `--check` still writes the measured rates
so that a coarse miss remains visible in the CSV. A runtime error may
leave a partial file. Check the diagnostics and row counts before comparing.

```sh
dg=build-dg/tests/mms/mms_dg
study() {
    "$dg" --hpx:use-process-mask --order=0 --physics="$1" --min-width="$2" \
        --max-width="$3" --final-time="$4" --cfl=0.5 --check > "dg-$1.csv"
}
study hydro 4 16 0.05
study radiation 4 16 0.05
study mhd 4 16 0.05
study gravity 4 16 0.05
study gr 2 8 0.025
study nuclear 2 8 0.05
study hydro+radiation 4 16 0.05
study hydro+gravity 4 16 0.05
study mhd+gravity 4 16 0.05
study hydro+gravity+radiation 4 16 0.05
study hydro+gr 2 8 0.025
study mhd+gr 2 8 0.025
study hydro+nuclear 4 8 0.01
study hydro+gr+nuclear 2 8 0.01
```

For the extra rows, run the next grid against its immediate predecessor.

```sh
"$dg" --physics=mhd+gravity --order=1 --min-width=16 --max-width=32 --check
for p in 1 2; do
    for model in gr hydro+gr mhd+gr; do
        "$dg" --physics="$model" --order="$p" --min-width=8 --max-width=16 \
            --final-time=0.025 --check
    done
done
"$dg" --physics=hydro+nuclear --min-width=4 --max-width=16 --final-time=0.01 \
    --check > dg_reacting.csv
```

The original driver passed the 14 focused CTest cases and the 74 tests
in `fo_ccz4_tests`. The focused DG CTest cases include smoke runs, an
order check for coupled gravity, and rejection of invalid module names.
The more extensive refinement sweep above intentionally records the
individual threshold failures.
