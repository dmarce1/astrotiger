#!/bin/bash
# Usage from this directory: bash run.sh /path/to/octoII
set -eu
repo=$(realpath "${1:?Provide the OctoII source directory}")
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
# The pinned source subset contains no top-level CMakeLists.txt.
james=$(awk '/^#ifdef [[:alnum:]_]+_JAMES$/ {print $2; exit}' "$repo/src/gravity.cpp")
options=(-O3 -DNDEBUG -std=gnu++23 -march=native "-D${james:?Missing James guard in gravity.cpp}" -I"$repo/include")
g++ "${options[@]}" -ffp-contract=off -c axes.cpp -o axes.o
g++ "${options[@]}" axes.o "$repo"/src/gravity{,_multipole,_james}.cpp -lfftw3 -o axes
cp "$repo/benchmark/results/nodal_hermite_odd_fields.csv" control.csv
python3 exact.py
python3 measure.py
python3 decompose.py
python3 report.py

python3 knots.py
