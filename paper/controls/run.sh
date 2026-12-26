#!/bin/bash
# Usage from this directory: bash run.sh /path/to/astrotiger
set -eu
repo=$(realpath "${1:?Provide the AstroTiger source directory}")
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
options=(-O3 -DNDEBUG -std=gnu++23 -march=native -DASTROTIGER_JAMES -I"$repo/include")
g++ "${options[@]}" -ffp-contract=off -c axes.cpp -o axes.o
g++ "${options[@]}" axes.o "$repo"/src/gravity{,_multipole,_james}.cpp -lfftw3 -o axes
cp "$repo/benchmark/results/nodal_hermite_odd_fields.csv" control.csv
python3 exact.py
python3 measure.py
python3 decompose.py
python3 report.py

python3 knots.py
