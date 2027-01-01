#!/usr/bin/env bash
# Build a print copy without changing the color figures or the main TeX files.
set -euo pipefail
cd "$(dirname "$0")"
export TMPDIR=/var/tmp
work=$(mktemp -d "$TMPDIR/octoII_print.XXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
export MPLCONFIGDIR="$work/matplotlib" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -B figures.py --monochrome --output "$work/figures"
cp ./*.tex ./*.bib "$work/"
for support in aastex702.cls aasjournalv7.bst; do
    if [[ -f $support ]]; then cp "$support" "$work/"; fi
done
(
    cd "$work"
    for pass in 1 2 3 4; do
        pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode \
            -jobname=octoII '\def\OctoPrint{1}\input{octoII.tex}' > pass.log ||
            { tail -n 30 pass.log; exit 1; }
        if [[ $pass == 1 ]]; then
            bibtex octoII > refs.log || { tail -n 30 refs.log; exit 1; }
        fi
    done
    if grep -E 'Overfull|Float too large|LaTeX Warning|undefined|multiply defined|Warning.*destination' octoII.log; then exit 1; fi
)
cp "$work/octoII.pdf" octoII-bw.pdf
