#!/usr/bin/env python3
"""Extract the M4 DG problem from a project checkout, adding real time samples."""
from pathlib import Path
from textwrap import indent
import sys

source = (sys.stdin.read() if sys.argv[1:] == ["-"]
          else Path("src/radiation_run.cpp").read_text())
# Omit the public dispatchers so the movie driver instantiates only the
# required DG order and rank. Keep the original setup and terminal checks.
end = "void runRadiationM1(Run const& run) {"
if source.count(end) != 1:
    raise RuntimeError("Unexpected radiation dispatch")
source = source.split(end)[0]
hook, main = Path(__file__).with_name("pairs.cpp.in").read_text().split("// MOVIE_MAIN\n")
advance = """            steps = advance(run.finalTime, cfl * spacing / (2 * order - 1),
                [&](double dt) { exchange.advance(grids, dt, rho, mu, gamma, ratio, spacing); });"""
if source.count(advance) != 1:
    raise RuntimeError("Expected one grouped exchange loop")
sys.stdout.write(source.replace(advance, indent(hook.rstrip(), " " * 12)) + main)
