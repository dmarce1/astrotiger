#!/usr/bin/env python3
"""Generate a private instrumented translation unit without editing the solver.

Run from the project root. Redirect standard output to a scratch .cpp file.
"""
from pathlib import Path
import sys

source = Path("src/volume_radiation.cpp").read_text()
capture = Path(__file__).with_name("shell.cpp.in").read_text()
hook, main = capture.split("// INSERT_CARTESIAN_SOLVER\n")


def inject(text, old, new):
    if text.count(old) != 1:
        raise RuntimeError("Expected one Cartesian solver insertion point for " + old)
    return text.replace(old, new)


source = inject(source, "namespace problems {\nnamespace volume {",
                hook + "namespace problems {\nnamespace volume {")
source = inject(source, "    snapshot(run, box, u, 0, 0, p.energyUnit, false);",
                """    ShellMovie movie;
    movie.frame(run, p, box, gas, u, 0, 0, false, ratio, initial, net);""")
source = inject(source,
                "    snapshot(run, box, u, steps + 1, t / p.timeUnit, p.energyUnit, t >= end);",
                """    movie.frame(run, p, box, gas, u, steps + 1, t / p.timeUnit, t >= end,
        ratio, initial, net);""")
# The movie calls materialRun<M1> directly. Exclude the CLI dispatch so
# compiling the recorder does not instantiate the other transport orders.
prefix, sep, _ = source.partition("void runVolumeRadiation(Run const& run)")
if not sep or not prefix.rstrip().endswith("namespace volume"):
    raise RuntimeError("Missing end of the volume solver")
sys.stdout.write(prefix + "}    // namespace problems\n" + main)
