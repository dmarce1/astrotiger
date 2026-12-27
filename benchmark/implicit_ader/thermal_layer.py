"""Audit the startup maps and isolate the nonlinear layer at fixed opacity."""

import csv
import math
import sys

from thermal import compare, read, reference, stability


def layers(writer):
    writer.writerow(["degree", "order", "z", "step_index", "pieces",
                     "radius", "angle_pi", "radius_delta"])
    seen = set()
    while sys.stdin.buffer.peek(1):
        n, p, z, index, count = read(5)
        key = int(n), int(p), z, int(count)
        if key in seen or count < 2:
            raise ValueError(f"Duplicate or trivial map {key}")
        seen.add(key)
        rho, angle, delta = stability(int((n + 3) * p), 3)
        if not (rho <= 1.00001 and delta < 1.e-5):
            raise ValueError(f"Review layer map {key}: {rho=}, {delta=}")
        writer.writerow([int(n), int(p), z, int(index), int(count), rho, angle, delta])
    if {k[:2] for k in seen} != {(n, p) for n in range(1, 5) for p in range(2, 5)}:
        raise ValueError("Missing nontrivial layer maps")


def refine(writer):
    writer.writerow(["z", "cells", "variant", "steps", "extra_predictors", "end_all",
                     "end_energy", "end_heat", "end_velocity", "order"])
    dt = .6 / (7 * 32)
    for z in (1, 3, 10, 30):
        final = reference(4, z / dt, dt, .075, 2)[1]
        coarse = {}
        for count in (32, 64, 128, 256):
            for variant, name in enumerate(("original", "graded", "half_dt")):
                if variant == 2 and count > 64:
                    continue
                depth, size, kind, steps, extra = read(5)
                if (depth, size, kind) != (z, count, variant):
                    raise ValueError("Unexpected refinement case")
                errors = compare(4, 4, read(count, 4, 7), final)
                rate = math.log2(coarse[name] / errors[0]) if count > 32 else ""
                if not (0 < errors[0] < .001):
                    raise ValueError(f"Invalid error at {z=} {count=} {name=}")
                if name == "graded" and count > 32 and rate < 3.3:
                    raise ValueError(f"Layer regression at {z=} {count=}: {rate=}")
                coarse[name] = errors[0]
                writer.writerow([z, count, name, int(steps), int(extra), *errors, rate])
    if sys.stdin.buffer.read(1):
        raise ValueError("Trailing refinement samples")


if __name__ == "__main__":
    {"layer": layers, "refine": refine}[sys.argv[1]](csv.writer(sys.stdout, lineterminator="\n"))
