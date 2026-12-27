"""Audit the adaptive maps and isolate the nonlinear layer at fixed opacity."""

import csv
import math
import sys

import numpy as np

from thermal import compare, diagnostic, read, reference, stability


def layers(writer):
    writer.writerow(["degree", "order", "z", "limit", "pieces",
                     "radius", "angle_pi", "radius_delta"])
    seen = set()
    expected = set()
    while sys.stdin.buffer.peek(1):
        n, p, z, limit, count = read(5)
        key = int(n), int(p), z, int(count)
        if key in seen or not 2 <= count <= limit:
            raise ValueError(f"Duplicate or trivial map {key}")
        expected.update((*key[:3], k) for k in range(2, int(limit) + 1))
        seen.add(key)
        rho, angle, delta = stability(int((n + 3) * p), 3)
        if not (rho <= 1.00001 and delta < 1.e-5):
            raise ValueError(f"Review layer map {key}: {rho=}, {delta=}")
        writer.writerow([int(n), int(p), z, int(limit), int(count), rho, angle, delta])
    if seen != expected or {k[:2] for k in seen} != {(n, p) for n in range(1, 5) for p in range(2, 5)}:
        raise ValueError("Missing nontrivial layer maps")


def refine(writer):
    writer.writerow(["z", "cells", "variant", "steps", "extra_predictors", "end_all",
                     "end_energy", "end_heat", "end_velocity", "order"])
    dt = .6 / (7 * 32)
    for z in (1, 3, 10, 30):
        final = reference(4, z / dt, dt, .075, 2)[1]
        coarse = {}
        for count in (32, 64, 128, 256):
            for variant, name in enumerate(("original", "adaptive", "half_dt")):
                if variant == 2 and count > 64:
                    continue
                depth, size, kind, steps, extra = read(5)
                if (depth, size, kind) != (z, count, variant):
                    raise ValueError("Unexpected refinement case")
                errors = compare(4, 4, read(count, 4, 7), final)
                rate = math.log2(coarse[name] / errors[0]) if count > 32 else ""
                if not (0 < errors[0] < .001):
                    raise ValueError(f"Invalid error at {z=} {count=} {name=}")
                if name == "adaptive" and count > 32 and rate < 3.3:
                    raise ValueError(f"Layer regression at {z=} {count=}: {rate=}")
                coarse[name] = errors[0]
                writer.writerow([z, count, name, int(steps), int(extra), *errors, rate])
    if sys.stdin.buffer.read(1):
        raise ValueError("Trailing refinement samples")


def pulse(writer):
    writer.writerow(["degree", "z", "method", "first_all", "end_all",
                     "split_before", "split_trigger", "split_last", "extra_predictors",
                     "peak_pieces", "energy_drift", "momentum_drift", "completed"])
    dt = .6 / (7 * 32)
    for n in range(1, 5):
        for z in (1, 3, 10, 30, 100, 1000):
            start, end = reference(n, z / dt, dt, .075, 2)
            control = None
            for mode, method in enumerate(("unsplit", "adaptive", "imex")):
                degree, depth, which, before = read(4)
                if (degree, depth, which, before) != (n, z, mode, 0):
                    raise ValueError("Bad pulse history header")
                counts = []
                states = []
                for i in range(28):
                    work = read(3)
                    if work[0] < 0:
                        if mode != 2 or i != 0:
                            raise ValueError("Unexpected pulse failure")
                        break
                    counts.append(work)
                    states.append(read(32, 4, n + 3))
                if not states:
                    writer.writerow([n, z, method, *[math.nan] * 9, 0])
                    continue
                counts = np.array(counts, dtype=int)
                drift = diagnostic(n, 4, np.array(states))
                if not (max(drift[:2]) < 1.e-13 and min(drift[2:4]) > 0):
                    raise ValueError("Pulse lost conservation or positivity")
                if mode == 1 and not (counts[0, 0] > 0 and counts[-1, 0] == 0):
                    raise ValueError(f"Pulse activation failed {n=} {z=} {counts=}")
                first = compare(n, 4, states[0], start)[0]
                last = compare(n, 4, states[-1], end)[0]
                if not (math.isfinite(first) and math.isfinite(last)):
                    raise ValueError("Invalid pulse error")
                if mode == 0:
                    control = last
                if mode == 1 and last >= control:
                    raise ValueError(f"Delayed pulse did not improve at {n=} {z=}")
                writer.writerow([n, z, method, first, last, 0, counts[0, 0], counts[-1, 0],
                                 counts[:, 1].sum(), counts[:, 2].max(), *drift[:2], len(states)])
    if sys.stdin.buffer.read(1):
        raise ValueError("Trailing pulse data")


if __name__ == "__main__":
    {"layer": layers, "refine": refine, "pulse": pulse}[sys.argv[1]](csv.writer(sys.stdout, lineterminator="\n"))
