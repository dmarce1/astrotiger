"""Search actual DWD histories for hot, fuel-consuming tracers.

Each CSV row is the first candidate on one trajectory for one stage.
A sequence of new candidates can be compared with the advancing pressure
front. Heating, local burning and a self-sustained detonation are distinct.
"""

import argparse
import csv
from collections import deque
from itertools import pairwise
from math import fsum, isfinite
from pathlib import Path
import sys

import numpy as np

from .ejecta import History, samples
from .network import postprocess


def search(directory, freeze_cold=False):
    history = History(directory / "tracers.bin")
    # Retain only the evolving component positions. Inactive stars no
    # longer compete for a tracer after their measured mass vanishes.
    centers = np.empty((len(history.times), 2, 3))
    present = np.empty(centers.shape[:2], dtype=bool)
    with (directory / "binary.csv").open() as stream:
        for i, (row, t) in enumerate(zip(csv.DictReader(stream), history.times, strict=True)):
            if int(row["cycle"]) != i or float(row["time_s"]) != t:
                raise ValueError("Tracer and binary clocks disagree")
            for k, name in enumerate(("primary", "secondary")):
                mass = float(row[f"{name}_mass_g"])
                center = [float(row[f"{name}_{d}"]) for d in "xyz"]
                if not isfinite(mass) or mass < 0 or (mass > 0 and not all(map(isfinite, center))):
                    raise ValueError(f"Invalid {name} mass or center at cycle {i}")
                centers[i, k] = center
                present[i, k] = mass > 0
    for trace in history:
        knots = samples(history.times, trace)
        if np.any(trace.rows[:, 6:8] <= 0):
            raise ValueError(f"Invalid sample for tracer {trace.id}")
        if trace.rows[:, 7].max() < 3.e8:
            # Hot traces go through network.molar. Check cold seeds without
            # expanding their sparse fractions to the full reaction network.
            fractions = trace.initial.values()
            if (not all(0 <= x <= 1. + 1.e-12 for x in fractions)
                    or abs(fsum(fractions) - 1.) > 1.e-12):
                raise ValueError(f"Invalid seed composition for tracer {trace.id}")
            continue
        prior = deque([trace.initial], maxlen=5)
        found = set()
        for i, interval in enumerate(pairwise(knots), 1):
            abundance = postprocess(interval, prior[-1], freeze_cold=freeze_cold)
            old = prior[0]
            prior.append(abundance)
            t, rho, temp = interval[1]
            if temp < 3.e8:
                continue
            position = trace.rows[i, :3]
            radius = np.linalg.norm(position - centers[i], axis=1)
            if not present[i, 0] or (present[i, 1] and radius[0] >= radius[1]):
                continue
            for fuel, threshold in (("he4", 3.e8), ("c12", 1.5e9)):
                # The native seed can omit species that sn160 fills with zero.
                before = old.get(fuel, 0.)
                if fuel in found or temp < threshold or before < .01 or abundance[fuel] > .8 * before:
                    continue
                if fuel == "c12" and (old.get("he4", 0.) >= .01 or rho < 1.e6):
                    continue
                found.add(fuel)
                yield (fuel, trace.id, trace.mass, history.times[max(0, i-5)], t, *position, radius[0], rho, temp,
                       before, abundance[fuel], abundance["o16"] - old.get("o16", 0.),
                       abundance["ne20"] - old.get("ne20", 0.))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--freeze-cold", action="store_true")
    args = parser.parse_args()
    out = csv.writer(sys.stdout)
    out.writerow(("candidate", "id", "mass_g", "time_before_s", "time_s", "x", "y", "z", "primary_radius_cm", "rho",
                  "T_K", "X_before", "X_after", "delta_O16", "delta_Ne20"))
    out.writerows(search(args.directory, args.freeze_cold))


if __name__ == "__main__":
    main()
