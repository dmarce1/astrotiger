"""Compare final energy density on matched grids, using spherical volumes as needed."""
from pathlib import Path
import argparse
import csv
import numpy as np

from radiation import triplet
from run import cases


def compare(data, out):
    with (out / "radiation_differences.csv").open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["case", "problem", "width", "time", "L1_M1_M2", "L1_M1_M3", "L1_M2_M3"])
        for key, name, width in cases():
            if not name.endswith("_m1"):
                continue
            base = name[:-3]
            ts = triplet(data, base)
            if key in ("R01", "R09"):
                j = np.arange(width, dtype=float)
                volume = j * (j + 1) + 1/3
            else:
                volume = 1.
            e = [volume * t["E"] for t in ts]
            diff = [np.sum(np.abs(e[i]-e[j])) / np.sum(e[i]) for i,j in [(0,1), (0,2), (1,2)]]
            if not np.isfinite(diff).all():
                raise ValueError(name)
            writer.writerow([key, base, width, ts[0]["time"]] + diff)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("data", type=Path)
    p.add_argument("out", type=Path)
    args = p.parse_args()
    compare(args.data, args.out)
