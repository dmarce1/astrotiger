"""Compare two matched, untimed restart audits in bounded memory."""
import argparse
import csv
import json
import math
from pathlib import Path
import struct

from measure import require

CELL = struct.Struct("<20d")
BUDGET = {"energy_error_erg": "energy_erg", "mass_error_g": "mass_g",
          "Jz_error": "Jz", "escaped_Jz": "Jz"}
EXACT = {"level", "cells", "cycle", "poisson_width", "driving", "point_mass_L1", "L1_valid"}


def matched_inputs(left, right):
    require(left["audit"] and right["audit"], "Require diagnostic replay")
    for key in ("input_sha256", "config_sha256"):
        require(left[key] == right[key], f"Unmatched {key}")
    a, b = left["manifest"], right["manifest"]
    for key in ("source_revision", "fixture_id", "origin", "warmup", "machine"):
        require(a[key] == b[key], f"Unmatched {key}")
    # Allow the original equal-threads-per-site comparison and a fixed worker budget.
    ca, cb = a["controls"].copy(), b["controls"].copy()
    ta, tb = ca.pop("threads_per_site"), cb.pop("threads_per_site")
    require(ca == cb, "Unmatched controls")
    if ta != tb:
        require(ta*a["localities"] == tb*b["localities"] and a["allocation"] == b["allocation"],
                "Unmatched worker budget")


def compare(left, right, a, b, tolerance=2e-10):
    matched_inputs(left, right)
    reference = left["manifest"]
    require((reference["backend"], reference["localities"], reference["storage"],
             reference["screen"]) == ("cpu", 1, "full", "off"), "Wrong reference")
    worst = {}

    def check(key, x, y, scale=None):
        require(math.isfinite(x) and math.isfinite(y), "Nonfinite comparison")
        error = abs(x-y)/(1 + abs(x if scale is None else scale))
        require(error <= tolerance, f"{key} changed by {error:g} scaled")
        worst[key] = max(worst.get(key, 0), error)

    cycles = [s["cycle"] for s in left["intervals"]]
    require(cycles and cycles == [s["cycle"] for s in right["intervals"]], "Unmatched window")
    with (a/"binary.csv").open() as f, (b/"binary.csv").open() as g:
        count = 0
        for x, y in zip(csv.DictReader(f), csv.DictReader(g), strict=True):
            if int(x["cycle"]) < cycles[0]:
                continue
            require(int(x["cycle"]) == cycles[count] and x.keys() == y.keys(), "Missing epoch")
            count += 1
            for key in x:
                if key in EXACT:
                    require(x[key] == y[key], f"{key} differs")
                else:
                    check(key, float(x[key]), float(y[key]), float(x[BUDGET.get(key, key)]))
            name = f"audit_{x['cycle']}.bin"
            expected = int(x["cells"])*CELL.size
            require((a/name).stat().st_size == (b/name).stat().st_size == expected, "Short cell audit")
            with (a/name).open("rb") as p, (b/name).open("rb") as q:
                for _ in range(int(x["cells"])):
                    u, v = CELL.unpack(p.read(CELL.size)), CELL.unpack(q.read(CELL.size))
                    require(u[:5] == v[:5], "Changed layout or shock mask")
                    check("energy", u[5], v[5])
                    check("pressure", u[6], v[6])
                    for j in range(7, 20):
                        check("partial_density", u[j], v[j])
        require(count == len(cycles), "Truncated history")
    with (a/"tracers.bin").open("rb") as f, (b/"tracers.bin").open("rb") as g:
        for x, y in zip(iter(lambda: f.read(65536), b""), iter(lambda: g.read(65536), b""), strict=True):
            # Seed and original frames were already checked byte for byte by measure.py.
            if x == y:
                continue
            for (u,), (v,) in zip(struct.iter_unpack("<d", x), struct.iter_unpack("<d", y), strict=True):
                check("tracer", u, v)
    return dict(max_scaled_error=worst, tolerance=tolerance, accepted=count,
                unresolved=["physical front identification", "front and tracer partition crossings"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("reference", "candidate", "reference_dir", "candidate_dir"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    print(json.dumps(compare(json.loads(args.reference.read_text()), json.loads(args.candidate.read_text()),
                             args.reference_dir, args.candidate_dir), indent=2))
