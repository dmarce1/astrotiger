"""Matched finite-distance sweeps. Run one serial group per invocation.

Keep the single-case stdout for a full audit by running the case printed to
stderr. All speeds use the stationary upstream frame. Raw CGS outputs retain
failed physical controls and incomplete transits.
"""

import argparse
import csv
import math
from pathlib import Path
import subprocess
import sys

from survey import fields, verify


def cases(group):
    for fuel, radius, dx, sizes in (("he", "2e7", 500000, (12, 14)),
                                    ("co", "2e5", 2500, (12, 16))):
        slab = f"{fuel} slab {radius}"
        if group == "front":
            for n in (12, 24, 48):
                yield f"{slab} {n} 0.7 1 amr live", True
        elif group == "controls":
            for n in (6, 12, 24):
                for mode in ("inert", "coast"):
                    yield f"{slab} {n} 0.7 1 amr {mode}", False
        elif group == "control_policy":
            for mode in ("inert", "coast"):
                for options in ("0.35 1 amr", "0.7 1 edge6", "0.7 1 edge8", "0.7 1 uniform"):
                    yield f"{slab} 12 {options} {mode}", False
            # Neither the cap nor the shock veto affects an inert blast.
            yield f"{slab} 12 0.7 0.1 amr coast", False
            yield f"{slab} 12 0.7 1 amr coast unmask", False
        elif group == "policy":
            for variant in ("0.35 1 amr live", "0.7 0.1 amr live", "0.7 0.2 amr live",
                            "0.7 0.5 amr live", "0.7 1 amr live unmask",
                            "0.7 1 edge6 live", "0.7 1 edge8 live", "0.7 1 uniform live"):
                yield f"{slab} 12 {variant}", None
        elif group == "gradient":
            for size in sizes:
                for factor, cfl in ((1, 0.7), (1, 0.35), (2, 0.7), (4, 0.7)):
                    yield f"{fuel} gradient {dx * size} {factor * size} {cfl} 1 amr live", None
        elif group == "distance" and fuel == "he":
            for n in (12, 24):
                yield f"{slab} {n} 0.7 1 amr live mask 18", None
        elif group == "network" and fuel == "he":
            for material in ("he", "mix"):
                yield f"{material} slab {radius} 12 0.7 1 amr live", None


def diagnose(lines, row):
    """Preserve the failing conditions even when the final band passes."""
    probes = [fields(line) for line in lines if line.startswith("probe ")]
    if len(probes) != int(row["probes"]):
        raise ValueError("Inconsistent probe count")
    failed = [] if len(probes) == 4 else ["incomplete"]
    speeds = []
    for j, b in enumerate(probes):
        if not int(b["shock"]):
            failed.append(f"shock@{j + 1}")
        if j == 0:
            continue
        a = probes[j - 1]
        distance = float(b["x"]) - float(a["x"])
        speeds.append(distance / (float(b["t"]) - float(a["t"])))
        row[f"D{j}"] = speeds[-1]
        delta = (float(b["heat"]) - float(a["heat"])) / (float(row["rho"]) * distance)
        for name, bad in (("lag", float(b["lag_R"]) >= 1), ("seed", float(b["seed"]) >= 0.01),
                          ("band", float(b["q"]) <= 1e17), ("swept", delta <= 1e17),
                          ("oxygen", row["fuel"] == "co" and float(b["O"]) >= 0.4)):
            if bad:
                failed.append(f"{name}@{j + 1}")
    if speeds and min(speeds) <= 1.5 * float(row["sound"]):
        failed.append("slow")
    if speeds and max(speeds) >= 1.15 * min(speeds):
        failed.append("spread")
    if bool(failed) == bool(int(row["sustained"])):
        raise ValueError("Independent propagation decision disagrees")
    row["failed"] = " ".join(failed)


def matched(build, lines, row):
    """Compare at the measured last interval speed and parcel age."""
    parcel = next(fields(line) for line in lines if line.startswith("parcel "))
    if not (float(parcel["seed"]) < 0.01 and float(parcel["age"]) > 0):
        raise ValueError("No fresh post-shock parcel")
    row.update({"free_" + k: v for k, v in parcel.items()})
    for change in ("0.005", "0.0025"):
        cmd = [build / "steady", row["fuel"], str(row["D3"]), parcel["age"], change]
        raw = subprocess.check_output(cmd, text=True).splitlines()
        zone, profile = map(fields, raw)
        truncated = raw[1].startswith("truncated ")
        if not raw[0].startswith("zone ") or not (truncated or raw[1].startswith("profile ")):
            raise ValueError("Missing reference output")
        for sample in (zone, profile):
            stopped = sample is profile and truncated
            if (sample["network"] != row["network"] or sample["fuel"] != row["fuel"]
                    or (stopped and not 0 < float(sample["age"]) < float(parcel["age"]))
                    or (not stopped and not math.isclose(float(sample["age"]), float(parcel["age"])))
                    or not math.isclose(float(sample["D_input"]), row["D3"])
                    or not (0 <= float(sample["X"]) <= 1 and float(sample["q"]) > 0)):
                raise ValueError("Mismatched shock or parcel")
        for key in ("q", "X"):
            row[f"zone_{key}"] = zone[key]
        row[f"truncated_{change}"] = int(truncated)
        for key in ("age", "x_cm", "q", "X"):
            row[f"steady_{key}_{change}"] = profile[key]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    parser.add_argument("group", choices=("front", "controls", "control_policy", "policy",
                                          "gradient",
                                          "distance", "network"))
    parser.add_argument("--network", choices=("aprox13", "he-burn-19am"), default="aprox13")
    parser.add_argument("--skip", type=int, default=0, help="omit this many completed cases")
    args = parser.parse_args()
    writer = None
    for index, (case, expected) in enumerate(cases(args.group)):
        if index < args.skip:
            continue
        print(case, file=sys.stderr, flush=True)
        cmd = [args.build / "planar", *case.split()]
        lines = subprocess.check_output(cmd, text=True).splitlines()
        row = verify(lines, expected, args.network)
        row.update(dict.fromkeys(("D1", "D2", "D3"), ""))
        diagnose(lines, row)
        if args.group == "front":
            matched(args.build, lines, row)
        if writer is None:
            writer = csv.DictWriter(sys.stdout, fieldnames=row)
            writer.writeheader()
        writer.writerow(row)
        sys.stdout.flush()


if __name__ == "__main__":
    main()
