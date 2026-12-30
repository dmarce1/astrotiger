"""Serial reproduction and independent checks of local aprox13 propagation.

Run from any directory. Output is CSV. A failed physical control is a valid
result. Invalid integrations and failed regression expectations are errors.
"""

import argparse
import csv
import math
import subprocess
import sys
from pathlib import Path


def cases(full):
    for fuel, large, small, n in (("co", "4e5", "3e4", 16), ("he", "2e7", "4e6", 12)):
        radius = "2e5" if fuel == "co" else "2e7"
        for mode in ("live", "coast", "inert"):
            yield f"{fuel} slab {radius} 12 0.7 1 amr {mode}", mode == "live"
        yield f"{fuel} gradient {large} {n} 0.7 1 amr live", True
        yield f"{fuel} gradient {small} 12 0.7 1 amr live", False
        if full:
            for zones, cfl, f, mesh in (
                (24, 0.7, 1, "amr"), (48, 0.7, 1, "amr"),
                (12, 0.35, 1, "amr"), (12, 0.7, 1, "uniform"),
                (12, 0.7, 0.5, "amr"), (12, 0.7, 0.2, "amr"),
                (16, 0.7, 0.5, "amr"), (10, 0.6, 0.2, "amr"),
            ):
                yield f"{fuel} slab {radius} {zones} {cfl} {f} {mesh} live", None
            dx = 2500 if fuel == "co" else 500000
            # The short C/O failure above already samples 12 cells at this dx.
            widths = (6, 8, 16, 20) if fuel == "co" else (8, 10, 12, 14, 16, 20)
            for zones in widths:
                yield f"{fuel} gradient {dx * zones} {zones} 0.7 1 amr live", None
            # Repeat both ends of the apparent transition at half the
            # timestep and separately at half the spacing. Record any flip.
            for zones in ((12, 16) if fuel == "co" else (12, 14)):
                yield f"{fuel} gradient {dx * zones} {zones} 0.35 1 amr live", None
                yield f"{fuel} gradient {dx * zones} {2 * zones} 0.7 1 amr live", None
    if full:
        yield "mix gradient 2e7 12 0.7 1 amr live", None


def fields(line):
    return dict(pair.split("=", 1) for pair in line.split()[1:])


def verify(lines, expected, network="aprox13"):
    inputs = fields(lines[0])
    if inputs["network"] != network:
        raise ValueError(f"Expected a {network} build")
    probes = [fields(line) for line in lines if line.startswith("probe ")]
    if not lines[-1].startswith("result "):
        raise ValueError("Missing final budget")
    result = fields(lines[-1])
    if any(not math.isfinite(float(value)) for row in [result, *probes] for value in row.values()):
        raise ValueError("Invalid numerical result")
    if any(abs(float(value)) > 1.e-9 for key, value in result.items() if key.endswith("_err")):
        raise ValueError("Conservation failure")
    if inputs["burn"] == "inert" and float(result["heat"]) != 0:
        raise ValueError("Heat in inert control")
    if inputs["burn"] == "coast" and (not probes or float(result["heat"]) <= 0
                                      or probes[0]["heat"] != result["heat"]):
        raise ValueError("Source shutoff failed")
    if inputs["mesh"] != "amr" and (int(result["joins"]) or int(result["splits"])):
        raise ValueError("Unexpected mesh changes")
    masked = int(inputs.get("mask", 1))
    if not masked and int(result["shock_veto"]):
        raise ValueError("Reactions suppressed with the mask disabled")
    passed = bool(int(result["sustained"]))
    if expected is not None and passed != expected:
        raise ValueError("Unexpected propagation outcome")
    if passed:
        if (len(probes) != 4 or (masked and int(result["shock_veto"]) == 0)
                or not all(int(p["shock"]) for p in probes)):
            raise ValueError("Missing shock evidence")
        if inputs["mesh"] == "amr" and int(result["splits"]) == 0:
            raise ValueError("No dynamic refinement")
        for probe in probes[1:]:
            if not (float(probe["seed"]) < 0.01 and float(probe["lag_R"]) < 1
                    and float(probe["q"]) > 1.e17
                    and (inputs["fuel"] != "co" or float(probe["O"]) < 0.4)):
                raise ValueError("Uncoupled front or contaminated ash")
        speeds = [(float(b["x"]) - float(a["x"])) / (float(b["t"]) - float(a["t"]))
                  for a, b in zip(probes, probes[1:])]
        if min(speeds) <= 0 or max(speeds) >= 1.15 * min(speeds):
            raise ValueError("Unsteady front")
        distance = float(probes[-1]["x"]) - float(probes[0]["x"])
        elapsed = float(probes[-1]["t"]) - float(probes[0]["t"])
        if not math.isclose(distance / elapsed, float(result["D"]), rel_tol=1.e-9):
            raise ValueError("Inconsistent speed")
    last = probes[-1] if probes else {}
    return {**inputs, **result, **{"last_" + k: last.get(k, "") for k in
            ("lag_R", "seed", "q", "Abar", "He", "C", "O", "Si", "Ni")}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("driver", type=Path)
    parser.add_argument("--full", action="store_true")
    args = parser.parse_args()
    writer = None
    first = {}
    for case, expected in cases(args.full):
        print(case, file=sys.stderr)
        output = subprocess.check_output([str(args.driver.resolve()), *case.split()], text=True)
        row = verify(output.splitlines(), expected)
        if row["start"] == "slab" and expected is not None and row["burn"] != "inert":
            probe = next(line for line in output.splitlines() if line.startswith("probe "))
            if first.setdefault(row["fuel"], probe) != probe:
                raise ValueError("Coast control disagrees before shutdown")
        if writer is None:
            writer = csv.DictWriter(sys.stdout, fieldnames=list(row))
            writer.writeheader()
        writer.writerow(row)
        sys.stdout.flush()


if __name__ == "__main__":
    main()
