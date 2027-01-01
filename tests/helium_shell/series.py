#!/usr/bin/env python3
"""Seeded controls. Save exact commands, raw histories and pair decisions."""
import sys
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from tools import physical_constants as pc


def profile(path):
    """Take basal/central anchors from an outer-to-inner DWD equilibrium file."""
    lines = path.read_text().splitlines()
    if lines[0].split() != "zone radius_cm mass rho temperature he4 c12 o16".split():
        raise ValueError("Expected a DWD equilibrium profile")
    rows = []
    for index, line in enumerate(lines[1:], 1):
        zone, r, mass, rho, t, he, c, o = map(float, line.split())
        if not (zone == index and r > 0 and mass > 0 and rho > 0 and t > 0 and
                all(map(math.isfinite, (r, mass, rho, t, he, c, o))) and
                min(he, c, o) >= 0 and abs(he + c + o - 1) < 1.e-9 and
                abs(c - o) < 1.e-9 and (not rows or r < rows[-1][0] and mass < rows[-1][1])):
            raise ValueError(f"Invalid equilibrium zone {index} or unequal C/O")
        rows.append((r, mass, rho, t, he))
    first = next((i for i, row in enumerate(rows) if row[4] < 0.5), None)
    if not first or any(row[4] != 0 for row in rows[first:]):
        raise ValueError("Expected a single He shell over 50/50 C/O")
    base, mass = rows[first][:2]
    g = pc.GRAVITATIONAL_CONSTANT * mass * pc.SOLAR_MASS / base ** 2
    return dict(base=base, height=rows[0][0] - base, gravity=g, helium=rows[first-1][4],
                rho=rows[first-1][2], temperature=rows[first-1][3]), dict(
                    rho=rows[-1][2], temperature=rows[-1][3])


def command(kind, n, scale=2.e7, rho=1.e6, temperature=1.e8, amplitude=2.e9,
            cfl=0.6, cap=1, mesh="uniform", burn="live", mask="mask",
            base=5.e8, height=4.e7, gravity=5.e8, helium=1):
    data = [kind, n, scale, rho, temperature, amplitude, cfl, cap, mesh, burn, mask]
    if kind == "he":
        data += [base, height, gravity, helium]
    return list(map(str, data))


def cases(kind, n, group, anchors):
    params = dict(cfl=0.6) if kind == "he" else dict(scale=1.e4, rho=1.e7, amplitude=1.5, cfl=0.15)
    if anchors:
        params.update(anchors[0 if kind == "he" else 1])
    if group == "controls":
        changes = dict(live={}, inert=dict(burn="inert"), coast=dict(burn="coast"),
                       weak=dict(amplitude=4.e8 if kind == "he" else 1.1))
    elif group == "sensitivity":
        changes = dict(half_dt=dict(cfl=params["cfl"] / 2), cap=dict(cap=0.1), unmasked=dict(mask="open"),
                       adaptive=dict(mesh="amr"), early=dict(mesh="early"),
                       edge4=dict(mesh="edge4"), edge8=dict(mesh="edge8"))
    elif group == "geometry" and kind == "he":
        changes = dict(mix=dict(helium=0.9), thin=dict(height=params.get("height", 4.e7) / 2),
                       gravity=dict(gravity=params.get("gravity", 5.e8) / 2),
                       radius=dict(base=params.get("base", 5.e8) * 2))
    elif group == "geometry":
        changes = dict(small=dict(scale=1.e3), large=dict(scale=1.e5),
                       moderate=dict(amplitude=1.25), strong=dict(amplitude=2.0))
    else:
        changes = dict(live={})
    for name, change in changes.items():
        yield f"{kind}_{n}_{name}", command(kind, n, **(params | change))


def values(line):
    return dict(field.split("=", 1) for field in line.split()[1:])


def evaluate(binary, output, key, args):
    cmd = [str(binary.resolve()), *args]
    path = output / f"{key}.txt"
    with path.open("x") as log:
        print(json.dumps(cmd), file=log, flush=True)
        subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, check=True)
    lines = path.read_text().splitlines()
    probes = [values(line) for line in lines if line.startswith("probe ")]
    if not lines[-1].startswith("result "):
        raise RuntimeError(f"{key} has no result")
    result = values(lines[-1])
    if int(result["probes"]) != len(probes) or float(result["balance"]) >= 1.e-9:
        raise RuntimeError(f"{key} incomplete history or failed budgets")
    if args[9] != "live" and int(result["candidate"]):
        raise RuntimeError(f"{key} nonreacting control passed")
    if args[9] == "inert" and float(result["heat"]) != 0:
        raise RuntimeError(f"{key} generated inert heat")
    return result, probes


def pair(runs):
    """Require independent propagation beyond the matched source shutoff."""
    live, lp = runs["live"]
    coast, cp = runs["coast"]
    if lp[:1] != cp[:1]:
        raise RuntimeError("Different histories before source shutoff")
    if cp and float(coast["heat"]) != float(cp[0]["heat"]):
        raise RuntimeError("Heat changed after source shutoff")
    if not int(live["candidate"]):
        return "no_candidate"
    if len(cp) < 4:
        return "candidate_coast_incomplete"
    if (float(live["D"]) > 1.05 * float(coast["D"]) and
            float(lp[-1]["q"]) > float(cp[-1]["q"]) + 1.e17):
        return "separated_candidate"
    return "unresolved_coast"


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("binary", type=Path)
    ap.add_argument("output", type=Path)
    ap.add_argument("--levels", type=int, nargs="+", default=[2, 4, 8])
    ap.add_argument("--kinds", choices=["he", "co"], nargs="+", default=["he", "co"])
    ap.add_argument("--groups", choices=["controls", "sensitivity", "geometry", "live"],
                    nargs="+", default=["controls"])
    ap.add_argument("--profile", type=Path)
    args = ap.parse_args()
    groups = dict.fromkeys(args.groups)
    if "controls" in groups:
        groups.pop("live", None)
    anchors = profile(args.profile) if args.profile else None
    args.output.mkdir(parents=True)
    manifest = {"executable_sha256": hashlib.sha256(args.binary.read_bytes()).hexdigest(),
                "anchors": anchors}
    if anchors:
        manifest["profile_sha256"] = hashlib.sha256(args.profile.read_bytes()).hexdigest()
    (args.output / "inputs.json").write_text(json.dumps(manifest, indent=2) + "\n")
    with (args.output / "results.csv").open("x") as out:
        writer = None
        for n in dict.fromkeys(args.levels):
            for kind in dict.fromkeys(args.kinds):
                for group in groups:
                    runs = {}
                    for key, params in cases(kind, n, group, anchors):
                        result, probes = evaluate(args.binary, args.output, key, params)
                        runs[key.split("_", 2)[-1]] = (result, probes)
                        if writer is None:
                            writer = csv.DictWriter(out, ["key", *result])
                            writer.writeheader()
                        writer.writerow(dict(key=key, **result))
                        out.flush()
                        print(key, result["candidate"], result["D"], result["balance"], flush=True)
                    if group == "controls":
                        decision = pair(runs)
                        (args.output / f"{kind}_{n}_pair.txt").write_text(decision + "\n")
                        print(kind, n, decision, flush=True)


if __name__ == "__main__":
    main()
