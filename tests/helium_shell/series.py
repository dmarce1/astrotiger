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
            base=5.e8, height=4.e7, gravity=5.e8, helium=1, radial=0, dt=0):
    data = [kind, n, scale, rho, temperature, amplitude, cfl, cap, mesh, burn, mask]
    if kind == "he":
        data += [base, height, gravity, helium]
        if radial or dt:
            data.append(radial)
    if dt:
        data.append(dt)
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


VARIANTS = ("reference", "half_dt", "cap", "unmasked", "weak", "cold", "half_g", "thin", "mix")
MODES = ("live", "coast", "inert")


def matched(kind, n, variant, anchors=None, radial=0, dt=0, pulse=3.):
    """Change one input, then hold it fixed across all three source histories."""
    he = kind == "he"
    params = dict(cfl=0.6, radial=radial) if he else dict(scale=1.e4, rho=1.e7, amplitude=pulse, cfl=0.15)
    if anchors:
        params.update(anchors[0 if he else 1])
    params["dt"] = dt
    changes = dict(reference={}, cap=dict(cap=0.1), unmasked=dict(mask="open"),
                   half_dt=dict(dt=dt / 2) if dt else dict(cfl=params["cfl"] / 2),
                   weak=dict(amplitude=4.e8 if he else 1.5))
    if he:
        changes.update(cold=dict(amplitude=2.5e8), half_g=dict(gravity=params.get("gravity", 5.e8) / 2),
                       thin=dict(height=params.get("height", 4.e7) / 2), mix=dict(helium=0.9))
    if variant not in changes:
        raise ValueError(f"{variant} requires --kinds he")
    params.update(changes[variant])
    return {mode: command(kind, n, burn=mode, **params) for mode in MODES}


def values(line):
    return dict(field.split("=", 1) for field in line.split()[1:])


def history(path, mode):
    # Large station histories stay on disk. Keep only the four passages.
    probes = []
    with path.open() as log:
        header = values(next(line for line in log if line.startswith("case ")))
        last = ""
        for last in log:
            if last.startswith("probe "):
                probes.append(values(last))
    if not last.startswith("result "):
        raise RuntimeError(f"{path} has no result")
    result = values(last)
    if (len(probes) > 4 or int(result["probes"]) != len(probes) or
            not all(math.isfinite(float(x)) for record in [result, *probes] for x in record.values()) or
            not 0 <= float(result["balance"]) < 1.e-9):
        raise RuntimeError(f"{path} invalid history or failed budgets")
    if mode != "live" and int(result["candidate"]):
        raise RuntimeError(f"{path} nonreacting control passed")
    if mode == "inert" and any(float(result[field]) for field in ("heat", "consumed")):
        raise RuntimeError(f"{path} generated inert heat or consumed fuel")
    if mode != "live" and any(float(p[k]) for p in probes for k in ("new_loss", "new_heat")):
        raise RuntimeError(f"{path} nonzero local source in control")
    return result | header, probes


def evaluate(binary, output, key, args):
    cmd = [str(binary.resolve()), *args]
    path = output / f"{key}.txt"
    with path.open("x") as log:
        print(json.dumps(cmd), file=log, flush=True)
        subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, check=True)
    return history(path, args[9])


def pair(runs):
    """Require independent propagation beyond the matched source shutoff."""
    live, lp = runs["live"]
    coast, cp = runs["coast"]
    if lp[:1] != cp[:1]:
        raise RuntimeError("Different histories before source shutoff")
    if not cp and live != coast:
        raise RuntimeError("Coast diverged without reaching shutoff")
    if cp and any(record[k] != cp[0][k] for record in [coast, *cp[1:]] for k in ("heat", "consumed")):
        raise RuntimeError("Heat or fuel changed after source shutoff")
    if not int(live["candidate"]):
        return "no_candidate"
    if len(cp) < 4:
        return "candidate_coast_incomplete"
    if not int(coast["frame"]):
        return "candidate_coast_invalid_frame"
    if (float(live["D"]) > 1.05 * float(coast["D"]) and
            float(lp[-1]["q"]) > float(cp[-1]["q"]) + 1.e17):
        return "separated_candidate"
    return "unresolved_coast"


def transit(result, probes):
    """Recompute the relative distances from printed physical coordinates."""
    lengths, speeds = [], []
    valid = True
    for a, b in zip(probes, probes[1:]):
        dt = float(b["t"]) - float(a["t"])
        if dt <= 0 or float(b["x"]) <= float(a["x"]):
            raise ValueError("Unordered passages")
        distance = float(b["x"]) - float(a["x"]) - dt * (float(b["upstream"]) + float(a["upstream"])) / 2
        ok = distance > 0 and float(b["M"]) > float(a["M"])
        if ok != bool(int(b["frame"])):
            raise ValueError("Inconsistent upstream displacement or swept mass")
        valid &= ok
        lengths.append(distance)
        speeds.append(distance / dt if ok else None)
    if valid != bool(int(result["frame"])):
        raise ValueError("Inconsistent frame flag")
    if not valid or len(probes) < 4:
        if int(result["candidate"]) or any(float(result[k]) for k in ("D", "Dmin", "Dmax")):
            raise ValueError("Unavailable transit reported a speed or candidate")
        return None, speeds
    mean = sum(lengths) / (float(probes[-1]["t"]) - float(probes[0]["t"]))
    for k, value in zip(("D", "Dmin", "Dmax"), (mean, min(speeds), max(speeds))):
        if not math.isclose(value, float(result[k]), rel_tol=1.e-7):
            raise ValueError(f"Inconsistent measured {k}")
    return mean, speeds


def compare(key, runs):
    live, probes = runs["live"]
    decision = pair(runs)
    speeds = {mode: transit(*runs[mode]) for mode in MODES}
    d, intervals = speeds["live"]
    coast = speeds["coast"][0]
    row = dict(key=key, decision=decision, switched=int(bool(probes)), D=d, coast=coast,
               inert=speeds["inert"][0], excess=d - coast if d and coast else None,
               spread=max(intervals) / min(intervals) if d else None)
    # Evidence from the network itself, separate from the original front gates.
    for i in range(1, 4):
        b = probes[i] if i < len(probes) else {}
        row[f"D{i}"] = intervals[i-1] if b else None
        for k in ("lag_R", "fresh", "shock", "new_loss", "new_heat", "gaps", "shocked", "samples"):
            row[f"{k}{i}"] = b.get(k)
    row["local_source"] = (int(all(float(p["new_loss"]) > 0 and float(p["new_heat"]) > 0
                                   for p in probes[1:]))
                           if d and not any(int(p["gaps"]) for p in probes[1:]) else None)
    return row


def study(args, anchors, out):
    writer = comparison = None
    with (args.output / "pairs.csv").open("x") as pairs:
        for kind in dict.fromkeys(args.kinds):
            for n in dict.fromkeys(args.levels):
                for variant in dict.fromkeys(args.matched):
                    key = f"{kind}_{n}_{variant}"
                    runs = {}
                    for mode, params in matched(kind, n, variant, anchors, args.radial, args.dt, args.pulse).items():
                        name = f"{key}_{mode}"
                        runs[mode] = evaluate(args.binary, args.output, name, params)
                        row = dict(key=name, **runs[mode][0])
                        if writer is None:
                            writer = csv.DictWriter(out, row.keys())
                            writer.writeheader()
                        writer.writerow(row)
                        out.flush()
                    row = compare(key, runs)
                    if comparison is None:
                        comparison = csv.DictWriter(pairs, row.keys())
                        comparison.writeheader()
                    comparison.writerow(row)
                    pairs.flush()
                    print(key, row["decision"], row["D"], row["local_source"], flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("binary", type=Path)
    ap.add_argument("output", type=Path)
    ap.add_argument("--levels", type=int, nargs="+", default=[2, 4, 8])
    ap.add_argument("--kinds", choices=["he", "co"], nargs="+", default=["he", "co"])
    mode = ap.add_mutually_exclusive_group()
    mode.add_argument("--groups", choices=["controls", "sensitivity", "geometry", "live"], nargs="+")
    mode.add_argument("--matched", choices=VARIANTS, nargs="+", help="one live/coast/inert triplet per variant")
    ap.add_argument("--radial", type=int, default=0, help="fixed target rows per R for matched He")
    ap.add_argument("--dt", type=float, default=0, help="fixed seconds for matched runs, zero uses CFL")
    ap.add_argument("--pulse", type=float, default=3., help="reference C/O amplitude for matched runs")
    ap.add_argument("--profile", type=Path)
    args = ap.parse_args()
    if not args.matched and (args.radial or args.dt or args.pulse != 3.):
        ap.error("--radial, --dt and --pulse require --matched")
    if not (0 <= args.dt < math.inf and 1 <= args.pulse <= 4 and 0 <= args.radial <= 64
            and args.radial % 2 == 0):
        ap.error("Invalid timestep, C/O pulse or radial resolution")
    if "co" in args.kinds and (args.radial or set(args.matched or ()) & {"cold", "half_g", "thin", "mix"}):
        ap.error("Shell controls require --kinds he")
    groups = dict.fromkeys(args.groups or ["controls"])
    if "controls" in groups:
        groups.pop("live", None)
    anchors = profile(args.profile) if args.profile else None
    args.output.mkdir(parents=True)
    digest = hashlib.sha256()
    with args.binary.open("rb") as binary:
        for block in iter(lambda: binary.read(65536), b""):
            digest.update(block)
    manifest = {"executable_sha256": digest.hexdigest(), "anchors": anchors}
    if anchors:
        manifest["profile_sha256"] = hashlib.sha256(args.profile.read_bytes()).hexdigest()
    (args.output / "inputs.json").write_text(json.dumps(manifest, indent=2) + "\n")
    with (args.output / "results.csv").open("x") as out:
        if args.matched:
            return study(args, anchors, out)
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
