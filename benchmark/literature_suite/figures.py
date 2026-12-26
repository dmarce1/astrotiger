"""Validate the campaign and render the 34 literature comparisons."""
from pathlib import Path
import argparse
import csv
import json
import re

import matplotlib
matplotlib.use("Agg")
import gravity
import hydro
import magnetic
import radiation
from run import cases


def verify(data, out, partial):
    results = []
    missing = set()
    for key, name, width in cases():
        case = data / name
        status = case / "result.json"
        if not status.exists() or not json.loads(status.read_text())["success"]:
            missing.add(key)
            print("No successful result yet for", name)
            continue
        meta = json.loads(status.read_text())
        log = (case / "run.log").read_text()
        m = re.search(r"problem=(\S+) final_time=(\S+) width=(\d+) order=(\d+)", log)
        if not m or m[1] != name or int(m[3]) != width or meta["problem"] != name:
            raise ValueError(f"Inconsistent run metadata for {name}")
        if meta["width"] != width or any("finalTime" in arg for arg in meta["argv"]):
            raise ValueError(f"Unexpected grid or end time override for {name}")
        profile = case / (name + ".csv")
        if not profile.is_file() and not (key[0] == "G" and (case / "gravity.npz").exists()):
            raise FileNotFoundError(profile)
        results.append([key, name, width, m[4], m[2], meta["revision"], meta["sha256"],
                        meta["job"], meta["host"], round(meta["seconds"], 3)])
    with (out / "runs.csv").open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["case", "problem", "width", "order", "end_time", "solver", "exe_sha256",
                         "slurm_job", "host", "wall_seconds"])
        writer.writerows(results)
    if missing and not partial:
        raise ValueError(f"Incomplete results for {sorted(missing)}")
    return missing


def render(data, out, partial=False):
    out.mkdir(parents=True, exist_ok=True)
    missing = verify(data, out, partial)
    for key, module in zip("HGB", (hydro, gravity, magnetic)):
        if not any(k.startswith(key) for k in missing):
            print("Rendering", key, flush=True)
            module.plot(data, out)
    for i, draw in enumerate((radiation.sphere, radiation.slab, radiation.beams,
                              radiation.shadows, radiation.line, radiation.pulse,
                              radiation.tube, radiation.wave, radiation.shell), 1):
        key = f"R{i:02d}"
        if key not in missing:
            print("Rendering", key, flush=True)
            draw(data, out)
    if not partial:
        for key in {key for key, _, _ in cases()}:
            if not (out / (key + ".png")).stat().st_size:
                raise ValueError("Missing figure " + key)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("data", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--partial", action="store_true", help="Skip incomplete groups during a run")
    args = p.parse_args()
    render(args.data, args.out, args.partial)
