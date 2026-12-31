"""Reduce a finished, independently supervised DWD restart and its owner log."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import struct

from history import spread

PHASES = ("advance_s", "adapt_s", "orbit_s", "history_s", "checkpoint_s")
APEX = "octoII.actions.dwd_reactive_interval.us"
FILES = ("binary.csv", "restart.h5", "tracers.bin", "primary.data", "secondary.data")


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def digest(path, limit=None):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        while limit is None or limit:
            block = stream.read(262144 if limit is None else min(limit, 262144))
            if not block:
                require(limit is None, "Truncated prefix")
                break
            h.update(block)
            if limit is not None:
                limit -= len(block)
    return h.hexdigest()


def history(seed, run):
    hashes = {name: digest(seed / name) for name in FILES}
    for name in ("primary.data", "secondary.data"):
        require(digest(run / name) == hashes[name], "Stellar profile changed")
    for name in ("binary.csv", "tracers.bin"):
        require(digest(run / name, (seed / name).stat().st_size) == hashes[name],
                f"Restart changed {name} prefix")
    with (seed / "binary.csv").open() as src:
        for last in csv.DictReader(src):
            pass
    start = int(last["cycle"])
    with (run / "binary.csv").open() as src:
        reader = csv.DictReader(src)
        rows = [row for i, row in enumerate(reader) if i >= start]
    require(len(rows) > 1 and rows[0] == last, "Invalid restart boundary")
    with (run / "tracers.bin").open("rb") as f:
        magic, n, species = struct.unpack("<8sQQ", f.read(24))
        require(magic == b"O2TRAC01" and species == 13 and n > 0, "Invalid tracer format")
        frame = 8 + 80*n
        f.seek(8*(19 + 14*n) + start*frame)
        for i, row in enumerate(rows):
            require(int(row["cycle"]) == start+i and all(math.isfinite(float(x)) for x in row.values()),
                    "Invalid binary history")
            t, = struct.unpack("<d", f.read(8))
            require(t == float(row["time_s"]) and (not i or t > float(rows[i-1]["time_s"])),
                    "Tracer or hydro time mismatch")
            f.seek(frame-8, 1)
            if not i:
                require(f.tell() == (seed / "tracers.bin").stat().st_size, "Wrong seed length")
        require(f.tell() == (run / "tracers.bin").stat().st_size, "Partial or extra frame")
    return hashes, rows, frame


def profile(path, sites):
    steps = []
    owners = {name: [[] for _ in range(sites)] for name in ("dwd_owner", "merger_owner")}
    apex = False
    with path.open() as stream:
        for line in stream:
            apex |= APEX in line
            kind, _, rest = line.strip().partition(" ")
            if kind not in owners and kind != "merger_step":
                continue
            row = {}
            for pair in rest.split():
                key, value = pair.split("=")
                require(key not in row, "Duplicate metric")
                if key == "levels":
                    counts = list(map(int, value.split(",")))
                    require(counts and min(counts) >= 0, "Invalid layout")
                    row[key] = counts
                else:
                    x = float(value) if key.endswith("_s") or key == "heat" else int(value)
                    require(math.isfinite(x) and (x >= 0 or key == "heat"), f"Invalid {key}")
                    row[key] = x
            if kind == "merger_step":
                steps.append(row)
            else:
                require(row["site"] < sites, "Unknown locality")
                owners[kind][row["site"]].append(row)
    require(steps and all(len(values) == len(steps) for group in owners.values() for values in group),
            "Incomplete owner or interval telemetry")
    for i, row in enumerate(steps):
        row["owners"] = [owners["dwd_owner"][s][i] | owners["merger_owner"][s][i]
                         for s in range(sites)]
    return steps, apex


def check_step(row, previous, current, cuda, compact, screen):
    owners = row["owners"]
    pair = len(owners) == 2
    require(row["cycle"] == int(current["cycle"]) and sum(row["levels"]) == int(current["cells"])
            and max(i for i, n in enumerate(row["levels"]) if n) == int(current["level"])
            and sum(x["cells"] for x in owners) == int(previous["cells"]), "Mesh disagreement")
    require(row["screen"] == screen and row["compact_build"] == compact, "Wrong build variant")
    require(row["regrid"] in (0, 1) and bool(row["regrid_hwm"]) == bool(row["regrid"])
            and row["rss"] >= row["regrid_hwm"] and row["rss"] > 0, "Invalid memory telemetry")
    require(row["advance_s"] > 0 and row["updates"] >= int(previous["cells"])
            and row["fine_steps"] >= 1 and int(current["poisson_width"]) > 0, "No work")
    require(all(bool(row[k]) == pair for k in ("transfer_bytes", "transfer_packets", "gravity_packets")),
            "Missing or unexpected partition traffic")
    for x in owners:
        require(x["cells"] and x["owner_s"] and x["rss"] and not x["fallbacks"], "Fallback or idle owner")
        require(all(bool(x[k]) == pair for k in ("halo_packets", "halo_bytes", "gravity_bytes")),
                "Owner did not exchange the expected fields")
        require(bool(x["compact_patches"]) == compact, "Storage plan inactive or unexpected")
        require(bool(x["gpu_poisson_cells"]) == (cuda and x["site"] == 0)
                and bool(x["gpu_hydro_nodes"]) == cuda and bool(x["gpu_source_nodes"]) == cuda
                and bool(x["device_points"]) == cuda and bool(x["cpu_points"]) != cuda,
                "Device work or source path mismatch")
        if cuda and not x["retries"]:
            require(x["device_points"] == x["gpu_source_nodes"], "Incomplete CUDA source work")
    require(len({x["retries"] for x in owners}) == 1, "Owners disagree on rollbacks")
    row.update(dt_s=float(current["time_s"])-float(previous["time_s"]),
               poisson_width=int(current["poisson_width"]), dx_min_cm=float(current["dx_min_cm"]),
               wall_s=sum(row[k] for k in PHASES), retries=owners[0]["retries"])
    for key in ("cells", "owner_s"):
        values = [x[key] for x in owners]
        row[key + "_max_over_mean"] = max(values)*len(values)/sum(values)
    for unit in ("bytes", "packets"):
        row["logical_" + unit] = (row["transfer_" + unit] + sum(x["halo_" + unit] for x in owners)
                                  + (row["gravity_packets"] if unit == "packets" else
                                     sum(x["gravity_bytes"] for x in owners)))


def summarize(steps, frame, csv_growth):
    def total(k):
        return sum(x[k] for x in steps)

    wall, dt = total("wall_s"), total("dt_s")
    rss = [max(x["owners"][i]["rss"] for x in steps) for i in range(len(steps[0]["owners"]))]
    rss[0] = max(rss[0], max(x["rss"] for x in steps))
    return dict(accepted=len(steps), physical_s=dt, wall_s=wall, wall_per_physical=wall/dt,
                interval_rates=spread([x["wall_s"]/x["dt_s"] for x in steps]),
                updates_per_wall_s=total("updates")/wall, updates_per_physical_s=total("updates")/dt,
                phase_wall_s={k: total(k) for k in PHASES}, retries=total("retries"),
                regrids=total("regrid"), rss_bytes=rss,
                regrid_hwm_bytes=max(x["regrid_hwm"] for x in steps) or None,
                logical_bytes=total("logical_bytes"), logical_packets=total("logical_packets"),
                history_bytes=frame*len(steps)+csv_growth, checkpoint_bytes=total("checkpoint_bytes"),
                burn_points=sum(o["cpu_points"]+o["device_points"] for x in steps for o in x["owners"]),
                peak_cells=max(sum(x["levels"]) for x in steps),
                max_imbalance=max(x["owner_s_max_over_mean"] for x in steps))


def collect(meta, config, seed, run, log):
    sites, backend = meta["localities"], meta["backend"]
    require(meta["version"] == 1 and sites in (1, 2) and backend in ("cpu", "cuda")
            and meta["fixture_id"] in ("detached", "mixed_stream", "hot_front")
            and meta["origin"] in ("synthetic", "unseeded", "seeded")
            and meta["screen"] in ("off", "on") and meta["storage"] in ("full", "compact")
            and meta["machine"] and meta["allocation"] and meta["controls"], "Invalid run manifest")
    for key, length in (("source_revision", 40), ("executable_sha256", 64), ("config_sha256", 64)):
        require(len(meta[key]) == length and all(c in "0123456789abcdef" for c in meta[key]),
                f"Invalid {key}")
    compact = meta["storage"] == "compact"
    require(not compact or (backend == "cpu" and sites == 1), "Compact unavailable on this path")
    require(meta["config_sha256"] == digest(config), "Configuration changed")
    hashes, rows, frame = history(seed, run)
    require(meta["input_sha256"] == hashes, "Restart input changed")
    steps, apex = profile(log, sites)
    require(len(steps) == len(rows)-1, "Missing accepted interval")
    for step, a, b in zip(steps, rows[:-1], rows[1:], strict=True):
        check_step(step, a, b, backend == "cuda", compact, meta["screen"] == "on")
    require(steps[-1]["checkpoint_bytes"] == (run / "restart.h5").stat().st_size > 0,
            "Missing final checkpoint")
    require(steps[-1]["cycle"] == meta["controls"]["steps"], "Truncated run")
    audit = meta["audit"]
    require(type(audit) is bool and all((run/f"audit_{x['cycle']}.bin").exists() == audit
                                       for x in steps), "Wrong audit mode or missing cell samples")
    require(apex == (audit and sites == 2), "Unexpected or missing remote APEX label")
    warm = meta["warmup"]
    require(type(warm) is int and warm >= 1 and len(steps)-warm >= 3, "Need warmup plus three intervals")
    with (run / "binary.csv").open("rb") as f:
        f.seek((seed / "binary.csv").stat().st_size)
        for _ in range(warm):
            f.readline()
        growth = (run / "binary.csv").stat().st_size - f.tell()
    summary = summarize(steps[warm:], frame, growth)
    summary["peak_cells"] = max(summary["peak_cells"], int(rows[warm]["cells"]))
    return dict(manifest=meta, config_sha256=digest(config), input_sha256=hashes,
                checkpoint_sha256=hashes["restart.h5"], tracer_prefix_sha256=hashes["tracers.bin"],
                log_sha256=digest(log), remote_apex_label=apex,
                audit=audit, summary=summary, intervals=steps)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("manifest", "config", "seed", "run", "log"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    print(json.dumps(collect(json.loads(args.manifest.read_text()), args.config, args.seed,
                             args.run, args.log), indent=2, allow_nan=False))
