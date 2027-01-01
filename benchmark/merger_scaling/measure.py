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


def digest(path, limit=None, *, start=0):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        stream.seek(start)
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


MARKERS = {"merger_gravity": "gravity", "merger_regrid": "regrid"}


def profile(path, sites):
    steps, windows = [], []
    owners = {name: [[] for _ in range(sites)] for name in ("dwd_owner", "merger_owner")}
    apex = False
    with path.open() as stream:
        for line in stream:
            apex |= APEX in line
            kind, _, rest = line.strip().partition(" ")
            if kind not in owners and kind not in MARKERS and kind != "merger_step":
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
            if kind in MARKERS:
                require(row["pid"] > 0 and 0 < row["begin_ns"] < row["end_ns"], "Invalid marker")
                windows.append(dict(phase=MARKERS[kind], **row))
            elif kind == "merger_step":
                if windows or "windows" in row:
                    require(windows and len(windows) == row["windows"] and
                            all(w["cycle"] == row["cycle"] for w in windows) and
                            any(w["phase"] == "gravity" for w in windows) and
                            sum(w["phase"] == "regrid" for w in windows) == row["regrid"],
                            "Incomplete gravity or regrid markers")
                    row["windows"], windows = windows, []
                steps.append(row)
            else:
                require(row["site"] < sites, "Unknown locality")
                owners[kind][row["site"]].append(row)
    require(not windows and steps and all(len(values) == len(steps) for group in owners.values() for values in group),
            "Incomplete owner or interval telemetry")
    for i, row in enumerate(steps):
        row["owners"] = [owners["dwd_owner"][s][i] | owners["merger_owner"][s][i]
                         for s in range(sites)]
    return steps, apex


def base_width(levels):
    """Collapse complete octets back to a power-of-two base cube."""
    require(1 <= len(levels) <= 15 and all(type(n) is int and n >= 0 for n in levels),
            "Invalid leaf histogram")
    cells = 0
    for n in reversed(levels):
        require(cells % 8 == 0, "Incomplete sibling groups")
        cells = n + cells//8
    width = 1 << ((cells.bit_length()-1)//3) if cells else 0
    require(width >= 2 and width**3 == cells, "Leaves do not cover a base cube")
    return width


def james_width(cells):
    """Smallest power-of-two field width covering all active cells."""
    return 1 << (((cells-1).bit_length()+2)//3)


def subcycle_work(levels):
    """Each occupied level advances twice as often as its parent."""
    first = next(i for i, n in enumerate(levels) if n)
    last = max(i for i, n in enumerate(levels) if n)
    return sum(n << i for i, n in enumerate(levels[first:])), 1 << (last-first)


def check_step(row, previous, current, cuda, compact, screen):
    owners = row["owners"]
    pair = len(owners) == 2
    row["base_width"] = base_width(row["levels"])
    width = int(current["poisson_width"])
    require(width == james_width(int(current["cells"])) and
            int(previous["poisson_width"]) == james_width(int(previous["cells"])), "Inconsistent James grid")
    require(row["cycle"] == int(current["cycle"]) and sum(row["levels"]) == int(current["cells"])
            and max(i for i, n in enumerate(row["levels"]) if n) == int(current["level"])
            and sum(x["cells"] for x in owners) == int(previous["cells"]), "Mesh disagreement")
    require(row["screen"] == screen and row["compact_build"] == compact, "Wrong build variant")
    require(row["regrid"] in (0, 1) and bool(row["regrid_hwm"]) == bool(row["regrid"])
            and row["rss"] >= row["regrid_hwm"] and row["rss"] > 0, "Invalid memory telemetry")
    require(row["advance_s"] > 0 and row["updates"] >= int(previous["cells"])
            and row["fine_steps"] >= 1, "No work")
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
    row.update(input_cells=int(previous["cells"]), input_poisson_width=int(previous["poisson_width"]),
               dt_s=float(current["time_s"])-float(previous["time_s"]),
               poisson_width=width, dx_min_cm=float(current["dx_min_cm"]),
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
    traffic = {}
    for unit in ("bytes", "packets"):
        logical = total("logical_" + unit)
        dispatch = total("transfer_" + unit)
        halo = sum(o["halo_" + unit] for x in steps for o in x["owners"])
        traffic[unit] = dict(dispatch=dispatch, halo=halo, gravity=logical-dispatch-halo)
    return dict(accepted=len(steps), physical_s=dt, wall_s=wall, wall_per_physical=wall/dt,
                interval_rates=spread([x["wall_s"]/x["dt_s"] for x in steps]),
                updates_per_wall_s=total("updates")/wall, updates_per_physical_s=total("updates")/dt,
                phase_wall_s={k: total(k) for k in PHASES}, retries=total("retries"),
                regrids=total("regrid"), rss_bytes=rss,
                regrid_hwm_bytes=max(x["regrid_hwm"] for x in steps) or None,
                base_width=steps[0]["base_width"], logical_by_source=traffic,
                peak_poisson_width=max(steps[0]["input_poisson_width"], max(x["poisson_width"] for x in steps)),
                tracer_bytes=frame*len(steps), csv_bytes=csv_growth,
                logical_bytes=total("logical_bytes"), logical_packets=total("logical_packets"),
                history_bytes=frame*len(steps)+csv_growth, checkpoint_bytes=total("checkpoint_bytes"),
                burn_points=sum(o["cpu_points"]+o["device_points"] for x in steps for o in x["owners"]),
                peak_cells=max(steps[0]["input_cells"], max(sum(x["levels"]) for x in steps)),
                max_imbalance=max(x["owner_s_max_over_mean"] for x in steps))


def collect(meta, config, seed, run, log):
    sites, backend = meta["localities"], meta["backend"]
    require(meta["version"] == 1 and type(sites) is int and sites in (1, 2) and backend in ("cpu", "cuda")
            and meta["fixture_id"] in ("detached", "mixed_stream", "hot_front")
            and meta["origin"] in ("synthetic", "unseeded", "seeded")
            and meta["screen"] in ("off", "on") and meta["storage"] in ("full", "compact")
            and meta["machine"] and meta["allocation"] and meta["controls"], "Invalid run manifest")
    threads = meta["controls"]["threads_per_site"]
    require(type(threads) is int and threads > 0, "Invalid threads per site")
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
    require(all((s["base_width"], len(s["levels"])) ==
                (steps[0]["base_width"], len(steps[0]["levels"])) for s in steps),
            "Base mesh or refinement cap changed")
    require(steps[0]["base_width"] >= 64 or meta["origin"] == "synthetic",
            "Restricted regression must be synthetic")
    # Step i reports its output layout. Step i+1 subcycles on that input.
    for before, after in zip(steps, steps[1:]):
        require(subcycle_work(before["levels"]) == (after["updates"], after["fine_steps"]),
                "Subcycle work does not match input layout")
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
    # A replay must reproduce the accepted trajectory, even when the wall clock differs.
    # Hash only the new data. The prefix was matched to the seed above.
    appended = {k: digest(run/k, start=(seed/k).stat().st_size) for k in ("binary.csv", "tracers.bin")}
    summary["seed_checkpoint_bytes"] = (seed/"restart.h5").stat().st_size
    summary["run_history_bytes"] = sum((run/k).stat().st_size-(seed/k).stat().st_size for k in appended)
    return dict(manifest=meta, config_sha256=digest(config), input_sha256=hashes,
                checkpoint_sha256=hashes["restart.h5"], tracer_prefix_sha256=hashes["tracers.bin"],
                log_sha256=digest(log), remote_apex_label=apex,
                audit=audit, appended_sha256=appended, summary=summary, intervals=steps)


def sampled_peaks(report, path, console):
    """Stream console reads. Only count reads fully inside a field solve or regrid."""
    steps = report["intervals"][report["manifest"]["warmup"]:]
    require(all(x.get("windows") for x in steps), "Missing console phase windows")
    events = {k: [] for k in MARKERS.values()}
    for step in steps:
        for w in step["windows"]:
            group = events[w["phase"]]
            require(w["pid"] == console["pid"] and (not group or group[-1]["end_ns"] <= w["begin_ns"]),
                    "Wrong console or overlapping phase markers")
            group.append(dict(w, samples=0, peak_bytes=0))
    remaining = {k: iter(group) for k, group in events.items()}
    now = {k: next(it, None) for k, it in remaining.items()}
    previous = 0
    with path.open() as f:
        rows = csv.reader(f)
        require(next(rows, None) == ["pid", "begin_ns", "end_ns", "rss_bytes"], "Invalid RSS header")
        for row in rows:
            pid, start, end, rss = map(int, row)
            require(pid == console["pid"] and previous <= start < end and 0 < rss <= console["rss_bytes"],
                    "Invalid console RSS sample")
            previous = end
            for key, it in remaining.items():
                while now[key] and now[key]["end_ns"] <= start:
                    now[key] = next(it, None)
                w = now[key]
                if w and w["begin_ns"] <= start and end <= w["end_ns"]:
                    w["samples"] += 1
                    w["peak_bytes"] = max(w["peak_bytes"], rss)
    require(previous, "Empty RSS sample file")
    return events


def observer(report, path, samples=None):
    """Bind independently supervised process peaks and HPX counters to this run."""
    data = path.read_bytes()
    record = json.loads(data)
    meta, summary = report["manifest"], report["summary"]
    sites = meta["localities"]
    rows = record["processes"]
    period = record["period_ms"]
    require(record["log_sha256"] == report["log_sha256"] and
            type(period) in (int, float) and math.isfinite(period) and period > 0,
            "Wrong observer log or cadence")
    require(len(rows) == sites and [p["site"] for p in rows] == list(range(sites)) and
            len({(p["host"], p["pid"]) for p in rows}) == sites, "Missing or duplicate locality")
    for p, high in zip(rows, summary["rss_bytes"]):
        require(p["host"] and type(p["pid"]) is int and p["pid"] > 0 and
                type(p["exit"]) is int and p["exit"] == 0 and p["through_exit"] is True and
                type(p["rss_bytes"]) is int and p["rss_bytes"] >= high,
                "Incomplete process coverage")
    result = dict(sha256=hashlib.sha256(data).hexdigest(), period_ms=period, log_sha256=record["log_sha256"],
                  host_by_site=[p["host"] for p in rows], rss_bytes=[p["rss_bytes"] for p in rows])
    # Only the console owns the James solve and the synchronized regrid.
    if samples:
        require(record["samples_sha256"] == digest(samples), "Wrong RSS sample file")
        result["samples_sha256"] = record["samples_sha256"]
        result["events"] = sampled_peaks(report, samples, rows[0])
    for phase in MARKERS.values():
        key = phase + "_rss_bytes"
        peak = rows[0].get(key)
        if samples:
            require(peak is None, "Do not mix summary and raw RSS inputs")
            group = result["events"][phase]
            if group and all(w["samples"] for w in group):
                peak = max(w["peak_bytes"] for w in group)
        elif report["intervals"][0].get("windows"):
            require(peak is None, "Need raw RSS for instrumented phases")
        if peak is not None:
            require(type(peak) is int and 0 < peak <= rows[0]["rss_bytes"] and
                    (key != "regrid_rss_bytes" or summary["regrids"]), "Invalid phase peak")
        result[key] = peak
    if meta["backend"] == "cuda":
        require(all(p["device"] and type(p["device_bytes"]) is int and p["device_bytes"] > 0
                    for p in rows), "Missing device evidence")
        result.update(device_by_site=[p["device"] for p in rows],
                      device_bytes=[p["device_bytes"] for p in rows])
    # Use sent deltas only, never add the corresponding receive counts.
    if "hpx" in record:
        hpx = record["hpx"]
        steps = report["intervals"][meta["warmup"]:]
        require([steps[0]["cycle"]-1, steps[-1]["cycle"]] == hpx["cycles"] and
                hpx["parcelport"] and len(hpx["sent"]) == sites, "Wrong HPX sample window")
        sent = {}
        for kind in ("bytes", "messages", "parcels"):
            total = 0
            for site in hpx["sent"]:
                start, end = site[kind]
                require(type(start) is int and type(end) is int and 0 <= start <= end,
                        "Invalid HPX counter delta")
                total += end-start
            require(total or sites == 1, "Missing HPX traffic")
            sent[kind] = total
        result.update(hpx_sent=sent, parcelport=hpx["parcelport"])
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("manifest", "config", "seed", "run", "log"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--observer", type=Path)
    parser.add_argument("--rss-samples", type=Path)
    args = parser.parse_args()
    if args.rss_samples and not args.observer:
        parser.error("--rss-samples requires --observer")
    report = collect(json.loads(args.manifest.read_text()), args.config, args.seed, args.run, args.log)
    if args.observer:
        report["observer"] = observer(report, args.observer, args.rss_samples)
    print(json.dumps(report, indent=2, allow_nan=False))
