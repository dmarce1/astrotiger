"""Cost one measured layout and test a frozen forecast on a larger run."""
import argparse
import hashlib
import json
import math
from pathlib import Path

from history import spread
from measure import base_width, james_width, require


def positive(x):
    return type(x) in (int, float) and math.isfinite(x) and x > 0


def reserve(n):
    return (5*n+3)//4


def hierarchy(name, levels):
    # Require disjoint leaf counts from actual tagging. No extrapolated uniform cube.
    length, depth = {"mehta_like": (55000, 5), "octoII": (80000, 6)}[name]
    require(len(levels) == depth+1 and base_width(levels) == 128, "Tagged leaves do not cover the box")
    dx = length/(128*2**depth)
    size = 1440*sum(levels)
    width = james_width(sum(levels))
    # Interior RHS and potential only, omitting ghosts and coarser levels.
    field = 16*width**3
    return dict(box_km=length, dense_km=2*dx, convergence_km=dx,
                finest_occupied_km=length/(128*2**max(i for i, n in enumerate(levels) if n)),
                levels=levels, leaves=sum(levels), state_only_bytes=size, state_with_margin_bytes=reserve(size),
                poisson_width=width, fine_field_interior_bytes=field,
                single_console_floor_with_margin_bytes=reserve(size+field),
                distributed_console_floor_with_margin_bytes=reserve(2*size+field))


def resources(report, allocation):
    """Sum high waters mapped to the same resource, including shared-device runs."""
    m, s = report["manifest"], report["summary"]
    n = m["localities"]
    require(all(allocation[k] == m[k] for k in ("machine", "allocation")), "Wrong machine or job")
    requirements = {}
    missing = []
    # The last remote owner sample precedes packaging and HPX shutdown.
    observed = report.get("observer", {})
    if observed:
        require(observed["log_sha256"] == report["log_sha256"], "Observer from a different run")
    host = observed.get("rss_bytes")
    if host is None:
        host = s["rss_bytes"]
        missing.append("full-run host peaks")
    if not observed.get("gravity_rss_bytes"):
        missing.append("gravity observation")
    if s["regrids"] and not observed.get("regrid_rss_bytes"):
        missing.append("regrid observation")
    device = observed.get("device_bytes", m.get("device_peak_bytes"))
    for kind, peaks in (("host", host), ("device", device)):
        if kind == "device" and m["backend"] == "cpu":
            continue
        if peaks is None:
            missing.append("per-locality device peak")
            continue
        mapping = allocation[kind + "_by_site"]
        if observed:
            require(mapping == observed[kind + "_by_site"], "Observer placement mismatch")
        require(len(mapping) == len(peaks) == n and all(type(v) is int and v > 0 for v in peaks),
                f"Missing {kind} high water")
        for key, size in zip(mapping, peaks):
            name = kind + "/" + key
            requirements[name] = requirements.get(name, 0)+size
    # Existing files, retained outputs and staging space are concurrent. Cumulative
    # writes to the rotating restart aren't cumulative disk occupancy.
    retained = allocation["retained_bytes"]
    require(type(retained) is int and retained >= 0, "Invalid pre-existing disk use")
    history = allocation["planned_history_bytes"]
    require(type(history) is int and history >= s["run_history_bytes"], "Missing history budget")
    checkpoint = max(x["checkpoint_bytes"] for x in report["intervals"])
    live = max(s["seed_checkpoint_bytes"], checkpoint)
    requirements["disk"] = retained + history + live + checkpoint
    if not s["regrids"]:
        missing.append("measured regrid")
    if not s["retries"]:
        missing.append("rejected step")
    if not s["checkpoint_bytes"]:
        missing.append("checkpoint")
    evidence = observed.get("sha256", m.get("device_peak_evidence_sha256", ""))
    if m["backend"] == "cuda" and (not observed.get("device_bytes") or len(evidence) != 64 or
                                   any(c not in "0123456789abcdef" for c in evidence)):
        missing.append("device peak attribution")
    limits = allocation["limits_bytes"]
    need = {k: reserve(v) for k, v in requirements.items()}
    require(all(type(limits[k]) is int and limits[k] > 0 for k in need), "Invalid allocation")
    over = [k for k in need if need[k] > limits[k]]
    return dict(allocation=m["allocation"], measured_plus_margin_bytes=need,
                insufficient=over, missing=missing,
                pilot_fit=False if over else None if missing else True)


KEYS = ("source_revision", "fixture_id", "origin", "machine", "allocation", "backend",
        "localities", "screen", "storage", "executable_sha256")


def identity(report):
    require(not report["audit"] and not report["remote_apex_label"], "Diagnostic run is not timing data")
    return configuration(report["manifest"])


def configuration(manifest):
    return dict(threads_per_site=manifest["controls"]["threads_per_site"],
                **{k: manifest[k] for k in KEYS})


def forecast(reports, target):
    """Target work and imbalance are supplied before inspecting the holdout."""
    require(len(reports) >= 2, "Require independent repetitions")
    key = identity(reports[0])
    require(all(identity(r) == key for r in reports), "Cannot transfer rates between configurations")
    for field in ("config_sha256", "input_sha256", "appended_sha256"):
        require(all(r[field] == reports[0][field] for r in reports), "Mismatched repetitions")
    require(all((r["manifest"]["controls"], r["manifest"]["warmup"]) == (reports[0]["manifest"]["controls"], reports[0]["manifest"]["warmup"]) for r in reports),
            "Changed controls")
    logs = [r["log_sha256"] for r in reports]
    require(len(set(logs)) == len(logs), "Duplicate run")
    runs = [r["summary"] for r in reports]
    largest = max(r["peak_cells"] for r in runs)
    require(type(target["peak_cells"]) is int and target["peak_cells"] > largest, "Target is not larger")
    # Freeze the intended larger input before unblinding its measurements.
    holdout = target["holdout"]
    require(configuration(holdout) == key and holdout["audit"] is False and
            holdout["input_sha256"] != reports[0]["input_sha256"], "Invalid holdout manifest")
    rates = [r["wall_per_physical"] for r in runs]
    unit_cost = [v/r["updates_per_physical_s"] for v, r in zip(rates, runs)]
    work = target["updates_per_physical_s"]
    growth = target["imbalance_factor"]
    require(len(work) == 2 and all(map(positive, work)) and work[0] <= work[1]
            and positive(growth) and growth >= 1, "Invalid workload envelope")
    return dict(identity=key, calibration_logs=logs, calibration_peak_cells=largest,
                measured_wall_per_physical=spread(rates), target=target,
                calibration_poisson_widths=sorted({s["peak_poisson_width"] for s in runs}),
                calibration_update_cost_s=spread(unit_cost),
                predicted_wall_per_physical=[min(unit_cost)*work[0], max(unit_cost)*work[1]*growth])


def verify(prediction, pilot):
    require(identity(pilot) == prediction["identity"] and pilot["log_sha256"] not in
            prediction["calibration_logs"], "Mismatched or reused holdout")
    frozen = prediction["target"]["holdout"]
    for field in ("input_sha256", "config_sha256", "controls", "warmup"):
        require(pilot["manifest"][field] == frozen[field], f"Unexpected holdout {field}")
    s = pilot["summary"]
    require(s["peak_cells"] >= prediction["target"]["peak_cells"] > prediction["calibration_peak_cells"],
            "Holdout did not reach the planned size")
    low, high = prediction["predicted_wall_per_physical"]
    rate = s["wall_per_physical"]
    a, b = prediction["target"]["updates_per_physical_s"]
    work = s["updates_per_physical_s"]
    return dict(actual_wall_per_physical=rate, in_range=low <= rate <= high,
                workload_in_range=a <= work <= b, actual_updates_per_physical_s=work,
                actual_update_cost_s=rate/work, actual_peak_poisson_width=s["peak_poisson_width"],
                new_poisson_width=s["peak_poisson_width"] not in prediction["calibration_poisson_widths"],
                predicted_wall_per_physical=[low, high], ratio_to_upper=rate/high,
                actual_peak_cells=s["peak_cells"], planned_peak_cells=prediction["target"]["peak_cells"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="action", required=True)
    for name, args in {"resources": ("report", "allocation"), "verify": ("prediction", "pilot"),
                       "forecast": ("target", "reports"), "hierarchy": ("layouts",)}.items():
        p = commands.add_parser(name)
        for arg in args:
            p.add_argument(arg, type=Path, nargs="+" if arg == "reports" else None)
    a = parser.parse_args()

    def read(path):
        return json.loads(path.read_text())

    if a.action == "resources":
        result = resources(read(a.report), read(a.allocation))
    elif a.action == "forecast":
        result = forecast([read(p) for p in a.reports], read(a.target))
    elif a.action == "verify":
        result = verify(read(a.prediction), read(a.pilot))
        result["prediction_sha256"] = hashlib.sha256(a.prediction.read_bytes()).hexdigest()
    else:
        result = {name: hierarchy(name, counts) for name, counts in read(a.layouts).items()}
    print(json.dumps(result, indent=2, allow_nan=False))
