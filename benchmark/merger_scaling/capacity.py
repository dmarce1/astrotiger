"""Cost one measured layout and test a frozen forecast on a larger run."""
import argparse
import hashlib
import json
import math
from pathlib import Path

from history import spread
from measure import require


def positive(x):
    return type(x) in (int, float) and math.isfinite(x) and x > 0


def reserve(n):
    return (5*n+3)//4


def hierarchy(name, levels):
    # Require disjoint leaf counts from actual tagging. No extrapolated uniform cube.
    length, depth = {"mehta_like": (55000, 5), "octoII": (80000, 6)}[name]
    require(len(levels) == depth+1 and all(type(n) is int and n >= 0 for n in levels),
            "Invalid leaf histogram")
    require(sum(n*8**(depth-i) for i, n in enumerate(levels)) == 128**3*8**depth,
            "Tagged leaves do not cover the box")
    dx = length/(128*2**depth)
    size = 1440*sum(levels)
    return dict(box_km=length, dense_km=2*dx, convergence_km=dx,
                finest_occupied_km=length/(128*2**max(i for i, n in enumerate(levels) if n)),
                leaves=sum(levels), state_only_bytes=size, state_with_margin_bytes=reserve(size))


def resources(report, allocation):
    """Sum high waters mapped to the same resource, including shared-device runs."""
    m, s = report["manifest"], report["summary"]
    n = m["localities"]
    require(all(allocation[k] == m[k] for k in ("machine", "allocation")), "Wrong machine or job")
    requirements = {}
    missing = []
    for kind, peaks in (("host", s["rss_bytes"]), ("device", m.get("device_peak_bytes"))):
        if kind == "device" and m["backend"] == "cpu":
            continue
        if peaks is None:
            missing.append("per-locality device peak")
            continue
        mapping = allocation[kind + "_by_site"]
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
    require(type(history) is int and history >= s["history_bytes"], "Missing history budget")
    checkpoint = max(x["checkpoint_bytes"] for x in report["intervals"])
    requirements["disk"] = retained + history + 2*checkpoint
    if not s["regrids"]:
        missing.append("measured regrid")
    if not s["retries"]:
        missing.append("rejected step")
    if not s["checkpoint_bytes"]:
        missing.append("checkpoint")
    evidence = m.get("device_peak_evidence_sha256", "")
    if m["backend"] == "cuda" and (len(evidence) != 64 or any(c not in "0123456789abcdef" for c in evidence)):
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
    return {k: report["manifest"][k] for k in KEYS}


def forecast(reports, target):
    """Target work and imbalance are supplied before inspecting the holdout."""
    require(len(reports) >= 2, "Require independent repetitions")
    key = identity(reports[0])
    require(all(identity(r) == key for r in reports), "Cannot transfer rates between configurations")
    for field in ("config_sha256", "input_sha256"):
        require(all(r[field] == reports[0][field] for r in reports), "Mismatched repetitions")
    require(all((r["manifest"]["controls"], r["manifest"]["warmup"]) == (reports[0]["manifest"]["controls"], reports[0]["manifest"]["warmup"]) for r in reports),
            "Changed controls")
    logs = [r["log_sha256"] for r in reports]
    require(len(set(logs)) == len(logs), "Duplicate run")
    runs = [r["summary"] for r in reports]
    largest = max(r["peak_cells"] for r in runs)
    require(type(target["peak_cells"]) is int and target["peak_cells"] > largest, "Target is not larger")
    rates = [r["wall_per_physical"] for r in runs]
    unit_cost = [v/r["updates_per_physical_s"] for v, r in zip(rates, runs)]
    work = target["updates_per_physical_s"]
    growth = target["imbalance_factor"]
    require(len(work) == 2 and all(map(positive, work)) and work[0] <= work[1]
            and positive(growth) and growth >= 1, "Invalid workload envelope")
    return dict(identity=key, calibration_logs=logs, calibration_peak_cells=largest,
                measured_wall_per_physical=spread(rates), target=target,
                predicted_wall_per_physical=[min(unit_cost)*work[0], max(unit_cost)*work[1]*growth])


def verify(prediction, pilot):
    require(identity(pilot) == prediction["identity"] and pilot["log_sha256"] not in
            prediction["calibration_logs"], "Mismatched or reused holdout")
    s = pilot["summary"]
    require(s["peak_cells"] >= prediction["target"]["peak_cells"] > prediction["calibration_peak_cells"],
            "Holdout did not reach the planned size")
    low, high = prediction["predicted_wall_per_physical"]
    rate = s["wall_per_physical"]
    return dict(actual_wall_per_physical=rate, in_range=low <= rate <= high,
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
