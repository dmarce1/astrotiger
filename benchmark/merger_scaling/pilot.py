"""Reduce matched DWD pilot rounds after independent timing and audit runs."""
import argparse
import json
from pathlib import Path

from capacity import configuration, identity
from history import spread
from measure import PHASES, require
from parity import compare, matched_inputs


def check_replay(audit, timing):
    require(audit["audit"] and configuration(audit["manifest"]) == identity(timing),
            "Timing arm differs from audit")
    for key in ("input_sha256", "config_sha256", "appended_sha256"):
        require(timing[key] == audit[key], f"Replay mismatch in {key}")
    for key in ("controls", "warmup"):
        require(timing["manifest"][key] == audit["manifest"][key], f"Changed {key}")
    for a, t in zip(audit["intervals"], timing["intervals"], strict=True):
        for key in ("cycle", "levels", "updates", "fine_steps", "retries", "regrid", "dt_s"):
            require(a[key] == t[key], f"Replay mismatch in {key}")


def arm(runs):
    summaries = [r["summary"] for r in runs]
    times = {k: spread([s["phase_wall_s"][k]/s["physical_s"] for s in summaries]) for k in PHASES}
    peaks = {}
    for key in ("rss_bytes", "device_bytes"):
        values = [r.get("observer", {}).get(key) for r in runs]
        if all(values):
            peaks[key] = [max(site) for site in zip(*values, strict=True)]
    for key in ("gravity_rss_bytes", "regrid_rss_bytes"):
        values = [r.get("observer", {}).get(key) for r in runs]
        if all(values):
            peaks[key] = max(values)
    sent = [r.get("observer", {}).get("hpx_sent") for r in runs]
    if all(sent):
        require(len({r["observer"]["parcelport"] for r in runs}) == 1, "Mixed HPX parcelports")
        transport = dict(parcelport=runs[0]["observer"]["parcelport"],
                         sent={k: spread([v[k] for v in sent]) for k in sent[0]})
    else:
        transport = None
    metrics = {k: spread([s[k] for s in summaries]) for k in (
        "wall_per_physical", "updates_per_wall_s", "logical_bytes", "logical_packets",
        "max_imbalance", "tracer_bytes", "csv_bytes", "checkpoint_bytes")}
    return dict(identity=identity(runs[0]), metrics=metrics, phase_wall_per_physical=times,
                largest_median_phase=max(times, key=lambda k: times[k]["median"]),
                observer_peaks=peaks, hpx=transport, logs=[r["log_sha256"] for r in runs])


def paired(reference, candidate, timings):
    require(len(timings) >= 4 and len(timings) % 2 == 0, "Need at least two complete pairs")
    matched_inputs(reference, candidate)
    left, right = (configuration(r["manifest"]) for r in (reference, candidate))
    require(left != right, "Identical arms")
    if left["localities"] != right["localities"] and all(
            left[k] == right[k] for k in ("backend", "storage", "screen")):
        require(left["executable_sha256"] == right["executable_sha256"], "Different scaling binaries")
    logs = [r["log_sha256"] for r in [reference, candidate, *timings]]
    require(len(set(logs)) == len(logs), "Reused pilot log")
    for audit, runs in ((reference, timings[::2]), (candidate, timings[1::2])):
        for r in runs:
            check_replay(audit, r)
    rates = [r["summary"]["wall_per_physical"] for r in timings]
    ratios = [a/b for a, b in zip(rates[::2], rates[1::2])]
    return dict(rounds=len(ratios), paired_speedup=spread(ratios), by_round=ratios,
                workers=[arm_spec["localities"]*arm_spec["threads_per_site"] for arm_spec in (left, right)],
                reference=arm(timings[::2]), candidate=arm(timings[1::2]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("reference", "candidate", "reference_dir", "candidate_dir"):
        parser.add_argument(key, type=Path)
    parser.add_argument("timings", type=Path, nargs="+", help="baseline and candidate in round order")
    parser.add_argument("--baseline", nargs=2, type=Path, metavar=("AUDIT", "DIRECTORY"),
                        help="alternate timing baseline, also checked against CPU1")
    args = parser.parse_args()
    left, right = (json.loads(p.read_text()) for p in (args.reference, args.candidate))
    verdict = dict(candidate=compare(left, right, args.reference_dir, args.candidate_dir))
    if args.baseline:
        baseline = json.loads(args.baseline[0].read_text())
        verdict["baseline"] = compare(left, baseline, args.reference_dir, args.baseline[1])
        left = baseline
    result = paired(left, right, [json.loads(p.read_text()) for p in args.timings])
    result["parity"] = verdict
    print(json.dumps(result, indent=2, allow_nan=False))
