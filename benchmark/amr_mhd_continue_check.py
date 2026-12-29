#!/usr/bin/env python3
"""Verify a paired W8 CT continuation and reconcile stage work with solver totals."""

import argparse
from collections import Counter
import math
from pathlib import Path

from amr_mhd_stage_check import Row, check_probe, fields, read, require, verify


def prefix(control, continuation):
    # Include the two independent paths. Discard only reporting and the
    # additional owner census. Do not keep a second copy of either trace.
    def records(stream):
        for line in stream:
            if line.startswith("Replay step=176 "):
                return
            if line.startswith(("Replay ", "RK ", "Probe ", "Cold ", "Projection ", "Recovered ")):
                yield line

    result, _ = read(control)
    require(int(result["CHECKPOINT "]["steps"]) == 176, "missing step-176 control")
    with control.open() as old, continuation.open() as new:
        candidate = records(new)
        for expected in records(old):
            require(next(candidate, None) == expected, "different step-176 history")
        require(next(candidate, None) is None, "extra step-176 records")
    print("Exact interval and stage history through step 176")


def exhaustion(control, extended):
    """Require identical pre-proposal numerics and owner costs at the new veto."""
    def records(stream):
        active = True
        step = -1
        for line in stream:
            if line.startswith("Replay "):
                step = int(fields(line)["step"])
                if step > 183:
                    break
                active = True
            if not active:
                continue
            if step == 183 and line.startswith("Cold "):
                # The old ratio32 sentinel is diagnosed separately.
                yield line.partition(" ratio32=")[0]
            elif step == 183 and line.startswith("Projection block=8 "):
                yield line
                active = False
            elif line.startswith(("Replay ", "RK ", "Probe ", "Cold ", "Projection ",
                                  "Recovered ", "Share ", "Work ")):
                yield line

    result, _ = read(control)
    require("failure" in result and int(result["ACCEPTED "]["steps"]) == 183,
            "expected rejection at step 184")
    with control.open() as original, extended.open() as replay:
        candidate = records(replay)
        for expected in records(original):
            require(next(candidate, None) == expected, "changed pre-projection history")
        require(next(candidate, None) is None, "extra pre-projection records")
    print("Exact serial and distributed history through the failed calls at step 184")


def integers(line):
    data = {k: int(v) for k, v in fields(line).items() if k != "stage"}
    require(all(x >= 0 for x in data.values()), "negative owner cost")
    return data


def check_work(line, row, remote, first):
    x = integers(line)
    require(fields(line)["stage"] == row.event and x["complete"] == 1,
            "missing or incomplete stage owner work")
    for k in ("cells", "faces", "mixed", "cross"):
        require(x[k] == remote[k], "owner census mismatch")
    require(x["fused"] + x["boundary"] == remote["edges"], "wrong edge count")
    require(x["buffers"] == 4 and x["edge_buffers"] == 2 and
            x["bytes"] > x["edge_bytes"] > 0 and x["plans"] == int(first),
            "incorrect batch traffic")
    return x


def reconcile(total, summary):
    for key in ("bytes", "buffers", "faces", "remote", "mixed"):
        name = {"remote": "cells", "mixed": "cross"}.get(key, key)
        require(total[name] == int(summary[key]), "traffic mismatch for " + key)


def measure(path, expected, *, extended=False, start=171):
    require(start in (171, 201, 237), "unknown paired continuation start")
    # A trial ends on V or stage 3. A call ends on stage 3 or the twelfth
    # rollback. An interval can contain multiple exhausted solver calls.
    trial, call, pending = Counter(), Counter(), Counter()
    accepted, failed, rejected = Counter(), Counter(), Counter()
    events, projections = Counter(), Counter()
    minimum, error = [math.inf] * 4, [0.] * 3
    invalid = [0, 0]
    layout = {}
    payload = {}
    peer = False
    step = -1
    row = None
    calls = halvings = 0
    last_block = 0
    with path.open() as stream:
        lines = iter(stream)
        for line in lines:
            if line.startswith("Replay "):
                label = integers(line)
                peer = label["owner"] == 1
                if peer:
                    step = label["step"]
                    require(step == start + events["3"] and not pending, "skipped peer interval")
                    calls = 0
                continue
            require(not line.startswith(("Share ", "Work ")), "unexpected owner record")
            if not peer:
                continue
            if line.startswith("Cold "):
                data = fields(line)
                values = [float(data[k]) for k in ("p", "anchor", "mean", "ratio", "ratio32")]
                require(all(map(math.isfinite, values)) and values[0] > 0 and values[2] > 0
                        and 0 < values[3] <= 1 / 64, "invalid cold-cell trigger")
                # The original log printed a sentinel for an invalid
                # intermediate. The revised probe evaluates its raw p.
                if extended and step == 183:
                    require(values[4] < .12375, "missing intermediate pressure diagnostic")
                print("First exhausted fine cell at", step + 1, data)
                last_block = 1
            if line.startswith("Projection "):
                data = fields(line)
                block = int(data["block"])
                limit = 32 if extended and step >= 183 else 8
                require(block == last_block + 1 <= limit, "projection budget exceeded")
                ratio = float(data["ratio"])
                require(math.isfinite(ratio) and data["accepted"] in ("0", "1"),
                        "invalid pressure diagnostic")
                if data["accepted"] == "1":
                    require(ratio >= .12375, "under-target projection")
                    print("First exhausted cell reached the target at block", block, ratio)
                last_block = block
            if line.startswith("Probe "):
                counts = integers(line)
                require(counts["cold"] >= counts["original"] + counts["exhausted"] and
                        counts["exhausted"] >= counts["additional"], "impossible projection count")
                projections.update(counts)
                projections["probes"] += 1
                print("Projection at", step + 1, counts)
            if not line.startswith("RK "):
                continue
            row = Row.parse(line)
            event = row.event
            events[event] += 1
            require(row.time < .1, "continued after crossing t=0.1")
            if event == "V":
                invalid = list(map(sum, zip(invalid, row.bad)))
            else:
                minimum = list(map(min, minimum, row.minima))
                error = list(map(max, error, row.errors))
            if event == "E":
                calls += 1
                require(calls <= (5 if start >= 201 else 4) and not call and not trial,
                        "unexpected solver call")
                for site in (0, 1):
                    share = next(lines, "")
                    require(share.startswith("Share "), "missing owner census")
                    data = integers(share)
                    require(data["site"] == site and min(data["cells"], data["faces"],
                            data["edges"], data["mixed"]) > 0, "idle owner")
                    require(layout.setdefault(site, data) == data, "changed owner partition")
                continue
            if event == "R":
                if row.attempt == 11:
                    pending.update(call)
                    call.clear()
                else:
                    halvings += 1
                continue
            work = next(lines, "")
            require(work.startswith("Work "), "missing owner stage")
            x = check_work(work, row, layout[1], not call)
            batch = (x["bytes"], x["edge_bytes"], x["donors"], x["fused"], x["boundary"])
            require(payload.setdefault(x["plans"], batch) == batch, "changed stage payload")
            trial.update(x)
            call.update(x)
            if event == "V":
                rejected.update(trial)
                trial.clear()
            elif event == "3":
                accepted.update(pending)
                accepted.update(call)
                failed.update(pending)
                pending.clear()
                trial.clear()
                call.clear()

    summary, history = read(path)
    negative = "failure" in summary
    label = summary["ACCEPTED " if negative else "CHECKPOINT "]
    steps = int(label["steps"])
    require(events == expected and events["R"] == events["V"] and not trial and not call,
            "incomplete paired stages")
    require(steps > 176 and int(label["sites"]) == 2 and int(label["changes"]) == 1 and
            int(label["cells"]) == sum(x["cells"] for x in layout.values()) == 2304 and
            int(label["cf"]) == 1024, "wrong checkpoint or mesh")
    time = row.time if negative else row.time + row.dt
    require(float(label["t"]) == float(f"{time:.10g}"), "incorrect final time")
    cap = 448 if start == 237 else 224 if extended and start == 171 else 320
    require(negative or time >= .1 or steps == cap, "early exit")
    require(negative == bool(pending) == ("Terminal veto " in summary), "missing terminal veto")
    if negative:
        require(row.event == "R" and row.attempt == 11, "incomplete terminal rollback")
        reconcile(pending, summary["Terminal veto "])
    reconcile(accepted, label)
    retry = summary["CT retry "]
    require(int(retry["count"]) == sum(line.startswith("Recovered ") for line in history),
            "wrong successful recovery count")
    for k in ("bytes", "buffers"):
        require(failed[k] == int(retry["veto_" + k]), "wrong exhausted call traffic")
    sheet = summary["Sheet coarse_"]
    scans = steps + 1 + int(negative)
    if start > 171:
        scans += 1 - start  # Initial profile and the loaded sheet are both audited.
    require(int(sheet["native_nodes"]) == scans * 2304 * 64 and
            int(sheet["trace_nodes"]) == scans * 1024 * 16 and
            min(float(sheet["p_native"]), float(sheet["p_trace"])) > 0, "incomplete accepted scans")

    total = accepted + pending
    require(pending <= rejected <= total, "invalid rejected trial costs")
    require(total["complete"] == sum(events[k] for k in "123V") and
            total["plans"] == events["E"] == events["3"] + events["V"] - halvings,
            "unaccounted stages or exhausted calls")
    require(payload[1][1:] == payload[0][1:] and payload[1][0] > payload[0][0],
            "face plan missing from first batch")
    print("Stage payload with and without plan", payload)
    print("Endpoint", time, "terminal veto" if negative else "checkpoint", steps)
    print("Trials", events["V"] + events["3"], "halvings", halvings)
    print("Paired events per path", dict(events))
    print("Paired minima and max errors", minimum, error)
    print("Invalid samples during vetoes", invalid)
    print("Projection totals", dict(projections))
    for name, cost in (("Through acceptance", accepted), ("Included exhausted calls", failed),
                       ("Terminal veto", pending), ("All rejected trials", rejected),
                       ("Successful trials alone", total - rejected),
                       ("Rejected within accepted intervals", rejected - pending),
                       ("All owner work", total)):
        print(name, dict(cost))
    for site, share in layout.items():
        print("Site", site, "per stage", share)
        print("Site", site, "overall", {k: v * total["complete"]
                                        for k, v in share.items() if k != "site"})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("audit", type=Path)
    parser.add_argument("control", type=Path)
    parser.add_argument("projection", type=Path)
    parser.add_argument("continuation", type=Path)
    parser.add_argument("--extended", type=Path, help="paired 32-block follow-up log")
    args = parser.parse_args()
    verify(args.audit, args.control)
    prefix(args.projection, args.continuation)
    observed = check_probe(args.audit, args.continuation, step_limit=320)
    measure(args.continuation, observed)
    if args.extended:
        exhaustion(args.continuation, args.extended)
        observed = check_probe(args.audit, args.extended, step_limit=224)
        measure(args.extended, observed, extended=True)
