#!/usr/bin/env python3
"""Check W8 CT owner reversal and cold continuation against independent controls."""

import argparse
from collections import Counter
from pathlib import Path

from amr_mhd_continue_check import check_work, integers, reconcile
from amr_mhd_donor_epochs import Charges, window
from amr_mhd_donors_check import oracle, path, votes
from amr_mhd_pressure_check import compare
from amr_mhd_stage_check import Row, fields, read, require, transition


def audit(log, start, sites):
    summary, _ = read(log)
    end, sheet = summary["CHECKPOINT "], summary["Sheet coarse_"]
    resumed = int(start == 340)
    require("failure" not in summary and int(end["sites"]) == sites and
            int(end["steps"]) == 356 and int(end["changes"]) == 1 and
            int(end["cells"]) == 2304 and int(end["cf"]) == 1024, "wrong checkpoint")
    scans = 356 - start + 2
    require(int(sheet["native_nodes"]) == scans * 2304 * 64 and
            int(sheet["trace_nodes"]) == scans * 1024 * 16 and
            min(float(sheet["p_native"]), float(sheet["p_trace"])) > 0, "incomplete node audit")
    active = False
    previous = entry = driver = final = None
    events, work, call, exhausted = Counter(), Counter(), Counter(), Counter()
    credit = 0.
    low = [float("inf")] * 4
    high = [0.] * 3
    requests = {}
    charges = None
    with log.open() as stream:
        for line in stream:
            if line.startswith("Driver "):
                require(driver is None and integers(line) == dict(fine=resumed, coarse=1-resumed,
                        first=start+1), "wrong driver")
                driver = True
            if line.startswith("Audit "):
                require(final is None and previous and previous.event == "3", "misplaced audit")
                final = fields(line)
            if line.startswith("Replay "):
                f = integers(line)
                active = f["owner"] == sites-1
                require(driver and final is None and f["step"] == start + events["3"], "replay gap")
            require(not line.startswith(("Share ", "Work ")), "unmatched owner record")
            if not active:
                if line.startswith("Replay "):
                    charges = Charges()
                elif line.startswith("Coarse "):
                    charges.reference.budget(fields(line))
                continue
            if line.startswith("Pair ") and fields(line)["volume"] == "8":
                if sites == 2:
                    charges.request(line)
                events["cross"] += 1
                credit += float(fields(line)["take"]) / 4096
            if line.startswith("Balance "):
                require(previous.event == "R" and previous.attempt == 11, "premature transfer")
                events["votes"] += 1
            if line.startswith("Vote "):
                f = fields(line)
                charges.reconcile(f)
                step = int(f["step"])
                commit = int(f["commit"])
                require(previous.event == ("3" if commit else "R") and
                        step == start + events["3"] + 1 - commit, "wrong decision stage")
                if commit and int(f["requests"]):
                    requests[step] = int(f["requests"])
            if not line.startswith("RK "):
                continue
            row = Row.parse(line)
            if previous:
                transition(previous, row, entry)
            else:
                require(row.event == "E" and row.attempt == 0 and
                        row.time == (.1007094104136148 if resumed else .10001099685663899),
                        "bad initial state")
            previous = row
            events[row.event] += 1
            if row.event != "V":
                low = list(map(min, low, row.minima))
                high = list(map(max, high, row.errors))
            if row.event == "E":
                entry = row
                if sites == 2:
                    a, b = (integers(next(stream)) for _ in range(2))
                    require(a["site"] == 0 and a["cells"] == 2048 and a["mixed"] == 0 and
                            b["site"] == 1 and b["cells"] == 256 and b["faces"] == 768 and
                            b["edges"] == 1024 and b["mixed"] == b["cross"] == 512, "wrong cut")
            elif row.event == "R":
                if row.attempt == 11:
                    exhausted.update(call)
                    call.clear()
            elif sites == 2:
                line = next(stream)
                require(line.startswith("Work "), "missing owner work")
                stage = check_work(line, row, b, not call)
                call.update(stage)
                work.update(stage)
                if row.event == "3":
                    call.clear()
    require(previous.event == "3" and events["3"] == 356-start and not call and
            events["R"] == events["V"] > 0, "incomplete RK history")
    require(final and int(final["resumed"]) == resumed and int(final["step"]) == 356 and
            float(final["t"]) == previous.time + previous.dt and
            float(end["t"]) == float(f"{previous.time + previous.dt:.10g}"), "wrong endpoint")
    reconcile(work, end)
    require(int(final["faces"]) == work["faces"] == 768 * work["complete"] and
            int(final["mixed"]) == work["cross"] == 512 * work["complete"] and
            int(final["values"]) == 62 * work["faces"], "incomplete bitwise audit")
    for k in ("bytes", "buffers"):
        require(exhausted[k] == int(summary["CT retry "]["veto_" + k]) and
                bool(exhausted[k]) == (sites == 2), "wrong veto cost")
    if sites == 2:
        total = votes(log, start, 356)
        expected = {340: 16, 346: 16, 351: 32, 355: 16}
        require(requests == {s: n for s, n in expected.items() if s > start} and
                events["votes"] == total["votes"] and total["requests"] == events["cross"] and
                abs(credit - total["credit"]) < 2e-15, "wrong donor traffic")
    print("Events", dict(events), "low", low, "high", high)
    print("Work", dict(work), "exhausted", dict(exhausted))


def check(old, one, full, cold):
    audit(one, 334, 1)
    oracle(one, 334)
    for log, start in ((full, 334), (cold, 340)):
        audit(log, start, 2)
        for owner in (0, 1):
            compare(path(one, start, 356), path(log, start, 356, owner),
                    f"Serial vs {start+1}-356 path {owner}")
    compare(window(old, 334, 340), window(full, 334, 340), "Previous owner epoch")
    compare(window(full, 340, 356), window(cold, 340, 356), "Cold owner reversal")
    first, a = read(one)
    second, b = read(full)
    require(a == b and first["Sheet coarse_"] == second["Sheet coarse_"], "changed history")
    for name in ("CT retry ", "CHECKPOINT "):
        for k, value in first[name].items():
            if k not in ("sites", "peak_edit_bytes", "bytes", "buffers", "faces", "remote",
                         "mixed", "veto_bytes", "veto_buffers"):
                require(value == second[name][k], "changed serial results")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("old", "one", "full", "cold"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    check(args.old, args.one, args.full, args.cold)
