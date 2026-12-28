#!/usr/bin/env python3
"""Compare a private CT stage trace with the unmodified two-locality control."""

from collections import Counter
from dataclasses import dataclass
import argparse
import math
from pathlib import Path


def require(condition, message):
    if not condition:
        raise ValueError(message)


@dataclass
class Row:
    event: str
    attempt: int
    time: float
    dt: float
    bad: tuple
    minima: tuple
    errors: tuple
    cells: tuple

    @classmethod
    def parse(cls, line):
        data = line.split()
        require(len(data) == 16, "incomplete RK row")
        row = cls(data[1], int(data[2]), float(data[3]), float(data[4]),
                  tuple(map(int, data[5:7])), tuple(map(float, data[7:11])),
                  tuple(map(float, data[11:14])), tuple(data[14:]))
        require(0 <= row.attempt < 12 and row.time >= 0 and row.dt > 0, "invalid RK clock")
        require(all(math.isfinite(x) for x in (row.time, row.dt, *row.minima, *row.errors)),
                "nonfinite RK summary")
        require(0 <= row.bad[0] <= 2304 * 64 and 0 <= row.bad[1] <= 1024 * 16,
                "invalid node counts")
        if row.event != "V":
            require(not any(row.bad) and min(row.minima) > 0 and max(row.errors) < 2e-12,
                    "inadmissible completed state")
        return row


def transition(prev, row, entry):
    if prev is None:
        require(row.event == "E" and row.time == 0, "missing entry at t=0")
    elif prev.event == "3":
        require(row.event == "E" and row.time == prev.time + prev.dt, "wrong accepted step")
    else:
        require(row.time == prev.time, "advanced rejected or incomplete interval")
        if prev.event == "R":
            if prev.attempt == 11:
                require(row.event == "E", "missing new solver call after exhaustion")
            else:
                require(row.event in ("1", "V") and row.attempt == prev.attempt + 1
                        and row.dt == prev.dt * .5, "wrong retry or timestep halving")
        else:
            expected = {"E": ("1", "V"), "1": ("2", "V"), "2": ("3", "V"), "V": ("R",)}
            require(row.event in expected[prev.event] and row.dt == prev.dt
                    and row.attempt == prev.attempt, "wrong stage or missing rollback")
    if row.event == "E":
        require(row.attempt == 0, "nonzero first attempt")
    if row.event == "R":
        require(row.minima == entry.minima and row.cells == entry.cells and row.errors == entry.errors,
                "restored quadrature or CT diagnostics differ from entry")


def trace(path):
    counts = Counter()
    prev = entry = None
    minima = [math.inf] * 4
    errors = [0.] * 3
    rejected = [0, 0]
    reasons = Counter()
    last = None
    with path.open() as log:
        for line in log:
            if not line.startswith("RK "):
                continue
            row = Row.parse(line)
            transition(prev, row, entry)
            counts[row.event] += 1
            if row.event == "E":
                entry = row
            if row.event == "V":
                last = row
                reasons[{"E": 1, "R": 1, "1": 2, "2": 3}[prev.event]] += 1
                rejected = list(map(sum, zip(rejected, row.bad)))
            else:
                minima = list(map(min, minima, row.minima))
                errors = list(map(max, errors, row.errors))
            prev = row
    require(prev and (prev.event == "3" or (prev.event == "R" and prev.attempt == 11)),
            "incomplete final step")
    require(counts["V"] == counts["R"] > 0, "unmatched vetoes")
    n = sum(counts.values())
    print("Events", dict(counts), "rejected stages", dict(reasons))
    print("All scans", n, "native", n * 2304 * 64, "subface", n * 1024 * 16)
    print("Invalid samples in rejected states (native, subface)", rejected)
    print("Completed states min rho and p (native, subface)", minima)
    print("Max call-relative drift, div, jump", errors)
    print("Last rejected trial", last)
    return counts, prev


def fields(line):
    return dict(x.split("=", 1) for x in line.split() if "=" in x)


def read(path):
    lines = {}
    history = []
    with path.open() as log:
        for line in log:
            if line.startswith(("Recovered ", "Restored coarse=", "Subface ")):
                history.append(line.rstrip())
            for tag in ("CT retry ", "CHECKPOINT ", "ACCEPTED ", "Sheet coarse_", "Terminal veto "):
                if line.startswith(tag):
                    require(tag not in lines, "duplicate summary")
                    lines[tag] = fields(line)
            if line.startswith("Volume MHD failed "):
                require(line.strip() == "Volume MHD failed No admissible patch MHD timestep",
                        "unexpected test failure")
                lines["failure"] = True
    return lines, history


def verify(audit, control):
    counts, final = trace(audit)
    first, history = read(audit)
    second, other = read(control)
    require(first.keys() == second.keys() and history == other, "different control history")
    require(first["Sheet coarse_"] == second["Sheet coarse_"], "different sample audit")
    a, b = first["CT retry "], second["CT retry "]
    require(int(a["count"]) == sum(line.startswith("Recovered ") for line in history),
            "wrong recovery count")
    for key in a:
        if key in ("veto_bytes", "veto_buffers"):
            require(int(a[key]) == 0 < int(b[key]), "missing veto traffic")
        else:
            require(a[key] == b[key], "different recovery summary")
    negative = final.event == "R"
    require(("failure" in first) == negative and ("Terminal veto " in first) == negative,
            "inconsistent terminal rejection")
    tag = "ACCEPTED " if negative else "CHECKPOINT "
    require(int(first[tag]["steps"]) == counts["3"] > 112, "incomplete extension")
    time = final.time if negative else final.time + final.dt
    require(float(first[tag]["t"]) == float(f"{time:.10g}"), "wrong final time")
    require(negative or counts["3"] == 320 or final.time < .1 <= time,
            "ended before crossing t=0.1 or the accepted-step budget")
    expect = counts["3"] + 1 + int(negative)
    sheet = first["Sheet coarse_"]
    require(int(sheet["native_nodes"]) == expect * 2304 * 64 and
            int(sheet["trace_nodes"]) == expect * 1024 * 16 and
            min(float(sheet["p_native"]), float(sheet["p_trace"])) > 0,
            "incomplete accepted-state audit")
    require(int(first[tag]["cells"]) == 2304 and int(first[tag]["cf"]) == 1024 and
            int(first[tag]["changes"]) == 1, "wrong sheet layout")
    if negative:
        for key in ("bytes", "buffers", "remote", "faces", "mixed"):
            require(int(first["Terminal veto "][key]) == 0 < int(second["Terminal veto "][key]),
                    "missing rejected owner attempt")
    require(int(first[tag]["sites"]) == 1 and int(second[tag]["sites"]) == 2, "wrong sites")
    for key, value in first[tag].items():
        if key in ("bytes", "buffers", "remote", "faces", "mixed"):
            require(int(value) == 0 < int(second[tag][key]), "missing owner work")
        elif key != "sites":
            require(second[tag][key] == value, "different physical summaries")
    print("Matched unmodified owner control", second[tag])
    print("Verified endpoint", time)



def check_probe(audit, probe, *, step_limit=176):
    """Validate paired work from the terminal step, without storing two traces."""
    base, last = trace(audit)
    require(last.event == "R" and base["3"] == 171, "expected the step-172 rejection")
    clock = None
    primary = []
    peer = False
    cursor = 0
    final = None
    entry = None
    cold = 0
    original = True
    events = Counter()
    with audit.open() as reference, probe.open() as replay:
        baseline = (line for line in reference if line.startswith("RK "))
        for line in replay:
            if line.startswith("Replay "):
                data = fields(line)
                step = int(data["step"])
                if int(data["owner"]) == 1:
                    require(not peer and step == clock and step >= 171, "misplaced peer call")
                    peer = True
                    cursor = 0
                else:
                    if clock is not None:
                        require(step == clock + 1 and (clock < 171 or (peer and cursor == len(primary))),
                                "unpaired or skipped step")
                    clock = step
                    primary.clear()
                    peer = False
                continue
            if not line.startswith(("RK ", "Probe ", "Cold ", "Projection ")):
                continue
            require(clock is not None, "missing replay markers")
            if peer:
                require(cursor < len(primary) and primary[cursor] == line, "different peer diagnostics")
                cursor += 1
                continue
            if clock >= 171:
                primary.append(line)
            if line.startswith("Probe "):
                cold += 1
                continue
            if not line.startswith("RK "):
                continue
            if original:
                expected = next(baseline, None)
                if expected is None:
                    original = False
                else:
                    require(expected == line, "replay changed original stage history")
            row = Row.parse(line)
            transition(final, row, entry)
            if row.event == "E":
                entry = row
            final = row
            if clock >= 171:
                events[row.event] += 1
        require(next(baseline, None) is None, "missing original rejection")
    require(cold > 0 and peer and cursor == len(primary), "missing projection probe or peer")
    result, _ = read(probe)
    negative = "failure" in result
    tag = "ACCEPTED " if negative else "CHECKPOINT "
    require(final.event == ("R" if negative else "3"), "wrong probe termination")
    require(int(result[tag]["steps"]) == 171 + events["3"] <= step_limit, "probe step count")
    remote = result["Terminal veto "] if negative else result[tag]
    require(all(int(remote[k]) > 0 for k in ("remote", "bytes", "buffers", "faces", "mixed")),
            "probe did not exercise a remote owner")
    print("Matched original audit and paired probe events", dict(events))
    print("Probe result", result[tag])
    return events


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("audit", type=Path)
    parser.add_argument("control", type=Path)
    parser.add_argument("--probe", type=Path)
    args = parser.parse_args()
    verify(args.audit, args.control)
    if args.probe:
        check_probe(args.audit, args.probe)
