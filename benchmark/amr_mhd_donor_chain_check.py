#!/usr/bin/env python3
"""Compare a cold two/one/two CT chain with uninterrupted W8 controls."""

import argparse
from collections import Counter
import math
from pathlib import Path

from amr_mhd_donor_epochs import window
from amr_mhd_donor_resize_check import snapshot
from amr_mhd_donor_restart_check import interval, summaries
from amr_mhd_donors_check import oracle, path
from amr_mhd_pressure_check import compare
from amr_mhd_stage_check import Row, fields, read, require

START = 0.10757156819112565
LEGS = (("first", 372, 378, 2, 0), ("middle", 378, 382, 1, 0), ("last", 382, 388, 2, 1))


def control(log):
    # No step number is stored in the native file. Index the boundaries
    # by completed RK3 updates in the independent one-locality history.
    clock, requests = {372: START}, Counter()
    step = 372
    with log.open() as stream:
        for line in stream:
            if line.startswith("Replay "):
                require(fields(line) == dict(step=str(step), owner="0"), "wrong control step")
            elif line.startswith("Pair ") and fields(line)["volume"] == "8":
                requests[step+1] += 1
            elif line.startswith("RK 3 "):
                row = Row.parse(line)
                require(row.time == clock[step], "discontinuous control time")
                step += 1
                clock[step] = row.time + row.dt
    require(step == 388, "short control")
    for _, start, end, sites, _ in LEGS:
        if sites == 2:
            require(any(start < s <= end for s in requests), "missing peer recovery")
    print("Reference requests", dict(requests))
    return clock, requests


def refused(log, first, fine, reason):
    driver = failed = False
    with log.open() as stream:
        for line in stream:
            if line.startswith("Driver "):
                require(not driver and fields(line) == dict(first=str(first+1), fine=str(fine),
                        coarse="0"), "wrong rejection leg")
                driver = True
            if line.startswith("Volume MHD failed "):
                require(driver and not failed and reason in line, "unexpected rejection")
                failed = True
            require(not line.startswith(("Loaded ", "Replay ", "Arm ", "Vote ", "RK ",
                                         "Share ", "Work ", "Audit ", "CHECKPOINT ")),
                    "advanced rejected input")
    require(failed, "missing seed rejection")


def loaded(log, start, time):
    seen = False
    with log.open() as stream:
        for line in stream:
            if line.startswith("Loaded "):
                f = fields(line)
                count, error = int(f["regenerated"]), float(f["largest"])
                require(not seen and int(f["step"]) == start and float(f["time"]) == time and
                        int(f["values"]) == 1 + 2304 * (90 + 144), "wrong loaded state")
                require(0 <= count <= 27 * 2304 and math.isfinite(error) and error >= 0 and
                        (count or error == 0), "wrong curl audit")
                print(log.parent.name, "loaded", f)
                seen = True
            elif line.startswith(("Replay ", "Arm ", "RK ")):
                require(seen, "missing load audit")
    require(seen, "empty load history")


def check(seed, root):
    serial = root / "serial/run.log"
    full = root / "full/run.log"
    clock, requests = control(serial)
    oracle(serial, 372)
    snapshot(seed, START)
    for sites, log in ((1, serial), (2, full)):
        directory = log.parent
        require((directory / "seed.bin").samefile(seed), "wrong control seed")
        loaded(log, 372, START)
        end = interval(log, 372, 388, sites, clock=START, resumed=0, fine=0,
                       coarse=sites-1, expected=requests)
        require(end == clock[388], "wrong control endpoint")
        for step, file in ((378, "sheet378.bin"), (382, "sheet382.bin"), (388, "end.bin")):
            reference = serial.parent / file if sites == 2 else None
            snapshot(directory / file, clock[step], reference)
    summaries(serial, full)
    for role in (0, 1):
        compare(path(serial, 372, 388), path(full, 372, 388, role), f"Uninterrupted path {role}")

    refused(root / "middle/rejected.log", 378, 0, "Inconsistent magnetic projection in AMR checkpoint")
    refused(root / "last/rejected.log", 382, 1, "wrong sheet seed time")
    previous = seed
    aggregate = Counter()
    for name, start, stop, sites, fine in LEGS:
        directory = root / name
        log = directory / "run.log"
        require((directory / "seed.bin").samefile(previous), "wrong chain source")
        loaded(log, start, clock[start])
        end = interval(log, start, stop, sites, clock=clock[start], resumed=1,
                       fine=fine, coarse=sites-1-fine, expected=requests)
        require(end == clock[stop], "different handoff time")
        previous = directory / "end.bin"
        file = "end.bin" if stop == 388 else f"sheet{stop}.bin"
        ref = serial.parent / file
        require(not previous.samefile(ref), "aliased control output")
        snapshot(previous, end, ref)
        compare(window(full if sites == 2 else serial, start, stop),
                window(log, start, stop), f"Ordered history {start+1}-{stop}")
        report, _ = read(log)
        for key in ("count", "cells"):
            aggregate[key] += int(report["CT retry "][key])
        for key in ("coarse_cells", "coarse_retries"):
            aggregate[key] += int(report["Sheet coarse_"][key])
    reference, _ = read(serial)
    for key, amount in aggregate.items():
        section = "Sheet coarse_" if key.startswith("coarse_") else "CT retry "
        require(amount == int(reference[section][key]), "lost or duplicate recovery")
    print("Matched recoveries", dict(aggregate), "endpoint", clock[388])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("seed", type=Path, help="Step 372 from the previous single-locality run")
    parser.add_argument("root", type=Path, help="Directory with controls and three linked legs")
    args = parser.parse_args()
    check(args.seed, args.root)
