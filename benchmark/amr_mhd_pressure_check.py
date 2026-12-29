#!/usr/bin/env python3
"""Audit two isolated sheet continuations from a replayed step-201 seed."""

import argparse
from collections import Counter
from itertools import zip_longest
import math
from pathlib import Path

from amr_mhd_continue_check import measure
from amr_mhd_stage_check import Row, fields, read, require, transition

NUMERICS = ("RK ", "Probe ", "Cold ", "Projection ", "Bound ", "Balance ",
            "Declined ", "NoSlack ")
COST = ("Share ", "Work ")
SUMMARY = ("Replay ", "Sheet coarse_", "CT retry ", "ACCEPTED ", "Recovered ",
           "Terminal veto ", "Serial rollback ", "Volume MHD failed ")


def compare(a, b, description):
    count = 0
    for x, y in zip_longest(a, b):
        require(x == y, f"{description} mismatch at {count + 1}: {x!r} vs {y!r}")
        count += 1
    require(count > 0, "empty comparison")
    print(description, count)


def original(path):
    with path.open() as stream:
        yield from (line for line in stream if line.startswith(NUMERICS + COST + SUMMARY))


def records(path, owner=0, start=201, until=None, cost=False, numeric=NUMERICS):
    active = False
    prefixes = numeric + COST if cost else numeric
    with path.open() as stream:
        for line in stream:
            if line.startswith("Replay "):
                data = fields(line)
                step = int(data["step"])
                active = step >= start and int(data["owner"]) == owner
                if active:
                    yield step
            elif active and line.startswith(prefixes):
                if until and step == until[0] and line.startswith(until[1]):
                    return
                yield line


def verify_summary(one, two, *, first_veto=False):
    (a, ah), (b, bh) = read(one), read(two)
    require(a.keys() == b.keys() and ah == bh, "changed accepted or rejected history")
    require(a["Sheet coarse_"] == b["Sheet coarse_"], "changed accepted node scans")
    key = "ACCEPTED " if "failure" in a else "CHECKPOINT "
    require(a[key]["sites"] == "1" and b[key]["sites"] == "2", "wrong site counts")
    for name in (key, "CT retry ", "Terminal veto "):
        if name not in a:
            continue
        for k, v in a[name].items():
            if k in ("bytes", "buffers", "remote", "faces", "mixed", "veto_bytes", "veto_buffers"):
                if first_veto and name != "Terminal veto ":
                    require(int(v) == int(b[name][k]) == 0, "unexpected accepted work")
                else:
                    require(int(v) == 0 < int(b[name][k]), "missing remote work")
            elif k != "sites":
                require(v == b[name][k], "changed physics or retry counts")
    return a, int(a[key]["steps"])


def bound(line):
    data = fields(line)
    x, y, a, b, r = (float(data[k]) for k in
                        ("frozen", "frozen_upper", "anchor", "upper", "residual"))
    require(0 < x <= a + 1.e-8 and abs(x - y) < 1.e-7 and abs(a - b) < 1.e-7
            and 0 <= r < 1.e-9, "invalid primal or dual diagnostics")
    return x, y, a, b


def balance(line, *, faces=3):
    data = fields(line)
    cold, fixed, velocity, receivers, donors, pairs, pivots, retained = (
        int(data[k]) for k in ("cold", "fixed", "velocity", "receivers", "donors",
                                "pairs", "pivots", "retained"))
    moved, largest, residual, upper, gap = (
        float(data[k]) for k in ("moved", "max", "residual", "upper", "gap"))
    require(cold == fixed + velocity + receivers and min(fixed, velocity, receivers, donors) >= 0
            and 0 < pivots <= 512 and retained > 0 and 0 <= gap < 1.e-7
            and 0 <= residual < 2.e-15, "invalid pressure fit")
    if receivers:
        require(max(receivers, donors) <= pairs <= faces * receivers and donors > 0 and
                0 < largest <= moved * 4096 and math.isfinite(moved) and 0 < upper < .12375 - 1.e-8,
                "unjustified energy transfer")
    else:
        require(pairs == donors == moved == largest == residual == upper == 0,
                "changed means without a receiver")
    return Counter(cold=cold, fixed=fixed, velocity=velocity, receivers=receivers,
                   donors=donors, pairs=pairs, moved=moved)


def inspect(one, two, *, transfer):
    summary, steps = verify_summary(one, two)
    for owner in (0, 1):
        compare(records(one), records(two, owner), f"Matched single-site with path {owner}")
    events = Counter()
    accepted = Counter()
    pending = None
    entry = previous = None
    fixed_bound = anchor_bound = declined = no_slack = False
    for line in records(one):
        if isinstance(line, int):
            require(line == 201 + events["3"] and pending is None, "interval sequence")
            step = line
        elif line.startswith("Bound "):
            _, y, a, b = bound(line)
            if step == 201:
                require(y < .12375 <= a and (fields(line)["patch"], fields(line)["cell"])
                        == ("34", "2"), "missing step-202 feasibility change")
                fixed_bound = True
            if step == 220:
                require(b < .12375 - 1.e-8, "missing step-221 infeasibility")
                anchor_bound = True
        elif line.startswith("Balance "):
            require(pending is None and previous.event == "R" and previous.attempt == 11,
                    "misplaced pressure adjustment")
            pending = balance(line)
            if not transfer or step < 220:
                require(pending["receivers"] == 0, "early transfer")
            if step == 201:
                require(pending["fixed"] == pending["velocity"] == 16, "wrong step-202 cells")
            print("Proposal after", step, line.strip())
        elif line.startswith("NoSlack "):
            data = fields(line)
            unmet = float(data["unmet"])
            require(transfer and step == steps and 0 < unmet < math.inf and
                    (data["patch"], data["cell"]) == ("34", "2"), "missing patch deficit")
            no_slack = True
        elif line.startswith("Declined "):
            data = fields(line)
            require(step == steps and int(data["transfer"]) == transfer and int(data["receivers"]) > 0 and
                    0 < float(data["upper"]) < .12375 - 1.e-8, "wrong declined proposal")
            declined = True
        elif line.startswith("RK "):
            row = Row.parse(line)
            if previous is None:
                require(row.time == .069380353886703341, "wrong seed time")
                require(row.event == "E" and row.attempt == 0, "missing initial solver entry")
            else:
                transition(previous, row, entry)
            if row.event == "E":
                entry = row
            if row.event == "3" and pending is not None:
                accepted.update(pending)
                pending = None
            events[row.event] += 1
            previous = row
    require(fixed_bound and anchor_bound and steps == 201 + events["3"] and steps >= 220,
            "missing extension")
    if transfer:
        require(declined and no_slack and steps == 237 and "failure" in summary,
                "changed bounded transfer limit")
        require(steps > 220 and accepted["receivers"] > 0 and accepted["moved"] > 0,
                "no accepted energy transfer")
    else:
        require(declined and steps == 220 and "failure" in summary, "lost mean-only failure")
    print("Accepted pressure proposals", dict(accepted), "vetoed", pending)
    measure(two, events, extended=True, start=201)


def check(old, seed, fixed, paired_fixed, transfer, paired_transfer):
    before, _ = read(seed)
    require("failure" in before and before["ACCEPTED "]["steps"] == "201",
            "lost original step-202 veto")
    compare(original(old), original(seed), "Original run and seed capture")
    for owner in (0, 1):
        compare(records(seed, owner, cost=True),
                records(paired_fixed, owner, until=(201, "Bound "), cost=True),
                f"Original step-202 path {owner} through projection exhaustion")
        compare(records(paired_fixed, owner, until=(220, "Declined "), cost=True),
                records(paired_transfer, owner, until=(220, ("Balance ", "NoSlack ")), cost=True),
                f"Mean-only path {owner} through infeasibility")
    inspect(fixed, paired_fixed, transfer=False)
    inspect(transfer, paired_transfer, transfer=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("old", "seed", "fixed", "paired_fixed", "transfer", "paired_transfer"):
        parser.add_argument(name, type=Path)
    check(**vars(parser.parse_args()))
