#!/usr/bin/env python3
"""Reconcile the W8 face ledger, exact RK histories and cumulative owner work."""

import argparse
from collections import Counter
import math
from pathlib import Path

from amr_mhd_continue_check import measure
from amr_mhd_pressure_check import (NUMERICS, balance, compare, original, records,
                                    verify_summary)
from amr_mhd_stage_check import Row, fields, read, require, transition

DETAIL = NUMERICS + ("Pair ", "Coarse ", "Adjacent ", "Short ")


def trace(path, owner=0, *, until=None, cost=False):
    return records(path, owner, 237, until, cost, DETAIL)


def endpoint(raw, scale):
    p, x, y, z, cut = map(int, raw.split("/"))
    require(0 <= p < 288 and cut in (0, 1) and
            all(0 <= v < 16 // scale for v in (x, y, z)), "invalid donor coordinates")
    require((x * scale % 8 >= 4) == (scale == 1), "wrong sheet level")
    return p, (x, y, z), cut


class Ledger:
    def __init__(self):
        self.received, self.spent = Counter(), Counter()
        self.faces = set()
        self.coarse = {}
        self.counts = Counter()
        self.checked = False

    def budget(self, row):
        native, trace = float(row["native"]), float(row["trace"])
        k = int(row["p"]), int(row["c"])
        cap = float(row["available"])
        require(0 < min(native, trace) <= 1 and 0 <= cap < math.inf, "invalid coarse margin")
        require(self.coarse.setdefault(k, cap) == cap and
                (cap == 0 or min(native, trace) > .125), "impossible coarse capacity")

    def pair(self, row):
        value, volume = float(row["take"]), int(row["volume"])
        require(0 < value < math.inf and volume in (1, 8), "invalid face exchange")
        scale = 2 if volume == 8 else 1
        p, x, owner = endpoint(row["r"], 1)
        q, y, peer = endpoint(row["d"], scale)
        # A uniform fine cell must be one axis step from a fine cell
        # inside the donor, including periodic wrapping.
        distance = 0
        for r, d in zip(x, y):
            distance += min(min(abs(r - i), 16 - abs(r - i))
                            for i in range(scale * d, scale * (d + 1)))
        require(distance == 1, "nonadjacent transfer")
        key = x, (volume, y)
        require(key not in self.faces, "duplicate face")
        self.faces.add(key)
        self.received[x] += value
        self.spent[volume, y] += value / volume
        self.counts["cross"] += owner != peer
        if p != q:
            self.counts["external"] += 1
            self.counts["inter"] += value / 4096
        if volume == 8:
            cell = sum((v % 2) << (2 - i) for i, v in enumerate(y))
            require(p != q and (q, cell) in self.coarse and
                    self.spent[volume, y] <= self.coarse[q, cell] + 2e-15, "coarse overspend")
            self.counts["mortar"] += 1
            self.counts["coarse"] += value / 4096

    def settle(self, row):
        require(not self.checked and all((1, x) not in self.spent for x in self.received),
                "reused receiver")
        for k in ("external", "cross", "mortar"):
            require(int(row[k]) == self.counts[k], "incorrect pair counts")
        for k in ("inter", "coarse"):
            require(float(row[k]) == self.counts[k], "incorrect transferred energy")
        debit = math.fsum(v * volume for (volume, _), v in self.spent.items())
        require(abs(debit - math.fsum(self.received.values())) < 2e-15 and
                abs(debit - float(row["debit"]) * 4096) < 2e-15 and
                0 <= float(row["residual"]) < 2e-15, "unbalanced face ledger")
        self.checked = True

    def proposal(self, line):
        result = balance(line, faces=6)
        require(self.checked == bool(self.received) and
                result["receivers"] == len(self.received) and
                result["donors"] == len(self.spent) and
                result["pairs"] == len(self.faces) and
                abs(math.fsum(self.received.values()) - 4096 * result["moved"]) < 2e-15,
                "wrong aggregate transfer")
        result.update(self.counts)
        return result


def verify(one, two, *, fine):
    for owner in (0, 1):
        compare(trace(one), trace(two, owner), f"Matched independent path {owner}")
    summary, steps = verify_summary(one, two, first_veto=fine)
    accepted, events = Counter(), Counter()
    previous = entry = pending = None
    short = False
    calls = 0
    for line in trace(one):
        if isinstance(line, int):
            require(line == 237 + events["3"] and pending is None, "wrong interval")
            step = line
            ledger = Ledger()
            continue
        if line.startswith("Pair "):
            ledger.pair(fields(line))
        elif line.startswith("Coarse "):
            require(not fine, "coarse donor enabled in negative control")
            ledger.budget(fields(line))
        elif line.startswith("Adjacent "):
            ledger.settle(fields(line))
        elif line.startswith("Short "):
            data = fields(line)
            need, unmet = float(data["request"]), float(data["unmet"])
            require(step == steps and 0 < unmet <= need < math.inf and
                    0 < float(data["upper"]) < .12375 - 1e-8, "invalid donor deficit")
            if fine:
                require((data["patch"], data["cell"]) == ("34", "2") and
                        unmet == .00035981919847240544 and int(data["skipped"]) == 1 and
                        abs(sum(ledger.received.values()) + unmet - need) < 2e-15,
                        "changed same-level deficit")
            short = True
        elif line.startswith("Balance "):
            require(pending is None and previous.event == "R" and previous.attempt == 11,
                    "wrong correction point")
            pending = ledger.proposal(line)
            if step == 237:
                require(pending["mortar"] == 16 and pending["coarse"] > 0,
                        "missing step-238 mixed transfer")
        elif line.startswith("RK "):
            row = Row.parse(line)
            if previous is None:
                require(row.time == .076630425477739544 and row.event == "E" and row.attempt == 0,
                        "wrong step-238 entry")
            else:
                transition(previous, row, entry)
            if row.event == "E":
                entry = row
            if row.event == "3" and pending is not None:
                accepted.update(pending)
                pending = None
                calls += 1
            events[row.event] += 1
            previous = row
    require(steps == 237 + events["3"], "incorrect acceptance count")
    if fine:
        require(short and "failure" in summary and steps == 237 and events["R"] == 12,
                "missing failed control")
    else:
        require("CHECKPOINT " in summary and "failure" not in summary and steps == 334 and
                previous.event == "3" and previous.time < .1 <= previous.time + previous.dt,
                "lost target interval")
        require(accepted["inter"] > accepted["coarse"] > 0 and
                accepted["external"] > accepted["mortar"] > 0, "no accepted interpatch recovery")
    print("Accepted adjacent proposals", calls, dict(accepted), "vetoed", pending)
    measure(two, events, extended=True, start=237)


def check(old, capture, single, paired, fine, both_fine):
    previous, _ = read(old)
    require("failure" in previous and int(previous["ACCEPTED "]["steps"]) == 237,
            "missing original failure")
    compare(original(old), original(capture), "Original control vs saved step")
    for owner in (0, 1):
        compare(trace(capture, until=(237, "NoSlack ")),
                trace(both_fine, owner, until=(237, "Pair ")), "Original through failure")
        compare(trace(both_fine, owner, until=(237, "Short "), cost=True),
                trace(paired, owner, until=(237, "Coarse "), cost=True),
                "Same-level through deficit")
    verify(fine, both_fine, fine=True)
    verify(single, paired, fine=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("old", "capture", "single", "paired", "fine", "both_fine"):
        parser.add_argument(name, type=Path)
    check(**vars(parser.parse_args()))
