#!/usr/bin/env python3
"""Audit the uninterrupted W8 level cut, including shared coarse donors."""

import argparse
from collections import Counter
from pathlib import Path

from amr_mhd_donors_check import check_pair
from amr_mhd_neighbors_check import DETAIL, Ledger, endpoint
from amr_mhd_pressure_check import compare
from amr_mhd_stage_check import Row, fields, require


def window(path, start, stop):
    """Include the twin, owner work and all control probes, in order."""
    tags = DETAIL + ("Replay ", "Arm ", "Vote ", "Share ", "Work ")
    step = -1
    with path.open() as stream:
        for line in stream:
            if line.startswith("Replay "):
                step = int(fields(line)["step"])
                if step == stop:
                    break
            if step >= start and line.startswith(tags):
                yield line


class Charges:
    """The serial twin supplies an independent capacity for each coarse cell."""

    def __init__(self):
        self.reference = Ledger()
        self.requests = Counter()
        self.spent = Counter()
        self.credit = 0.
        self.quarters = set()

    def request(self, line):
        f = fields(line)
        if f["volume"] != "8":
            return
        _, x, receiver = endpoint(f["r"], 1)
        patch, y, donor = endpoint(f["d"], 2)
        side = -1 if x[0] % 8 == 4 else 1
        require(x[0] % 8 in (4, 7) and (receiver, donor) == (0, 1) and
                y == ((x[0] + side) % 16 // 2, x[1] // 2, x[2] // 2), "wrong coarse face")
        require(patch == (y[0] // 4 * 4 + y[1] // 2) * 4 + y[2] // 2, "coarse patch mismatch")
        key = patch, 4 * (y[0] % 2) + 2 * (y[1] % 2) + y[2] % 2
        quarter = key, x[1] % 2, x[2] % 2
        require(quarter not in self.quarters, "duplicate fine quarter")
        self.quarters.add(quarter)
        q = float(f["take"])
        self.credit += q
        self.requests[key] += 1
        self.spent[key] += q / 8
        require(0 < q and self.spent[key] <= self.reference.coarse.get(key, 0.),
                "cumulative coarse overspend")

    def reconcile(self, f):
        require(int(f["requests"]) == len(self.quarters) and
                int(f["donors"]) == len(self.spent), "wrong unique donor count")
        require(float(f["credit"]) == self.credit and
                abs(self.credit - float(f["debit"])) < 2e-15, "wrong interval credit")


def progression(log):
    # Each interval contains one serial reference, one arming action, then
    # the owner run. Only the owner run can advance the accepted clock.
    step, phase = 237, "start"
    last = previous = None
    proposal = None
    totals, gap, visits = Counter(), Counter(), Counter()
    prefix = peak = largest = 0.
    with log.open() as stream:
        for line in stream:
            if line.startswith("Replay "):
                f = fields(line)
                require(int(f["step"]) == step and step < 340 and proposal is None,
                        "unclosed or skipped interval")
                if f["owner"] == "0":
                    require(phase == "start", "missing owner trajectory")
                    phase = "serial"
                    charges = Charges()
                else:
                    require(f["owner"] == "1" and phase == "armed", "unarmed owner")
                    phase = "entry"
            elif line.startswith("Arm "):
                require(phase == "ready" and int(fields(line)["step"]) == step + 1,
                        "wrong arm boundary")
                phase = "armed"
            elif line.startswith("Coarse "):
                require(phase == "serial", "owner read a reference budget")
                charges.reference.budget(fields(line))
            elif line.startswith("Pair ") and phase != "serial":
                require(phase == "owner" and proposal is None, "late face request")
                charges.request(line)
            elif line.startswith("Balance ") and phase != "serial":
                require(phase == "owner" and proposal is None and last.event == "R" and
                        last.attempt == 11, "unexpected proposal")
                proposal = "abort"
            elif line.startswith("Vote "):
                f = fields(line)
                require(phase == "owner" and int(f["step"]) == step + 1, "stale decision")
                charges.reconcile(f)
                if f["commit"] == "0":
                    require(proposal == "abort", "unexpected abort")
                    proposal = "retry"
                    continue
                require(proposal == "commit", "premature decision")
                proposal = None
                phase = "start"
                transfer = Counter(votes=1, requests=len(charges.quarters), donors=len(charges.spent),
                                   shared=sum(n > 1 for n in charges.requests.values()),
                                   fits=int(f["fits"]), packets=int(f["packets"]),
                                   payload=int(f["bytes"]), energy=charges.credit / 4096)
                visits.update(charges.spent.keys())
                prefix += (charges.credit - float(f["debit"])) / 4096
                peak = max(peak, abs(prefix))
                largest = max(largest, float(f["residual"]))
                totals.update(transfer)
                if 252 <= step < 334:
                    gap.update(transfer)
                step += 1
            elif line.startswith("RK "):
                if phase == "serial":
                    if line.startswith("RK 3 "):
                        phase = "ready"
                    continue
                require(phase in ("entry", "owner") and proposal not in ("abort", "commit"),
                        "unexpected RK stage")
                last = Row.parse(line)
                if phase == "entry":
                    require(last.event == "E" and last.errors[0] == 0, "missing initial state")
                    if previous is None:
                        require(last.time == .076630425477739544, "wrong seed")
                    else:
                        require(last.time == previous.time + previous.dt and
                                last.minima == previous.minima and last.cells == previous.cells and
                                last.errors[1:] == previous.errors[1:], "discontinuous accepted state")
                    phase = "owner"
                if proposal == "retry":
                    require(last.event == "E", "missing retry entry")
                    proposal = "staged"
                if 252 <= step < 334:
                    gap[last.event] += 1
                if last.event == "3":
                    previous = last
                    if proposal == "staged":
                        proposal = "commit"
                    else:
                        require(not charges.spent, "uncommitted charges")
                        phase = "start"
                        step += 1

    require(step == 340 and phase == "start" and proposal is None, "incomplete trajectory")
    require(gap["3"] == 82 and gap["R"] == gap["V"] > 0 and
            gap["requests"] > gap["donors"] > 0 and gap["shared"] > 0 and
            max(visits.values()) > 1, "missing intervening owner work")
    print("Owner decisions", dict(totals), "distinct active donors", len(visits),
          "maximum intervals per donor", max(visits.values()))
    print("Intervening steps 253-334", dict(gap))
    print("Peak prefix credit minus debit", peak, "peak local residual", largest)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("capture", "first2", "suffix2", "continuous"):
        parser.add_argument(arg, type=Path)
    args = parser.parse_args()
    progression(args.continuous)
    check_pair(args.capture, args.continuous, 237, 340)
    for old, start, stop in ((args.first2, 237, 252), (args.suffix2, 334, 340)):
        compare(window(old, start, stop), window(args.continuous, start, stop),
                f"Repeated owner history {start+1}-{stop}")
