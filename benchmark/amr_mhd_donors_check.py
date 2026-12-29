#!/usr/bin/env python3
"""Compare level-cut HPX transfers with the R11 serial CT sheet."""

import argparse
from collections import Counter
from itertools import takewhile
from pathlib import Path

from amr_mhd_continue_check import check_work, integers, reconcile
from amr_mhd_neighbors_check import DETAIL, Ledger
from amr_mhd_pressure_check import balance, compare, records
from amr_mhd_stage_check import Row, fields, read, require, transition


def path(log, start, stop, owner=0):
    """Preserve each address and amount. Only the owner IDs change."""
    stream = records(log, owner, start, numeric=DETAIL)
    for line in takewhile(lambda x: x != stop, stream):
        if isinstance(line, int):
            yield line
        elif line.startswith("Pair "):
            f = fields(line)
            if owner:
                require(f["r"].endswith("/0") and f["d"].endswith(
                    "/1" if f["volume"] == "8" else "/0"), "wrong level cut")
            yield tuple(f[k].rsplit("/", 1)[0] for k in ("r", "d")), f["take"], f["volume"]
        elif line.startswith("Balance "):
            balance(line, faces=6)
            yield tuple((k, v) for k, v in fields(line).items() if k not in ("residual", "retained"))
        elif not line.startswith(("Coarse ", "Adjacent ")):
            yield line


def oracle(log, start):
    ledger = None
    for line in records(log, 0, start, numeric=DETAIL):
        if isinstance(line, int):
            ledger = Ledger()
        elif line.startswith("Pair "):
            ledger.pair(fields(line))
        elif line.startswith("Coarse "):
            ledger.budget(fields(line))
        elif line.startswith("Adjacent "):
            ledger.settle(fields(line))
        elif line.startswith("Balance "):
            ledger.proposal(line)


def votes(log, start, stop):
    total = Counter()
    arms = []
    peak = 0
    pending = None
    with log.open() as source:
        for line in source:
            if line.startswith("Arm "):
                data = integers(line)
                arms.append(data["step"])
                require(data["bytes"] == 5 and data["packets"] == 2, "missing arm")
            if not line.startswith("Vote "):
                continue
            v = fields(line)
            n, d, k, b, p, seq = (int(v[key]) for key in
                                  ("requests", "donors", "fits", "bytes", "packets", "seq"))
            require(0 <= d <= 256 and d <= n <= 4*d and 0 <= k <= 256-d,
                    "invalid sparse proposal")
            require(int(v["step"]) == arms[-1] and int(v["overdraw"]) == bool(n) and
                    int(v["stash"]) == 397312 and int(v["undo"]) == 16*d + 80*k and
                    0 <= float(v["residual"]) < 2e-15, "missing overdraw or unbalanced vote")
            credit, debit = float(v["credit"]), float(v["debit"])
            require(abs(credit - debit) < 2e-15 and (credit > 0) == bool(n), "debit mismatch")
            response = 25 + 9*d + 73*k
            good = 4 + 10*n + response + 6
            reject = 4 + 10*n + 25 if n else 0
            require(int(v["reply"]) == response, "receipt bytes")
            peak = max(peak, int(v["peak"]))
            key = (arms[-1], n, d, k, credit, debit, float(v["residual"]))
            if v["commit"] == "0":
                require(pending is None and seq == 1 + bool(n) and
                        (b, p) == (reject + good, 4 + 2*bool(n)), "missing abort")
                pending = key
            else:
                require(v["commit"] == "1" and pending == key and seq == 2 + bool(n) and
                        (b, p) == (reject + 2*good + 6, 10 + 2*bool(n)), "bad retry")
                pending = None
                total.update(bytes=b, packets=p, committed=good, requests=n, donors=d, fits=k,
                             votes=1, credit=credit / 4096)
    require(arms == list(range(start+1, stop+1)) and pending is None, "epoch gap")
    total.update(bytes=5*len(arms), packets=2*len(arms))
    print("Recovery", dict(total), "peak console vector bytes", peak)
    return total


def check(capture, one, two, start, stop):
    compare(path(capture, start, stop), path(one, start, stop), "Independent serial window")
    check_pair(one, two, start, stop)


def check_pair(one, two, start, stop):
    for owner in (0, 1):
        compare(path(one, start, stop), path(two, start, stop, owner), f"Path {owner}")
    oracle(one, start)
    total = votes(two, start, stop)
    events, work, call, exhausted = Counter(), Counter(), Counter(), Counter()
    credit = 0.
    previous = entry = None
    active = False
    responses = []
    with two.open() as stream:
        for line in stream:
            if line.startswith("Replay "):
                active = fields(line)["owner"] == "1"
                continue
            require(not line.startswith(("Work ", "Share ")), "unsolicited owner work")
            if not active:
                continue
            if line.startswith("Pair ") and fields(line)["volume"] == "8":
                events["cross"] += 1
                credit += float(fields(line)["take"]) / 4096
            if line.startswith("Balance "):
                require(previous.event == "R" and previous.attempt == 11, "premature transfer")
                events["votes"] += 1
            if line.startswith("Vote "):
                commit = fields(line)["commit"] == "1"
                require(previous.event == ("3" if commit else "R"), "wrong decision stage")
                if commit:
                    responses.append(int(fields(line)["requests"]))
            if not line.startswith("RK "):
                continue
            row = Row.parse(line)
            if previous:
                transition(previous, row, entry)
            else:
                require(row.event == "E" and row.attempt == 0, "bad initial stage")
            previous = row
            events[row.event] += 1
            if row.event == "E":
                entry = row
                a, b = (integers(next(stream)) for _ in range(2))
                require(a["site"] == 0 and a["cells"] == 2048 and a["mixed"] == 0 and
                        b["site"] == 1 and b["cells"] == 256 and
                        b["mixed"] == b["cross"] == 512, "wrong level work")
            elif row.event == "R":
                if row.attempt == 11:
                    exhausted.update(call)
                    call.clear()
            else:
                stage = check_work(next(stream), row, b, not call)
                call.update(stage)
                work.update(stage)
                if row.event == "3":
                    call.clear()
    require(previous.event == "3" and events["3"] == stop-start and not call and
            events["V"] == events["R"] > 0, "incomplete RK history")
    require(total["votes"] == events["votes"] and total["requests"] == events["cross"] > 0 and
            abs(total["credit"] - credit) < 2e-15 and responses[-1] == (16 if stop == 340 else 0)
            and responses[0] == 16, "missing owner transfer")
    (a, ah), (b, bh) = read(one), read(two)
    require(ah == bh and a["Sheet coarse_"] == b["Sheet coarse_"], "different node audit")
    result = b["CHECKPOINT "]
    require(int(result["steps"]) == stop and int(result["sites"]) == 2 and
            float(result["t"]) == float(f"{previous.time + previous.dt:.10g}") and
            int(result["changes"]) == 1 and int(result["cf"]) == 1024, "wrong endpoint")
    reconcile(work, result)
    for key in ("buffers", "bytes"):
        require(exhausted[key] == int(b["CT retry "]["veto_" + key]) > 0, "veto cost")
    for name in ("CT retry ", "CHECKPOINT "):
        for key, value in a[name].items():
            if key in ("sites", "peak_edit_bytes"):
                continue
            if key in ("bytes", "buffers", "remote", "faces", "mixed", "veto_bytes", "veto_buffers"):
                require(int(value) == 0, "serial traffic")
            else:
                require(value == b[name][key], "changed solver results")
    print("Events", dict(events), "stages", work["complete"], "owner payload", work["bytes"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("capture", "first1", "first2", "suffix1", "suffix2"):
        parser.add_argument(arg, type=Path)
    args = parser.parse_args()
    check(args.capture, args.first1, args.first2, 237, 252)
    check(args.capture, args.suffix1, args.suffix2, 334, 340)
