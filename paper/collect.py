"""Reduce AstroTiger measurement outputs to the tables distributed with the paper."""
import argparse
import csv
from decimal import Decimal
import importlib.util
import math
import re
import statistics
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np

root = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("measurements", type=Path)
parser.add_argument("--source", type=Path, default=root.parent)
parser.add_argument("--out", type=Path, default=root / "data")
args = parser.parse_args()
work = args.measurements
out = args.out
out.mkdir(exist_ok=True, parents=True)
archive = args.source / "benchmark" / "results"


def read(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def write(name, rows):
    with (out / (name + ".csv")).open("w", newline="") as stream:
        table = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        table.writeheader()
        table.writerows(rows)


def diagnostics(filename, prefix):
    return [dict(s.split("=", 1) for s in line.split() if "=" in s)
            for line in (work / filename).read_text().splitlines() if line.startswith(prefix)]


def regression():
    suite = ET.parse(work.parent / "tests.xml").getroot()
    cases = suite.findall("testcase")
    if any(int(suite.get(k, 0)) for k in ("failures", "errors", "skipped", "disabled")):
        raise ValueError("The combined regression suite did not completely pass")
    if not cases or len(cases) != int(suite.get("tests")):
        raise ValueError("Incomplete CTest report")
    rows = []
    for case in cases:
        if case.get("status") != "run" or any(case.find(k) is not None
                                              for k in ("failure", "error", "skipped")):
            raise ValueError(f"Inspect the result of {case.get('name')}")
        rows.append(dict(test=case.get("name"), result="passed"))
    write("regression", sorted(rows, key=lambda r: r["test"]))


def archived():
    field = read(archive / "nodal_hermite_fields.csv")
    times = read(archive / "nodal_hermite_solve_sagan.csv")
    pairs = read(archive / "nodal_hermite_independent.csv")
    assert len(pairs) == 132 and not any(int(row["retries"]) for row in pairs)
    for f in ("peak_energy_balance", "peak_mass_balance", "peak_drho"):
        selected = [r for r in pairs if f != "peak_drho" or r["initial"] in ("discrete", "spin")]
        print(f, max(float(r[f]) for r in selected))
    rows = []
    for n in range(1, 4):
        row = {"degree": n, "channels": (n + 1)**3}
        for method in ("james", "jet"):
            entry, = [r for r in field if r["method"] == method + str(n) and r["M"] == "32"]
            row[method + "_force_max_32"] = entry["max_force"]
            sec = [float(r["gravity_s"]) for r in times if
                   r["M"] == "16" and r["method"] == method and int(r["degree"]) == n]
            assert len(sec) == 6
            row[method + "_ms_16"] = statistics.median(sec) * 1000
        row["ratio_16"] = row["jet_ms_16"] / row["james_ms_16"]
        rows.append(row)
    write("hermite", rows)
    history = read(archive / "bow_shock_damping_history.csv")
    replay = read(archive / "bow_shock_damping_replay.csv")
    for dataset, name, columns in [
            (history, "sphere", ("step", "time", "guarded_36", "damped")),
            (replay, "switch", ("step", "time", "guarded", "guarded_to_damped",
                                 "damped_to_guarded", "damped"))]:
        filtered = [{k: r[k] for k in columns} for r in dataset
                    if 8 < float(r["time"]) <= 9.25]
        assert len(filtered) == 305
        write(name, filtered)
    for lo, hi in [(7, 16), (16, 32)]:
        print("Recorded maxima", lo, hi, [max(float(r[k]) for r in history
              if lo < float(r["time"]) <= hi) for k in ("guarded_36", "damped")])


def physics():
    gravity = diagnostics("gravity.log", "problem=gravity")
    assert len(gravity) == 18
    assert all(float(r["residual"]) < 1e-10 for r in gravity)
    write("gravity", gravity)
    tests = ET.parse(work / "beams.xml").getroot()
    assert tests.get("failures") == "0" and tests.get("tests") == "2"
    beams = [dict(model=test.get("classname"), order=p.get("name")[-1],
                  rate_l2=p.get("value")) for test in tests.iter("testcase")
             for p in test.iter("property")]
    assert len(beams) == 6
    write("beams", beams)
    rows = [dict(**case, **model, **result) for case, model, result in zip(
        diagnostics("targets.log", "problem="), diagnostics("targets.log", "mode=mhd"),
        diagnostics("targets.log", "steps="), strict=True)]
    assert len(rows) == 3
    write("mhd", rows)
    errors = re.search(r"Alfven mean L1 errors at 8, 16, 32: (.+)",
                       (work / "targets.log").read_text()).group(1).split()
    write("alfven", [dict(width=n, mean_l1=e)
                     for n, e in zip((8, 16, 32), errors, strict=True)])


def exchange():
    table = []
    for rank in (1, 2, 3):
        for order in range(1, 2 if rank == 1 else 5):
            for ratio in (1, 4):
                directory = work / "exchange" / f"m{rank}_s{order}_R{ratio}"
                data = read(directory / f"radiation_m{rank}.csv")
                assert len(data) == 64

                def mean(col):
                    return sum(Decimal(line[col]) for line in data) / len(data)

                e0 = Decimal("0.01005") + ratio * Decimal("0.0001")
                p0 = Decimal("0.01")
                et = mean("gas_energy") + ratio * mean("E")
                pt = mean("gas_momentum") + ratio * mean("F")
                amp = np.ptp([float(x["E"]) for x in data])
                table.append(dict(rank=rank, order=order, ratio=ratio,
                                  energy_relative=abs(et-e0)/e0, momentum_relative=abs(pt-p0)/p0,
                                  radiation_range=amp))
    print("Weighted exchange maxima", *(max(x[key] for x in table)
          for key in ["energy_relative", "momentum_relative"]))
    write("exchange", table)


def sod():
    directory = work / "sod"
    path = args.source / "benchmark" / "srhd_sod" / "compare.py"
    spec = importlib.util.spec_from_file_location("compare", path)
    reference = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(reference)
    states = reference.compare(directory)
    rows = read(directory / "errors.csv")
    assert len(rows) == 6
    write("sod", rows)
    x = (np.arange(36, 50, dtype=float) + 0.5) / 128
    table = {"x": x, "exact": reference.exact(x)[0]}
    for flux in ("hll", "hllc"):
        table[flux] = reference.numerical(states[128, flux], x)[0]
    write("contact", [dict(zip(table, v)) for v in zip(*table.values())])
    write("fronts", [dict(contact=reference.CONTACT_X, shock=reference.SHOCK_X,
                          left=reference.LEFT, right=reference.RIGHT)])


def mms():
    data = []
    for key in ("hydro", "radiation", "coupled"):
        rows = read(work / ("mms_" + key + ".csv"))
        fields = {"all"}
        if key != "hydro":
            fields.update(("Fx", "Fy", "Fz", "Er"))
        if key != "radiation":
            fields.update(("mx", "my", "mz", "rho", "Eg"))
        assert len(rows) == 12 * len(fields)
        assert all(r["mode"] == key and float(r["time"]) == 0.05 for r in rows)
        group = {(int(r["order"]), int(r["width"])): r for r in rows if r["field"] == "all"}
        for s in range(1, 5):
            previous = None
            for n in (8, 16, 32):
                assert {r["field"] for r in rows if int(r["order"]) == s
                        and int(r["width"]) == n} == fields
                entry = group[s, n]
                error = float(entry["relative_l2"])
                if previous is not None:
                    rate = math.log2(previous / error)
                    assert abs(rate - float(entry["rate_l2"])) < 1.e-6
                    print(key, s, n, rate)
                previous = error
        data.extend(rows)
    write("mms", data)


if __name__ == "__main__":
    regression()
    archived()
    physics()
    exchange()
    sod()
    mms()
