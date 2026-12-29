"""Validate the Queen Bee trials and emit the original samples plus medians."""
import csv
import math
from pathlib import Path
from statistics import median
import sys


columns = ("nodes sites n boundary solver cutoff setup_ms first_solve_ms "
           "s1_ms s2_ms s3_ms first_force_ms f1_ms f2_ms f3_ms "
           "phi_l2 force_l2 cycles residual bytes packets digest").split()


def read(path):
    verified = False
    rows = []
    with path.open() as stream:
        for values in csv.reader(stream):
            if values == ["QB_VERIFIED"]:
                verified = True
                continue
            if values[:1] != ["QB"]:
                continue
            if verified or len(values) != len(columns) + 1:
                raise ValueError(path)
            row = dict(zip(columns, values[1:]))
            for name, value in row.items():
                if name not in ("boundary", "solver", "digest"):
                    if not math.isfinite(float(value)) or float(value) < 0:
                        raise ValueError((path, name, value))
            for key in ("nodes", "sites", "n", "cutoff", "cycles", "bytes", "packets"):
                row[key] = int(row[key])
            if row["solver"] == "mg" and not row["cutoff"]:
                row["cutoff"] = 16
            for key, label in (("s", "solve_ms"), ("f", "force_ms")):
                row[label] = median(float(row[f"{key}{i}_ms"]) for i in (1, 2, 3))
            if not 0 < row["solve_ms"] <= row["force_ms"]:
                raise ValueError(path)
            rows.append(row)
    if not rows or not verified:
        raise ValueError(f"Incomplete run in {path}")
    return rows


def validate(groups):
    fields, errors, traffic = {}, {}, {}
    for rows in groups:
        seen = set()
        for r in rows:
            scheme = r["solver"]
            mg = scheme in {"mg", "original"}
            key = (r["n"], r["boundary"], "mg" if mg else scheme)
            if mg and (r["cycles"] <= 0 or float(r["residual"]) > 1.e-11):
                raise ValueError(("Unconverged multigrid", r))
            signature = (r["cycles"], r["residual"], r["digest"])
            partition = (*key, r["sites"])
            if mg and fields.setdefault(partition, signature) != signature:
                raise ValueError(("Changed multigrid field", r))
            norm = (float(r["phi_l2"]), float(r["force_l2"]))
            ref = errors.setdefault(key, norm)
            if any(not math.isclose(a, b, rel_tol=1.e-9, abs_tol=2.e-13)
                   for a, b in zip(norm, ref)):
                raise ValueError(("Inconsistent analytic error", r))
            costs = (r["bytes"], r["packets"])
            if mg and traffic.setdefault((*partition, r["cutoff"]), costs) != costs:
                raise ValueError(("Inconsistent logical traffic", r))
            run = (*partition, scheme, r["nodes"], r["cutoff"])
            if run in seen:
                raise ValueError(("Duplicate run", r))
            seen.add(run)


def main():
    groups = []
    for name in sys.argv[1:]:
        rows = [r for path in sorted(Path(name).glob("*.csv")) for r in read(path)]
        if not rows:
            raise ValueError(name)
        groups.append(rows)
    validate(groups)
    for rows, output in zip(groups, ("cutoffs.csv", "scaling.csv"), strict=True):
        with open(output, "w", newline="") as f:
            writer = csv.DictWriter(f, [*columns, "solve_ms", "force_ms"], lineterminator="\n")
            writer.writeheader()
            writer.writerows(sorted(rows, key=lambda r: (
                r["n"], r["boundary"], r["nodes"], r["sites"], r["solver"], r["cutoff"])))
        print(output, len(rows))


if __name__ == "__main__":
    main()
