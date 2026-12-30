"""Analyze full-turn stellar histories at fixed kick and variable HLLC weight."""

import argparse
import csv
import gzip
import io
import itertools
import math
from pathlib import Path
import statistics
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent))
import nodal_hermite_radial as radial


def require(value, *detail):
    if not value:
        raise ValueError(*detail)


def baseline(path):
    """Normalize the signed original on/off histories to the single-run format."""
    block = radial.read(path)
    for method in radial.TDYN:
        rows = [r for r in block if r["projection"] == method]
        radial.validate(rows, method, False)
        for limiter in ("on", "off"):
            prefix = limiter + "_"
            history = []
            for r in rows:
                row = dict(side="16", projection=method, weight="1", limiter=limiter)
                row.update({k: r[k] for k in ("step", "time", "t_dyn", "turns", "amplitude")})
                row.update({k[len(prefix):]: v for k, v in r.items() if k.startswith(prefix)})
                history.append(row)
            yield history


def identity(row):
    return (int(row["side"]), row["projection"], float(row["weight"]), row["limiter"],
            row.get("region", "all"))


def validate(rows, partial=False):
    key = identity(rows[0])
    side, method, weight, limiter, region = key
    require(region in ("all", "interior"), key, "bad region")
    require(side in range(6, 17, 2) and method in radial.TDYN and
            weight in (0., .5, .75, 1.) and limiter in ("on", "off"), key)
    require(len(rows) >= 2, key, "no accepted step")
    dt = float(rows[1]["time"])
    count = round(1 / float(rows[1]["t_dyn"]))
    tdyn = dt * count
    steps = math.ceil(radial.PERIOD/dt)
    require((2 <= len(rows) <= steps) if partial else len(rows) == steps+1,
            key, "unexpected length", len(rows), steps)
    require(dt > 0 and count > 0 and 4 < tdyn < 4.2, key, "dynamical time")
    for i, r in enumerate(rows):
        require(identity(r) == key and int(r["step"]) == i and float(r["amplitude"]) == .001,
                key, i, "different setup")
        require(all(math.isfinite(float(v)) for k, v in r.items()
                    if k not in ("limiter", "projection", "region")), key, i, "nonfinite")
        time = min(i*dt, radial.PERIOD)
        require(float(r["time"]) == time and float(r["turns"]) == time/radial.PERIOD
                and math.isclose(float(r["t_dyn"]), time/tdyn, rel_tol=1.e-14),
                key, i, "time grid")
        require(int(r["stages"]) == (10*(1+int(r["retries"])) if i else 0)
                and 0 <= int(r["limited"]) <= 144*int(r["interior"])
                and (limiter == "on" or int(r["limited"]) == 0), key, i, "stages/limiter")
        q = (1-float(r["escaped"])+float(r["mass_err"]))*(1+float(r["drms"]))**2
        require(float(r["radial_ke"]) >= 0 and
                float(r["dilation"])**2 <= q*float(r["radial_ke"]) + 1.e-11,
                key, i, "radial kinetic energy")
        if not i:
            require(all(abs(float(r[k])-1) < 1.e-11 for k in ("dilation", "radial_ke"))
                    and all(float(r[k]) == 0 for k in ("drms", "center", "dIz", "dLz",
                                                        "mass_err", "energy_err", "L_err")),
                    key, "initial data")
    return key


def groups(path):
    # A single raw history or a multi-run archive in contiguous blocks.
    for _, block in itertools.groupby(radial.read(path), identity):
        history = list(block)
        for r in history:
            r.setdefault("region", "all")
        yield history


def archive(path, runs):
    # Keep the archived 16^3 baselines in their original location.
    keys = [k for k in sorted(runs) if not (k[0] == 16 and k[2] == 1)]
    require(keys, "no additional measurements")
    with path.open("wb") as f, gzip.GzipFile(filename="", fileobj=f, mode="wb", mtime=0) as raw, \
            io.TextIOWrapper(raw) as out:
        writer = csv.DictWriter(out, fieldnames=list(runs[keys[0]][0]), lineterminator="\n")
        writer.writeheader()
        for key in keys:
            writer.writerows(runs[key])


def histories(files):
    runs = {}
    controls = {}
    for rows in files:
        for r in rows:
            r.setdefault("region", "all")
        key = validate(rows)
        require(key not in runs, key, "duplicate")
        # Identical equilibrium, impulse and time grid within a projection.
        stamp = {k: v for k, v in rows[0].items() if k not in ("weight", "limiter", "region")}
        stamp.update(dt=rows[1]["time"], tick=rows[1]["t_dyn"])
        require(controls.setdefault(key[:2], stamp) == stamp, key, "unmatched initial state")
        runs[key] = rows
    return runs


def spans_for(rows, field, refine=True):
    t = [float(r["turns"]) for r in rows]
    peaks = radial.extrema(t, [float(r[field]) for r in rows], refine)
    spans = radial.amplitudes(peaks)
    return [x for x, _ in peaks], spans


def measure(rows, field, refine=True):
    times, spans = spans_for(rows, field, refine)
    # A completed integration can lose its identifiable breathing oscillation.
    # Keep the actual samples, but do not extrapolate a short transient.
    period = (statistics.mean(b-a for a, b in zip(times, times[2:]))
              if len(times) >= 3 else None)
    report = dict(peaks=len(times), first=spans[0][0] if spans else None,
                  last=spans[-1][0] if spans else None, amp0=spans[0][1] if spans else None,
                  amp1=spans[-1][1] if spans else None, period=period,
                  mid_rate=None, measured=None, rate=None, loss=None)
    if (len(spans) < 3 or not spans[0][0] < .5 < spans[-1][0]
            or float(rows[-1]["radial_ke"]) > float(rows[0]["radial_ke"])):
        return report
    rate = -radial.log_slope(spans)
    middle = [(u, a) for u, a in spans if .1 <= u <= .9]
    interior_rate = -radial.log_slope(middle) if len(middle) >= 2 else None
    report.update(mid_rate=interior_rate, measured=100*(1-spans[-1][1]/spans[0][1]),
                  rate=rate, loss=-100*math.expm1(-rate))
    return report


def summary(rows):
    out = dict(zip(("side", "projection", "weight", "limiter", "region"), identity(rows[0])))
    out.update(steps=len(rows)-1, length=float(rows[-1]["t_dyn"]))
    for k in ("limited", "cuts", "fallbacks", "retries", "shortfalls", "speed_caps",
              "redistributions"):
        out[k] = sum(int(r[k]) for r in rows)
    for k in ("mass_err", "energy_err", "L_err", "escaped", "external"):
        out[k] = max(abs(float(r[k])) for r in rows)
    out.update(peak_radial_ke=max(float(r["radial_ke"]) for r in rows),
               final_radial_ke=float(rows[-1]["radial_ke"]))
    out.update(measure(rows, "drms"))
    out["raw_rate"] = measure(rows, "drms", False)["rate"]
    for k in ("dilation", "center"):
        out[k+"_rate"] = measure(rows, k)["rate"]
    return out


def scales(table):
    """Log-log slope for each family, plus adjacent grid comparisons."""
    for series in sorted({key[1:] for key in table}):
        values = sorted((k[0], row["rate"]) for k, row in table.items() if k[1:] == series
                        and row["rate"] is not None)
        if len(values) < 2 or any(rate <= 0 for _, rate in values):
            continue
        exponent = -radial.log_slope([(math.log(n), rate) for n, rate in values])
        print(series, "gamma exponent", exponent, "adjacent",
              [(a, b, math.log(x/y) / math.log(b/a))
               for (a, x), (b, y) in zip(values, values[1:])])


def check_prefix(path, runs):
    rows = radial.read(path)
    for r in rows:
        r.setdefault("region", "all")
    key = identity(rows[0])
    ref = runs[key]
    require(len(rows) >= 3 and len(rows) <= len(ref), key, "invalid prefix")
    for i, r in enumerate(rows):
        require(r == ref[i], key, i, "changed fields",
                [k for k in ref[i] if r.get(k) != ref[i][k]])
    print(key, len(rows), "rows exactly matched the published control")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("files", type=Path, nargs="*")
    parser.add_argument("--summary", type=Path)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--failed", type=Path, action="append", default=[])
    parser.add_argument("--failed-archive", type=Path)
    parser.add_argument("--prefix", type=Path, action="append", default=[])
    args = parser.parse_intermixed_args()
    files = list(baseline(ROOT.parent / "results/nodal_hermite_radial.csv.gz"))
    for file in args.files:
        files.extend(groups(file))
    runs = histories(files)
    failed = {}
    for path in args.failed:
        for rows in groups(path):
            key = validate(rows, partial=True)
            require(key not in failed and key not in runs, key, "ambiguous failure")
            failed[key] = rows
            print(key, "partial only, last accepted step", rows[-1]["step"],
                  "turns", rows[-1]["turns"])
    if args.failed_archive:
        archive(args.failed_archive, failed)
    for path in args.prefix:
        check_prefix(path, runs)
    if args.archive:
        archive(args.archive, runs)
    table = {key: summary(rows) for key, rows in sorted(runs.items())}
    for key, row in table.items():
        base = table.get((*key[:2], 1., key[3], "all"))
        for field, pct in (("rate", "removed_rate_pct"), ("mid_rate", "mid_removed_rate_pct")):
            row[pct] = (100*(1-row[field]/base[field])
                        if base and base[field] and row[field] is not None else None)
    if args.summary:
        with args.summary.open("w", newline="") as output:
            writer = csv.DictWriter(output, fieldnames=list(next(iter(table.values()))),
                                    lineterminator="\n")
            writer.writeheader()
            writer.writerows(table.values())
    for key, row in table.items():
        print(key, "steps", row["steps"], "peaks", row["peaks"],
              "period", row["period"], "rate", row["rate"], "loss (%)", row["loss"],
              "rate removed (%)", row["removed_rate_pct"], "final radial KE", row["final_radial_ke"])
    scales(table)


if __name__ == "__main__":
    main()
