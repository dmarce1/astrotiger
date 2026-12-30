"""Require exact coverage, placement and numerical checks before reporting."""
import csv
import math
from pathlib import Path
from statistics import median
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "qb_mg_worker_profile"))
from reduce import FIELDS, check_mask, ensure

layouts = [(256, 32, 1), (256, 32, 2), (256, 32, 4), (256, 64, 2),
           (256, 64, 4), (256, 128, 2), (128, 32, 4), (128, 64, 4)]
families = {"periodic": ["wave", "axial", "oblique", "mixed"],
            "isolated": ["sphere", "core", "offset", "binary"]}
checks = ["control", "weighted", "faces", "deferred", "wide", "combined"]


def summarize(raw, dest, earlier=None):
    rows, signatures, norms = [], {}, {}
    # An interrupted reverse run contributes no rows. If a previous allocation
    # is supplied, also validate the five complete pairs from that allocation.
    passes = ("main", "reverse", "parts") if earlier is None else ("main", "earlier")
    for order in passes:
        parts = order == "parts"
        for n, sites, workers in (layouts[:5] if order == "earlier" else layouts):
            if parts and workers != 4 and sites != 128:
                continue
            for binary in (["weighted"] if parts else ["original", "weighted"]):
                run = "main" if order == "earlier" else order
                folder = earlier if order == "earlier" else raw
                stem = folder / f"{run}_{n}_{sites}_{workers}_{binary}"
                check_mask(stem.with_suffix(".err"), 4, sites, workers)
                methods = checks if parts else (["original", "fft4"] if binary == "original"
                                                else ["combined"])
                expected = {(bc, f, m) for bc, names in families.items()
                            for f in (names[:1] if parts else names) for m in methods}
                expected.update((bc, names[0], "prime") for bc, names in families.items())
                verified = False
                with stem.with_suffix(".csv").open() as stream:
                    for r in csv.reader(stream):
                        if r == ["QB_VERIFIED"]:
                            ensure(not verified, stem)
                            verified = True
                        if not r or r[0] != "QB":
                            continue
                        ensure(not verified and len(r) == 23, r)
                        ensure(list(map(int, r[1:4])) == [4, sites, n], r)
                        bc = r[4]
                        f, method = r[5].split("_")
                        fft = method == "fft4"
                        ensure((bc, f, method) in expected and int(r[6]) == (0 if fft else 16), r)
                        expected.remove((bc, f, method))
                        values = list(map(float, r[7:-1]))
                        ensure(all(math.isfinite(x) and x >= 0 for x in values), r)
                        solve, force = median(values[2:5]), median(values[6:9])
                        ensure(0 < solve <= force, r)
                        ensure(float(r[19]) <= 1.e-11 and (int(r[18]) == 0) == fft, r)
                        key = (n, sites, f, "base" if method in ("control", "prime", "original")
                               else "fft" if fft else "weighted")
                        if not fft:
                            digest = r[16:20] + r[22:]
                            ensure(signatures.setdefault(key, digest) == digest, (key, r))
                        norm = tuple(map(float, r[16:18]))
                        ref = norms.setdefault((n, f, fft), norm)
                        ensure(all(math.isclose(x, y, abs_tol=1.e-9, rel_tol=1.e-7)
                                   for x, y in zip(ref, norm)), (ref, norm, r))
                        if method != "prime":
                            rows.append([order, n, sites, workers, bc, f, method] +
                                        r[7:] + [solve, force])
                ensure(verified and not expected, (stem, expected))
    with dest.open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["pass", "n", "sites", "workers", "bc", "source", "method"] +
                        FIELDS + ["solve_ms", "force_ms"])
        writer.writerows(rows)
    print("Verified", len(rows), "rows,", len(signatures), "partition and method signatures")


if __name__ == "__main__":
    summarize(*(Path(x) for x in sys.argv[1:]))
