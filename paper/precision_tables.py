"""Reproduce the isolated gravity and paired CPU tables from archived inputs."""

import csv
from math import isclose, log2, pi, sqrt
from pathlib import Path
from statistics import median

ROOT = Path(__file__).resolve().parent / "studies" / "precision"


def read(name):
    with (ROOT / name).open(newline="") as source:
        return list(csv.DictReader(source))


def gravity():
    rows = read("gravity.csv")
    data = {(r["geometry"], r["profile"], int(r["degree"]), int(r["width"])): r
            for r in rows}
    assert len(data) == len(rows) == 40
    names = {"binary_potential_single": "Single sphere", "binary_potential": "Axial binary",
             "binary_potential_oblique": "Oblique binary", "maclaurin_spheroid": "Oblate spheroid"}
    q16 = []
    print(r"\newcommand{\gravityrows}{%")
    for geom, name in names.items():
        def error(profile, degree, n, field):
            r = data[geom, profile, degree, n]
            assert int(r["auxiliary_width"]) == 2*n and int(r["localities"]) == 1
            assert r["mode"] == "multipole" and r["layout"] == "octree"
            assert r["order"] == "2" and float(r["residual"]) < 1.e-11
            return float(r[field + "_relative_l2"])

        def rate(profile, field, degree=8):
            return log2(error(profile, degree, 64, field)/error(profile, degree, 128, field))

        for f in ("phi", "g"):
            for shape in ("sharp", "smooth"):
                assert all(error(shape, 8, n, f) > error(shape, 8, 2*n, f) for n in (16, 32, 64))
        q16.append(rate("smooth", "g", 16))
        if "binary" in geom:
            assert error("smooth", 8, 128, "phi") > error("sharp", 8, 128, "phi")
        vals = [rate(s, f) for f in ("phi", "g") for s in ("sharp", "smooth")]
        vals += [1000*error(s, 8, 128, "g") for s in ("sharp", "smooth")]
        print(name + " & " + " & ".join(f"{v:.3f}" for v in vals) + r"\\")
    assert [round(x, 3) for x in (min(q16), max(q16))] == [1.994, 2.001]
    mass = 4*pi*(3/8)**3*sqrt(.19)/3
    for width, expected in ((16, .13357), (128, .00233)):
        row = data["maclaurin_spheroid", "smooth", 8, width]
        assert isclose(100*(1-float(row["grid_mass"])/mass), expected, abs_tol=.000005)
    print("}")


def sweeps():
    pairs = {}
    for row in read("sweeps.csv"):
        group = row["kernel"], int(row["iterations"])
        seq = pairs.setdefault(group, [])
        assert int(row["pair"]) == len(seq)
        assert row["first"] == ("after" if len(seq) % 2 else "before")
        seq.append(row)

    def reduce(key, size):
        data = pairs.pop(key)
        assert len(data) == size and len({r["checksum"] for r in data}) == 1
        before = [float(r["before_ns"]) for r in data]
        after = [float(r["after_ns"]) for r in data]
        change = [100*(a/b-1) for b, a in zip(before, after)]
        return median(before), median(after), median(change), sum(x < 0 for x in change)

    print(r"\newcommand{\sweeprows}{%")
    for key, name in [(("slab1", 180000), r"Moving $\M{1}$"),
                      (("slab2", 30000), r"Moving $\M{2}$"),
                      (("slab3", 18000), r"Moving $\M{3}$"),
                      (("fixed", 180000), r"Fixed-density $\M{1}$"),
                      (("emission", 36000), "MCFLD emission"),
                      (("opacity", 14000), "GR opacity"),
                      (("spectral", 8), "GR spectral rate"),
                      (("lepton", 4), "DG lepton step")]:
        b, a, delta, wins = reduce(key, 12)
        print(f"{name} & {b:.3f} & {a:.3f} & $" + f"{delta:+.2f}$ & {wins}/12" + r"\\")
    assert round(reduce(("spectral", 512), 4)[2], 2) == -.88
    assert not pairs
    print("}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions to verify the records.")
    gravity()
    sweeps()
