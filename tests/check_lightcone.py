#!/usr/bin/env python3
"""Check binary sky maps against an independent reconstruction from particle CSVs."""

import argparse
import csv
import itertools
import math
from pathlib import Path
import shlex
import struct
import subprocess
import tempfile


def read_sky(directory, epoch, ranks, nside):
    sky = [0.] * (12 * nside**2)
    for rank in range(ranks):
        raw = (directory / "sky" / f"lc.healpix.{epoch}.{rank}").read_bytes()
        size, first, last = struct.unpack_from("=3i", raw)
        assert size == nside
        assert (first, last) == (0, -1) or 0 <= first <= last < len(sky)
        for i, value in enumerate(struct.unpack(f"={last + 1 - first}f", raw[12:]), first):
            assert math.isfinite(value) and value >= 0
            sky[i] += value
    return sky


def particle_rows(path, cycle):
    with (path / f"dark_matter.{cycle}.csv").open() as source:
        return list(csv.DictReader(source))


def reference(path, steps):
    # c=1, a=.5+.5*t, L=1. Locate crossings by bisection on distance,
    # independent of the quadratic solver and the angular pixel numbering.
    def radius(row):
        return 2 * math.log(1.4 / (1 + float(row["time"])))

    before = particle_rows(path, 0)
    totals = []
    for cycle in range(1, steps + 1):
        after = particle_rows(path, cycle)
        outer, inner = radius(before[0]), radius(after[0])
        total = 0.
        for start, stop in zip(before, after, strict=True):
            delta = [math.remainder(float(stop[k]) - float(start[k]), 1.) for k in "xyz"]
            for shift in itertools.product((-1, 0), repeat=3):
                p = [float(start[k]) + i for k, i in zip("xyz", shift)]

                def distance(f):
                    return math.hypot(*(x + f * d for x, d in zip(p, delta)))

                if distance(0) >= outer or distance(1) < inner:
                    continue
                lo, hi = 0., 1.
                for _ in range(54):
                    mid = (lo + hi) / 2
                    if distance(mid) < outer + mid * (inner - outer):
                        lo = mid
                    else:
                        hi = mid
                total += float(start["mass"]) / distance(hi)**2
        totals.append(total)
        before = after
    assert sum(totals) > 0
    return totals


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("driver", type=Path)
    parser.add_argument("--launcher")
    parser.add_argument("--lpt", action="store_true")
    args = parser.parse_args()
    driver = str(args.driver.resolve())

    with tempfile.TemporaryDirectory(prefix="lightcone_") as tmp:
        def run(name, *extra, distributed=False, fail=False, mode="wave", save=1):
            path = Path(tmp) / name
            path.mkdir()
            cmd = [driver, "--hpx:threads=1", "--hpx:use-process-mask",
                   "--run.problem=dark_matter", f"--run.mode={mode}",
                   "--grid.cellsPerAxis=4", "--initial.particleCount=64",
                   "--output.interval=1", f"--checkpoint.interval={save}"]
            if mode == "wave":
                cmd += ["--grid.boxLength=1", "--grid.scale.initial=.5", "--grid.scale.rate=.5",
                        "--initial.totalMass=.0001", "--run.finalTime=.4"]
            else:
                cmd += ["--grid.boxLength=100", "--lpt.sigma8=0", "--run.finalTime=2"]
            if distributed:
                cmd = shlex.split(args.launcher) + cmd + [
                    "--hpx:localities=2", "--hpx:ini=hpx.parcel.mpi.enable=1",
                    "--amr.distributed=true"]
            result = subprocess.run(cmd + list(extra), cwd=path, stdout=subprocess.PIPE,
                                    stderr=subprocess.STDOUT, text=True, timeout=120)
            if bool(result.returncode) != fail:
                raise RuntimeError(f"{name}: {result.stdout}")
            return path

        enabled = ("--lightcone.enabled=true", "--lightcone.directory=sky")
        settings = (*enabled, "--lightcone.mapSize=8")
        baseline = run("off")
        assert not (baseline / "lightcone").exists()
        full = run("full", *settings)
        steps = len(list(full.glob("dark_matter.*.csv"))) - 1
        assert steps >= 2
        for snapshot in baseline.glob("*.csv"):
            assert snapshot.read_bytes() == (full / snapshot.name).read_bytes()
        totals = reference(full, steps)
        ranks = 2 if args.launcher else 1
        other = run("distributed", *settings, distributed=True) if args.launcher else full
        restart = run("restart", *settings, f"--checkpoint.restart={full / 'dark_matter.1.chk.h5'}",
                      distributed=bool(args.launcher))
        for epoch, expected in enumerate(totals):
            sky = read_sky(full, epoch, 1, 8)
            assert math.isclose(sum(sky), expected, rel_tol=1.e-7), (epoch, sum(sky), expected)
            actual = read_sky(other, epoch, ranks, 8)
            assert all(math.isclose(x, y, rel_tol=2.e-7) for x, y in zip(sky, actual))
            if epoch:
                assert actual == read_sky(restart, epoch, ranks, 8)
        assert not list((restart / "sky").glob("lc.healpix.0.*"))
        assert not list(full.rglob("*.tmp"))
        accumulated = run("accumulated", *settings, save=0)
        assert len(list((accumulated / "sky").iterdir())) == 1
        assert math.isclose(sum(read_sky(accumulated, 0, 1, 8)), sum(totals), rel_tol=1.e-7)
        split = run("split", *settings, "--lightcone.interval=2", save=0)
        for start in range(0, steps, 2):
            assert math.isclose(sum(read_sky(split, start, 1, 8)), sum(totals[start:start + 2]),
                                rel_tol=1.e-7)
        future = run("future", *enabled, "--lightcone.observerTime=3")
        assert not any(read_sky(future, 0, 1, 1))
        silent = run("silent", *enabled, "--output.enabled=false")
        assert not (silent / "sky").exists()
        for name, flag in [("size", "mapSize=3"), ("past", "observerTime=.01"),
                           ("interval", "interval=-1")]:
            bad = run(name, *enabled, "--lightcone." + flag, fail=True)
            assert not (bad / "sky").exists()
        if args.lpt:
            lattice = run("2lpt", *enabled, mode="2lpt")
            files = sorted((lattice / "sky").glob("lc.healpix.*.0"))
            assert files and sum(sum(read_sky(lattice, k, 1, 1)) for k in range(len(files))) > 0
        print(f"Light cone verified over {steps} steps on {ranks} locality/localities")


if __name__ == "__main__":
    main()
