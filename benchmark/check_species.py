#!/usr/bin/env python3
"""Check passive species with python3 benchmark/check_species.py ./build/astrotiger."""

import argparse
import os
from pathlib import Path
import subprocess
import tempfile

import h5py
import numpy as np


def run(driver, directory, *options, reject=None):
    directory.mkdir()
    command = [driver, "--hpx:threads=1", "--hpx:use-process-mask", *options]
    result = subprocess.run(command, cwd=directory, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, text=True, errors="replace",
                            env=dict(os.environ, APEX_DISABLE="1", ASTROTIGER_CUDA="0"))
    if reject:
        if result.returncode > 0 and any("astrotiger: " in line and reject in line
                                         for line in result.stdout.splitlines()):
            return
        raise RuntimeError(f"{directory.name} expected {reject!r}\n{result.stdout[-2000:]}")
    if result.returncode:
        raise RuntimeError(f"{directory.name} exited {result.returncode}\n{result.stdout[-2000:]}")
    paths = sorted(directory.glob("*.chk.h5"), key=lambda path: int(path.name.split(".")[-3]))
    if not paths:
        raise RuntimeError(f"{directory.name} produced no checkpoint\n{result.stdout[-2000:]}")
    return paths


def amr_masses(file, partial):
    # Each row gives the level and half-open bounds of one active leaf patch.
    patches = file["patches"][:]
    if patches[:, 0].max() != 1:
        raise AssertionError("sod_3d did not refine")
    base = int(file.attrs["base_width"])
    masses = np.zeros(len(partial))
    start = 0
    for level, x, y, z, X, Y, Z in patches:
        stop = start + (X - x) * (Y - y) * (Z - z)
        width = base << int(level)
        masses += partial[:, start:stop].sum(axis=1) / width**3
        start = stop
    if start != partial.shape[1]:
        raise AssertionError("Species arrays do not match AMR patch table")
    return masses


def check_masses(path, expected):
    with h5py.File(path, "r") as file:
        rho = file["rho"][0]
        partial = file["species"][:]
        if (file.attrs["species_count"] != len(expected)
                or partial.shape != (len(expected), *rho.shape)):
            raise AssertionError(f"Unexpected species shape {partial.shape} in {path}")
        if not np.isfinite(partial).all() or partial.min() < 0:
            raise AssertionError(f"Invalid species density in {path}")
        np.testing.assert_allclose(partial.sum(axis=0), rho, rtol=2e-13, atol=1e-15,
                                   err_msg=f"local mass in {path}")
        modes = file["species_modes"]
        n = file["rho"].shape[0]
        if (file.attrs["species_mode_count"] != n
                or modes.shape != (len(expected), n - 1, *rho.shape)):
            raise AssertionError(f"Unexpected species_modes shape {modes.shape} in {path}")
        # Higher modes can have either sign, even for nonnegative partial densities.
        for m in range(1, n):
            total = modes[:, m - 1].sum(axis=0)
            np.testing.assert_allclose(total, file["rho"][m], rtol=2e-13, atol=3e-14,
                                       err_msg=f"density mode {m} in {path}", equal_nan=False)
        masses = amr_masses(file, partial) if "patches" in file else partial.mean(axis=(1, 2))
        np.testing.assert_allclose(masses, expected, rtol=2e-12, atol=1e-15,
                                   err_msg=f"global species masses in {path}")
        return partial


def check_snapshot(checkpoint, count):
    path = checkpoint.with_suffix("").with_suffix(".silo")
    with h5py.File(path, "r") as file:
        expected = {f"rho_species_{i}" for i in range(count)}
        actual = {name for name in file if name.startswith("rho_species_")}
        if expected != actual:
            raise AssertionError(f"Unexpected Silo species fields {actual} in {path}")


def check(driver, root):
    run(driver, root / "negative", "--hydro.species=-1", reject="--hydro.species")
    run(driver, root / "gravity", "--run.problem=gravity", "--hydro.species=2",
        reject="hydro.species")
    options = ["--hydro.integrator=rk", "--output.enabled=true", "--output.interval=0",
               "--checkpoint.interval=1"]
    sod = [*options, "--run.problem=sod", "--run.finalTime=0.004"]
    config = root / "species.ini"
    config.write_text("[hydro]\nspecies=3\n", encoding="utf-8")
    uniform = run(driver, root / "uniform", *sod, f"--run.configFile={config}")
    if len(uniform) < 2:
        raise RuntimeError("The uniform run must have an intermediate restart point")
    # Each outer third spans 1/4 of density 1 and 1/12 of density 1/8.
    expected = [25 / 96, 1 / 24, 25 / 96]
    first = check_masses(uniform[0], expected)
    last = check_masses(uniform[-1], expected)
    check_snapshot(uniform[-1], 3)
    if np.max(np.abs(first - last)) < 1e-6:
        raise AssertionError("Partial densities did not evolve")

    restart = f"--checkpoint.restart={uniform[-2]}"
    run(driver, root / "mismatch", *sod, "--hydro.species=2", restart,
        reject="Incompatible species_count")
    resumed = run(driver, root / "resumed", *sod, "--hydro.species=3", restart)
    default = run(driver, root / "default", *sod)
    check_snapshot(default[-1], 0)

    with h5py.File(uniform[-1], "r") as full, h5py.File(resumed[-1], "r") as replay, \
            h5py.File(default[-1], "r") as original:
        if replay.attrs["cycle"] != full.attrs["cycle"] or set(replay) != set(full):
            raise AssertionError("Restart changed cycle or checkpoint fields")
        for name in full:
            np.testing.assert_array_equal(full[name][:], replay[name][:], err_msg=f"restart {name}")
        if set(original) != {"rho", "s_x", "s_y", "eg", "tau"}:
            raise AssertionError("Unexpected fields with species disabled")
        for name in original:
            np.testing.assert_array_equal(full[name][:], original[name][:], err_msg=f"hydro {name}")

    volume = run(driver, root / "amr", *options, "--run.problem=sod_3d", "--hydro.species=4",
                 "--grid.cellsPerAxis=8", "--amr.levels=1", "--amr.regridInterval=1",
                 "--run.finalTime=0.0001")
    # Four stripes put composition jumps on the two moving Sod interfaces.
    partial = check_masses(volume[-1], [1 / 4, 1 / 32, 1 / 32, 1 / 4])
    check_snapshot(volume[-1], 4)
    if not np.any((partial > 1e-10).sum(axis=0) > 1):
        raise AssertionError("No mass crossed a species interface on the refined grid")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("driver", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="astrotiger_species_") as temp:
        check(args.driver.resolve(), Path(temp).resolve())
