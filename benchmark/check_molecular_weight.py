#!/usr/bin/env python3
"""Check evolved molecular weights with an AstroTiger build that enables Helmholtz."""

import argparse
from pathlib import Path
import shlex
import tempfile

import h5py
import numpy as np

from check_species import check_masses, run


FIELD = "mean_molecular_weight"
# The two Sod fronts coincide with stripe boundaries at x = 1/4 and 3/4.
COMPOSITION = "--hydro.composition=H2,He-4,H+,{{0.5,H-1},{0.5,He-4}}"


def quadvar(group):
    # Resolve the Silo quadvar's data reference, independent of dataset numbering.
    metadata = group[FIELD].attrs["silo"]
    key = next(name for name in metadata.dtype.names if name.startswith("value"))
    path = np.asarray(metadata[key]).reshape(-1)[0].decode("ascii")
    return group[path][:].ravel()


def check_weight(checkpoint, helmholtz):
    # Number of particles per mass in u. H+ contributes one free electron.
    # Full ionization dissociates H2 and strips both electrons from each He.
    hydrogen, protium = 1.008, 1.00782503223
    if helmholtz:
        counts = [4 / (2 * hydrogen), 3 / 4, 2 / hydrogen, 0.5 * (2 / protium + 3 / 4)]
    else:
        counts = [1 / (2 * hydrogen), 1 / 4, 2 / hydrogen, 0.5 * (1 / protium + 1 / 4)]
    # The periodic Sod initial condition has density 1 on the outer
    # stripes and 1/8 on the inner stripes. Check all higher density modes too.
    check_masses(checkpoint, [0.25, 0.03125, 0.03125, 0.25])
    snapshot = checkpoint.with_suffix("").with_suffix(".silo")
    with h5py.File(checkpoint, "r") as state, h5py.File(snapshot, "r") as silo:
        rho = state["rho"][0].ravel()
        partial = state["species"][:].reshape(len(counts), -1)
        if not np.any((partial > 1e-10 * rho).sum(axis=0) > 1):
            raise AssertionError(f"No species mixing in {checkpoint}")
        expected = rho / (counts @ partial)
        if helmholtz:
            assert state.attrs["helmholtz_abar"] == state.attrs["helmholtz_zbar"] == 0
        if FIELD not in silo:
            raise AssertionError(f"No {FIELD} in {snapshot}")
        if "patches" in state:
            if state["patches"][:, 0].max() != 1:
                raise AssertionError(f"No refined patches in {checkpoint}")
            actual = np.concatenate([quadvar(silo[f"patch{i}"]) for i in range(len(state["patches"]))])
        else:
            actual = quadvar(silo)
        np.testing.assert_allclose(actual, expected, rtol=2e-12, equal_nan=False,
                                   err_msg=str(snapshot))


def check(driver, root):
    fixed = ["--hydro.abar=4", "--hydro.zbar=2"]
    run(driver, root / "units", "--hydro.composition=H2", "--hydro.velocityUnit=-1",
        reject="hydro.velocityUnit")
    for problem, mesh in (("sod", []), ("sod_3d", ["--grid.cellsPerAxis=8", "--amr.levels=1"])):
        for eos in ("ideal", "helmholtz"):
            base = root / f"{problem}_{eos}"
            base.mkdir()
            common = [f"--run.problem={problem}", *mesh, f"--hydro.eos={eos}",
                      "--hydro.integrator=rk", "--output.interval=0", "--checkpoint.interval=1"]
            start = [*common, "--run.finalTime=.0001"]
            saved = run(driver, base / "start", *start, COMPOSITION)[-1]
            check_weight(saved, eos == "helmholtz")
            resume = [*common, COMPOSITION, f"--checkpoint.restart={saved}", "--run.finalTime=.0002"]
            resumed = run(driver, base / "restart", *resume)[-1]
            check_weight(resumed, eos == "helmholtz")
            if eos == "ideal":
                control = run(driver, base / "anonymous", *start, "--hydro.species=4")[-1]
                with h5py.File(saved, "r") as local, h5py.File(control, "r") as anonymous:
                    for field in ("rho", "eg", "s_x", "species"):
                        np.testing.assert_array_equal(local[field][:], anonymous[field][:],
                                                      err_msg=field)
            else:
                run(driver, base / "fixed_restart", *resume, *fixed, reject="helmholtz_abar")
                if problem == "sod":
                    control = run(driver, base / "fixed", *start, COMPOSITION, *fixed)[-1]
                    with h5py.File(saved, "r") as local, h5py.File(control, "r") as constant:
                        if np.allclose(local["eg"][0], constant["eg"][0]):
                            raise AssertionError("Local composition did not change Helmholtz energy")


def check_distributed(args, root):
    from check_hpx_patches import traffic
    from check_species_hpx import checkpoints, compare, hpx_command
    from check_species_hpx import run as run_hpx

    for labels, masses in (("H2", [9 / 16]), ("H,He,H2,HD", [1 / 4, 1 / 32, 1 / 32, 1 / 4])):
        options = ["--run.problem=sod", "--hydro.eos=helmholtz", "--hydro.integrator=rk",
                   f"--hydro.composition={labels}", "--grid.cellsPerAxis=28", "--amr.blockSize=4",
                   "--amr.layout=octree", "--amr.levels=1", "--amr.subcycle=true",
                   "--run.finalTime=.0001", "--output.interval=0", "--checkpoint.interval=1"]
        reference = run(args.driver, root / f"serial{len(masses)}", "--amr.parallel=false",
                        *options)[-1]
        parallel = root / f"parallel{len(masses)}"
        output = run_hpx([*hpx_command(args), "--hpx:use-process-mask", "--amr.parallel=true",
                          "--amr.distributed=true", *options], parallel)
        counters = traffic(output, args.localities, "helmholtz")
        files = checkpoints(parallel)
        compare(reference, files[max(files)], masses, cuda=False, idle=False)
        print(f"{labels} matched on {args.localities} HPX localities, "
              f"halo_bytes={counters['halo_bytes']} halo_buffers={counters['halo_buffers']}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("driver", type=Path)
    parser.add_argument("--launcher", type=shlex.split, help="also compare two HPX localities")
    parser.set_defaults(localities=2, distributed_threads=1)
    args = parser.parse_args()
    args.driver = args.driver.resolve()
    with tempfile.TemporaryDirectory(prefix="astrotiger_mu_") as temp:
        root = Path(temp).resolve()
        check(args.driver, root)
        if args.launcher:
            check_distributed(args, root)
