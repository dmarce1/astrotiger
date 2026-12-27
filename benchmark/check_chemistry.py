#!/usr/bin/env python3
"""Check CLI/INI chemistry, Silo and checkpoint identity on uniform and AMR runs."""

import argparse
from pathlib import Path
import tempfile

import h5py
import numpy as np

from check_species import check_snapshot, run


def check(driver, root):
    config = root / "chemistry.ini"
    config.write_text("[hydro]\ncomposition={{0.25,Helium},{0.75,H}}, H2, HD\n", encoding="ascii")
    expected = b"{{0.75,H},{0.25,He}},H2,HD"
    from_file = f"--run.configFile={config}"
    composition = "--hydro.composition=" + expected.decode("ascii")
    for count in (0, 1, 4):
        run(driver, root / f"count{count}", from_file, f"--hydro.species={count}",
            reject="hydro.composition")
    run(driver, root / "unknown", "--hydro.composition=H,Xx", reject="hydro.composition")
    run(driver, root / "unsupported", "--run.problem=gravity", composition, reject="hydro.species")
    for problem, mesh in (("sod", []), ("sod_3d", ["--grid.cellsPerAxis=8", "--amr.levels=1"])):
        base = root / problem
        base.mkdir()
        common = [f"--run.problem={problem}", *mesh, "--output.interval=0",
                  "--checkpoint.interval=1"]
        initial = [*common, "--run.finalTime=.001"]
        saved = run(driver, base / "start", *initial, from_file)[-1]
        anonymous = run(driver, base / "anonymous", *initial, "--hydro.species=3")[-1]
        check_snapshot(saved, 3)
        with h5py.File(saved, "r") as file, h5py.File(anonymous, "r") as reference:
            if file.attrs["species_count"] != 3 or set(file) != set(reference) | {"species_composition"}:
                raise AssertionError(f"Unexpected fields in {saved}")
            if file["species_composition"][:].tobytes() != expected:
                raise AssertionError(f"Wrong chemical identities in {saved}")
            for field in reference:
                np.testing.assert_array_equal(file[field][:], reference[field][:], err_msg=field)
        snapshot = saved.with_suffix("").with_suffix(".silo")
        with h5py.File(snapshot, "r") as file:
            if file["species_composition"][:].tobytes().rstrip(b"\0") != expected:
                raise AssertionError(f"Wrong chemical identities in {snapshot}")

        resume = [*common, "--run.finalTime=.002", f"--checkpoint.restart={saved}"]
        run(driver, base / "restart", *resume, composition, "--hydro.species=3")
        run(driver, base / "missing", *resume, "--hydro.species=3", reject="species_composition")
        run(driver, base / "reordered", *resume, from_file,
            "--hydro.composition={{0.75,H},{0.25,He}},HD,H2", reject="species_composition")
        run(driver, base / "altered", *resume,
            "--hydro.composition={{0.25,H},{0.75,He}},H2,HD", reject="species_composition")
        run(driver, base / "unlabelled", *common, "--run.finalTime=.002",
            f"--checkpoint.restart={anonymous}", composition, reject="species_composition")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("driver", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="astrotiger_chemistry_") as temp:
        check(args.driver.resolve(), Path(temp).resolve())
