"""Compare native gray and multigroup FLD leaves, checkpoint resumes and remote work."""
import argparse
import csv
import math
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import tempfile


def require(ok, context):
    if not ok:
        raise AssertionError(context)


def command(driver, sites, launcher):
    cmd = [driver, "--hpx:threads=1"]
    if sites > 1:
        if any(Path(word).name == "hpxrun.py" for word in launcher):
            cmd = [*launcher, "-l", str(sites), "-t", "1", "--", driver]
        else:
            cmd = [*launcher, driver, f"--hpx:localities={sites}", "--hpx:threads=1",
                   "--hpx:ini=hpx.parcel.mpi.enable=1"]
    return [*cmd, "--hpx:use-process-mask"]


def profile(path, groups):
    cells = {}
    with path.open() as stream:
        rows = csv.DictReader(stream)
        names = [f"E_g{i}" for i in range(groups)]
        require(rows.fieldnames == ["x", "y", "z", "E", "gas_energy", *names, "level", "dx"], path)
        for row in rows:
            pos = tuple(float(row[x]) for x in ("x", "y", "z", "level", "dx"))
            e, heat = float(row["E"]), float(row["gas_energy"])
            bands = tuple(float(row[key]) for key in names)
            require(pos not in cells and all(v >= 0 for v in bands) and
                    math.isclose(e, math.fsum(bands), rel_tol=1.e-15) and
                    0 <= e < math.inf and 0 < heat < math.inf and
                    pos[-1] == 1 / (8 * 2 ** int(pos[3])), row)
            cells[pos] = (e, heat, *bands)
    require(math.isclose(math.fsum(p[-1] ** 3 for p in cells), 1., rel_tol=1.e-13), path)
    return cells


def compare(expected, actual, label):
    a, x = expected
    b, y = actual
    require(a["steps"] == b["steps"] and a["layout_changes"] == b["layout_changes"]
            and x.keys() == y.keys(), (label, a, b))
    worst = 0.
    for key, values in x.items():
        for u, v in zip(values, y[key]):
            require(math.isclose(u, v, rel_tol=5.e-10, abs_tol=1.e-16), (label, key, u, v))
            worst = max(worst, abs(u - v))
    print(label, "steps", b["steps"], "changes", b["layout_changes"], "cells", len(y),
          "max_abs", worst, "drift", b["energy_error"], "remote", b.get("remote_updates"),
          "migration", b.get("migration_bytes"), "io", b.get("io_bytes"))


def verify(args, work):
    launch = {1: [], 2: args.launcher}
    if args.three:
        launch[3] = args.three
    base = {"run.problem": "fld", "grid.cellsPerAxis": 8, "amr.levels": 1,
                 "amr.layout": "octree", "amr.blockSize": 2, "amr.threshold": .15,
                 "amr.regridInterval": 1, "run.finalTime": .16, "output.enabled": "true",
                 "checkpoint.interval": 1, "radiation.absorption": 0, "radiation.scattering": 0}
    medium = {**base, "run.problem": "radiation_fld", "amr.layout": "patch",
              "radiation.absorption": 10, "radiation.scattering": 30, "radiation.clightRsla": 2,
              "amr.regridInterval": 2, "run.finalTime": .19}

    del medium["amr.blockSize"]  # This option is specific to the octree layout.

    if args.groups:
        base["radiation.groupEdges"] = "2,5"
        medium.update({"radiation.groupEdges": "1,3,6", "radiation.absorption": "10,10,0,3",
                       "radiation.scattering": "0,5,30,12"})

    option = "radiation.fldPointwiseTarget"

    def run(name, sites, settings, *, serial=False, old=False, failure=None, collide=False, ini=False):
        folder = work / name
        folder.mkdir()
        params = settings.copy()
        if old and args.groups:
            params.pop("run.mode", None)
        if not serial:
            params["amr.distributed"] = "true"
            params.setdefault("amr.batchCycles", 1)
        target = params.get(option)
        if ini:
            (folder / "target.ini").write_text(f"[radiation]\nfldPointwiseTarget={params.pop(option)}\n")
            params["run.configFile"] = "target.ini"
        driver = args.reference if old else args.driver
        cmd = command(driver, sites, launch[sites]) + [f"--{k}={v}" for k, v in params.items()]
        env = dict(os.environ, APEX_DISABLE="1", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
                   OCTOII_TEST_SITES=str(sites), OCTOII_CUDA="0", CUDA_VISIBLE_DEVICES="")
        tmp = folder / "radiation_fld.csv.tmp"
        if collide:
            tmp.write_text("keep")
        result = subprocess.run(cmd, cwd=folder, env=env, text=True, stdout=subprocess.PIPE,
                                stderr=subprocess.STDOUT, timeout=75)
        (folder / "run.log").write_text(result.stdout)
        path = folder / "radiation_fld.csv"
        if failure is not None:
            require(result.returncode != 0 and failure in result.stdout and not path.exists(),
                    (name, result.stdout))
            if collide:
                require(tmp.read_text() == "keep", "overwrote unowned temporary")
            print(name, "rejected")
            return
        require(result.returncode == 0, (name, result.stdout))
        r = dict(re.findall(r"(\w+)=([^\s]+)", result.stdout))
        groups = params["radiation.groupEdges"].count(",") + 2 if args.groups else 1
        require(int(r["radiation_groups"]) == groups and 0 <= float(r["residual"]) <= 1.e-11
                and 0 <= float(r["energy_error"]) <= 1.e-10, r)
        fields = {"pointwise_estimate", "peak_contrast", "min_solver_tolerance"}
        if target is None:
            require(not (fields | {"pointwise_target"}) & r.keys(), r)
        else:
            require(float(r["pointwise_target"]) == target, r)
            if int(r["steps"]) > int(r["start_step"]):
                require(0 <= float(r["pointwise_estimate"]) <= target and float(r["peak_contrast"]) >= 1
                        and 0 < float(r["min_solver_tolerance"]) <= 1.e-11, r)
            else:
                require(not fields & r.keys(), r)
        if args.groups and not old:
            require(r["fld_boundary"] == params.get("run.mode", "periodic") and
                    r["fld_backend"] == "resident_multigroup" and
                    int(r["io_peak_values"]) <= 256 * (groups + 1), r)
        if not serial and not old:
            require((args.groups or r["fld_backend"] == "resident_gray") and int(r["localities"]) == sites and
                    int(r["peak_rows"]) <= 4096 and int(r["io_peak_rows"]) <= 256, r)
            for field in ("remote_updates", "halo_bytes", "halo_buffers", "transfer_bytes", "transfer_buffers"):
                require((int(r[field]) > 0) == (sites > 1), (name, r))
            if "checkpoint.restart" in params:
                require(int(r["start_step"]) == 1, r)
            if sites > 1 and params["radiation.absorption"]:
                require(int(r["remote_solves"]) > 0, r)
        if params["output.enabled"] == "false":
            require(not path.exists() and not list(folder.glob("*.h5")) and not int(r["io_bytes"])
                    and not int(r["io_peak_rows"]), r)
            return
        require(not tmp.exists(), name)
        cells = profile(path, groups)
        require(int(r["cells"]) == len(cells), r)
        if not serial and not old:
            require(int(r["io_peak_rows"]) == 256 and (int(r["io_bytes"]) > 0) == (sites > 1), r)
            final = folder / f"radiation_fld.{r['steps']}.chk.h5"
            require(final.exists() == bool(params["checkpoint.interval"]), name)
        return r, cells

    cases = [("coarsen", base), ("absorb", medium)]
    if args.groups:
        cases += [(name + "_walls", {**s, "run.mode": "reflecting"}) for name, s in cases]
        target = 5.e-10
        measured = []
        for wall in ("periodic", "reflecting"):
            measured.append(("measured_" + wall, {**medium, "run.mode": wall, option: target}))
            measured.append(("coarsen_" + wall, {**base, "run.mode": wall, option: target}))
        cases = measured + cases
    periodic_faces = None
    for label, settings in cases:
        serial = run(label + "_serial", 1, settings, serial=True)
        two = run(label + "_two", 2, settings)
        compare(serial, two, label + "_two")
        if label.startswith("coarsen"):
            # Symmetric coarsening keeps the two equal Morton halves intact.
            require(int(two[0]["layout_changes"]) and int(two[0]["face_bytes"]), two[0])
        if args.groups:
            if label == "coarsen":
                periodic_faces = int(two[0]["face_bytes"])
            elif label == "coarsen_walls":
                # With two Morton halves the wrapped plane is an extra
                # remote interface. The pulse itself is mirror symmetric.
                require(0 < int(two[0]["face_bytes"]) < periodic_faces, two[0])
            elif not label.startswith("coarsen"):
                require(any(heat != .01 for _, heat, *_ in two[1].values()), "no heat exchange")
        if args.reference and "run.mode" not in settings:
            prior = run(label + "_old", 1 if args.groups else 2, settings, old=True, serial=args.groups)
            compare(prior, two, label + "_legacy")
        file = work / (label + "_two") / "radiation_fld.1.chk.h5"
        require(file.is_file(), file)
        for n in launch:
            control = two if n == 2 else run(f"{label}_full_{n}", n, settings)
            compare(serial, control, f"{label}_full_{n}")
            if option in settings:
                r = control[0]
                require(float(r["pointwise_estimate"]) > 0 and float(r["min_solver_tolerance"]) < 1.e-11, r)
            if label.startswith("coarsen") and n == 3:
                require(int(control[0]["migration_bytes"]) and int(control[0]["migration_buffers"]), control[0])
            resumed = settings.copy()
            if args.groups:
                resumed.setdefault("run.mode", "periodic")
            resume = run(f"{label}_resume_{n}", n, {**resumed, "checkpoint.restart": file,
                                                    "checkpoint.interval": 0, "amr.batchCycles": 0})
            compare(control, resume, f"{label}_resume_{n}")
            if n == 2:
                require(control[1] == resume[1], "same-owner resume changed values")

    if args.groups:
        for wall in ("periodic", "reflecting"):
            prefix = "measured_" + wall
            settings = {**medium, "run.mode": wall, option: target}
            source = work / (prefix + "_two") / "radiation_fld.1.chk.h5"
            restart = {**medium, "run.mode": wall, "checkpoint.restart": source}
            mismatch = "pointwise_relative" if wall == "reflecting" else "octoII_group_fld"
            run(prefix + "_changed", len(launch), {**restart, option: target / 2}, failure="pointwise_relative")
            run(prefix + "_missing", 2, restart, failure=mismatch)
            prior = "absorb_walls_two" if wall == "reflecting" else "absorb_two"
            run(prefix + "_added", 1, {**settings, "checkpoint.restart": work / prior / source.name},
                failure=mismatch)

        # Two clipped steps. Reconstruct the second solve's global contrast
        # and smallest cell volume directly from the first step's CSV.
        short = {**medium, "run.finalTime": .001, option: target}
        _, initial = run("short", 2, short)
        saved = {**short, "checkpoint.restart": work / "short" / "radiation_fld.1.chk.h5"}
        run("no_steps", 1, {**saved, "checkpoint.interval": 0})
        r, _ = run("one_step", len(launch), {**saved, "run.finalTime": .002})
        require(int(r["steps"]) == 2, r)
        contrast = max(max(v[2:]) for v in initial.values()) / min(min(v[2:]) for v in initial.values())
        bound = target * min(p[-1] for p in initial) ** 1.5 / contrast
        require(math.isclose(float(r["peak_contrast"]), contrast, rel_tol=1.e-14) and
                math.isclose(float(r["min_solver_tolerance"]), bound, rel_tol=1.e-14), r)
        loose = run("loose", 1, {**medium, option: 1.e-5}, ini=True)
        require(float(loose[0]["min_solver_tolerance"]) == 1.e-11 and
                loose[1] == profile(work / "absorb_full_1" / "radiation_fld.csv", 4), loose[0])
        run("precision", 2, {**medium, option: 1.e-20}, failure="below working precision")
        for invalid in (0, -1, 1, "nan", "inf"):
            run(f"invalid_{invalid}", 1, {**medium, option: invalid}, failure=option)
        run("uniform_target", 1, {**medium, "amr.levels": 0, option: target}, serial=True, failure=option)
        run("other_target", 1, {"run.problem": "sod", option: target}, serial=True, failure=option)
    else:
        run("gray_target", 1, {**base, option: 5.e-10}, failure=option)

    run("no_files", 2, {**base, "output.enabled": "false"})
    run("occupied", 2, {**base, "checkpoint.interval": 0}, failure="FLD profile", collide=True)
    if args.groups:
        run("wrong_wall", 2, {**medium, "checkpoint.restart": file}, failure="octoII_group_fld")
        medium["run.mode"] = "reflecting"
        # Preserve every extinction, change the first band's thermal coupling.
        run("wrong_medium", 2, {**medium, "checkpoint.restart": file,
            "radiation.absorption": "9,10,0,3", "radiation.scattering": "1,5,30,12"},
            failure="different frequency group")
        run("missing_distribution", 2, base, serial=True, failure="requires amr.distributed")
    else:
        run("wrong_medium", 2, {**medium, "checkpoint.restart": file, "radiation.absorption": 2},
            failure="absorption")
    run("wrong_schedule", 2, {**medium, "checkpoint.restart": file, "amr.regridInterval": 3},
        failure="regrid_interval")
    damaged = work / "damaged.chk.h5"
    shutil.copyfile(file, damaged)
    with damaged.open("r+b") as raw:
        raw.truncate(damaged.stat().st_size - 8)
    run("short_read", 2, {**medium, "checkpoint.restart": damaged}, failure="HDF5")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("driver", type=Path)
    p.add_argument("--launcher", required=True, type=shlex.split)
    p.add_argument("--three", type=shlex.split)
    p.add_argument("--reference", type=Path)
    p.add_argument("--work", type=Path)
    p.add_argument("--groups", action="store_true")
    args = p.parse_args()
    args.driver = args.driver.resolve()
    if args.reference:
        args.reference = args.reference.resolve()
    if args.work:
        args.work.mkdir(parents=True, exist_ok=True)
        verify(args, args.work.resolve())
    else:
        with tempfile.TemporaryDirectory() as d:
            verify(args, Path(d).resolve())


if __name__ == "__main__":
    main()
