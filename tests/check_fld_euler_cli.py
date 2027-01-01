"""Exercise the production driver, including restart at a real interior step."""
import argparse
import json
import math
import os
from pathlib import Path
import shlex
import subprocess
import tempfile


def check(condition, message):
    if not condition:
        raise RuntimeError(message)


def main(root):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("driver", type=Path)
    parser.add_argument("--compare", type=Path)
    parser.add_argument("--launcher", type=shlex.split, default=[])
    parser.add_argument("--apex", action="store_true")
    args = parser.parse_args()
    driver = args.driver.resolve()
    compare = args.compare.resolve() if args.compare else driver.with_name("compare_fld_euler")
    env = dict(os.environ, OCTOII_CUDA="0", APEX_DISABLE="1", APEX_ENABLE_CUDA="0",
               OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    local = [driver, "--hpx:threads=1"]
    if any(Path(word).name == "hpxrun.py" for word in args.launcher):
        pair = [*args.launcher, "-l", "2", "-t", "1", "--", driver]
    else:
        pair = [*args.launcher, driver, "--hpx:threads=1", "--hpx:localities=2",
                "--hpx:ini=hpx.parcel.mpi.enable=1"]
    stop = .16
    adaptive = ["--amr.levels=1", "--amr.layout=octree", "--amr.blockSize=2",
                "--amr.threshold=0.14", "--amr.regridInterval=2"]
    uniform = ["--run.mode=tube", "--radiation.absorption=0", "--radiation.scattering=200"]
    common = ["--hpx:use-process-mask", "--hpx:bind=none", "--run.problem=fld_euler",
              "--grid.cellsPerAxis=8", f"--run.finalTime={stop}", "--checkpoint.interval=1"]

    def run(label, options, two=False, resume=None, reject=None, profile=False):
        directory = root / label
        directory.mkdir()
        flags = [*(pair if two else local), *common, *options]
        if two:
            flags.append("--amr.distributed=true")
        if resume:
            flags.append("--checkpoint.restart=" + str(resume))
        settings = env
        if profile:
            settings = dict(env, APEX_DISABLE="0", APEX_SUSPEND="0", APEX_SCREEN_OUTPUT="1",
                            APEX_TRACK_CPU_MEMORY="0", APEX_CSV_OUTPUT="0")
        result = subprocess.run(flags, cwd=directory, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                env=settings, text=True, errors="replace", timeout=90)
        out = result.stdout
        rows = [line for line in out.splitlines() if line.startswith("fld_backend=euler_gray ")]
        if reject:
            check(result.returncode == 1 and reject in out and not rows and not any(directory.glob("*.h5*")),
                  f"{label} invalid rejection\n{out[-2000:]}")
            return
        check(result.returncode == 0 and len(rows) == 1, f"{label} failed\n{out[-2500:]}")
        if profile:
            check("octoII.actions.fld_euler.us" in out, f"missing remote APEX label\n{out[-2500:]}")
        fields = dict(part.split("=", 1) for part in rows[0].split())
        steps = int(fields["steps"])
        start = int(fields["start_step"])
        check(start == int(bool(resume)) and steps > 1 and float(fields["time"]) == stop and
              float(fields["fu_shu_threshold"]) == (0 if "--hydro.fuShuThreshold=0" in options else .15) and
              int(fields["localities"]) == (2 if two else 1) and int(fields["local_updates"]) > 0 and
              (int(fields["remote_updates"]) > 0) == two and
              math.isfinite(float(fields["residual"])) and float(fields["residual"]) <= 1.e-10,
              f"{label} bad solver report {fields}")
        expected = {f"fld_euler.{i}.chk.h5" for i in range(start + 1, steps + 1)}
        if not resume:
            expected.add("fld_euler.0.h5")
        check({p.name for p in directory.glob("fld_euler.*")} == expected, f"{label} bad output cadence")
        return directory / f"fld_euler.{steps}.chk.h5", fields

    def compare_fields(initial, reference, result, mixed=False):
        extra = ["--mixed"] if mixed else []
        check_result = subprocess.run([compare, initial, reference, result, *extra], env=env, text=True,
                                      stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=30)
        check(check_result.returncode == 0, f"field check failed for {result}\n{check_result.stdout}")
        return json.loads(check_result.stdout)

    # The default pulse can retain its entire initial footprint. Strong
    # absorption also exercises conservative remapping after a restart.
    default, _ = run("default", adaptive)
    compare_fields(default.parent / "fld_euler.0.h5", default, default, mixed=True)
    adaptive.append("--radiation.absorption=400")
    final, serial = run("serial", adaptive)
    initial = final.parent / "fld_euler.0.h5"
    restart = final.parent / "fld_euler.1.chk.h5"
    resumed, _ = run("continued", adaptive, resume=restart)
    summary = compare_fields(initial, final, resumed, mixed=True)
    # An explicit zero still requests the all-cell moment limiter. It
    # can amplify roundoff under repartitioning, so check same-cut replay.
    always = [*adaptive, "--hydro.fuShuThreshold=0"]
    limited, _ = run("always_limit", always)
    again, _ = run("always_continued", always, resume=limited.parent / "fld_euler.1.chk.h5")
    compare_fields(limited.parent / "fld_euler.0.h5", limited, again, mixed=True)
    tube, _ = run("tube", uniform)
    compare_fields(tube.parent / "fld_euler.0.h5", tube, tube)
    check(int(serial["regrids"]) > 0, f"no adaptive mesh change {serial}")
    patch, _ = run("patch", ["--amr.levels=1", "--amr.subcycle=false",
                              "--amr.layout=patch", "--amr.regridInterval=0"])
    compare_fields(patch.parent / "fld_euler.0.h5", patch, patch)
    run("wrong_medium", [*adaptive, "--radiation.scattering=60"], resume=restart,
        reject="Incompatible fld_euler checkpoint")
    run("grouped", ["--radiation.groupEdges=2"], reject="requires gray radiation")
    run("rsla", ["--radiation.clightRsla=2"], reject="full-speed gray FLD")
    run("zero_opacity", ["--radiation.absorption=0", "--radiation.scattering=0"],
        reject="requires positive finite extinction")
    report = serial
    if args.launcher:
        both, report = run("two", adaptive, two=True, profile=args.apex)
        from_pair, _ = run("pair_to_one", adaptive, resume=both.parent / "fld_euler.1.chk.h5")
        from_serial, _ = run("one_to_pair", adaptive, two=True, resume=restart)
        tube_resume, _ = run("split_cube", uniform, two=True, resume=tube.parent / "fld_euler.1.chk.h5")
        compare_fields(tube.parent / "fld_euler.0.h5", tube, tube_resume)
        for result in (both, from_pair, from_serial):
            stats = compare_fields(initial, final, result)
            for key in stats:
                summary[key] = max(summary[key], stats[key])
    print(json.dumps(dict(localities=int(report["localities"]), steps=int(report["steps"]),
                          remote_updates=int(report["remote_updates"]), regrids=int(report["regrids"]),
                          **summary)))


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(prefix="octoII-fld-euler-") as folder:
        main(Path(folder))
