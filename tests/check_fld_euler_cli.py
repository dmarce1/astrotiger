"""Exercise the production driver, including restart at a real interior step."""
import argparse
import json
import math
import os
from pathlib import Path
import shlex
import shutil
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
    parser.add_argument("--cuda", action="store_true", help="require actual moving CUDA solves")
    parser.add_argument("--single-launcher", type=shlex.split, default=[])
    parser.add_argument("--skip-unavailable", action="store_true")
    args = parser.parse_args()
    driver = args.driver.resolve()
    compare = args.compare.resolve() if args.compare else driver.with_name("compare_fld_euler")
    env = dict(os.environ, OCTOII_CUDA="0", APEX_DISABLE="1", APEX_ENABLE_CUDA="0",
               OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    local = [*args.single_launcher, driver, "--hpx:threads=1"]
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

    def run(label, options, two=False, resume=None, reject=None, profile=False, cuda=False):
        directory = root / label
        directory.mkdir()
        flags = [*(pair if two else local), *common, *options]
        if two:
            flags.append("--amr.distributed=true")
        if resume:
            flags.append("--checkpoint.restart=" + str(resume))
        settings = dict(env, OCTOII_CUDA="1" if cuda else "0")
        if profile:
            settings = dict(settings, APEX_DISABLE="0", APEX_SUSPEND="0", APEX_SCREEN_OUTPUT="1",
                            APEX_TRACK_CPU_MEMORY="0", APEX_CSV_OUTPUT="0")
        result = subprocess.run(flags, cwd=directory, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                env=settings, text=True, errors="replace", timeout=90)
        out = result.stdout
        rows = [line for line in out.splitlines() if line.startswith("fld_backend=euler_")]
        if (cuda and args.skip_unavailable and label == "gray_device" and result.returncode and
                "an accessible GPU on each CUDA locality" in out):
            raise SystemExit(77)
        if reject:
            check(result.returncode == 1 and reject in out and not rows and not any(directory.glob("*.h5*")),
                  f"{label} invalid rejection\n{out[-2000:]}")
            return
        check(result.returncode == 0 and len(rows) == 1, f"{label} failed\n{out[-2500:]}")
        if profile:
            check("octoII.actions.fld_euler.us" in out, f"missing remote APEX label\n{out[-2500:]}")
        fields = dict(part.split("=", 1) for part in rows[0].split())
        groups = next((2 + s.count(",") for s in options if s.startswith("--radiation.groupEdges=")), 1)
        backend = "euler_multigroup" if groups > 1 else "euler_gray"
        check(fields["fld_backend"] == backend and int(fields["groups"]) == groups,
              f"{label} incorrect spectrum {fields}")
        check(fields["transport"] == ("cuda" if cuda else "cpu"), f"{label} backend mismatch")
        if cuda:
            devices = [dict(part.split("=", 1) for part in line.split()[1:])
                       for line in out.splitlines() if line.startswith("fld_euler_cuda ")]
            check(sorted(int(x["locality"]) for x in devices) == ([0, 1] if two else [0]) and
                  all(int(x["groups"]) == groups and int(x["device"]) >= 0 and
                      int(x["updates"]) > 0 for x in devices), f"{label} missing device work {devices}")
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

    if args.cuda:
        # A full CPU run supplies the independent reference for all owner cuts.
        # Every restart starts before the scheduled mesh change.
        for name, opacity in (("gray", ["--radiation.absorption=400"]),
                              ("three", ["--radiation.groupEdges=2,4",
                                         "--radiation.absorption=350,400,500",
                                         "--radiation.scattering=50,30,20"])):
            options = [*adaptive, *opacity]
            reference, cpu = run(name + "_reference", options)
            first = reference.parent / "fld_euler.0.h5"
            check(int(cpu["regrids"]) > 0, f"{name} reference mesh did not change")
            errors = []

            def check_run(suffix, two=False, checkpoint=None, device=True):
                final, report = run(name + "_" + suffix, options, two=two, resume=checkpoint,
                                    cuda=device, profile=two and args.apex and not checkpoint)
                check(int(report["regrids"]) > 0, f"{name} no regrid in {suffix}")
                stats = compare_fields(first, reference, final, mixed=True)
                errors.append(stats)
                print(name, suffix, report, stats, flush=True)
                return final.parent / "fld_euler.1.chk.h5"

            single = check_run("device")
            check_run("same", checkpoint=single)
            check_run("to_cpu", checkpoint=single, device=False)
            check_run("from_cpu", checkpoint=first.parent / "fld_euler.1.chk.h5")
            if args.launcher:
                dual = check_run("pair", two=True)
                check_run("one_to_two", two=True, checkpoint=single)
                check_run("two_to_one", checkpoint=dual)
                check_run("two_to_two", two=True, checkpoint=dual)
            # No absorption, no refinement. This also exercises the case
            # where a single unpartitioned cube changes owner count.
            tube = uniform + (opacity[:1] if name == "three" else [])
            ref, _ = run(name + "_tube_ref", tube)
            result, _ = run(name + "_tube", tube, cuda=True)
            errors.append(compare_fields(ref.parent / "fld_euler.0.h5", ref, result))
            if args.launcher:
                result, _ = run(name + "_split", tube, two=True, cuda=True,
                                resume=result.parent / "fld_euler.1.chk.h5")
                errors.append(compare_fields(ref.parent / "fld_euler.0.h5", ref, result))
            print(json.dumps({name: {k: max(e[k] for e in errors) for k in errors[0]}}))
        return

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
    for key, value in (("hydro.fuShuThreshold", 0), ("hydro.dualEnergy.pressureSwitch", .002),
                       ("hydro.dualEnergy.updateSwitch", .2), ("amr.threshold", .13),
                       ("amr.regridInterval", 0), ("amr.layout", "patch"), ("amr.blockSize", 4)):
        changes = [option for option in adaptive if not option.startswith(f"--{key}=")
                   and not (key == "amr.layout" and option.startswith("--amr.blockSize="))]
        run("wrong_" + key, [*changes, f"--{key}={value}"], resume=restart,
            reject="Incompatible fld_euler checkpoint")
    run("wrong_medium", [*adaptive, "--radiation.scattering=60"], resume=restart,
        reject="Incompatible fld_euler checkpoint")
    run("rsla", ["--radiation.clightRsla=2"], reject="full-speed FLD")
    run("zero_opacity", ["--radiation.absorption=0", "--radiation.scattering=0"],
        reject="requires positive finite extinction")
    # The middle step changes the mesh. The first checkpoint must
    # therefore restore the original cadence as well as all bands.
    multi = [*adaptive[:-1], "--radiation.groupEdges=2,4", "--radiation.absorption=350,400,500",
             "--radiation.scattering=50,30,20"]
    grouped, mg = run("groups", multi)
    first = grouped.parent / "fld_euler.0.h5"
    mid = grouped.parent / "fld_euler.1.chk.h5"
    same, _ = run("group_continued", multi, resume=mid)
    mstats = compare_fields(first, grouped, same, mixed=True)
    check(int(mg["regrids"]) > 0 and mstats["max_field_error"] == 0,
          f"expected mesh change and exact serial replay {mg} {mstats}")
    run("group_bad_edge", ["--radiation.groupEdges=2,1"], reject="strictly increasing")
    run("group_bad_size", ["--radiation.groupEdges=2,4", "--radiation.absorption=3,4"],
        reject="one opacity or one per frequency group")
    run("group_zero", ["--radiation.groupEdges=2", "--radiation.absorption=0,1",
                       "--radiation.scattering=0"], reject="positive finite extinction")
    run("group_changed", [*multi[:-1], "--radiation.scattering=50,31,20"], resume=mid,
        reject="Incompatible fld_euler checkpoint")
    run("group_cross", multi, resume=restart, reject="Incompatible fld_euler checkpoint")
    run("gray_cross", adaptive, resume=mid, reject="Incompatible fld_euler checkpoint")
    invalid = root / "invalid.h5"
    shutil.copyfile(mid, invalid)
    subprocess.run([compare, "--invalidate-edge", invalid], env=env, check=True, timeout=30)
    run("group_damaged", multi, resume=invalid, reject="Unordered FLD group edges")
    bands, _ = run("band_tube", [*uniform, "--radiation.groupEdges=2"])
    compare_fields(bands.parent / "fld_euler.0.h5", bands, bands)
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
        dual, mg = run("group_two", multi, two=True, profile=args.apex)
        dual_mid = dual.parent / "fld_euler.1.chk.h5"
        one, _ = run("group_two_to_one", multi, resume=dual_mid)
        two, _ = run("group_one_to_two", multi, two=True, resume=mid)
        replay, _ = run("group_two_to_two", multi, two=True, resume=dual_mid)
        check(int(mg["regrids"]) > 0, f"no distributed mesh change {mg}")
        for result in (dual, one, two, replay):
            stats = compare_fields(first, grouped, result, mixed=True)
            for key in stats:
                mstats[key] = max(mstats[key], stats[key])
    print(json.dumps(dict(multigroup=dict(groups=int(mg["groups"]), regrids=int(mg["regrids"]),
                                          remote_updates=int(mg["remote_updates"]), **mstats),
                          localities=int(report["localities"]), steps=int(report["steps"]),
                          remote_updates=int(report["remote_updates"]), regrids=int(report["regrids"]),
                          **summary)))


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(prefix="octoII-fld-euler-") as folder:
        main(Path(folder))
