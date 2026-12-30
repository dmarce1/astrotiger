"""Compare the same AMR step with and without APEX after HPX flushes the profile."""
import os
import shlex
import subprocess
import sys

launcher = shlex.split(sys.argv[2]) if len(sys.argv) > 2 else []
sites = 2 if launcher else 1
command = [*launcher, sys.argv[1], "--hpx:threads=1", "--hpx:use-process-mask", "--hpx:bind=none"]
if launcher:
    command.extend(["--hpx:localities=2", "--hpx:ini=hpx.parcel.mpi.enable=1"])

labels = ["hydro.advance", "hydro.cfl", "hydro.limit", "hydro.rk.stage", "hydro.rk.derivative",
          "hydro.rk.faces", "hydro.rk.combine", "hydro.endpoint",
          "hydro.ader.predict", "hydro.ader.faces", "gravity.field",
          "gravity.deposit", "gravity.interpolate", "halo.pack", "halo.transfer", "halo.unpack"]
if launcher:
    labels.extend(["gravity.multigrid", "gravity.pack", "gravity.unpack", "exchange.post",
                   "exchange.interior", "exchange.wait", "maximum"])
else:
    labels.append("gravity.solve")


def check(enabled):
    env = dict(os.environ, APEX_DISABLE="0" if enabled else "1", APEX_SCREEN_OUTPUT="1",
               APEX_SUSPEND="0", APEX_TRACK_CPU_MEMORY="0", APEX_CSV_OUTPUT="0", APEX_ENABLE_CUDA="0",
               OCTOII_CUDA="0", OCTOII_AMR_HYDRO_OVERLAP="1")
    result = subprocess.run(command, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                            encoding="utf-8", errors="backslashreplace")
    output = result.stdout
    rows = sorted(line for line in output.splitlines() if line.startswith("apex_check site="))
    if result.returncode or len(rows) != sites:
        raise SystemExit(f"AMR run failed ({result.returncode})\n{output}")
    if enabled:
        missing = [name for name in labels if f"octoII.amr.{name}.us" not in output]
        if "octoII.amr.patch_worker" not in output:
            missing.append("patch_worker")
        if missing:
            raise SystemExit(f"Missing APEX observations {missing}\n{output}")
    elif "octoII.amr." in output:
        raise SystemExit(f"APEX output present while disabled\n{output}")
    return rows


baseline = check(False)
profiled = check(True)
if baseline != profiled:
    raise SystemExit(f"APEX changed the result\n{baseline}\n{profiled}")
print(*profiled, sep="\n")
print(f"Verified {len(labels)} AMR counters and the HPX patch worker label")
