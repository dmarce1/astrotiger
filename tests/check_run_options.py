"""Reject invalid run options before dispatch, including when FPE traps are enabled."""

import os
from pathlib import Path
import subprocess
import sys
import tempfile


def invoke(exe, work, *args, reject=None):
    command = [exe, "--hpx:threads=1", "--hpx:use-process-mask", "--output.enabled=false", *args]
    result = subprocess.run(command, cwd=work, text=True, capture_output=True, timeout=45,
                            env=dict(os.environ, APEX_DISABLE="1", OCTOII_CUDA="0"))
    log = result.stdout + result.stderr
    expected = 1 if reject else 0
    if result.returncode != expected or (reject and (reject not in log or "problem=" in result.stdout)):
        raise RuntimeError(f"{args} returned {result.returncode}, expected {expected} {reject or ''}\n{log}")
    return result.stdout


def check_finite(exe, work):
    config = work / "input.ini"
    cases = {
        "hydro.gamma": ("--run.problem=sod", "--run.mode=srhd"),
        "hydro.shockThreshold": ("--run.problem=grhd_shock",),
        "initial.totalMass": ("--run.problem=gravity",),
        "grid.boxLength": ("--run.problem=mcfld",),
    }
    for key, route in cases.items():
        section, field = key.split(".")
        for value in ("nan", "inf", "-inf"):
            error = f"--{key} must be finite"
            invoke(exe, work, *route, f"--{key}={value}", reject=error)
            config.write_text(f"[{section}]\n{field}={value}\n")
            invoke(exe, work, *route, f"--run.configFile={config}", reject=error)

    # CLI values take precedence, even if a file contains an invalid lower-priority value.
    config.write_text("[hydro]\ngamma=nan\n")
    invoke(exe, work, "--run.mode=srhd", f"--run.configFile={config}",
           "--hydro.gamma=1.4", "--run.listProblems")
    invoke(exe, work, "--run.mode=srhd", "--hydro.gamma=3", reject="SRHD requires")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        check_finite(Path(sys.argv[1]).resolve(), Path(tmp))
