#!/usr/bin/env python3
"""Write a two-locality synthetic quadrant and verify changed-count restores."""

import argparse
import os
from pathlib import Path
import shlex
import subprocess
import tempfile


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("check", type=Path)
    parser.add_argument("--launcher", required=True, help="two-locality HPX launcher")
    parser.add_argument("--three", help="optional three-locality HPX launcher")
    args = parser.parse_args()
    env = dict(os.environ, APEX_DISABLE="1", OCTOII_CUDA="0", OMP_NUM_THREADS="1")
    with tempfile.TemporaryDirectory(prefix="corner_transfer_") as work:
        for n, prefix in ((2, args.launcher), (1, ""), (3, args.three)):
            if prefix is None:
                continue
            command = shlex.split(prefix) + [str(args.check.resolve()), "--hpx:threads=1",
                "--hpx:use-process-mask", "--hpx:ini=hpx.parcel.mpi.enable=1", f"--hpx:localities={n}"]
            result = subprocess.run(command, cwd=work, env=env, stdout=subprocess.PIPE,
                                    text=True, timeout=35)
            print(result.stdout, end="", flush=True)
            result.check_returncode()
            if result.stdout.count(f"restart sites={n} ") != 4:
                raise RuntimeError(f"missing {n}-locality restart evidence")


if __name__ == "__main__":
    main()
