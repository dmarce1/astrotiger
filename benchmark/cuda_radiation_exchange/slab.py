"""Compare the same native adaptive solver with forced CPU and GPU exchange.

Run only inside an assigned single-locality CPU and GPU reservation. No
scheduler, SSH, affinity or locality mapping changes. Two subprocesses
exercise missing-device behavior with an empty CUDA_VISIBLE_DEVICES.
"""

import argparse
import filecmp
import math
import os
from pathlib import Path
import re
import statistics
import subprocess
import tempfile
import time


def require(ok, message):
    if not ok:
        raise RuntimeError(message)


def run(binary, directory, mode, width, ratio, steps, output, name="radiation_m1",
        extra=(), failure=None, hide_device=False):
    directory.mkdir()
    end = (steps - .25) * (.4 / width) * ratio
    cmd = ["/usr/bin/time", "-f", "peak_kib=%M", str(binary),
           "--hpx:threads=1", "--hpx:use-process-mask", f"--run.problem={name}",
           f"--run.finalTime={end:.17g}", f"--grid.cellsPerAxis={width}", "--grid.order=1",
           "--amr.levels=1", "--amr.layout=octree", "--amr.blockSize=8",
           "--amr.regridInterval=0", "--amr.subcycle=false", "--amr.partition=level",
           f"--amr.threshold={math.pi / width:.17g}", f"--radiation.clightRsla={ratio}",
           "--output.enabled=" + ("true" if output else "false"), *extra]
    env = dict(os.environ, OCTOII_CUDA=mode, APEX_DISABLE="1")
    if hide_device:
        env["CUDA_VISIBLE_DEVICES"] = ""
    t0 = time.perf_counter()
    result = subprocess.run(cmd, env=env, cwd=directory, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, text=True)
    elapsed = time.perf_counter() - t0
    log = result.stdout
    if failure is not None:
        require(result.returncode and failure in log, log)
        return
    require(result.returncode == 0, log)
    keys = ("cells", "fine_steps", "cell_updates", "energy", "momentum", "peak_kib")
    data = dict(re.findall(r"\b(\w+)=(\S+)", log))
    require(all(k in data for k in keys), log)
    n = int(data["cells"])
    require(width < n < 2 * width and int(data["fine_steps"]) == steps, log)
    require(int(data["cell_updates"]) == steps * n, log)
    print(f"mode={mode} output={output} cells={n} steps={steps} wall_s={elapsed:.9g} "
          f"peak_kib={data['peak_kib']}")
    return log, elapsed, tuple(data[k] for k in keys[:-1])


def check(args, root):
    width, ratio, steps = args.width, args.ratio, args.steps
    common = width, ratio, steps, True
    profile = Path("radiation_m1.csv")
    _, _, expected = run(args.native, root / "cpu", "0", *common)
    for tag, binary, mode in (("gpu", args.native, "1"), ("audit", args.audit, "1"),
                              ("auto", args.audit, "auto")):
        log, _, fields = run(binary, root / tag, mode, *common)
        require(fields == expected, f"{tag} diagnostics differ")
        require(filecmp.cmp(root / "cpu" / profile, root / tag / profile, shallow=False),
                f"{tag} profile differs")
        if tag == "gpu":
            continue
        n = int(fields[0])
        records = [dict(re.findall(r"(\w+)=(\S+)", line))
                   for line in log.splitlines() if "slab_audit " in line]
        wanted = steps if mode == "1" or n >= 4096 else 0
        require(len(records) == wanted, f"expected {wanted} audited batches\n{log}")
        for r in records:
            require(int(r["rejected"]) == 0, r)
            require(int(r["h2d"]) == int(r["d2h"]) == 32 * n, r)
        if records:
            times = [float(r["kernel_ms"]) for r in records]
            print(f"{tag} kernel_first_ms={times[0]} kernel_next_median_ms="
                  f"{statistics.median(times[1:])} h2d_bytes={32*n*len(times)} "
                  f"d2h_bytes={32*n*len(times)} registers={records[0]['registers']} "
                  f"local_bytes={records[0]['local_bytes']} shared_bytes={records[0]['shared_bytes']}")
    log, _, fields = run(args.audit, root / "no_gpu_auto", "auto", *common, hide_device=True)
    require(fields == expected and "slab_audit " not in log, log)
    require(filecmp.cmp(root / "cpu" / profile, root / "no_gpu_auto" / profile,
                         shallow=False), "auto CPU fallback profile differs")
    run(args.native, root / "no_gpu_forced", "1", width, ratio, steps, False,
        failure="Invalid slab moment owner state", hide_device=True)
    for rank in (2, 3, 4):
        run(args.native, root / f"m{rank}", "1", width, ratio, steps, False,
            name=f"radiation_m{rank}", failure="requires OCTOII_CUDA=0")
    run(args.native, root / "grouped", "1", width, ratio, steps, False,
        extra=("--radiation.groupEdges=3",), failure="requires gray exchange")
    samples = {"0": [], "1": []}
    for i in range(args.rounds):
        for mode in ("01" if i % 2 == 0 else "10"):
            _, elapsed, _ = run(args.native, root / f"timed{i}_{mode}", mode,
                                width, ratio, args.timing_steps, False)
            samples[mode].append(elapsed)
    if args.rounds:
        cpu, gpu = (statistics.median(samples[m]) for m in ("0", "1"))
        print(f"including_startup cpu_s={cpu:.9g} gpu_s={gpu:.9g} speedup={cpu/gpu:.5g}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("native", type=Path)
    parser.add_argument("audit", type=Path)
    parser.add_argument("--width", type=int, default=4096)
    parser.add_argument("--ratio", type=float, default=4.)
    parser.add_argument("--steps", type=int, default=4)
    parser.add_argument("--rounds", type=int, default=0)
    parser.add_argument("--timing-steps", type=int, default=64)
    args = parser.parse_args()
    args.native = args.native.resolve(strict=True)
    args.audit = args.audit.resolve(strict=True)
    require(not args.native.samefile(args.audit), "use a separate audit build")
    require(args.width >= 128 and args.width % 8 == 0 and args.steps >= 2 and
            args.ratio >= 1 and args.rounds >= 0 and args.timing_steps > 0, "invalid run size")
    with tempfile.TemporaryDirectory(prefix="m1_exchange_") as directory:
        check(args, Path(directory))
