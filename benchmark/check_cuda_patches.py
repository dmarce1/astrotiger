#!/usr/bin/env python3
"""Check local and distributed CUDA hydro for bit-identical AMR checkpoints.

Use a CUDA and MPI-enabled HPX build with compare_patch_fields beside the driver.
python3 benchmark/check_cuda_patches.py ./build/astrotiger --launcher 'mpiexec -n 2'
Add --case motion3_physical_ader_subcycle --restart to check a continuation.
"""
import argparse
import csv
import os
from pathlib import Path
import re
import shlex
import sys
import tempfile

from check_hpx_patches import cases, check


def matrix():
    hydro = dict(cases())
    for method in ("rk", "ader"):
        for step in ("sync", "subcycle"):
            name = f"euler2_{method}_{step}"
            yield name, hydro[name]
        name = f"motion3_physical_{method}_subcycle"
        yield name, hydro[name]
        # A single refined island leaves one owner with only coarse
        # cells. It must still lift its neighbor's second fine flux.
        yield f"waiting_{method}", ["--run.problem=sedov", "--grid.cellsPerAxis=32",
              "--amr.levels=1", "--amr.subcycle=true", f"--hydro.integrator={method}",
              "--run.finalTime=0.00001", "--output.enabled=true", "--output.interval=0",
              "--checkpoint.interval=1"]
    for name in ("srhd2_hll_rk_sync", "srhd2_hllc_rk_subcycle",
                 "euler2_rk_regrid", "euler2_ader_regrid"):
        yield name, hydro[name]
    # Four level-zero leaves exercise same-level neighbors. With one leaf
    # all peers still participate in collectives but have no halo payload.
    # Use SRHD for this last case so no global Euler moment rows are sent.
    for name, method, block in (("same_rk", "rk", 4), ("same_ader", "ader", 4),
                                ("idle_rk", "rk", 8)):
        model = ["--run.mode=srhd"] if name == "idle_rk" else []
        yield name, ["--run.problem=sod", *model, "--grid.cellsPerAxis=8",
                     "--amr.layout=octree", f"--amr.blockSize={block}", "--amr.levels=0",
                     f"--hydro.integrator={method}", "--run.finalTime=0.00001",
                     "--output.enabled=true", "--output.interval=0", "--checkpoint.interval=1"]


def require_cuda(output, counters, waiting):
    # The partitioner assigns at least one patch to each site in this prefix.
    mesh = re.search(r"^amr dimensions=.*\bpatches=(\d+)", output, re.MULTILINE)
    if not mesh:
        raise RuntimeError(f"Missing mesh diagnostics\n{output[-2500:]}")
    owners = min(counters["localities"], int(mesh[1]))
    if owners == 1 and (counters.get("halo_bytes") != 0 or counters.get("halo_buffers") != 0):
        raise RuntimeError(f"Expected idle SRHD peers with no halo traffic, got {counters}")
    sites = set()
    for site, owned, imported in re.findall(
            r"amr_cuda_hydro site=(\d+) owned=(\d+) imported=(\d+)", output):
        if not int(owned) or (int(imported) > 0) != (owners > 1):
            raise RuntimeError(f"Unexpected CUDA work on site {site}: owned={owned} imported={imported}")
        sites.add(int(site))
    if waiting and not re.search(r"amr_cuda_hydro .*waiting_ticks=[1-9]", output):
        raise RuntimeError(f"No rank processed an inactive coarse patch\n{output[-2500:]}")
    if sites != set(range(owners)):
        raise RuntimeError(f"Expected CUDA on {owners} owners, saw {sorted(sites)}\n{output[-2500:]}")


def main():
    suite = dict(matrix())
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("driver", type=Path)
    parser.add_argument("--compare", type=Path)
    parser.add_argument("--launcher", required=True, type=shlex.split)
    parser.add_argument("--localities", type=int, default=2)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--distributed-threads", type=int, default=1)
    parser.add_argument("--batch-cycles", type=int, default=0)
    parser.add_argument("--require-direct", action="store_true")
    parser.add_argument("--case", action="append", choices=suite)
    parser.add_argument("--restart", action="store_true")
    args = parser.parse_args()
    if not args.launcher or args.localities < 2 or min(args.threads, args.distributed_threads) < 1:
        parser.error("provide a launcher, at least two localities and a positive thread count")
    args.driver = args.driver.resolve()
    args.compare = (args.compare or args.driver.with_name("compare_patch_fields")).resolve()
    for executable in (args.driver, args.compare):
        if not executable.is_file() or not os.access(executable, os.X_OK):
            parser.error(f"missing executable {executable}")
    os.environ.update(ASTROTIGER_CUDA="1", APEX_DISABLE="1", OMP_NUM_THREADS="1",
                      OPENBLAS_NUM_THREADS="1")
    # Pass both settings explicitly to each rank even for launchers that filter env.
    args.launcher = shlex.join([*args.launcher, "env", "ASTROTIGER_CUDA=1", "ASTROTIGER_AMR_PROFILE=1"])
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["case", "restart", "checkpoint", "patches", "levels", "datasets", "bytes"])
    selected = args.case or suite
    failed = 0
    for name in selected:
        try:
            with tempfile.TemporaryDirectory(prefix="astrotiger-cuda-") as root:
                fixed = 1 if name == "idle_rk" else 4 if name.startswith("same_") else None
                def inspect(output, counters):
                    require_cuda(output, counters, name.startswith("waiting_"))

                rows = check(args, name, suite[name], Path(root), level_zero_patches=fixed,
                             inspect_distributed=inspect)
                for row in rows:
                    writer.writerow([name, int(args.restart), *row])
                    sys.stdout.flush()
        except (RuntimeError, OSError, ValueError) as error:
            print(f"{name} failed\n{error}", file=sys.stderr, flush=True)
            failed += 1
    print(f"{len(selected) - failed}/{len(selected)} CUDA patch cases passed", file=sys.stderr)
    return int(failed != 0)


if __name__ == "__main__":
    sys.exit(main())
