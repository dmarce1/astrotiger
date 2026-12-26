"""Run independent matched wave trajectories on CPUs in the inherited affinity mask."""
import argparse
import concurrent.futures
import os
from pathlib import Path
import queue
import subprocess
import time


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("grids", nargs="+", help="depth:base,base,... (e.g. 1:8,12,16)")
    parser.add_argument("--projection", choices=["on", "off"], nargs="+", default=["on", "off"])
    parser.add_argument("--clock", choices=[0, 1], type=int, nargs="+", default=[0, 1])
    parser.add_argument("--quarter", action="store_true", help="stop at T/4")
    args = parser.parse_args()
    out = Path("runs")
    out.mkdir(exist_ok=True)
    tasks = queue.Queue()
    stop = "0.25" if args.quarter else "1"
    for grid in args.grids:
        depth, sizes = grid.split(":")
        for n in sizes.split(","):
            for sub in args.clock:
                for proj in args.projection:
                    tasks.put((proj, n, depth, str(sub)))

    def run(cpu):
        while True:
            try:
                proj, n, depth, sub = tasks.get_nowait()
            except queue.Empty:
                return
            path = out / f"{proj}-{n}-{depth}-{sub}.log"
            start = time.monotonic()
            print("start", cpu, path, flush=True)
            with path.open("x") as log:
                result = subprocess.run(["taskset", "-c", str(cpu), "./" + proj,
                                         n, depth, sub, stop, "0", "0", "1", "0.25"],
                                        stdout=log, stderr=subprocess.STDOUT)
            if result.returncode not in (0, 2):
                raise RuntimeError(f"{path} exited with {result.returncode}")
            print("done", cpu, path, result.returncode, round(time.monotonic() - start, 2),
                  flush=True)

    cpus = sorted(os.sched_getaffinity(0))
    with concurrent.futures.ThreadPoolExecutor(max_workers=len(cpus)) as pool:
        list(pool.map(run, cpus))


if __name__ == "__main__":
    main()
