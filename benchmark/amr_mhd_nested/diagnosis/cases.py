"""Use the full 3D operator for both the diagonal strip and explicit cubes."""
import argparse
from pathlib import Path
import subprocess
import time


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("solver", choices=["strip", "cube"])
    parser.add_argument("sizes", type=int, nargs="+")
    parser.add_argument("--depth", type=int, choices=[0, 1], default=0)
    parser.add_argument("--sub", action="store_true")
    parser.add_argument("--hll", action="store_true")
    parser.add_argument("--small", action="store_true")
    args = parser.parse_args()
    if (args.sub and not args.depth) or (args.depth and args.solver == "strip"):
        parser.error("Subcycling needs AMR, and AMR requires a full cube")
    out = Path("runs")
    out.mkdir(exist_ok=True)
    for n in args.sizes:
        flux = "hll" if args.hll else "hlld"
        step = "small" if args.small else "cfl"
        sub = int(args.sub)
        name = f"{args.solver}-{n}-{args.depth}-{sub}-{flux}-{step}"
        start = time.monotonic()
        print("start", name, flush=True)
        cap = 1 / (36 * n) if args.small else 1.
        with (out / (name + ".log")).open("x") as log:
            subprocess.run(["./" + args.solver, str(n), str(args.depth), str(sub),
                            "1", "0", str(int(args.hll)), str(cap), "0.25"],
                           check=True, stdout=log, stderr=subprocess.STDOUT)
        print("done", name, round(time.monotonic() - start, 2), flush=True)


if __name__ == "__main__":
    main()
