"""Execute a disjoint slice of the full-resolution manifest in a compute job."""
from pathlib import Path
import argparse
import csv
import datetime
import hashlib
import json
import os
import socket
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parent


def cases():
    with (ROOT / "cases.tsv").open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            case = row["case"]
            for suffix in ("_m1", "_m2", "_m3") if case.startswith("R") else ("",):
                yield case, row["problem"] + suffix, int(row["width"])


def args_for(case, name, n):
    args = ["--hpx:threads=1", "--hpx:use-process-mask", "--run.problem=" + name,
            "--grid.cellsPerAxis=" + str(n), "--checkpoint.interval=0", "--output.enabled=true"]
    if case in ("G01", "G02", "G03"):
        args += ["--grid.order=4", "--run.mode=james"]
    return args


def run(exe, output, trial, digest, revision):
    case, name, n = trial
    work = output / name
    argv = [str(exe)] + args_for(case, name, n)
    record = dict(case=case, problem=name, width=n, argv=argv, sha256=digest,
                  revision=revision, job=os.getenv("SLURM_JOB_ID"),
                  host=socket.gethostname(), utc=datetime.datetime.utcnow().isoformat() + "Z")
    work.mkdir(parents=True, exist_ok=False)
    (work / "input.json").write_text(json.dumps(record, indent=2) + "\n")
    print("starting", name, n, flush=True)
    start = time.monotonic()
    with (work / "run.log").open("w") as log:
        result = subprocess.run(argv, cwd=str(work), stdout=log, stderr=subprocess.STDOUT)
    record.update(seconds=time.monotonic()-start, status=result.returncode)
    profile = work / (name + ".csv")
    ok = result.returncode == 0 and profile.exists() and profile.stat().st_size > 0
    record["success"] = ok
    (work / "result.json").write_text(json.dumps(record, indent=2) + "\n")
    print("complete" if ok else "FAILED", name, round(record["seconds"], 1), flush=True)
    return ok


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exe", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--revision", required=True)
    parser.add_argument("--select", nargs="+", help="Run names or case IDs. Defaults to all.")
    parser.add_argument("--index", type=int, help="Zero-based run index within the selection.")
    options = parser.parse_args()
    tasks = list(cases())
    if options.select:
        missing = set(options.select) - {v for c,n,_ in tasks for v in (c,n)}
        if missing:
            parser.error("No such case " + repr(missing))
        tasks = [t for t in tasks if any(x in options.select for x in t[:2])]
    if options.index is not None:
        if not 0 <= options.index < len(tasks):
            parser.error("Run index out of range")
        tasks = [tasks[options.index]]
    exe = options.exe.resolve()
    digest = hashlib.sha256(exe.read_bytes()).hexdigest()
    results = [run(exe, options.output, task, digest, options.revision) for task in tasks]
    sys.exit(0 if all(results) else 1)
