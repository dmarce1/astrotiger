"""Check HPX's APEX library with solver traps and flat CSV enabled."""

import csv
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def check_csv(path):
    with path.open(newline="") as stream:
        rows = csv.DictReader(stream)
        columns = [
            "rank", "name", "type", "num samples/calls", "yields", "minimum",
            "mean", "maximum", "stddev", "total", "inclusive (ns)", "num threads",
            "total per thread",
        ]
        if not rows.fieldnames or rows.fieldnames[:len(columns)] != columns:
            raise ValueError(f"unexpected APEX header {rows.fieldnames!r}")
        found = {}
        for row in rows:
            name = row["name"]
            if not name.startswith("octoII.csv."):
                continue
            if name in found or row["rank"] != "0":
                raise ValueError(f"duplicate or wrong-rank profile {row}")
            found[name] = row

    def require(key, kind, values):
        row = found[f"octoII.csv.{key}"]
        if row["type"] != kind or [int(row[col]) for col in columns[3:10]] != values:
            raise ValueError(f"incorrect statistics {row}")
        if int(row["num threads"]) != 1 or int(row["total per thread"]) != values[-1]:
            raise ValueError(f"incorrect per-thread total {row}")

    total = int(found["octoII.csv.yielded"]["total"])
    if total <= 0:
        raise ValueError("lost duration for yielded timer")
    require("yielded", "timer", [0, 1, total, 0, total, 0, total])
    require("reset", "counter", [0, 0, 0, 0, 0, 0, 0])
    require("samples", "counter", [2, 0, 2, 4, 6, 2, 8])


def main():
    executable = Path(sys.argv[1]).resolve(strict=True)
    with tempfile.TemporaryDirectory() as directory:
        env = dict(os.environ, APEX_DISABLE="0", APEX_SUSPEND="0",
                   APEX_SCREEN_OUTPUT="1", APEX_CSV_OUTPUT="1",
                   APEX_ENABLE_CUDA="0", APEX_TRACK_CPU_MEMORY="0",
                   APEX_OUTPUT_FILE_PATH=directory)
        subprocess.run([executable], cwd=directory, env=env, check=True, timeout=30)
        check_csv(Path(directory) / "apex_profiles.csv")


if __name__ == "__main__":
    main()
