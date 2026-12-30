"""Untimed, local per-process observations for screen.py (Linux)."""

import json
import os
import re
import subprocess
import sys
from pathlib import Path

from settings import check_config


def status(pid):
    text = (pid / "status").read_text()
    names = r"VmPeak|VmSize|VmHWM|VmRSS|RssAnon|Threads"
    return {key: int(n) for key, n in re.findall(rf"^({names}):\s+(\d+)", text, re.M)}


def libraries(pid):
    return sorted({line.split()[-1] for line in (pid / "maps").read_text().splitlines()
                   if re.search(r"/lib(?:hpx|jemalloc|tcmalloc|apex|c\.so|stdc\+\+)", line)})


def observe(command, expected):
    # Capture dumps separately per process even when a launcher multiplexes
    # stdout. No raw config or environment is written to the report.
    mask = sorted(os.sched_getaffinity(0))
    samples = 0
    peak = {}
    mapped = []
    with subprocess.Popen(command, stdout=subprocess.PIPE, text=True) as child:
        pid = Path(f"/proc/{child.pid}")
        while True:
            try:
                reading = status(pid)
                if "RssAnon" in reading:
                    samples += 1
                    last = reading
                    for key, value in reading.items():
                        peak[key] = max(value, peak.get(key, 0))
                    if not mapped or samples % 25 == 0:
                        loaded = libraries(pid)
                        if any("/libhpx.so." in p for p in loaded):
                            mapped = loaded
            except (FileNotFoundError, ProcessLookupError):
                pass
            try:
                output, _ = child.communicate(timeout=0.005)
                break
            except subprocess.TimeoutExpired:
                pass
    if child.returncode:
        raise SystemExit(child.returncode)
    if not samples or not mapped:
        raise ValueError("could not sample solver process")
    config = check_config(output, expected) if expected else {}
    binding = [line.strip() for line in output.splitlines()
               if re.match(r"^\s*(?:\d+:\s+PU |thread binding disabled|locality: \d+)", line)]
    result = dict(pid=child.pid, mask=mask, bindings=binding, settings=config, libraries=mapped,
                  samples=samples, peak=peak, last=last)
    Path(f"rank-{os.getpid()}.json").write_text(json.dumps(result))
    for line in output.splitlines():
        if line.startswith(("steps=", "amr dimensions=", "localities=", "problem=", "problem_seconds=")):
            print(line)


if __name__ == "__main__":
    observe(sys.argv[2:], json.loads(sys.argv[1]))
