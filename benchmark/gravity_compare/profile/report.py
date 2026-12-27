"""Resolve private solver samples and verify against the quiet-run errors."""

from collections import Counter, defaultdict
import csv
import math
from pathlib import Path
import re
import subprocess
import sys


def locations(addresses):
    request = "".join(f"0x{pc:x}\n" for pc in sorted(addresses))
    decoded = subprocess.run(
        ["addr2line", "-a", "-f", "-i", "-C", "-e", "production"], input=request, text=True,
        check=True, stdout=subprocess.PIPE).stdout.splitlines()
    frames = defaultdict(list)
    lines = iter(decoded)
    for line in lines:
        if line.startswith("0x"):
            pc = int(line, 16)
        else:
            frames[pc].append((line, next(lines)))
    return frames


def classify(frames):
    for name, _ in frames:
        for op in ("contract", "evaluate", "upward", "shiftSource", "shiftLocal",
                   "downward", "solve"):
            if "::" + op in name:
                return op
    return "other"


def static_fmas(label):
    # Count instructions in the binary. Execution frequencies vary by loop.
    code = subprocess.check_output(
        ["objdump", "-d", "-C", "--no-show-raw-insn", label], text=True)
    selected = False
    widths = Counter()
    for line in code.splitlines():
        if line.endswith(">:"):
            selected = (label == "production" and "Cartesian<3>::contract<" in line
                        or label == "siblings" and "Tree<3>::packet<" in line
                        or label == "fixed" and re.search(r"<part\d+\(", line))
        elif selected and "vfmadd" in line:
            match = re.search(r"vfmadd\d+(sd|pd).*?%([xyz])mm", line)
            if match:
                widths[1 if match[1] == "sd" else {"x": 2, "y": 4, "z": 8}[match[2]]] += 1
    print("static_fmas_by_width", label, dict(widths))


def samples(rows):
    counts = defaultdict(Counter)
    for key, boundary, addr in (r for r in rows if r[0] == "pc"):
        counts[boundary][int(addr, 16)] += 1
    frames = locations(set().union(*counts.values()))
    assembly = {}
    code = subprocess.check_output(
        ["objdump", "-d", "--no-show-raw-insn", "production"], text=True)
    for m in re.finditer(r"^ +([a-f0-9]+):\s*([^\n]+)", code, re.M):
        assembly[int(m[1], 16)] = " ".join(m[2].split())
    for boundary, histogram in counts.items():
        by_function = Counter()
        by_line = Counter()
        for pc, hits in histogram.items():
            by_function[classify(frames[pc])] += hits
            for _, file in frames[pc]:
                if "gravity_fmm.cpp:" in file:
                    by_line[file.split("gravity_fmm.cpp:")[1].split()[0]] += hits
                    break
        print("samples", boundary, sum(histogram.values()), dict(by_function), flush=True)
        print("lines", boundary, by_line.most_common(10))
        for pc, hits in histogram.most_common(12):
            print("hot", boundary, hits, hex(pc), assembly.get(pc, "unknown"))
    if set(counts) != {"periodic", "isolated"}:
        raise ValueError("Missing production profile")


def summarize(label, reference):
    rows = list(csv.reader(Path(label + ".csv").read_text().splitlines()))
    if label != "phases":
        static_fmas(label)
    if label == "production":
        samples(rows)
    elif label != "phases":
        base = list(csv.reader(Path("phases.csv").read_text().splitlines()))

        def calls(data):
            return [r[1:5] for r in data if r[0] == "level"]

        if not calls(rows) or calls(rows) != calls(base):
            raise ValueError("M2L counts changed")
    checked = set()
    for row in rows:
        if row[0] == "check":
            _, boundary, n, phi, force, delta = row
            ref = reference[boundary, n]
            if not (math.isclose(float(phi), float(ref["phi_l2"]), rel_tol=1.e-7)
                    and math.isclose(float(force), float(ref["g_l2"]), rel_tol=1.e-7)
                    and float(delta) < 1.e-11):
                raise ValueError(f"Field mismatch {row} vs {ref}")
            checked.add((boundary, n))
        if row[0] != "pc" and not (label == "production" and row[0] == "phase"):
            print(label, *row, sep=",")
    if checked != set(reference):
        raise ValueError("Incomplete field checks")


if __name__ == "__main__":
    with Path(sys.argv[2]).open() as source:
        ref = {(r["boundary"], r["n"]): r for r in csv.DictReader(source)
               if r["order"] == "4" and r["method"] == "fmm" and r["n"] in ("16", "32", "64")}
    summarize(sys.argv[1], ref)
