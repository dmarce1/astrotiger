"""Cross-check the instrumented copy, resolve CPU samples and count work per solve."""

from collections import Counter, defaultdict
import csv
import itertools
import math
from pathlib import Path
import re
from statistics import median
import subprocess
import sys


def write(name, header, records):
    with open(name + ".csv", "w") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(records)


def read(path):
    with open(path) as stream:
        return list(csv.reader(stream))


def part(name):
    for symbol, label in (
            ("::rows<", "M2L_rows"), ("::denseM2L", "dense_driver"),
            ("::sparseM2L", "sparse_driver"), ("::flush(", "sparse_flush"),
            ("::contract<", "scalar_contract"), ("::packet<", "packet"),
            ("::evaluate<", "leaf"), ("::shiftLocal", "shift"), ("::downward", "downward"),
            ("::upward", "upward"), ("::smooth", "smooth"), ("::residual", "residual"),
            ("::addCorrection", "prolong"), ("::updateGhosts", "ghosts"),
            ("::transposeRows", "transpose"), ("::cycle<", "cycle"),
            ("::solve", "solve"), ("::apply(", "apply"), ("::multipole(", "exterior")):
        if symbol in name:
            return label
    return "other"


def sample_report(production):
    hits = defaultdict(Counter)
    addresses = set()
    for row in production:
        if row[0] == "pc":
            pc = int(row[2], 16)
            hits[row[1]][pc] += 1
            addresses.add(pc)

    # Count instructions once in the executable and independently classify
    # the interrupted PCs. A sampled instruction is not a hardware event.
    classified = {}
    static = defaultdict(Counter)
    label, degree = "other", None
    with subprocess.Popen(["objdump", "-Cd", "--no-show-raw-insn", "production"],
                          stdout=subprocess.PIPE, text=True) as process:
        for line in process.stdout:
            if line.rstrip().endswith(">:"):
                label = part(line)
                match = re.search(r"(?:Tree<3, |Cartesian<3, )(\d+)>[ >]*::rows<", line)
                degree = int(match[1]) if match else None
                continue
            if ":" not in line:
                continue
            pc, _, asm = line.partition(":")
            if not re.fullmatch(r"\s*[a-f0-9]+", pc):
                continue
            pc = int(pc, 16)
            if degree:
                stats = static[degree]
                stats["instructions"] += 1
                stats["zmm_mul"] += int("vmulpd" in asm and "%zmm" in asm)
                stats["zmm_add"] += int("vaddpd" in asm and "%zmm" in asm)
                stats["zmm_fma"] += int("vfmadd" in asm and "%zmm" in asm)
                stats["broadcast"] += int("{1to8}" in asm)
                stats["stack_refs"] += int("(%rsp" in asm)
            if pc in addresses:
                classified[pc] = label
    if process.returncode or not static:
        raise RuntimeError("Expected disassembly of the SIMD executable")
    write("assembly", "degree instructions zmm_fma zmm_mul zmm_add broadcast stack_refs",
          [(p, d["instructions"], d["zmm_fma"], d["zmm_mul"], d["zmm_add"], d["broadcast"], d["stack_refs"])
           for p, d in sorted(static.items())])
    out = []
    for name, pc_counts in hits.items():
        by_symbol = Counter()
        for pc, n in pc_counts.items():
            by_symbol[classified.get(pc, "outside_binary")] += n
        total = sum(by_symbol.values())
        for symbol, n in by_symbol.most_common():
            out.append((name, symbol, n, total, f"{n / total:.6f}"))
    write("samples", "case symbol samples total fraction", out)
    return set(hits)


def near_size(s):
    return sum(x*x + y*y + z*z < s for x, y, z in itertools.product(range(-4, 5), repeat=3))


def products(p):
    def size(k):
        return (k + 1)**2 + (k >= 2) if k >= 0 else 0
    return sum((size(i) - size(i - 1)) * size(p - i) for i in range(p + 1))


def analyze(production, phases, reference, lanes):
    targets = {"periodic32", "isolated32", "periodic64", "isolated64", "sphere64", "dense64"}
    mg = {"mgWave", "mgSphere", "jamesSphere"}
    base = {r[1]: r[2:] for r in production if r[0] == "check"}
    checked = {r[1]: r[2:] for r in phases if r[0] == "check"}
    if (base.keys() != targets | mg or checked.keys() != targets
            or sample_report(production) != targets | mg):
        raise ValueError("Missing profile cases")

    settings = {}
    checks = []
    for name, row in base.items():
        n, p, s, b, cycles, grounded = map(int, row[:6])
        method = {"mgWave": "mg", "mgSphere": "mg", "jamesSphere": "james",
                  "sphere64": "fmm_smooth"}.get(name, "fmm4")
        bc = "periodic" if name.startswith("periodic") or name == "mgWave" else "isolated"
        if name != "dense64":
            expected = reference[bc, n, method]
            if name in targets and [p, s, b] != [int(expected[k]) for k in ("degree", "separation2", "leaf")]:
                raise ValueError("Changed solver options")
            for v, k in zip(row[6:8], ("phi_l2", "g_l2")):
                if not math.isclose(float(v), float(expected[k]), rel_tol=1e-7, abs_tol=1e-14):
                    raise ValueError(f"Unexpected error {name} {k}")
        delta = ""
        if name in targets:
            settings[name] = n, p, s, b
            delta = checked[name][-1]
            if float(delta) > 1.e-11:
                raise ValueError("Changed field")
        checks.append([name, n, cycles, grounded, *(row[6:8] if name != "dense64" else ["", ""]), delta])
    write("checks", "case n cycles screening_cycles phi_l2 g_l2 max_abs_dphi", checks)

    work, levels = [], []
    for name, (n, p, s, b) in settings.items():
        data = [r for r in phases if r[:2] == ["share", name]]
        if sorted(int(r[2]) for r in data) != [0, 1, 2] or len({r[3] for r in data}) != 1:
            raise ValueError("Expected three matching solves")
        direct = int(data[0][3])
        fractions = [median(float(r[i]) for r in data) for i in range(4, 11)]
        calls = packets = live = scalar = 0
        near = near_size(s)
        for depth in range(1, (n // b).bit_length()):
            w = 1 << depth
            group = [r for r in phases if r[:2] == ["level", name] and int(r[3]) == w]
            if len(group) != 3 or len({tuple(r[4:7]) for r in group}) != 1:
                raise ValueError(f"Level mismatch for {name} {w}")
            batches, active, tails = map(int, group[0][4:7])
            count = active + tails
            if name.startswith("periodic") and count != w**3 * (w**3 if w <= 4 else 7 * near):
                raise ValueError("Periodic translation count mismatch")
            if active > lanes * batches:
                raise ValueError("Invalid occupancy")
            levels.append([name, w, count, batches, active, tails,
                           f"{median(float(r[7]) for r in group):.8f}"])
            calls += count
            packets += batches
            live += active
            scalar += tails
        if name.startswith("periodic") and direct != n**3 * b**3 * near:
            raise ValueError("Unexpected periodic direct count")
        useful = products(p) * calls
        issued = products(p) * (packets * lanes + scalar)
        work.append([name, n, p, s, b, near, direct, calls, packets, live, scalar, useful, issued,
                     *(f"{f:.8f}" for f in fractions)])
    write("levels", "case boxes_per_axis calls packets live scalar fraction_of_solve", levels)
    write("phases", "case n degree separation2 leaf near direct_pairs translations packets live "
          "scalar useful_products padded_products upward root shift m2l direct evaluate gauge", work)


if __name__ == "__main__":
    with Path(sys.argv[1]).open() as stream:
        ref = {(r["boundary"], int(r["n"]), r["method"]): r for r in csv.DictReader(stream)
               if r["order"] == "4"}
    analyze(read("production.log"), read("phases.log"), ref, int(sys.argv[2]))
