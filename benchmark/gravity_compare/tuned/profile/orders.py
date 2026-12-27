"""Periodic 64^3 accuracy probe. Zero Green derivatives above a shell's order.

This leaves the full kernel in place. The reduced count is a projection for a
specialized implementation, not a measurement of executed instructions.
"""

import csv
from itertools import product
import math
from pathlib import Path
import subprocess
import sys

from report import products


def generate(source):
    def change(marker, replacement):
        nonlocal source
        if source.count(marker) != 1:
            raise ValueError(f"Review solver marker {marker!r}")
        source = source.replace(marker, replacement)

    change("namespace gravity::detail {", """int cut10, cut8, cut6;
namespace gravity::detail {""")
    change("Geometry const& table;", "Geometry const& table;\n        std::vector<Green> probe;")
    change("folded ? folded->green : table.green;\n            auto& w",
           "folded ? folded->green : probe;\n            auto& w")
    change("setupDirect(tune.smooth);", """setupDirect(tune.smooth);
            probe = table.green;
            for (std::size_t k = 0; k < probe.size(); ++k) {
                int const r2 = norm2(table.reflections[k].distance);
                int const p = r2 >= cut6 ? 6 : r2 >= cut8 ? 8 : r2 >= cut10 ? 10 : 12;
                for (int i = Basis::fullCount(p); i < Basis::full; ++i)
                    probe[k][i] = 0;
            }""")
    # The probe only uses this specialization.
    start = source.index("    if (dimensions == 2)\n        return std::make_unique<Tree<2, 12>>")
    end = source.index("\n}\n", start)
    return source[:start] + """    if (dimensions != 3 || !periodic || tune.degree != 12 ||
        tune.separation2 != 9 || n != 64 || tune.leaf != 4 || !tune.smooth)
        throw std::invalid_argument("Unexpected probe options");
    return std::make_unique<Tree<3, 12>>(n, periodic, tune);""" + source[end:]


def project(a, b, c):
    # Unchanged folded levels, followed by both ordinary levels.
    count = (2**6 + 4**6) * products(12)
    shells = [0] * 4
    for parent in product(range(-2, 3), repeat=3):
        if sum(x*x for x in parent) >= 9:
            continue
        for child in product(range(2), repeat=3):
            r2 = sum((2*x-y)**2 for x, y in zip(parent, child))
            if r2 >= 9:
                shells[(r2 >= a) + (r2 >= b) + (r2 >= c)] += 1
    if sum(shells) != 651:
        raise ValueError("Wrong number of displacements")
    count += (8**3 + 16**3) * sum(n * products(12-2*i) for i, n in enumerate(shells))
    return [*shells, count]


def analyze():
    with (Path(__file__).resolve().parent.parent / "results.csv").open() as stream:
        ref = {r["method"]: (float(r["phi_l2"]), float(r["g_l2"]))
               for r in csv.DictReader(stream)
               if r["boundary"] == "periodic" and r["n"] == "64" and r["order"] == "4"}
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow("cut10 cut8 cut6 degree12 degree10 degree8 degree6 projected_products "
                 "phi_l2 g_l2 passed".split())
    for a, b, c in [(99, 99, 99), (25, 99, 99), (16, 99, 99), (13, 99, 99), (11, 99, 99),
                    (16, 25, 99), (13, 25, 99), (13, 20, 99), (11, 18, 99),
                    (16, 25, 36), (13, 20, 32), (11, 18, 29)]:
        result = subprocess.check_output(["./orders", str(a), str(b), str(c)], text=True)
        phi, g = map(float, result.split())
        if a == 99 and not all(math.isclose(value, expect, rel_tol=1e-7, abs_tol=1e-14)
                               for value, expect in zip((phi, g), ref["fmm4"])):
            raise ValueError("Changed degree-12 control")
        out.writerow([a, b, c, *project(a, b, c), phi, g, int(phi <= ref["mg"][0] and g <= ref["mg"][1])])


if __name__ == "__main__":
    if len(sys.argv) == 2:
        print(generate(Path(sys.argv[1]).read_text()))
    else:
        analyze()
