"""Add two read-only observers to a private copy of the puncture driver."""

from pathlib import Path
import sys


def instrument(source):
    anchors = [
        ("#include <array>", "#include <array>\n#include <bit>"),
        ("#include <cstddef>", "#include <cstddef>\n#include <fstream>"),
        ("#include <stdexcept>", "#include <stdexcept>\n#include <string>"),
        ("void record(std::ostream", '#include "puncture_capture.ipp"\n\nvoid record(std::ostream'),
    ]
    for old, new in anchors:
        if source.count(old) != 1:
            raise ValueError(f"Check updated puncture driver near {old}")
        source = source.replace(old, new)
    rows = source.splitlines(keepends=True)
    sites = [i for i, s in enumerate(rows) if s.strip() == "record(*history, result);"]
    if len(sites) != 2:
        raise ValueError("Expected exactly two puncture history sites")
    for i in sites:
        rows[i] += rows[i].replace("record(*history, result);", "capture(mesh, u, result);")
    return "".join(rows)


if __name__ == "__main__":
    dst = Path(sys.argv[1])
    src = Path("src/schwarzschild_puncture.cpp")
    if dst.resolve() == src.resolve():
        raise ValueError("Supply a separate output path")
    dst.write_text(instrument(src.read_text()))
