#!/usr/bin/env python3
"""Generate an isolated two-site replay of the 171-step sheet rejection."""

from pathlib import Path
import argparse

from amr_mhd_stages import replace_once


def generate(source, output):
    text = source.read_text()
    text = replace_once(text, '#include "amr_mhd_sheet.hpp"',
                        '#include "amr_mhd_sheet.hpp"\n#include "amr_mhd_projection.hpp"')
    # Replay the prefix once. Seed the two solvers with that exact state
    # before the previously rejected interval. Only the suffix is paired.
    text = replace_once(text, """    if (d::sites() > 1)
        serial.emplace(grid);""", """    require(d::sites() == 2 && mixed && checkpoint > 171,
        "projection replay requires two sites and mixed checkpoint beyond 171");""")
    text = replace_once(text, "            double referenceDt = 0;", """            if (step == 171) {
                serial.emplace(grid);
                reference = actual;
            }
            double referenceDt = 0;""")
    text = replace_once(text, "        failed = {};", """        failed = {};
        std::fprintf(stderr, "Replay step=%u owner=%d\\n", step, int(&mesh == &grid && serial));""")
    text = replace_once(text, "        if (serial)\n            identical(*serial, grid, &mesh",
                        """        if (step >= 171) {
            double const dt = sheet_probe::retry(mesh, report, failed, stepOnce);
            if (dt > 0)
                return dt;
        }
        if (serial)
            identical(*serial, grid, &mesh""")
    with output.open("x") as file:
        file.write(text)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    generate(Path(__file__).resolve().parents[1] / "tests/check_amr_mhd_volume.cpp", args.output)
