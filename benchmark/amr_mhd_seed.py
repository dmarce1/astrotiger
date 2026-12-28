#!/usr/bin/env python3
"""Generate an isolated run that saves the step-201 sheet before the step-202 veto."""

import argparse
from pathlib import Path

import amr_mhd_continue
from amr_mhd_stages import replace_once


def generate(root, output):
    amr_mhd_continue.generate(root, output, extended=True)
    target = output / "continuation.cpp"
    text = replace_once(target.read_text(), '#include "amr_mhd_projection.hpp"',
                        '#include "amr_mhd_projection.hpp"\n#include "amr_mhd_stage_seed.hpp"')
    call = "            double referenceDt = 0;"
    text = replace_once(text, call, """            if (step == 201)
                sheet_seed::save(grid, time);
""" + call)
    target.write_text(text)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    generate(Path(__file__).resolve().parents[1], args.output.resolve())
