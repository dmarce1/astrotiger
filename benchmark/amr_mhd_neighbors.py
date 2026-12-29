#!/usr/bin/env python3
"""Capture or replay the private step-238 sheet pressure deficit."""

import argparse
from pathlib import Path

import amr_mhd_pressure
from amr_mhd_stages import replace_once


def generate(root, output, *, capture=False, fine_only=False):
    amr_mhd_pressure.generate(root, output)
    target = output / "continuation.cpp"
    text = target.read_text()
    if capture:
        call = "            double referenceDt = 0;"
        text = replace_once(text, call, """            if (step == 237)
                sheet_seed::save(grid, time, sheet_seed::transferred);
""" + call)
    else:
        text = replace_once(text, '#include "amr_mhd_projection_balance.hpp"',
                            '#include "amr_mhd_projection_neighbors.hpp"')
        text = replace_once(text, "sheet_seed::load(grid)",
                            "sheet_seed::load(grid, sheet_seed::transferred)")
        text = replace_once(text, "step = 201;", "step = 237;")
        text = replace_once(text, "checkpoint > 201", "patchTransfer && checkpoint > 237")
        text = replace_once(text, "mixed checkpoint beyond 201", "transfer checkpoint beyond 237")
        text = replace_once(text, "Permit a bounded same-patch energy transfer",
                            "Permit a bounded face-neighbor transfer")
        text = replace_once(text, "sheet_pressure::retry(mesh,",
                            f"sheet_pressure::retry<sheet_pressure::Adjacent<{str(not fine_only).lower()}>>(mesh,")
    target.write_text(text)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--capture", action="store_true")
    parser.add_argument("--fine-only", action="store_true")
    args = parser.parse_args()
    generate(Path(__file__).resolve().parents[1], args.output.resolve(), capture=args.capture,
             fine_only=args.fine_only)
