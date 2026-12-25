"""Compare scalar and SIMD stellar surface updates with SIMD gravity and interior DG."""

import os

from nodal_gravity_timing import compare_kernel, timed


def measure(binary, surface_mode, case):
    os.environ["ASTROTIGER_SURFACE"] = surface_mode
    row = timed(binary, *case)
    width, packs = int(row["surface_width"]), int(row["surface_packs"])
    if surface_mode == "scalar":
        if width != 1 or packs != 0:
            raise ValueError(f"{case} expected scalar surface, got width {width}, packs {packs}")
    elif width < 2 or width != int(row["simd_width"]) or packs <= 0:
        raise ValueError(f"{case} expected SIMD surface, got width {width}, packs {packs}")
    if int(row["simd_width"]) < 2 or int(row["simd_elements"]) <= 0:
        raise ValueError(f"{case} expected SIMD interior DG in both runs")
    if not 0 < float(row["surface_s"]) <= float(row["hydro_s"]):
        raise ValueError(f"{case} invalid surface time {row['surface_s']}")
    return row


if __name__ == "__main__":
    os.environ["ASTROTIGER_GRAVITY_SMOOTHER"] = "simd"
    # The original surface column counts gas-bearing FV elements.
    compare_kernel(__doc__, measure, phases=("surface", "hydro", "gravity", "advance"),
                   mode_column="surface_mode", counters=("surface_width", "surface_packs"),
                   extra=("surface",), repeats=6)
