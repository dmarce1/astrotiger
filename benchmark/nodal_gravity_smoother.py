"""Compare scalar and SIMD gravity smoothing with the same SIMD stellar executable."""

import os

from nodal_gravity_timing import compare_kernel, timed


def measure(binary, smoother, case):
    os.environ["ASTROTIGER_GRAVITY_SMOOTHER"] = smoother
    row = timed(binary, *case)
    width = int(row["smoother_width"])
    if width < 1 or (width == 1) != (smoother == "scalar"):
        raise ValueError(f"{case} unexpected {smoother} smoother width {width}")
    if int(row["simd_width"]) < 2 or int(row["simd_elements"]) <= 0:
        raise ValueError(f"{case} expected SIMD hydro in both runs")
    # James performs two 24-cycle solves, each with pre- and post-smoothing.
    if int(row["smoother_calls"]) != 96 * int(row["field_solves"]):
        raise ValueError(f"{case} unexpected smoother count {row['smoother_calls']}")
    if not 0 < float(row["smoother_s"]) <= float(row["gravity_s"]):
        raise ValueError(f"{case} invalid smoother time {row['smoother_s']}")
    return row


if __name__ == "__main__":
    compare_kernel(__doc__, measure, phases=("smoother", "gravity", "hydro", "advance"),
                   mode_column="smoother", counters=("smoother_width", "smoother_calls"), repeats=4)
