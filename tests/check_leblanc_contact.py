#!/usr/bin/env python3
"""Compare measured LeBlanc contact faces with the analytic Riemann solution."""

import math
import subprocess
import sys


def check(driver, problem, width, time, adaptive=False):
    args = [driver, "--hpx:threads=1", "--hpx:use-process-mask", "--output.enabled=false",
            f"--run.problem={problem}", f"--grid.cellsPerAxis={width}", f"--run.finalTime={time}"]
    if adaptive:
        args += ["--grid.order=1", "--amr.layout=octree", "--amr.levels=1", "--amr.ratio=2",
                 "--amr.blockSize=2", "--amr.regridInterval=0", "--amr.subcycle=false",
                 "--amr.partition=level", "--amr.distributed=false"]
    output = subprocess.check_output(args, text=True)
    rows = [line for line in output.splitlines() if line.startswith(f"case={problem} ")]
    if len(rows) != 1:
        raise RuntimeError(f"Expected a single final report for {problem}\n{output}")
    print(rows[0], flush=True)
    fields = dict(word.split("=", 1) for word in rows[0].split())
    if int(fields["nx"]) != width or float(fields["t"]) != time:
        raise RuntimeError("Unexpected grid or final time")
    if adaptive != ("fine_cells" in fields):
        raise RuntimeError("Unexpected uniform or AMR driver")
    if adaptive and not 0 < int(fields["fine_cells"]) < int(fields["cells"]):
        raise RuntimeError("Expected both coarse and refined planes")

    # Guermond et al., SIAM J. Sci. Comput. 40 (2018), section 5.4, Table 4.
    # The initial diaphragm at x=3 is over six cells away for width=90, t=1.
    exact = 3 + 0.621838671391735 * time
    if not math.isclose(float(fields["contact_exact"]), exact, rel_tol=0, abs_tol=1e-8):
        raise RuntimeError(f"Incorrect reference position, expected {exact}")
    measured = float(fields["contact_x"])
    if not abs(measured - exact) < 9 / width:
        raise RuntimeError(f"Contact at {measured} is at least one base cell from {exact}")


if __name__ == "__main__":
    driver = sys.argv[1]
    check(driver, "leblanc", 90, 1)
    check(driver, "leblanc", 360, 0.5)
    check(driver, "leblanc_3d", 24, 6)
    check(driver, "leblanc_3d", 12, 6, adaptive=True)
    check(driver, "leblanc_3d", 24, 4, adaptive=True)
