"""Run the ten Sagan stellar cases serially with scalar and SIMD multigrid binaries."""

import csv
import math
import os
import subprocess
import sys


CASES = (("discrete", "wb"), ("kick", "wb"), ("boost", "wb"),
         ("spin", "spinwb"), ("spin", "auto"))
KEYS = ("flux", "M", "initial", "mode", "duration", "cfl")
METRICS = ("step", "stages", "retries", "interior", "limited", "peak_drho",
           "peak_mass_balance", "peak_energy_balance")
TOL = 3e-14


def run(binary, flux, initial, mode, *, side=8, duration=0.1, steps=None):
    args = [binary, flux, str(side), initial, mode, str(duration), "0.24",
            "neighbor", "angular", "directed"]
    output = subprocess.check_output(args, text=True, env=dict(os.environ, OMP_NUM_THREADS="1"))
    rows = list(csv.DictReader(output.splitlines()))
    if not rows:
        raise ValueError(f"{args} produced no data")
    row = rows[-1]
    if ([row[k] for k in KEYS[:4]] != args[1:5] or float(row["duration"]) != duration
            or float(row["cfl"]) != 0.24 or float(row["t_dyn"]) != duration
            or [row[k] for k in ("policy", "momentum", "scheme")] != args[7:]):
        raise ValueError(f"{args} returned a different case or stopped early")
    if steps is None:
        steps = 5 if initial == "spin" else 4
    if (int(row["step"]), int(row["stages"]), int(row["retries"])) != (steps, 10 * steps, 0):
        raise ValueError(f"{args} expected {steps} full SSPRK(10,4) steps without retries")
    for name in ("peak_mass_balance", "peak_energy_balance"):
        if not 0 <= float(row[name]) <= TOL:
            raise ValueError(f"{args} {name} = {row[name]}")
    drift = float(row["peak_drho"])
    moving = initial in ("kick", "boost")
    if not math.isfinite(drift) or not (drift > 0.01 if moving else 0 <= drift <= TOL):
        raise ValueError(f"{args} unexpected peak density change {drift}")
    return row


def check_pair(a, b):
    case = " ".join(a[key] for key in KEYS)
    if any(a[key] != b[key] for key in KEYS):
        raise ValueError(f"{case} mismatched scalar and SIMD runs")
    if int(a.get("simd_elements", 0)) != 0:
        raise ValueError(f"{case} scalar control used SIMD")
    if int(b["simd_width"]) <= 1 or not 0 < int(b["simd_elements"]) <= int(b["interior"]):
        raise ValueError(f"{case} expected multi-lane DG work in the SIMD run")
    if a["interior"] != b["interior"] or a["limited"] != b["limited"]:
        raise ValueError(f"{case} different DG classification or number of limited faces")
    if not math.isclose(float(a["peak_drho"]), float(b["peak_drho"]), rel_tol=1e-10, abs_tol=TOL):
        raise ValueError(f"{case} peak density changes differ {a['peak_drho']} vs {b['peak_drho']}")
    result = {name: b[name] for name in (*KEYS, "simd_width", "simd_elements")}
    extra = ()
    if "peak_binding_correction" in a or "peak_binding_correction" in b:
        extra = ("peak_binding_correction", "outside_expansion")
        for row in (a, b):
            if row["outside_expansion"] != "0":
                raise ValueError(f"{case} mass outside multipole expansion")
            if not math.isfinite(float(row["peak_binding_correction"])):
                raise ValueError(f"{case} invalid Hermite binding correction")
    for name in METRICS + extra:
        result[f"scalar_{name}"] = a[name]
        result[f"simd_{name}"] = b[name]
    return result


def compare(scalar, simd, flux, initial, mode):
    return check_pair(run(scalar, flux, initial, mode), run(simd, flux, initial, mode))


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit("Usage: nodal_gravity_compare.py SCALAR_BINARY SIMD_BINARY OUTPUT_CSV")
    scalar, simd, output = sys.argv[1:]
    results = [compare(scalar, simd, flux, initial, mode)
               for initial, mode in CASES for flux in ("LLF", "HLLC")]
    with open(output, "w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=results[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)
