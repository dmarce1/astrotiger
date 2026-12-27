"""Check AstroTiger profiles and measure errors against independent transport data."""
import argparse
import csv
from pathlib import Path
import re

import numpy as np

import gaussian
import planar
from exchange import exchange
from run import CASES, EXTRA, label


def columns(table, fields):
    return np.column_stack([table[key] for key in fields])


def relative(a, b, background=0):
    """Relative spatial L1 with Euclidean norm for vector fields."""
    norm = lambda v: np.linalg.norm(v, axis=1).sum() if v.ndim == 2 else np.abs(v).sum()
    return norm(a - b) / norm(b - background)


def target(case, data, fine):
    name, n, t = case
    if name.startswith("streaming_"):
        return columns(data, ("E_ref", "Fx_ref", "Fy_ref", "Fz_ref"))
    if name == "gaussian_pulse":
        return gaussian.slab(64, 512, t) if fine else gaussian.slab(32, 256, t)
    if name == "gaussian_diffusion":
        return gaussian.cube(n, 64, 512) if fine else gaussian.cube(n, 32, 256)
    if name == "marshak":
        return np.loadtxt("marshak_ref.txt").reshape(2, n, 3)[int(fine)]
    if name == "radiation":
        return exchange(32, 256, 2) if fine else exchange(16, 128, 1)
    if name == "line_source":
        return planar.line(n, data, 128 if fine else 96)[2][:, None]
    return planar.rays(name, n, data, 8 if fine else 4)


def check_mean(name, data, exact):
    if name == "radiation":
        for fields in (columns(data, ("E", "F", "gas_energy", "gas_momentum")), exact):
            np.testing.assert_allclose(fields.mean(axis=0)[:2] + fields.mean(axis=0)[2:],
                                       [.01015, .01], atol=2e-12, rtol=0)
    if name.startswith("gaussian_"):
        mean = (1e-4 + np.sqrt(2 * np.pi) * .05 if name == "gaussian_pulse"
                else 1 + .01 * (.1 * np.sqrt(np.pi))**3)
        np.testing.assert_allclose([data["E"].mean(), exact[:, 0].mean()], mean,
                                   atol=1e-10, rtol=0)
        np.testing.assert_allclose(exact[:, 1:].mean(axis=0), 0, atol=1e-12)


def compare(case, writer, cuts):
    name, n, t = case
    root = Path("profiles", label(case))
    expected = {"gaussian_diffusion": n**3, "crossing_beams": 4*n*n,
                "line_source": n*n, "single_shadow": n*((3*n+2)//5),
                "double_shadow": n*((3*n+2)//5)}.get(name, n)
    energy_bg = {"gaussian_diffusion": 1., "gaussian_pulse": 1.e-4}.get(name, 0.)
    is_line = name == "line_source"
    values = []
    for rank in range(1, 5):
        log = (root / f"m{rank}.log").read_text()
        steps = int(re.search(r"steps=(\d+)", log)[1])
        table = np.genfromtxt(root / f"{name}_m{rank}.csv", names=True, delimiter=",")
        if len(table) != expected or not all(np.isfinite(table[k]).all() for k in table.dtype.names):
            raise ValueError(f"Invalid profile for {case} M{rank}")
        flux = [k for k in ("F", "Fx", "Fy", "Fz") if k in table.dtype.names]
        coords = columns(table, [k for k in ("x", "y", "z") if k in table.dtype.names])
        if np.any(np.linalg.norm(columns(table, flux), axis=1) > table["E"]*(1+2.e-10)):
            raise ValueError(f"Unphysical flux for {case} M{rank}")
        if rank == 1:
            original = coords
            ref = target(case, table, True)
            low = target(case, table, False)
            if not np.isfinite(ref).all() or not np.isfinite(low).all():
                raise ValueError(f"Invalid reference for {case}")
            ref_change = (4/n * np.abs(low - ref).sum() if is_line else
                          relative(low[:, 0], ref[:, 0], energy_bg))
        else:
            np.testing.assert_array_equal(coords, original)
        check_mean(name, table, ref)
        gas = gas_momentum = flux_error = ""
        if is_line:
            x, measured, _ = planar.line(n, table, 128)
            error = 4/n * np.abs(measured - ref[:, 0]).sum()
        else:
            measured = table["E"]
            error = relative(measured, ref[:, 0], energy_bg)
            flux_error = relative(columns(table, flux), ref[:, 1:1+len(flux)])
            if "material" in table.dtype.names:
                gas = relative(table["material"], ref[:, 2])
            if "gas_energy" in table.dtype.names:
                gas = relative(table["gas_energy"], ref[:, 2])
                gas_momentum = relative(table["gas_momentum"], ref[:, 3])
        writer.writerow((name, n, t, rank, steps, "cdf_l1" if is_line else "relative_l1",
                         error, ref_change, flux_error, gas, gas_momentum))
        values.append(measured)
    # Compact diagnostic cuts, independent of the domain used for the norms.
    if is_line:
        axis = x
    elif name == "streaming_wave":
        axis = table["phase_index"] / n
    else:
        axis = table["x"]
    select = np.ones(len(axis), dtype=bool)
    if name.endswith("shadow") or name == "crossing_beams":
        target_y = 1. if name == "crossing_beams" else 0.
        select = table["y"] == table["y"][np.argmin(abs(table["y"] - target_y))]
    elif name == "gaussian_diffusion":
        select = (table["y"] == 1/n) & (table["z"] == 1/n)
    for i in np.flatnonzero(select):
        cuts.writerow((name, n, t, axis[i], ref[i, 0], *(v[i] for v in values)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--extra", action="store_true")
    parser.add_argument("--pulse-time", type=float, default=.2)
    args = parser.parse_args()
    with open("errors.csv", "w") as out, open("cuts.csv", "w") as traces:
        writer, cuts = csv.writer(out, lineterminator="\n"), csv.writer(traces, lineterminator="\n")
        writer.writerow(("case", "width", "time", "model", "steps", "metric", "error",
                         "reference_change", "flux_relative_l1", "material_relative_l1",
                         "gas_momentum_relative_l1"))
        cuts.writerow(("case", "width", "time", "coordinate", "reference", "M1", "M2", "M3", "M4"))
        cases = CASES + (EXTRA if args.extra else [])
        if args.pulse_time != .2:
            cases.append(("gaussian_pulse", 256, args.pulse_time))
        for case in cases:
            print("Checking", label(case), flush=True)
            compare(case, writer, cuts)
