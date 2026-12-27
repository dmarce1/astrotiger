"""Rescore the DG3 and DG4 t=0.2 shear mass fractions against a uniform burn.

By default only the single-zone reference uses atol_spec=1e-13. The choices
default, tight and ref correspond to the rows in dg_burn_partition.csv.
"""

import argparse
import csv
import math
from pathlib import Path


def rows(name):
    with (Path(__file__).parent / name).open(newline="") as stream:
        return list(csv.DictReader(stream))


def components(rms, mean, shift, norm):
    # The constant part changes by original - target at every point.
    # The remaining spatial variance is independent of the reference.
    mean_norm = math.hypot(*mean)
    variance = (rms - mean_norm) * (rms + mean_norm)
    if not math.isfinite(variance) or variance < 0:
        raise ValueError("Mean exceeds RMS in the archived shear measurements")
    shifted = [m + d for m, d in zip(mean, shift)]
    return math.hypot(*shifted) / norm, math.sqrt(variance) / norm


def study(grid, reference):
    runs, means = {
        "default": ("dg_reacting_02.csv", "dg_burn_bias_default.csv"),
        "tight": ("dg_reacting_tight.csv", "dg_burn_bias.csv"),
    }[grid]
    burns = {r["setting"]: r for r in rows("dg_burn_partition.csv") if r["calls"] == "1"}
    species = [k for k in burns[grid] if k.startswith("X_")]
    if len(species) != 13:
        raise ValueError("Expected aprox13 abundances")
    original = [float(burns[grid][k]) for k in species]
    target = [float(burns[reference][k]) for k in species]
    shift = [x - y for x, y in zip(original, target)]
    original_norm = math.hypot(*original)
    norm = math.hypot(*target)
    errors = {
        (r["order"], r["width"]): float(r["rel_l2"])
        for r in rows(runs) if r["block"] == "nuclear_X"
    }
    samples = rows(means)
    lookup = {(row["order"], row["width"]): row for row in samples}
    keys = [(p, n) for p in ("3", "4") for n in ("4", "8", "16")]
    if len(samples) != len(keys) or lookup.keys() != set(keys):
        raise ValueError("Expected both orders on all three nested meshes")
    for order, width in keys:
        row = lookup[order, width]
        mean = [float(row["mean_error_" + k]) for k in species]
        bias, spread = components(errors[order, width] * original_norm, mean, shift, norm)
        # The default run also advanced an initially uniform parcel without
        # hydro using two burn calls at half of each accepted timestep.
        replay = None
        if grid == "default":
            parcel = [float(row["parcel_" + k]) for k in species]
            replay = math.dist(parcel, target) / norm
        yield int(order), int(width), math.hypot(bias, spread), bias, spread, replay


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--grid", choices=("default", "tight"), default="default")
    parser.add_argument("--reference", choices=("default", "tight", "ref"), default="tight")
    args = parser.parse_args()
    previous = {}
    print("order,width,rel_l2,order_l2,mean_rel_l2,variation_rel_l2,variation_order,parcel_rel_l2")
    for order, width, error, bias, spread, replay in study(args.grid, args.reference):
        rate = variation_rate = ""
        if order in previous:
            e0, s0 = previous[order]
            rate = f"{math.log2(e0 / error):.8f}"
            variation_rate = f"{math.log2(s0 / spread):.8f}"
        parcel = "" if replay is None else f"{replay:.12e}"
        print(f"{order},{width},{error:.12e},{rate},{bias:.12e},"
              f"{spread:.12e},{variation_rate},{parcel}")
        previous[order] = error, spread
