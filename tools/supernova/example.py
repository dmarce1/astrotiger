"""Reproduce the controlled example or process an OctoII O2TRAC01 file."""

import argparse
import csv
from dataclasses import asdict
import json
from math import sqrt, ulp
from pathlib import Path

import numpy as np

from .. import physical_constants as pc

from .artis import export
from .ejecta import History, Trace, remap
from .transport import C, DAY, light_curve, line_847, spectrum

SUN = pc.SOLAR_MASS


def fixture():
    """Prescribed thermodynamics for three expanding shells and one remnant."""
    times = np.array([0., .05, 1., 2., 4., 10., 30., 100.])
    edges = [0., 6.e8, 1.e9, 1.5e9]
    traces = []
    for i, (mass, rho, peak) in enumerate(((.65, 1.e7, 5.e9), (.45, 4.e6, 3.4e9),
                                           (.25, 1.e6, 1.e9), (.05, 1.e7, 1.e8))):
        rows = np.zeros((len(times), 10))
        if i == 3:
            rows[:, 6:] = rho, peak, 1.e16, -1.e17
        else:
            lo, hi = edges[i:i+2]
            # Sample at the rms speed of a uniform-density velocity shell.
            v = sqrt(.6 * (hi**5-lo**5)/(hi**3-lo**3))
            rows[:, 0] = times*v
            rows[:, 3] = v
            rows[:2, 6:8] = rho, peak
            rows[2:, 6] = 8.e4/times[2:]**3
            rows[2:, 7] = 1.e9/times[2:]
            rows[:, 8] = 1.e8*rows[:, 7]
            rows[:, 9] = -1.e16/np.maximum(times, 1.)
        traces.append(Trace(i, mass*SUN, {"c12": .5, "o16": .5}, rows))
    return times, traces, edges


def _line_bins(model):
    # Only the outermost Ni/Co source sets the maximum projected speed.
    speed = next((float(edge) for edge, shell in zip(reversed(model.edges), reversed(model.isotopes))
                  if shell.get("ni56") or shell.get("co56")), 0.)
    # Retain the 740–956 keV grid. Match line_847's velocity mapping at its edges.
    offset = 847 - 740
    while C * (offset / 847.) < speed:
        offset += 2
    bins = range(847 - offset, max(956, 847 + offset) + 1, 2)
    if bins[0] == 0:
        # line_847 requires positive energies. This endpoint still maps to -c.
        return [ulp(847.) / 4, *bins[1:]]
    return bins


def write(directory, model, *, artis=False):
    """Write inventories, a bolometric light curve and two time series of spectra."""
    directory = Path(directory)
    directory.mkdir(parents=True)
    profile = model.edges, model.masses, model.isotopes
    with (directory/"ejecta.json").open("x") as f:
        json.dump(asdict(model), f, indent=2, allow_nan=False)
    curve = light_curve(*profile, [*range(1, 41), 60, 80, 100, 120, 150, 200])
    with (directory/"light_curve.csv").open("x") as f:
        writer = csv.DictWriter(f, fieldnames=asdict(curve[0]))
        writer.writeheader()
        writer.writerows(asdict(e) for e in curve)
    with (directory/"continuum.csv").open("x") as f:
        writer = csv.writer(f)
        writer.writerow(["day", "angstrom", "erg_s_angstrom"])
        wave = range(1000, 25001, 50)
        for e in curve:
            if e.radius is not None:
                writer.writerows((e.day, w, y) for w, y in zip(wave, spectrum(e, wave)))
    with (directory/"co56.csv").open("x") as f:
        writer = csv.writer(f)
        writer.writerow(["day", "lower_keV", "upper_keV", "photons_s"])
        bins = _line_bins(model)
        for day in (10., 30., 60., 100., 200.):
            line = line_847(*profile, day, bins)
            writer.writerows((day, lo, hi, y) for lo, hi, y in zip(bins, bins[1:], line))
    if artis:
        export(directory/"artis", *profile, day=model.age_s/DAY)
    return max(curve, key=lambda e: e.luminosity)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="new output directory")
    parser.add_argument("--history", type=Path, help="O2TRAC01 file (default uses synthetic data)")
    parser.add_argument("--edges", nargs="+", type=float, help="shell edges in cm/s from zero")
    parser.add_argument("--explosion-s", type=float, default=0.)
    parser.add_argument("--origin", nargs=3, type=float, default=(0., 0., 0.), help="cm at explosion")
    parser.add_argument("--bulk", nargs=3, type=float, default=(0., 0., 0.), help="cm/s")
    parser.add_argument("--artis", action="store_true", help="also export ARTIS model inputs")
    parser.add_argument("--freeze-cold", action="store_true", help="explicitly hold X below 1e7 K")
    args = parser.parse_args()
    if args.history:
        if not args.edges:
            parser.error("Supply --edges for the actual ejecta")
        traces = History(args.history)
        times, edges = traces.times, args.edges
    else:
        if args.edges:
            parser.error("--edges requires --history")
        print("Synthetic shell fixture")
        times, traces, edges = fixture()
    model = remap(times, traces, edges, explosion_s=args.explosion_s, origin=args.origin,
                  bulk=args.bulk, freeze_cold=args.freeze_cold)
    peak = write(args.output, model, artis=args.artis)
    print(json.dumps(model.diagnostics, indent=2))
    print(f"Ejected Ni-56 {model.yields_g['ni56']/SUN:.8g} Msun")
    print("Ni-56 by velocity shell (Msun)", [shell.get("ni56", 0.)/SUN for shell in model.isotopes])
    print(f"Sampled peak at day {peak.day:g}, L = {peak.luminosity:.8g} erg/s")


if __name__ == "__main__":
    main()
