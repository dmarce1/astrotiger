"""Compare two M4 slabs, showing the small spectral changes relative to the initial bands."""

import numpy as np

from charts import limits, plot
from slices import GOLD, MINT, MUTED, WHITE, canvas, field, label


def samples(folder):
    budgets = np.loadtxt(folder / "pairs_budget.csv", delimiter=",", skiprows=1).reshape(2, -1, 8)
    times = budgets[0, :, 2]
    steps = len(times)
    if not (times[0] == 0 and times[-1] == .0005 and np.all(np.diff(times) > 0)
            and np.array_equal(times, budgets[1, :, 2]) and np.isfinite(budgets).all()
            and (budgets[:, :, 5:] <= [2.e-13, 1.e-10, 1.e-10]).all()
            and budgets[0, -1, 3] > 0 and budgets[1, -1, 3] < .02):
        raise ValueError("Incomplete or unbalanced pair simulation")
    spectra = []
    for k, name in enumerate(("empty", "seeded")):
        table = np.loadtxt(folder / f"pairs_{name}.csv", delimiter=",", skiprows=1).reshape(steps, 64, 10)
        if not (np.isfinite(table).all() and (table[:, :, 0] == np.arange(steps)[:, None]).all()
                and (table[:, :, 1] == times[:, None]).all() and (table[:, :, 4:] > 0).all()
                and np.allclose(table[:, :, 3].mean(axis=1), budgets[k, :, 3], rtol=1.e-12, atol=1.e-18)):
            raise ValueError("Invalid pair fields")
        energy = table[:, :, 4:]
        spectra.append(100*(energy/energy[0] - 1))
    return times, budgets[:, :, 3], np.asarray(spectra)


def pairs(folder):
    times, abundance, bands = samples(folder)
    change = (abundance - abundance[:, :1]) * np.array([[1.e7], [1.e5]])
    scale = max(.1, np.ceil(np.max(np.abs(bands))*10)/10)
    bounds = [limits(row) for row in change]
    scaled = times*1.e4
    for i, time in enumerate(scaled):
        image, draw = canvas("When light becomes matter", "AstroTiger   /   M4   ·   64 cells   ·   6 photon bands", time)
        label(draw, 975, 48, "Time in 10⁻⁴ units", 18, MUTED, "rm")
        for k, (color, text, power) in enumerate(((MINT, "No positrons initially", "10⁻⁷"),
                                                 (GOLD, "Initial abundance 0.02", "10⁻⁵"))):
            x = 132 + k*607
            label(draw, x, 122, text, 21, color, bold=True)
            label(draw, x+469, 122, f"z = {abundance[k,i]:.6g}", 18, WHITE, "rm")
            for row, band in enumerate(("8 – ∞", "4 – 8", "2 – 4", "1 – 2", "0.5 – 1", "0 – 0.5")):
                y = 153+row*31
                label(draw, x-14, y+14, band, 17, MUTED, "rm")
                image.paste(field(bands[k,i,:,5-row][None, :], scale, (469, 29), "RdBu_r", -scale), (x,y))
            label(draw, x, 360, "x = 0", 16, MUTED)
            label(draw, x+469, 360, "x = 1", 16, MUTED, "rm")
            label(draw, x+235, 360, "Slab position", 16, MUTED, "mm")
            plot(draw, (x, 454, x+469, 599), f"Change in mean positron abundance   /   {power}",
                 scaled[:i+1], 5., [("", color, change[k,:i+1])], bounds[k],
                 "Time   /   10⁻⁴")
        label(draw, 48, 694, "Band energy change", 17, MUTED)
        image.paste(field(np.linspace(0., 1., 192)[None,:], 1., (192, 13), "RdBu_r"), (332,688))
        label(draw, 321, 694, f"−{scale:g}%", 17, WHITE, "rm")
        label(draw, 535, 694, f"+{scale:g}%", 17, WHITE)
        label(draw, 618, 694, "hν / kT", 17, MUTED)
        yield image
