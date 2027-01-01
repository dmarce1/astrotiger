"""Compare central density amplitudes over equal portions of an isolated TOV run."""
import argparse
import json
from pathlib import Path

import numpy as np

from history import Run
from render import description, encode, frames


def envelope(ms, center, start):
    """After startup, preserve the mean drift separately from detrended motion."""
    x = ms[start:]
    y = 100 * (center[start:] / center[0] - 1)
    width = len(x) // 2
    if width < 30:
        raise ValueError("Need two comparable windows after startup")
    def sample(s):
        t, z = x[s], y[s]
        drift = np.polyval(np.polyfit(t, z, 1), t)
        residual = z - drift
        return dict(start=t[0], end=t[-1], mean=z.mean(), peak_to_peak=np.ptp(residual),
                    rms=np.sqrt(np.mean(residual**2)))
    return [sample(slice(0, width)), sample(slice(-width, None))]


def make(prefix, stats, output):
    run = Run(prefix, stats)
    if run.case or run.n != 46 or run.h != .285 or run.edge != 72 or run.step[-1] <= 304:
        raise ValueError("Expected a longer run with the original isolated star grid")
    report = run.audit()
    first, last = envelope(run.ms, run.center, np.searchsorted(run.step, 304, side="right"))
    print(json.dumps([report, first, last], allow_nan=False, indent=2), flush=True)
    info = description(run, report)
    name = "bsk24_1_tov_long"
    info.update(id=name, original="bsk24_1_tov", title="A star in balance · Longer run",
                adaptive=False, detail="BSk24 · "+info["detail"],
                cue=(f"After the original cut, the central density varies by "
                     f"{first['peak_to_peak']:.3f}% peak to peak in the first window "
                     f"and {last['peak_to_peak']:.3f}% in the last. "
                     "Each window has its own fitted linear trend removed. "
                     "The plot in the film shows the full central density drift. "
                     "A single grid cannot establish a physical instability."),
                chart=dict(title="Central density relative to the initial star",
                           xlabel="Time (ms)", ylabel="Change (%)", x=run.ms.tolist(),
                           description=(f"Detrended RMS from {first['start']:.3f} to {first['end']:.3f} ms "
                                        f"is {first['rms']:.3f}%. From {last['start']:.3f} to "
                                        f"{last['end']:.3f} ms it is {last['rms']:.3f}%. "
                                        f"Mean offsets are {first['mean']:+.3f}% and {last['mean']:+.3f}%. "
                                        "The static TOV solution predicts no change."),
                           series=[dict(label="Static TOV", y=[0.]*len(run.ms)),
                                   dict(label="Measured", y=(100*(run.center/run.center[0]-1)).tolist())],
                           source="https://arxiv.org/pdf/1312.5004#page=18"))
    for grid, folder in [(False, "movies"), (True, "mesh")]:
        encode(output/folder/(name+".mp4"), frames(run, report, grid, central=True), "18", len(run.t))
    (output/"mesh"/(name+".json")).write_text(json.dumps(info, ensure_ascii=False, allow_nan=False, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("prefix", "stats", "output"):
        parser.add_argument(name, type=Path)
    make(**vars(parser.parse_args()))
