"""Decode the full DG3 pair and check the posters and data against solver records."""
import argparse
from fractions import Fraction
import json
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from PIL import Image

from dg_history import DgRun
from dg_movie import NAME, entry, fixed_history, frames
from leaf_history import HEADER
from build import inspect


def check_input(run, j):
    """Make sure truncated or misregistered equatorial data cannot pass."""
    traces = run.path(f"{j}.dg").read_bytes()
    base = run.path(j).read_bytes()
    saved = run.prefix
    with tempfile.TemporaryDirectory() as tmp:
        run.prefix = Path(tmp)/"bad"
        try:
            run.path(j).write_bytes(base)
            first = HEADER.size
            second = first+22*8
            wrong = traces[:first]+traces[second:second+32]+traces[first+32:]
            for bad in (traces[:-1], traces[:-176], wrong, bytes(first)+traces[first:]):
                run.path(f"{j}.dg").write_bytes(bad)
                try:
                    run.sheet(j)
                except ValueError:
                    continue
                raise AssertionError("Accepted damaged DG3 data")
        finally:
            run.prefix = saved


def verify(prefix, fixed_dir, output):
    run = DgRun(prefix)
    report = run.audit()
    fixed = fixed_history(fixed_dir, run)
    info = json.loads((output/"mesh"/(NAME+".json")).read_text())
    if info != entry(run, report):
        raise ValueError("Stale DG3 metadata")
    products = []
    j = len(run.t)//2
    check_input(run, j)
    for grid, folder in ((False, "movies"), (True, "mesh")):
        path = output/folder/(NAME+".mp4")
        products.append(inspect(path))
        subprocess.run(["ffmpeg", "-v", "error", "-xerror", "-hwaccel", "none", "-threads", "1",
                        "-filter_threads", "1", "-i", str(path), "-threads", "1", "-f", "null", "-"],
                       check=True)
        with Image.open(path.with_suffix(".png")) as poster:
            frame = np.asarray(poster)
        reference = next(frames(run, report, fixed, grid, [j]))
        np.testing.assert_array_equal(frame, np.asarray(reference))
        if not grid:
            plain = frame
        else:
            mask = np.any(plain != frame, axis=2)
            if (mask[:, 1184:].any() or mask[556:, 852:].any()
                    or not mask[310:750, 44:852].any() or not mask[253:543, 894:1184].any()):
                raise ValueError("Missing mesh or readout obscured")
    a, b = products
    if (a != b or (a["width"], a["height"], a["frames"]) != (1600, 900, len(run.t))
            or abs(a["seconds"]*float(Fraction(a["fps"]))-len(run.t)) > .001):
        raise ValueError("Movie timings disagree")
    print(NAME, a, "PASS")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("prefix", type=Path)
    parser.add_argument("fixed_dir", type=Path)
    parser.add_argument("output", type=Path)
    verify(**vars(parser.parse_args()))
