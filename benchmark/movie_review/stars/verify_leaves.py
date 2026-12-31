"""Validate both AMR cuts against saved leaves and reject malformed frames."""
import argparse
import json
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from PIL import Image

from leaf_history import HEADER, ROW, History
from leaf_movie import NAME, entry, frames
from build import inspect


def verify(prefix, pilot, output):
    run = History(prefix)
    report = run.audit()
    expected = entry(run, report, History(pilot))
    if json.loads((output/"mesh"/(NAME+".json")).read_text()) != expected:
        raise ValueError("Stale AMR metadata")
    products = []
    j = len(run.t)//2
    for grid, folder in ((False, "movies"), (True, "mesh")):
        path = output/folder/(NAME+".mp4")
        products.append(inspect(path))
        subprocess.run(["ffmpeg", "-v", "error", "-xerror", "-hwaccel", "none", "-threads", "1",
                        "-filter_threads", "1", "-i", str(path), "-threads", "1", "-f", "null", "-"],
                       check=True)
        with Image.open(path.with_suffix(".png")) as poster:
            frame = np.asarray(poster)
        reference = next(frames(run, report, grid, [j]))
        np.testing.assert_array_equal(frame, np.asarray(reference))
        if not grid:
            plain = frame
        else:
            mask = np.any(plain != frame, axis=2)
            if mask[:, 1190:].any() or not mask[:, 44:852].any() or not mask[253:543, 894:1184].any():
                raise ValueError("Mesh missing on a panel or covers readouts")
    a, b = products
    if a != b or (a["width"], a["height"], a["frames"]) != (1600, 900, len(run.t)):
        raise ValueError("Duration or dimensions disagree")
    data = run.path(j).read_bytes()
    header = data[:HEADER.size]
    first = data[HEADER.size:HEADER.size+ROW.size]
    with tempfile.TemporaryDirectory() as directory:
        run.prefix = Path(directory)/"bad"
        for broken in (data[:-1], data[:-ROW.size], header+first+data[HEADER.size:],
                       bytes(HEADER.size)+data[HEADER.size:]):
            run.path(j).write_bytes(broken)
            try:
                run.leaves(j)
            except ValueError:
                continue
            raise AssertionError("Invalid AMR data accepted")
    print(NAME, a, "PASS")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("prefix")
    parser.add_argument("pilot")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    verify(args.prefix, args.pilot, args.output)
