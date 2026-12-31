"""Check the movie products and fail closed on a truncated or swapped history."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np
from PIL import Image

from history import Run
from render import ID, extended_entry, frames

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from build import inspect


def verify(prefix, stats, output, extended=False):
    r = Run(prefix, stats)
    report = r.audit()
    stem = extended_entry(r, report)["id"] if extended else ID[r.case]
    sidecar = json.loads((output/"mesh"/(stem+".json")).read_text())
    if sidecar["id"] != stem or not sidecar["premiere"] or sidecar.get("adaptive"):
        raise ValueError("Unexpected gallery entry")
    if extended and sidecar != extended_entry(r, report):
        raise ValueError("Stale extended film metadata")
    movie = output/"movies"/(stem+".mp4")
    probe = inspect(movie)
    if (probe["width"], probe["height"], probe["frames"]) != (1600, 900, len(r.step)):
        raise ValueError("Invalid duration or frame size")
    for group in ["movies", "mesh"]:
        path = output/group/movie.name
        if inspect(path) != probe:
            raise ValueError("Mismatched editions")
        subprocess.run(["ffmpeg", "-v", "error", "-xerror", "-threads", "1", "-filter_threads",
                        "1", "-hwaccel", "none", "-i", str(path), "-threads", "1", "-f", "null", "-"], check=True)
        with Image.open(path.with_suffix(".png")) as im:
            poster = np.asarray(im)
        expected = next(frames(r, report, group == "mesh", [len(r.step)//2], extended=extended))
        np.testing.assert_array_equal(poster, np.asarray(expected))
        if group == "movies":
            plain = poster
        else:
            changed = np.any(plain != poster, axis=-1)
            if (changed[:, 1190:].any() or not changed[:, 44:852].any()
                    or not changed[253:543, 894:1184].any()):
                raise ValueError("Grid must change both fields and leave the readouts alone")
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory)/"stats"
        lines = np.loadtxt(stats)
        for col, wrong in ((0, 0.), (1, 0.), (1, 1.e9), (4, 5.0), (13, -1.)):
            bad = lines.copy()
            bad[1, col] = wrong
            np.savetxt(path, bad)
            try:
                Run(prefix, path).audit()
            except ValueError:
                continue
            raise AssertionError("Invalid diagnostic history accepted")
    print(stem, probe, "PASS")


if __name__ == "__main__":
    if len(sys.argv) != 4 and sys.argv[4:] != ["--extended"]:
        raise SystemExit("prefix stats output [--extended]")
    verify(sys.argv[1], sys.argv[2], Path(sys.argv[3]), len(sys.argv) == 5)
