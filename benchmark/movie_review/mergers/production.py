"""Make the N64 production QC-0 cuts from an existing, read-only binary_inspiral run."""
import argparse
import csv
from fractions import Fraction
import json
from pathlib import Path
import subprocess
import tempfile

import numpy as np

from audit import crosscheck
from measure import reduce
from render import render


STEM = "black_hole_orbit_n64"
FPS = Fraction(25, 8)  # .49 code time per frame, matching the original .153125 at 10 fps.


def prepare(run, work):
    with (run/"64.csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    if len(rows) != 49:
        raise ValueError("Need all 49 N64 epochs")
    for j, row in enumerate(rows):
        step = 32*j
        path = run/"snap"/f"s.{step}"
        with path.open("rb") as stream:
            header = np.fromfile(stream, "=f8", 7)
        if (int(row["step"]) != step or abs(float(row["t"])-j*.49) > 1.e-12
                or not np.array_equal(header, [64, -64, 2.8/64, 38, float(row["t"]),
                                               float(row["x"]), float(row["y"])])):
            raise ValueError(f"Wrong N64 step, mesh, time or track in {path}")
        # Only the scratch directory receives links and reduction products.
        (work/path.name).symlink_to(path.resolve(strict=True))
    return rows


def validate(work, rows):
    crosscheck(work)
    meta = json.loads((work/"surfaces.json").read_text())
    if abs(meta["mass"]-float(rows[0]["adm"])) > 1.e-6:
        raise ValueError("Inconsistent initial ADM mass")
    roots = meta["solutions"]
    common = [i for i, s in enumerate(roots) if s and s["common"]]
    if common != list(range(40, 49)):
        raise ValueError("Expected sustained common detections from t = 19.60 through 23.52")
    # Cross-check against the independent binary_inspiral study at these epochs.
    np.testing.assert_allclose([roots[i]["area"] for i in (40, 48)], [40.925, 43.98819],
                               atol=.001, rtol=0)
    with np.load(work/"frames.npz") as a:
        for key in a.files:
            if not np.isfinite(a[key]).all():
                raise ValueError(f"Nonfinite {key}")
        turns = np.unwrap(np.arctan2(a["track"][:, 1], a["track"][:, 0]))/(2*np.pi)
        np.testing.assert_allclose(turns, [float(row["turns"]) for row in rows], atol=1.e-10, rtol=0)
        np.testing.assert_allclose(a["time"][::5], np.arange(10)*2.45, atol=1.e-12, rtol=0)
    meta["production"] = True
    (work/"surfaces.json").write_text(json.dumps(meta, allow_nan=False))


def check_movie(path):
    probe = subprocess.check_output([
        "ffprobe", "-v", "error", "-threads", "1", "-select_streams", "v:0",
        "-show_entries", "stream=width,height,avg_frame_rate,duration:frame=pts_time",
        "-of", "json", str(path)])
    info = json.loads(probe)
    stream, = info["streams"]
    if ((stream["width"], stream["height"]) != (1600, 900)
            or Fraction(stream["avg_frame_rate"]) != FPS
            or abs(float(stream["duration"])-49/float(FPS)) > 1.e-5):
        raise ValueError(f"Bad stream in {path}")
    pts = [float(frame["pts_time"]) for frame in info["frames"]]
    np.testing.assert_allclose(pts, np.arange(49)/float(FPS), rtol=0, atol=1.e-6)
    subprocess.run(["ffmpeg", "-v", "error", "-xerror", "-threads", "1", "-filter_threads", "1",
                    "-hwaccel", "none", "-i", str(path), "-f", "null", "-"], check=True)
    print(path, "49 frames verified")


def produce(run, output):
    output.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=output) as tmp:
        work = Path(tmp)
        rows = prepare(run, work)
        reduce(work, degree=12, order=6, maxiter=80)
        validate(work, rows)
        render(work, work, str(FPS))
        for cut in ("movies", "mesh"):
            check_movie(work/cut/(STEM+".mp4"))
        for cut in ("movies", "mesh"):
            (output/cut).mkdir(exist_ok=True)
            for file in (work/cut).iterdir():
                file.replace(output/cut/file.name)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path, help="Production directory containing 64.csv and snap/s.*")
    parser.add_argument("output", type=Path, help="Separate movie bundle directory")
    produce(**vars(parser.parse_args()))
