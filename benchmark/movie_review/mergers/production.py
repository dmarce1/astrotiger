"""Make the production QC-0 cuts from an existing, read-only binary_inspiral run."""
import argparse
import csv
from fractions import Fraction
import json
from pathlib import Path
import subprocess
import tempfile

import numpy as np

from audit import crosscheck
from diagnostics import horizon_note
from measure import reduce
from render import render


FPS = Fraction(25, 8)  # One presentation frame per saved slice, including the fine sampling.


def recorded_steps(n):
    """Native step numbers. Count boundaries in integer thousandths of a code unit."""
    if n == 64:
        return list(range(0, 24*n+1, n//2))
    if n not in (80, 96, 112, 128):
        raise ValueError(f"Unknown production schedule N{n}")
    steps = {i*(n//16) for i in (0, *range(256, 385, 8), *range(288, 329))}
    if n >= 112:
        # dt = 0.98/N. Keep every step from 19.035 through 19.42, inclusively.
        steps.update(range((19035*n+979)//980, 19420*n//980+1))
    return sorted(steps)


def prepare(run, work, n):
    crop = {112: 71, 128: 80}.get(n)
    name = "steps.csv" if crop else ("64.csv" if n == 64 else "dense.csv")
    with (run/name).open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    steps = recorded_steps(n)
    stride = 1 if crop else (n//2 if n == 64 else n//16)
    if len(rows) != 24*n//stride + 1:
        raise ValueError(f"Incomplete N{n} history")
    track = np.array([[float(row["x"]), float(row["y"])] for row in rows])
    if not np.all(np.isfinite(track)):
        raise ValueError("Nonfinite puncture track")
    turns = np.unwrap(np.arctan2(track[:, 1], track[:, 0]))/(2*np.pi)
    np.testing.assert_allclose(turns, [float(row["turns"]) for row in rows], atol=1.e-10, rtol=0)
    for j, row in enumerate(rows):
        step = stride*j
        if int(row["step"]) != step or not abs(float(row["t"])-step*.98/n) < 1.e-12:
            raise ValueError(f"Wrong N{n} history at index {j}")
    prefix = "c" if crop else "s"
    if crop and {p.name for p in (run/"snap").glob("c.*")} != {f"c.{step}" for step in steps}:
        raise ValueError(f"Unexpected or missing central snapshots for N{n}")
    for step in steps:
        j = step//stride
        path = run/"snap"/f"{prefix}.{step}"
        expected = [n, -n, 2.8/n, 38, float(rows[j]["t"]), *track[j]]
        if crop:
            expected.append(crop)
        with path.open("rb") as stream:
            header = np.fromfile(stream, "=f8", len(expected))
        if not np.array_equal(header, expected):
            raise ValueError(f"Wrong N{n} mesh, time or track in {path}")
        # Only the scratch directory receives links and reduction products.
        (work/path.name).symlink_to(path.resolve(strict=True))
    return float(rows[0]["adm"]), track, np.array(steps)//stride


def validate(work, adm, track, selected, run):
    crosscheck(work)
    meta = json.loads((work/"surfaces.json").read_text())
    if not abs(meta["mass"]-adm) < 1.e-6:
        raise ValueError("Inconsistent initial ADM mass")
    roots = meta["solutions"]
    common = [i for i, s in enumerate(roots) if s and s["common"]]
    if meta["n"] == 64:
        if common != list(range(40, 49)):
            raise ValueError("Expected sustained common detections from t = 19.60 through 23.52")
        # Cross-check against the independent binary_inspiral study at these epochs.
        np.testing.assert_allclose([roots[i]["area"] for i in (40, 48)], [40.925, 43.98819],
                                   atol=.001, rtol=0)
    else:
        if not common or common != list(range(common[0], len(roots))):
            raise ValueError("Check gaps in the common horizon detections")
        # Keep the measured trajectory through the gap in saved field snapshots.
        meta["trajectory"] = track.tolist()
        meta["trackIndex"] = selected.tolist()
    with np.load(work/"frames.npz") as a:
        for key in a.files:
            if not np.isfinite(a[key]).all():
                raise ValueError(f"Nonfinite {key}")
        np.testing.assert_array_equal(a["track"], track[selected])
        np.testing.assert_allclose(a["time"], np.array(recorded_steps(meta["n"]))*.98/meta["n"],
                                   atol=1.e-12, rtol=0)
        samples = [(float(a["time"][i]), roots[i]["area"], roots[i]["residual"]) for i in common]
        for sample in samples:
            print("Common sample", *sample)
        if meta["n"] != 64:
            path = run/("surfaces.csv" if meta["n"] >= 112 else f"ah{meta['n']}.csv")
            meta["horizonNote"] = horizon_note(path, meta["n"], samples)
    meta["production"] = True
    (work/"surfaces.json").write_text(json.dumps(meta, allow_nan=False))


def check_movie(path, count):
    probe = subprocess.check_output([
        "ffprobe", "-v", "error", "-threads", "1", "-select_streams", "v:0",
        "-show_entries", "stream=width,height,avg_frame_rate,duration:frame=pts_time",
        "-of", "json", str(path)])
    info = json.loads(probe)
    stream, = info["streams"]
    if ((stream["width"], stream["height"]) != (1600, 900)
            or Fraction(stream["avg_frame_rate"]) != FPS
            or abs(float(stream["duration"])-count/float(FPS)) > 1.e-5):
        raise ValueError(f"Bad stream in {path}")
    pts = [float(frame["pts_time"]) for frame in info["frames"]]
    np.testing.assert_allclose(pts, np.arange(count)/float(FPS), rtol=0, atol=1.e-6)
    subprocess.run(["ffmpeg", "-v", "error", "-xerror", "-threads", "1", "-filter_threads", "1",
                    "-hwaccel", "none", "-i", str(path), "-f", "null", "-"], check=True)
    print(path, count, "frames verified")


def produce(run, output, n=64):
    stem = f"black_hole_orbit_n{n}"
    output.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=output) as tmp:
        work = Path(tmp)
        adm, track, selected = prepare(run, work, n)
        initial = run/"snap"/"s.0" if n >= 112 else None
        reduce(work, degree=12, order=6, maxiter=80, initial=initial)
        validate(work, adm, track, selected, run)
        render(work, work, str(FPS))
        for cut in ("movies", "mesh"):
            check_movie(work/cut/(stem+".mp4"), len(selected))
        for cut in ("movies", "mesh"):
            (output/cut).mkdir(exist_ok=True)
            for file in (work/cut).iterdir():
                file.replace(output/cut/file.name)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path, help="Production directory containing the history and snap/")
    parser.add_argument("output", type=Path, help="Separate movie bundle directory")
    parser.add_argument("--n", type=int, choices=(64, 80, 96, 112, 128), default=64)
    produce(**vars(parser.parse_args()))
