"""Run movie simulations serially and refresh the offline review after each verified cut."""

import argparse
from datetime import datetime
import fcntl
from pathlib import Path
import subprocess
import tempfile

from build import assemble
from slices import CASES, RADIATION, render


def progress(message):
    print(datetime.now().isoformat(timespec="seconds"), message, flush=True)


def publish(args, name, folder):
    stem = CASES[name][0] if name in CASES else name + "_m1_m4"
    publish_cut(args, stem, lambda staged: render(folder, staged, name))


def publish_cut(args, stem, record):
    movies = args.output.parent / "movies"
    movies.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(dir=movies) as tmp:
        staged = Path(tmp)
        record(staged)
        film = staged / (stem + ".mp4")
        subprocess.run(["ffmpeg", "-loglevel", "error", "-xerror", "-threads", "1", "-filter_threads", "1",
                        "-hwaccel", "none", "-i", str(film), "-threads", "1", "-f", "null", "-"], check=True)
        # A hydro and a radiation job may finish at once. Commit the validated
        # movie and rebuild from all published files in one critical section.
        with (movies / ".publish.lock").open("a") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            for path in (film.with_suffix(".png"), film):
                path.replace(movies / path.name)
            assemble(args.output, [movies, *args.originals], args.revisions, args.selections)
    progress(f"Added {stem}.mp4")


def simulate(args, name):
    folder = args.work / name
    folder.mkdir(parents=True, exist_ok=True)
    if name in RADIATION:
        binary = "radiation"
        cases = [f"{name}_m{rank}" for rank in (4, 1, 2, 3)]
    else:
        binary = "mhd" if name.startswith("mhd") else "hydro"
        cases = [name]
    for case in cases:
        done = folder / (case + ".done")
        if done.is_file():
            continue
        progress("Starting " + case)
        # Only a successful solver exit certifies the budget for this series.
        # Isolate interrupted frames from any future run.
        with tempfile.TemporaryDirectory(dir=folder) as tmp:
            with (folder / (case + ".log")).open("w") as log:
                subprocess.run([str(args.work / binary), case], cwd=tmp, check=True, stdout=log,
                               stderr=subprocess.STDOUT)
            for path in Path(tmp).glob("*.xy.bin"):
                path.replace(folder / path.name)
        done.touch()
        progress("Finished " + case)
    publish(args, name, folder)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, required=True, help="private directory containing driver executables")
    parser.add_argument("--output", type=Path, required=True, help="offline review HTML path")
    parser.add_argument("--revisions", type=Path)
    parser.add_argument("--selections", type=Path)
    parser.add_argument("--originals", type=Path, action="append", default=[])
    parser.add_argument("cases", choices=[*CASES, *RADIATION], nargs="+")
    args = parser.parse_args()
    args.work = args.work.resolve()
    failures = []
    for name in args.cases:
        try:
            simulate(args, name)
        except (OSError, ValueError, subprocess.CalledProcessError) as error:
            progress(f"{name} failed. {error}")
            failures.append(name)
    if failures:
        raise SystemExit("Failed cases " + ", ".join(failures))
