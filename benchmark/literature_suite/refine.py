"""Run the R03/R05/R09 refinement matrix using the literature-suite driver."""
import argparse
import hashlib
import json
from pathlib import Path

from run import args_for, run

# Finer runs first so that a batch does not finish with the longest tasks.
PROBLEMS = {
    "R09": ("dusty_shell", (64, 128, 256, 512, 1024, 2048), 256, .125),
    "R05": ("line_source", (50, 100, 200, 400), 200, 1.),
    "R03": ("crossing_beams", (32, 64, 128, 256, 512), 256, 6.),
}


def matrix():
    for level in range(max(len(p[1]) for p in PROBLEMS.values())):
        for code, (problem, widths, old, _) in PROBLEMS.items():
            if level < len(widths):
                n = widths[-1 - level]
                for m in (3, 2, 1):
                    yield (code, f"{problem}_m{m}", n), old == n


def digest(path):
    with path.open("rb") as src:
        check = hashlib.sha256()
        for block in iter(lambda: src.read(1 << 20), b""):
            check.update(block)
        return check.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exe", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--revision", required=True)
    parser.add_argument("--beams-exe", type=Path)
    parser.add_argument("--beams-revision")
    parser.add_argument("--index", type=int)
    parser.add_argument("--reuse", type=Path, help="Reference suite runs, with matching binaries")
    parser.add_argument("--only", choices=PROBLEMS)
    parser.add_argument("--models", nargs="+", choices=("M1", "M2", "M3"))
    opts = parser.parse_args()
    if bool(opts.beams_exe) != bool(opts.beams_revision):
        parser.error("Supply both beam arguments or neither")
    selected = [(spec, ref) for spec, ref in matrix()
                if (not opts.only or spec[0] == opts.only) and
                (not opts.models or spec[1][-2:].upper() in opts.models)]
    if opts.index is not None:
        if not 0 <= opts.index < len(selected):
            parser.error("Job index out of range")
        selected = [selected[opts.index]]
    binary_hashes = {}
    for spec, ref in selected:
        key, name, width = spec
        separate = key == "R03" and opts.beams_exe
        exe = (opts.beams_exe if separate else opts.exe).resolve()
        rev = opts.beams_revision if separate else opts.revision
        if exe not in binary_hashes:
            binary_hashes[exe] = digest(exe)
        sha = binary_hashes[exe]
        dest = opts.out / str(width)
        if opts.reuse and ref:
            original = (opts.reuse / name).resolve(strict=True)
            row = json.loads((original / "result.json").read_text())
            if not (row["success"] and row["sha256"] == sha and row["revision"] == rev and
                    row["width"] == width and row["problem"] == name and row["case"] == key and
                    row["argv"][1:] == args_for(*spec) and row["status"] == 0 and
                    (original / (name + ".csv")).is_file()):
                raise ValueError(f"Incompatible archive {original}")
            dest.mkdir(parents=True, exist_ok=True)
            (dest / name).symlink_to(original, target_is_directory=True)
            print("Reused", name, width)
        elif not run(exe, dest, spec, sha, rev):
            raise SystemExit(1)


if __name__ == "__main__":
    main()
