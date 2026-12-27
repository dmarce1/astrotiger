#!/usr/bin/env python3
"""Audit every file under src/ and include/ for the 999-line limit."""

import argparse
import os
from pathlib import Path
import subprocess


ROOT = Path(__file__).resolve().parents[1]
LIMIT = 999


def entries(*args):
    data = subprocess.check_output(["git", *args, "--", "include", "src"], cwd=ROOT)
    return os.fsdecode(data).split("\0")[:-1]


def sources(ref, base):
    """Yield paths and blob IDs, using None for files on disk."""
    changed = None
    if base:
        changed = set(entries("diff", "-z", "--name-only", "--no-renames",
                              base, *([ref] if ref else [])))
    if ref:
        for row in entries("ls-tree", "-rz", ref):
            info, path = row.split("\t", 1)
            if changed is None or path in changed:
                yield path, info.split()[2]
        return

    # Include new files even before git add. In sparse checkouts read omitted
    # files from the index, but skip files actually deleted in the worktree.
    for row in entries("ls-files", "-zts", "--cached", "--others"):
        if row.startswith("? "):
            yield row[2:], None
            continue
        info, path = row.split("\t", 1)
        if changed is not None and path not in changed:
            continue
        if (ROOT / path).is_file():
            yield path, None
        elif info.startswith("S "):
            yield path, info.split()[2]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ref", help="check a Git revision instead of the working tree")
    parser.add_argument("--changed-since", metavar="BASE",
                        help="only check files added or changed since BASE")
    args = parser.parse_args()
    count = failures = 0
    # One Git process for all stored blobs. Read one file at a time.
    with subprocess.Popen(["git", "cat-file", "--batch"], cwd=ROOT,
                          stdin=subprocess.PIPE, stdout=subprocess.PIPE) as git:
        for path, oid in sources(args.ref, args.changed_since):
            if oid is None:
                with (ROOT / path).open("rb") as stream:
                    lines = sum(1 for _ in stream)
            else:
                git.stdin.write((oid + "\n").encode())
                git.stdin.flush()
                size = int(git.stdout.readline().split()[2])
                data = git.stdout.read(size)
                if git.stdout.read(1) != b"\n":
                    raise RuntimeError(f"Cannot read Git blob for {path}")
                lines = data.count(b"\n") + int(bool(data) and not data.endswith(b"\n"))
            count += 1
            if lines > LIMIT:
                print(f"{path}: {lines} lines ({lines - LIMIT} over)")
                failures += 1
    print(f"Checked {count} files, {failures} exceed {LIMIT} physical lines.")
    return int(failures != 0)


if __name__ == "__main__":
    raise SystemExit(main())
