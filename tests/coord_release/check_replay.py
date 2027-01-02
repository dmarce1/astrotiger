"""Run the serial disk control, a fresh writer and four fresh readers.

Use --reference with the same fixture built against the pinned serial tree
for a cross-revision gate. The default checks only same-build restart parity.
"""

import argparse
from itertools import zip_longest
from pathlib import Path
import subprocess
import tempfile


ANCHORS = (0, 9, 16, 64)
LEDGER = (b"initial", b"boundary", b"source", b"remap", b"limiter")
MODES = ("constant", "y", "x")
FIELDS = ("mx", "my", "rho", "E", "tau")


def index_reference(trace):
    """Reject missing evidence even if the candidate drops the same rows."""
    offsets = {}
    trace.seek(0)
    for step in range(65):
        if step in ANCHORS:
            offsets[step] = trace.tell()
        head = trace.readline().split()
        if len(head) != 13 or head[:2] != [b"step", str(step).encode()]:
            raise ValueError(f"missing reference endpoint {step}")
        leaves, faces = map(int, head[10:12])
        # Seventeen splits may precede any of the three terminal merges.
        if not (80 <= leaves <= 80 + 3 * 17 and 0 < faces <= 4 * leaves):
            raise ValueError(f"invalid layout at step {step}")
        for name in LEDGER:
            row = trace.readline().split()
            if len(row) != 11 or row[0] != name:
                raise ValueError(f"missing {name!r} at step {step}")
        for name, count, width in ((b"leaf", leaves, 21), (b"face", faces, 8)):
            for i in range(count):
                row = trace.readline().split()
                if len(row) != width or row[0] != name:
                    raise ValueError(f"invalid {name!r} {i} at step {step}")
    if trace.read(1):
        raise ValueError("unexpected data after terminal endpoint")
    return offsets


def difference(step, expected, actual):
    left, right = expected.split(), actual.split()
    if len(left) == len(right) == 21 and left[0] == b"leaf" and left[:6] == right[:6]:
        key = tuple(map(int, left[1:5]))
        for i, (a, b) in enumerate(zip(left[6:], right[6:])):
            if a != b:
                mode, field = divmod(i, len(FIELDS))
                return (f"step {step} owner 0 key {key} mode {MODES[mode]} field {FIELDS[field]} "
                        f"expected {int(a):#018x} got {int(b):#018x}")
    return f"step {step} expected {expected.rstrip()!r} got {actual.rstrip()!r}"


def compare(reference, offset, actual, label):
    reference.seek(offset)
    actual.seek(0)
    step = None
    for expected, got in zip_longest(reference, actual, fillvalue=b""):
        if expected.startswith(b"step "):
            step = int(expected.split()[1])
        if expected != got:
            raise ValueError(f"{label} {difference(step, expected, got)}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("--reference", type=Path)
    args = parser.parse_args()
    candidate = args.executable.resolve()
    baseline = args.reference.resolve() if args.reference else candidate

    with tempfile.TemporaryDirectory(prefix="coord_release_replay_") as work:
        def run(exe, trace, *command):
            trace.seek(0)
            trace.truncate()
            subprocess.run([exe, *command], cwd=work, stdout=trace, check=True, timeout=120)

        with tempfile.TemporaryFile(dir=work) as ref, tempfile.TemporaryFile(dir=work) as actual:
            run(baseline, ref, "reference")
            offsets = index_reference(ref)
            # The writer must exit successfully before any reader starts.
            run(candidate, actual, "write")
            compare(ref, offsets[0], actual, "writer")
            for step in ANCHORS:
                run(candidate, actual, "read", f"snapshots/{step}.h5")
                compare(ref, offsets[step], actual, f"restart from {step}")
                print(f"serial restart from {step} matched through step 64")
    print(f"uninterrupted reference {baseline} candidate {candidate}")


if __name__ == "__main__":
    main()
