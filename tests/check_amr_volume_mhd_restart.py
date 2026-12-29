#!/usr/bin/env python3
"""Audit six native CT streams, then resume each in fresh HPX processes."""

import argparse
import filecmp
import math
import os
from pathlib import Path
import shlex
import shutil
import struct
import subprocess
import tempfile

ENDS = {0: .08, 1: .2, 2: .5, 4: .2, 5: .2, 6: 10.}
CELLS = 5760
MASK = (1 << 64) - 1


def require(ok, message):
    if not ok:
        raise RuntimeError(message)


def inspect(path, kind, donor, slot, cut):
    """Read in global ID order, including the staggered fields and wall histories."""
    walls = 72 if kind < 2 else 0
    size = 8 * (16 + 14 * CELLS + 9 * walls)
    require(path.stat().st_size == size, f"{path}: stream size")
    with path.open("rb") as stream:
        def record(words, seed):
            raw = stream.read(8 * words)
            data = struct.unpack(f"={words}Q", raw)
            for word in data[:-1]:
                seed = ((seed ^ word) * 1099511628211) & MASK
            require(seed == data[-1], f"{path}: checksum at byte {stream.tell()}")
            return raw, data

        raw, h = record(16, 0)
        require(h[:9] == (0x4f43544354303031, 1, kind, 12, 2, 2, 2, CELLS, walls)
                and h[11:13] == (cut, 0), f"{path}: checkpoint identity")
        gamma, t = struct.unpack_from("=2d", raw, 9 * 8)
        div, end = struct.unpack_from("=2d", raw, 13 * 8)
        require(gamma == (2. if kind == 0 else 5/3) and 0 < t < end == ENDS[kind]
                and 0 <= div < 1.e-10, f"{path}: physical header")
        fine = (2, 3, 8, 9) if kind == 6 else (4, 5, 6, 7)
        mass = 0.
        index = 0
        for x in range(12):
            n = 24 if x in fine else 12
            count = (n // 12) * n * n
            if index <= donor < index + count:
                # A refined x slab contains two fine planes. Only its
                # outermost planes at level transitions qualify.
                low = donor - index < n * n
                require(x in fine and ((low and slot == 3 and x - 1 not in fine) or
                                       (not low and slot == 0 and x + 1 not in fine)),
                        f"{path}: fault target is not a fine subface")
            for _ in range(count):
                raw, _ = record(14, h[15] ^ index)
                u = struct.unpack_from("=13d", raw)
                require(all(map(math.isfinite, u)) and u[3] > 0 and u[8] == 0,
                        f"{path}: invalid state {index}")
                thermal = u[4] - .5 * sum(u[d]**2 / u[3] + u[d+5]**2 for d in range(3))
                # The stored positive faces and cell averages determine the
                # area-weighted negative faces, also at a level transition.
                divergence = 2*n * sum(u[d+9] - u[d+5] for d in range(3))
                require(thermal > 0 and abs(divergence) < 1.e-10, f"{path}: CT state {index}")
                mass += u[3] / n**3
                index += 1
        for i in range(walls):
            raw, _ = record(9, h[15] ^ (~i & MASK))
            flux = struct.unpack_from("=8d", raw)
            require(all(map(math.isfinite, flux)) and any(flux), f"{path}: wall {i}")
            mass += -flux[3] if i < walls // 2 else flux[3]
        initial = {0: .5625, 1: 1.04, 2: 25 / (36 * math.pi)}.get(kind, 1.)
        require(index == CELLS and abs(mass - initial) < 1.e-10, f"{path}: mass balance")
        return t


def damage(path, offset):
    with path.open("r+b") as stream:
        stream.seek(offset)
        bit = stream.read(1)[0] ^ 1
        stream.seek(offset)
        stream.write(bytes([bit]))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("driver", type=Path)
    parser.add_argument("--launcher", required=True)
    parser.add_argument("--three", help="optional three-locality launcher")
    args = parser.parse_args()
    driver = str(args.driver.resolve())

    face_offsets = {}
    face_readers = {}
    boundary_readers = {}

    def run(writers, sites, mode):
        folder = root / ("chain" if mode == "chain" else str(writers))
        suffix = ".ct.second" if mode == "chain" else ".ct"
        paths = {k: folder / f"{k}{suffix}" for k in ENDS}
        cmd = shlex.split(args.three if sites == 3 else args.launcher) if sites > 1 else []
        cmd += [driver, "--hpx:threads=1", "--hpx:use-process-mask"]
        if sites > 1:
            cmd += ["--hpx:ini=hpx.parcel.mpi.enable=1", f"--hpx:localities={sites}"]
        cmd += [f"--sites={sites}", f"--operation={mode}", f"--prefix={folder}"]
        proc = subprocess.run(cmd, cwd=folder, env=dict(os.environ, APEX_DISABLE="1", OCTOII_CUDA="0"),
                              text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=180)
        rows = [line for line in proc.stdout.splitlines() if line.startswith("PASS cold ")]
        require(proc.returncode == 0 and len(rows) == len(ENDS), proc.stdout)
        seen = set()
        steps = {}
        for line in rows:
            row = dict(item.split("=") for item in line.split()[2:])
            k = int(row["kind"])
            require(k in ENDS and k not in seen and row["mode"] == mode, line)
            seen.add(k)
            require(int(row["sites"]) == sites and int(row["cells"]) == CELLS
                    and int(row["bytes"]) == paths[k].stat().st_size, line)
            t, steps[k] = float(row["time"]), int(row["steps"])
            if mode == "write":
                donor, slot = int(row["donor"]), int(row["slot"])
                require(steps[k] == 3 and t == inspect(paths[k], k, donor, slot, 3), line)
                if sites == 3:
                    require(0 <= donor < CELLS and slot in (0, 3), line)
                    face_offsets[k] = 8 * (16 + 14 * donor + 9 + slot)
            elif mode == "control":
                require(steps[k] == 9 and t == inspect(folder / f"{k}.ct.second", k, -1, -1, 9), line)
            elif mode in ("resume", "relay", "chain"):
                require(t == ENDS[k] and steps[k] > 9, line)
                if mode == "chain":
                    require(int(row["prior_bytes"]) > 0 and int(row["prior_packets"]) > 0, line)
                    require(int(row["detector"]) == face_readers[k]
                            and int(row["boundary_detector"]) == boundary_readers[k], line)
            if mode == "reject":
                require(t == steps[k] == int(row["halo"]) == int(row["packets"]) == 0, line)
                detector = int(row["detector"])
                require(0 <= detector < sites and (sites != 3 or detector == 2), line)
                if sites == 2:
                    readers = face_readers if writers == 3 else boundary_readers
                    readers[k] = detector
            else:
                # Traffic is reported by rank zero, and face counts are maxima.
                for key in ("cf", "halo", "packets"):
                    require(int(row[key]) > 0 if sites > 1 else int(row[key]) == 0, line)
                require(int(row["seam"]) > 0 if sites > 1 and k >= 2 else int(row["seam"]) == 0, line)
            print(line, f"writers={writers}", flush=True)
        return steps

    def reject(writers, readers, offsets):
        paths = {root / str(writers) / f"{k}.ct": offset for k, offset in offsets.items()}
        for path, offset in paths.items():
            damage(path, offset)
        run(writers, readers, "reject")
        for path, offset in paths.items():
            damage(path, offset)

    with tempfile.TemporaryDirectory(prefix="cold_ct_") as temp:
        root = Path(temp).resolve()
        for writers in ([2, 3] if args.three else [2]):
            folder = root / str(writers)
            folder.mkdir()
            run(writers, writers, "write")
            require(set(folder.glob("*.ct")) == {folder / f"{k}.ct" for k in ENDS}
                    and not any(folder.glob("*.part")),
                    "missing or unexpected CT file")
        if args.three:
            # The mesh keys, staggered fields and boundary histories must
            # have identical bytes regardless of who wrote each region.
            for k in ENDS:
                name = f"{k}.ct"
                require(filecmp.cmp(root / "2" / name, root / "3" / name, shallow=False),
                        f"{name}: writer-dependent checkpoint")
            print("PASS identical two/three-writer files", len(ENDS), flush=True)
            reject(2, 3, face_offsets)
            reject(3, 2, face_offsets)

        # Preserve the original wall and periodic x seam corruption cases.
        boundary_offsets = {k: (root / "2" / f"{k}.ct").stat().st_size - (16 if k < 2 else 40)
                            for k in ENDS}
        reject(2, 2, boundary_offsets)
        reference = run(2, 1, "resume")
        for writers, readers in ([(2, 2), (2, 3), (3, 2)] if args.three else [(2, 2)]):
            require(run(writers, readers, "relay" if readers == 3 else "resume") == reference,
                    f"{writers}->{readers}: accepted step count changed across owners")

        if args.three:
            # Compare both saved steps to one uninterrupted run. A new
            # two-site process receives only the later three-site files.
            (root / "1").mkdir()
            run(1, 1, "control")
            chain = root / "chain"
            chain.mkdir()
            for k in ENDS:
                first = root / "2" / f"{k}.ct"
                later = root / "2" / f"{k}.ct.second"
                for path in (first, later):
                    require(filecmp.cmp(path, root / "1" / path.name, shallow=False),
                            f"{path}: mismatch with uninterrupted run")
                clean = later.rename(chain / later.name)
                for label, offsets in (("face", face_offsets), ("boundary", boundary_offsets)):
                    copy = chain / f"{clean.name}.{label}"
                    shutil.copyfile(clean, copy)
                    damage(copy, offsets[k])
            require(run(3, 2, "chain") == reference, "2->3->2 accepted step count changed")
            print("PASS chain exact both cuts and late recovery", len(ENDS), flush=True)


if __name__ == "__main__":
    main()
