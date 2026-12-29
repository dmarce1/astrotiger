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
RETILE = (2, 4, 5)
PEER = {0: 1, 1: 0, 2: 6, 6: 2, 4: 5, 5: 4}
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
    late_faces = {}
    face_readers = {}
    boundary_readers = {}
    clean_runs = {}

    def run(writers, sites, mode, folder=None):
        migration = mode in ("clean", "repair")
        returning = mode in ("return_clean", "return_repair")
        if folder is None:
            folder = root / ("chain" if mode == "chain" else str(writers))
        suffix = ".ct.second" if returning or mode == "chain" else ".ct"
        kinds = RETILE if mode == "retile" else ENDS
        paths = {k: folder / f"{k}{suffix}" for k in kinds}
        cmd = shlex.split(args.three if sites == 3 else args.launcher) if sites > 1 else []
        cmd += [driver, "--hpx:threads=1", "--hpx:use-process-mask"]
        if sites > 1:
            cmd += ["--hpx:ini=hpx.parcel.mpi.enable=1", f"--hpx:localities={sites}"]
        cmd += [f"--sites={sites}", f"--operation={mode}", f"--prefix={folder}"]
        proc = subprocess.run(cmd, cwd=folder, env=dict(os.environ, APEX_DISABLE="1", OCTOII_CUDA="0"),
                              text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=180)
        rows = [line for line in proc.stdout.splitlines() if line.startswith("PASS cold ")]
        require(proc.returncode == 0 and len(rows) == len(kinds), proc.stdout)
        seen = set()
        steps = {}
        for line in rows:
            row = dict(item.split("=") for item in line.split()[2:])
            k = int(row["kind"])
            require(k in kinds and k not in seen and row["mode"] == mode, line)
            seen.add(k)
            retiled = mode == "retile" or (migration and k in RETILE)
            require(int(row["sites"]) == sites and int(row["cells"]) == CELLS
                    and int(row["tiles"]) == (90 if retiled else 720)
                    and int(row["bytes"]) == paths[k].stat().st_size, line)
            t, steps[k] = float(row["time"]), int(row["steps"])
            if mode == "write":
                donor, slot = int(row["donor"]), int(row["slot"])
                require(steps[k] == 3 and t == inspect(paths[k], k, donor, slot, 3), line)
                if sites == 3:
                    # This owner disappears in both migrations. Its chosen
                    # fine subface and the last wall/seam must move with it.
                    require(int(row["rank2_cells"]) == CELLS // 3 and int(row["corner"]) == 2, line)
                    late_faces[k] = int(row["late"])
                    require(CELLS // 2 <= late_faces[k] < CELLS, line)
                if sites > 1:
                    require(0 <= donor < CELLS and slot in (0, 3), line)
                    face_offsets[k] = 8 * (16 + 14 * donor + 9 + slot)
            elif mode in ("control", "retile"):
                require(steps[k] == 9 and t == inspect(folder / f"{k}.ct.second", k, -1, -1, 9), line)
            elif migration or returning or mode in ("resume", "relay", "chain"):
                require(t == ENDS[k] and steps[k] > 9, line)
                if migration or returning or mode == "chain":
                    for key in ("prior_bytes", "prior_packets"):
                        require(int(row[key]) > 0 if sites > 1 else int(row[key]) == 0, line)
                if mode == "chain":
                    face = face_readers[k] if sites == 2 and args.three else sites - 1
                    require(int(row["detector"]) == face, line)
                    if sites == 2:
                        require(int(row["boundary_detector"]) == boundary_readers[k], line)
            if migration or returning:
                if returning:
                    require(writers == 1 and sites == 3 and int(row["live"]) == 8
                            and int(row["rank2_cells"]) == CELLS // 3 and int(row["corner"]) == 2, line)
                else:
                    require(writers == 3 and int(row["rank2_cells"]) == 0 and int(row["live"]) == 2, line)
                for key in ("plan_bytes", "plan_packets"):
                    require(int(row[key]) > 0 if sites > 1 else int(row[key]) == 0, line)
                face, wall = int(row["detector"]), int(row["boundary_detector"])
                summary = {key: value for key, value in row.items()
                           if key not in ("mode", "detector", "boundary_detector")}
                if mode in ("clean", "return_clean"):
                    require(face == wall == -1, line)
                    clean_runs[sites, k] = summary
                else:
                    require(0 <= face < sites and 0 <= wall < sites and wall == int(row["corner"]), line)
                    if returning:
                        require((face, wall) == (1, 2), line)
                    require(clean_runs[sites, k] == summary, f"clean and repaired runs differ: {line}")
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

        def damaged_copies(path, k, faces=face_offsets):
            for label, offsets in (("face", faces), ("boundary", boundary_offsets)):
                copy = path.with_name(f"{path.name}.{label}")
                shutil.copyfile(path, copy)
                damage(copy, offsets[k])

        reject(2, 2, boundary_offsets)
        reference = run(2, 1, "resume")
        relayers = 3 if args.three else 2
        for writers, readers in ([(2, 2), (2, 3), (3, 2)] if args.three else [(2, 2)]):
            require(run(writers, readers, "relay" if readers == relayers else "resume") == reference,
                    f"{writers}->{readers}: accepted step count changed across owners")

        # Compare both cuts with an uninterrupted run. For three periodic
        # profiles a different tile size gives exactly the same global IDs.
        (root / "1").mkdir()
        run(1, 1, "control")
        if args.three:
            # Real step-3 files from three sites. Keep the original intact
            # and only damage copies, including the final wall or seam.
            source = root / "3"
            for k in ENDS:
                damaged_copies(source / f"{k}.ct", k)
            # Only the singleton's own checkpoint (and, for the second
            # trial, its damaged copies) is visible to each fresh reader.
            late_offsets = {k: 8 * (16 + 14 * donor + 9) for k, donor in late_faces.items()}
            for readers in (1, 2):
                for mode in ("clean", "repair"):
                    require(run(3, readers, mode) == reference, f"3->{readers} {mode} steps")
                    for k in ENDS:
                        second = source / f"{k}.ct.second"
                        require(filecmp.cmp(second, root / "1" / second.name, shallow=False),
                                f"3->{readers} {mode} {k}: mismatch at step 9")
                        if readers == 2:
                            second.unlink()
                    if readers == 1:
                        with tempfile.TemporaryDirectory(dir=root) as directory:
                            target = Path(directory)
                            for k, donor in late_faces.items():
                                second = source / f"{k}.ct.second"
                                saved = second.rename(target / second.name)
                                inspect(saved, k, donor, 0, 9)
                                if mode == "repair":
                                    damaged_copies(saved, k, late_offsets)
                            require(run(1, 3, f"return_{mode}", target) == reference,
                                    f"3->1->3 {mode} accepted step count changed")
            print("PASS 3->1->3 live step-8 readers, clean and repaired", len(ENDS), flush=True)
            print("PASS 3->1/2 live migration, repaired and clean step 9", len(ENDS), flush=True)

        (root / "retile").mkdir()
        run("retile", 1, "retile")
        chain = root / "chain"
        chain.mkdir()
        for k in ENDS:
            first = root / "2" / f"{k}.ct"
            later = root / "2" / f"{k}.ct.second"
            for path in (first, later):
                require(filecmp.cmp(path, root / "1" / path.name, shallow=False),
                        f"{path}: mismatch with uninterrupted run")
                if k in RETILE:
                    require(filecmp.cmp(path, root / "retile" / path.name, shallow=False),
                            f"{path}: retiling changed the stream")
            clean = later.rename(chain / later.name)
            damaged_copies(clean, k)

            # Real, independently inspected streams of identical length.
            # The two blasts even share the same mesh, gamma and end time.
            size = clean.stat().st_size
            for label, other in (("step", first), ("profile", root / "1" / f"{PEER[k]}.ct.second")):
                require(other.stat().st_size == size, f"{other}: size differs from {clean}")
                os.link(other, chain / f"{clean.name}.{label}")
            with clean.open("rb") as src:
                (chain / f"{clean.name}.short").write_bytes(src.read(16 * 8 - 1))
            tail = chain / f"{clean.name}.tail"
            shutil.copyfile(clean, tail)
            with tail.open("r+b") as stream:
                stream.truncate(size - 1)

        for readers in ([2, 3] if args.three else [2]):
            require(run(relayers, readers, "chain") == reference,
                    f"2->{relayers}->{readers} accepted step count changed")
        # Actually restart a B2 reader from the B4 writer where equivalent.
        for k in ENDS:
            name = f"{k}.ct.second"
            (root / ("retile" if k in RETILE else "1") / name).replace(chain / name)
        require(run(1, 1, "chain") == reference, "one-reader accepted step count changed")
        print("PASS both cuts, retiled streams, six late vetoes and exact recovery", len(ENDS), flush=True)


if __name__ == "__main__":
    main()
