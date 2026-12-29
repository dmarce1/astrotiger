"""Cold Q3 restart. Each launch exits before the next reads its files."""

import argparse
import math
import os
from pathlib import Path
import shlex
import struct
import subprocess
import tempfile


def require(ok, message):
    if not ok:
        raise RuntimeError(message)


def inspect(path, kind, side):
    """Check the mesh, clock, field order and signed exterior mass integral."""
    first, last = (4, 36) if side else (0, 4)
    raw = path.read_bytes()
    require(len(raw) == 8 * (18 + (last - first) * 64 * 6 + 6 + 1), path)
    header = struct.unpack_from("=10QdQ4dQd", raw)
    require(header[:10] == (0x4f43545133303031, 1, 4, 6, 2, side, first, last, kind & 1,
                            (kind >> 1) & 1), path)
    require(abs(header[10] - 5 / 3) < 1.e-15 and header[11:13] == (2, 3 / 64), path)
    require(all(map(math.isfinite, header[13:16])) and header[13] > 0, path)
    require(header[16:] == (1, 1 / 64), path)
    checksum = 0
    for word, in struct.iter_unpack("=Q", memoryview(raw)[:-8]):
        checksum = ((checksum ^ word) * 1099511628211) & ((1 << 64) - 1)
    require(checksum == struct.unpack_from("=Q", raw, len(raw) - 8)[0], path)
    total = 0.
    weights = (1, 5, 5, 1)
    for i, u in enumerate(struct.iter_unpack("=6d", memoryview(raw)[144:-56])):
        require(all(map(math.isfinite, u)) and u[3] > 0 and u[5] > 0, path)
        p = (header[10] - 1) * (u[4] - .5 * sum(x*x for x in u[:3]) / u[3])
        require(p > 0 and (not kind & 1 or (u[3] >= .125 and p >= .1 - 1.e-15)), path)
        total += u[3] * weights[i % 4] * weights[i // 4 % 4] * weights[i // 16 % 4]
    flux = struct.unpack_from("=6d", raw, len(raw) - 56)
    require(all(map(math.isfinite, flux)) and any(flux), path)
    return total / (12**3 * (8 if side else 1)) + flux[3]


def damage(folder, index, side):
    path = folder / f"{index}.{side}"
    raw = bytearray(path.read_bytes())
    # First fine donor's density. The low bit changes the checksum but
    # leaves the state physically admissible. Truncate only the coarse file.
    flipped = path.with_suffix(f".{side}.flip")
    short = path.with_suffix(f".{side}.short")
    # Supply an otherwise valid fine file from the opposite solver.
    other = folder / f"{index ^ 2}.{side}" if side else path
    os.link(other, path.with_suffix(f".{side}.other"))
    if side:
        raw[144 + 3*8] ^= 1
        flipped.write_bytes(raw)
        os.link(path, short)
    else:
        short.write_bytes(raw[:-8])
        os.link(path, flipped)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("driver", type=Path)
    parser.add_argument("--launcher", required=True)
    parser.add_argument("--single", default="")
    args = parser.parse_args()

    def run(sites, mode, folder):
        command = shlex.split(args.launcher if sites == 2 else args.single)
        command += [str(args.driver.resolve()), "--hpx:threads=1", "--hpx:use-process-mask"]
        if sites == 2:
            command += ["--hpx:ini=hpx.parcel.mpi.enable=1", "--hpx:localities=2"]
        command += [f"--sites={sites}", f"--{mode}={folder}"]
        proc = subprocess.run(command, cwd=folder, text=True, timeout=90, stdout=subprocess.PIPE,
                              stderr=subprocess.STDOUT)
        rows = [line for line in proc.stdout.splitlines() if line.startswith("cold ")]
        save = mode == "save"
        count = 4 if save and sites == 1 else 8
        require(proc.returncode == 0 and len(rows) == count, proc.stdout)
        stages, attempts = (20, 26) if save else (30, 30)
        errors = []
        for index, line in enumerate(rows):
            row = dict(field.split("=") for field in line.split()[1:])
            expect = dict(id=index, sites=sites, mode=mode, steps=2 if save else 5,
                          rejected_files=0 if save else 3, stages=stages, values=stages*36*64*6,
                          halo=(sites-1)*20*attempts*115*8, packets=(sites-1)*4*attempts,
                          bitwise=1, valid=1)
            require(all(row[k] == str(v) for k, v in expect.items()), line)
            require(0 <= float(row["balance"]) < 1.e-13, line)
            errors.append((float(row["L1_rho"]), float(row["L1_p"])))
            print(line, flush=True)
        return errors

    with tempfile.TemporaryDirectory(prefix="mixed_q3_") as tmp:
        one, two = Path(tmp) / "one", Path(tmp) / "two"
        for sites, folder in enumerate((one, two), 1):
            folder.mkdir()
            run(sites, "save", folder)
            for i in range(4 * sites):
                total = 0.
                for side in range(2):
                    path = folder / f"{i}.{side}"
                    total += inspect(path, i, side)
                    if sites == 2:
                        require(path.read_bytes() == (one / f"{i%4}.{side}").read_bytes(), path)
                    damage(folder, i, side)
                initial = 4.5 if i & 1 else 8 * (1.1 + .02/3)
                require(abs(total - initial) < 1.e-12, f"mass at checkpoint {i}: {total}")
        split = run(2, "recover", one)
        joined = run(1, "recover", two)
        for a, b in zip(split, joined):
            require(all(abs(x-y) < 1.e-12 for x, y in zip(a, b)), (a, b))


if __name__ == "__main__":
    main()
