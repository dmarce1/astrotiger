"""Cold CLI recovery on a different HPX placement, including live AMR."""
import argparse
import math
from pathlib import Path
import shlex
import struct
import tempfile

from check_mcfld_uniform import execute, require


def command(driver, launcher, count):
    if count == 1:
        return [driver, "--hpx:threads=1"]
    if any(Path(s).name == "hpxrun.py" for s in launcher):
        cmd = [*launcher, "-l", str(count), "-t", "1", "--", driver]
    else:
        cmd = [*launcher, driver, f"--hpx:localities={count}", "--hpx:threads=1",
               "--hpx:ini=hpx.parcel.mpi.enable=1"]
    return [*cmd, "--amr.distributed=true"]


def compare(reference, actual):
    a, x = reference
    b, y = actual
    for key in ("steps", "regrids", "level", "packets", "leaves", "diffusion_cells",
                "radiation_steps", "passes", "retries", "hydro_leaf_steps", "diffusion_leaf_steps"):
        require(a[key] == b[key], (key, a[key], b[key]))
    for key in ("time_s", "mc_to_diffusion", "diffusion_to_mc", "injected", "escaped",
                "external_work"):
        require(math.isclose(float(a[key]), float(b[key]), rel_tol=3.e-10, abs_tol=1.e-13),
                (key, a[key], b[key]))
    for i, (before, after) in enumerate(zip(x, y)):
        require(before.keys() == after.keys(), (before, after))
        for key, value in before.items():
            require(math.isclose(value, after[key], rel_tol=3.e-10, abs_tol=1.e-13),
                    (key, i, value, after[key]))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("driver", type=Path)
    parser.add_argument("--launcher", type=shlex.split, required=True)
    parser.add_argument("--three", type=shlex.split, required=True)
    args = parser.parse_args()
    driver = str(args.driver.resolve())
    one = command(driver, [], 1)
    two = command(driver, args.launcher, 2)
    three = command(driver, args.three, 3)
    config = ["--run.mode=interface", "--mcfld.transport=hybrid", "--mcfld.packetsPerCell=4",
              "--mcfld.subcellInterface=true", "--amr.levels=1", "--amr.subcycle=true",
              "--amr.regridInterval=1", "--mcfld.hydro=false"]
    options = [*config, "--run.finalTime=.06", "--checkpoint.interval=1"]
    with tempfile.TemporaryDirectory(prefix="mcfld_cold_") as path:
        root = Path(path)
        reference = execute(one, options, root / "serial")
        stats = reference[0]
        require(stats["steps"] == "3" and stats["level"] == "1" and
                int(stats["radiation_steps"]) >= 6 and int(stats["packets"]) > 0 and
                int(stats["diffusion_cells"]) > 0, stats)

        def image(directory, step):
            return root / directory / f"mcfld_checkpoint_{step}.bin"

        seed = execute(two, [*options, "--amr.partition=level"], root / "seed")
        compare(reference, seed)
        first = image("seed", 1)
        data = first.read_bytes()
        require(len(data) > 512, len(data))
        # Change the last packet energy into a signalling NaN without
        # performing any floating-point conversion in the test process.
        offset = len(data) - 4 - 4 * 8  # energy, cell, remaining, RNG, then CRC32
        broken = data[:offset] + struct.pack("<Q", 0x7ff0000000000001) + data[offset + 8:]
        for k, (content, reason) in enumerate([
                (broken, "nonfinite scalar"),
                (data[:-1], "wrong payload size"),
                (data[:-5] + bytes([data[-5] ^ 1]) + data[-4:], "checksum mismatch"),
                (data + b"x", "wrong payload size")]):
            bad = root / f"bad{k}.bin"
            bad.write_bytes(content)
            execute(two, [*options, f"--checkpoint.restart={bad}"], root / f"reject{k}", reason)

        execute(two, [*options, "--mcfld.seed=193", f"--checkpoint.restart={first}"],
                root / "wrong", "configuration or regrid schedule")
        execute(one, [*config, "--run.finalTime=.01", f"--checkpoint.restart={first}"],
                root / "past", "exceeds run.finalTime")
        middle = execute(three, [*options, "--amr.partition=domain",
                                 f"--checkpoint.restart={first}"], root / "middle")
        compare(reference, middle)
        require(middle[0]["active_sites"] == "3" and not image("middle", 1).exists(), middle[0])
        last = execute(two, [*config, "--run.finalTime=.06", "--amr.partition=morton",
                             "--checkpoint.interval=0",
                             f"--checkpoint.restart={image('middle', 2)}"], root / "last")
        compare(reference, last)
        stats = last[0]
        require(stats["active_sites"] == "2" and int(stats["migrations"]) > 0 and
                int(stats["ghost_values"]) >= int(stats["ghost_reads"]) > 0, stats)
        require(not list((root / "last").glob("*.bin")) and first.read_bytes() == data, first)

        # A uniform hydro run exercises whole-cell frames and a restart with
        # no further steps, as well as continuing in a fresh local process.
        base = ["--run.mode=interface", "--mcfld.hydro=true", "--mcfld.packetsPerCell=4",
                "--run.finalTime=.04", "--checkpoint.interval=1"]
        uniform = execute(one, base, root / "gas")
        for step in (1, 2):
            resumed = execute(one, [*base, f"--checkpoint.restart={image('gas', step)}"],
                              root / f"gas{step}")
            compare(uniform, resumed)
            require(uniform == resumed, "same placement changed the uniform trajectory")


if __name__ == "__main__":
    main()
