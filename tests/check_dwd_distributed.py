"""Compare complete synchronized DWD owner states, including gravity and boundary work."""
import argparse
from array import array
import csv
import math
import os
from pathlib import Path
import shlex
import struct
import subprocess
import tempfile

from check_dwd_merger import CONFIG, verify


def execute(options, program, sites, cuda, apex, *args, output=None, retry=None):
    launcher = shlex.split(options.launcher if sites > 1 else options.single)
    if any(Path(word).name == "hpxrun.py" for word in launcher):
        command = [*launcher, "-l", str(sites), "-t", "1", "--", program]
    else:
        command = [*launcher, program, "--hpx:threads=1"]
        if sites > 1:
            command.extend([f"--hpx:localities={sites}", "--hpx:ini=hpx.parcel.mpi.enable=1"])
    command.extend(["--hpx:use-process-mask", "--hpx:bind=none", *args])
    env = dict(os.environ, OCTOII_CUDA=str(int(cuda)),
               OCTOII_AMR_PROFILE="1", APEX_DISABLE=str(int(not apex)), APEX_SUSPEND="0",
               APEX_SCREEN_OUTPUT="1", APEX_ENABLE_CUDA="0", APEX_TRACK_CPU_MEMORY="0",
               APEX_CSV_OUTPUT="0")
    if output:
        env["OCTOII_DWD_TEST_OUTPUT"] = str(output)
    env.pop("OCTOII_DWD_TEST_RETRY", None)
    if retry is not None:
        env["OCTOII_DWD_TEST_RETRY"] = str(retry)
    result = subprocess.run(command, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                            text=True, errors="replace")
    if result.returncode:
        raise RuntimeError(f"{command} returned {result.returncode}\n{result.stdout}")
    records = {}
    for line in result.stdout.splitlines():
        if line.startswith("dwd_owner "):
            values = dict(word.split("=", 1) for word in line.split()[1:])
            site = int(values["site"])
            if site in records:
                raise ValueError(f"Unexpected second worker interval on locality {site}")
            records[site] = values
        if line.startswith(("dwd_hot ", "dwd_owner ", "cycle=")):
            print(line)
    if set(records) != set(range(sites)) or (output and f"dwd_hot sites={sites} " not in result.stdout):
        raise ValueError(f"Expected {sites} owners\n{result.stdout}")
    for site, values in records.items():
        if not int(values["cells"]):
            raise ValueError("Expected active owners on every locality")
        if sites > 1 and not all(int(values[key]) for key in ("halo_packets", "halo_bytes", "gravity_bytes")):
            raise ValueError(f"No remote exchange on locality {site}")
        for key in ("gpu_hydro_nodes", "gpu_source_nodes", "gpu_poisson_cells"):
            expected = cuda and (key != "gpu_poisson_cells" or site == 0)
            if bool(int(values[key])) != expected:
                raise ValueError(f"Unexpected {key} on locality {site}")
        if cuda and output and retry is None:
            # The compression persists through the second source half.
            # Every unmasked cell contributes 64 nodes per half. The fine
            # side executes twice as many RK stages as the coarse side.
            coarse, fine = (32, 256) if sites == 1 else ((32, 0), (0, 256))[site]
            active = (coarse - 16 if coarse else 0) + (fine - 64 if fine else 0)
            if int(values["gpu_source_nodes"]) != 2 * 64 * active:
                raise ValueError(f"Incorrect shock veto count on locality {site}")
            if int(values["gpu_hydro_nodes"]) != 3 * 64 * (coarse + 2 * fine):
                raise ValueError(f"Missing RK closure work on locality {site}")
    label = "octoII.actions.dwd_reactive_interval.us"
    if (label in result.stdout) != (sites > 1 and apex):
        raise ValueError(f"Wrong APEX state for {label}\n{result.stdout}")


def run(options, path, sites, cuda, apex, retry=None):
    execute(options, options.executable, sites, cuda, apex, output=path, retry=retry)
    data = array("d")
    data.frombytes(path.read_bytes())
    if len(data) != 6 + 288 * (18 * 10 + 4) or not all(map(math.isfinite, data)):
        raise ValueError("Unexpected DG3 snapshot or nonfinite coefficient")
    return data


def compare(name, reference, actual, tolerance):
    error, index = max((abs(a - b) / (1 + abs(a)), i)
                       for i, (a, b) in enumerate(zip(reference, actual, strict=True)))
    print(f"{name} values={len(actual)} max_scaled_error={error:.8g} index={index}")
    if error > tolerance:
        raise ValueError(f"{name} value {index} changed from {reference[index]} to {actual[index]}")


def compare_histories(reference, actual):
    # The underresolved smoke case uses one fixed population of aprox13
    # tracers. A restart must copy the seed and the saved frames unchanged.
    left, right = [(directory / "tracers.bin").read_bytes() for directory in (reference, actual)]
    magic, count, species = struct.unpack_from("<8sQQ", left)
    if magic != b"O2TRAC01" or species != 13 or len(left) != len(right):
        raise ValueError("Invalid smoke tracer header or length")
    frame = 8 * (1 + 10 * count)
    if len(left) != 8 * (6 + species + count * (1 + species)) + 3 * frame or left[:-frame] != right[:-frame]:
        raise ValueError("Changed pre-restart tracer history")
    a, b = [array("d", data[-frame:]) for data in (left, right)]
    if not all(map(math.isfinite, a)) or not all(map(math.isfinite, b)) or a[0] != b[0]:
        raise ValueError("Invalid endpoint sample or time")
    compare("tracer frame", a, b, 2.e-10)
    rows = []
    for directory in (reference, actual):
        with (directory / "binary.csv").open() as stream:
            rows.append(list(csv.DictReader(stream)))
    if rows[0][:-1] != rows[1][:-1]:
        raise ValueError("Changed pre-restart diagnostics")
    # Normalize differences in signed losses and residuals by the full
    # budget. A residual close to zero can change sign under roundoff.
    x, y = rows[0][-1], rows[1][-1]
    budgets = {"energy_error_erg": "energy_erg", "Jz_error": "Jz", "escaped_Jz": "Jz",
               "mass_error_g": "mass_g"}
    for key in x:
        if abs(float(x[key]) - float(y[key])) > 2.e-10 * (1 + abs(float(x[budgets.get(key, key)]))):
            raise ValueError(f"Different {key} in restarted binary")


def smoke(options, directory):
    seed = directory / "step1"
    config = f"--run.configFile={CONFIG}"
    execute(options, options.merger, 1, False, False, config, f"--dwd.directory={seed}", "--dwd.steps=1")
    reference = None
    for cuda in range(1 + int(options.cuda)):
        for sites in (1, 2):
            case = directory / f"smoke_{cuda}_{sites}"
            execute(options, options.merger, sites, cuda, False, config, f"--dwd.directory={case}",
                    "--dwd.restart=true", f"--dwd.recoverFrom={seed}")
            verify(case)
            if reference:
                compare_histories(reference, case)
            else:
                reference = case


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable")
    parser.add_argument("--launcher", required=True, help="HPX launcher for two localities")
    parser.add_argument("--single", default="", help="Optional one-locality launcher")
    parser.add_argument("--cuda", action="store_true")
    parser.add_argument("--apex", action="store_true")
    parser.add_argument("--merger", help="Also run the mapped restart through this dwd_merger executable")
    options = parser.parse_args()
    with tempfile.TemporaryDirectory() as scratch:
        path = Path(scratch)
        cpu = run(options, path / "cpu", 1, False, False)
        for cuda in range(1 + int(options.cuda)):
            engine = "cuda" if cuda else "cpu"
            single = run(options, path / "cuda", 1, True, False) if cuda else cpu
            if cuda:
                compare("cpu/cuda", cpu, single, 2.e-10)
            pair = run(options, path / f"{engine}.two", 2, cuda, False)
            compare(f"{engine} one/two", single, pair, 2.e-12)
            if options.apex:
                profile = run(options, path / f"{engine}.apex", 2, cuda, True)
                compare(f"{engine} APEX", pair, profile, 0.)
            requested = 8.e-6
            retry = run(options, path / f"{engine}.retry", 2, cuda, False, requested)
            if not 0 < retry[0] < requested:
                raise ValueError("Expected the hot owner to reject the requested step")
            clean = run(options, path / f"{engine}.clean", 2, cuda, False, retry[0])
            compare(f"{engine} rollback", clean, retry, 0.)
        if options.merger:
            smoke(options, path)


if __name__ == "__main__":
    main()
