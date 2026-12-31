"""Run the actual mapped binary and compare an interrupted trajectory to a continuous run."""
import csv
import math
from pathlib import Path
import struct
import subprocess
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tools import physical_constants as pc

SUN = pc.SOLAR_MASS
ROOT = Path(__file__).resolve().parents[1]
CONFIG = ROOT / "benchmark/dwd_merger/smoke.ini"


def run(directory, *extra, failure=None):
    command = [sys.argv[1], "--hpx:threads=1", "--hpx:use-process-mask",
               f"--run.configFile={CONFIG}", f"--dwd.directory={directory}", *extra]
    result = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    print(result.stdout, flush=True)
    if failure:
        if not result.returncode or failure not in result.stdout:
            raise AssertionError(f"Expected rejection containing {failure}")
    elif result.returncode:
        raise RuntimeError(f"Driver failed with status {result.returncode}")
    elif "--dwd.restart=true" not in extra:
        if "--dwd.equilibriumOnly=true" not in extra:
            assert "DWD release latch passed on probe" in result.stdout
        assert result.stdout.count("He4_Msun=0.01") == 2


def profiles(directory):
    for name, mass, temperature in (("primary", 1., 1.e7), ("secondary", .6, 8.e6)):
        with (directory / f"{name}.data").open() as stream:
            columns = next(stream).split()
            zones = [dict(zip(columns, map(float, line.split()))) for line in stream]
        assert math.isclose(zones[0]["mass"], mass, abs_tol=1.e-10)
        assert all(outer["radius_cm"] > inner["radius_cm"] and outer["mass"] > inner["mass"]
                   for outer, inner in zip(zones, zones[1:]))
        for row in zones:
            he = float(row["mass"] > mass - .01 + 1.e-12)
            assert row["he4"] == he and row["c12"] == row["o16"] == .5 * (1 - he)
            assert abs(row["temperature"] / temperature - 1.) < 1.e-3
        assert abs(max(row["mass"] for row in zones if not row["he4"]) - (mass - .01)) < 1.e-10


def verify(directory):
    with (directory / "binary.csv").open() as stream:
        rows = [dict((k, float(v)) for k, v in row.items()) for row in csv.DictReader(stream)]
    assert [r["cycle"] for r in rows] == [0, 1, 2]
    first = rows[0]
    assert first["poisson_width"] == 16 and not first["point_mass_L1"]
    assert first["level"] == 1 and 8**3 < first["cells"] < 16**3
    for key, expected in (("mass_g", 1.6), ("He4_g", .02), ("C12_g", .79), ("O16_g", .79)):
        assert abs(first[key] / SUN - expected) < 1.e-7
    assert first["Ni56_g"] == 0 and first["dense_peak_K"] < 1.01e7
    for row in rows:
        assert all(map(math.isfinite, row.values()))
        assert abs(row["mass_error_g"]) < 1.e-10 * SUN
        assert abs(row["energy_error_erg"]) < 1.e-8 * abs(first["energy_erg"])
        assert abs(row["Jz_error"]) < 1.e-8 * abs(first["Jz"])
        assert max(row["dense_peak_K"], row["He_T_K"]) < 1.01e7
        assert row["primary_bound_g"] > 0 and row["secondary_bound_g"] > 0
        assert row["L1_valid"] and row["driving"] and row["L1_rho"] < 1.e4
    assert rows[-1]["drive_work_erg"] < 0 and rows[-1]["drive_dJz"] < 0
    assert rows[-1]["time_s"] > rows[1]["time_s"] > 0
    with (directory / "tracers.bin").open("rb") as stream:
        magic, count, k, *units = struct.unpack("<8sQQddd", stream.read(48))
        assert magic == b"O2TRAC01" and count > 1 and k == 13 and units == [1.e6, 1.e8, 80.]
        ids = struct.unpack("<13Q", stream.read(104))
        mass = helium = 0.
        for _ in range(count):
            m, *x = struct.unpack("<14d", stream.read(112))
            assert m > 0 and abs(sum(x) - 1) < 1.e-12
            mass += m
            helium += m * x[ids.index(2004)]
        assert abs(mass/SUN - 1.6) < 1.e-7 and abs(helium/SUN - .02) < 1.e-7
        for row in rows:
            assert struct.unpack("<d", stream.read(8))[0] == row["time_s"]
            for _ in range(count):
                sample = struct.unpack("<10d", stream.read(80))
                assert max(map(abs, sample[:3])) < 4.e9
                assert min(sample[6:9]) > 0 and sample[9] < 0
        assert not stream.read(1)


def main():
    with tempfile.TemporaryDirectory(dir=Path.cwd(), prefix="dwd_test_") as scratch:
        prefix = Path(scratch)
        uninterrupted = prefix / "continuous"
        resumed = prefix / "resumed"
        run(uninterrupted)
        verify(uninterrupted)
        profiles(uninterrupted)
        run(prefix / "import", "--dwd.equilibriumOnly=true",
            f"--dwd.primary={uninterrupted / 'primary.data'}",
            f"--dwd.secondary={uninterrupted / 'secondary.data'}")
        profiles(prefix / "import")
        run(resumed, "--dwd.steps=1")
        run(resumed, "--dwd.restart=true", "--dwd.fraction=0.05", failure="dwd_fraction")
        run(resumed, "--dwd.restart=true")
        verify(resumed)
        for name in ("binary.csv", "tracers.bin"):
            assert (uninterrupted / name).read_bytes() == (resumed / name).read_bytes(), name
        with (resumed / "binary.csv").open("a") as stream:
            stream.write("partial")
        run(resumed, "--dwd.restart=true", failure="dwd_binary_bytes")
        with (resumed / "tracers.bin").open("ab") as stream:
            stream.write(b"partial")
        recovered = prefix / "recovered"
        run(recovered, "--dwd.restart=true", f"--dwd.recoverFrom={resumed}")
        verify(recovered)
        for name in ("binary.csv", "tracers.bin"):
            assert (uninterrupted / name).read_bytes() == (recovered / name).read_bytes(), name
            assert (resumed / name).read_bytes().endswith(b"partial")
        run(prefix / "invalid", "--dwd.preset=Quad_Det", failure="Double_Det")
        print("Double_Det AMR, budgets, work, tracers and restart passed")


if __name__ == "__main__":
    main()
