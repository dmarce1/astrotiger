"""Exercise O2TRAC01 through the existing replay reader and check receiver APEX labels."""
import math
import os
from pathlib import Path
import shlex
import subprocess
import sys
from tempfile import TemporaryDirectory

os.environ.update(OCTOII_MICROPHYSICS=sys.argv[2], OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
                  MKL_NUM_THREADS="1", OCTOII_CUDA="0")
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import numpy as np
from tools.supernova.ejecta import History, replay

launcher = shlex.split(sys.argv[4]) if len(sys.argv) > 4 else []
sites = 2 if launcher else 1


def check(enabled):
    with TemporaryDirectory(prefix="octoII_tracers_") as directory:
        root = Path(directory)
        cmd = [*launcher, sys.argv[1], f"--directory={directory}", f"--sites={sites}",
               "--hpx:threads=1", "--hpx:bind=none",
               "--hpx:use-process-mask"]
        if launcher:
            cmd += ["--hpx:localities=2", "--hpx:ini=hpx.parcel.mpi.enable=1"]
        env = dict(os.environ, APEX_DISABLE="0" if enabled else "1", APEX_SCREEN_OUTPUT="1",
                   APEX_SUSPEND="0", APEX_TRACK_CPU_MEMORY="0", APEX_CSV_OUTPUT="0", APEX_ENABLE_CUDA="0")
        if launcher:
            subprocess.run([sys.argv[1], f"--directory={directory}", "--sites=1", "--prefix",
                            "--hpx:threads=1",
                            "--hpx:bind=none", "--hpx:use-process-mask"], cwd=root, check=True,
                           env=dict(env, APEX_DISABLE="1"))
        run = subprocess.run(cmd, cwd=root, env=env, text=True, stdout=subprocess.PIPE,
                             stderr=subprocess.STDOUT, errors="replace")
        output = run.stdout
        labels = ["octoII.tracers.capture.us", "octoII.tracers.sample_and_write.us",
                  "octoII.tracers.checkpoint.us", "octoII.tracers.restart.us"]
        if launcher:
            labels += ["octoII.actions.check_distributed_tracers.us", "octoII.tracers.migrate.us"]
        if (run.returncode or any((name in output) != enabled for name in labels)
                or any(f"trajectory site={rank} frames=9" not in output for rank in range(sites))):
            raise RuntimeError(f"HPX/APEX check failed ({run.returncode})\n{output}")
        print(f"APEX enabled={enabled}, sites={sites}")
        print(*(line for line in output.splitlines() if line.startswith(("cost ", "trajectory "))
                or any(name in line for name in labels)), sep="\n")
        costs = [dict(pair.split("=") for pair in line.split()[1:])
                 for line in output.splitlines() if line.startswith("cost ")]
        if len(costs) != sites:
            raise ValueError("Missing traffic counters")
        totals = {key: sum(int(r[key]) for r in costs)
                  for key in ("moved", "packets", "payload", "written")}
        if totals != dict(moved=2048 * (sites - 1), packets=4 * (sites - 1),
                          payload=2048 * 56 * (sites - 1), written=5 * (8 + 80 * 8192)):
            raise ValueError(f"Wrong endpoint traffic {totals}")
        data = (root / "reference.bin").read_bytes()
        histories = ["direct.bin", "restart.bin"]
        if launcher:
            histories.append("portable.bin")
        for name in histories:
            if (root / name).read_bytes() != data:
                raise ValueError(f"Serial mismatch in {name}")
        local = (root / "local.bin").read_bytes()
        mesh = (root / "mesh.bin").read_bytes()
        if not mesh.startswith(local):
            raise ValueError("Hydro field or seed order differs from serial")
        history = History(root / "restart.bin")
        np.testing.assert_array_equal(history.times, np.arange(9) / 8)
        np.testing.assert_array_equal(history.seeds[:, 0], np.arange(1, 5))
        np.testing.assert_array_equal(history.seeds[:, 1], np.arange(1, 5) / 8)
        np.testing.assert_array_equal(history.rows[5, :, 7], np.full(4, 5.5e9))
        np.testing.assert_array_equal(history.rows[5, :, 6], 4.e6 * (2. - history.rows[5, :, 0]))
        if not np.all(history.rows[5, :, 6] > history.rows[[4, 6], :, 6]):
            raise ValueError("Unresolved compression and expansion")
        np.testing.assert_array_equal(history.rows[1:3, 0, 0], [-.0625, .0625])
        if history.rows[::2, :, 7].max() != 1.e8:
            raise ValueError("Cadence control unexpectedly resolved the short peak")
        larger = History(root / "mesh.bin")
        np.testing.assert_array_equal(larger.times, np.arange(4) * .25e-6)
        np.testing.assert_allclose(larger.rows[:, 0, 0], [-75., -50., -25., -12.5], rtol=0., atol=4.e-14)
        if larger.units != (2.e7, 2.e8, 1.e-6) or len(list(larger)) != 64:
            raise ValueError("Box growth changed seed metadata")
        selected = History(root / "selected.bin")
        np.testing.assert_array_equal(selected.seeds, larger.seeds[32:])
        np.testing.assert_array_equal(selected.rows[0], larger.rows[0, 32:])
        yields = replay(larger.times, next(iter(larger)))
        if not math.isclose(math.fsum(yields.values()), 1., abs_tol=1.e-9):
            raise ValueError("Replay lost mass")
        return data, mesh, (root / "measure.bin").read_bytes()


baseline = check(False)
if sys.argv[3] == "ON" and check(True) != baseline:
    raise ValueError("APEX changed tracer histories")
print("Verified identical serial, distributed and restarted O2TRAC01 histories and remap clock")
