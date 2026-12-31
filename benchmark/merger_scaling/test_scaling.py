"""Tiny fabricated records for reducer tests only. No solver or launcher dependencies."""
import copy
from pathlib import Path
import struct
import tempfile
import unittest

import capacity
import crossings
from history import spread
from instrument import overlay
from measure import APEX, collect
from parity import CELL, compare
from plan import recipes


class Scaling(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.config = self.root/"fixture.ini"
        self.config.write_text("synthetic")
        self.seed = self.data("seed", 0)
        self.spec = dict(source_revision="a"*40, machine="test", allocation="host",
                         origin="synthetic", fixture_id="detached", intervals=3, warmup=1,
                         stop_s=4, threads_per_site=1)
        self.run = self.data("run", 4)

    def data(self, name, cycles):
        path = self.root/name
        path.mkdir()
        for f in ("primary.data", "secondary.data", "restart.h5"):
            (path/f).write_bytes(b"test")
        with (path/"tracers.bin").open("wb") as binary, (path/"binary.csv").open("w") as f:
            binary.write(struct.pack("<8sQQ", b"O2TRAC01", 1, 13) + bytes(8*30))
            f.write("cycle,time_s,level,cells,poisson_width,dx_min_cm,energy_erg\n")
            for i in range(cycles+1):
                binary.write(struct.pack("<11d", i, .25*(-1)**i, *([0.]*9)))
                f.write(f"{i},{i},0,8,2,1,10\n")
        return path

    def plans(self, audit):
        return list(recipes(self.spec, self.config, self.seed, self.root, self.root/"cases", audit))

    def case(self, arm="cpu_full_off_1", audit=False, change=None):
        m = next(x["manifest"] for x in self.plans(audit) if x["name"] == arm)
        m["executable_sha256"] = "b"*64
        gpu, distributed = int(m["backend"] == "cuda"), int(m["localities"] == 2)
        compact, screen = int(m["storage"] == "compact"), int(m["screen"] == "on")
        log = self.root/"run.log"
        lines = []
        if audit and distributed:
            lines.append(APEX)
        for i in range(1, 5):
            for site in range(m["localities"]):
                lines.append(f"dwd_owner site={site} cells={8//m['localities']} halo_bytes={distributed*10} "
                             f"halo_packets={distributed} gravity_bytes={distributed*4} heat=0 "
                             f"gpu_poisson_cells={gpu*(1-site)} gpu_hydro_nodes={gpu} gpu_source_nodes={gpu}")
                lines.append(f"merger_owner site={site} owner_s={2+site} rss=80 retries={int(i == 2)} "
                             f"fallbacks=0 cpu_points={1-gpu} device_points={gpu} compact_patches={compact}")
            lines.append(f"merger_step cycle={i} levels=8 updates=8 fine_steps=1 advance_s={100 if i==1 else 5} "
                         f"adapt_s=1 orbit_s=1 history_s=1 checkpoint_s=1 regrid={int(i==3)} rss=100 "
                         f"regrid_hwm={90 if i==3 else 0} checkpoint_bytes=4 transfer_bytes={distributed*20} "
                         f"transfer_packets={distributed*2} gravity_packets={distributed*2} "
                         f"screen={screen} compact_build={compact}")
            if audit:
                (self.run/f"audit_{i}.bin").write_bytes(CELL.pack(*([1.]*20))*8)
                if distributed:
                    (self.run/f"owners_{i-1}.txt").write_text(
                        "2 1 1\n"+"".join(f"0 {x} {y} {z} {x}\n" for x in range(2)
                                          for y in range(2) for z in range(2)))
        data = "\n".join(lines)
        log.write_text(data.replace(*change, 1) if change else data)
        return collect(m, self.config, self.seed, self.run, log)

    def test_build_overlay(self):
        for screen in (True, False):
            for compact in (True, False):
                files = overlay(screen, compact)
                self.assertEqual(len(files), 5)
                self.assertTrue(all(len(s.splitlines()) <= 999 for s in files.values()))
                self.assertIn("ScreenCold = "+str(screen).lower(), files["include/nuclear_dg.hpp"])
                self.assertEqual("false && reactions" not in files["src/amr_hydro.cpp"], compact)
                self.assertIn("probe.finish(", files["src/dwd_merger.cpp"])

    def test_matrix(self):
        plans = self.plans(False)
        self.assertEqual(len(plans), 10)
        for r in plans:
            self.assertIn("--dwd.steps=4", r["argv"])
            self.assertEqual(self.case(r["name"])["summary"]["accepted"], 3)

    def test_cost(self):
        report = self.case("cuda_full_on_2")
        s = report["summary"]
        self.assertEqual((s["physical_s"], s["wall_s"], s["retries"], s["regrids"]), (3, 27, 1, 1))
        self.assertEqual(s["logical_bytes"], 3*48)
        self.assertEqual(s["logical_packets"], 3*6)
        self.assertEqual(s["rss_bytes"], [100, 80])
        self.assertEqual(s["checkpoint_bytes"], 12)
        self.assertAlmostEqual(s["max_imbalance"], 1.2)
        self.assertEqual(spread([1, 7, 8, 10])["mad"], 1.5)

    def test_veto(self):
        for bad in [("fallbacks=0", "fallbacks=1"), ("site=1", "site=3"), ("levels=8", "levels=7"),
                    ("gpu_source_nodes=1", "gpu_source_nodes=0"), ("advance_s=5", "advance_s=nan"),
                    ("retries=1", "retries=0"), ("transfer_packets=2", "transfer_packets=0"),
                    ("screen=1", "screen=0"), ("merger_owner ", "missing ")]:
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                self.case("cuda_full_on_2", change=bad)
        with self.assertRaises(ValueError):
            self.case("cuda_full_on_2", True, (APEX, "missing"))

    def test_prefix(self):
        with (self.run/"tracers.bin").open("r+b") as f:
            f.seek(40)
            f.write(b"X")
        with self.assertRaisesRegex(ValueError, "prefix"):
            self.case()

    def test_parity_crossings(self):
        ref = self.case(audit=True)
        a = self.run
        self.run = self.data("second", 4)
        b = self.run
        test = self.case("cuda_full_on_2", True)
        self.assertEqual(compare(ref, test, a, b)["accepted"], 4)
        track = self.root/"front.csv"
        track.write_text("cycle,x_cm,y_cm,z_cm\n"+"".join(f"{i},{.25*(-1)**i},0,0\n" for i in range(5)))
        records = crossings.crossings(test, b, track)
        self.assertTrue(all(r["tracer_crossings"] == 1 and r["front_crossing"] for r in records))
        self.assertIsNone(crossings.crossings(test, b)[0]["front_crossing"])
        with (b/"audit_2.bin").open("r+b") as f:
            f.seek(4*8)
            f.write(struct.pack("<d", 0))
        with self.assertRaisesRegex(ValueError, "shock mask"):
            compare(ref, test, a, b)

    def test_shared_limits(self):
        report = self.case("cuda_full_off_2")
        spec = dict(machine="test", allocation="host", host_by_site=["h"]*2, device_by_site=["g"]*2,
                    retained_bytes=5, planned_history_bytes=500,
                    limits_bytes={"host/h": 225, "device/g": 99, "disk": 800})
        self.assertIsNone(capacity.resources(report, spec)["pilot_fit"])
        report["manifest"].update(device_peak_bytes=[40, 40], device_peak_evidence_sha256="a"*64)
        self.assertFalse(capacity.resources(report, spec)["pilot_fit"])
        spec["limits_bytes"]["device/g"] = 100
        self.assertTrue(capacity.resources(report, spec)["pilot_fit"])
        report["summary"]["regrids"] = 0
        self.assertIsNone(capacity.resources(report, spec)["pilot_fit"])

    def test_holdout(self):
        first = self.case()
        second = copy.deepcopy(first)
        second["log_sha256"] = "c"*64
        target = dict(peak_cells=16, updates_per_physical_s=[16, 20], imbalance_factor=1.2)
        pred = capacity.forecast([first, second], target)
        self.assertEqual(pred["predicted_wall_per_physical"], [18, 27])
        with self.assertRaises(ValueError):
            capacity.verify(pred, second)
        larger = copy.deepcopy(first)
        larger["log_sha256"] = "d"*64
        larger["summary"].update(peak_cells=16, wall_per_physical=22)
        self.assertTrue(capacity.verify(pred, larger)["in_range"])
        larger["summary"]["wall_per_physical"] = 30
        self.assertFalse(capacity.verify(pred, larger)["in_range"])
        larger["manifest"]["machine"] = "other"
        with self.assertRaises(ValueError):
            capacity.verify(pred, larger)

    def test_layout(self):
        for tag, depth in (("mehta_like", 5), ("octoII", 6)):
            layout = [128**3-1]+[7]*(depth-1)+[8]
            row = capacity.hierarchy(tag, layout)
            self.assertEqual(row["leaves"], 128**3+7*depth)
            self.assertEqual(row["state_with_margin_bytes"], 1800*sum(layout))
            with self.assertRaises(ValueError):
                capacity.hierarchy(tag, [0]+layout[1:])


if __name__ == "__main__":
    unittest.main(verbosity=2)
