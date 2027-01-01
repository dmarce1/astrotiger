"""Tiny fabricated records for reducer tests only. No solver or launcher dependencies."""
import copy
import json
from pathlib import Path
import struct
import tempfile
import unittest

import capacity
import crossings
from history import spread
from instrument import overlay
from measure import APEX, base_width, collect, digest, observer, subcycle_work
from pilot import paired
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

    def case(self, arm="cpu_full_off_1", audit=False, change=None, phases=False):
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
            markers = ""
            if phases:
                lines.append(f"merger_gravity cycle={i} pid=70 begin_ns={i}10 end_ns={i}40")
                if i == 3:
                    lines.append("merger_gravity cycle=3 pid=70 begin_ns=365 end_ns=380")
                    lines.append("merger_regrid cycle=3 pid=70 begin_ns=350 end_ns=390")
                markers = f"windows={3 if i == 3 else 1} "
            lines.append(f"merger_step cycle={i} {markers}levels=8 updates=8 fine_steps=1 advance_s={100 if i==1 else 5} "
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
                self.assertEqual(len(files), 6)
                self.assertIn("merger_probe::gravity", files["src/gravity.cpp"])
                self.assertTrue(all(len(s.splitlines()) <= 999 for s in files.values()))
                self.assertIn("ScreenCold = "+str(screen).lower(), files["include/nuclear_dg.hpp"])
                self.assertEqual("false && reactions" not in files["src/amr_hydro.cpp"], compact)
                self.assertIn("probe.finish(", files["src/dwd_merger.cpp"])

    def test_matrix(self):
        plans = self.plans(False)
        self.assertEqual(len(plans), 10)
        for r in plans:
            self.assertIn("--dwd.steps=4", r["argv"])
            self.assertIn("--hpx:use-process-mask", r["argv"])
            self.assertIn("--hpx:print-bind", r["argv"])
            self.assertEqual([a for a in r["argv"] if a.startswith("--hpx:bind=")], ["--hpx:bind=compact"])
            self.assertEqual(self.case(r["name"])["summary"]["accepted"], 3)

    def observe(self, report, change=None):
        samples = [dict(site=i, pid=70+i, host="h", exit=0, through_exit=True,
                        rss_bytes=rss, device="g", device_bytes=40)
                   for i, rss in enumerate(report["summary"]["rss_bytes"])]
        samples[0].update(gravity_rss_bytes=95, regrid_rss_bytes=88)
        data = dict(log_sha256=report["log_sha256"], period_ms=5, processes=samples)
        if len(samples) == 2:
            data["hpx"] = dict(cycles=[1, 4], parcelport="tcp",
                               sent=[dict(bytes=[100, 250], messages=[1, 4], parcels=[1, 7])
                                     for _ in samples])
        if change:
            change(data)
        path = self.root/"observer.json"
        path.write_text(json.dumps(data))
        return observer(report, path)

    def test_observer(self):
        report = self.case("cuda_full_off_2")
        peaks = self.observe(report)
        self.assertEqual(peaks["hpx_sent"], dict(bytes=300, messages=6, parcels=12))
        self.assertEqual(peaks["gravity_rss_bytes"], 95)
        self.assertEqual(peaks["rss_bytes"], [100, 80])
        for bad in [lambda d: d.update(log_sha256="1"*64),
                    lambda d: d["processes"][1].update(pid=70),
                    lambda d: d["processes"][0].update(through_exit=False),
                    lambda d: d["processes"][0].update(rss_bytes=99),
                    lambda d: d["processes"][0].update(gravity_rss_bytes=101),
                    lambda d: d["processes"][1].update(device_bytes=0),
                    lambda d: d["hpx"].update(cycles=[0, 4]),
                    lambda d: d["hpx"]["sent"][1].update(bytes=[300, 250])]:
            with self.assertRaises(ValueError):
                self.observe(report, bad)

    def test_phase_samples(self):
        report = self.case(phases=True)
        path = self.root/"rss.csv"
        data = self.root/"observations.json"
        header = "pid,begin_ns,end_ns,rss_bytes\n"
        # Ignore warm-up, and reads crossing the solve boundaries. A solve
        # within the regrid can contribute to both sampled maxima.
        rows = ("70,120,130,99\n70,205,215,98\n70,220,230,60\n70,312,340,65\n"
                "70,351,355,80\n70,366,369,77\n70,410,430,75\n")

        def reduce(raw):
            path.write_text(header+raw)
            pid = dict(site=0, host="h", pid=70, exit=0, through_exit=True, rss_bytes=100)
            data.write_text(json.dumps(dict(processes=[pid], samples_sha256=digest(path),
                                             period_ms=1, log_sha256=report["log_sha256"])))
            return observer(report, data, path)

        result = reduce(rows)
        self.assertEqual(result["gravity_rss_bytes"], 77)
        self.assertEqual(result["regrid_rss_bytes"], 80)
        self.assertEqual([x["samples"] for x in result["events"]["gravity"]], [1]*4)
        partial = reduce(rows.replace("70,366,369,77\n", ""))
        self.assertIsNone(partial["gravity_rss_bytes"])
        self.assertEqual(partial["regrid_rss_bytes"], 80)
        path.write_text(header+rows)
        with self.assertRaisesRegex(ValueError, "Wrong RSS sample"):
            observer(report, data, path)
        for bad in ["71,500,550,60", "70,400,500,50", "70,500,550,101"]:
            with self.assertRaisesRegex(ValueError, "Invalid console RSS"):
                reduce(rows+bad)
        with self.assertRaisesRegex(ValueError, "Incomplete gravity"):
            self.case(phases=True, change=("windows=3", "windows=2"))
        with self.assertRaisesRegex(ValueError, "Need raw RSS"):
            self.observe(report)

    def test_paired(self):
        left = self.case(audit=True)
        self.run = self.data("audit_pair", 4)
        right = self.case("cuda_full_off_2", audit=True)
        timings = []
        for i in range(4):
            self.run = self.data(f"timing_{i}", 4)
            run = self.case("cuda_full_off_2" if i % 2 else "cpu_full_off_1",
                            change=("advance_s=5", f"advance_s={6+i}"))
            run["observer"] = self.observe(run)
            timings.append(run)
        # A whole-socket CPU comparison uses the same binary on 12 versus 6+6 workers.
        self.run = self.data("cpu_pair", 4)
        cpu = self.case("cpu_full_off_2", audit=True)
        left["manifest"]["controls"]["threads_per_site"] = 12
        cpu["manifest"]["controls"]["threads_per_site"] = 6
        self.assertEqual(compare(left, cpu, self.root/"run", self.run)["accepted"], 4)
        for key, value in (("threads_per_site", 5), ("stop_s", 5), ("steps", 3)):
            altered = copy.deepcopy(cpu)
            altered["manifest"]["controls"][key] = value
            with self.assertRaisesRegex(ValueError, "Unmatched"):
                compare(left, altered, self.root/"run", self.run)
        same_budget = []
        self.run = self.data("timing_cpu_pair", 4)
        for i in (0, 2):
            first = copy.deepcopy(timings[i])
            first["manifest"]["controls"]["threads_per_site"] = 12
            second = self.case("cpu_full_off_2", change=("advance_s=5", f"advance_s={6+i}"))
            second["manifest"]["controls"]["threads_per_site"] = 6
            same_budget.extend((first, second))
        result = paired(left, cpu, same_budget)
        self.assertEqual(result["workers"], [12, 12])
        self.assertEqual(result["by_round"], [1., 1.])
        cpu["manifest"]["executable_sha256"] = "f"*64
        with self.assertRaisesRegex(ValueError, "Different scaling binaries"):
            paired(left, cpu, timings)
        left["manifest"]["controls"]["threads_per_site"] = 1
        p = paired(left, right, timings)
        self.assertEqual(p["workers"], [1, 2])
        self.assertEqual(p["rounds"], 2)
        self.assertAlmostEqual(p["by_round"][0], 28/29)
        self.assertAlmostEqual(p["by_round"][1], 30/31)
        self.assertEqual(p["candidate"]["observer_peaks"]["device_bytes"], [40, 40])
        self.assertEqual(p["candidate"]["largest_median_phase"], "advance_s")
        self.assertIsNone(p["reference"]["hpx"])
        with self.assertRaisesRegex(ValueError, "Reused"):
            paired(left, right, timings[:2]*2)
        for key in ("input_sha256", "config_sha256", "appended_sha256"):
            changed = copy.deepcopy(timings)
            changed[2][key] = "wrong"
            with self.assertRaisesRegex(ValueError, "Replay mismatch"):
                paired(left, right, changed)
        timings[1]["intervals"][2]["levels"] = [0, 64]
        with self.assertRaisesRegex(ValueError, "Replay mismatch"):
            paired(left, right, timings)

    def test_cost(self):
        report = self.case("cuda_full_on_2")
        s = report["summary"]
        self.assertEqual((s["physical_s"], s["wall_s"], s["retries"], s["regrids"]), (3, 27, 1, 1))
        self.assertEqual(s["logical_bytes"], 3*48)
        self.assertEqual(s["logical_packets"], 3*6)
        self.assertEqual(s["logical_by_source"]["bytes"], dict(dispatch=60, halo=60, gravity=24))
        self.assertEqual(s["tracer_bytes"], 3*88)
        self.assertEqual(s["history_bytes"], s["tracer_bytes"]+s["csv_bytes"])
        self.assertGreater(s["run_history_bytes"], s["history_bytes"])
        self.assertEqual(s["peak_poisson_width"], 2)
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
        report["observer"] = self.observe(report)
        with self.assertRaisesRegex(ValueError, "placement"):
            capacity.resources(report, dict(spec, host_by_site=["h", "x"]))
        with self.assertRaisesRegex(ValueError, "history"):
            capacity.resources(report, dict(spec, planned_history_bytes=report["summary"]["history_bytes"]))
        self.assertFalse(capacity.resources(report, spec)["pilot_fit"])
        spec["limits_bytes"]["device/g"] = 100
        self.assertTrue(capacity.resources(report, spec)["pilot_fit"])
        report["summary"]["seed_checkpoint_bytes"] = 180
        self.assertFalse(capacity.resources(report, spec)["pilot_fit"])
        report["summary"]["seed_checkpoint_bytes"] = 4
        report["summary"]["regrids"] = 0
        self.assertIsNone(capacity.resources(report, spec)["pilot_fit"])

    def test_holdout(self):
        first = self.case()
        second = copy.deepcopy(first)
        second["log_sha256"] = "c"*64
        holdout = copy.deepcopy(first["manifest"])
        holdout["input_sha256"]["restart.h5"] = "e"*64
        target = dict(peak_cells=16, updates_per_physical_s=[16, 20], imbalance_factor=1.2,
                      holdout=holdout)
        pred = capacity.forecast([first, second], target)
        self.assertEqual(pred["predicted_wall_per_physical"], [18, 27])
        with self.assertRaises(ValueError):
            capacity.verify(pred, second)
        larger = copy.deepcopy(first)
        larger["log_sha256"] = "d"*64
        larger["summary"].update(peak_cells=16, wall_per_physical=22, peak_poisson_width=4)
        with self.assertRaisesRegex(ValueError, "Unexpected holdout"):
            capacity.verify(pred, larger)
        larger["manifest"] = copy.deepcopy(holdout)
        check = capacity.verify(pred, larger)
        self.assertTrue(check["in_range"] and check["new_poisson_width"])
        self.assertFalse(check["workload_in_range"])
        larger["summary"]["updates_per_physical_s"] = 18
        self.assertTrue(capacity.verify(pred, larger)["workload_in_range"])
        larger["manifest"]["controls"]["threads_per_site"] = 2
        with self.assertRaises(ValueError):
            capacity.verify(pred, larger)
        larger["manifest"]["controls"]["threads_per_site"] = 1
        larger["summary"]["wall_per_physical"] = 30
        self.assertFalse(capacity.verify(pred, larger)["in_range"])
        larger["manifest"]["machine"] = "other"
        with self.assertRaises(ValueError):
            capacity.verify(pred, larger)

    def test_mesh(self):
        self.assertEqual(base_width([416, 768]), 8)
        self.assertEqual(subcycle_work([416, 768]), (1952, 2))
        self.assertEqual(subcycle_work([0, 64, 0]), (64, 1))
        with self.assertRaisesRegex(ValueError, "Subcycle work"):
            self.case(change=("updates=8 fine_steps=1 advance_s=5", "updates=16 fine_steps=1 advance_s=5"))
        self.spec["origin"] = "unseeded"
        with self.assertRaisesRegex(ValueError, "synthetic"):
            self.case()
        self.spec["origin"] = "synthetic"
        for bad in ([416, 767], [417, 768], [0, 0], [8, 0, 1]):
            with self.assertRaises(ValueError):
                base_width(bad)
        path = self.run/"binary.csv"
        path.write_text(path.read_text().replace("4,4,0,8,2,", "4,4,0,8,4,"))
        with self.assertRaisesRegex(ValueError, "James grid"):
            self.case()

    def test_layout(self):
        for tag, depth in (("mehta_like", 5), ("octoII", 6)):
            layout = [128**3-1]+[7]*(depth-1)+[8]
            row = capacity.hierarchy(tag, layout)
            self.assertEqual(row["leaves"], 128**3+7*depth)
            self.assertEqual(row["state_with_margin_bytes"], 1800*sum(layout))
            self.assertEqual(row["poisson_width"], 256)
            self.assertEqual(row["distributed_console_floor_with_margin_bytes"],
                             3600*sum(layout)+20*256**3)
            base = capacity.hierarchy(tag, [128**3]+[0]*depth)
            self.assertEqual(base["poisson_width"], 128)
            self.assertEqual(base["single_console_floor_with_margin_bytes"], 1820*128**3)
            with self.assertRaises(ValueError):
                capacity.hierarchy(tag, [0]+layout[1:])


if __name__ == "__main__":
    unittest.main(verbosity=2)
