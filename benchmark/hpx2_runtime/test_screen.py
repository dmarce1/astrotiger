"""Offline checks, no HPX launches or installed solver needed."""

import unittest
from types import SimpleNamespace
from unittest.mock import patch

from screen import paired_run, parse, ratio
from settings import PORT, QUEUE, THRESHOLD, TRIALS, check_config, comparison, placement


class ScreenTest(unittest.TestCase):
    def test_dump(self):
        output = """Configuration after runtime start:
parcel port: mpi, enabled, bootstrap, priority 100
  [environment]
    'secret' : 'ignored'
  [hpx]
    'os_threads' : '4'
    [parcel]
      [mpi]
        'enable' : '1'
        'zero_copy_serialization_threshold' : '$[hpx.parcel.zero_copy_serialization_threshold]' -> '8192'
    [thread_queue]
      'init_threads_count' : '0'
"""
        expected = {"hpx.os_threads": "4", PORT + "enable": "1", THRESHOLD: "8192",
                    QUEUE + "init_threads_count": "0"}
        self.assertEqual(expected, check_config(output, expected))
        with self.assertRaises(ValueError):
            check_config(output, {THRESHOLD: "512"})
        with self.assertRaises(ValueError):
            check_config(output, {"hpx.scheduler": "static-priority"})
        with self.assertRaises(ValueError):
            check_config(output.replace("mpi, enabled", "mpi, not enabled"), expected)

    def test_placement(self):
        rank = {"mask": [3, 7], "bindings": ["locality: 0", "0: PU L#0(P#7)", "1: PU L#1(P#3)"]}
        self.assertEqual(placement([rank], 2, False), {(3, 7): (0, (7, 3))})
        with self.assertRaises(ValueError):
            placement([rank, rank], 2, False)
        with self.assertRaises(ValueError):
            placement([rank], 4, True)
        with self.assertRaises(ValueError):
            placement([rank | {"mask": [3, 5]}], 2, False)

    def test_inherited_masks(self):
        ranks = [{"mask": [3], "bindings": ["locality: 1"]},
                 {"mask": [1], "bindings": ["locality: 0"]}]
        self.assertEqual(placement(ranks, 1, True), {(1,): (0, ()), (3,): (1, ())})
        ranks[0]["bindings"] = ["locality: 0"]
        with self.assertRaises(ValueError):
            placement(ranks, 1, True)

    def test_fft(self):
        output = ("problem=gravity mode=periodic width=16 order=4 localities=2 "
                  "solver=fft dimensions=3 phi_relative_l2=1e-6 g_relative_l2=1e-4\n"
                  "problem_seconds=0.22\n")
        self.assertEqual(parse(output, 2, True)[1], 0.22)
        with self.assertRaises(ValueError):
            parse(output.replace("1e-6", "nan"), 2, True)

    def test_comparisons(self):
        for name, changes in TRIALS.items():
            with self.subTest(name=name):
                pair = comparison(name, 4, 2, False)
                flags, control = pair["control"]
                candidate, actual = pair[name]
                self.assertEqual({k: v for k, v in actual.items() if control[k] != v}, changes)
                self.assertEqual(actual["hpx.stacks.small_size"], "1048576")
                self.assertEqual(len(set(candidate) - set(flags)), len(changes))
        self.assertIn("--hpx:bind=none", comparison("cache1", 1, 1, True)["control"][0])
        self.assertIn("--hpx:queuing=static-priority", comparison("static", 4, 1, False)["static"][0])
        self.assertIn("--hpx:ini=hpx.parcel.mpi.zero_copy_serialization_threshold=512",
                      comparison("copy512", 1, 4, False)["copy512"][0])

    def test_inapplicable(self):
        for parameters in [("copy1024", 4, 1, False), ("static", 1, 1, False),
                           ("background", 4, 1, False), ("background", 2, 2, False),
                           ("placement", 4, 1, True), ("pending", 1, 4, False)]:
            with self.assertRaises(ValueError):
                comparison(*parameters)

    def test_pairing(self):
        stats = ratio([(100., 80.), (1., 0.8)] * 5)
        self.assertAlmostEqual(stats["ratio"], 0.8)
        for endpoint in stats["ci95"]:
            self.assertAlmostEqual(endpoint, 0.8)
        self.assertNotIn("ci95", ratio([(1., 2.)]))

    def test_alternating_runs(self):
        args = SimpleNamespace(mode="time", trial="init0")
        cases = comparison(args.trial, 1, 1, True)
        work = {"mass": "1", "cell_updates": "2688"}
        with patch("screen.sample") as sample:
            sample.side_effect = lambda *_: {"work": work, "problem_seconds": 0.01}
            for i, order in enumerate([["control", "init0"], ["init0", "control"]]):
                pair = paired_run(args, cases, work, {}, None, i)
                self.assertEqual(list(pair), order)
            self.assertEqual(sample.call_count, 4)
            with self.assertRaisesRegex(ValueError, "work or numerical mismatch"):
                paired_run(args, cases, work | {"mass": "0.9"}, {}, None, 2)

    def test_check_output_traffic(self):
        args = SimpleNamespace(mode="check", trial="copy512", fft=False)
        cases = comparison(args.trial, 1, 2, True)
        work = {"halo_bytes": "512", "transfer_bytes": "32"}
        saved = work | {"transfer_bytes": "512"}
        with patch("screen.sample") as sample, patch("screen.checkpoints") as check:
            sample.side_effect = [{"work": saved}, {"work": saved}]
            paired_run(args, cases, work, {}, None, 0)
            check.assert_called_once()
            sample.side_effect = [{"work": saved}, {"work": saved | {"transfer_bytes": "513"}}]
            with self.assertRaisesRegex(ValueError, "output mismatch"):
                paired_run(args, cases, work, {}, None, 1)
            sample.side_effect = [{"work": saved | {"halo_bytes": "0"}}]
            with self.assertRaisesRegex(ValueError, "work or numerical mismatch"):
                paired_run(args, cases, work, {}, None, 2)

    def test_output(self):
        output = """problem=sedov_3d final_time=1e-05 width=24 order=3 integrator=rk
localities=2 halo_bytes=100 halo_buffers=4 transfer_bytes=128 transfer_buffers=2
amr dimensions=3 layout=octree patches=8 cells=512 fine_steps=2 cell_updates=1024
steps=1 mass=1 energy=0.25
problem_seconds=0.012345678
"""
        work, seconds = parse(output, 2)
        self.assertEqual(work["cell_updates"], "1024")
        self.assertEqual(work["halo_bytes"], "100")
        self.assertEqual(seconds, 0.012345678)
        for good, bad in [("mass=1", "mass=nan"), ("halo_bytes=100", "halo_bytes=0"),
                          ("problem_seconds=0.012345678", "problem_seconds=0"),
                          ("localities=2", "localities=3")]:
            with self.assertRaises(ValueError):
                parse(output.replace(good, bad), 2)


if __name__ == "__main__":
    unittest.main()
