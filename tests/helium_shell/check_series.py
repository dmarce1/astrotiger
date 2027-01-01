"""Offline, in-memory controls for the standalone shell study."""

import io
import unittest
from unittest.mock import Mock

from series import MODES, compare, history, matched, pair, transit


def example():
    """Three compressions through gas moving inward at one unit of speed."""
    runs = {}
    for mode, step in zip(MODES, (1, 2, 4)):
        probes = []
        for i in range(4):
            burned = 0 if mode == "inert" else 1 + (i if mode == "live" else 0)
            probes.append(dict(x=4 + 2 * i, t=1 + step * i, M=20 + 2 * i, upstream=-1, frame=1,
                               heat=burned * 2.e17, consumed=burned, q=burned * 2.e17,
                               new_loss=int(mode == "live" and i > 0),
                               new_heat=2.e17 if mode == "live" and i else 0., gaps=0))
        speed = 1 + 2 / step
        result = dict(D=speed, Dmin=speed, Dmax=speed, frame=1, candidate=int(mode == "live"),
                      probes=4, heat=probes[-1]["heat"], consumed=probes[-1]["consumed"])
        runs[mode] = result, probes
    return runs


def incomplete(run, n):
    result, probes = run
    del probes[n:]
    result.update(D=0, Dmin=0, Dmax=0, candidate=0, probes=n)


class MatchTests(unittest.TestCase):
    def test_one_factor(self):
        for fuel in ("he", "co"):
            ref = matched(fuel, 4, "reference")["live"]
            for name, index in (("cap", 7), ("unmasked", 10), ("weak", 5), ("half_dt", 6)):
                runs = matched(fuel, 4, name)
                self.assertEqual([i for i, (a, b) in enumerate(zip(ref, runs["live"])) if a != b], [index])
                for mode, args in runs.items():
                    self.assertEqual(args, runs["live"][:9] + [mode] + runs["live"][10:])
        self.assertEqual(matched("co", 8, "reference", pulse=1.5)["live"][5], "1.5")
        self.assertEqual(matched("he", 8, "thin")["live"][12], "20000000.0")
        self.assertEqual(matched("he", 8, "half_g")["live"][13], "250000000.0")
        with self.assertRaises(ValueError):
            matched("co", 4, "half_g")

    def test_independent_grids_and_time(self):
        for n in (2, 4, 8):
            args = matched("he", n, "half_dt", radial=8, dt=0.002)["live"]
            self.assertEqual((args[1], args[6], args[-2], args[-1]), (str(n), "0.6", "8", "0.001"))
        self.assertEqual(matched("he", 4, "reference", dt=0.005)["live"][-2:], ["0", "0.005"])
        self.assertEqual(len(matched("co", 4, "reference", dt=1.e-8)["live"]), 12)

    def test_relative_speed_and_local_source(self):
        runs = example()
        row = compare("pulse", runs)
        self.assertEqual((row["D"], row["coast"], row["inert"], row["excess"]), (3, 2, 1.5, 1))
        self.assertEqual((row["decision"], row["local_source"]), ("separated_candidate", 1))
        # Transported heat can satisfy the old band gates with no local fuel loss.
        runs["live"][1][2]["new_loss"] = 0
        self.assertEqual(compare("ash", runs)["local_source"], 0)
        runs["live"][1][2]["gaps"] = 1
        self.assertIsNone(compare("gap", runs)["local_source"])

    def test_incomplete_coast_and_missed_shutoff(self):
        runs = example()
        incomplete(runs["coast"], 2)
        row = compare("partial", runs)
        self.assertEqual(row["decision"], "candidate_coast_incomplete")
        self.assertIsNone(row["excess"])
        for mode in ("live", "coast"):
            incomplete(runs[mode], 0)
        runs["coast"][0].update(runs["live"][0])
        row = compare("miss", runs)
        self.assertEqual(row["switched"], 0)
        self.assertIsNone(row["D"])
        self.assertIsNone(row["local_source"])

    def test_mismatched_shutoff(self):
        for index, field in ((0, "x"), (2, "heat"), (3, "consumed")):
            runs = example()
            runs["coast"][1][index][field] *= 2
            with self.assertRaises(RuntimeError):
                pair(runs)

    def test_wrong_speed_and_invalid_frame(self):
        result, probes = example()["live"]
        result["D"] = 2  # laboratory speed ignores inflow
        with self.assertRaises(ValueError):
            transit(result, probes)
        for change in ({"M": 20}, {"upstream": 5}):
            result, probes = example()["coast"]
            probes[1].update(frame=0, **change)
            if "upstream" in change:
                probes[2]["upstream"] = -5
            result["frame"] = 0
            with self.assertRaises(ValueError):
                transit(result, probes)
            result.update(D=0, Dmin=0, Dmax=0)
            self.assertIsNone(transit(result, probes)[0])

    def test_history_validation(self):
        raw = ("case network=aprox13 dx=2\nradial t=1\n"
               "result candidate=0 probes=0 balance=0 heat=0 consumed=0\n")
        path = Mock()
        path.open.return_value = io.StringIO(raw)
        self.assertEqual(history(path, "inert")[0]["dx"], "2")
        for broken in ("candidate=1", "balance=nan", "balance=1e-9", "heat=1", "consumed=1", "probes=1"):
            path.open.return_value = io.StringIO(raw.replace(broken.split("=")[0] + "=0", broken))
            with self.assertRaises(RuntimeError):
                history(path, "inert")


if __name__ == "__main__":
    unittest.main()
