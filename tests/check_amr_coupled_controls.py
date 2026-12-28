#!/usr/bin/env python3
"""Failure controls for the radiation-hydro CLI comparison."""

from pathlib import Path
import tempfile
import unittest

import check_amr_coupled as pilot


BOTH = pilot.CASES["both"]
SUMMARY = (
    "problem=radiation_hydro_3d final_time=0.36 width=6 order=3 integrator=rk\n"
    "steps=4 radiation_cycles=11 time=0.36 hydro_cells=552 radiation_cells=216 "
    "hydro_patches=69 radiation_patches=27 hydro_regrids=1 radiation_regrids=1 "
    "mass_error=1e-15 momentum_error=0 energy_error=1e-17\n"
)
TRAFFIC = (
    "case=radiation_hydro_3d localities=2 gas_owners=2 light_owners=2 "
    "remote_gas_updates=42 remote_light_updates=24 remote_gas_finer=2 "
    "remote_light_finer=1 exchange_bytes=800 exchange_packets=4\n"
)


def endpoints():
    for step, (time, cycles) in enumerate(((.09, 3), (.18, 6), (.27, 9), (.36, 11)), 1):
        coarsened = step > 2
        yield (f"cycle={step} time={time} radiation_cycles={cycles} pending_regrid={int(step == 4)} "
               "max_level=1 radiation_max_level=1 ader=0 subcycle=1 amr_threshold=0.17 "
               "radiation_threshold=0.1 hydro_cells=552 hydro_regrids=1 "
               f"radiation_cells={216 if coarsened else 552} radiation_regrids={int(coarsened)} "
               f"gas_finer={384 if coarsened else 320} light_finer={0 if coarsened else 320}")


class CoupledControls(unittest.TestCase):
    def test_positive(self):
        pilot.summary(SUMMARY, BOTH)
        pilot.traffic(TRAFFIC, BOTH, 2)
        pilot.trajectory(BOTH, list(endpoints()))

    def test_matrix(self):
        self.assertEqual(set(pilot.CASES), {"gas", "light", "both"})
        for case in pilot.CASES.values():
            one = set(pilot.options(case, False))
            two = set(pilot.options(case, True))
            self.assertEqual(one ^ two, {"--amr.distributed=true", "--amr.distributed=false"})
            self.assertIn("--checkpoint.interval=1", two)

    def test_silent_fallback(self):
        with self.assertRaisesRegex(ValueError, "expected one case"):
            pilot.traffic(SUMMARY, BOTH, 2)
        for key in ("hydro_cells=216", "hydro_cells=1728", "hydro_regrids=0"):
            before = "hydro_regrids=1" if "regrids" in key else "hydro_cells=552"
            with self.subTest(key=key), self.assertRaisesRegex(ValueError, "trajectory"):
                pilot.summary(SUMMARY.replace(before, key), BOTH)

    def test_wrong_integrator(self):
        with self.assertRaisesRegex(ValueError, "method"):
            pilot.summary(SUMMARY.replace("integrator=rk", "integrator=ader"), BOTH)

    def test_dummy_peer(self):
        with self.assertRaisesRegex(ValueError, "locality"):
            pilot.traffic(TRAFFIC, BOTH, 3)
        for key in ("gas_owners=2", "light_owners=2", "remote_gas_updates=42",
                    "remote_light_updates=24", "exchange_bytes=800", "exchange_packets=4"):
            with self.subTest(key=key), self.assertRaises(ValueError):
                pilot.traffic(TRAFFIC.replace(key, key.split("=")[0] + "=0"), BOTH, 2)

    def test_same_level_traffic(self):
        for key in ("remote_gas_finer=2", "remote_light_finer=1"):
            with self.subTest(key=key), self.assertRaisesRegex(ValueError, "coarse/fine"):
                pilot.traffic(TRAFFIC.replace(key, key[:-1] + "0"), BOTH, 2)

    def test_missing_interface_despite_report(self):
        lines = list(endpoints())
        lines[0] = lines[0].replace("gas_finer=320", "gas_finer=0")
        with self.assertRaisesRegex(ValueError, "coarse/fine"):
            pilot.trajectory(BOTH, lines)

    def test_repeated_clock(self):
        for key, replacement in (("time=0.18", "time=0.09"), ("radiation_cycles=6", "radiation_cycles=3"),
                                 ("cycle=2 ", "cycle=1 "), ("subcycle=1", "subcycle=0")):
            lines = list(endpoints())
            lines[1] = lines[1].replace(key, replacement)
            with self.subTest(key=key), self.assertRaises(ValueError):
                pilot.trajectory(BOTH, lines)

    def test_pending_only_at_final_time(self):
        for step in (0, -1):
            lines = list(endpoints())
            lines[step] = lines[step].replace(f"pending_regrid={int(step == -1)}",
                                              f"pending_regrid={int(step != -1)}")
            with self.assertRaisesRegex(ValueError, "pending"):
                pilot.trajectory(BOTH, lines)

    def test_veto_before_publication(self):
        error = "Incompatible clight_rsla in pilot.chk.h5"
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            pilot.reject_restart(root, 1, error)
            for code, log in ((0, error), (1, "unknown argument"), (1, error + "\n" + SUMMARY)):
                with self.assertRaises(ValueError):
                    pilot.reject_restart(root, code, log)
            (root / "radiation_hydro_3d.2.chk.h5.tmp").touch()
            with self.assertRaisesRegex(ValueError, "partial publication"):
                pilot.reject_restart(root, 1, error)

    def test_missing_checkpoint(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for i in (2, 4):
                (root / f"{pilot.PROBLEM}.{i}.chk.h5").touch()
            with self.assertRaisesRegex(ValueError, "checkpoint"):
                pilot.checkpoints(root, BOTH, 2)

    def test_finite_diagnostics(self):
        for bad in ("nan", "inf", "-1", "0.1"):
            with self.subTest(bad=bad), self.assertRaisesRegex(ValueError, "conservation"):
                pilot.summary(SUMMARY.replace("1e-17", bad), BOTH)

    def test_csv_last_bit(self):
        with tempfile.TemporaryDirectory() as tmp:
            left, right = Path(tmp), Path(tmp) / "two"
            right.mkdir()
            pilot.csv_path(left, "gas").write_text("1.0000000000000002\n")
            pilot.csv_path(right, "gas").write_text("1.0000000000000004\n")
            with self.assertRaisesRegex(ValueError, "CSV"):
                pilot.compare_csv(left, right, "gas")

    def test_missing_rollback_owner(self):
        row = "owner=0 r=2 widths=8/8 levels=1 blocks=43 drift=1e-16 errors=0\n"
        pilot.source_result(row + row.replace("owner=0", "owner=1"))
        with self.assertRaisesRegex(ValueError, "rollback"):
            pilot.source_result(row)


if __name__ == "__main__":
    unittest.main()
