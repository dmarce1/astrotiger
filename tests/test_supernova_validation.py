"""Offline Double_Det validation checks. Never starts the solver."""

from contextlib import redirect_stdout
import io
import json
from math import isclose
import os
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tools.supernova.merger_stability_profiles import SUN
from tools.supernova.validation import diagnostics, digest, pilot
from tools.supernova.validation.__main__ import main
from tools.supernova.validation.controls import runs
from tools.supernova.validation.events import change, sequence, study
from tools.supernova.validation.late import comparison, controlled_ejecta, controlled_history, coverage


class Validation(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        output = io.StringIO()
        with redirect_stdout(output):
            main(["replay"])
        cls.replay = json.loads(output.getvalue())

    def test_historical_controls(self):
        """Optional closed 338f224c plus 41-file joint snapshot. No simulation."""
        if not os.environ.get("OCTOII_VALIDATION_ARCHIVE"):
            self.skipTest("Set OCTOII_VALIDATION_ARCHIVE for matched 338f224c controls")
        from tools.supernova.merger_stability_history import compare

        archive = Path(os.environ["OCTOII_VALIDATION_ARCHIVE"])
        config = Path(__file__).resolve().parents[1] / "benchmark/dwd_merger/smoke.ini"
        self.assertEqual(digest(config), "1adf189a1845b9489448401fcd21f62678546ce4252e7e8d9e0eb3fde51c100e")
        labels = ("passive", "active")
        saved = {
            "Release": "4800bd03c0a4080a92412b72173c285ecbfb97089acd168102ad777c722c1291",
            "Debug": "7e8c870b182515680bea4e767aad3d32418396093acde17cd54328de7ea98ef0",
        }
        count = 0
        for mode, expected in saved.items():
            root = archive / mode
            manifest = root / (mode + ".saved.sha")
            self.assertEqual(digest(manifest), expected)
            hashes = {name: sha for sha, name in map(str.split, manifest.read_text().splitlines())}
            for label in labels:
                names = ("debug_" + label,) if mode == "Debug" else (label, label+"_one", label+"_split")
                for case in names:
                    case_dir = Path("cases") / case
                    for path in (case_dir.with_suffix(".json"), *(case_dir / k for k in
                                 ("binary.csv", "tracers.bin", "restart.h5", "primary.data", "secondary.data"))):
                        self.assertEqual(digest(root / path), hashes[str(path)])
                        count += 1
        self.assertEqual(count, 48)
        print("Historical manifest inputs verified", count)
        for label in labels:
            root = archive / "Release/cases" / label
            data = pilot(root, config, "338f224c89ff66b903c7e8c52a1eb359ab11b82e", origin="synthetic",
                         drive_km_s=0., passive=label == "passive", peer=root.with_name(label+"_split"),
                         scan=True)
            compare(root, archive / "Debug/cases" / ("debug_" + label))
            self.assertEqual(data["fuel_candidates"], {})
            b = data["binary"]
            self.assertTrue(b["restart_equal"])
            self.assertEqual(b, dict(json.loads(root.with_suffix(".json").read_text()), restart_equal=True))
            self.assertIsNone(b["switch_cycle"])
            self.assertIsNone(data["diagnostics"]["first_entry_candidate"])
            self.assertLess(data["diagnostics"]["primary_shell_cells_upper_bound"], 1.)
            print(label, "restart and Debug continuation matched", b["max_relative_errors"],
                  "Jz", b["max_absolute_errors"]["Jz"], "peak rise K", b["stream"]["max_tracer_rise_K"],
                  "L1 peak", b["max_L1_rho"], "shell depth/dx",
                  data["diagnostics"]["primary_shell_cells_upper_bound"])

    def test_control_boundaries(self):
        data = self.replay
        self.assertEqual(data["origin"], "synthetic")
        for key in ("positive", "reversal", "no_onset", "transport"):
            self.assertEqual(data[key]["scientific_status"], "unresolved")
            self.assertEqual(set(data[key]["gaps"]), set("ABCDEF"))
        self.assertTrue(data["positive"]["front_targets_met"])
        self.assertEqual(data["reversal"]["assessment"], "resolution dependent")
        self.assertFalse(data["reversal"]["front_targets_met"])
        self.assertFalse(data["no_onset"]["front_targets_met"])
        self.assertEqual(data["no_onset"]["events"]["fine"]["last_stage"], "impact")
        self.assertEqual(data["no_onset"]["events"]["fine"]["until_s"], 22.)

    def test_sequence(self):
        event = self.replay["positive"]["events"]["fine"]
        self.assertEqual(event["last_stage"], "post_compression_co_travel")
        self.assertAlmostEqual(event["metrics"]["delay_s"], 5.5)
        self.assertAlmostEqual(event["metrics"]["co_speed_cm_s"], 1.e8)
        self.assertEqual(event["companion"]["survival"], "unresolved")
        self.assertAlmostEqual(event["diagnostics"]["primary_shell_cells_upper_bound"], 60.)
        self.assertAlmostEqual(event["diagnostics"]["Jz_residual_over_drive"], 1.e-4)
        self.assertEqual(change(.002, 0.), dict(delta=-.002, relative=None))

    def test_release_and_entry(self):
        for key, value in (("fallback_samples", 1), ("switch_cycle", None), ("cutoff", .002),
                           ("missing_L1_samples", 1), ("driving", True), ("time_s", 2.)):
            run = runs()["fine"]
            b = run["pilot"]["binary"]
            b[key] = value
            d = diagnostics(b, run["pilot"]["profiles"]["primary"])
            self.assertFalse(d["threshold_release_followed"])
        for key, value in (("id", 8), ("surface_shock", False), ("crossing_s", 2.),
                           ("continuous_stream", False)):
            run = runs()["fine"]
            run["impact"][key] = value
            self.assertEqual(sequence(run)["last_stage"], "entry_candidate")

    def test_front_veto(self):
        for field, value in (("fresh", False), ("pressure_ratio", 1.), ("heat_erg_g", 0.),
                             ("fuel_after", .49), ("burn_lag_cm", 0.), ("time_s", 10.),
                             ("advected_cm", 1.e10)):
            run = runs()["fine"]
            run["outgoing_co"][1][field] = value
            self.assertEqual(sequence(run)["last_stage"], "co_candidate")
        run = runs()["fine"]
        run["shell_radius_cm"] *= 2
        self.assertEqual(sequence(run)["last_stage"], "he_candidate")
        run = runs()["fine"]
        run["inward_shock"]["compression_end_s"] = 11.
        self.assertEqual(sequence(run)["last_stage"], "co_candidate")
        run["inward_shock"]["focus_radius_cm"] = 5.e8
        self.assertEqual(sequence(run)["last_stage"], "he_travel")

    def test_independence(self):
        for field, value in (("start", "prolonged"), ("initial_mesh_sha256", "0"*64),
                             ("dt_s", .01), ("end_s", 23.)):
            matrix = runs()
            matrix["half_dt"][field] = value
            with self.assertRaises(ValueError):
                study(matrix)
        for key in ("origin", "tracer_prefix_sha256", "source_revision", "primary_sha256"):
            matrix = runs()
            meta = matrix["fine"]["pilot"]["provenance"]
            meta[key] = {"origin": "seeded", "tracer_prefix_sha256":
                         matrix["coarse"]["pilot"]["provenance"][key]}.get(key, "0"*len(meta[key]))
            with self.assertRaises(ValueError):
                study(matrix)
        matrix = runs()
        for run in matrix.values():
            run["pilot"]["provenance"]["origin"] = "seeded"
        with self.assertRaises(ValueError):
            study(matrix)
        matrix = runs()
        matrix["middle"]["controls"]["network"] = "other"
        with self.assertRaises(ValueError):
            study(matrix)

    def test_same_class_different_speeds(self):
        matrix = runs()
        for point in matrix["half_dt"]["outgoing_co"]:
            point["path_cm"] *= .75
        result = study(matrix)
        self.assertTrue(result["finest_stages_match"])
        self.assertFalse(result["front_targets_met"])

    def test_aperture(self):
        item = self.replay["aperture"]
        self.assertFalse(item["final_yield"])
        diff = item["simulation_minus_reference_msun"]
        self.assertAlmostEqual(diff["FLASH_approx13"]["ni56"], -.1305)
        self.assertAlmostEqual(diff["AREPO_alpha13"]["ni56"], .0496)
        for field, value in (("side_km", 80000), ("flash_zero_s", 1.), ("phase", "final"),
                             ("outside_msun", 0.), ("frame", "remnant")):
            with self.assertRaises(ValueError):
                comparison(dict(item["intermediate"], **{field: value}))

    def test_coverage(self):
        history, _, _ = controlled_history()
        history.rows[0, 0, 6] = 1.1e8
        result = coverage(history)
        self.assertTrue(result["exceeds_fixed_ceiling"])
        self.assertFalse(result["exceeds_dense_ceiling"])
        self.assertFalse(result["validated"])
        history.rows[0, 0, 7] = 6.1e9
        self.assertTrue(coverage(history)["exceeds_dense_ceiling"])

    def test_histories(self):
        for problem in ("missing", "duplicate", "isotopes", "clock", "early_nan", "velocity", "dilution"):
            history, products, edges = controlled_history()
            if problem == "missing":
                products.pop()
            elif problem == "duplicate":
                products[1] = products[0]
            elif problem == "isotopes":
                products[0][1]["ni56"] *= .7
            elif problem == "clock":
                history.times[1] = history.times[0]
            elif problem == "early_nan":
                history.rows[0, 0, 7] = float("nan")
            elif problem == "velocity":
                edges[-1] *= 1.1
            else:
                history.rows[-1, :2, 6] *= 1.03
            with self.subTest(case=problem), self.assertRaises(ValueError):
                controlled_ejecta(history, products, edges)

    def test_transport(self):
        data = self.replay["transport"]
        self.assertTrue(data["expansion"]["passed_tighter"])
        self.assertFalse(data["expansion"]["reaction_domain"]["validated"])
        self.assertTrue(isclose(sum(data["ejecta_g"].values()), SUN))
        self.assertTrue(isclose(data["bound_g"]["o16"], .6*SUN))
        self.assertGreater(data["grey"]["bolometric_dm15"], 0.)
        self.assertTrue(all(x > 0 for x in data["grey"]["peak_continuum_erg_s_A"]))
        self.assertLess(data["peak_step_change"]["relative"], .1)
        self.assertIsNone(data["artis"])
        self.assertIsNone(data["observations"])


if __name__ == "__main__":
    unittest.main()
