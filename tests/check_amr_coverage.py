#!/usr/bin/env python3
"""No-launch rejection tests for the two-owner AMR controls."""

import csv
import itertools
import json
import math
import re
from pathlib import Path
import sys
import tempfile
import unittest
from unittest import mock

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "benchmark"))
import check_amr_coverage as coverage
import check_hpx_patches as patches


class Coverage(unittest.TestCase):
    def setUp(self):
        self.cases, self.pilots = coverage.read_manifest()
        self.catalog = {"schema": 1, "build": {"nuclear_network": "aprox13", "features": [
            "OCTOII_DISTRIBUTED_2LPT", "OCTOII_DISTRIBUTED_GRAVITY", "OCTOII_BUILD_MMS"]},
                        "problems": [
            dict(name=name, available=True, distributed_amr=name in self.cases)
            for name in (*self.cases, *self.pilots) if name not in coverage.P1_FAMILIES.values()]}
        for pattern in coverage.P1_FAMILIES:
            self.catalog["problems"].append(dict(name=pattern, available=True, distributed_amr=True,
                                                 distributed_amr_degrees=[1], distributed_amr_backends=["cpu"]))

    def check(self):
        return coverage.check_catalog(self.catalog, self.cases, self.pilots)

    def test_p1_exchange(self):
        name = coverage.EXCHANGE_P1
        self.assertEqual(self.cases[name], ["rad", 48, .1])
        self.assertIn("--run.finalTime=.047", coverage.options(name, *self.cases[name]))
        entry = next(row for row in self.catalog["problems"] if row["name"] == "radiation_pN")
        for degrees in ([True], [2], [1, 2], []):
            entry["distributed_amr_degrees"] = degrees
            with self.assertRaisesRegex(ValueError, "only degree 1"):
                self.check()

    def test_p1_exchange_work(self):
        name = coverage.EXCHANGE_P1
        log = ("problem=radiation_p1 final_time=.047 width=48 order=1 integrator=rk\n"
               "angular_degree=1\n"
               "amr dimensions=1 layout=octree patches=18 cells=72 finest_level=1 "
               "layout_changes=0 stepping=synchronized fine_steps=8 cell_updates=576\n"
               "steps=8 radiation.clightRsla=1 initial_energy=.01015 energy=.01015 "
               "initial_momentum=.01 momentum=.01 energy_residual=0 momentum_residual=0\n")
        counts = dict(localities=2, halo_bytes=512, halo_buffers=16, transfer_bytes=1315,
                      transfer_buffers=2, remote_cells=36, mixed_faces=2, remote_mixed_faces=1,
                      remote_active_mixed_faces=1, validation_reductions=9)
        coverage.inspect(name, "rad", 48, log, counts)
        for key in ("remote_active_mixed_faces", "transfer_bytes", "halo_bytes", "validation_reductions"):
            with self.subTest(key=key), self.assertRaises(ValueError):
                coverage.inspect(name, "rad", 48, log, {**counts, key: counts[key] - 1})
        with self.assertRaisesRegex(ValueError, "momentum budget"):
            coverage.inspect(name, "rad", 48, log.replace("momentum_residual=0", "momentum_residual=1"), counts)

    def test_diffusion(self):
        name = "radiation_diffusion"
        flags = coverage.options(name, *self.cases[name])
        for flag in ("--grid.order=3", "--grid.cellsPerAxis=16", "--amr.layout=patch",
                     "--amr.partition=morton", "--run.finalTime=.003"):
            self.assertIn(flag, flags)
        self.assertFalse(any(flag.startswith("--amr.blockSize=") for flag in flags))

    def test_dust_shell(self):
        for name in coverage.DUST_SLAB:
            self.assertEqual(self.cases[name], ["rad", 24, .35])
            flags = coverage.options(name, *self.cases[name])
            for option in ("--grid.order=1", "--amr.blockSize=4", "--run.finalTime=3.4e-7", "--radiation.clightRsla=1"):
                self.assertIn(option, flags)
        with self.assertRaisesRegex(ValueError, "dusty shell fields"):
            coverage.check_dust_profile(csv.DictReader(["E,rho"]), "dusty_shell_m1", {})

    def test_cartesian_shell(self):
        for name in coverage.SHELL_VOLUME:
            self.assertEqual(self.cases[name], ["rad", 10, .5])
            flags = coverage.options(name, *self.cases[name])
            for option in ("--grid.order=1", "--amr.blockSize=2", "--output.interval=1", "--radiation.clightRsla=1"):
                self.assertIn(option, flags)
            stop = "4e-6" if name.startswith("dusty") else "100"
            self.assertIn("--run.finalTime=" + stop, flags)

    def test_benchmark_features(self):
        features = self.catalog["build"]["features"]
        features.remove("OCTOII_DISTRIBUTED_GRAVITY")
        with self.assertRaisesRegex(ValueError, "inconsistent distributed benchmark"):
            self.check()
        self.catalog["build"]["nuclear_network"] = "net90"
        disabled = {*coverage.STATIC_GRAVITY, "nuclear_burn"}
        for row in self.catalog["problems"]:
            if row["name"] in disabled:
                row["distributed_amr"] = False
        self.assertEqual(self.check(), disabled)
        for name in coverage.BENCHMARKS:
            flags = coverage.options(name, *self.cases[name])
            self.assertIn("--amr.partition=level", flags)
            self.assertIn("--amr.subcycle=false", flags)
            self.assertIn("--amr.regridInterval=0", flags)

    def test_remote_benchmark_work(self):
        gravity = dict(localities=2, remote_source=8, remote_field=8, remote_coarse=3,
                       transfer_bytes=320, transfer_packets=2, poisson_bytes=88, poisson_packets=4)
        self.assertEqual(coverage.gravity_traffic(gravity)["transfer_bytes"], 320)
        for key in gravity:
            with self.subTest(key=key), self.assertRaises(ValueError):
                coverage.gravity_traffic({**gravity, key: 0})

        parcels = dict(localities=2, network="aprox13", steps=1, cells=32, patches=8, fine_cells=16,
                       restricted_cells=24, remote_cells=16, remote_fine_cells=8, remote_restricted_cells=12,
                       halo_bytes=0, halo_buffers=0, transfer_buffers=2, transfer_bytes=2093, initial_mass=1e7,
                       mass=1e7, heat=3., remote_heat=1.)
        self.assertEqual(coverage.parcel_work(parcels, 24)["halo_bytes"], 0)
        for key in ("transfer_bytes", "remote_heat", "remote_fine_cells", "remote_restricted_cells"):
            with self.subTest(key=key), self.assertRaises(ValueError):
                coverage.parcel_work({**parcels, key: 0}, 24)

    def test_manufactured_traffic(self):
        state = dict(steps=2, retries=0, time=.04, relative_l2=.02, cells=960, finest_level=1,
                     fine_cells=512, cell_updates=1920, localities=2, resident_cells=960, remote_cells=480,
                     remote_updates=960, ghost_cells=10, remote_faces=12, remote_periodic=4, remote_mixed=5,
                     active_mixed=9, halo_bytes=640, halo_buffers=4, report_bytes=15540, report_buffers=1,
                     transfer_bytes=15554, transfer_buffers=2)
        self.assertEqual(coverage.mms_work("mms_radiation", state, 8)["active_mixed"], 9)
        for key in ("active_mixed", "halo_bytes", "remote_periodic", "remote_updates", "transfer_bytes"):
            with self.subTest(key=key), self.assertRaises(ValueError):
                coverage.mms_work("mms_radiation", {**state, key: 0}, 8)

    def test_assignment(self):
        self.assertEqual(self.check(), set())
        self.assertEqual(list(self.cases)[:4],
                         ["sod", "alfven_wave_3d", "streaming_front_m4", "sedov_3d"])
        for name in ("gaussian_pulse", "gaussian_pulse_m1"):
            self.assertEqual(self.cases[name], ["rad", 64])
        for name in ("gaussian_pulse_p0", "gaussian_pulse_m0", "radiation_p0", "radiation_m0"):
            self.assertEqual(self.cases[name][:2], ["rad", 64])
        for name in coverage.ADVECTED:
            self.assertEqual(self.cases[name][0], "euler")
            flags = coverage.options(name, *self.cases[name])
            self.assertIn("--grid.order=3", flags)
            self.assertIn("--hydro.gamma=1.4", flags)
        for name in coverage.CUBES:
            self.assertEqual(self.cases[name], ["rad", 12, .35 if name.startswith("gaussian_") else .46])
        for name in ("gresho_3d", "kelvin_helmholtz_3d"):
            self.assertEqual(self.cases[name][0], "euler")
        for name in ("acoustic_left", "acoustic_right", "acoustic_standing"):
            self.assertEqual(self.cases[name], ["acoustic"])
            self.assertEqual(self.cases[name + "_3d"][:2], ["euler", 12])
        for name in ("double_rarefaction", "interacting_blasts", "shu_osher"):
            self.assertEqual(self.cases[name], ["tube"])
        self.assertEqual(self.cases["mhd_rotor_3d"], ["mhd", 8])
        rotor = coverage.options("mhd_rotor_3d", "mhd", 8)
        for flag in ("--hydro.gamma=1.4", "--grid.order=3", "--hydro.mhdSolver=hll",
                     "--hydro.mhdCleaning=ct", "--amr.subcycle=false", "--amr.regridInterval=4"):
            self.assertIn(flag, rotor)
        self.assertEqual(self.cases["leblanc"], ["leblanc"])
        self.assertEqual(self.cases["noh_wall"], ["noh"])
        self.assertEqual(self.cases["noh_corner"], ["corner"])
        self.assertEqual(self.cases["radiation_hydro_3d"], ["coupled"])
        self.assertEqual(self.cases["fld_euler"], ["fld_euler"])
        self.assertFalse(self.pilots)
        for name, (family, *params) in self.cases.items():
            if family not in ("fld", "fld_euler", "mcfld", "noh", "corner", "leblanc", "tube", "acoustic", "coupled"):
                options = coverage.options(name, family, *params)
                self.assertIn("--run.problem=" + name, options)
                self.assertIn("--amr.levels=1", options)
                self.assertEqual(len(options), len({flag.split("=")[0] for flag in options}))

    def test_volume_tube_tags_and_work(self):
        for name, width, fine in (("double_rarefaction_3d", 12, {4, 5, 6, 7}),
                                  ("shu_osher_3d", 12, {0, 1}),
                                  ("interacting_blasts_3d", 14, {0, 1, 12, 13}),
                                  ("leblanc_3d", 12, {2, 3, 4, 5}),
                                  ("noh_wall_3d", 12, {0, 1})):
            self.assertEqual(self.cases[name], ["volume_tube", width])
            self.assertEqual(coverage.volume_columns(name, width), fine)
        state = dict.fromkeys(coverage.TUBE_TRAFFIC, "1")
        state.update(steps="2", localities="2", remote_updates="2")
        coverage.tube_work(state.copy(), 10, True)
        for key in coverage.TUBE_TRAFFIC:
            with self.subTest(key=key), self.assertRaises(ValueError):
                coverage.tube_work(dict(state, **{key: "0"}), 10, True)
        coverage.tube_work(dict(state, remote_cf="0"), 10, False)

    def test_periodic_budget(self):
        values = dict(seam_faces=144)
        for key in ("mx", "my", "mz", "mass", "energy", "Bx", "By", "Bz"):
            values[key] = values["initial_" + key] = 1.
            values["x0_" + key] = values["x1_" + key] = 0.
            if key.startswith("B"):
                values["cut_" + key] = 1.
                values["offset_" + key] = 0.
        values["offset_By"], values["By"] = .25, 1.25
        coverage.check_periodic_mhd(values)
        for key in ("offset_By", "cut_Bx", "x1_mx", "initial_energy", "mass", "seam_faces"):
            with self.subTest(key=key), self.assertRaises(ValueError):
                coverage.check_periodic_mhd({**values, key: int(not values[key])})

    def test_mhd_tube_controls(self):
        for name in coverage.MHD_TUBES:
            volume = name.endswith("_3d")
            self.assertEqual(self.cases[name], ["mhd_tube", 12 if volume else 64])
            flags = coverage.options(name, *self.cases[name])
            for flag in ("--grid.order=1", "--amr.subcycle=false", "--hydro.mhdSolver=hlld",
                         "--hydro.mhdCleaning=ct", "--amr.blockSize=2" if volume else "--amr.blockSize=4"):
                self.assertIn(flag, flags)
            self.assertFalse(any(flag.startswith("--checkpoint") for flag in flags))
            state = dict(localities=2, steps=2, cells=68, remote_cells=32, remote_updates=64,
                         remote_faces=1, remote_cf=1, halo_bytes=224, halo_buffers=4, setup_bytes=0,
                         setup_buffers=0, report_bytes=100, report_buffers=1)
            if volume:
                state.update(cells=5760, remote_cells=2880, remote_updates=5760, remote_faces=896,
                             remote_cf=64, remote_transverse=832, halo_bytes=288512,
                             setup_bytes=6904, setup_buffers=2)
            end = ".1" if name == "current_sheet_3d" else ".02"
            self.assertIn("--run.finalTime=" + end, flags)
            periodic = name in coverage.PERIODIC_MHD
            if periodic:
                state.update(seam_faces=144, remote_seam=16)
            coverage.mhd_tube_work(state.copy(), volume, periodic)
            for key in state.keys() - {"steps", "cells"}:
                with self.subTest(name=name, key=key), self.assertRaises(ValueError):
                    coverage.mhd_tube_work({**state, key: int(not state[key])}, volume, periodic)

    def test_physical_controls(self):
        for name in coverage.PHYSICAL:
            width = 12 if name in coverage.RT + coverage.DISK or name == "double_mach" else 10
            self.assertEqual(self.cases[name], ["physical", width])
            flags = coverage.options(name, *self.cases[name])
            self.assertIn("--grid.order=1", flags)
            self.assertEqual("--hydro.gamma=1.4" in flags, name.startswith("implosion") or name in coverage.MACH)
            if name in coverage.DISK:
                self.assertIn("--run.finalTime=.02", flags)
                self.assertIn("--amr.blockSize=2", flags)
            if name in coverage.MACH:
                self.assertIn("--run.finalTime=.02", flags)
                self.assertIn("--amr.blockSize=4" if width == 12 else "--amr.blockSize=2", flags)
        state = dict(case="implosion", order="1", t=".001", gamma="1.4", nx="10", ny="10",
                     cells="160", fine_cells="80", steps="1", updates="160", rho_min=".125", p_min=".14")
        for field in ("mass", "energy", "mx", "my"):
            state.update({field: "1", "boundary_" + field: "0", field + "_error": "0"})
        for side in ("x0", "x1", "y0", "y1"):
            state.update({side + "_" + field: "0" for field in ("mass", "energy", "normal")})
        coverage.check_physical_state(state, "implosion", 10)
        for bad in (dict(fine_cells="0"), dict(my_error="1"), dict(mass_error="nan"), dict(p_min="0")):
            with self.assertRaises(ValueError):
                coverage.check_physical_state(dict(state, **bad), "implosion", 10)
        rt = dict(state, case="rayleigh_taylor", t=".01", gamma=str(5 / 3), gravity_impulse="-.005",
                  work="0", max_abs_vy=".05", kinetic_y=".0004")
        coverage.check_physical_state(rt, "rayleigh_taylor", 10)
        for key in ("gravity_impulse", "max_abs_vy", "kinetic_y"):
            with self.subTest(key=key), self.assertRaises(ValueError):
                coverage.check_physical_state(dict(rt, **{key: "0"}), "rayleigh_taylor", 10)
        disk = dict(state, case="keplerian_disk", gamma=str(5 / 3), t=".02", work=".001",
                    gravity_impulse_x="0", gravity_impulse_y="0", angular_momentum="2",
                    angular_change="-.1", circular_speed_l1=".01", rho_l1=".01", velocity_l1=".01", pressure_linf=".01")
        coverage.check_physical_state(disk, "keplerian_disk", 10)
        for key in ("angular_change", "work", "circular_speed_l1", "angular_momentum"):
            with self.subTest(key=key), self.assertRaises(ValueError):
                coverage.check_physical_state({**disk, key: "0"}, "keplerian_disk", 10)
        mach = dict(state, case="double_mach", t=".02", nx="40", work="0", shock_top_x=".9749570435321427",
                    cells="640", fine_cells="320", updates="640")
        coverage.check_physical_state(mach, "double_mach", 10)
        for bad in (dict(nx="10"), dict(shock_top_x="0"), dict(work="1"), dict(cells="160")):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                coverage.check_physical_state(dict(mach, **bad), "double_mach", 10)
        del state["y1_normal"]
        with self.assertRaisesRegex(ValueError, "face"):
            coverage.check_physical_state(state, "implosion", 10)

    def test_vertical_energy(self):
        with tempfile.TemporaryDirectory() as root:
            path = Path(root) / "profile.csv"
            path.write_text("rho,vy,dx\n2,.5,.5\n")
            coverage.check_vertical_energy(path, 3, 8, .03125, .03125000000000001)
            with self.assertRaisesRegex(ValueError, "vertical energy"):
                coverage.check_vertical_energy(path, 3, 8, .03125, .0625)

    def test_su_olson_volume(self):
        cases, _ = coverage.read_manifest()
        for name in coverage.SOURCE_VOLUME:
            self.assertEqual(cases[name], ["rad", 12])
            self.assertIn("--run.finalTime=11.125", coverage.options(name, *cases[name]))
        heat = 2500 + 27000 * 2.e-10
        state = dict(boundary_left=0, boundary_right=0, source_integral=4500,
                     material_integral=heat, radiation_integral=2000)
        coverage.check_su_volume(state, 2000, heat)
        original = dict(state, energy_residual=1.e-16)
        rounded = dict(original, source_integral=4500 + math.ulp(4500.))
        coverage.check_source_diagnostics(original, rounded)
        for key, value in (("source_integral", 4500 - math.ulp(4500.)), ("boundary_right", 1.e-20),
                           ("energy_residual", .001)):
            with self.assertRaises(ValueError):
                coverage.check_source_diagnostics(rounded, {**original, key: value})
        for key in state:
            with self.subTest(key=key), self.assertRaises(ValueError):
                coverage.check_su_volume({**state, key: 1}, 2000, heat)
        with self.assertRaises(ValueError):
            coverage.check_su_volume(state, 2000 / 27000, heat / 27000)

    def test_marshak_volume_balance(self):
        state = dict(boundary_left=.3, boundary_right=-.01, material_integral=.19, radiation_integral=.1)
        coverage.check_marshak_volume(state, .1, .19)
        serial = dict(state, energy_residual=2.e-16)
        coverage.check_wall_residuals(serial, dict(serial, energy_residual=1.e-16))
        for bad in (dict(energy_residual=.01), dict(energy_residual=-1), dict(boundary_left=.31)):
            with self.assertRaises(ValueError):
                coverage.check_wall_residuals(serial, {**serial, **bad})
        for key in state:
            with self.subTest(key=key), self.assertRaises(ValueError):
                coverage.check_marshak_volume({**state, key: 0}, .1, .19)

    def test_cartesian_reservoirs(self):
        for name in coverage.BOUNDARY_VOLUME:
            tube = name.startswith("pressure_tube")
            self.assertEqual(self.cases[name], ["rad", 12, .98])
            flags = coverage.options(name, *self.cases[name])
            for flag in ("--radiation.clightRsla=1", "--amr.blockSize=2", "--grid.order=1",
                         "--run.finalTime=" + ("1.2e-10" if tube else ".06")):
                self.assertIn(flag, flags)
            state = dict(c_over_chat=2, initial_integral=8, initial_mass=5,
                         material_integral=7, radiation_integral=2, mass_integral=6,
                         gas_left=0, gas_right=2, radiation_left=0, radiation_right=1, mass_left=0, mass_right=1)
            if tube:
                state.update(radiation_left=2, radiation_right=-1)
            coverage.check_hydro_budget(state, 6, 7, 2, boundary=name)
            for key in ("gas_left", "gas_right", "radiation_left", "radiation_right", "mass_left", "mass_right"):
                with self.subTest(name=name, key=key), self.assertRaises(ValueError):
                    coverage.check_hydro_budget({**state, key: state[key] + 1}, 6, 7, 2, boundary=name)
            if not tube:
                with self.assertRaises(ValueError):
                    coverage.check_hydro_budget({**state, "gas_left": 1, "gas_right": 1}, 6, 7, 2, boundary=name)

    def test_volume_optics(self):
        self.assertEqual(len(coverage.VOLUME_OPTICS), 11)
        self.assertNotIn("single_shadow_3d_m4", self.cases)
        for name in coverage.VOLUME_OPTICS:
            self.assertEqual(self.cases[name], ["rad", 10, .5])
            flags = coverage.options(name, *self.cases[name])
            for option in ("grid.order=1", "amr.blockSize=2", "radiation.clightRsla=1", "output.interval=1"):
                self.assertIn("--" + option, flags)
        state = dict(initial_integral=0., radiation_integral=.5, c_over_chat=2, energy_residual=0,
                     boundary_xlo=1.5, boundary_xhi=-.1, boundary_ylo=0., boundary_yhi=0.,
                     absorbed_integral=.4, underflow_integral=0.)
        coverage.check_light_budget(state, .5, False)
        for field in state:
            with self.assertRaises(ValueError):
                coverage.check_light_budget({**state, field: math.nan}, .5, False)
        for change in (dict(c_over_chat=1), dict(initial_integral=1.), dict(boundary_xhi=.1),
                       dict(boundary_xlo=1., absorbed_integral=-.1)):
            with self.assertRaises(ValueError):
                coverage.check_light_budget({**state, **change}, .5, False)
        with self.assertRaises(ValueError):
            coverage.check_light_budget(state, .5, True)
        crossing = dict(state, boundary_xlo=0., boundary_xhi=0., boundary_ylo=1., absorbed_integral=0.)
        coverage.check_light_budget(crossing, .5, True)
        pair = dict(state, boundary_xlo=1., boundary_ylo=.25, boundary_yhi=.25)
        coverage.check_light_budget(pair, .5, False, pair=True)
        with self.assertRaises(ValueError):
            coverage.check_light_budget(pair, .5, False)
        for side in ("boundary_ylo", "boundary_yhi"):
            with self.assertRaises(ValueError):
                coverage.check_light_budget({**pair, side: 0., "boundary_xlo": 1.25}, .5, False, pair=True)

    def test_plane_optics(self):
        self.assertEqual(len(coverage.PLANE_OPTICS), 16)
        for name in coverage.PLANE_OPTICS:
            self.assertEqual(self.cases[name], ["rad", 20, .5])
            flags = coverage.options(name, *self.cases[name])
            self.assertIn("--grid.order=1", flags)
            self.assertIn("--amr.blockSize=4" if "_shadow_" in name else "--amr.blockSize=2", flags)
            self.assertIn("--amr.subcycle=false", flags)
            self.assertIn("--radiation.clightRsla=1", flags)
        self.assertEqual(coverage.plane_shape("crossing_beams_m2", 20), (80, 1, 4, "E_rays"))
        self.assertEqual(coverage.plane_shape("single_shadow_m3", 20), (12, 1, .6, "chi"))
        state = dict(initial_energy=0, incoming=.6, outgoing=.05, absorbed=.15,
                     energy=.4, underflow_energy=0, energy_residual=0, downstream_center_E=0)
        coverage.check_plane_budget(state, "single_shadow_m1", .4)
        for key in state:
            with self.assertRaises(ValueError):
                coverage.check_plane_budget({**state, key: math.nan}, "single_shadow_m1", .4)
        for key in ("incoming", "absorbed", "outgoing", "energy"):
            with self.assertRaises(ValueError):
                coverage.check_plane_budget({**state, key: 0}, "single_shadow_m1", .4)

    def test_plane_leaf_coverage(self):
        header = "x,y,E,Fx,Fy,Pxx,Pxy,Pyy,r,level,dx,dy"
        cells = [(x, y, 1) for x in (-1.5, -.5) for y in (-1.5, -.5)]
        cells += [(-1, 1, 2), (1, -1, 2), (1, 1, 2)]

        def check(data):
            lines = [f"{x},{y},1,0,0,.3,0,.3,1,{2 - h},{h},{h}" for x, y, h in data]
            return coverage.check_plane_profile(csv.DictReader([header, *lines]), "line_source_m1", 2, 7)

        self.assertEqual(check(cells), 16.)
        for bad in (cells[:-1], cells[:-1] + [cells[-2]], cells[:-1] + [(.5, 1, 2)]):
            with self.assertRaises(ValueError):
                check(bad)

    def test_radiating_blast(self):
        for name, degree in coverage.BLAST_SLAB.items():
            self.assertEqual(self.cases[name], ["rad", 24, .02])
            flags = coverage.options(name, *self.cases[name])
            for flag in ("--amr.blockSize=4", "--grid.order=1", "--run.finalTime=4", "--radiation.clightRsla=1"):
                self.assertIn(flag, flags)
            log = (f"problem={name} final_time=4 width=24 order=1 integrator=rk\n"
                   "amr dimensions=1 layout=octree patches=8 cells=32 finest_level=1 "
                   "layout_changes=0 stepping=synchronized fine_steps=3 cell_updates=96\n"
                   f"angular_degree={degree}\nsteps=3 energy_residual=1e-15 c_over_chat=1 "
                   "initial_mass=5 mass=4 boundary_mass=-1 initial_energy=1e47 energy=9e46 boundary_energy=-1e46 "
                   "max_Tgas=80 rho_left=1e-6\n")
            counts = dict(localities=2, halo_buffers=6, halo_bytes=48 * (degree + 5),
                          transfer_bytes=142 + 128 * (degree + 5), transfer_buffers=2, remote_cells=16,
                          mixed_faces=1, remote_mixed_faces=1, remote_active_mixed_faces=1, validation_reductions=4)
            coverage.inspect(name, "rad", 24, log, counts)
            for key in ("halo_bytes", "transfer_bytes", "remote_cells", "remote_active_mixed_faces"):
                with self.subTest(name=name, key=key), self.assertRaises(ValueError):
                    coverage.inspect(name, "rad", 24, log, {**counts, key: counts[key] - 1})
            for key in ("boundary_mass", "boundary_energy", "max_Tgas", "initial_energy", "energy_residual"):
                with self.subTest(name=name, key=key), self.assertRaises(ValueError):
                    coverage.inspect(name, "rad", 24, re.sub(rf"\b{key}=\S+", f"{key}=nan", log), counts)
            with self.assertRaises(ValueError):
                coverage.inspect(name, "rad", 24, log.replace("boundary_energy=-1e46", "boundary_energy=1e46"), counts)

    def test_boundary_slab(self):
        for name, degree in coverage.BOUNDARY_SLAB.items():
            tube = name.startswith("pressure_tube")
            self.assertEqual(self.cases[name], ["rad", 24, .75])
            flags = coverage.options(name, *self.cases[name])
            end = "1.1e-10" if tube else ".09"
            for flag in ("--radiation.clightRsla=1", "--amr.blockSize=4", "--grid.order=1", "--run.finalTime=" + end):
                self.assertIn(flag, flags)
            log = (f"problem={name} final_time={end} width=24 order=1 integrator=rk\n"
                   "amr dimensions=1 layout=octree patches=8 cells=32 finest_level=1 "
                   "layout_changes=0 stepping=synchronized fine_steps=3 cell_updates=96\n"
                   f"angular_degree={degree}\nsteps=3 energy_residual=1e-15 c_over_chat=1 "
                   "initial_mass=5 mass=6 boundary_mass=1 initial_energy=10 energy=12 boundary_energy=2 "
                   "initial_momentum=-4 momentum=-5 boundary_momentum=-1 max_Tgas=80 "
                   "rho_left=8e-10 max_pressure_drift=.0001 max_delta_v=3\n")
            counts = dict(localities=2, halo_buffers=6, halo_bytes=48 * (degree + 5) + (16 if tube else 0),
                          transfer_bytes=182 + 128 * (degree + 5), transfer_buffers=2, remote_cells=16,
                          mixed_faces=1, remote_mixed_faces=1, remote_active_mixed_faces=1, validation_reductions=4)
            coverage.inspect(name, "rad", 24, log, counts)
            for key in ("halo_bytes", "transfer_bytes", "remote_cells", "remote_active_mixed_faces", "validation_reductions"):
                with self.subTest(name=name, key=key), self.assertRaises(ValueError):
                    coverage.inspect(name, "rad", 24, log, {**counts, key: counts[key] - 1})
            for key in ("boundary_mass", "boundary_momentum", "boundary_energy", "energy_residual", "max_Tgas"):
                with self.subTest(name=name, key=key), self.assertRaises(ValueError):
                    coverage.inspect(name, "rad", 24, re.sub(rf"\b{key}=\S+", f"{key}=nan", log), counts)
            with self.assertRaises(ValueError):
                coverage.inspect(name, "rad", 24, log.replace("boundary_energy=2", "boundary_energy=-2"), counts)

    def test_thermal_volume(self):
        row = dict(x=-1.25e14, y=-1.25e14, z=-1.25e14, rho=3.e-21, vx=0, vy=0, vz=0,
                   E=1, Hx=.1, Hy=.2, Hz=.3, gas_energy=4)
        coverage.check_thermal_cell(row, 0, 2)
        for bad in (dict(vz=1), dict(x=0), dict(rho=3.e-11), dict(E=.01), dict(gas_energy=0)):
            with self.assertRaises(ValueError):
                coverage.check_thermal_cell({**row, **bad}, 0, 2)
        for name in coverage.THERMAL_VOLUME:
            source = 2.5e40 if "heating" in name else 0
            state = dict(initial_integral=1.e44, radiation_integral=1.e43, c_over_chat=2,
                         source_integral=source, escape_integral=1.e41)
            heat = 8.e43 + source - 1.e41
            coverage.check_thermal_budget(state, name, 1.e43, heat, 250)
            for key in ("source_integral", "initial_integral", "radiation_integral", "escape_integral", "c_over_chat"):
                with self.assertRaises(ValueError):
                    coverage.check_thermal_budget({**state, key: 1}, name, 1.e43, heat, 250)

    def test_shell_mask_traffic(self):
        oracle = mock.Mock()
        oracle.shock_traffic.return_value = (12, 2)
        name = "dusty_shell_3d_m1"
        state = dict(ghost_cells=7, fine_cells=64, resident_cells=1056, cells=1056, reductions=14,
                     active_mixed=6, remote_mixed=1, halo_packets=14, halo_bytes=8 * (4 + 6) * 6 * 7 + 12)
        with mock.patch.dict(sys.modules, check_amr_volume_shell=oracle):
            coverage.check_shell_traffic(name, 6, state)
            oracle.shock_traffic.assert_called_once_with(name, "octree", 2)
            for key, delta in (("halo_bytes", -12), ("halo_bytes", 4), ("halo_packets", -2), ("halo_packets", 1)):
                with self.subTest(key=key, delta=delta), self.assertRaises(ValueError):
                    coverage.check_shell_traffic(name, 6, {**state, key: state[key] + delta})

    def test_volume_moments(self):
        for name in coverage.VOLUME_MOMENTS:
            expected = ["rad", 24, .0515] if name in coverage.GRAY_VOLUME else ["rad", 24]
            if name in coverage.SHELL_VOLUME:
                expected = ["rad", 10, .5]
            if name in coverage.HYDRO_VOLUME:
                expected = ["rad", 12, .98]
                flags = coverage.options(name, *self.cases[name])
                if name in coverage.BOUNDARY_VOLUME:
                    stop = "1.2e-10" if name.startswith("pressure_tube") else ".06"
                else:
                    stop = "1e-9" if name.startswith("advected") else ".026"
                self.assertIn("--run.finalTime=" + stop, flags)
                self.assertIn("--output.interval=2", flags)
            if name in coverage.THERMAL_VOLUME:
                expected = ["rad", 12, .98]
                flags = coverage.options(name, *self.cases[name])
                self.assertIn("--run.finalTime=250", flags)
                self.assertIn("--radiation.clightRsla=1", flags)
                self.assertIn("--output.interval=2", flags)
            if name in coverage.OPTICAL_VOLUME:
                expected = ["rad", 12]
                flags = coverage.options(name, *self.cases[name])
                self.assertIn("--run.finalTime=.20", flags)
                self.assertIn("--output.interval=2", flags)
            if name in coverage.SPHERE_VOLUME + coverage.EQUILIBRIUM_VOLUME:
                expected = ["rad", 12]
                flags = coverage.options(name, *self.cases[name])
                stop = ".15" if name in coverage.SPHERE_VOLUME else ".06"
                self.assertIn("--run.finalTime=" + stop, flags)
                self.assertIn("--output.interval=2", flags)
            if name in coverage.WALL_VOLUME:
                expected = ["rad", 12]
                flags = coverage.options(name, *self.cases[name])
                stop = "11.125" if name in coverage.SOURCE_VOLUME else ".25"
                self.assertIn("--run.finalTime=" + stop, flags)
                self.assertIn("--output.interval=5", flags)
            self.assertEqual(self.cases[name], expected)
        row = dict(E=1, Hx=.5, Pxx=.4, Pyy=.3, Qxxx=.25, Qxyy=.125, Qxxy=0, Qxxz=0, Qxyz=0, Qyyy=0, Qyyz=0)
        coverage.check_axial_third(row)
        with self.assertRaisesRegex(ValueError, "unrealizable"):
            coverage.check_axial_third(dict(row, Qxxx=.5, Qxyy=0))
        with self.assertRaisesRegex(ValueError, "vacuum"):
            coverage.check_axial_third(dict(row, E=0))
        for key in ("Pyy", "Qxxx", "Qxyy", "Qxxy", "Qxxz", "Qxyz", "Qyyy", "Qyyz"):
            with self.subTest(key=key), self.assertRaises(ValueError):
                coverage.check_axial_third(dict(row, **{key: .01}))
        work = dict(backend="cpu", sites="2", cells="25920", fine_cells="13824",
                    remote_faces="25", remote_mixed="12", active_mixed="1", halo_bytes="50",
                    halo_packets="4", report_bytes="32", report_packets="2", steps="11")
        state = dict(nx="24", ny="24", nz="24", steps="11", energy_residual="1e-16",
                     radiation_integral=".1", max_abs_Hz="0", max_z_energy_jump="0")
        coverage.check_volume_moments(work, state, 24)
        tail = dict(state, max_abs_Hz="1e-20")
        coverage.check_volume_moments(work, tail, 24, line_peak=1e-20)
        with self.assertRaises(ValueError):
            coverage.check_volume_moments(work, tail, 24)
        with self.assertRaises(ValueError):
            coverage.check_volume_moments(work, dict(tail, max_z_energy_jump="1e-20"), 24, line_peak=1e-20)
        for key in ("active_mixed", "remote_mixed", "cells", "fine_cells", "halo_packets", "sites"):
            with self.subTest(key=key), self.assertRaises(ValueError):
                coverage.check_volume_moments(dict(work, **{key: "0"}), state, 24)
        for key in ("energy_residual", "radiation_integral"):
            with self.subTest(key=key), self.assertRaises(ValueError):
                coverage.check_volume_moments(work, dict(state, **{key: "nan"}), 24)

    def test_cartesian_hydro_budget(self):
        state = dict(c_over_chat=2, initial_mass=1, mass_integral=1, material_integral=3,
                     radiation_integral=4, initial_integral=11)
        coverage.check_hydro_budget(state, 1, 3, 4)
        for key in state:
            with self.subTest(key=key), self.assertRaises(ValueError):
                coverage.check_hydro_budget({**state, key: state[key] + 1}, 1, 3, 4)
        # A matching, positive uniform field still misses the physical signal.
        row = dict(rho=1, vx=0, vy=0, vz=0, gas_energy=3, E=4, Hx=0, Hy=0, Hz=0)
        rows = [dict(row, x=x, y=y, z=z) for z, y, x in itertools.product((.25, .75), repeat=3)]
        with self.assertRaisesRegex(ValueError, "density variation"):
            coverage.check_hydro_profile(rows, "radiative_acoustic_3d_m1", 2, state)
        for r in rows:
            r["rho"] = .5 if r["x"] == .25 else 1.5
        coverage.check_hydro_profile(rows, "radiative_acoustic_3d_m1", 2, state)
        rows[-1]["gas_energy"] += 1
        with self.assertRaisesRegex(ValueError, "transverse"):
            coverage.check_hydro_profile(rows, "radiative_acoustic_3d_m1", 2, state)

    def test_optical_pulse(self):
        state = dict(c_over_chat=2, initial_integral=2, source_integral=0, escape_integral=.25,
                     radiation_integral=.875, energy_residual=0)
        coverage.check_optical_budget(state, .875)
        for key in state:
            with self.subTest(key=key), self.assertRaises(ValueError):
                coverage.check_optical_budget({**state, key: -1}, .875)
        with self.assertRaises(ValueError):
            coverage.check_optical_budget(state, 1.)
        cell = dict(x=-1., y=1., z=-1., E=1., Hx=.6, Hy=.8, Hz=0.)
        coverage.check_optical_cell(cell, 2, 2, 1)
        for degree in (2, 3):
            coverage.check_optical_cell(dict(cell, Hz=-math.ulp(1.)), 2, 2, degree)
            with self.assertRaises(ValueError):
                coverage.check_optical_cell(dict(cell, Hz=2 * math.ulp(1.)), 2, 2, degree)
            with self.assertRaises(ValueError):
                coverage.check_optical_cell(dict(cell, Hx=0, Hy=0, E=0, Hz=math.ulp(0.)), 2, 2, degree)
        with self.assertRaises(ValueError):
            coverage.check_optical_cell(dict(cell, Hz=math.ulp(1.)), 2, 2, 1)
        for change in (dict(Hz=.1, Hx=0.), dict(x=1.), dict(Hx=.7)):
            with self.assertRaises(ValueError):
                coverage.check_optical_cell({**cell, **change}, 2, 2, 1)

    def test_cartesian_reference_requires_one_site(self):
        name = "gaussian_pulse_3d_m1"
        traffic = dict(remote_faces=4, remote_mixed=2, active_mixed=12, halo_bytes=704,
                       halo_packets=22, report_bytes=256, report_packets=2)
        peer = dict(sites=2, backend="cpu", **traffic)
        local = dict(sites=1, backend="cpu", **dict.fromkeys(traffic, 0))

        def compare(first):
            reports = iter((first, peer))

            def run(command, directory):
                report = next(reports)
                header = "x,y,z,E,Hx,Hy,Hz,rho,vx,vy,vz,gas_energy\n"
                rows = (f"{x},{y},{z},1,0,0,0,0,0,0,0,0\n"
                        for z, y, x in itertools.product((.25, .75), repeat=3))
                (directory / (name + ".csv")).write_text(header + "".join(rows))
                (directory / (name + ".11.slices.csv")).write_text("E\n1\n")
                return (f"problem={name} order=1 final_time=.06\n"
                        "nx=2 ny=2 nz=2 steps=11 energy_residual=0 radiation_integral=1 "
                        "max_abs_Hz=0 max_z_energy_jump=0\n"
                        "volume_m1 cells=15 fine_cells=8 corrected=0 steps=11 " +
                        " ".join(f"{k}={v}" for k, v in report.items()))

            with tempfile.TemporaryDirectory() as directory, mock.patch.object(
                    patches, "command", return_value=[]), mock.patch.object(patches, "run", run):
                coverage.compare_volume_moments(None, Path(directory), name, 2)

        compare(local)
        for bad in (peer, dict(local, sites=2), dict(local, backend="cuda"),
                    *(dict(local, **{k: 1}) for k in traffic)):
            with self.subTest(report=bad), self.assertRaisesRegex(ValueError, "serial"):
                compare(bad)

    def test_equilibrium_volume(self):
        state = dict(initial_integral=8, source_integral=.0006, escape_integral=-.0004,
                     radiation_integral=8.001, c_over_chat=1, energy_residual=1.e-15)
        coverage.check_equilibrium_volume(state, 8.001, .06)
        for key in state:
            with self.subTest(key=key), self.assertRaises(ValueError):
                coverage.check_equilibrium_volume({**state, key: 2}, 8.001, .06)
        row = dict(x=-.5, y=-.5, z=-.5, E=1, Hx=.1, Hy=.1, Hz=.1, rho=0,
                   vx=0, vy=0, vz=0, gas_energy=0)
        coverage.check_sphere_cell(row, 0, 2, equilibrium=True)
        for bad in (dict(x=-1), dict(rho=.1), dict(gas_energy=1), dict(Hz=1)):
            with self.subTest(row=bad), self.assertRaises(ValueError):
                coverage.check_sphere_cell({**row, **bad}, 0, 2, equilibrium=True)

    def test_emitting_volume(self):
        self.assertEqual(coverage.SPHERE_VOLUME, tuple(f"emitting_sphere_3d_m{i}" for i in range(1, 5)))
        state = dict(source_integral=.6, escape_integral=.1, radiation_integral=.25, c_over_chat=2)
        coverage.check_sphere_ledger(state, .25)
        for key in state:
            with self.assertRaises(ValueError):
                coverage.check_sphere_ledger({**state, key: 0}, .25)
        row = dict(x=-1, y=-1, z=-1, E=1, Hx=.4, Hy=.4, Hz=.4, rho=.75,
                   vx=0, vy=0, vz=0, gas_energy=0)
        coverage.check_sphere_cell(row, 0, 2)
        for bad in (dict(y=1), dict(rho=2), dict(gas_energy=1), dict(Hz=.9)):
            with self.assertRaises(ValueError):
                coverage.check_sphere_cell({**row, **bad}, 0, 2)

    def test_moving_volume(self):
        for degree in range(1, 4):
            name = f"radiation_3d_m{degree}"
            flags = coverage.options(name, *self.cases[name])
            for flag in ("--amr.threshold=0.0515", "--output.interval=5", "--amr.blockSize=2"):
                self.assertIn(flag, flags)
        row = dict(rho=1, vx=.01, vy=0, vz=0, gas_energy=.01005, E=.0001, Hx=0)
        self.assertEqual(coverage.check_moving_cell(row), .01)
        for bad in (dict(rho=2), dict(vy=.01), dict(vz=.01), dict(gas_energy=0), dict(Hx=.01)):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                coverage.check_moving_cell(dict(row, **bad))

    def test_pulse_degrees(self):
        self.assertEqual(self.cases["gaussian_pulse_p1"], ["rad", 64, .05])
        self.assertEqual(self.cases["gaussian_pulse_3d_p1"], ["rad", 12, .35])
        for family in self.catalog["problems"][-2:]:
            for degrees in ([], [True], [1.0], [1, 2], [2], [1, 1]):
                family["distributed_amr_degrees"] = degrees
                with self.subTest(degrees=degrees), self.assertRaisesRegex(ValueError, "degree"):
                    self.check()
            del family["distributed_amr_degrees"]
            with self.assertRaisesRegex(ValueError, "degree"):
                self.check()
            family["distributed_amr_degrees"] = [1]

    def test_missing_assignment(self):
        del self.cases["sod"]
        with self.assertRaisesRegex(ValueError, "unassigned.*sod"):
            self.check()

    def test_missing_catalog_row(self):
        self.catalog["problems"].pop(0)
        with self.assertRaisesRegex(ValueError, "stale.*sod"):
            self.check()

    def test_new_path(self):
        self.catalog["problems"].append(
            dict(name="new_case", available=True, distributed_amr=True))
        with self.assertRaisesRegex(ValueError, "unassigned.*new_case"):
            self.check()

    def test_incomplete_coupled_suite(self):
        records = []
        for name in ("gas", "light", "both"):
            records.append(dict(case=name, run="two", traffic={"localities": "2"}))
            records.append(dict(case=name, passed=True, restarts=[1, 3], rejection="clight_rsla"))

        def report(rows):
            return coverage.coupled_report("\n".join(map(json.dumps, rows)))

        self.assertEqual(report(records)["restarts"], [1, 3])
        with self.assertRaisesRegex(ValueError, "incomplete"):
            report(records[:-2])
        records[-1]["restarts"] = [1]
        with self.assertRaisesRegex(ValueError, "restart"):
            report(records)

    def test_absent_build(self):
        self.catalog["build"]["features"].remove("OCTOII_DISTRIBUTED_2LPT")
        self.catalog["problems"][0]["available"] = False
        self.assertEqual(self.check(), {"sod", "cosmology_3d"})

    def test_duplicate(self):
        self.catalog["problems"].append(self.catalog["problems"][0])
        with self.assertRaisesRegex(ValueError, "duplicate"):
            self.check()
        with self.assertRaisesRegex(ValueError, "duplicate"):
            json.loads('{"sod":1,"sod":2}', object_pairs_hook=coverage.unique)


class Traffic(unittest.TestCase):
    front = ("problem=streaming_front_m4 final_time=1e-05 width=12 order=1 integrator=rk\n"
             "amr dimensions=3 layout=octree patches=1224 cells=9792 finest_level=1 "
             "layout_changes=0 stepping=synchronized fine_steps=1 cell_updates=9792\n"
             "localities=2 halo_bytes=41600 halo_buffers=2 transfer_bytes=1975626 transfer_buffers=2\n")

    def inspect(self, output, problem="streaming_front_m4", family="rad"):
        counts = patches.traffic(output, 2, family + "_" + problem)
        return coverage.inspect(problem, family, 12, output, counts)

    def test_distributed_run_cannot_be_its_own_reference(self):
        problem = "gaussian_pulse_p1"
        log = ("problem=gaussian_pulse_p1 final_time=.012 width=8 order=1 integrator=rk\n"
               "angular_degree=1\n"
               "amr dimensions=1 layout=octree patches=3 cells=12 finest_level=1 "
               "layout_changes=0 stepping=synchronized fine_steps=3 cell_updates=36\n"
               "steps=3 energy=1\n")
        peer = ("localities=2 halo_bytes=192 halo_buffers=6 transfer_bytes=128 transfer_buffers=2 "
                "remote_cells=4 mixed_faces=2 remote_mixed_faces=1\n")
        args = mock.Mock(restart=False, launcher="two", localities=2)

        def replay(command, folder):
            with (folder / f"{problem}.csv").open("w") as stream:
                stream.write("x,E,F,E_telegraph,F_telegraph,level,dx\n")
                for level, indices in ((1, range(8)), (0, range(4, 8))):
                    dx = 1 / (8 << level)
                    for i in indices:
                        stream.write(f"{(i + .5) * dx},1,.1,1,.1,{level},{dx}\n")
            return log + (peer if duplicate or "--amr.distributed=true" in command else "")

        def compare(root):
            return list(patches.check(args, "rad_" + problem, ["--run.problem=" + problem], root))

        with mock.patch.object(patches, "run", side_effect=replay):
            for check in (compare, lambda root: coverage.compare_pn(args, root, problem, 8, .05)):
                with self.subTest(check=check), tempfile.TemporaryDirectory() as folder:
                    duplicate = False
                    self.assertTrue(check(Path(folder)))
                with self.subTest(check=check), tempfile.TemporaryDirectory() as folder:
                    duplicate = True
                    with self.assertRaisesRegex(RuntimeError, "serial reference"):
                        check(Path(folder))

    def test_distributed_report_rejected_before_reading_serial_files(self):
        args = mock.Mock(gravity_checkpoints=False)
        with (tempfile.TemporaryDirectory() as folder,
              mock.patch.object(patches, "run", return_value=self.front)):
            root = Path(folder)
            with self.assertRaisesRegex(RuntimeError, "serial reference"):
                coverage.compare_fld(args, root, "radiation_fld", 8, .08)
            with self.assertRaisesRegex(RuntimeError, "serial reference"):
                coverage.patch_control(args, root, "jeans_stable", "gravity3", 12)
            with self.assertRaisesRegex(RuntimeError, "serial reference"):
                patches.restart_options(args, root / "seed", [], False)

    def test_two_owners(self):
        self.assertEqual(self.inspect(self.front)["traffic"]["halo_bytes"], 41600)

    def test_dummy_peer(self):
        for key in ("halo_bytes=41600", "halo_buffers=2", "transfer_bytes=1975626", "cell_updates=9792"):
            with self.subTest(key=key), self.assertRaises((ValueError, RuntimeError)):
                self.inspect(self.front.replace(key, key.split("=")[0] + "=0"))

    def test_serial_output_is_not_distributed(self):
        with self.assertRaisesRegex(RuntimeError, "one distributed patch report"):
            self.inspect(self.front.split("localities=")[0])
        with self.assertRaisesRegex(RuntimeError, "Missing distributed"):
            self.inspect(self.front.replace("localities=2", "localities=1"))

    def test_only_console_gas(self):
        output = self.front.replace("streaming_front_m4", "sod_3d")
        output += "resident_gas_cells=9792 console_owned_gas_cells=9792\n"
        with self.assertRaisesRegex(ValueError, "both owners"):
            self.inspect(output, "sod_3d", "euler")

    def test_uniform_fallback(self):
        for cells in (12**3, 24**3):
            with self.subTest(cells=cells), self.assertRaisesRegex(ValueError, "mixed"):
                self.inspect(self.front.replace("9792", str(cells)))

    def test_gaussian_fv(self):
        log = ("problem=gaussian_pulse_m1 final_time=1e-05 width=64 order=1 integrator=rk\n"
               "amr dimensions=1 layout=octree patches=40 cells=80 finest_level=1 "
               "layout_changes=0 stepping=synchronized fine_steps=1 cell_updates=80\n"
               "localities=2 halo_bytes=64 halo_buffers=2 transfer_bytes=1800 transfer_buffers=2\n"
               "steps=1 energy=0.12543 flux=0\n")

        def inspect(output, name="gaussian_pulse_m1"):
            counts = patches.traffic(output, 2, "rad_" + name)
            return coverage.inspect(name, "rad", 64, output, counts)

        self.assertEqual(inspect(log)["setup"]["order"], "1")
        p1 = log.replace("gaussian_pulse_m1", "gaussian_pulse")
        self.assertEqual(inspect(p1, "gaussian_pulse")["setup"]["order"], "1")
        with self.assertRaisesRegex(ValueError, "method"):
            inspect(log, "gaussian_pulse")
        with self.assertRaisesRegex(ValueError, "FV1"):
            inspect(p1.replace("order=1", "order=3"), "gaussian_pulse")
        for bad in ("dimensions=3", "order=3", "steps=0", "halo_bytes=16", "halo_buffers=1",
                    "transfer_buffers=1", "transfer_bytes=0"):
            with self.subTest(bad=bad), self.assertRaises((ValueError, RuntimeError)):
                inspect(re.sub(rf"\b{bad.split('=')[0]}=\d+", bad, log))
        for cells in ("64", "128"):
            with self.subTest(cells=cells), self.assertRaisesRegex(ValueError, "mixed"):
                inspect(log.replace("cells=80", "cells=" + cells).replace("updates=80", "updates=" + cells))

    def test_cartesian_p1(self):
        name = "gaussian_pulse_3d_p1"
        log = (f"problem={name} final_time=.023 width=12 order=1 integrator=rk\n"
               "angular_degree=1\n"
               "amr dimensions=3 layout=octree patches=720 cells=5760 finest_level=1 "
               "layout_changes=0 fine_cells=4608 stepping=synchronized fine_steps=2 cell_updates=11520\n"
               "steps=2 energy=0.12543\n")
        counts = dict(localities=2, halo_bytes=65536, halo_buffers=4, transfer_bytes=1800,
                      transfer_buffers=2, remote_cells=2880,
                      remote_faces=128, remote_mixed_faces=64, active_mixed_faces=32)
        coverage.inspect(name, "rad", 12, log, counts)
        for key in ("remote_cells", "remote_mixed_faces", "active_mixed_faces", "halo_bytes", "halo_buffers"):
            with self.subTest(key=key), self.assertRaises(ValueError):
                coverage.inspect(name, "rad", 12, log, {**counts, key: 0})
        for key in ("angular_degree=1", "fine_steps=2", "fine_cells=4608", "cell_updates=11520", "energy=0.12543"):
            with self.subTest(key=key), self.assertRaises(ValueError):
                coverage.inspect(name, "rad", 12, log.replace(key, key.split("=")[0] + "=0"), counts)

    def test_slab_p1(self):
        name = "gaussian_pulse_p1"
        log = ("problem=gaussian_pulse_p1 final_time=.012 width=64 order=1 integrator=rk\n"
               "angular_degree=1\n"
               "amr dimensions=1 layout=octree patches=20 cells=80 finest_level=1 "
               "layout_changes=0 stepping=synchronized fine_steps=3 cell_updates=240\n"
               "steps=3 energy=0.12543\n")
        counts = dict(localities=2, halo_bytes=192, halo_buffers=6, transfer_bytes=1800,
                      transfer_buffers=2, remote_cells=40, mixed_faces=2, remote_mixed_faces=0)
        coverage.inspect(name, "rad", 64, log, counts)
        for key in ("remote_cells", "mixed_faces", "halo_bytes", "halo_buffers"):
            with self.subTest(key=key), self.assertRaises(ValueError):
                coverage.inspect(name, "rad", 64, log, {**counts, key: 0})
        for key in ("angular_degree=1", "fine_steps=3", "cell_updates=240"):
            with self.subTest(key=key), self.assertRaises(ValueError):
                coverage.inspect(name, "rad", 64, log.replace(key, key.split("=")[0] + "=0"), counts)

    def test_axial_gaussian(self):
        cases, _ = coverage.read_manifest()
        for name, degree in coverage.AXIAL.items():
            self.assertEqual(cases[name], ["rad", 64, .05])
            self.assertIn("--grid.order=1", coverage.options(name, *cases[name]))
            log = (f"problem={name} final_time=.012 width=64 order=1 integrator=rk\n"
                   "amr dimensions=1 layout=octree patches=20 cells=80 finest_level=1 "
                   "layout_changes=0 stepping=synchronized fine_steps=3 cell_updates=240\n"
                   f"angular_degree={degree}\nsteps=3 energy=0.12543 flux=0\n")
            counts = dict(localities=2, halo_bytes=96 * (degree + 1), halo_buffers=6,
                          transfer_bytes=1800, transfer_buffers=2, remote_cells=40,
                          mixed_faces=2, remote_mixed_faces=0)
            coverage.inspect(name, "rad", 64, log, counts)
            for key in ("angular_degree", "flux", "energy"):
                with self.subTest(name=name, key=key), self.assertRaises(ValueError):
                    bad = re.sub(rf"{key}=\S+", f"{key}=nan", log)
                    coverage.inspect(name, "rad", 64, bad, counts)
            with self.assertRaises(ValueError):
                coverage.inspect(name, "rad", 64, log, dict(counts, halo_bytes=192))

    def test_radial_sphere(self):
        cases, _ = coverage.read_manifest()
        for name, degree in coverage.RADIAL.items():
            self.assertEqual(cases[name], ["rad", 16, .05])
            flags = coverage.options(name, *cases[name])
            for flag in ("--grid.order=1", "--run.finalTime=.055", "--amr.blockSize=4"):
                self.assertIn(flag, flags)
            log = (f"problem={name} final_time=.055 width=16 order=1 integrator=rk\n"
                   "amr dimensions=1 layout=octree patches=5 cells=20 finest_level=1 "
                   "layout_changes=0 stepping=synchronized fine_steps=4 cell_updates=80\n"
                   f"angular_degree={degree}\nsteps=4 energy_residual=1e-15 c_over_chat=1 "
                   "initial_energy=3 energy=4 deposited=2 escaped=1 E_L1=.1 surface_closure=.5 surface_exact=.4\n")
            counts = dict(localities=2, halo_bytes=64 * (degree + 1), halo_buffers=8,
                          transfer_bytes=800, transfer_buffers=2, remote_cells=8, mixed_faces=2,
                          remote_mixed_faces=1, validation_reductions=5)
            coverage.inspect(name, "rad", 16, log, counts)
            for key in ("energy", "deposited", "escaped", "surface_closure", "surface_exact"):
                with self.subTest(name=name, key=key), self.assertRaises(ValueError):
                    coverage.inspect(name, "rad", 16, re.sub(rf"\b{key}=\S+", f"{key}=0", log), counts)
            for key in ("mixed_faces", "remote_mixed_faces", "halo_bytes", "remote_cells"):
                with self.assertRaises(ValueError):
                    coverage.inspect(name, "rad", 16, log, {**counts, key: 0})

    def test_equilibrium_sphere(self):
        cases, _ = coverage.read_manifest()
        for name, degree in coverage.EQUILIBRIUM.items():
            self.assertEqual(cases[name], ["rad", 12, .2])
            flags = coverage.options(name, *cases[name])
            for flag in ("--grid.order=1", "--run.finalTime=.055", "--amr.blockSize=4"):
                self.assertIn(flag, flags)
            log = (f"problem={name} final_time=.055 width=12 order=1 integrator=rk\n"
                   "amr dimensions=1 layout=octree patches=4 cells=16 finest_level=1 "
                   "layout_changes=0 stepping=synchronized fine_steps=6 cell_updates=96\n"
                   f"angular_degree={degree}\nsteps=6 energy_residual=1e-15 c_over_chat=1 "
                   "max_Tgas=1 rho_left=1 diffusion_mean_abs_E=.001 "
                   "initial_energy=4 energy=4.00005 deposited=.0005499999999560595 escaped=.0005\n")
            counts = dict(localities=2, halo_bytes=96 * (degree + 1), halo_buffers=12,
                          transfer_bytes=800, transfer_buffers=2, remote_cells=8, mixed_faces=1,
                          remote_mixed_faces=1, remote_active_mixed_faces=1, validation_reductions=7)
            coverage.inspect(name, "rad", 12, log, counts)
            for key in ("remote_active_mixed_faces", "remote_mixed_faces", "halo_bytes", "remote_cells"):
                with self.subTest(name=name, key=key), self.assertRaises(ValueError):
                    coverage.inspect(name, "rad", 12, log, {**counts, key: 0})
            for key in ("energy", "deposited", "escaped", "diffusion_mean_abs_E", "rho_left"):
                with self.subTest(name=name, key=key), self.assertRaises(ValueError):
                    coverage.inspect(name, "rad", 12, re.sub(rf"\b{key}=\S+", f"{key}=0", log), counts)

    def test_radiative_acoustic(self):
        cases, _ = coverage.read_manifest()
        for name, degree in coverage.WAVE_SLAB.items():
            self.assertEqual(cases[name], ["rad", 48, .8])
            flags = coverage.options(name, *cases[name])
            for flag in ("--grid.order=1", "--run.finalTime=.013", "--amr.blockSize=4"):
                self.assertIn(flag, flags)
            log = (f"problem={name} final_time=.013 width=48 order=1 integrator=rk\n"
                   "amr dimensions=1 layout=octree patches=20 cells=80 finest_level=1 "
                   "layout_changes=0 stepping=synchronized fine_steps=3 cell_updates=240\n"
                   f"angular_degree={degree}\nsteps=3 energy_residual=1e-15 c_over_chat=1 "
                   "initial_mass=1 mass=1 initial_energy=1e16 energy=1e16 initial_momentum=0 momentum=1e-7 "
                   "measured_speed=.129 phase_speed=.129 damping=.02 measured_damping=.02 "
                   f"measured_amplitude={math.exp(-.02 * .013)} mode_error=0\n")
            counts = dict(localities=2, halo_buffers=6, halo_bytes=96 * (degree + 5),
                          transfer_bytes=97 + 320 * (degree + 5), transfer_buffers=2, remote_cells=40,
                          mixed_faces=4, remote_mixed_faces=2, remote_active_mixed_faces=2,
                          validation_reductions=4)
            coverage.inspect(name, "rad", 48, log, counts)
            for key in ("remote_active_mixed_faces", "halo_bytes", "transfer_bytes", "remote_cells"):
                with self.subTest(name=name, key=key), self.assertRaises(ValueError):
                    coverage.inspect(name, "rad", 48, log, {**counts, key: counts[key] - 1})
            for key in ("mass", "momentum", "energy", "measured_amplitude", "measured_damping", "mode_error", "energy_residual"):
                with self.subTest(name=name, key=key), self.assertRaises(ValueError):
                    coverage.inspect(name, "rad", 48, re.sub(rf"\b{key}=\S+", f"{key}=-1", log), counts)

    def test_advected_pulse(self):
        cases, _ = coverage.read_manifest()
        for name, degree in coverage.PULSE_SLAB.items():
            self.assertEqual(cases[name], ["rad", 48, .05])
            flags = coverage.options(name, *cases[name])
            for flag in ("--grid.order=1", "--run.finalTime=4.5e-10", "--amr.blockSize=4"):
                self.assertIn(flag, flags)
            log = (f"problem={name} final_time=4.5e-10 width=48 order=1 integrator=rk\n"
                   "amr dimensions=1 layout=octree patches=14 cells=56 finest_level=1 "
                   "layout_changes=0 stepping=synchronized fine_steps=3 cell_updates=168\n"
                   f"angular_degree={degree}\nsteps=3 energy_residual=1e-15 c_over_chat=1 "
                   "max_Tgas=1.9e7 max_delta_v=300 initial_mass=1100 mass=1100 "
                   "initial_momentum=1.1e9 momentum=1.1e9 initial_energy=8e17 energy=8e17\n")
            counts = dict(localities=2, halo_buffers=6, halo_bytes=608 + 96 * (degree - 1),
                          transfer_bytes=71 + 224 * (degree + 5), transfer_buffers=2, remote_cells=28,
                          mixed_faces=2, remote_mixed_faces=1, remote_active_mixed_faces=1,
                          validation_reductions=4)
            coverage.inspect(name, "rad", 48, log, counts)
            for key in ("remote_active_mixed_faces", "halo_bytes", "transfer_bytes", "remote_cells"):
                with self.subTest(name=name, key=key), self.assertRaises(ValueError):
                    coverage.inspect(name, "rad", 48, log, {**counts, key: 0})
            for key in ("mass", "initial_momentum", "energy", "max_Tgas", "max_delta_v", "energy_residual"):
                with self.subTest(name=name, key=key), self.assertRaises(ValueError):
                    coverage.inspect(name, "rad", 48, re.sub(rf"\b{key}=\S+", f"{key}=-1", log), counts)

    def test_ensman_spheres(self):
        cases, _ = coverage.read_manifest()
        for name, degree in coverage.ENSMAN.items():
            self.assertEqual(cases[name], ["rad", 12, .05])
            flags = coverage.options(name, *cases[name])
            for flag in ("--grid.order=1", "--run.finalTime=200", "--amr.blockSize=4"):
                self.assertIn(flag, flags)
            deposit = 2e40 if name.startswith("ensman_heating") else 0
            log = (f"problem={name} final_time=200 width=12 order=1 integrator=rk\n"
                   "amr dimensions=1 layout=octree patches=4 cells=16 finest_level=1 "
                   "layout_changes=0 stepping=synchronized fine_steps=3 cell_updates=48\n"
                   f"angular_degree={degree}\nsteps=3 energy_residual=1e-15 c_over_chat=1 "
                   "max_Tgas=800 rho_left=3e-11 outer_flux_factor=.7 "
                   f"initial_energy=4e42 energy={4e42+deposit-1e39} deposited={deposit} escaped=1e39\n")
            counts = dict(localities=2, halo_bytes=48 * (degree + 1), halo_buffers=6,
                          transfer_bytes=66 + 64 * (degree + 2), transfer_buffers=2, remote_cells=8,
                          mixed_faces=1, remote_mixed_faces=1, remote_active_mixed_faces=1,
                          validation_reductions=4)
            coverage.inspect(name, "rad", 12, log, counts)
            for key in ("remote_active_mixed_faces", "remote_cells", "halo_bytes", "transfer_bytes"):
                with self.subTest(name=name, key=key), self.assertRaises(ValueError):
                    coverage.inspect(name, "rad", 12, log, {**counts, key: 1 + counts[key]})
            for key in ("energy", "deposited", "escaped", "outer_flux_factor", "rho_left"):
                with self.subTest(name=name, key=key), self.assertRaises(ValueError):
                    coverage.inspect(name, "rad", 12, re.sub(rf"\b{key}=\S+", f"{key}=2", log), counts)

    def test_su_olson(self):
        cases, _ = coverage.read_manifest()
        for name, degree in coverage.SU_OLSON.items():
            self.assertEqual(cases[name], ["rad", 12, .05])
            flags = coverage.options(name, *cases[name])
            for flag in ("--grid.order=1", "--run.finalTime=10.25", "--amr.blockSize=4"):
                self.assertIn(flag, flags)
            log = (f"problem={name} final_time=10.25 width=12 order=1 integrator=rk\n"
                   "amr dimensions=1 layout=octree patches=4 cells=16 finest_level=1 "
                   "layout_changes=0 stepping=synchronized fine_steps=18 cell_updates=288\n"
                   f"angular_degree={degree}\nsteps=18 energy_residual=1e-15 c_over_chat=1 "
                   "integral_E=2 integral_material=3 min_P_over_E=.3 deposited=5\n")
            counts = dict(localities=2, halo_bytes=288 * (degree + 1), halo_buffers=36,
                          transfer_bytes=800, transfer_buffers=2, remote_cells=8, mixed_faces=1,
                          remote_mixed_faces=1, validation_reductions=19)
            coverage.inspect(name, "rad", 12, log, counts)
            for key in ("integral_E", "integral_material", "deposited", "min_P_over_E", "c_over_chat"):
                with self.subTest(name=name, key=key), self.assertRaises(ValueError):
                    coverage.inspect(name, "rad", 12, re.sub(rf"\b{key}=\S+", f"{key}=0", log), counts)
            for key in ("remote_mixed_faces", "halo_bytes", "remote_cells", "validation_reductions"):
                with self.assertRaises(ValueError):
                    coverage.inspect(name, "rad", 12, log, {**counts, key: 0})
            with self.assertRaises(ValueError):
                coverage.inspect(name, "rad", 12, log.replace("1e-15", "1e-3"), counts)

    def test_marshak(self):
        cases, _ = coverage.read_manifest()
        for name, degree in coverage.MARSHAK.items():
            self.assertEqual(cases[name], ["rad", 12, .05])
            flags = coverage.options(name, *cases[name])
            for flag in ("--grid.order=1", "--run.finalTime=.19", "--amr.blockSize=4"):
                self.assertIn(flag, flags)
            log = (f"problem={name} final_time=.19 width=12 order=1 integrator=rk\n"
                   "amr dimensions=1 layout=octree patches=4 cells=16 finest_level=1 "
                   "layout_changes=0 stepping=synchronized fine_steps=12 cell_updates=192\n"
                   f"angular_degree={degree} flux_retries=0\nsteps=12 energy=.100000000002 net_incident=.1 "
                   "material_left=.4 material_right=1e-12\n")
            counts = dict(localities=2, halo_bytes=192 * (degree + 1), halo_buffers=24,
                          transfer_bytes=800, transfer_buffers=2, remote_cells=8, mixed_faces=1,
                          remote_mixed_faces=1, validation_reductions=13)
            coverage.inspect(name, "rad", 12, log, counts)
            for key in ("energy", "net_incident", "material_left", "material_right", "steps"):
                with self.subTest(name=name, key=key), self.assertRaises(ValueError):
                    coverage.inspect(name, "rad", 12, re.sub(rf"\b{key}=\S+", f"{key}=0", log), counts)
            with self.assertRaises(ValueError):
                coverage.inspect(name, "rad", 12, log.replace("flux_retries=0", "flux_retries=1"), counts)
            for key in ("remote_mixed_faces", "halo_bytes", "remote_cells", "validation_reductions"):
                with self.subTest(name=name, key=key), self.assertRaises(ValueError):
                    coverage.inspect(name, "rad", 12, log, {**counts, key: 0})

    def test_slab_alignment(self):
        for i in range(24):
            for x in ((i + .5) / 24, (i + .5) * (1 / 24)):
                self.assertEqual(coverage.slab_index(x, 1 / 24, 24), i)
        for x, n in ((1 / 24, 24), (0.5000000000000001 / 64, 64)):
            with self.assertRaises(ValueError):
                coverage.slab_index(x, 1 / n, n)

    def test_moving_slab(self):
        cases, _ = coverage.read_manifest()
        for degree, size in enumerate((192, 384, 576, 864), 1):
            name = f"radiation_m{degree}"
            self.assertEqual(cases[name], ["rad", 64, .085])
            flags = coverage.options(name, *cases[name])
            for flag in ("--grid.order=1", "--run.finalTime=.014", "--amr.blockSize=2"):
                self.assertIn(flag, flags)
            log = (f"problem={name} final_time=.014 width=64 order=1 integrator=rk\n"
                   "amr dimensions=1 layout=octree patches=44 cells=88 finest_level=1 "
                   "layout_changes=0 stepping=synchronized fine_steps=3 cell_updates=264\n"
                   f"angular_degree={degree}\nsteps=3 radiation.clightRsla=1 energy=.01015 momentum=.01\n")
            counts = dict(localities=2, halo_bytes=size, halo_buffers=6, transfer_bytes=1800,
                          transfer_buffers=2, remote_cells=44, mixed_faces=2, remote_mixed_faces=0,
                          validation_reductions=4)
            coverage.inspect(name, "rad", 64, log, counts)
            for key in ("angular_degree", "energy", "momentum", "clightRsla", "cell_updates", "order"):
                with self.subTest(name=name, key=key), self.assertRaises(ValueError):
                    coverage.inspect(name, "rad", 64, re.sub(rf"{key}=\S+", f"{key}=0", log), counts)
            for key in ("halo_bytes", "remote_cells", "mixed_faces", "validation_reductions"):
                with self.subTest(name=name, key=key), self.assertRaises(ValueError):
                    coverage.inspect(name, "rad", 64, log, {**counts, key: 0})

    def test_volume_order_and_owners(self):
        for name in ("gresho_3d", "kelvin_helmholtz_3d"):
            log = self.front.replace("streaming_front_m4", name)
            log += "resident_gas_cells=9792 console_owned_gas_cells=4896\n"
            with self.subTest(name=name), self.assertRaisesRegex(ValueError, "third-order"):
                self.inspect(log, name, "euler")
            dg = log.replace("order=1", "order=3")
            self.assertEqual(self.inspect(dg, name, "euler")["traffic"]["console_owned_gas_cells"], 4896)
            with self.assertRaisesRegex(ValueError, "both owners"):
                self.inspect(dg.replace("4896", "9792"), name, "euler")

    def test_rotor_dispatch(self):
        name = "mhd_rotor_3d"
        output = ("problem=mhd_rotor_3d final_time=1e-05 width=8 order=3 integrator=rk\n"
                  "mode=mhd hydro.gamma=1.4 solver=hll cleaning=ct\n"
                  "amr dimensions=3 layout=octree patches=120 cells=960 finest_level=1 "
                  "stepping=synchronized coarse_fine_faces=64 fine_steps=1 cell_updates=960\n"
                  "steps=1 min_rho=0.8 min_p=0.35 divB_modal_max=1e-16 Bn_jump_max=1e-15\n"
                  "localities=2 remote_cells=1440 transfer_bytes=1000 transfer_buffers=8\n")
        counts = patches.traffic(output, 2, "mhd_" + name)
        coverage.inspect(name, "mhd", 8, output, counts)
        for old, new in [("hll", "hlld"), ("1.4", "1.5"), ("ct", "glm"), ("order=3", "order=2"),
                         ("min_p=0.35", "min_p=0"), ("1e-16", "nan"), ("1e-15", "2e-12"),
                         ("synchronized", "subcycle"), ("coarse_fine_faces=64", "coarse_fine_faces=0")]:
            with self.subTest(change=new), self.assertRaises(ValueError):
                coverage.inspect(name, "mhd", 8, output.replace(old, new), counts)

    def test_stationary_requires_remote_cells_without_halos(self):
        for name in coverage.STATIONARY:
            output = (f"problem={name} final_time=0.001 width=64 order=1 integrator=rk\n"
                      "angular_degree=0\n"
                      "amr dimensions=1 layout=octree patches=40 cells=80 finest_level=1 "
                      "layout_changes=0 stepping=synchronized fine_steps=1 cell_updates=80\n"
                      "steps=1 energy=1 flux=0\n")
            if name.startswith("gaussian_"):
                output = output.replace("cell_updates=80", "cell_updates=0")
            traffic = dict(localities=2, remote_cells=40, transfer_bytes=640, transfer_buffers=2,
                           halo_bytes=0, halo_buffers=0)
            coverage.inspect(name, "rad", 64, output, traffic)
            for change in (dict(remote_cells=0), dict(remote_cells=80), dict(transfer_bytes=0),
                           dict(transfer_buffers=0), dict(halo_bytes=8), dict(halo_buffers=1)):
                with self.subTest(name=name, change=change), self.assertRaises(ValueError):
                    coverage.inspect(name, "rad", 64, output, dict(traffic, **change))
            for bad in ("order=3", "angular_degree=1", "steps=2", "layout_changes=1"):
                with self.subTest(name=name, bad=bad), self.assertRaises(ValueError):
                    text = re.sub(rf"\b{bad.split('=')[0]}=\S+", bad, output)
                    coverage.inspect(name, "rad", 64, text, traffic)

    def test_advection_budget(self):
        for name, dim, mass, energy in (("advected_square_slow", 2, 1.75, 8),
                                        ("advected_square_slow_3d", 3, 1.375, 8.3125),
                                        ("isentropic_vortex", 2, 98, 350),
                                        ("isentropic_vortex_3d", 3, 980, 3500)):
            line = f"steps=1 mass={mass} energy={energy}"
            coverage.check_advection(name, dim, line)
            for bad in ("steps=0", "mass=1", "energy=nan"):
                with self.subTest(name=name, bad=bad), self.assertRaises(ValueError):
                    coverage.check_advection(name, dim, re.sub(bad.split("=")[0] + r"=\S+", bad, line))
        with self.assertRaises(ValueError):
            coverage.check_advection("advected_square", 2, "steps=1 mass=1.75 energy=8")

    def test_stationary_cube_work(self):
        for name in coverage.CUBES:
            output = (f"problem={name} final_time=.001 width=12 order=1 integrator=rk\n"
                      "angular_degree=0\n"
                      "amr dimensions=3 layout=octree patches=300 cells=2400 finest_level=1 "
                      "layout_changes=0 stepping=synchronized fine_steps=1 cell_updates=2400\n"
                      "steps=1 energy=1\n")
            if name.startswith("gaussian_"):
                output = output.replace("cell_updates=2400", "cell_updates=0")
            traffic = dict(localities=2, remote_cells=1200, remote_patches=150,
                           transfer_bytes=800, transfer_buffers=2, halo_bytes=0, halo_buffers=0)
            coverage.inspect(name, "rad", 12, output, traffic)
            for change in (dict(remote_cells=0), dict(remote_patches=0), dict(remote_patches=300),
                           dict(halo_buffers=1), dict(transfer_bytes=0)):
                with self.subTest(name=name, change=change), self.assertRaises(ValueError):
                    coverage.inspect(name, "rad", 12, output, dict(traffic, **change))
            with self.assertRaises(ValueError):
                coverage.inspect(name, "rad", 12, output.replace("dimensions=3", "dimensions=1"), traffic)

    def test_stationary_cube_geometry(self):
        header = "x,y,z,E,Fx,Fy,Fz,level,dx"
        rows = []
        for level in (0, 1):
            dx = .5 / (1 << level)
            for i, j, k in itertools.product(range(2), repeat=3):
                if level or i or j or k:
                    x, y, z = ((a + .5) * dx for a in (i, j, k))
                    rows.append(f"{x},{y},{z},1,0,0,0,{level},{dx}")

        def check(records):
            coverage.check_cube(csv.DictReader([header, *records]), "gaussian_pulse_3d_m0", 2, len(records))

        check(rows)
        with self.assertRaisesRegex(ValueError, "pulse transport"):
            coverage.check_cube(csv.DictReader([header, *rows]), coverage.CUBE_P1, 2, len(rows))
        for end in ([], [rows[0]], [rows[-1].replace(",1,0,0,0,", ",1,0,0,1,")],
                    [rows[-1].replace("0.375", "0.35")], [rows[-1].replace(",1,0,0,0,", ",nan,0,0,0,")]):
            with self.subTest(end=end), self.assertRaises(ValueError):
                check(rows[:-1] + end)

    def test_no_remote_mhd_work(self):
        output = self.front.replace("streaming_front_m4", "alfven_wave_3d").replace("order=1", "order=3")
        output = output.replace("halo_bytes=41600 halo_buffers=2", "remote_cells=0")
        with self.assertRaisesRegex(RuntimeError, "Missing distributed"):
            self.inspect(output, "alfven_wave_3d", "mhd")

    def test_no_remote_particles(self):
        output = self.front.replace("halo_bytes", "gravity_bytes=16 gravity_buffers=1 "
                                    "remote_particle_steps=0 halo_bytes")
        with self.assertRaisesRegex(RuntimeError, "Missing distributed"):
            patches.traffic(output, 2, "gravity3_dm_sedov_3d")

    def test_distributed_initialization(self):
        output = self.front.replace("streaming_front_m4", "cosmology_3d").replace("1e-05", "1e-04")
        output = output.replace("halo_bytes", "gravity_bytes=16 gravity_buffers=1 "
                                "remote_particle_steps=3 halo_bytes")
        output += ("resident_gas_cells=9792 console_owned_gas_cells=4896\n"
                   "resident_particles=512 console_owned_particles=256\n"
                   "distributed_2lpt=0\n")
        with self.assertRaisesRegex(ValueError, "initial conditions"):
            self.inspect(output, "cosmology_3d", "gravity3_dm")

    def test_noh_requires_remote_coarse_fine_faces(self):
        report = ("case=noh_wall amr=1 t=0.6 sites=2 order=2 stage_bytes=512 stage_packets=2 "
                  "remote_cf_faces=9 updates=20 regrids=2 refined=1 coarsened=1 migrated=1")
        self.assertEqual(coverage.noh_report(report, 2)["sites"], "2")
        with self.assertRaisesRegex(ValueError, "incomplete"):
            coverage.noh_report(report.replace("faces=9", "faces=0"), 2)

    def test_corner_evidence(self):
        for layout, order, width, cycle in (("patch", 1, 128, 413), ("octree", 2, 32, 137)):
            log = (f"case=noh_corner amr=1 steps=500 t=0.6 nx={width} order={order} sites=2 "
                   "updates=99 regrids=8 refined=4 coarsened=3 migrated=20 "
                   "remote_cf_faces=400 stage_bytes=512 stage_packets=12")
            saved = (f"PASS order={order} layout={layout} bitwise=3 cycle={cycle} "
                     "t=0.3 migrated=8 remote_cf=4")

            def check(output, live):
                return coverage.corner_report(output, live, layout, order, width, cycle)

            self.assertEqual(check(saved, log)["checkpoint"]["cycle"], str(cycle))
            for key in ("sites", "remote_cf_faces", "stage_bytes", "stage_packets", "updates",
                        "regrids", "refined", "coarsened", "migrated"):
                with self.subTest(layout=layout, key=key), self.assertRaises(ValueError):
                    check(saved, re.sub(rf"\b{key}=\d+", f"{key}=0", log))
            for bad in ("", saved + "\n" + saved, saved.replace("bitwise=3", "bitwise=2"),
                        saved.replace("remote_cf=4", "remote_cf=0"),
                        saved.replace("migrated=8", "migrated=0"),
                        saved.replace("t=0.3", "t=0.6"), saved.replace(f"cycle={cycle}", "cycle=4")):
                with self.subTest(layout=layout, output=bad), self.assertRaises(ValueError):
                    check(bad, log)

    def test_leblanc_evidence(self):
        for layout, order in (("patch", 1), ("octree", 2)):
            def log(sites, migrated):
                peer = int(sites > 1)
                return (f"case=leblanc amr=1 steps=1790 t=6 nx=240 order={order} sites={sites} "
                        f"updates=55300 regrids=120 refined=58 coarsened=42 migrated={migrated} "
                        f"remote_cf_faces={peer} stage_bytes={64 * peer} stage_packets={2 * peer} "
                        "mass=3.006 energy=0.3000000006 momentum=0.3999999996 "
                        "left_mass=0 right_mass=0 left_energy=0 right_energy=0 "
                        "left_momentum=0.4 right_momentum=4e-10 "
                        "mass_error=0 energy_error=0 momentum_error=0")

            logs = dict(one=log(1, 0), two=log(2, 18), two_to_one=log(1, 9), two_to_three=log(3, 21))
            saved = (f"PASS order={order} layout={layout} bitwise=3 "
                     "conservation=2e-16 checkpoint_time=3.2")

            def check(output, **changes):
                return coverage.tube_report("leblanc", output, dict(logs, **changes), layout, order)

            self.assertEqual(check(saved)["saved_migrations"], 9)
            for bad in ("", saved + "\n" + saved, saved.replace("bitwise=3", "bitwise=2"),
                        saved.replace("3.2", "6"), saved.replace("2e-16", "nan"),
                        saved.replace("2e-16", "5e-12")):
                with self.subTest(layout=layout, output=bad), self.assertRaises(ValueError):
                    check(bad)
            for run, change in (("two", "regrids=0"), ("two", "refined=0"), ("two", "coarsened=0"),
                                ("two", "remote_cf_faces=0"), ("two", "stage_bytes=0"),
                                ("two", "left_momentum=-0.4"), ("two", "energy_error=nan"),
                                ("two_to_one", "sites=2"), ("two_to_one", "migrated=0"),
                                ("two_to_three", "stage_packets=0"), ("two_to_three", "migrated=9"),
                                ("two_to_three", "right_mass=1"), ("two_to_three", "steps=1789")):
                key = change.split("=")[0]
                with self.subTest(layout=layout, run=run, change=change), self.assertRaises(ValueError):
                    check(saved, **{run: re.sub(rf"\b{key}=\S+", change, logs[run])})

    def test_stationary_rarefaction_cut(self):
        def log(sites, migrated):
            peer = int(sites > 1)
            return (f"case=double_rarefaction amr=1 steps=620 t=.15 nx=196 order=2 sites={sites} "
                    f"updates=55300 regrids=120 refined=58 coarsened=42 migrated={migrated} "
                    f"remote_cf_faces={peer} stage_bytes={64 * peer} stage_packets={2 * peer} "
                    f"peak_ghost_cells={peer} peak_field_bytes=100 rho_min=.02 p_min=.001 "
                    "mass_error=0 energy_error=0 momentum_error=0")

        saved = "PASS order=2 layout=octree bitwise=3 conservation=2e-16 checkpoint_time=.08"
        logs = dict(one=log(1, 0), two=log(2, 0), two_to_one=log(1, 0), two_to_three=log(3, 21))

        def report(**changes):
            return coverage.tube_report("double_rarefaction", saved, dict(logs, **changes), "octree", 2)

        self.assertEqual(report()["saved_migrations"], 0)
        report(two_to_three=log(3, 21).replace("remote_cf_faces=1", "remote_cf_faces=0"))
        with self.assertRaises(ValueError):
            report(two_to_three=log(3, 0))
        for bad in ("remote_cf_faces=0", "regrids=0", "stage_packets=0", "peak_ghost_cells=0",
                    "p_min=0", "mass_error=nan", "energy_error=1", "nx=200", "steps=413"):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                report(two=re.sub(rf"\b{bad.split('=')[0]}=\S+", bad, logs["two"]))

    def test_periodic_wave_work(self):
        saved = "PASS order=2 layout=octree bitwise=3 conservation=2e-16 checkpoint_time=.25"

        def check(standing, change=None):
            name = "acoustic_standing" if standing else "acoustic_left"

            def log(sites, migrated):
                peer = int(sites > 1)
                cf = int(sites == 2 or (sites == 3 and not standing))
                return (f"case={name} amr=1 steps=1200 t=1 nx=128 order=2 sites={sites} "
                        f"updates=5000 regrids=3 refined=4 coarsened={int(not standing)} migrated={migrated} "
                        f"remote_cf_faces={cf} stage_bytes={64 * peer} stage_packets={2 * peer} "
                        f"mixed_faces=1 remote_seam_faces={peer} remote_mixed_seam_faces={int(not standing) * peer} "
                        f"peak_ghost_cells={peer} peak_field_bytes=100 rho_min=.99 p_min=.6 "
                        "phase_error=0 amplitude_loss=0 mass_error=0 energy_error=0 momentum_error=0")

            logs = dict(one=log(1, 0), two=log(2, 8), two_to_one=log(1, 8),
                        two_to_three=log(3, 8 if standing else 16))
            if change:
                key = change.split("=")[0]
                logs["two"] = re.sub(rf"\b{key}=\S+", change, logs["two"])
            return coverage.tube_report(name, saved, logs, "octree", 2)

        self.assertEqual(check(True)["three"]["remote_cf_faces"], "0")
        self.assertEqual(check(False)["three"]["remote_mixed_seam_faces"], "1")
        for bad in ("remote_mixed_seam_faces=0", "remote_mixed_seam_faces=2",
                    "mixed_faces=0", "phase_error=nan"):
            with self.subTest(change=bad), self.assertRaises(ValueError):
                check(False, bad)
        with self.assertRaises(ValueError):
            check(True, "remote_seam_faces=0")

    def test_changed_method(self):
        with self.assertRaisesRegex(ValueError, "method"):
            self.inspect(self.front.replace("front_m4", "front_m1"))

    def test_invalid_counters(self):
        for output in (self.front * 2, self.front.replace("41600", "41600.5"),
                       self.front.replace("41600", "0 halo_bytes=41600")):
            with self.assertRaises(RuntimeError):
                self.inspect(output)


if __name__ == "__main__":
    unittest.main()
