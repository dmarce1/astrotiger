#!/usr/bin/env python3
"""Check evolved molecular weights with an OctoII build that enables Helmholtz."""

import sys
import argparse
from pathlib import Path
import shlex
import tempfile

import h5py
import numpy as np

from check_species import check_masses, run

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tools import physical_constants as pc


FIELD = "mean_molecular_weight"
H2 = "equilibrium_h2_fraction"
HD = "equilibrium_hd_fraction"
D2 = "equilibrium_d2_fraction"
IONS = ("equilibrium_h_minus_fraction", "equilibrium_h2_plus_fraction", "equilibrium_h3_plus_fraction")
D_IONS = tuple(f"equilibrium_{label}_fraction" for label in
               ("d_minus", "hd_plus", "d2_plus", "h2d_plus", "hd2_plus", "d3_plus"))
HYDRIDES = ("equilibrium_heh_plus_fraction", "equilibrium_hed_plus_fraction")
LI_HYDRIDES = tuple(f"equilibrium_{label}_fraction" for label in
                    ("lih", "lid", "lih_plus", "lid_plus"))
OXYGEN = ("equilibrium_co_fraction", "equilibrium_oh_fraction", "equilibrium_h2o_fraction")
OXYGEN_IONS = tuple(f"equilibrium_{label}_plus_fraction" for label in ("co", "oh", "h2o", "h3o"))
D_OXYGEN_IONS = tuple(f"equilibrium_{label}_plus_fraction" for label in
                      ("od", "hdo", "d2o", "h2do", "hd2o", "d3o"))
FORMYL = ("equilibrium_hco_plus_fraction", "equilibrium_dco_plus_fraction")
METHYLENE = ("equilibrium_ch2_fraction", "equilibrium_chd_fraction", "equilibrium_cd2_fraction",
             "equilibrium_ch2_plus_fraction", "equilibrium_chd_plus_fraction", "equilibrium_cd2_plus_fraction")
CARBON = ("equilibrium_ch_fraction", "equilibrium_cd_fraction",
          "equilibrium_ch_plus_fraction", "equilibrium_cd_plus_fraction")
ISOFORMYL = ("equilibrium_hoc_plus_fraction", "equilibrium_doc_plus_fraction")
D_OXYGEN = ("equilibrium_od_fraction", "equilibrium_hdo_fraction", "equilibrium_d2o_fraction")
# The two Sod fronts coincide with stripe boundaries at x = 1/4 and 3/4.
COMPOSITION = "--hydro.composition=H2,He-4,H+,{{0.5,H-1},{0.5,He-4}}"


def quadvar(group, field=FIELD):
    # Resolve the Silo quadvar's data reference, independent of dataset numbering.
    metadata = group[field].attrs["silo"]
    key = next(name for name in metadata.dtype.names if name.startswith("value"))
    path = np.asarray(metadata[key]).reshape(-1)[0].decode("ascii")
    return group[path][:].ravel()


def check_weight(checkpoint, helmholtz):
    # Number of particles per mass in u. H+ contributes one free electron.
    # Full ionization dissociates H2 and strips both electrons from each He.
    hydrogen, protium = 1.008, pc.HYDROGEN_RELATIVE_MASS
    if helmholtz:
        counts = [4 / (2 * hydrogen), 3 / 4, 2 / hydrogen, 0.5 * (2 / protium + 3 / 4)]
    else:
        counts = [1 / (2 * hydrogen), 1 / 4, 2 / hydrogen, 0.5 * (1 / protium + 1 / 4)]
    # The periodic Sod initial condition has density 1 on the outer
    # stripes and 1/8 on the inner stripes. Check all higher density modes too.
    check_masses(checkpoint, [0.25, 0.03125, 0.03125, 0.25])
    snapshot = checkpoint.with_suffix("").with_suffix(".silo")
    with h5py.File(checkpoint, "r") as state, h5py.File(snapshot, "r") as silo:
        rho = state["rho"][0].ravel()
        partial = state["species"][:].reshape(len(counts), -1)
        if not np.any((partial > 1e-10 * rho).sum(axis=0) > 1):
            raise AssertionError(f"No species mixing in {checkpoint}")
        expected = rho / (counts @ partial)
        if helmholtz:
            assert state.attrs["helmholtz_abar"] == state.attrs["helmholtz_zbar"] == 0
        if FIELD not in silo:
            raise AssertionError(f"No {FIELD} in {snapshot}")
        if "patches" in state:
            if state["patches"][:, 0].max() != 1:
                raise AssertionError(f"No refined patches in {checkpoint}")
            actual = np.concatenate([quadvar(silo[f"patch{i}"]) for i in range(len(state["patches"]))])
        else:
            actual = quadvar(silo)
        np.testing.assert_allclose(actual, expected, rtol=2e-12, equal_nan=False,
                                   err_msg=str(snapshot))


def check(driver, root):
    fixed = ["--hydro.abar=4", "--hydro.zbar=2"]
    run(driver, root / "units", "--hydro.composition=H2", "--hydro.velocityUnit=-1",
        reject="hydro.velocityUnit")
    for problem, mesh in (("sod", []), ("sod_3d", ["--grid.cellsPerAxis=8", "--amr.levels=1"])):
        for eos in ("ideal", "helmholtz"):
            base = root / f"{problem}_{eos}"
            base.mkdir()
            common = [f"--run.problem={problem}", *mesh, f"--hydro.eos={eos}",
                      "--hydro.integrator=rk", "--output.interval=0", "--checkpoint.interval=1"]
            start = [*common, "--run.finalTime=.0001"]
            saved = run(driver, base / "start", *start, COMPOSITION)[-1]
            check_weight(saved, eos == "helmholtz")
            resume = [*common, COMPOSITION, f"--checkpoint.restart={saved}", "--run.finalTime=.0002"]
            resumed = run(driver, base / "restart", *resume)[-1]
            check_weight(resumed, eos == "helmholtz")
            if eos == "ideal":
                control = run(driver, base / "anonymous", *start, "--hydro.species=4")[-1]
                with h5py.File(saved, "r") as local, h5py.File(control, "r") as anonymous:
                    for field in ("rho", "eg", "s_x", "species"):
                        np.testing.assert_array_equal(local[field][:], anonymous[field][:],
                                                      err_msg=field)
            else:
                run(driver, base / "fixed_restart", *resume, *fixed, reject="helmholtz_abar")
                if problem == "sod":
                    control = run(driver, base / "fixed", *start, COMPOSITION, *fixed)[-1]
                    with h5py.File(saved, "r") as local, h5py.File(control, "r") as constant:
                        if np.allclose(local["eg"][0], constant["eg"][0]):
                            raise AssertionError("Local composition did not change Helmholtz energy")


SAHA = ["--hydro.sahaMixture=local", "--hydro.densityUnit=1e-4", "--hydro.velocityUnit=1.25e6"]


def check_saha(driver, root):
    from check_species_hpx import check_mixture

    common = ["--run.problem=sod", "--hydro.eos=helmholtz", "--hydro.integrator=rk",
              "--output.interval=0", "--checkpoint.interval=1"]
    single = [*common, "--run.finalTime=.00001", "--hydro.composition=He-4"]
    fixed = run(driver, root / "fixed", *single, "--hydro.sahaMixture=1:4:2", *SAHA[1:])[-1]
    local = run(driver, root / "local", *single, *SAHA)[-1]
    with h5py.File(local, "r") as a, h5py.File(fixed, "r") as b:
        for field in ("rho", "s_x", "s_y", "eg", "species", "species_modes"):
            np.testing.assert_array_equal(a[field][:], b[field][:], err_msg=field)
    with h5py.File(local.with_suffix("").with_suffix(".silo"), "r") as silo:
        mu = quadvar(silo)
        if not np.all((4 / 3 < mu) & (mu < 4)) or np.ptp(mu) < 1e-6:
            raise AssertionError("Expected partially ionized helium at two different temperatures")

    mixed = ["--hydro.composition=H,He,H2,HD", "--grid.cellsPerAxis=28",
             "--amr.blockSize=4", "--amr.layout=octree", "--amr.levels=1", "--amr.subcycle=true"]
    start = [*common, *mixed, "--run.finalTime=.00001"]
    saved = run(driver, root / "mixed", *start, *SAHA)[-1]
    full = run(driver, root / "stripped", *start, *SAHA[1:])[-1]
    resume = [*common, *mixed, "--run.finalTime=.00002"]
    run(driver, root / "no_saha", *resume, *SAHA[1:], f"--checkpoint.restart={saved}",
        reject="helmholtz_abar")
    run(driver, root / "from_stripped", *resume, *SAHA, f"--checkpoint.restart={full}",
        reject="helmholtz_abar")
    restarted = run(driver, root / "continued", *resume, *SAHA, f"--checkpoint.restart={saved}")[-1]
    for checkpoint in (saved, restarted):
        snapshot = checkpoint.with_suffix("").with_suffix(".silo")
        with h5py.File(checkpoint, "r") as state, h5py.File(snapshot, "r") as silo:
            assert state.attrs["helmholtz_abar"] == -1 and state.attrs["helmholtz_zbar"] == 0
            patches = check_mixture(state, [1 / 4, 1 / 32, 1 / 32, 1 / 4])
            partial = state["species"][:]
            rho = state["rho"][0]
            if not np.any((partial > 1e-10 * rho).sum(axis=0) > 1):
                raise AssertionError("No mixed cells in Saha run")
            mu = np.concatenate([quadvar(silo[f"patch{i}"]) for i in range(len(patches))])
            # A molecule contributes all its nuclei, independently of free charge.
            ions = np.array([1 / 1.008, 1 / 4.0026, 1 / 1.008, 2 / (1.008 + pc.DEUTERIUM_RELATIVE_MASS)])
            neutral = rho / (ions @ partial)
            stripped = rho / ((ions * [2, 3, 2, 2]) @ partial)
            if not np.all((stripped < mu) & (mu < neutral)):
                raise AssertionError(f"Invalid equilibrium molecular weight in {snapshot}")


def check_hydrogen(driver, root):
    base = ["--run.problem=sod", "--hydro.eos=helmholtz", "--hydro.integrator=rk",
            "--hydro.densityUnit=1e-4", "--hydro.velocityUnit=4e5", "--hydro.sahaH2=true",
            "--output.interval=0", "--checkpoint.interval=1"]
    start = [*base, "--run.finalTime=.00001"]
    fixed = run(driver, root / "hydrogen_fixed", *start, "--hydro.sahaMixture=1:1.008:1")[-1]
    local = run(driver, root / "hydrogen_local", *start, "--hydro.sahaMixture=local",
                "--hydro.composition=H2")[-1]
    with h5py.File(fixed, "r") as a, h5py.File(local, "r") as b:
        for field in ("rho", "eg", "s_x", "s_y"):
            np.testing.assert_array_equal(a[field][:], b[field][:], err_msg=field)
    for path in (fixed, local):
        with h5py.File(path.with_suffix("").with_suffix(".silo"), "r") as silo:
            if any(name in silo for name in (*IONS, *HYDRIDES)):
                raise AssertionError("Ion diagnostics present with ionic equilibrium disabled")
            fraction = quadvar(silo, H2)
            if not np.all((fraction > 0.5) & (fraction < 1)) or np.ptp(fraction) < 0.001:
                raise AssertionError("Expected spatially varying, predominantly molecular hydrogen")
            # At these temperatures the free charge is negligible.
            np.testing.assert_allclose(quadvar(silo), 1.008 / (1 - 0.5 * fraction), rtol=1.e-5)

    mesh = [*base, "--amr.layout=octree", "--amr.levels=1", "--amr.blockSize=4",
            "--grid.cellsPerAxis=28", "--amr.subcycle=true", "--hydro.sahaMixture=local",
            "--hydro.composition=H,He,H2,HD"]
    first = run(driver, root / "h2_amr", *mesh, "--run.finalTime=.00001")[-1]
    last = run(driver, root / "h2_restart", *mesh, "--run.finalTime=.00002",
               f"--checkpoint.restart={first}")[-1]
    with h5py.File(last, "r") as state, h5py.File(last.with_suffix("").with_suffix(".silo"), "r") as silo:
        if H2 not in silo:
            raise AssertionError("Missing AMR H2 multivar")
        fraction = np.concatenate([quadvar(silo[f"patch{i}"], H2) for i in range(len(state["patches"]))])
        hydrogen = state["species"][:][[0, 2, 3]].sum(axis=0)
        if not np.all((fraction >= 0) & (fraction <= 1)) or fraction.max() < 0.5:
            raise AssertionError("Invalid AMR molecular hydrogen fractions")
        if not np.any(hydrogen == 0):
            raise AssertionError("Expected at least one pure helium cell")
        np.testing.assert_array_equal(fraction[hydrogen == 0], 0.)


def check_deuterium(driver, root):
    base = ["--run.problem=sod", "--hydro.eos=helmholtz", "--hydro.integrator=rk",
            "--hydro.densityUnit=1e-4", "--hydro.velocityUnit=3e5", "--hydro.sahaH2=true",
            "--hydro.sahaDeuterium=true", "--output.interval=0", "--checkpoint.interval=1"]
    start = [*base, "--run.finalTime=.00001"]
    h, d = 1.008, pc.DEUTERIUM_RELATIVE_MASS
    fixed = run(driver, root / "hd_fixed", *start,
                f"--hydro.sahaMixture={h/(h+d)}:{h}:1,{d/(h+d)}:{d}:1")[-1]
    local = run(driver, root / "hd_local", *start, "--hydro.sahaMixture=local",
                "--hydro.composition=HD")[-1]
    with h5py.File(fixed, "r") as a, h5py.File(local, "r") as b:
        for field in ("rho", "eg", "s_x", "s_y"):
            np.testing.assert_allclose(a[field][:], b[field][:], rtol=1.e-10, atol=1.e-12, err_msg=field)
    for path in (fixed, local):
        with h5py.File(path.with_suffix("").with_suffix(".silo"), "r") as silo:
            h2, hd, d2 = (quadvar(silo, name) for name in (H2, HD, D2))
            if not np.all((h2 > 0.1) & (hd > 0.3) & (d2 > 0.1)):
                raise AssertionError("All three molecules should be present in cool HD gas")
            mu = (h + d) / (2 - h2 - hd - d2)
            np.testing.assert_allclose(quadvar(silo), mu, rtol=1.e-5)

    mesh = [*base, "--amr.layout=octree", "--amr.levels=1", "--amr.blockSize=4",
            "--grid.cellsPerAxis=28", "--amr.subcycle=true", "--hydro.sahaMixture=local",
            "--hydro.composition=H2,D2,HD,He"]
    first = run(driver, root / "hd_amr", *mesh, "--run.finalTime=.00001")[-1]
    last = run(driver, root / "hd_restart", *mesh, "--run.finalTime=.00002",
               f"--checkpoint.restart={first}")[-1]
    with h5py.File(last, "r") as state, h5py.File(last.with_suffix("").with_suffix(".silo"), "r") as silo:
        assert state.attrs["helmholtz_zbar"] == -4
        def field(name):
            if name not in silo:
                raise AssertionError(f"Missing AMR {name}")
            return np.concatenate([quadvar(silo[f"patch{i}"], name) for i in range(len(state["patches"]))])

        h2, hd, d2 = (field(name) for name in (H2, HD, D2))
        species = state["species"][:]
        nh = species[0] / h + species[2] / (h + d)
        nd = species[1] / d + species[2] / (h + d)
        if not np.all((h2 >= 0) & (hd >= 0) & (d2 >= 0) & (h2 + hd + d2 <= 1 + 1.e-12)):
            raise AssertionError("Invalid isotope fractions")
        for total, bound in ((nh, h2 + hd / 2), (nd, d2 + hd / 2)):
            if not np.all((nh + nd) * bound <= total + 1.e-12):
                raise AssertionError("Molecules exceed the local isotope inventory")
            if not np.any(total == 0):
                raise AssertionError("Missing isotope-free cell")
            np.testing.assert_array_equal(bound[total == 0], 0.)
        if hd.max() < 0.3 or d2.max() < 0.5:
            raise AssertionError("Missing deuterated molecules on AMR restart")


def check_ions(driver, root):
    base = ["--run.problem=sod", "--hydro.eos=helmholtz", "--hydro.integrator=rk",
            "--hydro.densityUnit=1e-4", "--hydro.velocityUnit=7e5", "--hydro.sahaH2=true",
            "--hydro.sahaHydrogenIons=true", "--output.interval=0", "--checkpoint.interval=1"]
    start = [*base, "--run.finalTime=.00001"]
    fixed = run(driver, root / "ions_fixed", *start, "--hydro.sahaMixture=1:1.008:1")[-1]
    local = run(driver, root / "ions_local", *start, "--hydro.sahaMixture=local",
                "--hydro.composition=H3+")[-1]
    with h5py.File(fixed.with_suffix("").with_suffix(".silo"), "r") as a, \
            h5py.File(local.with_suffix("").with_suffix(".silo"), "r") as b:
        for name in (*IONS, FIELD, H2):
            values = quadvar(a, name)
            np.testing.assert_allclose(quadvar(b, name), values, rtol=1.e-8, equal_nan=False)
            if not (np.all(values > 0) and np.ptp(values) > 0):
                raise AssertionError(f"Expected varying {name} in pure hydrogen")

    mesh = [*base, "--amr.layout=octree", "--amr.levels=1", "--amr.blockSize=4",
            "--grid.cellsPerAxis=28", "--amr.subcycle=true", "--hydro.sahaMixture=local",
            "--hydro.sahaDeuterium=true", "--hydro.composition=H-,D2,H2+,HD"]
    first = run(driver, root / "ions_amr", *mesh, "--run.finalTime=.00001")[-1]
    last = run(driver, root / "ions_restart", *mesh, "--run.finalTime=.00002",
               f"--checkpoint.restart={first}")[-1]
    with h5py.File(last, "r") as state, h5py.File(last.with_suffix("").with_suffix(".silo"), "r") as silo:
        assert state.attrs["helmholtz_zbar"] == -6
        def field(name):
            if name not in silo:
                raise AssertionError(f"Missing AMR {name}")
            return np.concatenate([quadvar(silo[f"patch{i}"], name) for i in range(len(state["patches"]))])

        s = state["species"][:]
        h, d = 1.008, pc.DEUTERIUM_RELATIVE_MASS
        nh = (s[0] + s[2]) / h + s[3] / (h + d)
        nd = s[1] / d + s[3] / (h + d)
        bound = field(H2) + 0.5 * field(HD)
        if not np.any(nh == 0):
            raise AssertionError("Missing pure deuterium cell")
        for name in IONS:
            values = field(name)
            if not (np.all(values >= 0) and np.any(values > 0)):
                raise AssertionError(f"Invalid {name} on AMR restart")
            np.testing.assert_array_equal(values[nh == 0], 0.)
            bound += values
        if not np.all((nh + nd) * bound <= nh + 1.e-12):
            raise AssertionError("Ion and molecular fractions exceed local H inventory")


def check_deuterium_ions(driver, root):
    base = ["--run.problem=sod", "--hydro.eos=helmholtz", "--hydro.integrator=rk",
            "--hydro.densityUnit=1e-4", "--hydro.velocityUnit=7e5", "--hydro.sahaH2=true",
            "--hydro.sahaDeuterium=true", "--hydro.sahaHydrogenIons=true",
            "--hydro.sahaDeuteriumIons=true", "--output.interval=0", "--checkpoint.interval=1"]
    start = [*base, "--run.finalTime=.00001"]
    h, d = 1.008, pc.DEUTERIUM_RELATIVE_MASS
    fixed = run(driver, root / "dions_fixed", *start,
                f"--hydro.sahaMixture={h/(h+d)}:{h}:1,{d/(h+d)}:{d}:1")[-1]
    local = run(driver, root / "dions_local", *start, "--hydro.sahaMixture=local",
                "--hydro.composition=HD+")[-1]
    with h5py.File(fixed.with_suffix("").with_suffix(".silo"), "r") as a, \
            h5py.File(local.with_suffix("").with_suffix(".silo"), "r") as b:
        for name in (*D_IONS, *IONS, FIELD, H2, HD, D2):
            values = quadvar(a, name)
            np.testing.assert_allclose(quadvar(b, name), values, rtol=1.e-8, equal_nan=False)
            if not (np.all(values > 0) and np.ptp(values) > 0):
                raise AssertionError(f"Expected varying {name} in an H and D mixture")

    mesh = [*base, "--amr.layout=octree", "--amr.levels=1", "--amr.blockSize=4",
            "--grid.cellsPerAxis=28", "--amr.subcycle=true", "--hydro.sahaMixture=local",
            "--hydro.composition=H-,D2+,H2D+,HD2+"]
    first = run(driver, root / "dions_amr", *mesh, "--run.finalTime=.00001")[-1]
    last = run(driver, root / "dions_restart", *mesh, "--run.finalTime=.00002",
               f"--checkpoint.restart={first}")[-1]
    with h5py.File(last, "r") as state, h5py.File(last.with_suffix("").with_suffix(".silo"), "r") as silo:
        assert state.attrs["helmholtz_zbar"] == -7
        def field(name):
            if name not in silo:
                raise AssertionError(f"Missing AMR {name}")
            return np.concatenate([quadvar(silo[f"patch{i}"], name) for i in range(len(state["patches"]))])

        s = state["species"][:]
        nh = s[0] / h + 2 * s[2] / (2 * h + d) + s[3] / (h + 2 * d)
        nd = s[1] / d + s[2] / (2 * h + d) + 2 * s[3] / (h + 2 * d)
        dm, hd, dd, hhd, hdd, ddd = (field(name) for name in D_IONS)
        for values in (dm, hd, dd, hhd, hdd, ddd):
            if not (np.all(values >= 0) and np.any(values > 0)):
                raise AssertionError("Missing deuterated ions on restart")
        shared = (field(HD) + hd) / 2
        bound_h = field(H2) + sum(field(name) for name in IONS) + shared + (2 * hhd + hdd) / 3
        bound_d = field(D2) + dm + dd + ddd + shared + (hhd + 2 * hdd) / 3
        for total, bound in ((nh, bound_h), (nd, bound_d)):
            if not np.all((nh + nd) * bound <= total + 1.e-12) or not np.any(total == 0):
                raise AssertionError("Ion populations inconsistent with local isotope inventories")
            np.testing.assert_array_equal(bound[total == 0], 0.)


def check_hydrides(driver, root, partner, methylene=False):
    if partner == "He":
        flag, mass, charge, fields, tag = "sahaHeliumHydrides", 4.0026, 2, HYDRIDES, -10
    elif partner == "C":
        flag, mass, charge, fields, tag = "sahaCarbonHydrides", 12.011, 6, CARBON, -519
    else:
        flag, mass, charge, fields, tag = "sahaLithiumHydrides", 6.94, 3, LI_HYDRIDES, -13
    labels = f"H,{partner},{partner}H+,{partner}D+"
    base = ["--run.problem=sod", "--hydro.eos=helmholtz", "--hydro.integrator=rk",
            "--hydro.densityUnit=1e-4", "--hydro.velocityUnit=7e5", "--hydro.sahaH2=true",
            "--hydro.sahaDeuterium=true", f"--hydro.{flag}=true",
            "--output.interval=0", "--checkpoint.interval=1"]
    if methylene:
        assert partner == "C"
        base.append("--hydro.sahaMethylene=true")
        labels = "H,C,CHD+,CD2+"
        tag -= 1024
        root = root / "methylene"
        root.mkdir()
    start = [*base, "--run.finalTime=.00001"]
    h, d = 1.008, pc.DEUTERIUM_RELATIVE_MASS
    x, y = 0.5 * h / (h + mass), 0.5 * d / (d + mass)
    fixed = run(driver, root / f"{partner}_fixed", *start,
                f"--hydro.sahaMixture={x}:{h}:1,{y}:{d}:1,{1-x-y}:{mass}:{charge}")[-1]
    local = run(driver, root / f"{partner}_local", *start, "--hydro.sahaMixture=local",
                "--hydro.composition={{0.5,%sH+},{0.5,%sD+}}" % (partner, partner))[-1]
    with h5py.File(fixed.with_suffix("").with_suffix(".silo"), "r") as a, \
            h5py.File(local.with_suffix("").with_suffix(".silo"), "r") as b:
        for name in (*fields, *(METHYLENE if methylene else ()), FIELD, H2, HD, D2):
            values = quadvar(a, name)
            np.testing.assert_allclose(quadvar(b, name), values, rtol=1.e-8, equal_nan=False)
            if not (np.all(values > 0) and np.ptp(values) > 0):
                raise AssertionError(f"Expected varying {name} in the {partner} mixture")

    mesh = [*base, "--amr.layout=octree", "--amr.levels=1", "--amr.blockSize=4",
            "--grid.cellsPerAxis=28", "--amr.subcycle=true", "--hydro.sahaMixture=local",
            "--hydro.sahaHydrogenIons=true", "--hydro.sahaDeuteriumIons=true",
            f"--hydro.composition={labels}"]
    first = run(driver, root / f"{partner}_amr", *mesh, "--run.finalTime=.00001")[-1]
    last = run(driver, root / f"{partner}_restart", *mesh, "--run.finalTime=.00002",
               f"--checkpoint.restart={first}")[-1]
    with h5py.File(last, "r") as state, h5py.File(last.with_suffix("").with_suffix(".silo"), "r") as silo:
        assert state.attrs["helmholtz_zbar"] == tag
        assert state["species_composition"][:].tobytes() == labels.encode("ascii")

        def field(name):
            if name not in silo:
                raise AssertionError(f"Missing AMR {name}")
            return np.concatenate([quadvar(silo[f"patch{i}"], name) for i in range(len(state["patches"]))])

        s = state["species"][:]
        if methylene:
            mixed, heavy = s[2] / (mass + h + d), s[3] / (mass + 2*d)
            nh, nd = s[0] / h + mixed, mixed + 2*heavy
            available = s[1] / mass + mixed + heavy
        else:
            nh = s[0] / h + s[2] / (mass + h)
            nd = s[3] / (mass + d)
            available = s[1] / mass + s[2] / (mass + h) + nd
        used_h, used_d = np.zeros_like(nh), np.zeros_like(nd)
        for name, isotope, used in zip(fields, (nh, nd) * 2, (used_h, used_d) * 2):
            values = field(name)
            if not (np.all(values >= 0) and np.any(values > 0)):
                raise AssertionError(f"Missing {name} on restart")
            np.testing.assert_array_equal(values[(isotope == 0) | (available == 0)], 0.)
            used += values * (available if partner == "C" else nh + nd)
        used_partner = used_h + used_d
        if methylene:
            for name, (p, q) in zip(METHYLENE, ((2, 0), (1, 1), (0, 2)) * 2):
                values = field(name)
                if not (np.all(values >= 0) and np.any(values > 0)):
                    raise AssertionError(f"Missing {name} on restart")
                mask = (available == 0) | ((p > 0) & (nh == 0)) | ((q > 0) & (nd == 0))
                np.testing.assert_array_equal(values[mask], 0.)
                number = values * available
                used_partner += number
                used_h += p * number
                used_d += q * number
        if np.any(used_h > nh + 1.e-12) or np.any(used_d > nd + 1.e-12):
            raise AssertionError("Hydrides exceed local isotope inventory")
        if np.any(used_partner > available + 1.e-12):
            raise AssertionError(f"Hydrides exceed local {partner} inventory")


def check_oxygen(driver, root):
    base = ["--run.problem=sod", "--hydro.eos=helmholtz", "--hydro.integrator=rk",
            "--hydro.densityUnit=1e-4", "--hydro.velocityUnit=2e5", "--hydro.sahaH2=true",
            "--hydro.sahaDeuterium=true", "--hydro.sahaOxygenMolecules=true",
            "--output.interval=0", "--checkpoint.interval=1"]
    start = [*base, "--run.finalTime=.00001"]
    h, c, o = 1.008, 12.011, 15.999
    x, y = h / (2*h + o), 0.5*c / (c + o)
    fixed = run(driver, root / "oxygen_fixed", *start,
                f"--hydro.sahaMixture={x}:{h}:1,{y}:{c}:6,{1-x-y}:{o}:8")[-1]
    local = run(driver, root / "oxygen_local", *start, "--hydro.sahaMixture=local",
                "--hydro.composition={{0.5,CO},{0.5,H2O}}")[-1]
    with h5py.File(fixed.with_suffix("").with_suffix(".silo"), "r") as a, \
            h5py.File(local.with_suffix("").with_suffix(".silo"), "r") as b:
        for name in (*OXYGEN, FIELD, H2):
            values = quadvar(a, name)
            np.testing.assert_allclose(quadvar(b, name), values, rtol=1.e-8, equal_nan=False)
            if not (np.all(values > 0) and np.ptp(values) > 0):
                raise AssertionError(f"Expected varying {name} in the C/O/H mixture")

    labels = "CO,OH,H2O,He"
    mesh = [*base, "--amr.layout=octree", "--amr.levels=1", "--amr.blockSize=4",
            "--grid.cellsPerAxis=28", "--amr.subcycle=true", "--hydro.sahaMixture=local",
            f"--hydro.composition={labels}"]
    first = run(driver, root / "oxygen_amr", *mesh, "--run.finalTime=.00001")[-1]
    last = run(driver, root / "oxygen_restart", *mesh, "--run.finalTime=.00002",
               f"--checkpoint.restart={first}")[-1]
    with h5py.File(last, "r") as state, h5py.File(last.with_suffix("").with_suffix(".silo"), "r") as silo:
        assert state.attrs["helmholtz_zbar"] == -20
        assert state["species_composition"][:].tobytes() == labels.encode("ascii")

        def field(name):
            if name not in silo:
                raise AssertionError(f"Missing AMR {name}")
            return np.concatenate([quadvar(silo[f"patch{i}"], name) for i in range(len(state["patches"]))])

        s = state["species"][:]
        nc = s[0] / (c + o)
        nh = s[1] / (h + o) + 2*s[2] / (2*h + o)
        no = nc + s[1] / (h + o) + s[2] / (2*h + o)
        co, oh, water = (field(name) for name in OXYGEN)
        for values, available in ((co, nc), (oh, nh), (water, nh)):
            if not (np.all(values >= 0) and np.any(values > 0)):
                raise AssertionError("Missing oxygen molecule on restart")
            np.testing.assert_array_equal(values[(available == 0) | (no == 0)], 0.)
        if np.any(co + oh + water > 1 + 1.e-12) or np.any(co*no > nc + 1.e-12):
            raise AssertionError("Molecules exceed local oxygen or carbon inventory")
        if np.any(no*(oh + 2*water) + nh*field(H2) > nh + 1.e-12):
            raise AssertionError("Molecules exceed local hydrogen inventory")


def check_deuterated_oxygen(driver, root, ions=False, heavy_ions=False):
    base = ["--run.problem=sod", "--hydro.eos=helmholtz", "--hydro.integrator=rk",
            "--hydro.densityUnit=1e-4", "--hydro.velocityUnit=2e5", "--hydro.sahaH2=true",
            "--hydro.sahaDeuterium=true", "--hydro.sahaOxygenMolecules=true",
            "--hydro.sahaDeuteratedOxygen=true", "--output.interval=0", "--checkpoint.interval=1"]
    if ions:
        base.append("--hydro.sahaOxygenIons=true")
        if heavy_ions:
            base.append("--hydro.sahaDeuteratedOxygenIons=true")
        root = root / ("heavy_ions" if heavy_ions else "oxygen_ions")
        root.mkdir()
    start = [*base, "--run.finalTime=.00001"]
    h, d, o, c = 1.008, pc.DEUTERIUM_RELATIVE_MASS, 15.999, 12.011
    mass = h + d + o
    fixed = run(driver, root / "hdo_fixed", *start,
                f"--hydro.sahaMixture={h/mass}:{h}:1,{d/mass}:{d}:1,{o/mass}:{o}:8")[-1]
    local = run(driver, root / "hdo_local", *start, "--hydro.sahaMixture=local",
                "--hydro.composition=HDO")[-1]
    with h5py.File(fixed.with_suffix("").with_suffix(".silo"), "r") as a, \
            h5py.File(local.with_suffix("").with_suffix(".silo"), "r") as b:
        if any(name in b for name in FORMYL):
            raise AssertionError("Formyl ions unexpectedly enabled")
        if not ions and any(name in b for name in OXYGEN_IONS):
            raise AssertionError("Oxygen ions unexpectedly enabled")
        extra = OXYGEN_IONS[1:] if ions else ()
        if heavy_ions:
            extra += D_OXYGEN_IONS
        elif any(name in b for name in D_OXYGEN_IONS):
            raise AssertionError("Unexpected deuterated oxygen ion")
        for name in (*D_OXYGEN, *OXYGEN[1:], *extra, FIELD, H2, HD, D2):
            values = quadvar(a, name)
            np.testing.assert_allclose(quadvar(b, name), values, rtol=1.e-8, equal_nan=False)
            if not (np.all(values > 0) and np.ptp(values) > 0):
                raise AssertionError(f"Expected varying {name} in the HDO mixture")

    labels = "CO+,OD,HDO,D2O" if ions else "CO,OD,HDO,D2O"
    if heavy_ions:
        labels = "CO+,OD+,HDO+,D2O+"
    mesh = [*base, "--amr.layout=octree", "--amr.levels=1", "--amr.blockSize=4",
            "--grid.cellsPerAxis=28", "--amr.subcycle=true", "--hydro.sahaMixture=local",
            f"--hydro.composition={labels}"]
    first = run(driver, root / "hdo_amr", *mesh, "--run.finalTime=.00001")[-1]
    last = run(driver, root / "hdo_restart", *mesh, "--run.finalTime=.00002",
               f"--checkpoint.restart={first}")[-1]
    with h5py.File(last, "r") as state, h5py.File(last.with_suffix("").with_suffix(".silo"), "r") as silo:
        assert state.attrs["helmholtz_zbar"] == (-132 if heavy_ions else -68 if ions else -36)
        assert state["species_composition"][:].tobytes() == labels.encode("ascii")

        def field(name):
            if name not in silo:
                raise AssertionError(f"Missing AMR {name}")
            return np.concatenate([quadvar(silo[f"patch{i}"], name) for i in range(len(state["patches"]))])

        s = state["species"][:]
        nc = s[0] / (c + o)
        nh = s[2] / mass
        nd = s[1] / (d + o) + nh + 2 * s[3] / (2*d + o)
        no = nc + s[1] / (d + o) + nh + s[3] / (2*d + o)
        co, oh, water = (field(name) for name in OXYGEN)
        od, hdo, heavy = (field(name) for name in D_OXYGEN)
        hydronium = 0.
        if ions:
            cp, op, wp, hydronium = (field(name) for name in OXYGEN_IONS)
            for values, available in ((cp, nc), (op, nh), (wp, nh), (hydronium, nh)):
                if not (np.all(values >= 0) and np.any(values > 0)):
                    raise AssertionError("Missing oxygen ion on restart")
                np.testing.assert_array_equal(values[available == 0], 0.)
            co, oh, water = co + cp, oh + op, water + wp
        for values, available in ((od, nd), (hdo, np.minimum(nh, nd)), (heavy, nd)):
            if not (np.all(values >= 0) and np.any(values > 0)):
                raise AssertionError("Missing deuterated oxygen molecule on restart")
            np.testing.assert_array_equal(values[available == 0], 0.)
        h2do = hd2o = d3o = 0.
        if heavy_ions:
            odp, hdop, d2op, h2do, hd2o, d3o = (field(name) for name in D_OXYGEN_IONS)
            for values in (odp, hdop, d2op, h2do, hd2o, d3o):
                if not (np.all(values >= 0) and np.any(values > 0)):
                    raise AssertionError("Missing deuterated oxygen ion on restart")
                np.testing.assert_array_equal(values[nd == 0], 0.)
            for values in (hdop, h2do, hd2o):
                np.testing.assert_array_equal(values[nh == 0], 0.)
            od, hdo, heavy = od + odp, hdo + hdop, heavy + d2op
        bound_o = co + oh + water + od + hdo + heavy + hydronium + h2do + hd2o + d3o
        if np.any(bound_o > 1 + 1.e-12) or np.any(co*no > nc + 1.e-12):
            raise AssertionError("Molecules exceed local oxygen or carbon inventory")
        used_h = (nh + nd) * (field(H2) + field(HD)/2) + no * (oh + 2*water + hdo + 3*hydronium)
        used_d = (nh + nd) * (field(D2) + field(HD)/2) + no * (od + 2*heavy + hdo)
        used_h += no * (2*h2do + hd2o)
        used_d += no * (h2do + 2*hd2o + 3*d3o)
        if np.any(used_h > nh + 1.e-12) or np.any(used_d > nd + 1.e-12):
            raise AssertionError("Molecules exceed local H or D inventory")


def check_formyl(driver, root, iso=False):
    base = ["--run.problem=sod", "--hydro.eos=helmholtz", "--hydro.integrator=rk",
            "--hydro.densityUnit=1e-4", "--hydro.velocityUnit=2e5", "--hydro.sahaH2=true",
            "--hydro.sahaDeuterium=true", "--hydro.sahaOxygenMolecules=true",
            "--hydro.sahaFormylIons=true", "--output.interval=0", "--checkpoint.interval=1"]
    tag = "isoformyl" if iso else "formyl"
    light, heavy = ("HOC+", "DOC+") if iso else ("HCO+", "DCO+")
    extra = ISOFORMYL if iso else ()
    if iso:
        base.append("--hydro.sahaIsoformylIons=true")
    start = [*base, "--run.finalTime=.00001"]
    h, d, c, o = 1.008, pc.DEUTERIUM_RELATIVE_MASS, 12.011, 15.999
    # A single local species with equal numbers of both formyl ions.
    mh, md = h + c + o, d + c + o
    m = mh + md
    fixed = run(driver, root / f"{tag}_fixed", *start,
                f"--hydro.sahaMixture={h/m}:{h}:1,{d/m}:{d}:1,{2*c/m}:{c}:6,{2*o/m}:{o}:8")[-1]
    labels = "{{" + f"{mh/m},{light}" + "},{" + f"{md/m},{heavy}" + "}}"
    local = run(driver, root / f"{tag}_local", *start, "--hydro.sahaMixture=local",
                f"--hydro.composition={labels}")[-1]
    with h5py.File(fixed.with_suffix("").with_suffix(".silo"), "r") as a, \
            h5py.File(local.with_suffix("").with_suffix(".silo"), "r") as b:
        if any(name in b for name in CARBON):
            raise AssertionError("Carbon hydrides unexpectedly enabled")
        if not iso and any(name in b for name in ISOFORMYL):
            raise AssertionError("Isoformyl ions unexpectedly enabled")
        for name in (*FORMYL, *extra, *OXYGEN, FIELD, H2, HD, D2):
            values = quadvar(a, name)
            np.testing.assert_allclose(quadvar(b, name), values, rtol=1.e-8, equal_nan=False)
            if not (np.all(values > 0) and np.ptp(values) > 0):
                raise AssertionError(f"Expected varying {name} for mixed formyl ions")

    labels = f"{light},{heavy},HDO,CO"
    mesh = [*base, "--amr.layout=octree", "--amr.levels=1", "--amr.blockSize=4",
            "--grid.cellsPerAxis=28", "--amr.subcycle=true", "--hydro.sahaMixture=local",
            f"--hydro.composition={labels}"]
    first = run(driver, root / f"{tag}_amr", *mesh, "--run.finalTime=.00001")[-1]
    last = run(driver, root / f"{tag}_restart", *mesh, "--run.finalTime=.00002",
               f"--checkpoint.restart={first}")[-1]
    with h5py.File(last, "r") as state, h5py.File(last.with_suffix("").with_suffix(".silo"), "r") as silo:
        assert state.attrs["helmholtz_zbar"] == (-404 if iso else -148)
        assert state["species_composition"][:].tobytes() == labels.encode("ascii")

        def field(name):
            if name not in silo:
                raise AssertionError(f"Missing AMR {name}")
            return np.concatenate([quadvar(silo[f"patch{i}"], name) for i in range(len(state["patches"]))])

        s = state["species"][:]
        water = s[2] / (h + d + o)
        nh, nd = s[0] / mh + water, s[1] / md + water
        nc = s[0] / mh + s[1] / md + s[3] / (c + o)
        no = nc + water

        def formyl_total(index, isotope):
            total = 0
            groups = (FORMYL, ISOFORMYL) if iso else (FORMYL,)
            for names in groups:
                values = field(names[index])
                if not (np.all(values >= 0) and np.any(values > 0)):
                    raise AssertionError(f"Missing {names[index]} on restart")
                np.testing.assert_array_equal(values[(isotope == 0) | (nc == 0)], 0.)
                total = total + values
            return total

        fh, fd = formyl_total(0, nh), formyl_total(1, nd)
        co, oh, h2o = (field(name) for name in OXYGEN)
        if np.any(co + fh + fd + oh + h2o > 1 + 1.e-12) or np.any(no * (co + fh + fd) > nc + 1.e-12):
            raise AssertionError("Formyl chemistry exceeds C or O inventory")
        used_h = (nh + nd) * (field(H2) + field(HD)/2) + no * (fh + oh + 2*h2o)
        used_d = (nh + nd) * (field(D2) + field(HD)/2) + no * fd
        if np.any(used_h > nh + 1.e-12) or np.any(used_d > nd + 1.e-12):
            raise AssertionError("Formyl chemistry exceeds H or D inventory")


def check_distributed(args, root, mode):
    from check_hpx_patches import traffic
    from check_species_hpx import checkpoints, compare, hpx_command
    from check_species_hpx import run as run_hpx

    cases = (("H2", [9 / 16]), ("H,He,H2,HD", [1 / 4, 1 / 32, 1 / 32, 1 / 4]))
    if mode == "hydrides":
        # Two hydride stripes around pure helium, each occupying a third of the box.
        cases = (("HeH+,He,HeD+", [25 / 96, 1 / 24, 25 / 96]),)
    if mode == "methylene":
        cases = (("CH2,CHD+,CD2+", [25 / 96, 1 / 24, 25 / 96]),)
    if mode == "carbon":
        cases = (("CH,CO,CD+", [25 / 96, 1 / 24, 25 / 96]),)
    if mode == "lithium":
        cases = (("LiH,He,LiD+", [25 / 96, 1 / 24, 25 / 96]),)
    if mode == "oxygen":
        cases = (("CO,OH,H2O", [25 / 96, 1 / 24, 25 / 96]),)
    if mode == "oxygen_ions":
        cases = (("CO+,H2O+,H3O+", [25 / 96, 1 / 24, 25 / 96]),)
    if mode == "formyl":
        cases = (("HCO+,CO,DCO+", [25 / 96, 1 / 24, 25 / 96]),)
    if mode == "isoformyl":
        cases = (("HOC+,CO,DOC+", [25 / 96, 1 / 24, 25 / 96]),)
    if mode == "heavy_ions":
        cases = (("H2DO+,HD2O+,D3O+", [25 / 96, 1 / 24, 25 / 96]),)
    if mode == "hdo":
        cases = (("OD,HDO,D2O", [25 / 96, 1 / 24, 25 / 96]),)
    for labels, masses in cases:
        options = ["--run.problem=sod", "--hydro.eos=helmholtz", "--hydro.integrator=rk",
                   f"--hydro.composition={labels}", "--grid.cellsPerAxis=28", "--amr.blockSize=4",
                   "--amr.layout=octree", "--amr.levels=1", "--amr.subcycle=true",
                   "--output.interval=0", "--checkpoint.interval=1"]
        restart = mode == "saha" and len(masses) > 1
        if mode in ("oxygen", "hdo", "oxygen_ions", "heavy_ions", "formyl", "isoformyl", "carbon", "methylene"):
            if mode == "methylene":
                options.append("--hydro.sahaMethylene=true")
            if mode in ("carbon", "methylene"):
                options.append("--hydro.sahaCarbonHydrides=true")
            if mode == "isoformyl":
                options.append("--hydro.sahaIsoformylIons=true")
            if mode in ("formyl", "isoformyl"):
                options.append("--hydro.sahaFormylIons=true")
            if mode == "heavy_ions":
                options.append("--hydro.sahaDeuteratedOxygenIons=true")
            if mode in ("oxygen_ions", "heavy_ions"):
                options.append("--hydro.sahaOxygenIons=true")
            if mode in ("hdo", "heavy_ions"):
                options.append("--hydro.sahaDeuteratedOxygen=true")
            options.extend(["--hydro.sahaMixture=local", "--hydro.sahaH2=true",
                            "--hydro.sahaDeuterium=true", "--hydro.sahaOxygenMolecules=true",
                            "--hydro.densityUnit=1e-4", "--hydro.velocityUnit=2e5"])
        elif mode in ("h2", "hd", "ions", "dions", "hydrides", "lithium"):
            if len(masses) == 1:
                continue
            options.extend(["--hydro.sahaMixture=local", "--hydro.sahaH2=true",
                            "--hydro.densityUnit=1e-4", "--hydro.velocityUnit=4e5"])
            if mode in ("hd", "ions", "dions", "hydrides", "lithium"):
                options.append("--hydro.sahaDeuterium=true")
            if mode in ("ions", "dions", "hydrides", "lithium"):
                options.append("--hydro.sahaHydrogenIons=true")
            if mode == "lithium":
                options.append("--hydro.sahaLithiumHydrides=true")
            if mode in ("hydrides", "lithium"):
                options.append("--hydro.sahaHeliumHydrides=true")
            if mode in ("dions", "hydrides", "lithium"):
                options.append("--hydro.sahaDeuteriumIons=true")
        elif mode == "saha":
            options.extend(SAHA)
        if restart:
            # Keep both coarse and fine leaves across the restart. Retagging
            # the advancing fronts can refine this entire small domain.
            options.extend(["--amr.regridInterval=0", "--run.finalTime=.005"])
        else:
            options.append("--run.finalTime=.0001")
        tag = f"{mode}_{len(masses)}"
        serial = run(args.driver, root / f"serial_{tag}", "--amr.parallel=false", *options)
        if restart:
            if len(serial) < 2:
                raise AssertionError("Missing intermediate Saha checkpoint")
            options.append(f"--checkpoint.restart={serial[0]}")
        parallel = root / f"parallel_{tag}"
        output = run_hpx([*hpx_command(args), "--hpx:use-process-mask", "--amr.parallel=true",
                          "--amr.distributed=true", *options], parallel)
        counters = traffic(output, args.localities, "helmholtz")
        files = checkpoints(parallel)
        with h5py.File(serial[-1], "r") as state:
            if state["species_composition"][:].tobytes() != labels.encode("ascii"):
                raise AssertionError(f"Unexpected species identities in {serial[-1]}")
        compare(serial[-1], files[max(files)], masses, cuda=False, idle=False)
        print(f"{tag} {labels} matched on {args.localities} HPX localities, "
              f"halo_bytes={counters['halo_bytes']} halo_buffers={counters['halo_buffers']}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("driver", type=Path)
    parser.add_argument("--launcher", type=shlex.split, help="also compare two HPX localities")
    parser.set_defaults(localities=2, distributed_threads=1)
    args = parser.parse_args()
    args.driver = args.driver.resolve()
    with tempfile.TemporaryDirectory(prefix="octoII_mu_") as temp:
        root = Path(temp).resolve()
        check(args.driver, root)
        check_saha(args.driver, root)
        check_hydrogen(args.driver, root)
        check_deuterium(args.driver, root)
        check_ions(args.driver, root)
        check_deuterium_ions(args.driver, root)
        for partner in ("He", "Li", "C"):
            check_hydrides(args.driver, root, partner)
        check_hydrides(args.driver, root, "C", methylene=True)
        check_oxygen(args.driver, root)
        check_deuterated_oxygen(args.driver, root)
        check_deuterated_oxygen(args.driver, root, ions=True)
        check_deuterated_oxygen(args.driver, root, ions=True, heavy_ions=True)
        check_formyl(args.driver, root)
        check_formyl(args.driver, root, iso=True)
        if args.launcher:
            for mode in ("full", "saha", "h2", "hd", "ions", "dions", "hydrides", "lithium",
                         "oxygen", "hdo", "oxygen_ions", "heavy_ions", "formyl", "isoformyl", "carbon", "methylene"):
                check_distributed(args, root, mode)
