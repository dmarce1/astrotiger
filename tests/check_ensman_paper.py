"""Check the Ensman catalog, sphere coupling limits, moving-wall work and hydro fans."""

import csv
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tools import physical_constants as pc


driver = str(Path(sys.argv[1]).resolve())
env = dict(os.environ, APEX_DISABLE="1", OMP_NUM_THREADS="1", OCTOII_CUDA="0")


def require(ok, detail):
    if not ok:
        raise RuntimeError(str(detail))


def close(x, y, tol=2e-10):
    require(math.isclose(x, y, rel_tol=tol, abs_tol=1e-14), (x, y))


def run(name, n, t, silent=False, reject=None, extra=()):
    key = "ensman_" + name
    args = [driver, "--hpx:threads=1", "--hpx:use-process-mask", "--run.problem=" + key,
            "--grid.cellsPerAxis=" + str(n), "--run.finalTime=" + str(t),
            "--output.enabled=" + str(not silent).lower()]
    args.extend(extra)
    path = Path(key + ".csv")
    if path.exists():
        path.unlink()
    p = subprocess.run(args, env=env, capture_output=True, text=True, timeout=90)
    if reject:
        require(p.returncode == 1 and not path.exists() and reject in p.stdout + p.stderr,
                (args, p.stdout, p.stderr))
        return
    require(p.returncode == 0 and path.exists() != silent, (args, p.stdout, p.stderr))
    log = dict(w.split("=", 1) for w in p.stdout.split() if "=" in w)
    require(log["problem"] == key and int(log["steps"]) > 0, log)
    fields = {k: float(v) for k, v in log.items() if k in {
        "energy", "mass", "energy_residual", "mass_residual", "density_l1", "initial_energy",
        "front_r", "shock_exact", "absorption_fraction", "wall_work", "escaped", "inner_radius",
        "injected", "outer_luminosity", "equilibrium_linf", "max_Tgas"}}
    require(all(map(math.isfinite, fields.values())) and fields["energy_residual"] < 1e-8, log)
    if silent:
        return fields
    with path.open() as stream:
        rows = [{k: float(v) for k, v in row.items()} for row in csv.DictReader(stream)]
    require(len(rows) == n and all(math.isfinite(x) for row in rows for x in row.values()), name)
    print(name, fields)
    return fields, rows


def check_adiabatic():
    # At collapse angle pi/4 the radius halves and density grows eightfold.
    time = (math.pi / 4 + .5) / math.sqrt(2)
    log, rows = run("collapse", 128, time)
    close(log["energy"], -.6, 1e-8)
    close(rows[-1]["r_upper"], .5, 1e-8)
    close(rows[-1]["m_enclosed"], 1)
    for row in rows:
        require(row["p"] == 0, row)
        close(row["rho"], 6 / math.pi, 1e-8)
        close(row["v"], -2 * math.sqrt(2) * row["r"], 1e-8)

    for name in ("sedov_uniform", "sedov_wind", "sedov_exp", "sound_sphere",
                 "blowoff_box", "blowoff_sphere"):
        t = .3 if name == "sedov_wind" else .2 if name == "sound_sphere" else .1
        log, rows = run(name, 64, t)
        require(all(min(r["rho"], r["p"]) >= 0 for r in rows), name)
        require(log["mass_residual"] < 1e-10, log)
        if name.startswith("sedov"):
            close(log["energy"], 1 + 2e-8*math.pi)
            if name != "sedov_exp":
                close(log["mass"], 4*math.pi/(3 if name == "sedov_uniform" else 1))
                require(abs(log["front_r"] - log["shock_exact"]) < .09, log)
        if name.startswith("blowoff"):
            require(rows[-1]["rho_initial"] == 0 and rows[32]["rho"] > 0, name)
            close(sum(r["volume"]*r["rho_initial"] for r in rows),
                  .5 if name.endswith("box") else math.pi/6)
        if name == "sound_sphere" or name.endswith("box"):
            require(log["density_l1"] < (1e-6 if name == "sound_sphere" else .06), log)


def check_diffusion():
    # Fig. 7 extremes and both weak coupling settings.
    temperatures = {}
    for kind, k in (("1t", 1.), ("2t_scattering", 0.), ("2t_k7", 1e-7),
                    ("2t_k6", 1e-6), ("2t_absorbing", 1.)):
        log, rows = run("cooling_" + kind, 64, 1.e7)
        close(log["absorption_fraction"], k)
        require(log["injected"] == 0 and log["escaped"] > 0, log)
        close(log["energy"] + log["escaped"], log["initial_energy"], 1e-8)
        if not k:
            require(all(r["Tgas"] == r["Tgas_initial"] for r in rows), kind)
        if kind == "1t":
            require(all(r["Tgas"] == r["Trad"] for r in rows), kind)
        temperatures[kind] = rows[42]
    ordered = [temperatures[k] for k in ("2t_scattering", "2t_k7", "2t_k6", "2t_absorbing")]
    require(all(a["Trad"] < b["Trad"] for a, b in zip(ordered, ordered[1:])), temperatures)
    require(all(a["Tgas"] > b["Tgas"] for a, b in zip(ordered, ordered[1:])), temperatures)
    for kind, t in (("1t", 1.8e10), ("2t", 3.9e10)):
        log, rows = run("heating_" + kind, 297, t)
        close(log["injected"], 1e38*t)
        close(log["outer_luminosity"], 1e38, 1e-6)
        close(rows[0]["r_lower"], 1e6)
        close(rows[-1]["r_upper"], 2e14)
        require(log["equilibrium_linf"] < 1e-6, log)
        # Independent form of Eq. 9 and the Eq. 12 surface flux factor.
        radius = 2.e14
        flux_over_c = 1.e38 / (4 * math.pi * radius**2 * pc.SPEED_OF_LIGHT)
        for row in rows:
            expected = flux_over_c * (math.sqrt(3) + 3 * 1.19e-11 * radius * (radius / row["r"] - 1))
            close(row["E"], expected, 1e-6)
            close(row["E_equilibrium"], expected)
            close(row["Tgas"], row["Trad"], 1e-6)


def check_pistons():
    peak = {}
    for name, velocity, time in (("subcritical_2t", 6e5, 38300.),
                                 ("supercritical_2t", 2e6, 5910.),
                                 ("supercritical_1t", 2e6, 5910.),
                                 ("supercritical_adiabatic", 2e6, 5910.)):
        log, rows = run(name, 96, time)
        close(log["inner_radius"], 8.e11 + velocity*time)
        close(rows[-1]["r_upper"], 8.7e11)
        require(log["wall_work"] > 0 and log["max_Tgas"] > 200, log)
        close(log["initial_energy"] + log["wall_work"], log["energy"] + log["escaped"], 1e-8)
        close(rows[0]["Tgas_initial"], 85 - 75/96)
        close(rows[-1]["Tgas_initial"], 10)
        peak[name] = log["max_Tgas"]
        if name.endswith("_1t"):
            for r in rows:
                close(r["Tgas"], r["Trad"], 5e-8)
        if name.endswith("adiabatic"):
            require(all(r["F"] == r["E"] == 0 for r in rows), name)
    # Fig. 15. The adiabatic piston is hotter than the radiating shocks.
    require(peak["supercritical_adiabatic"] > peak["supercritical_2t"] > peak["subcritical_2t"], peak)
    require(peak["supercritical_adiabatic"] > peak["supercritical_1t"], peak)


def check_moments():
    for degree in (1, 2, 3):
        suffix = "_m" + str(degree)
        for variant in ("scattering", "k6", "absorbing"):
            _, rows = run("cooling_" + variant + suffix, 20, 1000)
            if variant == "scattering":
                for r in rows:
                    close(r["Tgas"], r["Tgas_initial"])
        for key in ("subcritical", "supercritical", "blast"):
            name = key + suffix
            t = 4 if key == "blast" else .4
            log, rows = run(name, 20, t)
            require(all(r["E"] > 0 and r["rho"] > 0 and r["Tgas"] > 0 for r in rows), name)
            if key == "blast":
                close(rows[0]["r_lower"], 1e12)
                close(rows[-1]["r_upper"], 1e13)
                close(log["initial_energy"], 1e47, .001)
                mass = sum((r["r_upper"]**3 - r["r_lower"]**3)*r["rho_initial"] for r in rows)
                close(4*math.pi/3*mass, math.pi*1e30*(1-1e-4))
                require(log["wall_work"] == 0, name)
                for row in rows:
                    a, b = row["r_lower"]/1e12, row["r_upper"]/1e12
                    # Integrate the r^-7 profile separately over each shell.
                    close(row["rho_initial"] / 1e-6, .75 * (a**-4 - b**-4)/(b**3 - a**3))
                    luminosity = 4 * math.pi * 1e24 * row["F_initial"] * (b*b + a*b + a*a)/3
                    close(luminosity, 1e34)
            else:
                close(rows[0]["r_lower"], 8.e11 + (6e5 if key == "subcritical" else 2e6)*t)
                require(log["wall_work"] > 0, name)


with tempfile.TemporaryDirectory(prefix="ensman_paper_") as folder:
    os.chdir(folder)
    check_adiabatic()
    check_diffusion()
    check_pistons()
    check_moments()
    run("collapse", 40, 1.2, reject="free-fall singularity")
    run("supercritical_2t", 40, 36000, reject="outer boundary")
    run("heating_1t", 40, 1., reject="physical c", extra=("--radiation.clightRsla=2",))
    run("sound_sphere", 40, .1, silent=True)
