"""Check the installed driver's public catalog against this build's live CLI."""

import json
import os
from pathlib import Path
import subprocess
import sys

import amr_catalog_radial
import amr_catalog_walls


def check(condition, message):
    if not condition:
        raise RuntimeError(message)


def invoke(*args, rejection=None):
    command = [str(Path(sys.argv[1]).resolve()), "--hpx:threads=1", "--hpx:use-process-mask",
               "--output.enabled=false", *args]
    result = subprocess.run(command, capture_output=True, text=True, timeout=45,
                            env=dict(os.environ, APEX_DISABLE="1", OCTOII_CUDA="0"))
    log = result.stdout + result.stderr
    if rejection is None:
        check(result.returncode == 0, f"{args} failed\n{log}")
    else:
        check(result.returncode == 1 and rejection in log and "problem=" not in result.stdout,
              f"{args} did not reject before dispatch\n{log}")
    return result.stdout


def check_gaussian(records, name):
    row = records[name]
    driver = "runGaussianM1" if name == "gaussian_pulse_m1" else "runGaussian"
    check(row["driver"] == driver and row["default_order"] == 3 and
          row["default_width"] == 256 and row["distributed_amr_layouts"] == ["patch", "octree"]
          and not row["modes"], f"Incorrect {name} capabilities")
    base = ["--run.problem=" + name.replace("_", "-"), "--run.finalTime=0.0001"]
    for extra in ([], ["--hydro.reconstruction=weno"]):
        log = invoke(*base, *extra)
        check("width=256 order=3 " in log and "telegraph_l2_E=" in log and
              "amr dimensions=" not in log, f"Lost uniform {name}")
    for option in ("grid.order=1", "grid.cellsPerAxis=64"):
        invoke(*base, "--" + option, rejection="requires grid.cellsPerAxis=256 and grid.order=3")
    refined = [*base, "--amr.levels=1", "--grid.cellsPerAxis=64"]
    for layout, stepping, extra in [
            ("patch", "subcycle", []),
            ("octree", "synchronized", ["--grid.order=1", "--amr.subcycle=false",
                                        "--radiation.clightRsla=2"])]:
        log = invoke(*refined, f"--amr.layout={layout}", *extra)
        check("width=64 order=1 " in log and f"amr dimensions=1 layout={layout} " in log
              and f"stepping={stepping} " in log, f"Wrong {name} AMR path for {layout}")
    log = invoke(*base, "--amr.layout=octree", "--grid.cellsPerAxis=64")
    check("width=64 order=1 " in log and "amr dimensions=1 layout=octree " in log,
          f"Zero-level {name} octree lost its FV path")
    for option, message in [
            ("grid.order=3", f"{name} AMR requires grid.order=1"),
            ("hydro.reconstruction=weno", "WENO reconstruction is unavailable"),
            ("grid.boxLength=2", "requires --grid.boxLength=1"),
            ("run.mode=newtonian", "Adaptive periodic radiation requires FV"),
            ("hydro.integrator=ader", "Adaptive periodic radiation requires FV"),
            ("checkpoint.restart=missing", "Adaptive periodic radiation requires FV"),
            ("output.interval=1", "--output.interval requires"),
            ("amr.partition=morton", "amr.partition=level"),
            ("amr.distributed=true", "at least two HPX localities")]:
        invoke(*refined, "--" + option, rejection=message)
    invoke(*refined, "--amr.layout=octree", "--amr.blockSize=3", rejection="even block size")
    invoke(*base, "--amr.levels=8", rejection="valid hierarchy")


def check_gaussian_alias(records):
    log = invoke("--run.problem=gaussian", "--amr.levels=1", "--grid.cellsPerAxis=64",
                 "--run.finalTime=0.0001")
    check("problem=gaussian_pulse " in log and "amr dimensions=1 " in log, "Lost Gaussian P1 alias")


def check_axial_gaussian(records, degree):
    name = f"gaussian_pulse_m{degree}"
    row = records[name]
    check(row["driver"] == f"runGaussianM{degree}" and row["default_order"] == 3 and
          row["default_width"] == 256 and row["distributed_amr_layouts"] == ["patch", "octree"]
          and not row["modes"], f"Incorrect {name} capabilities")
    base = ["--run.problem=" + name.replace("_", "-"), "--run.finalTime=0.0001"]
    for order, extra in ((3, []), (1, ["--grid.order=1"]), (4, ["--grid.order=4", "--hydro.reconstruction=weno"])):
        uniform = invoke(*base, *extra)
        check(f"width=256 order={order} " in uniform and "telegraph_l2_E=" in uniform
              and "amr dimensions=" not in uniform, f"Lost uniform {name}")
    invoke(*base, "--grid.cellsPerAxis=64", rejection="requires grid.cellsPerAxis=256 and grid.order=1-4")
    fixed = [*base, "--amr.levels=1", "--grid.cellsPerAxis=64", "--amr.threshold=0.05",
             "--amr.subcycle=false", "--amr.regridInterval=0"]
    for layout in ("patch", "octree"):
        log = invoke(*fixed, f"--amr.layout={layout}")
        check("width=64 order=1 " in log and f"amr dimensions=1 layout={layout} " in log and
              "stepping=synchronized " in log, f"Wrong {name} AMR path for {layout}")
    for flag, reason in [
            ("grid.order=3", "AMR requires grid.order=1"),
            ("grid.cellsPerAxis=4", "AMR requires grid.cellsPerAxis >= 8"),
            ("hydro.reconstruction=weno", "WENO reconstruction is unavailable"),
            ("grid.boxLength=2", "requires --grid.boxLength=1"),
            ("hydro.integrator=ader", "Adaptive periodic radiation requires FV"),
            ("checkpoint.restart=missing", "Adaptive periodic radiation requires FV"),
            ("output.interval=1", "--output.interval requires"),
            ("amr.partition=morton", "amr.partition=level"),
            ("amr.batchCycles=1", "amr.batchCycles requires distributed mode"),
            ("amr.subcycle=true", "--amr.subcycle=false"),
            ("amr.regridInterval=1", "--amr.regridInterval=0")]:
        args = [s for s in fixed if not s.startswith("--" + flag.split("=")[0] + "=")]
        invoke(*args, "--" + flag, rejection=reason)


def check_exchange_slab(records, degree):
    name = f"radiation_m{degree}"
    row = records[name]
    order = 1 if degree == 1 else 3
    check(row["driver"] == f"runRadiationM{degree}" and row["default_order"] == order
          and row["default_width"] == 64 and not row["modes"]
          and row["distributed_amr_layouts"] == ["patch", "octree"], f"Wrong capabilities for {name}")
    flags = ["--run.problem=" + name.replace("_", "-"), "--run.finalTime=0.0001"]
    uniform = invoke(*flags)
    check(f"width=64 order={order} " in uniform and "amr dimensions=" not in uniform,
          f"Lost uniform {name}")
    fixed = [*flags, "--amr.levels=1", "--amr.threshold=0.085",
             "--amr.regridInterval=0", "--amr.subcycle=false"]
    for layout in ("patch", "octree"):
        log = invoke(*fixed, "--amr.layout=" + layout)
        check(f"problem={name} " in log and "width=64 order=1 " in log and
              f"amr dimensions=1 layout={layout} " in log and f"angular_degree={degree}" in log
              and "energy=" in log and "momentum=" in log, f"Wrong exchange path for {name}")
    if degree < 4:
        invoke(*fixed, "--radiation.absorption=10", rejection="gray exchange with default opacities")
    for flag, reason in [
            ("grid.order=2", "AMR requires grid.order=1"),
            ("grid.cellsPerAxis=36", "grid.cellsPerAxis >= 40"),
            ("hydro.gamma=1.4", "requires default ideal gas"),
            ("amr.partition=morton", "amr.partition=level"),
            ("hydro.reconstruction=weno", "WENO reconstruction is unavailable"),
            ("checkpoint.restart=missing", "Adaptive periodic radiation requires FV")]:
        invoke(*fixed, "--" + flag, rejection=reason)


def check_marshak(records, degree):
    name = "marshak" if degree == 1 else f"marshak_m{degree}"
    driver = "runMarshak" if degree == 1 else f"runMarshakM{degree}"
    row = records[name]
    check(row["driver"] == driver and row["default_width"] == 256 and row["default_order"] == 1
          and row["distributed_amr_layouts"] == ["patch", "octree"] and not row["modes"],
          f"Wrong capabilities for {name}")
    base = [f"--run.problem=marshak-m{degree}", "--run.finalTime=0.001"]
    uniform = invoke(*base)
    check("width=256 order=1 " in uniform and "net_incident=" in uniform and "amr dimensions=" not in uniform,
          f"Lost uniform {name}")
    fixed = [*base, "--grid.cellsPerAxis=12", "--amr.levels=1", "--amr.threshold=0.05",
             "--amr.subcycle=false", "--amr.regridInterval=0"]
    for layout in ("patch", "octree"):
        log = invoke(*fixed, "--amr.layout=" + layout)
        check(f"problem={name} " in log and f"amr dimensions=1 layout={layout} " in log
              and f"angular_degree={degree}" in log, f"Wrong solver for {name}")
        fields = dict(word.split("=", 1) for word in log.split() if "=" in word)
        check(float(fields["net_incident"]) > 0 and float(fields["material_left"]) > float(fields["material_right"]),
              f"Incorrect boundary heating for {name}")
    for flag, reason in [
            ("grid.order=2", "AMR requires grid.order=1"),
            ("amr.regridInterval=2", "--amr.regridInterval=0"),
            ("amr.partition=morton", "amr.partition=level"),
            ("hydro.gamma=1.4", "requires default ideal gas"),
            ("hydro.reconstruction=weno", "WENO reconstruction is unavailable"),
            ("radiation.absorption=10", "Frequency groups require"),
            ("checkpoint.restart=missing", "Adaptive periodic radiation requires FV")]:
        invoke(*(arg for arg in fixed if not arg.startswith("--" + flag.split("=")[0] + "=")),
               "--" + flag, rejection=reason)
    invoke(*base, "--amr.layout=octree", "--grid.cellsPerAxis=2", "--amr.blockSize=2",
           "--amr.regridInterval=0", "--amr.subcycle=false", rejection="grid.cellsPerAxis >= 4")


def check_su_olson(records):
    for degree in (1, 2, 3):
        name = f"su_olson_m{degree}"
        row = records[name]
        check(row["driver"] == "runLiteratureRadiation" and row["default_width"] == 240
              and row["default_order"] == 1 and not row["modes"]
              and row["distributed_amr_layouts"] == ["patch", "octree"], f"Wrong capabilities for {name}")
        uniform = invoke("--run.problem=" + name, "--run.finalTime=0.01")
        check("width=240 order=1 " in uniform and "integral_E=" in uniform and "amr dimensions=" not in uniform,
              f"Lost uniform {name}")
        for layout in ("patch", "octree"):
            alias = "su-olson" if degree == 1 and layout == "octree" else name.replace("_", "-")
            log = invoke("--run.problem=" + alias, "--run.finalTime=10.25", "--grid.cellsPerAxis=12",
                         "--amr.layout=" + layout, "--amr.levels=1", "--amr.threshold=0.05",
                         "--amr.regridInterval=0", "--amr.subcycle=false")
            fields = dict(word.split("=", 1) for word in log.split() if "=" in word)
            check(f"problem={name} " in log and f"amr dimensions=1 layout={layout} " in log
                  and f"angular_degree={degree}" in log and abs(float(fields["deposited"]) - 5) < 1e-12,
                  f"Wrong integrated Su-Olson source for {alias}")
    base = ["--run.problem=su-olson", "--amr.levels=1", "--amr.regridInterval=0"]
    invoke(*base, "--amr.subcycle=true", rejection="--amr.subcycle=false")
    invoke(*base, "--amr.subcycle=false", "--grid.order=2", rejection="AMR requires grid.order=1")
    invoke(*base, "--amr.subcycle=false", "--hydro.gamma=1.4", rejection="requires default ideal gas")


def check_sphere(records):
    for degree in (1, 2, 3):
        name = f"emitting_sphere_m{degree}"
        row = records[name]
        check(row["driver"] == "runLiteratureRadiation" and row["default_width"] == 64
              and row["default_order"] == 1 and row["modes"] == ["opaque"]
              and row["distributed_amr_layouts"] == ["patch", "octree"], f"Wrong capabilities for {name}")
        uniform = invoke("--run.problem=" + name, "--run.finalTime=0.001")
        check("width=64 order=1 " in uniform and "E_L1=" in uniform and "amr dimensions=" not in uniform,
              f"Lost uniform {name}")
        for layout in ("patch", "octree"):
            alias = "emitting-sphere" if degree == 1 and layout == "octree" else name.replace("_", "-")
            mode = ["--run.mode=opaque"] if layout == "octree" else []
            log = invoke("--run.problem=" + alias, "--run.finalTime=0.055", "--grid.cellsPerAxis=16",
                         "--amr.layout=" + layout, "--amr.levels=1", "--amr.threshold=0.05",
                         "--amr.regridInterval=0", "--amr.subcycle=false", *mode)
            fields = dict(word.split("=", 1) for word in log.split() if "=" in word)
            check(f"problem={name} " in log and f"amr dimensions=1 layout={layout} " in log
                  and f"angular_degree={degree}" in log and float(fields["energy"]) > 0
                  and abs(float(fields["energy_residual"])) < 1e-10, f"Wrong radial budget for {alias}")
    base = ["--run.problem=emitting-sphere-m2", "--amr.levels=1", "--amr.regridInterval=0"]
    invoke(*base, "--amr.subcycle=true", rejection="--amr.subcycle=false")
    invoke(*base, "--amr.subcycle=false", "--grid.order=2", rejection="AMR requires grid.order=1")
    invoke(*base, "--amr.subcycle=false", "--run.mode=thick", rejection="requires FV")


def check_equilibrium_sphere(records):
    for degree in (1, 2, 3):
        name = f"equilibrium_sphere_m{degree}"
        row = records[name]
        check(row["driver"] == "runEnsman" and row["default_width"] == 64
              and row["default_order"] == 1 and not row["modes"]
              and row["distributed_amr_layouts"] == ["patch", "octree"], f"Wrong capabilities for {name}")
        uniform = invoke("--run.problem=" + name, "--run.finalTime=0.001")
        check("width=64 order=1 " in uniform and "diffusion_mean_abs_E=" in uniform
              and "amr dimensions=" not in uniform, f"Lost uniform {name}")
        for layout in ("patch", "octree"):
            alias = "equilibrium-sphere" if degree == 1 and layout == "octree" else name.replace("_", "-")
            log = invoke("--run.problem=" + alias, "--run.finalTime=0.055", "--grid.cellsPerAxis=12",
                         "--amr.layout=" + layout, "--amr.levels=1", "--amr.threshold=0.2",
                         "--amr.regridInterval=0", "--amr.subcycle=false")
            fields = dict(word.split("=", 1) for word in log.split() if "=" in word)
            check(f"problem={name} " in log and f"amr dimensions=1 layout={layout} " in log
                  and f"angular_degree={degree}" in log and float(fields["deposited"]) > 0
                  and abs(float(fields["energy_residual"])) < 1e-10, f"Wrong source budget for {alias}")
    for prefix in ("ensman_heating_3d", "ensman_cooling_3d"):
        check(not records[prefix + "_m1"]["distributed_amr"], f"Unexpected AMR route for {prefix}")
    base = ["--run.problem=equilibrium-sphere", "--amr.levels=1", "--amr.regridInterval=0"]
    invoke(*base, "--amr.subcycle=true", rejection="--amr.subcycle=false")
    invoke(*base, "--amr.subcycle=false", "--grid.order=2", rejection="AMR requires grid.order=1")
    invoke(*base, "--amr.subcycle=false", "--run.mode=opaque", rejection="requires FV")


def check_advected_pulse(records):
    modes = ["dynamic", "rest", "dynamic_rest"]
    for degree, mode in enumerate(modes, 1):
        name = f"advected_pulse_m{degree}"
        row = records[name]
        check(row["driver"] == "runLiteratureRadiation" and row["default_width"] == 128
              and row["default_order"] == 1 and row["modes"] == modes
              and row["distributed_amr_layouts"] == ["patch", "octree"], f"Wrong capabilities for {name}")
        uniform = invoke("--run.problem=" + name, "--run.finalTime=1e-10")
        check("width=128 order=1 " in uniform and "max_delta_v=" in uniform and "amr dimensions=" not in uniform,
              f"Lost uniform {name}")
        alias = "advected-pulse" if degree == 1 else name.replace("_", "-")
        fixed = ["--run.problem=" + alias, "--run.finalTime=4.5e-10", "--grid.cellsPerAxis=48",
                 "--amr.levels=1", "--amr.threshold=0.05", "--amr.regridInterval=0", "--amr.subcycle=false"]
        for layout, extra in (("patch", []), ("octree", ["--amr.blockSize=4", "--run.mode=" + mode])):
            log = invoke(*fixed, "--amr.layout=" + layout, *extra)
            fields = dict(word.split("=", 1) for word in log.split() if "=" in word)
            check(f"problem={name} " in log and f"amr dimensions=1 layout={layout} " in log
                  and int(fields["angular_degree"]) == degree and int(fields["steps"]) > 1
                  and float(fields["max_Tgas"]) > 0 and abs(float(fields["energy_residual"])) < 1e-10
                  and abs(float(fields["mass"]) / float(fields["initial_mass"]) - 1) < 1e-12,
                  f"Wrong advected pulse budget for {alias} on {layout}")
    invoke(*fixed, "--grid.order=3", rejection="AMR requires grid.order=1")
    invoke(*fixed, "--checkpoint.interval=1", rejection="does not support periodic checkpoints")
    invoke(*fixed, "--run.mode=opaque", rejection="Unsupported --run.mode=")


def check_radiative_acoustic(records):
    for degree in (1, 2, 3):
        name = f"radiative_acoustic_m{degree}"
        row = records[name]
        check(row["driver"] == "runLiteratureRadiation" and row["default_width"] == 64
              and row["default_order"] == 1 and row["modes"] == ["thick"]
              and row["distributed_amr_layouts"] == ["patch", "octree"], f"Wrong capabilities for {name}")
        uniform = invoke("--run.problem=" + name, "--run.finalTime=0.001")
        check("width=64 order=1 " in uniform and "phase_speed=" in uniform and "amr dimensions=" not in uniform,
              f"Lost uniform {name}")
        alias = "radiative-acoustic" if degree == 1 else name.replace("_", "-")
        fixed = ["--run.problem=" + alias, "--run.finalTime=0.013", "--grid.cellsPerAxis=48",
                 "--amr.levels=1", "--amr.threshold=0.8", "--amr.regridInterval=0", "--amr.subcycle=false"]
        for layout, extra in (("patch", ["--run.mode=thick"]), ("octree", ["--amr.blockSize=4"])):
            log = invoke(*fixed, "--amr.layout=" + layout, *extra)
            fields = dict(word.split("=", 1) for word in log.split() if "=" in word)
            check(f"problem={name} " in log and f"amr dimensions=1 layout={layout} " in log
                  and int(fields["angular_degree"]) == degree and int(fields["steps"]) > 1
                  and float(fields["phase_speed"]) > 0 and float(fields["measured_amplitude"]) > 0
                  and abs(float(fields["energy_residual"])) < 1e-8
                  and abs(float(fields["mass"]) / float(fields["initial_mass"]) - 1) < 1e-10,
                  f"Wrong wave or conservation diagnostics for {alias} on {layout}")
    invoke(*fixed, "--grid.order=3", rejection="AMR requires grid.order=1")
    invoke(*fixed, "--checkpoint.interval=1", rejection="does not support periodic checkpoints")
    invoke(*fixed, "--run.mode=dynamic", rejection="Unsupported --run.mode=")


def check_ensman(records, prefix):
    for degree in (1, 2, 3):
        name = f"{prefix}_m{degree}"
        row = records[name]
        check(row["driver"] == "runEnsman" and row["default_width"] == 80
              and row["default_order"] == 1 and not row["modes"]
              and row["distributed_amr_layouts"] == ["patch", "octree"], f"Wrong capabilities for {name}")
        uniform = invoke("--run.problem=" + name, "--run.finalTime=1")
        check("width=80 order=1 " in uniform and "outer_flux_factor=" in uniform
              and "amr dimensions=" not in uniform, f"Lost uniform {name}")
        alias = (prefix if degree == 1 else name).replace("_", "-")
        fixed = ["--run.problem=" + alias, "--run.finalTime=200", "--grid.cellsPerAxis=12",
                 "--amr.levels=1", "--amr.blockSize=4", "--amr.threshold=0.05", "--amr.regridInterval=0",
                 "--amr.subcycle=false"]
        layout = "octree" if degree != 2 else "patch"
        if layout == "patch":
            fixed.remove("--amr.blockSize=4")
        fixed.append("--amr.layout=" + layout)
        log = invoke(*fixed, "--checkpoint.interval=0")
        fields = dict(word.split("=", 1) for word in log.split() if "=" in word)
        injected = float(fields["deposited"])
        check(f"problem={name} " in log and f"amr dimensions=1 layout={layout} " in log
              and int(fields["angular_degree"]) == degree and float(fields["max_Tgas"]) > 0
              and float(fields["energy"]) > 0 and abs(float(fields["energy_residual"])) < 1e-10
              and (injected > 0 if prefix == "ensman_heating" else injected == 0),
              f"Wrong thermal sphere budget for {alias}")
    invoke(*fixed, "--grid.order=2", rejection="AMR requires grid.order=1")
    invoke(*fixed, "--checkpoint.interval=1", rejection="does not support periodic checkpoints")
    invoke(*fixed, "--run.mode=opaque", rejection="Adaptive periodic radiation requires FV")


def check_volume_moment(records, prefix, degree):
    name = f"{prefix}_3d_m{degree}"
    row = records[name]
    exchange = prefix == "radiation"
    sphere = prefix == "emitting_sphere"
    equilibrium = prefix == "equilibrium_sphere"
    optical = prefix in ("line_source", "point_source")
    compact = sphere or equilibrium or optical
    width = 8 if exchange or compact else 12 if prefix == "marshak" else 16
    check(row["driver"] == "runVolumeRadiation" and row["default_order"] == 1
          and row["default_width"] == width and row["modes"] == (["opaque"] if sphere else [])
          and row["distributed_amr_layouts"] == ["patch", "octree"], f"Wrong capabilities for {name}")
    aliases = {f"{prefix}_m{degree}_3d"}
    if degree == 1:
        aliases.add(prefix + "_3d")
        if prefix == "gaussian_pulse":
            aliases.add("gaussian_3d")
    check(set(row["aliases"]) == aliases, f"Wrong {name} aliases")
    uniform = invoke("--run.problem=" + name, "--run.finalTime=0.0001")
    check(f"width={width} order=1 " in uniform and "radiation_integral=" in uniform
          and f"volume_m{degree} " not in uniform, f"Lost uniform {name}")
    flags = {"run.problem": name, "run.finalTime": 0.06, "grid.cellsPerAxis": 24,
             "amr.threshold": 0.0515 if exchange else 0.08, "amr.levels": 1,
             "amr.subcycle": "false", "amr.regridInterval": 0}

    def run(rejection=None, **changes):
        args = [f"--{key}={value}" for key, value in {**flags, **changes}.items()]
        return invoke(*args, rejection=rejection)

    for i, alias in enumerate([name, *sorted(aliases)]):
        args = {"run.problem": alias.replace("_", "-")}
        if i:
            args.update({"amr.layout": "octree", "amr.blockSize": 2, "radiation.clightRsla": 2, "run.finalTime": 0.12})
        if compact:
            args["grid.cellsPerAxis"] = 12
            if sphere and i:
                args["run.mode"] = "opaque"
        log = run(**args)
        check(f"problem={name} " in log and f"width={12 if compact else 24} order=1 " in log and f"volume_m{degree} " in log
              and "backend=cpu" in log and "radiation_integral=" in log, f"Wrong AMR route for {alias}")
        if prefix == "marshak":
            fields = dict(word.split("=", 1) for word in log.split() if "=" in word)
            check(float(fields["boundary_left"]) > 0 and float(fields["material_integral"]) > 1e-12,
                  f"Missing physical wall heating for {name}")
        if sphere:
            fields = dict(word.split("=", 1) for word in log.split() if "=" in word)
            total = args.get("radiation.clightRsla", 1) * float(fields["radiation_integral"])
            check(total > 0 and abs(total + float(fields["escape_integral"]) -
                                    float(fields["source_integral"])) < 1e-8, f"Wrong source budget for {name}")
        if optical:
            fields = dict(word.split("=", 1) for word in log.split() if "=" in word)
            ratio = args.get("radiation.clightRsla", 1)
            total = ratio * float(fields["radiation_integral"])
            check(abs(float(fields["initial_integral"]) - ratio) < 1e-12
                  and float(fields["source_integral"]) == 0 and total > 0
                  and abs(total + float(fields["escape_integral"]) - ratio) < 1e-12
                  and abs(float(fields["energy_residual"])) < 1e-10, f"Wrong optical budget for {alias}")
        if equilibrium:
            fields = dict(word.split("=", 1) for word in log.split() if "=" in word)
            delta = args.get("radiation.clightRsla", 1) * float(fields["radiation_integral"])
            delta -= float(fields["initial_integral"])
            source = 0.01 * args.get("run.finalTime", flags["run.finalTime"])
            check(abs(float(fields["source_integral"]) - source) < 1e-12
                  and abs(delta + float(fields["escape_integral"]) - source) < 1e-8
                  and abs(float(fields["energy_residual"])) < 1e-10, f"Wrong equilibrium budget for {name}")
        if prefix == "su_olson":
            fields = dict(word.split("=", 1) for word in log.split() if "=" in word)
            expected = 450 * args.get("run.finalTime", flags["run.finalTime"])
            check(abs(float(fields["source_integral"]) - expected) < 1e-10
                  and float(fields["boundary_left"]) == float(fields["boundary_right"]) == 0,
                  f"Wrong source or reflecting boundaries for {name}")
    if equilibrium or optical:
        run("requires FV", **{"run.mode": "opaque"})
        run("does not support periodic checkpoints", **{"checkpoint.interval": 1})
    run("amr.levels=1", **{"amr.layout": "octree", "amr.levels": 0})
    run("even block size", **{"amr.layout": "octree", "amr.blockSize": 3})
    for key, value, reason in [
            ("grid.order", 3, "AMR requires grid.order=1"),
            ("grid.cellsPerAxis", 68, "valid hierarchy"),
            ("amr.levels", 2, "amr.levels=1"),
            ("amr.ratio", 3, "amr.ratio=2"),
            ("amr.subcycle", "true", "--amr.subcycle=false"),
            ("amr.regridInterval", 1, "--amr.regridInterval=0"),
            ("amr.partition", "morton", "amr.partition=level"),
            ("amr.distributed", "true", "at least two HPX localities"),
            ("grid.boxLength", 2, "requires --grid.boxLength=1"),
            ("hydro.reconstruction", "weno", "WENO reconstruction is unavailable"),
            ("hydro.gamma", 1.4, "requires default ideal gas"),
            ("hydro.integrator", "ader", "Adaptive periodic radiation requires FV"),
            ("run.mode", "newtonian", "Adaptive periodic radiation requires FV"),
            ("checkpoint.restart", "missing", "Adaptive periodic radiation requires FV"),
            ("radiation.clightRsla", 0.5, "must be finite and at least 1")]:
        run(reason, **{key: value})


def check_fixed_pn(records, name):
    pulse = name.endswith("_p1")
    row = records[name[:-1] + "N" if pulse else name]
    degree = int(pulse)
    if pulse:
        check(row.get("distributed_amr_degrees") == [1] and type(row["distributed_amr_degrees"][0]) is int
              and row.get("distributed_amr_backends") == ["cpu"]
              and row["degree_min"] == 1 and row["degree_placeholder"] == "N", "Wrong P_N AMR degrees")
    exchange = name.startswith("radiation_")
    cube = "_3d_" in name
    dimensions = 3 if cube else 1
    width = (8 if exchange else 16) if cube else (64 if exchange else 256)
    order = 1 if cube else 3
    check(row["driver"] == "runPn" and row["default_width"] == width and row["default_order"] == order
          and not row["modes"] and row["distributed_amr_layouts"] == ["patch", "octree"],
          f"Incorrect {name} capabilities")
    end = ("0.023" if cube else "0.012") if pulse else "0.001"
    base = ["--run.problem=" + name.replace("_", "-"), "--run.finalTime=" + end]
    uniform = invoke(*base)
    diagnostic = "momentum=" if exchange else ("energy=" if cube else "telegraph_l2_E=")
    check(f"width={width} order={order} " in uniform and f"angular_degree={degree}" in uniform
          and diagnostic in uniform and "amr dimensions=" not in uniform, f"Lost uniform {name}")
    if pulse:
        invoke(*base, "--hydro.reconstruction=weno", rejection="WENO reconstruction is unavailable")
    if cube and pulse:
        check(not row["aliases"], "No alternate suffix for Cartesian P_N")
        cells, threshold = 12, 0.35
    elif cube:
        alias = name.replace("_3d_", "_") + "_3d"
        check(alias in row["aliases"], f"Missing alias {alias}")
        base[0] = "--run.problem=" + alias.replace("_", "-")
        cells, threshold = 12, (0.46 if exchange else 0.35)
    elif pulse:
        cells, threshold = 64, 0.05
    else:
        cells, threshold = 64, (0.085 if exchange else 0.08)
    mesh = [*base, f"--grid.cellsPerAxis={cells}", f"--amr.threshold={threshold}"]
    fixed = [*mesh, "--amr.subcycle=false", "--amr.regridInterval=0"]
    refined = [*fixed, "--amr.levels=1"]
    for layout in ("patch", "octree"):
        block = 4 if pulse and not cube else 2
        extra = ["--grid.order=1", f"--amr.blockSize={block}"] if layout == "octree" else []
        log = invoke(*refined, "--amr.layout=" + layout, *extra)
        check(f"problem={name} " in log and f"angular_degree={degree}" in log
              and f"width={cells} order=1 " in log and diagnostic in log
              and f"amr dimensions={dimensions} layout={layout} " in log and "stepping=synchronized " in log,
              f"Wrong {name} solver on {layout}")
    log = invoke(*fixed, "--amr.layout=octree", "--radiation.clightRsla=2")
    check(f"amr dimensions={dimensions} layout=octree " in log and "order=1 " in log, f"Lost zero-level {name}")
    if cube and pulse:
        invoke(*fixed, "--amr.levels=2", rejection="amr.levels<=1")
        invoke(*refined, "--amr.ratio=3", rejection="amr.ratio=2")
        invoke(*base, "--amr.levels=1", "--amr.subcycle=false", "--amr.regridInterval=0",
               "--grid.cellsPerAxis=68", rejection="valid hierarchy")
    elif cube:
        invoke(*fixed, "--amr.levels=4", rejection="valid hierarchy")
    invoke(*mesh, "--amr.levels=1", "--amr.regridInterval=0", rejection="--amr.subcycle=false")
    invoke(*mesh, "--amr.levels=1", "--amr.subcycle=false", rejection="--amr.regridInterval=0")
    for key, reason in [
            ("grid.order=3", f"{name} AMR requires grid.order=1"),
            ("grid.boxLength=2", "requires --grid.boxLength=1"),
            ("hydro.reconstruction=weno", "WENO reconstruction is unavailable"),
            ("hydro.integrator=ader", "Adaptive periodic radiation requires FV"),
            ("run.mode=newtonian", "Adaptive periodic radiation requires FV"),
            ("checkpoint.restart=missing", "Adaptive periodic radiation requires FV"),
            ("output.interval=1", "--output.interval requires"),
            ("amr.partition=morton", "amr.partition=level"),
            ("amr.distributed=true", "at least two HPX localities")]:
        invoke(*refined, "--" + key, rejection=reason)
    invoke(*refined, "--amr.layout=octree", "--amr.blockSize=3", rejection="even block size")
    if exchange:
        invoke(*refined, "--hydro.gamma=1.4", rejection="gamma=5/3")
        invoke(*refined, "--hydro.eos=helmholtz", rejection="gamma=5/3")


def check_periodic_dg(records, name, air=False):
    dimensions = 3 if name.endswith("_3d") else 2
    width = 8 if dimensions == 3 else 16
    row = records[name]
    driver = "runVolumeHydro" if dimensions == 3 else "runLiteratureHydro"
    expected = (driver, 2, ["newtonian"])
    check((row["driver"], row["default_order"], row["modes"]) == expected and
          row["distributed_amr_layouts"] == ["patch", "octree"], f"Incorrect {name} capabilities")
    base = ["--run.problem=" + name.replace("_", "-"), f"--grid.cellsPerAxis={width}",
            "--run.finalTime=0.00001"]
    uniform = invoke(*base)
    marker = f"case={name} steps="
    check(marker in uniform and f"order={row['default_order']} " in uniform
          and "amr dimensions=" not in uniform, f"Lost uniform {name}")
    gamma_error = "--hydro.gamma=1.4" if air else "published hydro.gamma"
    invoke(*base, "--amr.levels=1", "--hydro.gamma=1.5", rejection=gamma_error)
    if air:
        invoke(*base, "--amr.levels=1", rejection=gamma_error)
        invoke(*base, "--checkpoint.restart=missing", rejection="Checkpoint restart is unavailable")
        base.append("--hydro.gamma=1.4")
        if name.startswith("advected_square"):
            invoke(base[0], "--grid.cellsPerAxis=10", "--amr.layout=octree", "--amr.blockSize=2",
                   "--hydro.gamma=1.4", rejection="divisible by four")
    refined = [*base, "--amr.levels=1"]
    for layout in ("patch", "octree"):
        extra = ["--grid.order=3", "--amr.blockSize=2"] if layout == "octree" else []
        if air and layout == "octree":
            extra.append("--run.mode=newtonian")
        else:
            extra.append("--amr.subcycle=false")
        log = invoke(*refined, f"--amr.layout={layout}", *extra)
        check(f"problem={name} " in log and f"width={width} order=3 " in log
              and f"amr dimensions={dimensions} layout={layout} " in log,
              f"Wrong {name} {layout} solver")
    log = invoke(*base, "--amr.layout=octree", "--amr.blockSize=2")
    check(f"width={width} order=3 " in log and f"amr dimensions={dimensions} layout=octree " in log,
          f"Zero-level {name} octree lost its DG path")
    if dimensions == 2:
        invoke(*refined, "--amr.partition=morton", rejection="amr.partition=level")
    invoke(*refined, "--amr.layout=octree", "--amr.blockSize=3", rejection="even block size")
    length = "requires --grid.boxLength=1"
    if name.startswith("acoustic_"):
        length = "fixed length sqrt(3)"
    if name.startswith("isentropic_vortex"):
        length = "fixed length 10"
    for flag, reason in [
            ("grid.order=1", f"{name} AMR requires grid.order=3"),
            ("hydro.integrator=ader", "requires RK and modal DG"),
            ("hydro.reconstruction=weno", "requires RK and modal DG"),
            ("hydro.species=1", "hydro.species is unavailable"),
            ("grid.scale.rate=1", "grid.scale requires"),
            ("grid.boxLength=2", length),
            ("amr.distributed=true", "at least two HPX localities")]:
        invoke(*refined, "--" + flag, rejection=reason)
    invoke(*refined, "--run.mode=srhd", rejection="Unsupported --run.mode")
    invoke(*refined, "--gravity.selfGravity=true", rejection="AMR gravity requires")
    invoke(*refined, "--grid.omega.z=1", rejection="Nonzero grid.omega")


def check_rotor(records):
    name = "mhd_rotor_3d"
    row = records[name]
    check(row["driver"] == "runMHD" and row["default_order"] == 1 and not row["modes"] and
          row["distributed_amr_layouts"] == ["patch", "octree"], "Incorrect 3D rotor capabilities")
    base = ["--run.problem=mhd-rotor-3d", "--grid.cellsPerAxis=8", "--run.finalTime=0.00001"]
    log = invoke(*base)
    check("width=8 order=1 " in log and " dimensions=3 cells=" in log and
          "amr dimensions=" not in log, "Lost uniform FV rotor")
    refined = [*base, "--amr.levels=1", "--amr.threshold=0.08", "--amr.regridInterval=4"]
    flags = {"hydro.mhdSolver": "hll", "hydro.gamma": "1.4", "amr.subcycle": "false"}

    def settings(overrides):
        return [f"--{key}={value}" for key, value in {**flags, **overrides}.items() if value is not None]

    for layout in ("patch", "octree"):
        extra = ["--grid.order=3", "--amr.blockSize=2"] if layout == "octree" else []
        log = invoke(*refined, *settings({}), f"--amr.layout={layout}", *extra)
        check("width=8 order=3 " in log and f"amr dimensions=3 layout={layout} " in log
              and "hydro.gamma=1.4 solver=hll cleaning=ct" in log and "stepping=synchronized " in log,
              f"Wrong AMR rotor path for {layout}")
    for key, value, reason in [
            ("hydro.mhdSolver", None, "--hydro.mhdSolver=hll"),
            ("hydro.mhdSolver", "hlld", "--hydro.mhdSolver=hll"),
            ("amr.subcycle", None, "--amr.subcycle=false"),
            ("amr.subcycle", "true", "--amr.subcycle=false"),
            ("hydro.gamma", "1.5", "--hydro.gamma=1.4"),
            ("hydro.mhdCleaning", "glm", "--hydro.mhdCleaning=ct"),
            ("hydro.integrator", "ader", "requires RK and modal DG"),
            ("hydro.reconstruction", "weno", "requires RK and modal DG"),
            ("grid.order", "1", "AMR requires grid.order=3"),
            ("grid.boxLength", "2", "requires --grid.boxLength=1"),
            ("amr.distributed", "true", "at least two HPX localities")]:
        invoke(*refined, *settings({key: value}), rejection=reason)


def check_fixed_mhd(records, name, end=None):
    volume = name.endswith("_3d")
    width, order = (16 if end else 32, 1) if volume else (256, 2)
    row = records[name]
    check(row["driver"] == "runMHD" and row["distributed_amr_layouts"] == ["octree"] and not row["modes"]
          and (row["default_width"], row["default_order"]) == (width, order),
          f"Wrong MHD defaults for {name}")
    flags = {"run.problem": name.replace("_", "-"), "grid.cellsPerAxis": 12 if volume else 64,
             "run.finalTime": 0.02, "amr.levels": 1, "amr.layout": "octree", "amr.threshold": 0.08,
             "amr.regridInterval": 0, "amr.subcycle": "false"}

    def run(reason=None, **overrides):
        return invoke(*(f"--{k}={v}" for k, v in {**flags, **overrides}.items()), rejection=reason)

    uniform = invoke("--run.problem=" + name, "--run.finalTime=0.0001")
    check(f"width={width} order={order} " in uniform and "remote_cf=" not in uniform,
          f"Lost uniform MHD path for {name}")
    log = run(**{"amr.blockSize": 2 if volume else 4})
    check(f"problem={name} " in log and "order=1 " in log and "divB_max=" in log and "remote_cf=" in log,
          f"Missing fixed MHD diagnostics for {name}")
    run("amr.layout=octree", **{"amr.layout": "patch"})
    run("AMR requires grid.order=1", **{"grid.order": 2})
    run("benchmark hydro.gamma", **{"hydro.gamma": 1.4})
    run("Checkpoint restart is unavailable", **{"checkpoint.restart": "missing"})
    if end:
        fields = dict(word.split("=", 1) for word in log.split() if "=" in word)
        check(int(fields["seam_faces"]) > 0 and abs(float(fields["divB_max"])) < 1e-10
              and min(float(fields[k]) for k in ("min_rho", "min_p")) > 0,
              f"Invalid periodic state for {name}")
        if name == "current_sheet_3d":
            run("divisible by four", **{"grid.cellsPerAxis": 10, "amr.blockSize": 2})
    else:
        end = 0.08 if name.startswith("brio_wu") else 0.2
    run("benchmark final time", **{"run.finalTime": end + 0.01})
    if name.startswith("brio_wu") or name == "current_sheet_3d":
        run("even block size", **{"amr.blockSize": 1})
        run("requires RK", **{"hydro.reconstruction": "weno"})
        run("amr.partition=level", **{"amr.partition": "morton"})
        run("--amr.subcycle=false", **{"amr.subcycle": "true"})
        run("hydro.mhdCleaning=ct", **{"hydro.mhdCleaning": "glm"})
        run("hydro.mhdSolver=hlld", **{"hydro.mhdSolver": "hll"})
        run("width 4-", **{"grid.cellsPerAxis": 36 if volume else 4100})
        run("--output.interval requires", **{"output.interval": 1})
        run("does not support --checkpoint.interval", **{"checkpoint.interval": 1})


def check_boundary_fv(records, name):
    air = name in ("double_rarefaction", "interacting_blasts", "shu_osher")
    row = records[name]
    check(row["distributed_amr_layouts"] == ["patch", "octree"] and row["modes"] == ["newtonian"],
          f"Incorrect {name} capabilities")
    base = ["--run.problem=" + name.replace("_", "-"), "--grid.cellsPerAxis=64"]
    uniform = invoke(*base, "--run.finalTime=0.01")
    check(f"case={name} steps=" in uniform, f"Lost uniform {name}")
    invoke(*base, "--amr.layout=octree", rejection="AMR and ADER require")
    invoke(*base, "--checkpoint.restart=missing", rejection="Checkpoint restart is unavailable")
    invoke(*base, "--amr.distributed=true", rejection="at least two HPX localities")
    refined = [*base, "--amr.levels=1"]
    for extra in ([], ["--amr.subcycle=true"]):
        invoke(*refined, *extra, rejection=f"{name} AMR requires --amr.subcycle=false")
    sync = [*refined, "--amr.subcycle=false", "--checkpoint.interval=0"]
    if air:
        invoke(*sync, rejection="gamma=1.4")
        sync.append("--hydro.gamma=1.4")
    box_error = {"leblanc": "fixed length 9", "shu_osher": "fixed length 10"}
    for order, layout, mode in [(1, "patch", []), (2, "octree", ["--run.mode=newtonian"])]:
        log = invoke(*sync, f"--amr.layout={layout}", f"--grid.order={order}",
                     "--run.finalTime=0.01", *mode)
        check(f"case={name} amr=1 " in log and f"order={order} sites=1 " in log, layout)
    for option, message in [
            ("run.mode=srhd", "Unsupported --run.mode"),
            ("grid.order=3", "order 1 or 2"),
            ("grid.boxLength=2", box_error.get(name, "requires --grid.boxLength=1")),
            ("grid.omega.z=1", "Nonzero grid.omega"),
            ("hydro.integrator=ader", "requires RK"),
            ("hydro.gamma=1.5", "gamma=1.4" if air else "gamma=5/3"),
            ("hydro.eos=helmholtz", "requires RK"),
            ("hydro.species=1", "hydro.species is unavailable"),
            ("hydro.reconstruction=weno", "WENO reconstruction is unavailable"),
            ("gravity.selfGravity=true", "AMR gravity requires"),
            ("amr.distributed=true", "at least two HPX localities"),
            ("amr.partition=morton", "3D partitioning")]:
        args = sync[:-1] if air and option.startswith("hydro.gamma=") else sync
        invoke(*args, "--" + option, rejection=message)
    if air or name.startswith("acoustic_"):
        invoke(*sync, "--run.finalTime=2", rejection="exceeds the benchmark final time")
    elif name == "leblanc":
        invoke(*sync, "--run.finalTime=6.01", rejection="leblanc AMR requires final time at most 6")
    else:
        invoke(*sync, "--run.finalTime=4", rejection="shock would leave")
    for block in (0, 3, 6):
        invoke(*sync, "--amr.layout=octree", f"--amr.blockSize={block}", rejection="even block size")
    invoke(*base, "--amr.levels=10", "--amr.subcycle=false",
           *(["--hydro.gamma=1.4"] if air else []), rejection="valid hierarchy")


def check_fixed_hydro(records, name):
    row = records[name]
    volume = name.endswith("_3d")
    planar_dg = name in ("noh", "rayleigh_taylor")
    driver = "runVolumeHydro" if volume else "runHydro" if planar_dg else "runLiteratureHydro"
    order = 3 if planar_dg else 2
    check(row["driver"] == driver and row["default_order"] == order
          and row["distributed_amr_layouts"] == ["octree"] and row["modes"] == ["newtonian"],
          f"Incorrect {name} capabilities")
    air = name.removesuffix("_3d") not in ("leblanc", "noh_wall", "noh", "rayleigh_taylor", "keplerian_disk")
    end = "0.0001" if name == "interacting_blasts_3d" else "0.001"
    problem = "--run.problem=" + name.replace("_", "-")
    width = 64 if planar_dg else 16
    uniform = invoke(problem, f"--grid.cellsPerAxis={width}", f"--run.finalTime={end}")
    result = "steps=" if planar_dg else f"case={name} steps="
    check(result in uniform and f"width={width} order={order} " in uniform
          and "remote_cells=" not in uniform, f"Lost uniform {name}")
    flags = {"run.finalTime": end, "grid.cellsPerAxis": 16, "grid.order": 1, "amr.layout": "octree",
             "amr.levels": 1, "amr.blockSize": 2, "amr.threshold": 0.08, "amr.regridInterval": 0,
             "amr.subcycle": "false", "hydro.gamma": 1.4 if air else None}

    def run(rejection=None, **changes):
        settings = {**flags, **changes}
        args = [f"--{key}={value}" for key, value in settings.items() if value is not None]
        return invoke(problem, *args, rejection=rejection)

    log = run()
    check(f"problem={name} " in log and "width=16 order=1 " in log and "remote_cells=" in log
          and ("nz=16 " if volume else "ny=16 ") in log and "mass_error=" in log, f"Wrong {name} solver")
    limited = name in ("double_mach_3d", "keplerian_disk_3d")
    if limited:
        run("grid.cellsPerAxis <= 32", **{"grid.cellsPerAxis": 34})
    if name.startswith("keplerian_disk"):
        for field in ("angular_momentum", "angular_change", "circular_speed_l1", "gravity_impulse_x",
                      "gravity_impulse_y", "work"):
            check(f"{field}=" in log, f"Missing {field} for {name}")
        run("exceeds the benchmark final time", **{"run.finalTime": 6.331})
    if name.startswith("double_mach"):
        check("nx=64 " in log and "ny=16 " in log, f"Lost 4:1 aspect ratio for {name}")
    if name.startswith("rayleigh_taylor"):
        check("work=" in log and "gravity_impulse=" in log and "kinetic_y=" in log,
              f"Missing gravity terms for {name}")
        run("pressureSwitch <= 0.001", **{"hydro.dualEnergy.pressureSwitch": 1})
    layout = "requires amr.layout=octree"
    run(layout, **{"amr.layout": "patch", "amr.blockSize": None})
    length = {"leblanc_3d": "fixed length 9", "shu_osher_3d": "fixed length 10"}
    for key, value, reason in [
            ("grid.order", None, "AMR requires grid.order=1"),
            ("grid.order", 2, "AMR requires grid.order=1"),
            ("amr.levels", 0, layout), ("amr.levels", 2, layout), ("amr.ratio", 3, layout),
            ("amr.subcycle", "true", "--amr.subcycle=false"),
            ("amr.regridInterval", 1, "--amr.regridInterval=0"),
            ("amr.partition", "morton", "3D partitioning"),
            ("amr.blockSize", 3, "even block size"),
            ("grid.cellsPerAxis", 66, "grid.cellsPerAxis <= 32" if limited else "even block size"),
            ("grid.boxLength", 2, length.get(name, "requires --grid.boxLength=1")),
            ("hydro.gamma", None if air else 1.4, "gamma=1.4" if air else "gamma=5/3"),
            ("hydro.integrator", "ader", "requires RK"),
            ("hydro.reconstruction", "weno", "WENO reconstruction is unavailable"),
            ("run.finalTime", 7, "exceeds the benchmark final time"),
            ("run.mode", "srhd", "Unsupported --run.mode"),
            ("checkpoint.restart", "missing", "Checkpoint restart is unavailable"),
            ("output.interval", 1, "does not support --output.interval"),
            ("amr.distributed", "true", "at least two HPX localities")]:
        run(reason, **{key: value})


def check_resident_fld():
    locality = "at least two HPX localities"
    gray = ["--grid.cellsPerAxis=8", "--amr.layout=octree", "--amr.blockSize=2",
            "--amr.levels=1", "--amr.threshold=0.15", "--amr.regridInterval=1", "--run.finalTime=0.01"]
    distributed = "--amr.distributed=true"
    scalar = ["--radiation.absorption=10", "--radiation.scattering=30"]
    for name, extra in [("fld", scalar), ("radiation_fld", [])]:
        log = invoke("--run.problem=" + name, *gray, distributed, "--amr.subcycle=false", *extra)
        check("problem=radiation_fld " in log and "radiation_groups=1 " in log and
              "fld_backend=resident_gray" in log and "localities=1 " in log, f"Lost resident {name}")

    base = ["--run.problem=fld", *gray]
    invoke("--run.problem=fld", distributed, rejection=locality)
    for wall in ("periodic", "reflecting"):
        log = invoke(*base, distributed, "--radiation.groupEdges=1", "--run.mode=" + wall)
        check("fld_backend=resident_multigroup" in log and "radiation_groups=2 " in log and
              "fld_boundary=" + wall in log and "localities=1 " in log, f"Lost grouped FLD {wall}")
    invoke(*base, distributed, "--run.mode=reflecting", rejection="Reflecting FLD requires")
    invoke("--run.problem=fld", "--radiation.groupEdges=1", "--run.mode=reflecting",
           rejection="Reflecting FLD requires")
    invoke(*base, "--checkpoint.restart=missing", rejection="Adaptive periodic radiation requires FV")
    for key, reason in [
            ("amr.subcycle=true", "FLD solves all occupied levels"),
            ("hydro.integrator=ader", "Gray FLD AMR requires FV"),
            ("run.mode=newtonian", "Gray FLD AMR requires FV"),
            ("grid.order=2", "requires order 1"),
            ("output.interval=1", "--output.interval requires")]:
        invoke(*base, distributed, "--" + key, rejection=reason)


def check_volume_radiation_hydro(records, prefix, modes, time):
    for degree in (1, 2, 3):
        name = f"{prefix}_3d_m{degree}"
        row = records[name]
        aliases = [f"{prefix}_m{degree}_3d"]
        if degree == 1:
            aliases.append(prefix + "_3d")
        check(row["driver"] == "runVolumeRadiation" and row["default_order"] == 1
              and row["default_width"] == 8 and row["modes"] == modes and set(row["aliases"]) == set(aliases)
              and row["distributed_amr_layouts"] == ["patch", "octree"], f"Wrong capabilities for {name}")
        uniform = invoke("--run.problem=" + name, f"--run.finalTime={time / 10}")
        check("width=8 order=1 " in uniform and "radiation_integral=" in uniform
              and f"volume_m{degree} " not in uniform, f"Lost uniform {name}")
        fixed = [f"--run.finalTime={time}", "--grid.cellsPerAxis=12", "--amr.threshold=0.98",
                 "--amr.levels=1", "--amr.subcycle=false", "--amr.regridInterval=0"]
        for i, alias in enumerate([name, *aliases]):
            layout = ["--amr.layout=octree", "--amr.blockSize=2"] if i else ["--amr.layout=patch"]
            log = invoke("--run.problem=" + alias.replace("_", "-"), *fixed, *layout)
            fields = dict(word.split("=", 1) for word in log.split() if "=" in word)
            total = float(fields["material_integral"]) + float(fields["radiation_integral"])
            check(f"problem={name} " in log and f"volume_m{degree} " in log and "backend=cpu" in log
                  and int(fields["steps"]) > 0 and abs(float(fields["energy_residual"])) < 1e-8
                  and abs(total / float(fields["initial_integral"]) - 1) < 1e-8
                  and abs(float(fields["mass_integral"]) / float(fields["initial_mass"]) - 1) < 1e-10,
                  f"Wrong coupled volume budget for {alias}")
        problem = "--run.problem=" + name
        invoke(problem, *fixed, "--run.mode=" + modes[0], rejection="Adaptive periodic radiation requires FV")
        invoke(problem, *fixed, "--amr.ratio=3", rejection="amr.ratio=2")
        subcycled = ["--amr.subcycle=true" if arg == "--amr.subcycle=false" else arg for arg in fixed]
        invoke(problem, *subcycled, rejection="--amr.subcycle=false")
        invoke(problem, *fixed, "--checkpoint.interval=1", rejection="does not support periodic checkpoints")


def check_volume_moments(records):
    amr_catalog_walls.check_volume(records, invoke, check)
    check_volume_radiation_hydro(records, "advected_pulse", ["dynamic", "rest", "dynamic_rest"], 1e-9)
    check_volume_radiation_hydro(records, "radiative_acoustic", ["thick"], 0.026)
    for prefix in ("gaussian_pulse", "radiation_front", "radiation", "marshak", "su_olson", "emitting_sphere",
                   "equilibrium_sphere", "line_source", "point_source"):
        for degree in (1, 2, 3):
            check_volume_moment(records, prefix, degree)
    check_volume_moment(records, "emitting_sphere", 4)
    check_volume_moment(records, "point_source", 4)
    for name in ("line_source_m1", "line_source_m4", "crossing_beams_3d_m1"):
        check(not records[name]["distributed_amr"], f"Unexpected AMR route for {name}")


def main():
    suite = sys.argv[2:]
    check(suite in ([], ["--core"], ["--volume-moments"]), "Unknown catalog suite")
    data = json.loads(invoke("--run.catalog"))
    check(data["schema"] == 1 and data["normalize_hyphens"], "Unexpected schema")
    records = {r["name"]: r for r in data["problems"]}
    check(len(records) == len(data["problems"]), "Duplicate catalog name")
    check(data["distributed_amr_basis"] == "dispatch", "Catalog is not a verification report")
    if suite == ["--volume-moments"]:
        check_volume_moments(records)
        return
    listed = [line.split() for line in invoke("--run.listProblems").splitlines()[1:] if line]
    available = {k for k, r in records.items() if r["available"]}
    check(len(listed) == len(available) and {r[0] for r in listed} == available, "Listings differ")
    for name, _, width, order, *_ in listed:
        record = records[name]
        check((record["default_width"], record["default_order"]) == (int(width), int(order)), name)
    features = data["build"]["features"]
    optional = {"OCTOII_BUILD_MMS": ["mms_hydro", "mms_radiation", "mms_coupled"],
                "OCTOII_NUCLEAR": ["nuclear_burn"],
                "OCTOII_POISSON_FFTW": ["grhd_poisson_2d", "grhd_poisson_3d",
                                        "grhd_svt", "grhd_svt_2d", "grhd_svt_3d"]}
    for flag, names in optional.items():
        for name in names:
            check(records[name]["available"] == (flag in features), f"Inconsistent {name} build flag")
    check((data["build"]["nuclear_network"] != "off") == ("nuclear_burn" in available),
          "Inconsistent nuclear network")
    check(("james" in records["gravity"]["modes"]) == ("OCTOII_JAMES" in features),
          "Inconsistent James boundary")
    aliases = {}
    for name, record in records.items():
        check(record["driver"] and type(record["available"]) is bool, name)
        check(record["distributed_amr"] is bool(record["distributed_amr_layouts"]), name)
        check(len(record["modes"]) == len(set(record["modes"])) and "" not in record["modes"], name)
        for alias in record["aliases"]:
            check(alias not in records and alias not in aliases, f"Ambiguous alias {alias}")
            aliases[alias] = name
    for alias, name in {"blast": "sedov", "blast_3d": "sedov_3d", "gaussian": "gaussian_pulse",
                        "gaussian_3d": "gaussian_pulse_3d_m1", "marshak_m1": "marshak",
                        "fld": "radiation_fld", "streaming_wave": "streaming_wave_m1",
                        "crossing_beams_m3_3d": "crossing_beams_3d_m3"}.items():
        check(aliases.get(alias) == name, f"Missing alias {alias}")
    check(set(data["mode_aliases"]["mms"]["modes"].values()) == set(optional["OCTOII_BUILD_MMS"]),
          "Missing MMS variant")
    expected = {prefix + family + str(i) for prefix in ("", "groups_")
                for family, count in (("m", 5), ("p", 9)) for i in range(count)}
    check(set(records["grrad"]["modes"]) == expected | {"packet", "fld", "mcfld"}, "GR modes")
    for name in ("sod", "alfven_wave_3d", "streaming_front_m4", "sedov_3d", "mcfld",
                 "radiation_hydro_3d"):
        check(records[name]["distributed_amr"], f"Lost distributed AMR path for {name}")
    for name in ("noh_wall", "noh_corner", "leblanc", "double_rarefaction", "interacting_blasts", "shu_osher"):
        check_boundary_fv(records, name)
    for direction in ("left", "right", "standing"):
        check_boundary_fv(records, "acoustic_" + direction)
        check_periodic_dg(records, f"acoustic_{direction}_3d")
    for profile in ("isentropic_vortex", "advected_square", "advected_square_slow"):
        check_periodic_dg(records, profile, air=True)
        check_periodic_dg(records, profile + "_3d", air=True)
    for name in ("double_rarefaction_3d", "shu_osher_3d", "interacting_blasts_3d", "leblanc_3d", "noh_wall_3d"):
        check_fixed_hydro(records, name)
    for name in ("noh", "noh_3d", "implosion", "implosion_3d", "rayleigh_taylor", "rayleigh_taylor_3d",
                 "double_mach", "double_mach_3d", "keplerian_disk", "keplerian_disk_3d"):
        check_fixed_hydro(records, name)
    check(records["radiation_fld"]["modes"] == ["periodic", "reflecting"], "FLD boundary catalog")
    check_resident_fld()
    for name in ("gaussian_pulse", "gaussian_pulse_m1"):
        check_gaussian(records, name)
    check_gaussian_alias(records)
    check_su_olson(records)
    check_sphere(records)
    check_equilibrium_sphere(records)
    check_advected_pulse(records)
    check_radiative_acoustic(records)
    amr_catalog_walls.check_slab(records, invoke, check)
    amr_catalog_radial.check_blast(records, invoke, check)
    for prefix in ("ensman_heating", "ensman_cooling"):
        check_ensman(records, prefix)
    for degree in (1, 2, 3, 4):
        check_exchange_slab(records, degree)
        check_marshak(records, degree)
    for degree in (2, 3, 4):
        check_axial_gaussian(records, degree)
    if suite != ["--core"]:
        check_volume_moments(records)
    check_fixed_pn(records, "gaussian_pulse_p1")
    check_fixed_pn(records, "gaussian_pulse_3d_p1")
    for prefix in ("gaussian_pulse", "radiation"):
        for suffix in ("m0", "p0"):
            check_fixed_pn(records, f"{prefix}_{suffix}")
            check_fixed_pn(records, f"{prefix}_3d_{suffix}")
        for degree in (1, 2):
            if prefix == "radiation" or degree > 1:
                invoke(f"--run.problem={prefix}_3d_p{degree}", "--amr.levels=1", rejection="AMR and ADER require")
                invoke(f"--run.problem={prefix}_p{degree}", "--amr.levels=1", rejection="AMR and ADER require")
    for prefix in ("gaussian_pulse", "gaussian_pulse_3d"):
        invoke(f"--run.problem={prefix}_p16", "--amr.layout=octree", rejection="AMR and ADER require")
        invoke(f"--run.problem={prefix}_p01", "--amr.levels=1", rejection="positive P_N degree")
    uniform = invoke("--run.problem=gaussian-pulse-3d-p2", "--grid.cellsPerAxis=8", "--run.finalTime=0.0001")
    check("angular_degree=2" in uniform and "amr dimensions=" not in uniform, "Lost uniform Cartesian P2")
    for name in ("kelvin_helmholtz_3d", "gresho_3d"):
        check_periodic_dg(records, name)
    check_rotor(records)
    for name in ("brio_wu", "ryu_jones_2a", "brio_wu_3d", "ryu_jones_2a_3d"):
        check_fixed_mhd(records, name)
    for name, end in (("orszag_tang_3d", 0.5), ("mhd_blast_3d", 0.2),
                      ("mhd_blast_axis_3d", 0.2), ("current_sheet_3d", 10)):
        check_fixed_mhd(records, name, end)
    for name in ("grrad", "gravity", "dark_matter"):
        check(not records[name]["distributed_amr"], f"Unverified path for {name}")
    for degree in (1, 2, 4, 16):
        name = f"gaussian_pulse_p{degree}"
        result = invoke(f"--run.problem={name}", "--grid.cellsPerAxis=8", "--grid.order=1",
                        "--run.finalTime=0.0001")
        check(f"problem={name} " in result, f"Wrong P_N dispatch for {name}")
    for alias, mode in [("crossing_beams_m3_3d", "one_beam"), ("streaming_wave", "")]:
        args = [f"--run.mode={mode}"] if mode else []
        result = invoke(f"--run.problem={alias.replace('_', '-')}", "--grid.cellsPerAxis=8",
                        "--run.finalTime=0.0001", *args)
        check(f"problem={aliases[alias]} " in result, f"Wrong alias dispatch for {alias}")
    if "mms_hydro" not in available:
        invoke("--run.problem=mms", "--run.mode=hydro", rejection="MMS support is disabled")
    if "nuclear_burn" not in available:
        invoke("--run.problem=nuclear_burn", rejection="Unknown problem")
    for name, mode in [("dark-matter", "binary"), ("gravity", "single"), ("scf", "periodic"),
                       ("mcfld", "invented"), ("crossing_beams_m2_3d", "opaque"),
                       ("advected_pulse", "thick"), ("jeans_stable", "control"),
                       ("noh_wall", "srhd"), ("mms", "unknown")]:
        invoke(f"--run.problem={name}", f"--run.mode={mode}", rejection="Unsupported --run.mode")
    invoke("--run.problem=grrad", "--run.mode=m5", rejection="Unknown grrad angular degree")
    invoke("--run.problem=emitting_sphere_3d_m2", "--run.mode=opaque", "--grid.order=3",
           rejection="default radiation mode")
    for suffix in ("pN", "p00", "p3x", "p2147483648"):
        invoke("--run.problem=radiation_" + suffix, rejection="positive P_N degree")
    print(f"Catalog verified with {len(available)} available, {len(records) - len(available)} disabled, "
          f"{len(aliases)} aliases")


if __name__ == "__main__":
    main()
