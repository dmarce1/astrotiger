"""Catalog metadata, adaptive CLI guards and uniform controls for fixed radiation meshes."""

import math


def run(invoke, name, width, end, *, reject=None, **changes):
    opts = {"run.problem": name.replace("_", "-"), "run.finalTime": end,
            "grid.cellsPerAxis": width, "amr.layout": "patch", "amr.levels": 1,
            "amr.subcycle": "false", "amr.regridInterval": 0}
    opts.update(changes)
    return invoke(*(f"--{k}={v}" for k, v in opts.items()), rejection=reject)


def reject_fv(invoke, name, width, end):
    levels = "amr.levels<=1" if name == "radiation_p1" else "amr.levels=1"
    for key, value, reason in [
            ("amr.levels", 2, levels), ("amr.ratio", 3, "amr.ratio=2"),
            ("amr.subcycle", "true", "--amr.subcycle=false"),
            ("amr.regridInterval", 1, "--amr.regridInterval=0"),
            ("amr.partition", "morton", "amr.partition=level"),
            ("amr.distributed", "true", "at least two HPX localities"),
            ("grid.order", 3, "AMR requires grid.order=1"),
            ("grid.boxLength", 2, "requires --grid.boxLength=1"),
            ("hydro.integrator", "ader", "Adaptive periodic radiation requires FV"),
            ("hydro.reconstruction", "weno", "WENO reconstruction"),
            ("hydro.gamma", 1.4, "default ideal gas"),
            ("run.mode", "one_beam", "Adaptive periodic radiation requires FV"),
            ("checkpoint.interval", 1, "periodic checkpoints"),
            ("checkpoint.restart", "missing", "without checkpoints")]:
        run(invoke, name, width, end, reject=reason, **{key: value})
    if name != "radiation_p1":
        run(invoke, name, width, end, reject="amr.levels=1", **{"amr.layout": "octree", "amr.levels": 0})


def fields(log):
    return dict(word.split("=", 1) for word in log.split() if "=" in word)


def verify(records, invoke, check):
    check_pn(records, invoke, check)
    check_diffusion(records, invoke, check)
    check_shell(records, invoke, check)
    check_volume_shell(records, invoke, check)


def check_pn(records, invoke, check):
    row = records["radiation_pN"]
    check(row["driver"] == "runPn" and row["default_width"] == 64 and row["default_order"] == 3
          and row["degree_placeholder"] == "N" and row["degree_min"] == 1
          and row["distributed_amr_degrees"] == [1] and type(row["distributed_amr_degrees"][0]) is int
          and row["distributed_amr_backends"] == ["cpu"] and not row["modes"] and not row["aliases"]
          and row["distributed_amr_layouts"] == ["patch", "octree"], "Wrong moving slab capabilities")
    for degree in (1, 2):
        log = invoke(f"--run.problem=radiation_p{degree}", "--run.finalTime=0.0001")
        check("width=64 order=3 " in log and f"angular_degree={degree}" in log and "momentum=" in log
              and "amr dimensions=" not in log, f"Lost uniform moving slab P{degree}")
    for layout, ratio, threshold in (("patch", 2, 0.5), ("octree", 1, 0.1)):
        opts = {"amr.layout": layout, "amr.threshold": threshold, "radiation.clightRsla": ratio}
        log = run(invoke, "radiation_p1", 48, 0.047, **opts)
        data = fields(log)
        check("problem=radiation_p1 " in log and "width=48 order=1 " in log
              and "angular_degree=1" in log and "telegraph_l2_E" not in log
              and f"amr dimensions=1 layout={layout} " in log and "stepping=synchronized" in log
              and int(data["cells"]) == 72 and int(data["steps"]) > 0
              and float(data["radiation.clightRsla"]) == ratio and math.isfinite(float(data["momentum"]))
              and abs(float(data["energy_residual"])) < 1e-10 and abs(float(data["momentum_residual"])) < 1e-10,
              f"Wrong moving slab on {layout}")
    reject_fv(invoke, "radiation_p1", 64, 0.001)
    log = run(invoke, "radiation_p1", 48, 0.001, **{"amr.layout": "octree", "amr.levels": 0})
    check("cells=48 " in log and "momentum=" in log, "Lost unrefined moving P1 comparison")
    run(invoke, "radiation_p1", 16388, 0.001, reject="valid hierarchy")
    run(invoke, "radiation_p1", 64, 0.001, reject="--output.interval requires", **{"output.interval": 1})
    for degree in (2, 16):
        run(invoke, f"radiation_p{degree}", 64, 0.001, reject="AMR and ADER require")


def check_diffusion(records, invoke, check):
    name = "radiation_diffusion"
    row = records[name]
    check(row["driver"] == "runDiffusion" and row["default_width"] == 16 and row["default_order"] == 3
          and row["distributed_amr_layouts"] == ["patch"] and not row["modes"] and not row["aliases"],
          "Wrong DG diffusion capabilities")
    uniform = invoke("--run.problem=radiation_diffusion", "--run.finalTime=0.003")
    check("width=16 order=3 " in uniform and "tau=10000 " in uniform and "fine_cells=" not in uniform,
          "Lost uniform diffusion")
    base = {"amr.partition": "morton"}
    for threshold, fine in ((0.5, 512), (2, 0)):
        log = run(invoke, name, 16, 0.003, **base, **{"amr.threshold": threshold})
        data = fields(log)
        check("width=16 order=3 " in log and data["backend"] == "cpu" and int(data["fine_cells"]) == fine
              and int(data["steps"]) > 0 and math.isfinite(float(data["energy_residual"])),
              f"Wrong DG diffusion mesh at threshold {threshold}")
    for key, value, reason in [
            ("grid.order", 1, "grid.order=3"), ("grid.cellsPerAxis", 32, "grid.cellsPerAxis=16"),
            ("grid.boxLength", 2, "grid.boxLength=1"), ("amr.layout", "octree", "requires patch layout"),
            ("amr.partition", "level", "amr.partition=morton"), ("amr.levels", 2, "amr.levels=1"),
            ("amr.ratio", 3, "amr.ratio=2"), ("amr.subcycle", "true", "synchronized steps"),
            ("amr.regridInterval", 1, "without regridding"), ("amr.batchCycles", 1, "requires distributed"),
            ("amr.distributed", "true", "at least two HPX localities"),
            ("radiation.clightRsla", 2, "radiation.clightRsla=1"),
            ("radiation.groupEdges", "1", "Frequency groups require"),
            ("hydro.reconstruction", "weno", "modal RK"), ("hydro.integrator", "ader", "modal RK"),
            ("hydro.gamma", 1.4, "default ideal gas"), ("run.mode", "periodic", "default mode"),
            ("checkpoint.restart", "missing", "support checkpoints"),
            ("checkpoint.interval", 1, "support checkpoints"), ("output.interval", 1, "--output.interval requires")]:
        run(invoke, name, 16, 0.003, reject=reason, **{**base, key: value})
    run(invoke, name, 16, 0.003, reject="requires patch layout", **{"amr.layout": "octree", "amr.levels": 0})


def check_shell(records, invoke, check):
    for degree in (1, 2, 3):
        name = f"dusty_shell_m{degree}"
        row = records[name]
        aliases = ["dusty_shell"] if degree == 1 else []
        check(row["driver"] == "runLiteratureRadiation" and row["default_width"] == 96
              and row["default_order"] == 1 and not row["modes"] and row["aliases"] == aliases
              and row["distributed_amr_layouts"] == ["patch", "octree"], f"Wrong radial metadata for {name}")
        uniform = invoke(f"--run.problem={name}", "--run.finalTime=1e-7")
        check("width=96 order=1 " in uniform and "r_over_r0=" in uniform and "amr dimensions=" not in uniform
              and float(fields(uniform)["c_over_chat"]) > 1, f"Lost uniform shell defaults for {name}")
        for layout, ratio, cells in (("octree", 1, 32), ("patch", 2, 36)):
            opts = {"amr.layout": layout, "amr.threshold": 0.35, "radiation.clightRsla": ratio}
            log = run(invoke, (aliases or [name])[0], 24, 3.4e-7 * ratio, **opts)
            data = fields(log)
            check(data["problem"] == name and int(data["angular_degree"]) == degree
                  and f"amr dimensions=1 layout={layout} " in log and int(data["cells"]) == cells
                  and float(data["c_over_chat"]) == ratio and float(data["source_integral"]) > 0
                  and float(data["r_over_r0"]) > 0 and int(data["steps"]) > 0
                  and abs(float(data["energy_residual"])) < 1e-8, f"Wrong radial shell on {layout} for {name}")
    reject_fv(invoke, "dusty_shell", 24, 1e-7)
    run(invoke, "dusty_shell", 16388, 1e-7, reject="valid hierarchy")
    run(invoke, "dusty_shell_m2", 24, 1e-7, reject="even block size",
        **{"amr.layout": "octree", "amr.blockSize": 3})


def check_volume_shell(records, invoke, check):
    # One step checks dispatch and source identity. The independent shell
    # tests evolve both layouts through the full multi-step runs.
    for prefix, end in (("dusty_shell", 1e-7), ("radiating_blast", 1)):
        for degree in (1, 2, 3):
            name = f"{prefix}_3d_m{degree}"
            row = records[name]
            alias = f"{prefix}_m{degree}_3d"
            aliases = {alias, prefix + "_3d"} if degree == 1 else {alias}
            check(row["driver"] == "runVolumeRadiation" and row["default_width"] == 8
                  and row["default_order"] == 1 and not row["modes"] and set(row["aliases"]) == aliases
                  and row["distributed_amr_layouts"] == ["patch", "octree"], f"Wrong capabilities for {name}")
            uniform = invoke(f"--run.problem={name}", f"--run.finalTime={end}")
            check("width=8 order=1 " in uniform and "radiation_integral=" in uniform
                  and "fine_cells=" not in uniform, f"Lost uniform {name}")
            for width, layout, fine in ((10, "octree", 64), (12, "patch", 512)):
                opts = {"amr.layout": layout, "amr.threshold": 0.5, "radiation.clightRsla": 1}
                if layout == "octree":
                    opts["amr.blockSize"] = 2
                log = run(invoke, alias, width, end, **opts)
                data = fields(log)
                source = float(data["source_integral"])
                check(data["problem"] == name and f"volume_m{degree} " in log and data["backend"] == "cpu"
                      and int(data["fine_cells"]) == fine and int(data["cells"]) == width**3 + 7 * fine // 8
                      and int(data["resident_cells"]) == int(data["cells"])
                      and all(int(data[axis]) == width for axis in ("nx", "ny", "nz"))
                      and int(data["steps"]) == 1 and float(data["mass_integral"]) > 0
                      and (source > 0 if prefix == "dusty_shell" else source == 0)
                      and abs(float(data["energy_residual"])) < 1e-8, f"Wrong {name} on {layout}")
        reject_fv(invoke, prefix + "_3d", 12, end)
        run(invoke, prefix + "_m2_3d", 68, end, reject="valid hierarchy")
        check(prefix + "_3d_m4" not in records, f"Unexpected Cartesian M4 {prefix}")


def check_volume_radiation_hydro(records, prefix, modes, time, invoke, check):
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
