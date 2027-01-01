"""Public driver checks for moving radial and static Cartesian radiation spheres."""

import math


def _fields(output):
    return dict(word.split("=", 1) for word in output.split() if "=" in word)


def _capabilities(row, driver, aliases, width, name, check):
    check(row["driver"] == driver and row["default_width"] == width
          and row["default_order"] == 1 and not row["modes"] and set(row["aliases"]) == set(aliases)
          and row["distributed_amr_layouts"] == ["patch", "octree"], f"Wrong capabilities for {name}")


def _reject(invoke, fixed):
    invoke(*fixed, "--amr.subcycle=true", rejection="--amr.subcycle=false")
    for option, why in (("--grid.order=3", "AMR requires grid.order=1"),
                        ("--checkpoint.interval=1", "does not support periodic checkpoints"),
                        ("--run.mode=opaque", "Adaptive periodic radiation requires FV without checkpoints")):
        invoke(*fixed, "--amr.subcycle=false", option, rejection=why)


def check_blast(records, invoke, check):
    for degree in (1, 2, 3):
        name = f"radiating_blast_m{degree}"
        aliases = ["radiating_blast"] if degree == 1 else []
        _capabilities(records[name], "runEnsman", aliases, 64, name, check)
        check(records[f"radiating_blast_3d_m{degree}"]["driver"] == "runVolumeRadiation",
              "Cartesian blasts must use the volume solver")
        uniform = invoke("--run.problem=" + name, "--run.finalTime=1")
        check("width=64 order=1 " in uniform and "energy_residual=" in uniform
              and "amr dimensions=" not in uniform, f"Lost uniform {name}")
        alias = (aliases or [name])[0].replace("_", "-")
        fixed = ["--run.problem=" + alias, "--grid.cellsPerAxis=24", "--run.finalTime=4",
                 "--amr.levels=1", "--amr.threshold=0.02", "--amr.regridInterval=0",
                 "--radiation.clightRsla=1"]
        for layout in ("octree", "patch"):
            log = invoke(*fixed, "--amr.subcycle=false", "--amr.layout=" + layout)
            fields = _fields(log)
            check(f"problem={name} " in log and f"amr dimensions=1 layout={layout} " in log
                  and int(fields["angular_degree"]) == degree and int(fields["steps"]) > 0
                  and float(fields["max_Tgas"]) > 0 and float(fields["rho_left"]) > 0
                  and abs(float(fields["energy_residual"])) < 1e-8,
                  f"Wrong radial diagnostics for {alias} on {layout}")
            for key in ("mass", "energy"):
                initial = float(fields["initial_" + key])
                final = float(fields[key])
                incoming = float(fields["boundary_" + key])
                check(math.isfinite(final) and initial > 0 and final > 0
                      and abs(final - initial - incoming) < 1e-8 * initial,
                      f"Wrong spherical {key} balance for {alias} on {layout}")
    _reject(invoke, fixed)


def check_thermal(records, invoke, check):
    for prefix in ("ensman_heating", "ensman_cooling"):
        for degree in (1, 2, 3):
            name = f"{prefix}_3d_m{degree}"
            aliases = [f"{prefix}_m{degree}_3d"]
            if degree == 1:
                aliases.append(prefix + "_3d")
            _capabilities(records[name], "runVolumeRadiation", aliases, 8, name, check)
            uniform = invoke("--run.problem=" + name, "--run.finalTime=1")
            check("width=8 order=1 " in uniform and "radiation_integral=" in uniform
                  and f"volume_m{degree} " not in uniform, f"Lost uniform {name}")
            for i, alias in enumerate([name, *aliases]):
                layout = ["--amr.layout=octree", "--amr.blockSize=2"] if i else ["--amr.layout=patch"]
                # Use one step to check dispatch and source normalization.
                # The patch smoke test uses the default width. The octree
                # check keeps the mixed coarse and fine levels at width 12.
                width = 12 if i else 8
                fixed = ["--run.problem=" + alias.replace("_", "-"), f"--grid.cellsPerAxis={width}",
                         "--run.finalTime=1", "--amr.levels=1", "--amr.threshold=0.98",
                         "--amr.regridInterval=0", "--radiation.clightRsla=1"]
                log = invoke(*fixed, "--amr.subcycle=false", *layout, timeout=180 if degree == 3 else 45)
                fields = _fields(log)
                # The center cells share one physical luminosity, including after refinement.
                power = 1.e38 if prefix == "ensman_heating" else 0.
                deposited = float(fields["source_integral"])
                check(f"problem={name} " in log and f"volume_m{degree} " in log and "backend=cpu" in log
                      and int(fields["steps"]) > 0 and float(fields["initial_integral"]) > 0
                      and math.isclose(deposited, power, rel_tol=1.e-12)
                      and math.isfinite(float(fields["escape_integral"]))
                      and abs(float(fields["energy_residual"])) < 1.e-8,
                      f"Wrong Cartesian thermal sphere budget for {alias}")
        _reject(invoke, fixed)
        invoke(*fixed, "--amr.subcycle=false", "--amr.ratio=3", rejection="amr.ratio=2")
