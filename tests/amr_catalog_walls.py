"""Catalog checks for the slab and Cartesian gray gas problems with physical walls."""


def check_slab(records, invoke, check):
    for prefix in ("pressure_tube", "subcritical_shock", "supercritical_shock"):
        tube = prefix == "pressure_tube"
        driver = "runLiteratureRadiation" if tube else "runEnsman"
        width = 128 if tube else 32
        end = "--run.finalTime=" + ("1.1e-10" if tube else "0.09")
        for degree in (1, 2, 3):
            name = f"{prefix}_m{degree}"
            row = records[name]
            aliases = [prefix] if degree == 1 else []
            check(row["driver"] == driver and row["default_width"] == width
                  and row["default_order"] == 1 and not row["modes"] and row["aliases"] == aliases
                  and row["distributed_amr_layouts"] == ["patch", "octree"], f"Wrong capabilities for {name}")
            uniform = invoke("--run.problem=" + name, end)
            check(f"width={width} order=1 " in uniform and "energy_residual=" in uniform
                  and "amr dimensions=" not in uniform, f"Lost uniform {name}")

            alias = prefix if degree == 1 else name
            fixed = ["--run.problem=" + alias.replace("_", "-"), end, "--grid.cellsPerAxis=24",
                     "--amr.levels=1", "--amr.threshold=0.75", "--amr.regridInterval=0",
                     "--amr.subcycle=false", "--radiation.clightRsla=1"]
            for layout in ("patch", "octree"):
                log = invoke(*fixed, "--amr.layout=" + layout)
                fields = dict(word.split("=", 1) for word in log.split() if "=" in word)
                check(f"problem={name} " in log and f"amr dimensions=1 layout={layout} " in log
                      and int(fields["angular_degree"]) == degree and int(fields["steps"]) > 0
                      and float(fields["max_Tgas"]) > 0 and abs(float(fields["energy_residual"])) < 1e-8,
                      f"Wrong gray slab diagnostics for {name} on {layout}")
                for key in ("mass", "energy"):
                    initial = float(fields["initial_" + key])
                    final = float(fields[key])
                    incoming = float(fields["boundary_" + key])
                    check(initial > 0 and final > 0 and abs(final - initial - incoming) < 1e-8 * initial,
                          f"Wrong {key} budget for {name} on {layout}")
        invoke(*fixed, "--grid.order=3", rejection="AMR requires grid.order=1")
        invoke(*fixed, "--checkpoint.interval=1", rejection="does not support periodic checkpoints")
        invoke(*fixed, "--run.mode=dynamic", rejection="Adaptive periodic radiation requires FV without checkpoints")


def check_volume(records, invoke, check):
    for prefix in ("pressure_tube", "subcritical_shock", "supercritical_shock"):
        end = "--run.finalTime=" + ("1.2e-10" if prefix == "pressure_tube" else "0.06")
        for degree in (1, 2, 3):
            name = f"{prefix}_3d_m{degree}"
            row = records[name]
            aliases = [f"{prefix}_m{degree}_3d"]
            if degree == 1:
                aliases.append(prefix + "_3d")
            check(row["driver"] == "runVolumeRadiation" and row["default_order"] == 1
                  and row["default_width"] == 8 and not row["modes"] and set(row["aliases"]) == set(aliases)
                  and row["distributed_amr_layouts"] == ["patch", "octree"], f"Wrong capabilities for {name}")
            uniform = invoke("--run.problem=" + name, end)
            check("width=8 order=1 " in uniform and "radiation_integral=" in uniform
                  and f"volume_m{degree} " not in uniform, f"Lost uniform {name}")

            fixed = [end, "--grid.cellsPerAxis=12", "--amr.levels=1", "--amr.regridInterval=0",
                     "--amr.threshold=0.98", "--radiation.clightRsla=1"]
            for i, alias in enumerate([name, *aliases]):
                layout = ["--amr.layout=octree", "--amr.blockSize=2"] if i else ["--amr.layout=patch"]
                log = invoke("--run.problem=" + alias.replace("_", "-"), *fixed, "--amr.subcycle=false", *layout)
                fields = dict(word.split("=", 1) for word in log.split() if "=" in word)
                # Both face contributions are signed positive into the domain. R = 1 here.
                incoming = sum(float(fields[key]) for key in
                               ("gas_left", "gas_right", "radiation_left", "radiation_right"))
                mass = float(fields["mass_integral"]) - float(fields["mass_left"]) - float(fields["mass_right"])
                energy = float(fields["material_integral"]) + float(fields["radiation_integral"]) - incoming
                check(f"problem={name} " in log and f"volume_m{degree} " in log and "backend=cpu" in log
                      and int(fields["steps"]) > 0 and abs(float(fields["energy_residual"])) < 1e-8
                      and abs(energy / float(fields["initial_integral"]) - 1) < 1e-8
                      and abs(mass / float(fields["initial_mass"]) - 1) < 1e-10,
                      f"Wrong Cartesian wall budget for {alias}")
        problem = "--run.problem=" + name
        invoke(problem, *fixed, "--amr.subcycle=true", rejection="--amr.subcycle=false")
        invoke(problem, *fixed, "--amr.subcycle=false", "--amr.ratio=3", rejection="amr.ratio=2")
        invoke(problem, *fixed, "--amr.subcycle=false", "--checkpoint.interval=1",
               rejection="does not support periodic checkpoints")
