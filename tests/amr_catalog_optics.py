"""Catalog and live CLI checks for the fixed-mesh optical benchmarks."""

import math


def fixed(invoke, name, width, layout="octree", rejection=None, marker=None, **changes):
    options = {"run.problem": name.replace("_", "-"), "run.finalTime": 0.04, "grid.cellsPerAxis": width,
               "amr.layout": layout, "amr.levels": 1, "amr.threshold": 0.5, "amr.subcycle": "false",
               "amr.regridInterval": 0, "amr.blockSize": 2 if layout == "octree" else None}
    options.update(changes)
    log = invoke(*(f"--{k}={v}" for k, v in options.items() if v is not None), rejection=rejection)
    if marker and marker not in log:
        raise RuntimeError(f"Missing {marker} for {name}")
    return dict(word.split("=", 1) for word in log.split() if "=" in word)


def reject_common(invoke, crossing, shadow):
    for key, value, reason in [
            ("amr.levels", 0, "amr.levels=1"), ("amr.levels", 2, "amr.levels=1"),
            ("amr.ratio", 3, "amr.ratio=2"), ("amr.subcycle", "true", "--amr.subcycle=false"),
            ("amr.regridInterval", 1, "--amr.regridInterval=0"), ("amr.partition", "morton", "amr.partition=level"),
            ("amr.blockSize", 3, "even block size"), ("amr.distributed", "true", "at least two HPX localities"),
            ("grid.boxLength", 2, "requires --grid.boxLength=1"), ("grid.order", 3, "AMR requires grid.order=1"),
            ("hydro.gamma", 1.4, "default ideal gas"), ("hydro.reconstruction", "weno", "WENO reconstruction"),
            ("hydro.integrator", "ader", "Adaptive periodic radiation requires FV"),
            ("checkpoint.restart", "missing", "without checkpoints"), ("checkpoint.interval", 1, "periodic checkpoints"),
            ("run.mode", "opaque", "Adaptive periodic radiation requires FV")]:
        fixed(invoke, crossing, 20, rejection=reason, **{key: value})
    fixed(invoke, shadow, 20, rejection="Adaptive periodic radiation requires FV", **{"run.mode": "one_beam"})


def check_plane(records, invoke, check):
    for prefix, default_width, ny, marker in [
            ("line_source", 16, 20, "outside_front"), ("crossing_beams", 32, 80, "ray_L1"),
            ("single_shadow", 48, 12, "downstream_center_E"), ("double_shadow", 48, 12, "downstream_center_E")]:
        crossing = prefix == "crossing_beams"
        uniform = invoke("--run.problem=" + prefix, "--run.finalTime=0.04")
        check(f"problem={prefix}_m1 " in uniform and f"width={default_width} order=1 " in uniform
              and marker + "=" in uniform and "amr dimensions=" not in uniform, f"Lost uniform {prefix}")
        for degree in range(1, 5):
            name = f"{prefix}_m{degree}"
            row = records[name]
            check(row["driver"] == "runLiteratureRadiation" and row["default_width"] == default_width
                  and row["default_order"] == 1 and row["modes"] == (["one_beam"] if crossing else [])
                  and row["aliases"] == ([prefix] if degree == 1 else []) and row["distributed_amr"]
                  and row["distributed_amr_layouts"] == ["patch", "octree"], f"Wrong capabilities for {name}")
            layout = "octree" if degree % 2 else "patch"
            mode = {"run.mode": "one_beam"} if crossing and degree <= 2 else {}
            fields = fixed(invoke, prefix if degree == 1 else name, 20, layout, **mode)
            check(fields["problem"] == name and fields["order"] == "1" and fields["angular_degree"] == str(degree)
                  and fields["dimensions"] == "2" and fields["layout"] == layout and fields["nx"] == "20"
                  and int(fields["ny"]) == ny and fields["stepping"] == "synchronized" and int(fields["steps"]) > 0
                  and int(fields["finest_level"]) == 1 and math.isfinite(float(fields[marker]))
                  and abs(float(fields["energy_residual"])) < 1e-9, f"Wrong planar FV1 result for {name}")
    reject_common(invoke, "crossing_beams_m4", "single_shadow")
    for width in (258, 2147483647):
        fixed(invoke, "crossing_beams", width, rejection="grid.cellsPerAxis <= 256")
    fixed(invoke, "line_source", 20, rejection="--output.interval requires", **{"output.interval": 1})
    fixed(invoke, "line_source", 20, rejection="Adaptive periodic radiation requires FV", **{"run.mode": "one_beam"})


def check_volume(records, invoke, check):
    for prefix, degrees in (("crossing_beams", 4), ("single_shadow", 3), ("double_shadow", 4)):
        crossing = prefix == "crossing_beams"
        uniform = invoke(f"--run.problem={prefix}_3d", "--run.finalTime=0.0001")
        check(f"problem={prefix}_3d_m1 " in uniform and "width=16 order=1 " in uniform
              and "radiation_integral=" in uniform and "volume_m1 " not in uniform, f"Lost uniform {prefix}_3d")
        for degree in range(1, degrees + 1):
            name = f"{prefix}_3d_m{degree}"
            row = records[name]
            alias = f"{prefix}_m{degree}_3d"
            aliases = {alias, prefix + "_3d"} if degree == 1 else {alias}
            check(row["driver"] == "runVolumeRadiation" and row["default_width"] == 16
                  and row["default_order"] == 1 and row["modes"] == (["one_beam"] if crossing else [])
                  and set(row["aliases"]) == aliases and row["distributed_amr"]
                  and row["distributed_amr_layouts"] == ["patch", "octree"], f"Wrong capabilities for {name}")
            width, layout = (20, "patch") if degree == 1 else (10, "octree")
            mode = {"run.mode": "one_beam"} if crossing and degree % 2 == 0 else {}
            fields = fixed(invoke, alias, width, layout, marker=f"volume_m{degree} ", **mode)
            transverse = (3 * width + 2) // 5
            ny, nz = (4 * width, width) if crossing else (transverse, transverse)
            # Each illuminated crossing aperture tags one inlet tile. A
            # screen instead refines one transverse tile along the whole x axis.
            block = 4 if layout == "patch" else 2
            tagged = (1 if mode else 2) * block**3 if crossing else width * block**2
            fine, cells = int(fields["fine_cells"]), int(fields["cells"])
            check(fields["problem"] == name and fields["order"] == "1" and fields["backend"] == "cpu"
                  and (int(fields["nx"]), int(fields["ny"]), int(fields["nz"])) == (width, ny, nz)
                  and fine == 8 * tagged < cells and 8 * (cells - width * ny * nz) == 7 * fine
                  and int(fields["steps"]) > 0 and float(fields["radiation_integral"]) > 0
                  and abs(float(fields["energy_residual"])) < 1e-8, f"Wrong Cartesian FV1 result for {name}")
    reject_common(invoke, "crossing_beams_m3_3d", "double_shadow_3d")
    for width in (66, 2147483647):
        fixed(invoke, "crossing_beams_3d", width, rejection="valid hierarchy")
    fixed(invoke, "double_shadow_3d", 8, rejection="transverse screen width")
    fixed(invoke, "single_shadow_m2_3d", 16, "patch", rejection="transverse screen width")
    for name in ("single_shadow_3d_m4", "line_source_3d_m4"):
        check(name not in records, f"Unexpected Cartesian M4 problem {name}")
        invoke(f"--run.problem={name}", rejection="Unknown problem")
    dg = invoke("--run.problem=crossing-beams-3d-m1", "--grid.cellsPerAxis=8", "--grid.order=3",
                "--run.finalTime=0.0001")
    check("space=P2 time_scheme=SSPRK3" in dg and "volume_m1 " not in dg, "Lost uniform crossing-beams P2")
