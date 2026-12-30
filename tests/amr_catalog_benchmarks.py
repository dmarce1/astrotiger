"""CLI contracts for the static gravity, particle, MMS and parcel benchmarks."""

STATIC = ("gravity", "binary_potential", "gravity_prism", "maclaurin_spheroid")
MMS = ("mms_hydro", "mms_radiation", "mms_coupled")


def verify(data, records, invoke, check):
    features = data["build"]["features"]
    network = data["build"]["nuclear_network"]
    gravity = "OCTOII_DISTRIBUTED_GRAVITY" in features
    mms = "OCTOII_BUILD_MMS" in features

    def record(name, driver, mesh, enabled, available=True):
        row = records[name]
        check(row["driver"] == driver and row["available"] == available, f"Wrong driver for {name}")
        if available:
            check((row["default_width"], row["default_order"]) == mesh, f"Changed uniform mesh for {name}")
        check(row["distributed_amr"] is enabled and row["distributed_amr_layouts"] ==
              (["patch", "octree"] if enabled else []), f"Incorrect AMR support for {name}")

    # The independent Ensman and rotating-star additions have uniform drivers.
    for name in ("ensman_sedov_uniform", "ensman_sedov_wind", "ensman_sedov_exp",
                 "ensman_blowoff_box", "ensman_blowoff_sphere", "ensman_collapse",
                 "ensman_sound_sphere", "ensman_heating_1t", "ensman_heating_2t", "ensman_cooling_1t",
                 "ensman_cooling_2t_scattering", "ensman_cooling_2t_k7", "ensman_cooling_2t_k6",
                 "ensman_cooling_2t_absorbing", "ensman_subcritical_2t", "ensman_supercritical_2t",
                 "ensman_supercritical_1t", "ensman_supercritical_adiabatic"):
        row = records[name]
        check(row["available"] and row["driver"] == "runEnsman" and not row["distributed_amr"], name)
    for profile in ("cooling_scattering", "cooling_k6", "cooling_absorbing", "subcritical", "supercritical", "blast"):
        for degree in range(1, 4):
            name = f"ensman_{profile}_m{degree}"
            row = records[name]
            check(row["available"] and row["driver"] == "runEnsman" and not row["distributed_amr"], name)
    record("grhd_rotating_star", "runTov", (12, 3), False)
    for name in STATIC:
        record(name, "runGravity" if name == "gravity" else "runLiteratureGravity", (32, 2), gravity)
    record("dark_matter", "runDarkMatter", (32, 2), True)
    check(set(records["dark_matter"]["modes"]) == {"wave", "boosted_wave", "sphere", "2lpt"},
          "Lost a particle mode")
    for name in MMS:
        record(name, "runMms", (16, 3), mms, mms)
    record("nuclear_burn", "runNuclearBurn", (1, 1), network == "aprox13", network != "off")

    def fixed(name, reason=None, **settings):
        args = {"amr.levels": 1, "amr.threshold": 0.5, "amr.subcycle": "false", "amr.regridInterval": 0}
        args.update(settings)
        return invoke("--run.problem=" + name, *(f"--{key}={value}" for key, value in args.items()),
                      rejection=reason)

    for name in STATIC:
        if not gravity:
            fixed(name, "OCTOII_DISTRIBUTED_GRAVITY=ON")
            continue
        log = fixed(name.replace("_", "-"), **{"grid.cellsPerAxis": 16, "run.mode": "multipole"})
        check(f"case={name} " in log and "coarse_cells=3584 " in log and "fine_cells=4096 " in log,
              f"Lost mixed static mesh for {name}")
        fixed(name, "requires multipole mode", **{"run.mode": "periodic"})
        fixed(name, "grid.order=2", **{"grid.order": 4})
    if gravity:
        fixed("gravity", "power-of-two width", **{"grid.cellsPerAxis": 8})
        fixed("gravity", "requires 3D multigrid", **{"gravity.solver": "fft"})
        fixed("gravity", "requires multipole mode", **{"run.finalTime": 0.1})
        fixed("gravity_prism", "requires multipole mode", **{"run.mode": "james"})
        fixed("maclaurin_spheroid", "multipoleDegree", **{"gravity.multipoleDegree": 17})
    # Distributed uniform gravity remains a separate path without any levels.
    invoke("--run.problem=gravity", "--amr.distributed=true", rejection="at least two HPX localities")

    wave = {"run.mode": "boosted_wave", "initial.particleCount": 216, "initial.totalMass": 0.01,
            "grid.cellsPerAxis": 8, "run.finalTime": 0.001}
    log = fixed("dark-matter", **wave)
    check("amr_dark_matter " in log and "coarse_cells=448 " in log and "fine_cells=512 " in log,
          "Lost mixed particle dispatch")
    invoke("--run.problem=dark_matter", "--run.mode=boosted_wave", rejection="Unsupported --run.mode=")
    for flag, value, why in [
            ("grid.order", 4, "grid.order=2"), ("grid.cellsPerAxis", 12, "power-of-two width"),
            ("amr.levels", 2, "amr.levels=1"), ("amr.ratio", 4, "amr.ratio=2"),
            ("amr.partition", "morton", "amr.partition=level"), ("amr.subcycle", "true", "synchronized steps"),
            ("amr.regridInterval", 1, "synchronized steps"), ("checkpoint.restart", "absent", "checkpoints"),
            ("checkpoint.interval", 100, "checkpoints"), ("amr.distributed", "true", "at least two HPX localities"),
            ("gravity.solver", "fft", "requires 3D multigrid"), ("rockstar.enabled", "true", "ROCKSTAR"),
            ("initial.particleCount", 0, "bounded particleCount"), ("grid.boxLength", 2, "unit domain")]:
        fixed("dark_matter", why, **{**wave, flag: value})
    fixed("dark_matter", "amr.levels=1", **{"amr.layout": "octree", "amr.levels": 0})

    if mms:
        for name in MMS:
            log = fixed("mms", **{"run.mode": name[4:], "grid.cellsPerAxis": 8,
                                  "amr.layout": "octree", "amr.blockSize": 2, "run.finalTime": 0.001})
            check(f"problem={name} " in log and "width=8 order=1 " in log and
                  "amr dimensions=3 layout=octree " in log and "relative_l2=" in log, f"Lost MMS alias {name}")
            fixed(name, "grid.order 1-4", **{"grid.order": 5})
            fixed(name, "Unsupported --run.mode=", **{"run.mode": name[4:]})
        for method, name in (("rk", "mms_coupled"), ("ader", "mms_hydro")):
            log = invoke("--run.problem=mms", "--grid.cellsPerAxis=8", "--grid.order=2",
                         "--run.finalTime=0.0001", "--hydro.integrator=" + method)
            check(f"problem={name} " in log and "width=8 order=2 " in log and "amr dimensions=" not in log,
                  f"Lost uniform MMS {method} default")
        fixed("mms", "grid.cellsPerAxis 8", **{"grid.cellsPerAxis": 12})
        fixed("mms", "default ideal gas", **{"hydro.integrator": "ader"})
        fixed("mms_hydro", "default radiation", **{"radiation.clightRsla": 2})
        fixed("mms_coupled", "dualEnergy", **{"hydro.dualEnergy.updateSwitch": 0.11})
        fixed("mms_hydro", "dualEnergy", **{"hydro.dualEnergy.pressureSwitch": 0.01})
        fixed("mms_radiation", "checkpoints", **{"checkpoint.interval": 1})
    else:
        for name in (*MMS, "mms"):
            fixed(name, "MMS support is disabled")

    if network == "aprox13":
        zone = invoke("--run.problem=nuclear_burn")
        check("width=1 order=1 " in zone and "network=aprox13 " in zone and "amr dimensions=" not in zone,
              "Lost single-zone nuclear burn")
        for layout, count in (("patch", 40), ("octree", 32)):
            log = fixed("nuclear-burn", **{"amr.layout": layout})
            check("width=24 order=1 " in log and f"amr dimensions=1 layout={layout} " in log and
                  f" cells={count} " in log and "steps=1 network=aprox13 " in log, f"Lost {layout} nuclear burn")
        fixed("nuclear_burn", "grid.order=1", **{"grid.order": 2})
        fixed("nuclear_burn", "[8,16384]", **{"grid.cellsPerAxis": 16388})
        fixed("nuclear_burn", "checkpoints", **{"checkpoint.interval": 1})
        for temperature in (0, 1e11, 1.6e308):
            fixed("nuclear_burn", "Invalid nuclear AMR initial state", **{"burn.temperature": temperature})
    else:
        fixed("nuclear-burn", "OCTOII_NUCLEAR_NETWORK=aprox13")
