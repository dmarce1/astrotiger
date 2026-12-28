"""Check the installed driver's public catalog against this build's live CLI."""

import json
import os
from pathlib import Path
import subprocess
import sys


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


def check_gaussian_m1(records):
    row = records["gaussian_pulse_m1"]
    check(row["driver"] == "runGaussianM1" and row["default_order"] == 3 and
          row["default_width"] == 256 and row["distributed_amr_layouts"] == ["patch", "octree"]
          and not row["modes"], "Incorrect Gaussian M1 capabilities")
    base = ["--run.problem=gaussian-pulse-m1", "--run.finalTime=0.0001"]
    for extra in ([], ["--hydro.reconstruction=weno"]):
        log = invoke(*base, *extra)
        check("width=256 order=3 " in log and "telegraph_l2_E=" in log and
              "amr dimensions=" not in log, "Lost uniform Gaussian M1")
    for option in ("grid.order=1", "grid.cellsPerAxis=64"):
        invoke(*base, "--" + option, rejection="requires grid.cellsPerAxis=256 and grid.order=3")
    refined = [*base, "--amr.levels=1", "--grid.cellsPerAxis=64"]
    for layout, stepping, extra in [
            ("patch", "subcycle", []),
            ("octree", "synchronized", ["--grid.order=1", "--amr.subcycle=false",
                                        "--radiation.clightRsla=2"])]:
        log = invoke(*refined, f"--amr.layout={layout}", *extra)
        check("width=64 order=1 " in log and f"amr dimensions=1 layout={layout} " in log
              and f"stepping={stepping} " in log, f"Wrong Gaussian M1 AMR path for {layout}")
    log = invoke(*base, "--amr.layout=octree", "--grid.cellsPerAxis=64")
    check("width=64 order=1 " in log and "amr dimensions=1 layout=octree " in log,
          "Zero-level Gaussian M1 octree lost its FV path")
    for option, message in [
            ("grid.order=3", "gaussian_pulse_m1 AMR requires grid.order=1"),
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
    for other in ("gaussian_pulse", "gaussian_pulse_m2", "gaussian_pulse_3d_m1"):
        check(not records[other]["distributed_amr"], other)
        invoke(f"--run.problem={other}", "--amr.levels=1", rejection="AMR and ADER require")


def check_boundary_fv(records, name):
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
    for order, layout, mode in [(1, "patch", []), (2, "octree", ["--run.mode=newtonian"])]:
        log = invoke(*sync, f"--amr.layout={layout}", f"--grid.order={order}",
                     "--run.finalTime=0.01", *mode)
        check(f"case={name} amr=1 " in log and f"order={order} sites=1 " in log, layout)
    for option, message in [
            ("run.mode=srhd", "Unsupported --run.mode"),
            ("grid.order=3", "order 1 or 2"),
            ("grid.boxLength=2", "fixed length 9" if name == "leblanc" else "requires --grid.boxLength=1"),
            ("grid.omega.z=1", "Nonzero grid.omega"),
            ("hydro.integrator=ader", "requires RK"),
            ("hydro.gamma=1.4", "gamma=5/3"),
            ("hydro.eos=helmholtz", "requires RK"),
            ("hydro.species=1", "hydro.species is unavailable"),
            ("hydro.reconstruction=weno", "WENO reconstruction is unavailable"),
            ("gravity.selfGravity=true", "AMR gravity requires"),
            ("amr.distributed=true", "at least two HPX localities"),
            ("amr.partition=morton", "3D partitioning")]:
        invoke(*sync, "--" + option, rejection=message)
    if name == "leblanc":
        invoke(*sync, "--run.finalTime=6.01", rejection="leblanc AMR requires final time at most 6")
    else:
        invoke(*sync, "--run.finalTime=4", rejection="shock would leave")
    for block in (0, 3, 6):
        invoke(*sync, "--amr.layout=octree", f"--amr.blockSize={block}", rejection="even block size")
    invoke(*base, "--amr.levels=10", "--amr.subcycle=false", rejection="valid hierarchy")


def check_unsupported_hydro(records):
    for name in ("noh", "noh_3d", "noh_wall_3d", "leblanc_3d", "double_rarefaction"):
        check(not records[name]["distributed_amr"], name)
        invoke(f"--run.problem={name}", "--amr.levels=1", "--amr.subcycle=false",
               rejection="AMR and ADER require")


def main():
    data = json.loads(invoke("--run.catalog"))
    check(data["schema"] == 1 and data["normalize_hyphens"], "Unexpected schema")
    records = {r["name"]: r for r in data["problems"]}
    check(len(records) == len(data["problems"]), "Duplicate catalog name")
    check(data["distributed_amr_basis"] == "dispatch", "Catalog is not a verification report")
    listed = [line.split() for line in invoke("--run.listProblems").splitlines()[1:] if line]
    available = {k for k, r in records.items() if r["available"]}
    check(len(listed) == len(available) and {r[0] for r in listed} == available, "Listings differ")
    for name, _, width, order, *_ in listed:
        record = records[name]
        check((record["default_width"], record["default_order"]) == (int(width), int(order)), name)
    features = data["build"]["features"]
    optional = {"OCTOII_BUILD_MMS": ["mms_hydro", "mms_radiation", "mms_coupled"],
                "OCTOII_NUCLEAR": ["nuclear_burn"],
                "OCTOII_POISSON_FFTW": ["grhd_poisson_2d", "grhd_poisson_3d"]}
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
    for name in ("noh_wall", "noh_corner", "leblanc"):
        check_boundary_fv(records, name)
    check_unsupported_hydro(records)
    check_gaussian_m1(records)
    for name in ("grrad", "gravity", "dark_matter", "brio_wu"):
        check(not records[name]["distributed_amr"], f"Unverified path for {name}")
    for degree in (1, 4, 16):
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
