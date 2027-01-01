"""Compare mixed AMR nuclear parcels to OctoII's native one-zone integrator.

For fixed-density reference burns and conservative averaging of rho X and rho e see
https://amrex-astro.github.io/Microphysics/docs/dev/burn_cell.html and
https://amrex-astro.github.io/Castro/docs/AMR.html.
"""

import argparse
import csv
import json
import math
import os
from pathlib import Path
import shlex
import subprocess
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tools import physical_constants as pc


WIDTH = 24
BASE_T = 1.e9
BURN_TIME = 1.e-8
HELIUM, CARBON = (2, 4), (6, 12)
PROFILES = ("nuclear_burn.csv", "nuclear_burn.restricted.csv")
LABEL = "octoII.actions.amr_nuclear_burn.us"


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def near(actual, expected, label, atol=0.):
    value = float(actual)
    if not math.isclose(value, expected, rel_tol=5.e-13, abs_tol=atol):
        raise RuntimeError(f"{label}: {value} != {expected}")


def expect(fields, **wanted):
    for key, value in wanted.items():
        require(fields.get(key) == str(value), f"Expected {key}={value} in {fields}")


def rows(log, prefix):
    selected = []
    for line in log.splitlines():
        if line.startswith(prefix):
            fields = [pair.split("=", 1) for pair in line.split() if "=" in pair]
            record = dict(fields)
            require(len(record) == len(fields), f"Duplicate field in {line}")
            selected.append(record)
    return selected


def single(log, prefix):
    found = rows(log, prefix)
    require(len(found) == 1, f"Expected one {prefix} report, got {len(found)}")
    return found[0]


class Runs:
    def __init__(self, args, root):
        self.driver = str(args.driver.resolve(strict=True))
        self.launch = (None, args.one, args.launcher, args.three)
        self.root = root
        self.references = {}

    def run(self, name, options, sites=1, reject=None, apex=False):
        folder = self.root / name
        folder.mkdir()
        cmd = [*self.launch[sites], self.driver, "--hpx:threads=1", "--hpx:use-process-mask"]
        if sites > 1:
            cmd += [f"--hpx:localities={sites}", "--hpx:ini=hpx.parcel.mpi.enable=1"]
        cmd += [f"--{key}" if value is None else f"--{key}={value}" for key, value in options.items()]
        env = dict(os.environ, OCTOII_CUDA="0", APEX_ENABLE_CUDA="0", APEX_SUSPEND="0",
                   APEX_DISABLE="0" if apex else "1", APEX_SCREEN_OUTPUT="1" if apex else "0",
                   APEX_CSV_OUTPUT="0", APEX_TRACK_CPU_MEMORY="0")
        result = subprocess.run(cmd, cwd=folder, capture_output=True, text=True,
                                errors="replace", env=env)
        log = result.stdout + result.stderr
        (folder / "run.log").write_text(log)
        (folder / "command.json").write_text(json.dumps(dict(command=cmd, status=result.returncode)))
        files = {p.name for p in folder.glob("nuclear_burn*")}
        if reject:
            require(result.returncode == 1 and "octoII: " in log and reject in log and
                    not rows(log, "network=") and not rows(log, "steps=") and not files,
                    f"{name}: expected rejection {reject!r}, got {result.returncode}\n{log[-1800:]}")
        else:
            require(result.returncode == 0, f"{name}: exit {result.returncode}\n{log[-1800:]}")
            profiles = options.get("output.enabled") == "true"
            require(files == (set(PROFILES) if profiles else set()), f"{name}: files {files}")
        return result.stdout if apex or "run.catalog" in options else log

    def burn(self, rho, fuel, temperature):
        key = rho, fuel, temperature
        if key not in self.references:
            log = self.run(f"native_{len(self.references)}", burn_options(*key))
            setup = single(log, "problem=")
            expect(setup, problem="nuclear_burn", width=1, order=1)
            near(setup["final_time"], BURN_TIME, "one-zone duration")
            require(not rows(log, "amr ") and not rows(log, "owner="), "Native burn became adaptive")
            state = single(log, "network=")
            near(state["density"], rho, "one-zone density")
            nuclei, xn = species(log)
            check_mix(nuclei, xn, state["Ye"], "one-zone")
            self.references[key] = (state, nuclei, xn)
        return self.references[key]


def burn_options(rho, fuel, temperature=BASE_T):
    return {"run.problem": "nuclear_burn", "burn.density": rho, "burn.temperature": temperature,
            "burn.fuel": fuel, "run.finalTime": BURN_TIME, "output.enabled": "false"}


def mesh(layout):
    opts = {"amr.layout": layout, "amr.levels": 1, "amr.ratio": 2, "grid.order": 1,
            "grid.cellsPerAxis": WIDTH, "amr.threshold": .5, "amr.subcycle": "false",
            "amr.regridInterval": 0, "amr.partition": "level"}
    if layout == "octree":
        opts["amr.blockSize"] = 4
    return opts


def species(log):
    report = rows(log, "Z=")
    nuclei = [(int(r["Z"]), int(r["A"])) for r in report]
    require(len(set(nuclei)) == len(nuclei) and all(0 <= z <= a and a for z, a in nuclei)
            and HELIUM in nuclei and CARBON in nuclei, f"Invalid network inventory: {nuclei}")
    return nuclei, [float(r["X"]) for r in report]


def check_mix(nuclei, xn, ye, label):
    require(len(xn) == len(nuclei) and all(0 <= x <= 1 for x in xn), f"{label}: invalid X")
    near(math.fsum(xn), 1., f"{label}: mass fraction sum", 1.e-12)
    near(ye, math.fsum(x*z/a for x, (z, a) in zip(xn, nuclei)), f"{label}: electron fraction")


def read_table(path, header, count):
    with path.open(newline="") as stream:
        data = csv.reader(stream)
        require(next(data) == header, f"{path}: column order")
        table = [list(map(float, row)) for row in data]
    require(len(table) == count and all(len(row) == len(header) and all(map(math.isfinite, row))
                                        for row in table), f"{path}: bad dimensions or nonfinite values")
    return table


def composition(actual, expected, label):
    for slot, (value, ref) in enumerate(zip(actual, expected)):
        near(value, ref, f"{label}: X{slot}", 1.e-25)


def integral(leaves, field):
    return math.fsum(row[2] * row[3] * row[field] for row in leaves)


def profiles(runs, folder, rho, fuel, layout, nuclei, network):
    names = [f"X{i}" for i in range(len(nuclei))]
    # Fixed W24 geometries, independent of the runtime mesh and its cell counts.
    refined = range(8, 16) if layout == "octree" else range(4, 20)
    leaves = read_table(folder / PROFILES[0],
                        ["x", "level", "dx", "density", "initial_temperature", "temperature",
                         "delta_e", "Ye", *names], WIDTH + len(refined))
    parents = read_table(folder / PROFILES[1], ["x", "dx", "density", "delta_e", "Ye", *names], WIDTH)
    at = 0
    for i, parent in enumerate(parents):
        level = int(i in refined)
        count = 1 << level
        dx = 1 / (count * WIDTH)
        children = leaves[at:at+count]
        at += count
        for j, row in enumerate(children):
            x = (i + (j + .5) / count) / WIDTH
            label = f"{folder.name}: parent {i}, child {j}"
            near(row[0], x, f"{label}: center")
            require(row[1] == level, f"{label}: level")
            near(row[2], dx, f"{label}: width")
            near(row[3], rho, f"{label}: density")
            near(row[4], BASE_T * (1 + max(0., .25 - abs(x - .5))), f"{label}: initial T")
            # Use the round-tripped input to avoid changing the ODE initial value by one ulp.
            state, ids, xn = runs.burn(rho, fuel, row[4])
            expect(state, network=network)
            require(ids == nuclei, f"{label}: network slots differ")
            near(row[5], float(state["temperature"]), f"{label}: final T")
            near(row[6], float(state["delta_e"]), f"{label}: specific heat release")
            near(row[7], float(state["Ye"]), f"{label}: Ye")
            check_mix(nuclei, row[8:], row[7], label)
            composition(row[8:], xn, label)
        label = f"{folder.name}: restriction to {i}"
        near(parent[0], (i + .5) / WIDTH, f"{label}: center")
        near(parent[1], 1 / WIDTH, f"{label}: width")
        mass = math.fsum(c[2] * c[3] for c in children)
        near(parent[1] * parent[2], mass, f"{label}: mass")
        near(parent[3], integral(children, 6) / mass, f"{label}: heat")
        near(parent[4], integral(children, 7) / mass, f"{label}: Ye")
        check_mix(nuclei, parent[5:], parent[4], label)
        composition(parent[5:], [integral(children, k+8) / mass for k in range(len(nuclei))], label)
    require(at == len(leaves) and len({r[6] for r in leaves}) >= 3, "Missing distinct parcel histories")
    return leaves


def ownership(log, sites, layout, leaves, count, output):
    owners = rows(log, "owner=")
    if sites == 1:
        require(not rows(log, "localities=") and not owners, "Unexpected distributed reports")
        return
    # Level partition in one dimension cuts the x-ordered patches at the
    # closest load boundary, taking the left side in a midpoint tie.
    if layout == "octree":
        loads = [(16, 4), (16, 4)] if sites == 2 else [(12, 3), (12, 3), (8, 2)]
    else:
        loads = [(36, 2), (4, 1)] if sites == 2 else [(4, 1), (32, 1), (4, 1)]
    require(len(owners) == sites, f"Missing or duplicate owners: {owners}")
    start = size = 0
    for rank, (cells, patches) in enumerate(loads):
        owned = leaves[start:start+cells]
        start += cells
        fine = sum(int(row[1]) for row in owned)
        expect(owners[rank], owner=rank, cells=cells, fine_cells=fine,
               restricted_cells=cells-fine//2)
        near(owners[rank]["heat"], integral(owned, 6), f"Owner {rank} heat")
        if rank:
            # Request and reply headers, six bytes of geometry per patch,
            # then either leaf data or patch sums of the restricted state.
            doubles = (3+count)*cells if output else (2+count)*patches
            size += 21 + 6*patches + 8*doubles
    require(start == len(leaves), "Owner ranges do not cover the mesh")
    remote = leaves[loads[0][0]:]
    fine = sum(int(row[1]) for row in remote)
    traffic = single(log, "localities=")
    expect(traffic, localities=sites, halo_bytes=0, halo_buffers=0,
           transfer_bytes=size, transfer_buffers=2*(sites-1), remote_cells=len(remote),
           remote_fine_cells=fine, remote_restricted_cells=len(remote)-fine//2)
    near(traffic["remote_heat"], integral(remote, 6), "remote heat")
    return traffic


def verify(log, layout, sites, rho, initial, nuclei, leaves, output):
    setup = single(log, "problem=")
    expect(setup, problem="nuclear_burn", width=WIDTH, order=1)
    near(setup["final_time"], BURN_TIME, "AMR duration")
    expect(single(log, "amr "), dimensions=1, layout=layout,
           patches=8 if layout == "octree" else 3, cells=len(leaves), finest_level=1,
           layout_changes=0, stepping="synchronized", fine_steps=1, cell_updates=len(leaves))
    state = single(log, "steps=")
    expect(state, steps=1, network="aprox13", fine_cells=2*(len(leaves)-WIDTH),
           restricted_cells=WIDTH)
    near(state["density"], rho, "density")
    mass = math.fsum(row[2]*row[3] for row in leaves)
    near(mass, rho, "unit-slab mass")
    near(state["initial_mass"], mass, "initial mass")
    near(state["mass"], mass, "final mass")
    near(state["heat"], integral(leaves, 6), "heat per unit area")
    near(state["Ye"], integral(leaves, 7) / mass, "mass-weighted Ye")
    ids, xn = species(log)
    require(nuclei == ids, "Network slot order changed")
    start = [float(r["initial_X"]) for r in rows(log, "Z=")]
    composition(start, [initial.get(key, 0.) for key in ids], "initial mixture")
    check_mix(ids, start, state["initial_Ye"], "initial mean")
    check_mix(ids, xn, state["Ye"], "final mean")
    composition(xn, [integral(leaves, k+8) / mass for k in range(len(ids))], "global mean")
    return ownership(log, sites, layout, leaves, len(ids), output)


def exercise(runs, layout, mixed=False, apex=False):
    rho, fuel = (2.e7, "{{0.98,He-4},{0.02,C-12}}") if mixed else (1.e7, "He-4")
    initial = {HELIUM: .98, CARBON: .02} if mixed else {HELIUM: 1.}
    state, nuclei, xn = runs.burn(rho, fuel, BASE_T)
    expect(state, network="aprox13")
    require(len(nuclei) == 13 and all(2*z == a for z, a in nuclei), "Expected aprox13 isotopes")
    if not mixed:
        # Independent short-time triple-alpha energy scale from tests/test_nuclear.cpp.
        consumed = 1 - xn[nuclei.index(HELIUM)]
        q = 7.275 * pc.MOLAR_ENERGY_PER_MEV / 12
        require(consumed > 0 and xn[nuclei.index(CARBON)] > 0 and
                float(state["temperature"]) > BASE_T and
                math.isclose(float(state["delta_e"]) / consumed, q, rel_tol=.05),
                "Native triple-alpha reference failed")

    tag = layout + ("_mix" if mixed else "_he")
    for sites in (1, 2, 3):
        opts = dict(burn_options(rho, fuel), **mesh(layout))
        opts["amr.distributed"] = str(sites > 1).lower()
        opts["output.enabled"] = "true"
        name = f"{tag}_{sites}"
        log = runs.run(name, opts, sites)
        folder = runs.root / name
        if sites == 1:
            reference = folder
            leaves = profiles(runs, reference, rho, fuel, layout, nuclei, state["network"])
        else:
            for file in PROFILES:
                require((folder / file).read_bytes() == (reference / file).read_bytes(),
                        f"{name}: {file} differs from serial")
        verify(log, layout, sites, rho, initial, nuclei, leaves, True)
        if not mixed:
            opts["output.enabled"] = "false"
            quiet = runs.run(name + "_quiet", opts, sites)
            verify(quiet, layout, sites, rho, initial, nuclei, leaves, False)
            if apex and sites == 2:
                profiled = runs.run(name + "_apex", opts, sites, apex=True)
                verify(profiled, layout, sites, rho, initial, nuclei, leaves, False)
                counters = [line.split() for line in profiled.splitlines() if LABEL in line]
                require(LABEL not in quiet and len(counters) == 1 and LABEL in counters[0],
                        f"{name}: expected one remote action counter, got {counters}")
                require(counters[0][:3] == [LABEL, ":", "1"], f"{name}: remote count {counters}")
                for prefix in ("problem=", "amr ", "steps=", "owner=", "localities=", "Z="):
                    require(rows(quiet, prefix) == rows(profiled, prefix),
                            f"{name}: profiling changed {prefix} report")
        print(f"{name} matched {len(leaves)} leaves and {WIDTH} restricted cells", flush=True)


def gates(runs):
    opts = dict(burn_options(1.e7, "He-4"), **mesh("octree"))
    opts["output.enabled"] = "true"
    for key, value, reason in [
        ("amr.levels", 2, "AMR requires amr.levels=1"),
        ("amr.ratio", 3, "AMR requires amr.levels=1"),
        ("amr.partition", "domain", "AMR requires amr.levels=1"),
        ("amr.subcycle", "true", "synchronized steps"),
        ("amr.regridInterval", 2, "synchronized steps"),
        ("grid.order", 2, "AMR requires grid.order=1"),
        ("checkpoint.interval", 1, "AMR does not support checkpoints"),
        ("checkpoint.restart", "missing.chk.h5", "AMR does not support checkpoints"),
        ("hydro.integrator", "ader", "AMR requires default ideal gas"),
        ("output.interval", 1, "AMR does not support output.interval"),
        ("burn.density", 0, "Invalid nuclear AMR initial state"),
        ("burn.temperature", 0, "Invalid nuclear AMR initial state"),
        ("burn.fuel", "He", "Nuclear fuel requires explicit isotopes"),
        ("run.finalTime", 0, "--run.finalTime must be positive"),
        ("amr.distributed", "true", "at least two HPX localities"),
    ]:
        runs.run("reject_" + key, {**opts, key: value}, reject=reason)
    runs.run("reject_batch", {**opts, "amr.distributed": "true", "amr.batchCycles": 2}, 2,
             reject="synchronized steps")
    runs.run("reject_replicated", opts, 2, reject="requires amr.distributed on multiple localities")


def check(args, root):
    runs = Runs(args, root)
    data = json.loads(runs.run("catalog", {"run.catalog": None, "output.enabled": "false"}))
    record, = [r for r in data["problems"] if r["name"] == "nuclear_burn"]
    require(record["available"] is (not args.unavailable), "Wrong network availability")
    require(record["distributed_amr"] is (not args.unavailable), "Wrong distributed capability")
    if args.unavailable:
        require(data["build"]["nuclear_network"] == "off" and not record["distributed_amr_layouts"],
                "Network-off build advertises nuclear AMR")
        opts = {"run.problem": "nuclear_burn", "output.enabled": "true"}
        runs.run("off_native", opts, reject="Unknown problem")
        for layout in ("patch", "octree"):
            runs.run("off_" + layout, dict(opts, **mesh(layout)),
                     reject="nuclear_burn AMR requires OCTOII_NUCLEAR_NETWORK=aprox13")
        print("Verified network-off catalog, native and both AMR dispatch gates")
        return
    require(data["build"]["nuclear_network"] == "aprox13" and
            sorted(record["distributed_amr_layouts"]) == ["octree", "patch"],
            "Expected aprox13 for both layouts")
    exercise(runs, "octree", apex=args.apex)
    exercise(runs, "patch")
    exercise(runs, "patch", mixed=True)
    gates(runs)
    print(f"Verified {len(runs.references)} native controls, 1/2/3 sites and rejection gates")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("driver", type=Path)
    parser.add_argument("--one", type=shlex.split, default=[])
    parser.add_argument("--launcher", type=shlex.split, help="two-locality HPX launcher")
    parser.add_argument("--three", type=shlex.split, help="three-locality HPX launcher")
    parser.add_argument("--unavailable", action="store_true", help="check a network-off build")
    parser.add_argument("--apex", action="store_true", help="check a profiled remote action")
    parser.add_argument("--artifacts", type=Path, help="new directory for logs, commands and profiles")
    args = parser.parse_args()
    if not args.unavailable and (not args.launcher or not args.three):
        parser.error("Both --launcher and --three are required for the distributed proof")
    if args.artifacts:
        args.artifacts.mkdir(parents=True)
        check(args, args.artifacts)
    else:
        with tempfile.TemporaryDirectory(prefix="octoII_burn_") as tmp:
            check(args, Path(tmp))


if __name__ == "__main__":
    main()
