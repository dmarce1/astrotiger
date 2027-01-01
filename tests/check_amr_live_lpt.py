#!/usr/bin/env python3
"""Live 2LPT gas + DM through regridding, owner changes and optional Abel cooling.

The full t=18 cases require post-restart regridding and particle migration
during drift. The short Abel control checks the first two cycles, including
an advancing restart on a mixed hierarchy, before the next layout change.
"""

from __future__ import annotations

import argparse
from array import array
import csv
from functools import lru_cache
from io import BytesIO
from itertools import product
import math
import os
from pathlib import Path
import re
import shlex
import subprocess
import tempfile
from typing import NamedTuple

import check_abel_lpt
from check_abel_lpt import BARYON, COLD, INITIAL, LENGTH, check, clocks, near, pc

N, BLOCK = 4, 2
COUNT = 8**3
THRESHOLD = .58
END = 18.
EARLY_END = 2.1968
GAS = ("s_x", "s_y", "s_z", "rho", "eg", "tau")
FRESH = {"gas_density_min", "gas_density_max", "lpt_epoch", "distributed_2lpt",
         "lpt_local_particles", "lpt_remote_particles", "lpt_remote_cells",
         "lpt_deposit_bytes", "lpt_deposit_packets"}


def run(args, path, chemistry, *, restart=None, owners=1):
    end = EARLY_END if args.early_abel else END
    path.mkdir()
    if owners == 1:
        command = [args.driver, "--hpx:threads=1", "--amr.parallel=false"]
    else:
        launch = shlex.split(args.launcher)
        if any(Path(word).name == "hpxrun.py" for word in launch):
            command = [*launch, "-l", str(owners), "-t", "1", "--", args.driver]
        else:
            command = [*launch, args.driver, "--hpx:threads=1",
                       f"--hpx:localities={owners}", "--hpx:ini=hpx.parcel.mpi.enable=1"]
        command += ["--amr.distributed=true", "--amr.parallel=true"]
    command += ["--hpx:use-process-mask", "--run.problem=cosmology_3d", "--run.mode=2lpt",
                "--gravity.solver=multigrid", "--amr.partition=level",
                "--lpt.live=true", "--lpt.hubble=.7", f"--lpt.omegaB={BARYON}", f"--lpt.omegaC={COLD}",
                f"--grid.scale.initial={INITIAL}", f"--grid.boxLength={LENGTH}",
                f"--grid.cellsPerAxis={N}", f"--amr.blockSize={BLOCK}", "--amr.levels=1",
                "--amr.layout=octree", "--amr.subcycle=true", "--amr.regridInterval=1",
                f"--amr.threshold={THRESHOLD}", f"--run.finalTime={end}", "--output.enabled=true",
                "--output.interval=1", "--checkpoint.interval=1"]
    if chemistry:
        command += ["--abel.hydro=true", "--abel.model=modern"]
    # Only the continuation uses a non-cubic count, which cannot seed a
    # fresh lattice. Keep the physical parameters of the .78 control.
    if restart:
        command.append(f"--checkpoint.restart={restart}")
    command += [f"--initial.particleCount={7 if restart else COUNT}", "--lpt.seed=12345678901",
                "--lpt.sigma8=0.78", "--hpx:bind=compact"]
    # The complete stiff chemistry history can take tens of minutes per run.
    timeout = (600 if args.early_abel else 7200) if chemistry else 240
    proc = subprocess.run(command, cwd=path, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          timeout=timeout, env=dict(os.environ, APEX_DISABLE="1", OCTOII_CUDA="0", OMP_NUM_THREADS="1"))
    (path / "driver.log").write_text(proc.stdout)
    print("direct wait", path.name, proc.returncode, flush=True)
    check(proc.returncode == 0, (command, proc.stdout))
    row = {k: float(v) for k, v in re.findall(r"\b(\w+)=([^\s,]+)", proc.stdout)
           if re.fullmatch(r"[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?", v)}
    check(row["final_time"] == end and row["particles"] == COUNT and row["potential_energy"] < 0 and
          row["particle_kinetic"] > 0 and row["cell_updates"] > 0 and row["adot"] > 0, row)
    if restart:
        check(FRESH.isdisjoint(row), row)
    else:
        check(row["gas_density_min"] < row["gas_density_max"] and row["lpt_epoch"] == INITIAL and
              row["distributed_2lpt"] == owners - 1, row)
        near(row["physical_box"], INITIAL * LENGTH)
        near(row["gas_mass"], row["mass"] * LENGTH**3)
        if owners == 2:
            check(row["lpt_local_particles"] == row["lpt_remote_particles"] == COUNT // 2 and
                  row["lpt_remote_cells"] == N**3 // 2 and
                  0 < row["lpt_deposit_packets"] <= row["lpt_deposit_bytes"], row)
    near(row["mass"] * LENGTH**3, row["particle_mass"] * BARYON / COLD)
    near(row["scale_factor"], clocks(INITIAL, end)[0])
    if chemistry:
        near(row["abel_redshift"], 1 / row["scale_factor"] - 1)
        check(row["abel_heat"] != 0, row)
    else:
        check("abel_heat" not in row, row)
    # The driver reports Δ(Egas + Kdm / L³ + aW) for this interval alone.
    # The checkpoint is post-remap. It has no separate remap work ledger.
    work, heat = row["expansion_work"], row.get("abel_heat", 0.)
    limit = 5.e-6 * (abs(work) + abs(heat))
    check(work < 0 and abs(row["total_energy_change"] - heat - work) <= limit, row)
    if chemistry:
        check(abs(row["energy_balance_error"]) <= limit, row)
    if owners == 2:
        check(row["localities"] == 2 and row["poisson_cycles"] > 0 and
              0 < row["remote_poisson_cells"] < row["poisson_cells"] and row["remote_particle_steps"] > 0, row)
        if args.early_abel and restart:
            check(row["layout_changes"] == 0, row)
        else:
            check(row["layout_changes"] > 0, row)
        if not args.early_abel:
            check(row["particle_migrations"] > 0, row)
        for unit in ("bytes", "buffers"):
            check(row["halo_" + unit] > 0 and row["transfer_" + unit] > 0 and
                  0 < row["poisson_" + unit] <= row["gravity_" + unit], row)
        check(row["resident_particles"] == COUNT and row["resident_gas_cells"] == row["cells"], row)
        for field in ("gas_cells", "particles"):
            check(0 < row["console_owned_" + field] < row["resident_" + field], row)
    return row


def snapshot(path, step):
    filename, = path.glob(f"*.{step}.csv")
    rows = []
    with filename.open() as f:
        reader = csv.reader(f)
        check(next(reader) == "id,time,a,mass,x,y,z,px,py,pz".split(","), filename)
        for index, cells in enumerate(reader):
            check(index < COUNT and len(cells) == 10 and cells[0] == str(index), (filename, index))
            row = (index, *map(float, cells[1:]))
            check(all(map(math.isfinite, row)) and row[3] > 0 and
                  all(0 <= x < LENGTH for x in row[4:7]), (filename, index))
            rows.append(row)
    check(len(rows) == COUNT, filename)
    return rows


def checkpoint(path, step):
    filename, = path.glob(f"*.{step}.chk.h5")
    return filename


class Field(NamedTuple):
    kind: str
    shape: tuple
    values: array


def decode(data):
    stream = BytesIO(data)
    tag, na, nd = stream.readline(64).split()
    na, nd = int(na), int(nd)
    check(tag == b"LPT1" and 0 < na <= 256 and 0 < nd <= 32, (tag, na, nd))
    attrs, fields = {}, {}
    remaining = 8 * 1024**2
    for index in range(na + nd):
        header = stream.readline(256)
        check(header.endswith(b"\n"), "missing record header")
        name, kind, size, *dims = header.decode("ascii").split()
        shape = tuple(map(int, dims))
        size = int(size)
        target = attrs if index < na else fields
        check(kind in ("i", "Q", "d", "B") and name not in target, (name, kind))
        check((not shape if index < na else 1 <= len(shape) <= 3)
              and all(1 <= n <= 512 for n in shape), (name, shape))
        values = array(kind)
        check(0 < size <= remaining and size == math.prod(shape) * values.itemsize, (name, size))
        remaining -= size
        raw = stream.read(size)
        check(len(raw) == size, ("truncated field", name))
        values.frombytes(raw)
        check(kind != "d" or all(map(math.isfinite, values)), (name, "nonfinite"))
        target[name] = Field(kind, shape, values)
    check(stream.read(1) == b"", "trailing checkpoint records")
    return attrs, fields


def read_checkpoint(path, step):
    filename = checkpoint(path, step)
    result = subprocess.run([READER, filename], stdout=subprocess.PIPE, timeout=15, check=True)
    return decode(result.stdout)


def field(fields, key, shape, kind="d"):
    item = fields[key]
    check(item.kind == kind and item.shape == shape, (key, item.kind, item.shape, shape))
    return item.values


SIDE = 2 * N // BLOCK


def hierarchy(boxes):
    # One entry per finest block slot. The coarse blocks cover eight slots.
    level, owner = {}, {}
    keys = frozenset(boxes)
    check(len(keys) == len(boxes) and {b[0] for b in boxes} <= {0, 1}, "bad patches")
    groups = [[], []]
    for index, box in enumerate(boxes):
        depth, lo, hi = box[0], box[1:4], box[4:7]
        check(all(y - x == BLOCK and x % BLOCK == 0 and 0 <= x < y <= N << depth
                  for x, y in zip(lo, hi)), box)
        span = 2 >> depth
        starts = [x // BLOCK * span for x in lo]
        region = list(product(*(range(x, x + span) for x in starts)))
        for pos in region:
            check(pos not in level, ("overlap", box))
            level[pos] = depth
        center = [(x + y) * span for x, y in zip(lo, hi)]
        key = sum(((x >> b) & 1) << (3*b + d)
                  for d, x in enumerate(center) for b in range((4*N).bit_length()))
        groups[depth].append((key, index, 1 << depth, region))
    check(len(level) == SIDE**3, "incomplete coverage")

    # amr_partition.hpp splits levels separately unless a nonempty
    # level has fewer patches than sites. Then use one weighted cut.
    if any(len(group) == 1 for group in groups):
        groups = [groups[0] + groups[1]]
    local = 0
    for group in groups:
        if not group:
            continue
        group.sort()
        total = sum(item[2] for item in group)
        # Take the nearer cut, including midpoint ties on site 0.
        split, load = 1, group[0][2]
        while split < len(group) - 1 and 2 * load + group[split][2] <= total:
            load += group[split][2]
            split += 1
        local += split * BLOCK**3
        for i, (_, _, _, region) in enumerate(group):
            for pos in region:
                owner[pos] = int(i >= split)
    check(0 < local < BLOCK**3 * len(boxes), (keys, local))
    remote = 0
    for pos in level:
        for d in range(3):
            neighbor = pos[:d] + ((pos[d] - 1) % SIDE,) + pos[d + 1:]
            remote += level[pos] != level[neighbor] and owner[pos] != owner[neighbor]
    return keys, remote, local, owner


@lru_cache(maxsize=1)
def atomic_weights():
    # The network uses natural H and He from the periodic table and the
    # measured isotope mass for D (see atomMass in src/chemistry.cpp).
    root = Path(check_abel_lpt.__file__).resolve().parents[1]
    table = (root / "include/third_party/mathlib/physics/periodic_table.hpp").read_text()

    def natural(symbol):
        value, = re.findall(r'\{\s*\d+,\s*"' + symbol + r'",\s*"[^"]+",\s*([\d.]+),', table)
        return float(value)

    return natural("H"), natural("He"), pc.DEUTERIUM_RELATIVE_MASS


def dot(x, y):
    check(len(x) == len(y), (len(x), len(y)))
    return math.fsum(a * b for a, b in zip(x, y))


def composition(meta, fields, volume, modes, cells):
    names = b"H,H+,H-,H2,H2+,He,He+,He++,D,D+,HD"
    check(field(fields, "species_composition", (len(names),), "B").tobytes() == names,
          "incorrect modern Abel order")
    check(meta["abel_version"] == 2 and meta["species_count"] == 11 and
          meta["species_mode_count"] == modes, "bad species metadata")
    rho = fields["rho"].values
    partial = field(fields, "species", (11, cells))
    higher = field(fields, "species_modes", (11, modes - 1, cells))
    check(min(partial) >= 0., "negative mean species density")
    absolute = 3e-14 * max(rho[:cells])
    for i, expected in enumerate(rho):
        if i < cells:
            value = math.fsum(partial[i::cells])
        else:
            value = math.fsum(higher[i - cells::(modes - 1) * cells])
        check(abs(value - expected) <= 2e-13 * abs(expected) + (absolute if i >= cells else 0.),
              ("species mode sum", i, value, expected))

    hydrogen, helium, deuterium = atomic_weights()
    h = hydrogen / (hydrogen + deuterium)
    gas_mass = dot(rho[:cells], volume)
    mass = [dot(partial[i:i + cells], volume) / gas_mass for i in range(0, len(partial), cells)]
    near(math.fsum(mass[:5]) + h * mass[10], .759962)
    near(math.fsum(mass[5:8]), .24)
    near(math.fsum(mass[8:10]) + (1 - h) * mass[10], .000038)
    for i in range(cells):
        q = partial[i::cells]
        charge = ((q[1] + .5 * q[4] - q[2]) / hydrogen +
                  (q[6] + 2 * q[7]) / helium + q[9] / deuterium)
        check(charge >= 0., ("negative charge", i))
    return mass[1]


class Frame(NamedTuple):
    time: float
    scale: float
    adot: float
    keys: frozenset
    faces: int
    local: int
    grid: dict
    positions: list
    gas: float
    kinetic: float
    momentum: list
    momentum_scale: list
    ionized: float | None


def inspect(path, step, chemistry, mass, initial):
    filename = checkpoint(path, step)
    attrs, fields = read_checkpoint(path, step)
    meta = {key: item.values[0] for key, item in attrs.items()}
    check(meta["octoII_amr_version"] == 15 and meta["cycle"] == step and
          meta["base_width"] == N and meta["block_size"] == BLOCK and meta["max_level"] == 1 and
          meta["refinement_ratio"] == 2 and meta["amr_threshold"] == THRESHOLD and
          meta["regrid_interval"] == 1 and meta.get("regrid_offset", 0) == 0 and
          meta["gravity_box_length"] == LENGTH and meta["particle_count"] == COUNT and
          meta["omega_baryon"] == BARYON and meta["omega_cold"] == COLD and
          meta["scale_initial"] == INITIAL and meta["contracting"] == 0, filename)
    check(meta["gravity_solver"] == 0 and meta.get("gravity_isolated", 0) == 0 and
          math.isfinite(meta["gravity_constant"]) and meta["gravity_constant"] > 0, filename)
    time, scale, adot = (float(meta[name]) for name in ("time", "scale_factor", "scale_derivative"))
    near(scale, clocks(INITIAL, time)[0])
    h0 = .7 * pc.HUBBLE_UNIT * pc.MEGAPARSEC_LIGHT_CROSSING_TIME
    near(meta["hubble_constant"], h0)
    near(adot, h0 * math.sqrt(meta["omega_radiation"] / scale**2 +
                              (BARYON + COLD) / scale + meta["omega_curvature"] +
                              meta["omega_lambda"] * scale**2))
    check(adot > 0 and scale > INITIAL, filename)
    count = meta["patch_count"]
    check(type(count) is int and 0 < count <= SIDE**3, ("patch count", count))
    table = field(fields, "patches", (count, 7), "i")
    boxes = [tuple(table[i:i + 7]) for i in range(0, len(table), 7)]
    keys, faces, local, owner = hierarchy(boxes)
    volume = [(1. / (N << box[0]))**3 for box in boxes for _ in range(BLOCK**3)]
    near(math.fsum(volume), 1.)
    cells = len(volume)
    check(type(meta["order"]) is int and 1 < meta["order"] <= 512, filename)
    modes = math.comb(meta["order"] + 2, 3)
    for key in GAS:
        field(fields, key, (modes, cells))
    rho = fields["rho"].values[:cells]
    near(dot(rho, volume), mass)
    check(0 < min(rho) < max(rho), filename)
    gas = dot(fields["eg"].values[:cells], volume)
    bodies = field(fields, "particles", (COUNT, 7))
    near(math.fsum(bodies[6::7]), mass * LENGTH**3 * COLD / BARYON)
    rows = snapshot(path, step)
    for i, row in enumerate(rows):
        check(row[1:3] == (time, scale) and row[3] == initial[i][3] and
              tuple(bodies[7*i:7*i + 7]) == row[4:] + (row[3],), (path, step, i))
    kinetic = .5 * math.fsum(r[3] * math.fsum(x*x for x in r[7:]) for r in rows)
    momentum, absolute = [], []
    for axis, key in enumerate(GAS[:3]):
        gas_p = [x * dv for x, dv in zip(fields[key].values[:cells], volume)]
        dm_p = [r[3] * r[7 + axis] / LENGTH**3 for r in rows]
        momentum.append(math.fsum(gas_p) + math.fsum(dm_p))
        absolute.append(math.fsum(map(abs, gas_p)) + math.fsum(map(abs, dm_p)))
    for key in ("species", "species_modes", "species_composition"):
        check((key in fields) == chemistry, (filename, key))
    fraction = composition(meta, fields, volume, modes, cells) if chemistry else None
    return Frame(time, scale, adot, keys, faces, local, owner, [r[4:7] for r in rows],
                 gas, kinetic, momentum, absolute, fraction)


def compare_checkpoint(reference, path, step):
    # Both dictionaries include datatype, shape, and every stored value.
    expected = read_checkpoint(reference, step)
    candidate = read_checkpoint(path, step)
    for left, right in zip(expected, candidate):
        check(left.keys() == right.keys(), (path, step, left.keys() ^ right.keys()))
        for key in left:
            check(left[key] == right[key], (path, step, key))


def compare(reference, path, start, last):
    check(snapshot(reference, start) == snapshot(path, start), (path, start))
    for step in range(start + 1, last + 1):
        compare_checkpoint(reference, path, step)
        check(snapshot(reference, step) == snapshot(path, step), (path, step, "CSV"))


def owners(grid, positions):
    return [grid[tuple(min(int(x * (SIDE / LENGTH)), SIDE - 1) for x in row)] for row in positions]


def check_endpoint(row, final, distributed):
    check(row["scale_factor"] == final.scale and row["adot"] == final.adot and
          row["patches"] == len(final.keys) and row["cells"] == len(final.keys) * BLOCK**3 and
          row["finest_level"] == max(box[0] for box in final.keys), row)
    near(row["energy"], final.gas)
    near(row["particle_kinetic"], final.kinetic)
    if distributed:
        check(row["console_owned_gas_cells"] == final.local and
              row["console_owned_particles"] == owners(final.grid, final.positions).count(0), row)


def check_budget(left, right):
    # Compared runs have the same physical start and end times. Do not
    # charge pre-restart work twice or apply another factor of a to aW.
    for field in ("mass", "particle_mass", "potential_energy", "expansion_work",
                  "total_energy_change", "abel_heat"):
        near(left.get(field, 0.), right.get(field, 0.))
    for field in ("steps", "fine_steps", "layout_changes", "cell_updates"):
        check(left[field] == right[field], (field, left[field], right[field]))


def test(args, root, chemistry):
    reference, parallel = root / "serial", root / "parallel"
    baseline = run(args, reference, chemistry)
    last = int(baseline["steps"])
    if args.early_abel:
        check(chemistry and (baseline["steps"], baseline["layout_changes"], baseline["fine_steps"],
                             baseline["cell_updates"]) == (2, 2, 4, 728), baseline)
    else:
        check(last >= 3 and baseline["steps"] == last, baseline)
    if not chemistry:
        # Archived one-owner .78 run, including the formerly failing second regrid.
        check((last, baseline["layout_changes"], baseline["fine_steps"],
               baseline["cell_updates"]) == (6, 3, 8, 3016), baseline)
    initial = snapshot(reference, 0)
    check(all(row[1:3] == (0., INITIAL) for row in initial), reference)
    near(math.fsum(row[3] for row in initial), baseline["particle_mass"])

    # Start the two continuations at the first mixed synchronized state.
    # The final hierarchy may be completely refined.
    previous = None
    cut = None
    changes = migrations = reassignments = remote_steps = fine_steps = updates = 0
    for step in range(1, last + 1):
        frame = inspect(reference, step, chemistry, baseline["mass"], initial)
        if previous is not None:
            check(frame.time > previous.time and frame.scale > previous.scale, (step, frame.time))
        if cut is not None:
            levels = [int(box[0]) for box in previous.keys]
            coarse = min(levels)
            updates += BLOCK**3 * sum(1 << (level - coarse) for level in levels)
            fine_steps += 1 << (max(levels) - coarse)
            changes += frame.keys != previous.keys
            # ParticleBatch::route counts the starting population on
            # non-console sites before the positive drift. Test crossings
            # in that SAME partition: a regrid alone is not a migration.
            before = owners(previous.grid, previous.positions)
            after = owners(previous.grid, frame.positions)
            remote = sum(before)
            check(0 < remote < COUNT, (step, remote))
            remote_steps += remote
            migrations += sum(x != y for x, y in zip(before, after))
            repartitioned = owners(frame.grid, frame.positions)
            reassignments += sum(x != y for x, y in zip(after, repartitioned))
        elif step < last and {box[0] for box in frame.keys} == {0, 1}:
            cut, mixed = step, frame
            check(mixed.faces > 0, ("no cross-owner coarse/fine interface", cut))
        previous = frame
    check(cut is not None, "no mixed restart state")
    if args.early_abel:
        check((cut, changes, remote_steps, reassignments, migrations) == (1, 0, 182, 0, 0),
              (cut, changes, remote_steps, reassignments, migrations))
    else:
        check(changes > 0 and migrations > 0, (cut, changes, migrations))
    final = previous
    near(final.time, EARLY_END if args.early_abel else END)
    # Use the driver's relative momentum tolerance without a unit floor.
    # Net momenta can nearly cancel, so scale by the absolute contributions.
    drift = [abs(x - y) for x, y in zip(final.momentum, mixed.momentum)]
    scale = list(map(max, mixed.momentum_scale, final.momentum_scale))
    check(all(x <= 1.e-9 * s for x, s in zip(drift, scale)), ("combined momentum", drift, scale))
    check_endpoint(baseline, final, False)
    if chemistry:
        check(mixed.ionized != final.ionized, "H+ did not evolve")

    both = run(args, parallel, chemistry, owners=2)
    check_budget(baseline, both)
    check_endpoint(both, final, True)
    compare(reference, parallel, 0, last)

    # Independently restore from each uninterrupted history. Neither
    # continuation may regenerate a lattice or just re-emit the endpoint.
    forward, back = root / "one_to_two", root / "two_to_one"
    two = run(args, forward, chemistry, restart=checkpoint(reference, cut), owners=2)
    one = run(args, back, chemistry, restart=checkpoint(parallel, cut))
    check_budget(one, two)
    for path, report, distributed in ((forward, two, True), (back, one, False)):
        check(report["steps"] == last and report["scale_factor"] > mixed.scale and
              report["layout_changes"] == changes and report["fine_steps"] == fine_steps and
              report["cell_updates"] == updates, report)
        check_endpoint(report, final, distributed)
        compare(reference, path, cut, last)

    check(two["particle_migrations"] == migrations and two["remote_particle_steps"] == remote_steps,
          (migrations, remote_steps, two))
    # No cycle-zero checkpoint stores the initial partition. Only bound
    # the fresh prefix, independently of the exactly reconstructed tail.
    prefix_migrations = both["particle_migrations"] - two["particle_migrations"]
    prefix_remote = both["remote_particle_steps"] - two["remote_particle_steps"]
    check(0 <= prefix_migrations <= cut * COUNT and 0 <= prefix_remote <= cut * COUNT,
          (cut, prefix_migrations, prefix_remote))
    print(f"live 2LPT MG 1,2,1->2,2->1 Abel={chemistry} cycles={last} a={final.scale} "
          f"mixed_cycle={cut} coarse_fine_faces={mixed.faces} tail_regrids={changes} "
          f"tail_migrations={migrations} tail_repartitioned={reassignments} remote_particle_steps={remote_steps} "
          f"tail_dEgas={final.gas - mixed.gas} tail_dKdm={(final.kinetic - mixed.kinetic) / LENGTH**3}")
    print(f"tail_abs_dP={drift} momentum_scale={scale} "
          f"bounded_prefix_migrations={prefix_migrations} bounded_prefix_remote={prefix_remote} "
          f"prefix_upper_bound={cut * COUNT}")
    for interval, report in (("full", both), ("tail", two)):
        print(f"{interval} gravity_bytes={report['gravity_bytes']:.0f} "
              f"gravity_buffers={report['gravity_buffers']:.0f} poisson_bytes={report['poisson_bytes']:.0f} "
              f"poisson_buffers={report['poisson_buffers']:.0f} remote_cells={report['remote_poisson_cells']:.0f}")
        work, heat = report["expansion_work"], report.get("abel_heat", 0.)
        delta = report["total_energy_change"]
        print(f"{interval} delta={delta} expansion={work} heat={heat} residual={delta - work - heat}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("driver", type=lambda path: str(Path(path).resolve(strict=True)))
    parser.add_argument("--launcher", required=True, help="two-locality HPX launcher")
    parser.add_argument("--chemistry", choices=("none", "modern", "both"), default="both")
    parser.add_argument("--early-abel", action="store_true", help="only the two-cycle modern Abel comparison")
    parser.add_argument("--reader", required=True, type=lambda p: Path(p).resolve(strict=True))
    parser.add_argument("--retain", type=Path, help="keep each history in a new private directory")
    args = parser.parse_args()
    if args.early_abel and args.chemistry != "modern":
        parser.error("--early-abel requires --chemistry modern")
    READER = args.reader
    if not shlex.split(args.launcher):
        parser.error("supply a two-locality launcher")
    for enabled in (False, True):
        if args.chemistry == "both" or enabled == (args.chemistry == "modern"):
            if args.retain:
                target = args.retain.resolve() / ("modern" if enabled else "none")
                target.mkdir(mode=0o700, parents=True)
                test(args, target, enabled)
            else:
                with tempfile.TemporaryDirectory(prefix="amr_live_lpt_") as directory:
                    test(args, Path(directory), enabled)
