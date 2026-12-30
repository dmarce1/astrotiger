#!/usr/bin/env python3
"""Audit periodic M1 diffusion through the actual CLI and both Silo series."""

import argparse
from array import array
import ctypes as ct
import hashlib
import itertools
import math
import os
from pathlib import Path
import shlex
import subprocess
import tempfile

BASE = "radiation_diffusion"
N = 16
CHI = N * 1.e4
WAVE = 2 * math.pi
STOP = .05
FIELDS = ("Fx", "Fy", "Fz", "E")


def check(ok, detail):
    if not ok:
        raise AssertionError(detail)


# Prefixes from the public silo.h DBquadmesh / DBquadvar C API. Test
# the mesh and variable metadata before accessing their double arrays.
Int = ct.c_int
Ptr = ct.c_void_p
Triple = Int * 3
DB_DOUBLE = 20


class Mesh(ct.Structure):
    _fields_ = [
        ("ids", Triple), ("name", Ptr), ("cycle", Int), ("system", Int),
        ("order", Int), ("stride", Triple), ("kind", Int), ("face", Int),
        ("planar", Int), ("coords", Ptr * 3), ("datatype", Int),
        ("time", ct.c_float), ("dtime", ct.c_double), ("bounds", ct.c_float * 12),
        ("labels_units", Ptr * 6), ("ndims", Int), ("nspace", Int),
        ("nnodes", Int), ("dims", Triple),
    ]


class Variable(ct.Structure):
    _fields_ = [
        ("id", Int), ("name", Ptr), ("units", Ptr), ("label", Ptr),
        ("cycle", Int), ("meshid", Int), ("vals", ct.POINTER(Ptr)),
        ("datatype", Int), ("nels", Int), ("nvals", Int), ("ndims", Int),
        ("dims", Triple), ("order", Int),
    ]


def open_silo():
    # Silo's HDF5 driver can require C++ runtime symbols at load time.
    ct.CDLL("libstdc++.so.6", mode=ct.RTLD_GLOBAL)
    silo = ct.CDLL(os.environ.get("OCTOII_TEST_SILO", "libsiloh5.so"))
    for name, result, params in (
            ("DBOpenReal", Ptr, [ct.c_char_p, Int, Int]),
            ("DBClose", Int, [Ptr]),
            ("DBGetQuadmesh", ct.POINTER(Mesh), [Ptr, ct.c_char_p]),
            ("DBGetQuadvar", ct.POINTER(Variable), [Ptr, ct.c_char_p]),
            ("DBFreeQuadmesh", None, [ct.POINTER(Mesh)]),
            ("DBFreeQuadvar", None, [ct.POINTER(Variable)])):
        fn = getattr(silo, name)
        fn.restype, fn.argtypes = result, params
    return silo


def doubles(address, length):
    check(address, "missing Silo array")
    values = array("d")
    values.frombytes(ct.string_at(address, 8 * length))
    check(all(map(math.isfinite, values)), "nonfinite Silo data")
    return values


def read_frame(silo, file, cycle, fine):
    width, scale = (8, 32) if fine else (16, 16)
    handle = silo.DBOpenReal(os.fsencode(file), 5, 1)  # DB_UNKNOWN, DB_READ
    check(handle, file)
    result = {}
    try:
        mesh = silo.DBGetQuadmesh(handle, b"mesh")
        check(mesh, file)
        try:
            m = mesh.contents
            check(m.cycle == cycle and m.dtime == (STOP if cycle else 0) and
                  m.kind == 130 and m.datatype == DB_DOUBLE and m.ndims == 3 and
                  tuple(m.dims) == (width + 1,) * 3 and m.nnodes == (width + 1)**3,
                  (file, "mesh", m.cycle, m.dtime, m.kind, tuple(m.dims)))
            for address in m.coords:
                axis = doubles(address, width + 1)
                check(all(x == i / scale for i, x in enumerate(axis)), (file, axis))
        finally:
            silo.DBFreeQuadmesh(mesh)
        for key in FIELDS:
            for mode in range(10):
                name = f"{key}_{mode}"
                var = silo.DBGetQuadvar(handle, name.encode())
                check(var, (file, name))
                try:
                    v = var.contents
                    check(v.datatype == DB_DOUBLE and v.cycle == cycle and v.ndims == 3 and
                          tuple(v.dims) == (width,) * 3 and v.nvals == 1 and
                          v.nels == width**3 and v.vals, (file, name, "shape or type"))
                    result[key, mode] = doubles(v.vals[0], v.nels)
                finally:
                    silo.DBFreeQuadvar(var)
    finally:
        check(silo.DBClose(handle) == 0, file)
    digest = hashlib.sha256()
    for data in result.values():
        digest.update(data)
    print("MODES", file, 40 * width**3, digest.hexdigest(), flush=True)
    return result


def cube(n):
    return itertools.product(range(n), repeat=3)


def index(x, width):
    i, j, k = x
    return (i * width + j) * width + k


def check_projection(coarse, fine):
    # Integrate P0,P1,P2 and cross terms under x -> (x +/- 1)/2.
    # These are the adjoint weights for the three 1D Legendre polynomials.
    modes = ((0, 0, 0), (0, 0, 1), (0, 1, 0), (1, 0, 0), (0, 0, 2),
             (0, 1, 1), (0, 2, 0), (1, 0, 1), (1, 1, 0), (2, 0, 0))
    weights = []
    for child in cube(2):
        matrix = []
        for bit in child:
            sign = 2 * bit - 1
            matrix.append(((1., 0., 0.), (1.5 * sign, .5, 0.), (0., 1.25 * sign, .25)))
        for m, dest in enumerate(modes):
            for q, src in enumerate(modes):
                factor = math.prod(matrix[d][dest[d]][src[d]] for d in range(3)) / 8
                if factor:
                    weights.append((index(child, 8), m, q, factor))
    worst = 0.
    for cell in cube(4):
        offset = index(cell, 8) * 2
        for key in FIELDS:
            parent = [0.] * 10
            for row, m, q, factor in weights:
                parent[m] += factor * fine[key, q][offset + row]
            for m, value in enumerate(parent):
                worst = max(worst, abs(value - coarse[key, m][index(cell, 16)]))
    check(worst < 5.e-14, ("restriction", worst))
    return worst


def moments(base, fine):
    # Do not count the 4^3 covered parents in the composite volume.
    energy, cosine, sine = [], [], [[], [], []]
    extrema = []
    for grids, width, scale in ((base, 16, 16), (fine, 8, 32)):
        if grids is None:
            continue
        vol = scale**-3
        for point in cube(width):
            if scale == 16 and fine is not None and max(point) < 4:
                continue
            j = index(point, width)
            e = grids["E", 0][j]
            phase = WAVE * (sum(point) + 1.5) / scale
            extrema.append(e)
            energy.append(e * vol)
            cosine.append((e - 1) * vol * math.cos(phase))
            for d, key in enumerate(FIELDS[:3]):
                sine[d].append(grids[key, 0][j] * vol * math.sin(phase))
    total, amplitude = math.fsum(energy), math.fsum(cosine)
    check(abs(total - 1) < 5.e-13 and .047 < amplitude < .051, (total, amplitude))
    error = max(abs(3 * CHI * math.fsum(f) / (WAVE * amplitude) - 1) for f in sine)
    check(error < .0005, ("flux error", error))
    return amplitude, min(extrema), max(extrema), error


def initial_profile(data):
    # Independent average of the prescribed cosine/sine at the 3-point
    # tensor Gauss nodes on each original cell.
    amplitude = .1 * (4/9 + 5/9 * math.cos(math.pi * math.sqrt(.6) / N))**3
    worst = 0.
    for point in cube(N):
        j = index(point, N)
        angle = WAVE * (sum(point) + 1.5) / N
        worst = max(worst, abs(data["E", 0][j] - 1 - amplitude * math.cos(angle)))
        for key in FIELDS[:3]:
            worst = max(worst, abs(data[key, 0][j] * 3 * CHI / WAVE - amplitude * math.sin(angle)))
    check(worst < 5.e-14, ("initial projection", worst))


def traffic(report, sites, mixed, silent, steps):
    # Independently divide Morton-ordered 4^3 footprints by leaf count.
    def morton(x):
        return sum(((v >> bit) & 1) << (3 * bit + d)
                   for d, v in enumerate(x) for bit in range(2))

    def weight(x):
        return 512 if mixed and x == (0, 0, 0) else 64

    blocks = sorted(cube(4), key=morton)
    total = remaining = sum(map(weight, blocks))
    owner, loads = {}, []
    for rank in range(sites):
        left = sites - rank
        target, load = 2 * remaining // left, 0
        while len(blocks) >= left and (
                not load or left == 1 or 2 * load + weight(blocks[0]) <= target):
            x = blocks.pop(0)
            owner[x] = rank
            load += weight(x)
        remaining -= load
        loads.append(load)

    # Each coarse donor supplies one trace to four fine mortars. The
    # opposite direction needs one trace per child touching the face.
    peers = set()
    traces = contacts = 0
    for x, src in owner.items():
        for axis, sign in itertools.product(range(3), (-1, 1)):
            y = list(x)
            y[axis] = (x[axis] + sign) % 4
            dest = owner[tuple(y)]
            if dest != src:
                peers.add((src, dest))
                traces += 64 if weight(x) == 512 else 16
                if weight(x) == 512:
                    contacts += 64
    remote = total - loads[0]
    expected = dict(cells=total, fine_cells=512 if mixed else 0, sites=sites,
                    peak_rows=max(loads), remote_mixed=contacts,
                    halo_bytes=traces * 4 * 6 * 8 * 4 * steps,
                    halo_packets=len(peers) * 4 * steps,
                    report_bytes=64 * (sites - 1) + (0 if silent else 2 * 8 * 40 * remote),
                    report_packets=(sites - 1) * (1 if silent else 2),
                    reductions=(3 + 6 * steps + int(not silent)) if sites > 1 else 0)
    check(report["backend"] == "cpu" and abs(float(report["energy_residual"])) < 5.e-13, report)
    check(all(int(report[k]) == v for k, v in expected.items()), (report, expected))
    active = int(report["active_mixed"])
    if sites > 1 and mixed:
        check(0 < active <= contacts * steps * 4, report)
    else:
        check(active == 0, report)


def run(args, root, silo, sites, mode, reference=None, silent=False):
    folder = root / f"{mode}_{sites}{'_silent' if silent else ''}"
    folder.mkdir(parents=True)
    mixed = mode == "mixed"
    steps = 18 if mixed else 9
    command = shlex.split({1: args.one, 2: args.launcher, 3: args.three}[sites])
    command += [str(args.driver.resolve()), "--hpx:threads=1", "--hpx:use-process-mask",
                "--run.problem=" + ("radiation-diffusion" if sites == 2 else BASE),
                f"--run.finalTime={STOP}", f"--output.enabled={str(not silent).lower()}"]
    if mode != "native":
        command += ["--grid.cellsPerAxis=16", "--grid.order=3", "--radiation.clightRsla=1",
                    "--amr.layout=patch", "--amr.levels=1", "--amr.partition=morton",
                    "--amr.regridInterval=0", "--amr.subcycle=false", "--amr.ratio=2",
                    f"--amr.threshold={.5 if mixed else 2}"]
    if sites > 1:
        command += [f"--hpx:localities={sites}", "--hpx:ini=hpx.parcel.mpi.enable=1",
                    "--amr.distributed=true"]
    print("RUN", folder, shlex.join(command), flush=True)
    proc = subprocess.run(command, cwd=folder, text=True, stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT, timeout=180,
                          env=dict(os.environ, APEX_DISABLE="1", OMP_NUM_THREADS="1", OCTOII_CUDA="0"))
    folder.with_suffix(".log").write_text(proc.stdout)
    check(proc.returncode == 0, (folder, proc.stdout))
    lines = [line for line in proc.stdout.splitlines() if line.startswith("steps=")]
    check(len(lines) == 1 and "width=16 order=3 " in proc.stdout, proc.stdout)
    report = dict(item.split("=", 1) for item in lines[0].split() if "=" in item)
    check(int(report["steps"]) == steps and float(report["tau"]) == 1.e4, report)
    if mode != "native":
        traffic(report, sites, mixed, silent, steps)
    else:
        check("fine_cells" not in report, report)
    print("DIAGNOSTICS", folder.name, report, flush=True)
    if silent:
        check(not any(folder.iterdir()), folder)
        return None, report

    names = [BASE, BASE + ".fine"] if mixed else [BASE]
    expected = set()
    for name in names:
        files = [f"{name}.{cycle}.silo" for cycle in (0, steps)]
        index_file = name + ".visit"
        expected.update([index_file] + files)
        check((folder / index_file).read_text().splitlines() == ["!NBLOCKS 1"] + files, name)
    check({p.name for p in folder.iterdir()} == expected, folder)

    frames = {}
    waves = []
    for cycle in (0, steps):
        for name in names:
            data = read_frame(silo, folder / f"{name}.{cycle}.silo", cycle, name != BASE)
            if reference is not None:
                before = reference[cycle, name]
                if mixed:
                    for key in data:
                        check(data[key].tobytes() == before[key].tobytes(),
                              ("owner divergence", folder, name, cycle, key))
                else:
                    error = max(abs(x - y) for key in data for x, y in zip(data[key], before[key]))
                    check(error < 5.e-12, ("native", cycle, error))
                    print("NATIVE", cycle, "max_abs_error", error, flush=True)
            frames[cycle, name] = data
        base, fine = frames[cycle, BASE], frames.get((cycle, BASE + ".fine"))
        if mixed:
            print("RESTRICTION", cycle, check_projection(base, fine), flush=True)
        if not cycle:
            initial_profile(base)
        waves.append(moments(base, fine))
    decay = -CHI * math.log(waves[1][0] / waves[0][0]) / (WAVE**2 * STOP)
    check(abs(decay - 1) < .0005, ("decay", decay, waves))
    for i, key in enumerate(("energy_min", "energy_max"), 1):
        check(abs(float(report[key]) - waves[1][i]) < 1.e-13, (key, report, waves))
    print("WAVE", folder.name, "decay", decay, "flux_error", waves[1][-1], flush=True)
    return frames, report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("driver", type=Path)
    parser.add_argument("--one", default="")
    parser.add_argument("--launcher", required=True)
    parser.add_argument("--three")
    parser.add_argument("--artifacts", type=Path)
    args = parser.parse_args()
    silo = open_silo()
    with tempfile.TemporaryDirectory(prefix="amr_diffusion_") as tmp:
        root = args.artifacts.resolve() if args.artifacts else Path(tmp)
        native, _ = run(args, root, silo, 1, "native")
        run(args, root, silo, 1, "uniform", native)
        del native
        mixed, _ = run(args, root, silo, 1, "mixed")
        for count in ([2, 3] if args.three else [2]):
            _, normal = run(args, root, silo, count, "mixed", mixed)
        _, quiet = run(args, root, silo, count, "mixed", silent=True)
        for key in normal:
            if key not in ("report_bytes", "report_packets", "reductions"):
                check(quiet[key] == normal[key], (key, quiet, normal))
        print("PASS periodic DG3 diffusion", count, "owners, all 40 modes, native and silent",
              flush=True)


if __name__ == "__main__":
    main()
