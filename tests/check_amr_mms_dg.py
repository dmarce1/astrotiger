"""Periodic DG MMS. Check the independent norm, peer payloads and observed rates."""

import argparse
import csv
import filecmp
from functools import lru_cache
from itertools import product
import math
import os
from pathlib import Path
import shlex
import subprocess
import tempfile

from check_amr_mms import (CASES, COUPLED, FIELDS, HYDRO, Measure, NODES, RADIATION, WEIGHTS,
                           check, close, contract, dot, exact, leaves, mesh, neighbors, partition,
                           read_report, rule, traffic)


def powers(order):
    for total in range(order):
        for a in range(total+1):
            for b in range(total+1-a):
                yield a, b, total-a-b


@lru_cache(maxsize=512)
def moment(n, i, degree):
    # Integrate the independent seven-point Fourier interpolant from the
    # FV verifier against each Legendre factor. DLMF 1.8 and 3.5(v).
    if degree == 0:
        return rule(7, n, i)
    weights = [w*(1., x, (3*x*x-1)/2, x*(5*x*x-3)/2)[degree]
               for w, x in zip(WEIGHTS, NODES)]
    points = [(i+.5+.5*x)/n for x in NODES]
    return [sum(w*(1+2*sum(math.cos(math.tau*k*(x-j/7)) for k in range(1, 4)))
                for w, x in zip(weights, points))/14 for j in range(7)]


def quadrature(basis):
    # Five-point Gauss–Legendre rule per axis, DLMF 3.5(v), table 3.5.1.
    axis = [(.5*(1+x), .5*w, (1., x, (3*x*x-1)/2, x*(5*x*x-3)/2))
            for x, w in zip(NODES, WEIGHTS)]
    for (x, wx, px), (y, wy, py), (z, wz, pz) in product(axis, repeat=3):
        yield x, y, z, wx*wy*wz, [px[a]*py[b]*pz[c] for a, b, c in basis]


def norm(path, boxes, case, order, end, n, error):
    basis = list(powers(order))
    fields = (FIELDS[:5]+["tau"] if case != RADIATION else []) + (FIELDS[5:] if case != HYDRO else [])
    columns = [fields.index(FIELDS[f]) for f in CASES[case]]
    expected = ["level", "i", "j", "k"] + [
        f if not m else f"{f}_m{m}" for m in range(len(basis)) for f in fields]
    if order == 4:
        points = list(quadrature(basis))
        squares = [0.]*len(columns)
        reference = [0.]*len(columns)
    else:
        measure = Measure(case, end, n, True)

    @lru_cache(maxsize=256)
    def xy(width, i, j, a, b):
        weights = [x*y for x, y in product(moment(width, i, a), moment(width, j, b))]
        return list(zip(*(contract(weights, measure.data[z::7]) for z in range(7))))

    with path.open(newline="") as stream:
        rows = csv.reader(stream)
        check(next(rows) == expected, path)
        for box in boxes:
            for key in leaves(box):
                row = next(rows)
                check(len(row) == len(expected) and tuple(map(int, row[:4])) == key, key)
                u = list(map(float, row[4:]))
                check(all(map(math.isfinite, u)), key)
                level, i, j, k = key
                width = n << level
                if case != RADIATION:
                    check(u[3] > 0 and u[5] > 0 and 2*u[3]*u[4] > dot(u[:3], u[:3]), key)
                if case != HYDRO:
                    f = fields.index("Fx")
                    check(u[f+3] > math.sqrt(dot(u[f:f+3], u[f:f+3])), key)
                if order == 4:
                    # Square each residual before accumulation. Expanding the
                    # square loses digits for nearly resolved Fourier waves.
                    modes = [u[col::len(fields)] for col in columns]
                    volume = 1/width**3
                    for x, y, z, weight, p in points:
                        ref = exact((end, (i+x)/width, (j+y)/width, (k+z)/width))
                        w = volume*weight
                        for t, f in enumerate(CASES[case]):
                            target = ref[f]
                            delta = dot(p, modes[t])-target
                            squares[t] += w*delta*delta
                            reference[t] += w*target*target
                    continue
                # Orthogonality gives the exact polynomial square. The
                # mixed term uses the independent tensor five-point rule.
                for m, (a, b, c) in enumerate(basis):
                    mass = 1/((2*a+1)*(2*b+1)*(2*c+1))
                    line = moment(width, k, c)
                    for t, col in enumerate(xy(width, i, j, a, b)):
                        coeff = u[m*len(fields)+columns[t]] - (0 if m else measure.shift[t])
                        measure.cross[t] += coeff*(mass*coeff-2*dot(line, col))/width**3
        check(next(rows, None) is None, path)
    if order == 4:
        check(min(squares) > 0 and min(reference) > 0, (squares, reference))
        val = math.sqrt(sum(squares)/sum(reference))
        errs = {FIELDS[f]: math.sqrt(a/b) for f, a, b in zip(CASES[case], squares, reference)}
    else:
        val, errs = measure.finish()
    close(error, val, (path, "independent modal quadrature"), 2.e-10)
    print("NORM", path.parent.name, val, errs, flush=True)


def work(r, case, sites, boxes, n, mixed, silent, order):
    stages = ((3, 4, 6) if case == COUPLED else (2, 3, 10))[order-2]
    steps = int(r["steps"])
    modes = math.comb(order+2, 3)
    surface = math.comb(order+1, 2)
    fields = len(CASES[case])
    count = fields + int(case != RADIATION)
    cells = n**3*(15 if mixed else 8)//8
    remote, ghosts, peers, faces, seams, cuts = traffic(n, boxes, sites) if sites > 1 else (0,)*6
    sides = {}
    if sites > 1:
        owners = partition(boxes, sites)
        for x, src in owners.items():
            for axis in range(3):
                for y, _ in neighbors(n, x, axis, 1):
                    dest = owners[y]
                    if dest != src:
                        sides.setdefault((x, dest), set()).add((axis, 1))
                        sides.setdefault((y, src), set()).add((axis, -1))
    payload = sum(surface if len(v) == 1 else modes for v in sides.values())
    check(not ghosts or payload < modes*ghosts, (payload, ghosts))
    reply = (60+8*(7+2*fields))*(sites-1) + (0 if silent else 8*modes*count*remote)
    expected = dict(localities=sites, cells=cells, resident_cells=cells, patches=len(boxes),
                    finest_level=int(mixed), fine_cells=n**3 if mixed else 0,
                    retries=0, fine_steps=steps*int(mixed), cell_updates=cells*steps,
                    dg_order=order, modes=modes, stages=stages, remote_cells=remote,
                    remote_updates=steps*remote, ghost_cells=ghosts, remote_faces=faces,
                    remote_periodic=seams, remote_mixed=cuts, report_bytes=reply,
                    halo_bytes=steps*stages*8*count*payload, halo_buffers=steps*stages*peers,
                    transfer_bytes=reply+14*(sites-1), transfer_buffers=2*(sites-1))
    for name, val in expected.items():
        check(int(r[name]) == val, (name, val, r))
    active = int(r["active_mixed"])
    check(0 < active <= steps*stages*cuts if sites > 1 else active == 0, r)


def run(args, root, case, order, layout, sites=1, n=8, mixed=True, end=.0015,
        silent=False, ref=None, apex=False, ratio=1):
    tag = f"{layout or 'native'}_{n}_{sites}_{int(mixed)}_{end}_{ratio}_{int(silent)}_{int(apex)}"
    folder = root / tag
    folder.mkdir(parents=True)
    launcher = (args.one, args.launcher, args.three)[sites-1]
    cmd = shlex.split(launcher)+[str(args.driver.resolve()), "--hpx:threads=1", "--hpx:use-process-mask",
        "--run.problem="+(case, case.replace("_", "-"), "mms")[sites-1],
        f"--grid.cellsPerAxis={n}", f"--grid.order={order}", f"--run.finalTime={end}",
        f"--output.enabled={str(not silent).lower()}", f"--radiation.clightRsla={ratio}"]
    if layout:
        cmd += [f"--amr.layout={layout}", "--amr.levels=1", "--amr.ratio=2",
                "--amr.partition=level", "--amr.subcycle=false", "--amr.regridInterval=0",
                f"--amr.threshold={.5 if mixed else 2}"]
        if layout == "octree":
            cmd.append("--amr.blockSize=2")
    if sites == 3:
        cmd += ["--run.mode="+case[4:]]
    if sites > 1:
        cmd += [f"--hpx:localities={sites}", "--hpx:ini=hpx.parcel.mpi.enable=1",
                "--amr.distributed=true"]
    env = dict(os.environ, APEX_DISABLE="0" if apex else "1", APEX_SCREEN_OUTPUT="1" if apex else "0",
               APEX_SUSPEND="0", APEX_TRACK_CPU_MEMORY="0", APEX_CSV_OUTPUT="0", APEX_ENABLE_CUDA="0",
               OCTOII_CUDA="0", OMP_NUM_THREADS="1")
    print("RUN", case, order, tag, shlex.join(cmd), flush=True)
    proc = subprocess.run(cmd, cwd=folder, text=True, stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT, env=env, timeout=300)
    (root/(tag+".log")).write_text(proc.stdout)
    check(proc.returncode == 0, (tag, proc.returncode, proc.stdout))
    check(("octoII.action.amrMmsWorker_action.us" in proc.stdout) == apex, tag)
    r = read_report(proc.stdout, "steps=")
    error, steps = float(r["relative_l2"]), int(r["steps"])
    check(steps > 0 and 0 < error < 1, r)
    csv_path = folder/(case+".csv")
    check(set(folder.iterdir()) == ({csv_path} if layout and not silent else set()), folder)
    if ref:
        check(steps == ref[0], (tag, r, ref))
        close(error, ref[1], tag, 5.e-12)
    if layout:
        for prefix in ("amr dimensions=", "localities=", "dg_order="):
            r.update(read_report(proc.stdout, prefix))
        boxes = list(mesh(n, layout, mixed))
        check(float(r["time"]) == end and r["layout"] == layout, r)
        work(r, case, sites, boxes, n, mixed, silent, order)
        if not silent:
            if ref and ref[2]:
                check(filecmp.cmp(csv_path, ref[2], shallow=False), (folder, "different modes"))
            elif mixed:
                norm(csv_path, boxes, case, order, end, n, error)
    else:
        check("amr dimensions=" not in proc.stdout, r)
    print("PASS", case, order, tag, r, flush=True)
    return steps, error, csv_path if layout and not silent else None


def exercise(args, root, case, order):
    root = root/case/str(order)
    def trial(*a, **kw):
        return run(args, root, case, order, *a, **kw)
    if args.apex_only:
        ref = trial("octree", 2)
        trial("octree", 2, apex=True, ref=ref)
        print("APEX_VERIFIED", case, order, flush=True)
        return
    # Uniform comparisons use native RK, including the reduced-speed source
    # and enough time to exercise the native global CFL at the higher orders.
    ratio = 1 if case == HYDRO else 2
    native = trial(None, mixed=False, end=.027, ratio=ratio)
    trial("octree", mixed=False, ref=native, end=.027, ratio=ratio, silent=True)
    ref = trial("octree")
    trial("octree", 2, ref=ref)
    trial("octree", 3, ref=ref, silent=True)
    other = trial("patch", end=.032, ratio=ratio)
    check(other[0] > 1, (case, order, "expected several steps"))
    trial("patch", 3, ref=other, end=.032, ratio=ratio)
    trial("patch", 2, ref=other, end=.032, ratio=ratio, silent=True)
    prev = ref[1]
    for n in (16, 32):
        _, error, _ = trial("octree", 3, n=n, silent=True)
        rate = math.log2(prev/error)
        print("ORDER", case, order, n//2, n, rate, flush=True)
        check(rate > order-.45, (case, n, order, rate))
        prev = error
    print("VERIFIED", case, order, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("driver", type=Path)
    parser.add_argument("--one", default="")
    parser.add_argument("--launcher", required=True)
    parser.add_argument("--three", required=True)
    parser.add_argument("--apex-only", action="store_true")
    parser.add_argument("--case", action="append", choices=CASES)
    parser.add_argument("--order", action="append", type=int, choices=(2, 3, 4))
    parser.add_argument("--artifacts", type=Path)
    args = parser.parse_args()
    for case in args.case or CASES:
        for order in args.order or (2, 3, 4):
            if args.artifacts:
                exercise(args, args.artifacts, case, order)
            else:
                with tempfile.TemporaryDirectory() as tmp:
                    exercise(args, Path(tmp), case, order)


if __name__ == "__main__":
    main()
