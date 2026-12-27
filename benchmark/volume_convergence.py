#!/usr/bin/env python3
"""Matched AstroTiger volume studies. Each run gets a separate directory."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import math
import os
from pathlib import Path
import queue
import re
import subprocess
import time


def plans():
    # family, problem, resolution tuple, time, primary error, reference class
    h = (8, 16, 32)
    k = (12, 24, 48)
    d = (4, 8, 12)
    for name, widths, end, metric, ref in (
        ('noh', k, .6, 'rho_l1', 'Cold limit'),
        ('noh_wall', (16, 32, 64), .6, 'rho_l1', 'Exact'),
        ('gresho', k, .5, 'velocity_l1', 'Steady'),
        ('isentropic_vortex', k, 1., 'rho_l1', 'Translated'),
        ('advected_square', h, .01, 'rho_l1', 'Translated'),
        ('advected_square_slow', h, 1., 'rho_l1', 'Translated'),
        ('leblanc', k, 6., 'rho_l1', 'Riemann'),
        ('double_rarefaction', k, .15, 'rho_l1', 'Riemann'),
        ('keplerian_disk', k, 1., 'rho_l1', 'Steady'),
    ):
        yield 'hydro', name + '_3d', widths, end, metric, ref
    yield 'hydro', 'sod_3d', h, .06, 'rho_l1', 'Riemann'
    yield 'hydro', 'sedov_3d', h, .01, 'rho_l1', 'Point blast limit'
    for wave in ('left', 'right', 'standing'):
        yield 'hydro', f'acoustic_{wave}_3d', h, 1., 'rho_l1', 'Linear'
    for name, widths, end, metric, ref in (
        ('ryu_jones_2a', (16, 32, 64), .2, 'rho_l1', 'Riemann'),
        ('mhd_vortex', d, 5., 'B_l1', 'Translated'),
        ('fast_magnetosonic', d, .5/math.sqrt(3), 'rho_l1', 'Linear'),
        ('slow_magnetosonic', d, 2/math.sqrt(3), 'rho_l1', 'Linear'),
        ('field_loop', d, .5, 'B_l1', 'Passive'),
        ('alfven_wave', d, 1/math.sqrt(3), 'wave_l1', 'Travelling'),
    ):
        yield 'mhd', name + '_3d', widths, end, metric, ref
    for name, widths, end, metric, ref in (
        ('crossing_beams', (8, 16, 24, 32, 48, 64), 6., 'ray_E_l1', 'Ray'),
        ('single_shadow', (20, 40, 80), 1.2, 'ray_E_l1', 'Ray'),
        ('double_shadow', (20, 40, 80), 1.2, 'ray_E_l1', 'Ray'),
        ('line_source', (8, 16, 24), 1., 'transport_cdf_l1', 'Transport'),
        ('point_source', (8, 16, 24), 1., 'transport_cdf_l1', 'Transport'),
        ('emitting_sphere', (4, 6, 8, 10, 12, 16, 20, 24), 5., 'transport_sphere_E_l1', 'Transport'),
        ('su_olson', (8, 16, 32, 64), 10., 'transport_su_olson_E_l1', 'Transport'),
        ('radiative_acoustic', (4, 8, 12, 16, 24), 7.5, 'linear_wave_rho_scaled_l1', 'Linear'),
        ('pressure_tube', (4, 8, 12, 16, 24), 3.177e-6, 'diffusion_tube_Ptot_rel_l1', 'Diffusion'),
        ('equilibrium_sphere', d, .2, 'diffusion_bulb_E_l1', 'Diffusion'),
        ('gaussian_pulse', h, .2, 'p1_pulse_E_l1', 'P1'),
        ('radiation_front', h, .15, 'kinetic_front_E_scaled_l1', 'Transport'),
        ('gaussian_diffusion', (8, 12, 16), .2, 'telegraph_relative_l1_excess', 'P1'),
        ('streaming_front', (16, 32, 64), .2, 'l2_E', 'Streaming'),
        ('streaming_wave', (16, 32, 64), .2, 'l2_E', 'Streaming'),
    ):
        for rank in range(1, 4):
            explicit = '' if name.startswith('streaming_') or name == 'gaussian_diffusion' else '_3d'
            yield 'radiation', f'{name}{explicit}_m{rank}', widths, end, metric, ref


    for name in ('gravity_periodic', 'gravity_sphere', 'gravity_prism',
                 'maclaurin_spheroid', 'binary_potential'):
        yield 'gravity', name, (16, 32, 64), 0., 'g_relative_l2', 'Poisson'
    for name, t in (('jeans_stable', 2/math.sqrt(3)), ('jeans_unstable', .4),
                    ('gravitating_slab', 3*math.pi)):
        ref = 'Linear' if name.startswith('jeans') else 'Translated'
        yield 'gravity', name, h, t, 'density_l1', ref
    yield 'gravity', 'cloud_freefall', h, .7, 'density_relative_error', 'Cold limit'


def movie_jobs():
    for case, n, t, interval in (
        ('noh', 32, .6, 3), ('rayleigh_taylor', 32, 5., 48),
        ('mhd_blast', 40, .2, 2), ('mhd_rotor', 40, .15, 2),
        ('crossing_beams', 64, 6., 24), ('double_shadow', 60, 1.2, 5),
        ('emitting_sphere', 24, 5., 2), ('point_source', 24, 1., 1),
        ('noh_wall', 48, .6, 4), ('kelvin_helmholtz', 40, 1.5, 17),
        ('orszag_tang', 40, .5, 7),
    ):
        radiation = case in ('crossing_beams', 'double_shadow', 'emitting_sphere', 'point_source')
        ranks = ['_m1', '_m2', '_m3'] if radiation else ['']
        for suffix in ranks:
            yield case + '_3d' + suffix, n, t, interval, True


def jobs():
    for group, name, widths, end, metric, ref in plans():
        for width in widths:
            yield name, width, end, 0, (group == 'radiation' and '_3d' in name) or name in ('sod_3d', 'sedov_3d')


def launch(args):
    exe = args.exe.resolve(strict=True)
    with exe.open('rb') as f:
        digest = hashlib.file_digest(f, 'sha256').hexdigest()
    cpus = queue.Queue()
    for cpu in sorted(os.sched_getaffinity(0)):
        cpus.put(cpu)

    def run(job):
        name, n, t, interval, csv = job
        directory = args.root / name
        if not interval:
            directory /= str(n)
        directory.mkdir(exist_ok=True, parents=True)
        checkpoint = 100000 if name in ('sod_3d', 'sedov_3d') else 0
        flags = ['--hpx:threads=1', '--hpx:use-process-mask', f'--checkpoint.interval={checkpoint}',
                 f'--run.problem={name}', f'--grid.cellsPerAxis={n}', f'--run.finalTime={t}',
                 f'--output.enabled={str(csv).lower()}', f'--output.interval={interval}']
        if t == 0:
            flags.remove(f'--run.finalTime={t}')
            if name in ('gravity_periodic', 'gravity_sphere'):
                flags[3] = '--run.problem=gravity'
            flags.append('--run.mode=periodic' if name == 'gravity_periodic' else '--run.mode=james')
        record = directory / 'success.json'
        if record.exists():
            if json.loads(record.read_text()) != dict(sha256=digest, flags=flags):
                raise ValueError(f'Use a separate output directory for changed configuration {directory}')
            return 0
        cpu = cpus.get()
        try:
            start = time.monotonic()
            with (directory / 'run.log').open('w') as log:
                result = subprocess.run(['taskset', '-c', str(cpu), exe, *flags],
                                        stdout=log, stderr=subprocess.STDOUT, cwd=directory,
                                        env=dict(os.environ, APEX_DISABLE='1', OMP_NUM_THREADS='1'))
            if result.returncode == 0:
                record.write_text(json.dumps(dict(sha256=digest, flags=flags)))
            print(name, n, result.returncode, f'{time.monotonic()-start:.2f}s', flush=True)
            return result.returncode != 0
        finally:
            cpus.put(cpu)
    cases = [job for job in (movie_jobs() if args.movies else jobs())
             if re.search(args.select, job[0]) and args.min_width <= job[1] <= args.max_width]
    if not cases:
        raise ValueError('No matching volume runs')
    with ThreadPoolExecutor(max_workers=min(args.workers, cpus.qsize())) as pool:
        if sum(pool.map(run, cases)):
            raise SystemExit('Some cases failed. Inspect run.log in the affected directories.')


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('exe', type=Path)
    p.add_argument('root', type=Path)
    p.add_argument('--workers', type=int, default=1)
    p.add_argument('--select', default='.')
    p.add_argument('--max-width', type=int, default=128)
    p.add_argument('--min-width', type=int, default=1)
    p.add_argument('--movies', action='store_true')
    launch(p.parse_args())
