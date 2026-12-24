"""Translate a rotating star, refine the timestep and check the steady solution."""

import os
import queue
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path


def cases():
    for n in (8, 12, 16, 20, 24, 32):
        for flux in ('HLLC', 'LLF'):
            yield (flux, n, n // 2, .12, "discrete")
            yield (flux, n, n // 2, .12, "continuum")
            if n in (8, 16, 24):
                yield (flux, n, n, .12, "discrete")
            if n in (8, 16):
                yield (flux, n, n // 2, 0., "discrete")
            if n == 12:
                yield (flux, n, n // 2, -.12, "discrete")


def tag(case):
    return '_'.join(map(str, case))


def run(folder, exe, cpus, jobs):
    folder = Path(folder)
    folder.mkdir()
    q = queue.Queue()
    for case in sorted(jobs, key=lambda item: -item[1]**3*(item[2]+4)):
        q.put(case)

    def worker(cpu):
        failures = 0
        while True:
            try:
                job = q.get_nowait()
            except queue.Empty:
                return failures
            flux, n, steps, speed, initial = job
            file = tag(job)
            args = [flux, str(n), 'full', str(steps), str(speed), '.6', initial]
            with (folder/(file+'.csv')).open('x') as log, (folder/(file+'.log')).open('x') as err:
                proc = subprocess.run(['taskset', '-c', str(cpu), exe, *args],
                                      stdout=log, stderr=err)
            failures += proc.returncode != 0
            print(file, 'ok' if proc.returncode == 0 else 'rejected', flush=True)

    with ThreadPoolExecutor(len(cpus)) as pool:
        return sum(pool.map(worker, cpus))


if __name__ == '__main__':
    cpus = list(map(int, sys.argv[3:])) or [min(os.sched_getaffinity(0))]
    sys.exit(bool(run(sys.argv[1], sys.argv[2], cpus, cases())))
