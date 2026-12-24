"""Run the surface comparison in a fresh directory with study and both profiles."""

import os
import queue
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path


def cases():
    rows = []
    for n in (8, 12, 16, 20, 24, 32):
        for initial in ('discrete', 'dye', 'continuum'):
            speed = '0' if initial == 'dye' else '.12'
            variants = [('full', n // 2)]
            if (initial == 'discrete' or (initial == 'dye' and n <= 24)
                    or (initial == 'continuum' and n in (8, 16))):
                variants.append(('lift', n // 2))
            if initial == 'discrete' and n <= 24:
                variants.append(('base', n // 2))
            if n in (8, 16) or (n == 24 and initial == 'discrete'):
                variants.append(('full', n))
            for solver in ('HLLC', 'LLF'):
                for mode, steps in variants:
                    rows.append([solver, str(n), mode, str(steps), speed, '.6', initial])
    return sorted(rows, key=lambda c: -int(c[1])**3 * (int(c[3]) + 5))


def tag(args):
    return '_'.join(args)


def run(cpus):
    todo = queue.Queue()
    for args in cases():
        todo.put(args)

    def worker(cpu):
        failures = 0
        while True:
            try:
                args = todo.get_nowait()
            except queue.Empty:
                return failures
            name = tag(args)
            with open(name + '.csv', 'x') as f:
                command = ['taskset', '-c', str(cpu), './study', *args]
                result = subprocess.run(command, text=True, stdout=f, stderr=subprocess.PIPE)
            if result.stderr:
                Path(name + '.log').write_text(result.stderr)
            failures += result.returncode != 0
            print(name, 'ok' if result.returncode == 0 else 'rejected', flush=True)

    with ThreadPoolExecutor(len(cpus)) as pool:
        return sum(pool.map(worker, cpus))


if __name__ == '__main__':
    cpus = list(map(int, sys.argv[1:])) or [min(os.sched_getaffinity(0))]
    sys.exit(int(run(cpus) != 0))
