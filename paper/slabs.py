"""Regenerate the four-node Poisson comparison from the selected archived calls."""
import csv
from itertools import product
from math import isclose
from pathlib import Path
from statistics import mean, median


def table():
    fields = ('cycles', 'residual', 'bytes', 'packets', 'digest', 'phi_l2', 'force_l2')
    methods = ('original', 'halo', 'prefix', 'fmg', 'fft4')
    passes = ('main', 'reverse')
    boundaries = ('periodic', 'isolated')
    rows = {}
    path = Path(__file__).parent / 'studies' / 'slabs' / 'calls.csv'
    with path.open(newline='') as source:
        for row in csv.DictReader(source):
            key = row['bc'], row['pass'], row['method']
            assert key not in rows
            assert (row['n'], row['sites'], row['workers'], row['cores']) == (
                '256', '64', '4', '256')
            assert row['binary'] == ('control' if row['method'] == 'original' else 'compare')
            times = [float(row[k]) for k in ('s1', 's2', 's3')]
            assert min(times) > 0 and median(times) == float(row['solve_ms'])
            if row['method'] != 'fft4':
                assert 0 <= float(row['residual']) <= 1e-11
            rows[key] = row
    assert rows.keys() == set(product(boundaries, passes, methods))
    print(r"""\begin{table}[!ht]
\centering
\caption{Warm Poisson Solve Times on a $256^3$ Mesh}\label{tab:slabs}
\begin{tabular}{lrrrrrr}
\hline\hline
Source & Original & Halo & Prefix & FMG & FFT4 & MG saving \\
 & (ms) & (ms) & (ms) & (ms) & (ms) & (\%) \\
\hline""")
    for bc, cycles, payload in zip(boundaries, [(12, 9), (18, 14)], [(2.736, 2.168), (3.345, 2.674)]):
        for order in passes:
            original, halo, prefix, fmg, fft = (rows[bc, order, m] for m in methods)
            for k in fields:
                assert original[k] == halo[k] == prefix[k]
            assert tuple(int(x['cycles']) for x in (original, fmg)) == cycles
            assert tuple(round(int(x['bytes']) / 1e9, 3) for x in (original, fmg)) == payload
            assert float(fft['force_l2']) < float(fmg['force_l2'])
            assert isclose(float(fmg['force_l2']), float(original['force_l2']), rel_tol=0, abs_tol=3e-12)
        ms = [mean(float(rows[bc, order, m]['solve_ms']) for order in passes) for m in methods]
        saving = 100 * (1 - ms[3] / ms[0])
        name = 'Periodic wave' if bc == 'periodic' else 'Isolated sphere'
        print(name, *(f'{v:.2f}' for v in ms), f'{saving:.1f}' + r' \\', sep=' & ')
    print(r"""\hline
\end{tabular}
\par\raggedright\tablecomments{Four Queen Bee 4 nodes ran 64 HPX localities with four CPU workers each.
The multigrid columns successively change halo packing and replay, add the partial residual test and enable FMG.
The saving compares FMG with the original multigrid solve. FFT4 uses fourth-order centered forces.
Each time averages two medians of three warm calls. Each call records the slowest locality.
The second pass reversed the order of the binaries and the sequence of candidate methods.
Times exclude construction and acceleration readout.}
\end{table}""")


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with Python assertions enabled.')
    table()
