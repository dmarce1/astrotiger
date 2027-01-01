"""Compare Double_Det angular budgets on a fixed two-step CPU fixture."""

import argparse
import json
from math import isclose
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

DT = 1.e-5


def check(condition, error):
    if not condition:
        raise AssertionError(error)


def main(compare, diagnose):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('executable', type=Path)
    parser.add_argument('output', type=Path, help='new directory for cases, logs and reports')
    parser.add_argument('--bind', choices=['none', 'compact'], default='compact')
    parser.add_argument('--extended', action='store_true', help='also halve the step and double resolution')
    parser.add_argument('--baseline', type=Path, help='untouched executable built with identical settings')
    args = parser.parse_args()
    root = args.output.resolve()
    root.mkdir(parents=True)
    config = ROOT / 'benchmark/dwd_merger/smoke.ini'

    def run(name, *, rotation=True, drive=0., burn=False, width=8, steps=2, dt=DT,
            source=None, reject=None, comparison=True, baseline=False):
        dest = root / name
        exe = args.baseline if baseline else args.executable
        cmd = [str(exe.resolve()), '--hpx:threads=1', '--hpx:use-process-mask',
               f'--hpx:bind={args.bind}', '--hpx:print-bind', f'--run.configFile={config}',
               f'--dwd.directory={dest}', f'--run.finalTime={steps * dt}', f'--dwd.dt={dt}',
               f'--dwd.steps={steps}', f'--dwd.width={width}']
        if comparison:
            cmd.extend(['--dwd.comparison=true', f'--dwd.driveKmS={drive}',
                        '--dwd.burning=' + str(burn).lower()])
        if rotation:
            cmd.append('--dwd.rotationLimiter=true')
        if source:
            cmd.extend(['--dwd.restart=true', f'--dwd.recoverFrom={root / source}'])
        log = root / (name + '.log')
        with log.open('x') as out:
            status = subprocess.run(cmd, cwd=root, stdout=out, stderr=subprocess.STDOUT).returncode
        if reject:
            check(status == 1 and reject in log.read_text(), f'Expected rejection {reject} in {log}')
            return
        check(status == 0, f'Failed run ({status}) in {log}')
        report = diagnose(dest, drive, burn)
        check(report['steps'] == steps and isclose(report['time_s'], steps * dt, rel_tol=1.e-12),
              f'Wrong step or clock for {name}')
        check(report['rotation_limiter'] == rotation, f'Wrong limiter for {name}')
        errors = report['max_relative_errors']
        check(errors['mass_g'] < 1.e-10 and errors['energy_erg'] < 1.e-8, f'Inventory error in {name}')
        if not burn:
            check(report['heat_erg'] == 0, f'Unexpected nuclear heat in {name}')
        if rotation:
            check(errors['Jz'] < 1.e-8, f'Excessive angular drift in {name}')
        (root / (name + '.json')).write_text(json.dumps(report, indent=2, allow_nan=False) + '\n')
        print(name, report['time_s'], report['phase_turns'], report['residual_Jz'],
              report['max_error_over_drive'], report['peak_rise_K'], flush=True)
        return report

    run('no_opt_in', comparison=False, reject='Invalid Double_Det comparison controls')
    stock = run('stock', rotation=False)
    if args.baseline:
        run('baseline', rotation=False, baseline=True)
        compare(root / 'stock', root / 'baseline')
    trial = run('passive')
    check(trial['max_relative_errors']['Jz'] < .05 * stock['max_relative_errors']['Jz'],
          'Need a measurable reduction in unforced angular drift')
    # This unresolved heating is part of the pressure-jump fixture. An
    # angular-only intervention must not erase the temperature excursion.
    check(isclose(trial['peak_rise_K'], stock['peak_rise_K'], rel_tol=1.e-3),
          'Investigate change in surface heating')
    run('prefix', steps=1)
    run('split', source='prefix')
    compare(root / 'passive', root / 'split')
    mismatch = 'Incompatible dwd_Double_Det_version'
    run('disable', rotation=False, source='prefix', reject=mismatch)
    run('enable', source='stock', steps=3, reject=mismatch)
    run('active', burn=True)
    driven = run('driven_stock', rotation=False, burn=True, drive=100.)
    forced = run('driven', burn=True, drive=100.)
    check(forced['max_error_over_drive'] < min(.1, .05 * driven['max_error_over_drive']),
          'Driven error is too large relative to the imposed torque')
    if args.extended:
        run('slow', burn=True, drive=50.)
        run('half_step', steps=4, dt=.5 * DT)
        run('fine', width=16)


if __name__ == '__main__':
    from tools.supernova.merger_stability_history import compare
    from tools.supernova.orbital_budget import diagnose

    main(compare, diagnose)
