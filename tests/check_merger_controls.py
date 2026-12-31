"""Small CPU Double_Det controls. Keep the accepted prefixes for independent replay."""

import argparse
import json
import math
from pathlib import Path
import subprocess
import sys

import h5py

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from tools.supernova.ejecta import History
from tools.supernova.merger_stability import audit, read_rows, require_detached
from tools.supernova.merger_stability_history import Stream, checkpoint, compare
from tools.supernova.merger_stability_profiles import inventory, read_profile

DT = 1.e-5
TRIGGER = .002  # Synthetic crossing between steps 1 and 2 on smoke.ini only.


def check(condition, message):
    if not condition:
        raise AssertionError(message)


def inspect(path, steps, drive, burning, cutoff, comparison):
    zones = read_profile(path / 'primary.data', 1.)
    read_profile(path / 'secondary.data', .6)
    stream = Stream(History(path / 'tracers.bin'), inventory(zones)['base_cm'], zones[-1].outer)
    report = audit(read_rows(path / 'binary.csv'), drive, burning, cutoff, stream)
    report['initial_atmosphere_g'] = checkpoint(path, report)
    with h5py.File(path / 'restart.h5') as f:
        a = f.attrs
        check(a['dwd_Double_Det_version'] == (2 if comparison else 1), 'Wrong checkpoint version')
        check(('dwd_burning' in a) == comparison, 'Wrong burn metadata')
        check(('burn_time_unit' in a) == burning, 'Wrong hydro reaction mode')
        check(a['helmholtz_zbar'] == (-2 if burning else 0), 'Wrong EOS mode')
    check(report['steps'] == steps and math.isclose(report['time_s'], steps * DT),
          'Unexpected number or length of accepted steps')
    check(not report['fallback_samples'] and not report['missing_L1_samples'], 'Need measured L1')
    check(report['max_relative_errors']['mass_g'] < 1.e-10, 'Mass defect')
    check(report['max_relative_errors']['energy_erg'] < 1.e-8, 'Energy defect')
    if not drive:
        check(not report['driving'] and report['switched_s'] == 0 and report['switch_cycle'] is None,
              'Unforced control recorded a release')
        try:
            require_detached(report)
        except ValueError:
            pass
        else:
            raise AssertionError('Short control was accepted as a full orbit')
    if cutoff == TRIGGER:
        check(report['switch_cycle'] == (2 if steps >= 2 else None), 'Regression switch missed')
    elif drive:
        check(report['driving'], 'Early physical release')
    path.with_suffix('.json').write_text(json.dumps(report, indent=2, allow_nan=False) + '\n')
    print(path.name, 'steps', steps, 'da_cm', report['final']['a_cm'] - report['initial_a_cm'],
          'J_error', report['max_absolute_errors']['Jz'], 'drive_J', report['final']['drive_dJz'],
          'max_dT_K', report['stream']['max_tracer_rise_K'], 'switch', report['switch_cycle'],
          flush=True)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('executable', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--mode', choices=('release', 'debug', 'mesh', 'separation'), default='release')
    args = parser.parse_args()
    root = args.output.resolve()
    root.mkdir(parents=True, exist_ok=True)
    exe = args.executable.resolve()
    config = ROOT / 'benchmark/dwd_merger/smoke.ini'

    def run(name, steps=2, drive=0., burning=True, cutoff=1.e4, comparison=True,
            source=None, width=8, separation=2.88e9, reject=None):
        path = root / name
        check(not path.exists(), f'Use an empty destination for {name}')
        cmd = [str(exe), '--hpx:threads=1', '--hpx:use-process-mask', f'--run.configFile={config}',
               f'--dwd.directory={path}', f'--run.finalTime={steps * DT}', f'--dwd.dt={DT}',
               f'--dwd.steps={steps}', f'--dwd.width={width}', f'--dwd.separation={separation}']
        if comparison:
            cmd.append('--dwd.comparison=true')
        if drive != 100.:
            cmd.append(f'--dwd.driveKmS={drive}')
        if not burning:
            cmd.append('--dwd.burning=false')
        if cutoff != 1.e4:
            cmd.append(f'--dwd.testL1Cutoff={cutoff}')
        if source:
            cmd.extend(['--dwd.restart=true', f'--dwd.recoverFrom={root / source}'])
        log = root / (name + '.log')
        with log.open('x') as out:
            status = subprocess.run(cmd, stdout=out, stderr=subprocess.STDOUT, cwd=root).returncode
        if reject:
            check(status == 1 and reject in log.read_text(), f'Expected rejection {reject} in {log}')
            return
        if status:
            raise RuntimeError(f'{name} failed ({status}) in {log}\n{log.read_text()[-1200:]}')
        return inspect(path, steps, drive, burning, cutoff, comparison)

    if args.mode == 'debug':
        # No repeat of the expensive SCF solve. Consume only immutable Release prefixes.
        run('debug_passive', source='passive_one', burning=False)
        compare(root / 'passive', root / 'debug_passive')
        run('debug_active', source='active_one')
        compare(root / 'active', root / 'debug_active')
        run('debug_switch', source='before', drive=100., cutoff=TRIGGER)
        compare(root / 'at_release', root / 'debug_switch')
    elif args.mode == 'mesh':
        finer = run('finer', width=16, burning=False)
        check(finer['initial_dx_cm'] == 2.5e8, 'Wrong refined spacing')
    elif args.mode == 'separation':
        wider = run('wider', separation=3.e9, burning=False)
        check(wider['initial_a_cm'] > 2.9e9, 'Wider SCF separation lost')
    else:
        invalid = 'Invalid Double_Det comparison controls'
        run('no_opt_in', comparison=False, reject=invalid)
        run('no_burn_opt_in', comparison=False, drive=100., burning=False, reject=invalid)
        run('wrong_sign', drive=-1., reject=invalid)
        run('no_drive_trigger', cutoff=TRIGGER, reject=invalid)
        run('passive', burning=False)
        run('passive_one', steps=1, burning=False)
        run('passive_split', source='passive_one', burning=False)
        compare(root / 'passive', root / 'passive_split')
        run('active')
        run('active_one', steps=1)
        run('active_split', source='active_one')
        compare(root / 'active', root / 'active_split')
        # Reject changes of forcing, burning, regression trigger and checkpoint class.
        run('wrong_drive', drive=50., source='active_one', reject='dwd_drive_cm_s')
        run('wrong_class', drive=100., comparison=False, source='active_one',
            reject='dwd_Double_Det_version')
        run('wrong_burn', burning=False, source='active_one', reject='helmholtz_zbar')
        run('slow', drive=50.)
        run('reference', drive=100., comparison=False)
        run('before', steps=1, drive=100., cutoff=TRIGGER)
        run('wrong_cutoff', drive=100., source='before', reject='dwd_l1_cutoff')
        run('at_release', drive=100., cutoff=TRIGGER, source='before')
        run('after', steps=3, drive=100., cutoff=TRIGGER, source='at_release')
        run('uninterrupted', steps=3, drive=100., cutoff=TRIGGER)
        compare(root / 'uninterrupted', root / 'after')
        initial = next(read_rows(root / 'reference' / 'binary.csv'))
        for name in ('passive', 'active', 'slow', 'uninterrupted'):
            sample = next(read_rows(root / name / 'binary.csv'))
            for key in initial.keys() - {'driving', 'switched_s'}:
                check(initial[key] == sample[key], f'{name} initial {key} differs')
    print('Passed', args.mode, 'CPU comparison controls')


if __name__ == '__main__':
    main()
