"""Compare uninterrupted T4 calculations with in-place and checkpoint-only restarts."""
import argparse
import os
from pathlib import Path
import re
import subprocess

import numpy as np

from axes import moment
from four_windows import inputs
from run import check

CHECKPOINT = 'gasa_restart.bin'


def fixture(system, nsp, solver, cc, windows, forced=False):
    files = inputs(system, 6 if system == 'bccFe' else 3, solver, cc, windows)
    s = files['input.nml'].replace('nsp = 1', f'nsp = {nsp}')
    if system == 'FeCo':
        s = s.replace('&mix\n', '&mix\n    magbeta(1:2) = 0.35, 0.6\n')
        if forced:
            s = s.replace('force_nonmagnetic(1:2) = .false., .false.',
                          'force_nonmagnetic(1:2) = .false., .true.')
        files['Fe.nml'] = moment(files['Fe.nml'], [1, 1, 0])
        files['Co.nml'] = moment(files['Co.nml'], [-1, -1, 0] if nsp == 2 else [2, 0, -1])
    files['input.nml'] = s.replace('channels_ldos = 2500', 'channels_ldos = 80')
    return files


def start(d, files):
    d.mkdir(parents=True)
    for name, text in files.items():
        (d / name).write_text(text)


def run(binary, d, steps, fresh, reject=''):
    path = d / 'input.nml'
    s = re.sub(r'nstep = \d+', f'nstep = {steps}', path.read_text())
    if not fresh:
        s = s.replace('fresh_start = .true.', 'fresh_start = .false.')
    path.write_text(s)
    log = d / ('initial.log' if fresh else 'restart.log')
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1', OMP_NUM_THREADS='1')
    with log.open('w') as f:
        rc = subprocess.run([str(binary)], cwd=d, env=env, stdout=f, stderr=subprocess.STDOUT).returncode
    if reject:
        check(rc != 0 and reject in log.read_text(), f'{d} expected rejection {reject}')
    else:
        check(rc == 0 and 'status=ok' in (d/'report.out').read_text(), f'{d} failed, see {log}')
        check((d / CHECKPOINT).is_file() and not (d / (CHECKPOINT+'.tmp')).exists(), f'{d} publication')


def compare(ref, d, first, last, nsp, windows):
    histories = ['gasa.dat', 'gasa4.dat', 'gasa_spin.dat', 'gasa_energy.dat']
    if nsp >= 3:
        histories.append('gasa_axes.dat')
    if windows == 4:
        histories.append('gasa_windows.dat')
    for name in histories:
        a, b = [np.loadtxt(p / name, ndmin=2) for p in (ref, d)]
        check(np.array_equal(np.unique(b[:, 0]), np.arange(first, last+1)), f'{d} {name} step labels')
        check(np.isfinite(b).all() and np.array_equal(a[a[:, 0] >= first], b), f'{d} {name} history')
        if name == 'gasa_energy.dat':
            check(b.shape == (last-first+1, 17) and np.all(b[:, -1] == 1), f'{d} core flag')
            np.testing.assert_allclose(b[:, 10], b[:, 1]-b[:, 2]-b[:, 3], atol=1e-12, rtol=0)
            np.testing.assert_allclose(b[:, 11], b[:, 8]+b[:, 9]+b[:, 10], atol=1e-12, rtol=0)
    files = ['report.out', 'fermi.out', CHECKPOINT, 'totaldos.out', 'magneticdos.out']
    if nsp >= 2:
        files.append('gasa_orbital.dat')
    for pattern in ('*_out.nml', '*_scf.nml', '*_dos.out'):
        files.extend(p.name for p in ref.glob(pattern))
    for name in files:
        check((ref/name).read_bytes() == (d/name).read_bytes(), f'{d} {name} endpoint differs')


def rejects(binary, root, files, payload):
    damaged = bytearray(payload)
    damaged[-24] ^= 1
    for name, data, old, new, reason in (
        ('missing', None, '', '', 'needs gasa_restart.bin'),
        ('truncated', payload[:-32], '', '', 'incomplete'),
        ('checksum', damaged, '', '', 'checksum'),
        ('oversize', payload+b'x', '', '', 'size mismatch'),
        ('filter', payload, 'lld = 200', 'lld = 201', 'incompatible version'),
        ('windows', payload, 'gasa_density_windows = 4', 'gasa_density_windows = 1', 'incompatible version'),
        ('site', payload, 'magbeta(1:2) = 0.35', 'magbeta(1:2) = 0.30', 'incompatible site'),
    ):
        d = root / name
        start(d, {**files, 'input.nml': files['input.nml'].replace(old, new)})
        if data is not None:
            (d/CHECKPOINT).write_bytes(data)
        run(binary, d, 1, False, reason)
        check(not list(d.glob('gasa*.dat')), f'{d} wrote a history on failed restart')
        if data is not None:
            check((d/CHECKPOINT).read_bytes() == data, f'{d} overwrote rejected checkpoint')
        print(name, 'rejected', flush=True)


def suite(binary, dest):
    dest.mkdir(parents=True)
    for system, nsp, solver, cc, windows, forced in (
        ('bccFe', 1, 'rs', 'no', 1, False),
        ('FeCo', 2, 'k', 'cc', 1, False),
        ('FeCo', 2, 'matched', 'cc', 4, False),
        ('FeCo', 3, 'matched', 'no', 1, True),
        ('FeCo', 4, 'rs', 'cc', 4, False),
        ('FeCo', 4, 'matched', 'no', 4, True),
    ):
        case = dest / f'{system}_{nsp}_{solver}_{cc}'
        files = fixture(system, nsp, solver, cc, windows, forced)
        full, split = case/'full', case/'split'
        start(full, files)
        start(split, files)
        (split/CHECKPOINT).write_bytes(b'fresh_start must ignore this file')
        run(binary, full, 4, True)
        run(binary, split, 2, True)
        payload = (split/CHECKPOINT).read_bytes()
        if nsp == 4 and solver == 'rs':
            # Simulate interruption between the electronic and radial steps.
            for path in split.glob('gasa*.dat'):
                if path.name != 'gasa_orbital.dat':
                    with path.open('a') as log:
                        log.write('     3    1    9.9\n')
        run(binary, split, 2, False)
        compare(full, split, 1, 4, nsp, windows)
        print(case.name, '4 vs 2+2 identical', flush=True)
        if nsp == 4 and solver == 'rs':
            clean = case/'clean'
            start(clean, files)
            (clean / CHECKPOINT).write_bytes(payload)
            run(binary, clean, 2, False)
            compare(full, clean, 3, 4, nsp, windows)
            print(case.name, 'checkpoint-only identical', flush=True)
            rejects(binary, dest/'reject', files, payload)

    empty = dest/'reject'/'zero'
    start(empty, files)
    run(binary, empty, 0, True, 'GASA requires at least one SCF step')
    frozen = dest/'reject'/'frozen'
    deck = files['input.nml'].replace('&calculation', "&calculation\n    post_processing = 'dos_frozen'")
    start(frozen, {**files, 'input.nml': deck})
    run(binary, frozen, 1, True, 'GASA writes DOS during SCF')
    for d in (empty, frozen):
        check(not (d/CHECKPOINT).exists() and not (d/'totaldos.out').exists(), f'{d} unexpected output')

    full, split = dest/'convergence'/'full', dest/'convergence'/'split'
    files = fixture('bccFe', 1, 'matched', 'cc', 4)
    start(full, files)
    start(split, files)
    run(binary, full, 160, True)
    run(binary, split, 5, True)
    run(binary, split, 155, False)
    report = (full/'report.out').read_text()
    last = int(re.search(r'Iteration = (\d+)', report)[1])
    check('Converged = T' in report and last > 5, 'bccFe continuation must reach convergence')
    compare(full, split, 1, last, 1, 4)
    print('bccFe matched CCOR converged identically at step', last, flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('dest', type=Path)
    parser.add_argument('--binary', required=True, type=Path)
    args = parser.parse_args()
    suite(args.binary.resolve(), args.dest)
