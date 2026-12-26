"""Run or audit native periodic generalized ASA SCF fixtures (Python 3.9+, NumPy)."""
import argparse
import csv
import json
import os
from pathlib import Path
import re
import subprocess
import time

import numpy as np

HERE = Path(__file__).resolve().parent
ELEMENTS = {'bccFe': ('Fe', 8), 'fccCu': ('Cu', 11), 'fccPt': ('Pt', 10), 'fccPtso': ('Pt', 10)}
TOL = 5e-9


def inputs(mat, n, mode, cc, order=2):
    src = HERE / mat[:5]
    files = {p.name: p.read_text() for p in src.glob('*.nml')}
    txt = files['input.nml'].replace("gasa_solver = 'rs'", f"gasa_solver = '{mode}'")
    if order == 4:
        txt = txt.replace('&self\n', '&self\n    gasa_density_order = 4\n')
    if cc == 'cc':
        txt = txt.replace('ccor_2c = .false.', """ccor_2c = .true.
    ccor_strict = .true.
    ccor_vmt_mode = 'surface_scalar'""")
    for i in range(1, 4):
        for prefix in ('n', 'nk'):
            txt = txt.replace(f'{prefix}{i} = 8', f'{prefix}{i} = {n}')
    if mat.endswith('so'):
        txt = txt.replace('nsp = 1', 'nsp = 2')
    files['input.nml'] = txt
    return files


def execute(dest, files, binary):
    dest.mkdir(parents=True, exist_ok=False)
    for filename, txt in files.items():
        (dest / filename).write_text(txt)
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1', OMP_NUM_THREADS='1')
    start = time.monotonic()
    with (dest / 'out').open('w') as log:
        res = subprocess.run([str(binary)], cwd=dest, env=env, stdout=log, stderr=subprocess.STDOUT)
    status = dict(rc=res.returncode, wall=time.monotonic() - start)
    (dest / 'status.json').write_text(json.dumps(status))


def packed(path):
    s = path.read_text()
    return np.array([float(v) for key in ('ql(1, :, ', 'ql(3, :, ', 'pl(:, ')
                     for spin in ('1', '2')
                     for v in s.split(key + spin + ') = ')[1].splitlines()[0].split(',')])


def check(ok, reason):
    if not ok:
        raise RuntimeError(reason)


def audit_fourth(dest, report, a, seed, symbol):
    """Replay the extra feedback independently of the original 18 inputs."""
    b = np.loadtxt(dest / 'gasa4.dat', ndmin=2)
    check('GASA density order = 4' in report and b.shape == (len(a), 56)
          and np.isfinite(b).all() and np.array_equal(a[:, 0], b[:, 0]), f'{dest} fourth-order log')
    old, new, mixed = b[:, 2:20], b[:, 20:38], b[:, 38:56]
    initial = np.r_[np.zeros(12), seed[6:12]**2 / seed[:6]]
    residuals = np.linalg.norm(new-old, axis=1)/9
    replay = max(np.max(abs(initial-old[0])), np.max(abs(b[:, 1]-residuals)),
                 np.max(abs(old[1:]-mixed[:-1]), initial=0.0),
                 np.max(abs(.55*old + .45*new - mixed)))
    if symbol != 'Fe':
        paired = b[:, 2:].reshape(len(b), -1, 2, 3)
        replay = max(replay, np.max(abs(paired[:, :, 0] - paired[:, :, 1])))
    q0, q2, q3, q4 = a[:, 16:22], a[:, 22:28], new[:, 6:12], new[:, 12:]
    check(q4.min() >= -1e-11 and np.min(q2*(q4-q2*q2/q0)-q3*q3) > -1e-12,
          f'{dest} invalid fourth moments')
    reported = float(re.search(r'Extra mixer residual =\s+(\S+)', report)[1])
    passes = int(re.search(r'Fourth-order radial passes = (\d+)', report)[1])
    check(replay < 1e-11 and abs(residuals[-1]-reported) < 1e-11 and reported < TOL
          and passes >= 2*len(a), f'{dest} fourth-order convergence')
    return dict(extra_delta=reported, extra_replay=replay, radial_passes=passes)


def audit(dest, mat, n, mode, cc, files):
    symbol, val = ELEMENTS[mat]
    status = json.loads((dest / 'status.json').read_text())
    check(status['rc'] == 0, f'{dest} failed, see out')
    for filename, txt in files.items():
        check((dest / filename).read_text().split() == txt.split(), f'{dest} changed {filename}')
    report = (dest / 'report.out').read_text()
    check('Converged = T' in report and 'status=ok' in report and 'solver = ' + mode in report
          and 'CCOR23 enabled = ' + ('T' if cc == 'cc' else 'F') in report, f'{dest} invalid report')
    a = np.loadtxt(dest / 'gasa.dat', ndmin=2)
    check(a.shape[1] == 40 and np.isfinite(a).all() and np.array_equal(a[:, 0], np.arange(1, len(a)+1)),
          f'{dest} invalid trajectory')
    check(int(re.search(r'Iteration = (\d+)', report)[1]) == len(a), f'{dest} step count')
    check(a[:, 8].max() < 1e-10 and a[:, 9].max() < 1e-11 and a[:, 10].min() > 1e-10
          and a[:, 11].max() < 1e-11 and a[:, 12].max() < 1e-10, f'{dest} pencil diagnostics')
    check((a[:, 6].min() > 1e-12 if cc == 'cc' else a[:, 6].max() == 0), f'{dest} CCOR switch')
    check(max(abs(a[:, 15])) < 1e-11 and max(abs(a[:, 3] - val)) < 1e-11
          and max(abs(a[:, 16:22].sum(axis=1) - val)) < 1e-11, f'{dest} electron count')
    check(a[:, 16:28].min() >= -1e-11 and np.all(a[:, 16:22] <= np.array([1, 3, 5]*2) + 1e-11),
          f'{dest} unphysical moments')
    check((a[-1, 2] > 0 if symbol == 'Fe' else max(abs(a[:, 2])) < 1e-10), f'{dest} spin')
    # Reconstruct every mixed state from the unmodified input moments.
    x = packed(dest / (symbol + '.nml'))
    if symbol != 'Fe':
        x = np.repeat(x.reshape(3, 2, 3).mean(axis=1)[:, None, :], 2, axis=1).ravel()
    fourth = 'gasa_density_order = 4' in files['input.nml']
    extra = audit_fourth(dest, report, a, x, symbol) if fourth else {}
    replay = 0.
    for step in a:
        raw = step[16:34]
        replay = max(replay, abs(max(abs(raw - x)) - step[7]))
        delta = np.linalg.norm(raw - x)/9
        x = .55*x + .45*raw
    for suffix in ('_out.nml', '_scf.nml'):
        replay = max(replay, max(abs(x - packed(dest / (symbol + suffix)))))
    reported = float(re.search(r'Native mixer residual =\s+(\S+)', report)[1])
    check(replay < 1e-11 and abs(delta-reported) < 1e-11 and reported < TOL, f'{dest} mixer {replay}')
    row = dict(material=mat, n=n, ccor=cc, solver=mode, steps=len(a), wall_s=status['wall'],
               mu_Ry=a[-1, 1], mz_muB=a[-1, 2], charge_e=a[-1, 3], band_sum_Ry=a[-1, 4],
               delta=reported, peak_last_residual=a[-1, 7], mixer_replay=replay,
               max_charge_error=max(abs(a[:, 15])), max_Hdef_Ry=a[:, 8].max(), max_Odef=a[:, 9].max(),
               min_overlap=a[:, 10].min(), max_metric_error=a[:, 11].max(),
               max_eigen_residual_Ry=a[:, 12].max() if mode != 'rs' else '',
               max_abs_K=a[:, 6].max(), final_halfwidth_Ry=a[-1, 14])
    row.update(extra)
    if fourth:
        more = np.loadtxt(dest / 'gasa4.dat', ndmin=2)[:, 20:38]
        a = np.column_stack((a, more))
    return a, x, row


def compare(mat, n, cc, results):
    ref = 'rs' if 'rs' in results else 'matched'
    a, x, _ = results[ref]
    for mode, (b, y, _) in results.items():
        if mode == ref:
            continue
        initial = np.max(abs(a[0, 16:34]-b[0, 16:34]))
        d = a[-1]-b[-1]
        if mode == 'matched':
            if 'extra_delta' in results[mode][2]:
                check(max(abs(a[0, 40:]-b[0, 40:])) < 1e-11 and max(abs(d[40:])) < TOL,
                      f'{mat} fourth-order moment comparison')
            check(initial < 1e-11, f'{mat} common input mismatch {initial}')
            check(max(abs(x-y)) < TOL and max(abs(d[16:34])) < TOL
                  and max(abs(d[1:3])) < TOL, f'{mat} independent SCF endpoints')
        yield dict(material=mat, n=n, ccor=cc, left=ref, right=mode, steps_left=len(a), steps_right=len(b),
                   mz_left_muB=a[-1, 2], mz_right_muB=b[-1, 2], dm_muB=d[2],
                   mu_left_Ry=a[-1, 1], mu_right_Ry=b[-1, 1], dmu_mRy=1000*d[1],
                   peak_Q0_e=max(abs(d[16:22])), peak_Q2_eRy2=max(abs(d[22:28])),
                   peak_PL=max(abs(d[28:34])), peak_center_Ry=max(abs(d[34:40])),
                   peak_mixed=max(abs(x-y)), peak_initial_feedback=initial, dband_mRy=d[4]*1000)


def csvfile(path, rows):
    with path.open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=rows[0])
        w.writeheader()
        w.writerows(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('root', type=Path)
    run = ap.add_mutually_exclusive_group(required=True)
    run.add_argument('--binary', type=Path)
    run.add_argument('--verify-only', action='store_true')
    ap.add_argument('--grid', nargs='+', type=int, default=[8])
    ap.add_argument('--materials', nargs='+', choices=ELEMENTS)
    ap.add_argument('--density-order', type=int, choices=(2, 4), default=2)
    ap.add_argument('--dense-fe', action='store_true', help='append two reciprocal Fe controls at 16^3 per switch')
    args = ap.parse_args()
    if args.materials is None:
        args.materials = [mat for mat in ELEMENTS if args.density_order == 2 or mat != 'fccPtso']
    if args.density_order == 4 and 'fccPtso' in args.materials:
        ap.error('fourth order currently requires collinear scalar-relativistic spd')
    if args.binary:
        args.binary = args.binary.resolve(strict=True)
        args.root.mkdir(parents=True, exist_ok=False)
    jobs = [(mat, n, ('rs', 'matched', 'k')) for n in args.grid for mat in args.materials]
    if args.dense_fe:
        check(16 not in args.grid, '16 already requested')
        jobs.append(('bccFe', 16, ('matched', 'k')))
    summary, comparisons = [], []
    for mat, n, modes in jobs:
        for cc in ('no', 'cc'):
            runs = {}
            for mode in modes:
                dest = args.root / f'n{n}_{mat}_{mode}_{cc}'
                txt = inputs(mat, n, mode, cc, args.density_order)
                if args.binary:
                    execute(dest, txt, args.binary)
                runs[mode] = audit(dest, mat, n, mode, cc, txt)
                summary.append(runs[mode][2])
            comparisons.extend(compare(mat, n, cc, runs))
            print(mat, n, cc, 'passed', flush=True)
    csvfile(args.root / 'summary.csv', summary)
    csvfile(args.root / 'comparison.csv', comparisons)


if __name__ == '__main__':
    main()
