"""Native B2 CuPt SCFs and independent site-resolved validation. Python 3.9+, NumPy."""
import argparse
from itertools import product
import json
import math
from pathlib import Path
import re

import numpy as np

from run import HERE, TOL, check, csvfile, execute, packed

# Preserve the two elemental sphere volumes, including unequal radii.
R = {'Cu': 2.6689922945, 'Pt': 2.89970874, 'Cu2': 2.6689922945}
ZVAL = {'Cu': 11, 'Pt': 10, 'Cu2': 11}
LABELS = {'runs': ('Cu', 'Pt'), 'swap': ('Pt', 'Cu'), 'null': ('Cu', 'Cu2'), 'gauge': ('Cu', 'Pt')}


def inputs(kind, n, solver, cc, order):
    labels = LABELS[kind]
    wav = np.mean([R[name]**3 for name in labels])**(1/3) / 1.8897259886
    alat = wav*(8*math.pi/3)**(1/3)
    txt = (HERE / 'b2CuPt' / 'input.nml').read_text()
    txt = re.sub(r'    alat = .*', f'    alat = {alat:.14f}', txt)
    txt = re.sub(r'    wav = .*', f'    wav = {wav:.14f}', txt)
    txt = txt.replace("'Cu', 'Pt'", f"'{labels[0]}', '{labels[1]}'")
    txt = txt.replace("gasa_solver = 'rs'", f"gasa_solver = '{solver}'")
    txt = re.sub(r'(    nk?[123] = )8', lambda m: m[1] + str(n), txt)
    if order == 4:
        txt = txt.replace('&self\n', '&self\n    gasa_density_order = 4\n')
    if cc == 'cc':
        txt = txt.replace('ccor_2c = .false.', """ccor_2c = .true.
    ccor_strict = .true.
    ccor_vmt_mode = 'surface_scalar'""")
    files = {'input.nml': txt}
    for name in labels:
        elem = name[:2]
        seed = (HERE / ('fcc'+elem) / (elem+'.nml')).read_text()
        if kind == 'gauge':
            seed = re.sub(r' vmad = .*', ' vmad = 0.125', seed)
        files[name+'.nml'] = seed.replace(f"'{elem}'", f"'{name}'")
    return files


def peak(x):
    return float(np.max(np.abs(x), initial=0.))


def b2_constant():
    """Point-ion Ewald sum for the neutral alternating B2 lattice in units a=1."""
    r = np.array(list(product(range(-9, 10), repeat=3)))
    t = np.linalg.norm(r, axis=1)
    u = np.linalg.norm(r+.5, axis=1)
    # Equal and opposite sources cancel the zero Fourier mode.
    a = 2.
    real = sum(math.erfc(a*d)/d for d in t if d) - sum(math.erfc(a*d)/d for d in u)
    h = t[r.sum(axis=1) % 2 != 0]
    recip = np.sum(2*np.exp(-(math.pi*h/a)**2)/(math.pi*h*h))
    return -(real + recip - 2*a/math.sqrt(math.pi))*math.sqrt(3)/2


MADELUNG = b2_constant()


def scalar(text, key):
    return float(re.search(r'(?m)^\s*' + re.escape(key) + r' =\s*(\S+)', text)[1])


def audit(d, kind, n, order, mode, cc, files):
    labels = LABELS[kind]
    val = np.array([ZVAL[name] for name in labels])
    radius = np.array([R[name] for name in labels])
    status = json.loads((d / 'status.json').read_text())
    check(status['rc'] == 0, f'{d} failed, see out')
    for name, text in files.items():
        check((d / name).read_text().split() == text.split(), f'{d} changed {name}')
    log = (d / 'report.out').read_text()
    check('Converged = T' in log and 'status=ok' in log and 'solver = ' + mode in log
          and 'CCOR23 enabled = ' + ('T' if cc == 'cc' else 'F') in log, f'{d} report')
    steps = int(scalar(log, 'Iteration'))
    def history(filename, cols, site):
        data = np.loadtxt(d / filename, ndmin=2)
        check(data.shape == (2*steps, cols) and np.isfinite(data).all()
              and np.array_equal(data[:, 0], np.repeat(np.arange(1, steps+1), 2))
              and np.array_equal(data[:, site], np.tile([1, 2], steps)), f'{d} {filename}')
        return data.reshape(steps, 2, cols)

    a = history('gasa.dat', 43, 40)
    check(peak(a[:, 0, 1]-a[:, 1, 1]) == 0 and peak(a[:, :, 2]) < 1e-10, f'{d} mu or spin')
    check(a[:, :, 8].max() < 1e-10 and a[:, :, 9].max() < 1e-11 and a[:, :, 10].min() > 1e-10
          and peak(a[:, :, 11:13]) < 1e-11, f'{d} pencil checks')
    check(a[:, :, 6].min() > 1e-12 if cc == 'cc' else peak(a[:, :, 6]) == 0, f'{d} CCOR')
    q = a[:, :, 16:34]
    q0, q2 = q[:, :, :6], q[:, :, 6:12]
    charge_err = max(peak(a[:, :, 15]), peak(a[:, :, 3].sum(1)-val.sum()),
                     peak(q0.sum(2)-a[:, :, 3]), peak(q0.sum(2)-val-a[:, :, 41]))
    check(charge_err < 1e-11 and q0.min() > 0 and q2.min() >= -1e-11
          and np.all(q0 <= np.array([1, 3, 5]*2)+1e-11), f'{d} population')
    spin = q.reshape(steps, 2, 3, 2, 3)
    check(peak(spin[:, :, :, 0]-spin[:, :, :, 1]) < 1e-11, f'{d} spin projection')
    check(peak((q0*(a[:, :, 34:40]+a[:, :, 5:6])).sum(2)-a[:, :, 4]) < 1e-11,
          f'{d} global band centroids')
    seeds = np.array([packed(d/(name+'.nml')) for name in labels])
    x = np.repeat(seeds.reshape(2, 3, 2, 3).mean(2, keepdims=True), 2, axis=2).reshape(2, 18)
    init = x.copy()
    shifts = np.array([scalar(files[name+'.nml'], 'vmad') for name in labels])
    # Same Angstrom/bohr conversion as generalized_bulkmat. Include the sphere boundary term.
    dist = math.sqrt(3)/2 * scalar(files['input.nml'], 'alat') / .52917721
    factor = 2*(1/radius - MADELUNG/dist)
    err, verr, qerr = 0., 0., 0.
    for t in range(steps):
        residual = np.linalg.norm(q[t]-x, axis=1)/9
        err = max(err, peak(residual-a[t, :, 42]), peak(np.max(abs(q[t]-x), axis=1)-a[t, :, 7]))
        verr = max(verr, peak(shifts-a[t, :, 5]))
        x = .55*x+.45*q[t]
        excess = x[:, :6].sum(1)-val
        qerr = max(qerr, abs(excess.sum()))
        shifts = factor*excess
    for i, name in enumerate(labels):
        for suf in ('_out.nml', '_scf.nml'):
            path = d / (name+suf)
            text = path.read_text()
            err = max(err, peak(x[i]-packed(path)))
            verr = max(verr, abs(shifts[i]-scalar(text, 'vmad')))
            for s in (1, 2):
                def array(key):
                    return np.fromstring(text.split(f' {key}(:, {s}) = ')[1].splitlines()[0], sep=',')
                verr = max(verr, peak(array('center_band')-array('shifted_band')-array('enu')-shifts[i]))
    err = max(err, abs(scalar(log, 'Native mixer residual')-np.linalg.norm(residual)/2),
              abs(scalar(log, 'Largest site residual')-max(residual)),
              abs(scalar(log, 'Occupied band sum (Ry)')-sum(a[-1, :, 4])))
    check(max(err, verr, qerr) < 1e-11 and max(residual) < TOL, f'{d} mixer/VMAD {err} {verr} {qerr}')
    transfer = peak(a[:, :, 41])
    check(transfer < TOL if kind == 'null' else abs(excess[0]) > .01, f'{d} transfer {transfer}')
    fourth = 0.
    channels = np.concatenate([a[:, :, 1:5], a[:, :, 16:40]], axis=2)
    if order == 4:
        b = history('gasa4.dat', 57, 56)
        old, new, mixed = b[:, :, 2:20], b[:, :, 20:38], b[:, :, 38:56]
        r = np.linalg.norm(new-old, axis=2)/9
        fourth = max(r[-1])
        shape = b[:, :, 2:56].reshape(steps, 2, 9, 2, 3)
        err = max(err, peak(old[0, :, :12]), peak(old[0, :, 12:]-init[:, 6:12]**2/init[:, :6]),
                  peak(r-b[:, :, 1]), peak(old[1:]-mixed[:-1]), peak(.55*old+.45*new-mixed),
                  peak(shape[:, :, :, 0]-shape[:, :, :, 1]), abs(scalar(log, 'Extra mixer residual')-fourth))
        c3, c4 = new[:, :, 6:12], new[:, :, 12:]
        check('GASA density order = 4' in log and scalar(log, 'Fourth-order radial passes') >= 4*steps
              and fourth < TOL and err < 1e-11 and c4.min() > -1e-11
              and (q2*(c4-q2**2/q0)-c3**2).min() > -1e-12, f'{d} higher moments')
        channels = np.concatenate([channels, new, mixed], axis=2)
    row = dict(case=kind, grid=n, order=order, solver=mode, ccor=cc, steps=steps, wall_s=status['wall'],
               mu_Ry=a[-1, 0, 1], site1=labels[0], site2=labels[1], excess1_e=excess[0], excess2_e=excess[1],
               vmad1_Ry=shifts[0], vmad2_Ry=shifts[1], max_site_delta=max(residual), max_extra_delta=fourth,
               max_charge_err=max(charge_err, qerr), max_mixer_err=err, max_vmad_err_Ry=verr,
               min_metric_eigenvalue=a[:, :, 10].min(), max_Hdef_Ry=peak(a[:, :, 8]), max_Odef=peak(a[:, :, 9]),
               max_abs_K=peak(a[:, :, 6]), peak_transfer_e=transfer)
    return row, channels, x


def compare(left, right, tag, exact):
    a, x, u = left
    b, y, v = right
    if tag == 'swap':
        x, u = x[:, ::-1], u[::-1]
    if tag == 'gauge':
        # Only the first input was translated. Subsequent VMAD comes from mixed charge.
        x = x.copy()
        x[0, :, 0] -= .125
        x[0, :, 3] -= .125*x[0, :, 2]
    common = peak(x[0]-y[0])
    diff = x[-1]-y[-1]
    mixed = peak(u-v)
    # Same tests as the one-site protocol. Extensive band sums are diagnostics.
    end = max(peak(diff[:, :2]), peak(diff[:, 4:22]), peak(diff[:, 28:]), mixed)
    if exact:
        ident = (tag, a['grid'], a['order'], a['ccor'])
        check(common < 1e-11, f'{ident} common-input mismatch {common}')
        check(end < TOL, f'{ident} SCF endpoint mismatch {end}')
    return dict(test=tag, grid=a['grid'], order=a['order'], ccor=a['ccor'],
                left=a['solver'], right=b['solver'], steps_left=len(x), steps_right=len(y),
                initial_peak=common, endpoint_peak=end, mixed_peak=mixed, dmu_Ry=diff[0, 0],
                dCu_mixed_e=u[0, :6].sum()-v[0, :6].sum(), peak_dband_Ry=peak(diff[:, 3]))


def cases(dense):
    for n, order, cc in product(([8, 12, 16] if dense else [8, 12]), (2, 4), ('no', 'cc')):
        if n < 16:
            yield 'runs', n, order, 'rs', cc
        for mode in ('matched', 'k'):
            yield 'runs', n, order, mode, cc
        if n == 8:
            yield 'swap', n, order, 'matched', cc
            yield 'null', n, order, 'matched', cc
            yield 'gauge', n, order, 'k', cc


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('root', type=Path)
    action = ap.add_mutually_exclusive_group(required=True)
    action.add_argument('--verify-only', action='store_true')
    action.add_argument('--binary', type=Path)
    ap.add_argument('--dense', action='store_true', help='also run both 16-cubed reciprocal controls')
    args = ap.parse_args()
    if args.binary:
        check(args.binary.is_file(), f'No executable at {args.binary}')
        args.root.mkdir(parents=True, exist_ok=False)
    results = {}
    for key in cases(args.dense):
        kind, n, order, mode, cc = key
        dest = args.root/kind/f'n{n}_o{order}_{mode}_{cc}'
        files = inputs(kind, n, mode, cc, order)
        if args.binary:
            execute(dest, files, args.binary.resolve())
        results[key] = audit(dest, *key, files)
        print(dest, results[key][0]['steps'], flush=True)
    comparisons = []
    for (kind, n, order, mode, cc), value in results.items():
        if kind in ('swap', 'gauge'):
            comparisons.append(compare(value, results['runs', n, order, mode, cc], kind, True))
        if kind == 'runs' and mode == 'matched':
            rs = results.get(('runs', n, order, 'rs', cc))
            if rs is not None:
                comparisons.append(compare(rs, value, 'recursion', True))
            comparisons.append(compare(rs or value, results['runs', n, order, 'k', cc], 'occupations', False))
    csvfile(args.root/'summary.csv', [data[0] for data in results.values()])
    csvfile(args.root/'comparison.csv', comparisons)
    print('PASS', len(results), 'SCFs', len(comparisons), 'comparisons')


if __name__ == '__main__':
    main()
