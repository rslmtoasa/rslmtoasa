"""Native B2 CuPt and magnetic FeCo SCFs with site-resolved validation. Python 3.9+, NumPy."""
import argparse
from itertools import product
import json
import math
from pathlib import Path
import re

import numpy as np

from run import HERE, TOL, check, csvfile, execute, packed

# CuPt preserves the elemental sphere volumes. FeCo uses equal, space-filling spheres.
R = {'Cu': 2.6689922945, 'Pt': 2.89970874, 'Cu2': 2.6689922945}
ZVAL = {'Cu': 11, 'Pt': 10, 'Cu2': 11, 'Fe': 8, 'Co': 9, 'Fe2': 8}


def site_labels(kind, magnetic):
    a, b = ('Fe', 'Co') if magnetic else ('Cu', 'Pt')
    if kind == 'swap':
        return b, a
    return a, a+'2' if kind == 'null' else b


def inputs(kind, n, solver, cc, order, magnetic=False):
    labels = site_labels(kind, magnetic)
    fixture = HERE / ('b2FeCo' if magnetic else 'b2CuPt')
    txt = (fixture / 'input.nml').read_text()
    if not magnetic:
        wav = np.mean([R[name]**3 for name in labels])**(1/3) / 1.8897259886
        alat = wav*(8*math.pi/3)**(1/3)
        txt = re.sub(r'    alat = .*', f'    alat = {alat:.14f}', txt)
        txt = re.sub(r'    wav = .*', f'    wav = {wav:.14f}', txt)
    txt = re.sub(r'    label\(1:2\) = .*', f"    label(1:2) = '{labels[0]}', '{labels[1]}'", txt)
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
        seed = ((fixture if magnetic else HERE / ('fcc'+elem)) / (elem+'.nml')).read_text()
        if kind == 'gauge':
            seed = re.sub(r' vmad = .*', ' vmad = 0.125', seed)
        if kind == 'flip':
            seed = re.sub(r':, ([12])\)', lambda m: f':, {3-int(m[1])})', seed)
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
    return float(re.search(r'(?m)^\s*' + re.escape(key) + r' =\s*(\S+)', text)[1].lower().replace('d', 'e'))


def audit(d, kind, n, order, mode, cc, files, magnetic=False):
    labels = site_labels(kind, magnetic)
    val = np.array([ZVAL[name] for name in labels])
    radius = np.array([scalar(files[name+'.nml'], 'ws_r') for name in labels])
    beta = scalar(files['input.nml'], 'beta')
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
    check(peak(a[:, 0, 1]-a[:, 1, 1]) == 0, f'{d} mu')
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
    mz = q0[:, :, :3].sum(2)-q0[:, :, 3:].sum(2)
    check(peak(mz-a[:, :, 2]) < 1e-11, f'{d} spin sum')
    if magnetic:
        sign = -1 if kind == 'flip' else 1
        check(np.all(sign*mz[-1] > 0), f'{d} ferromagnetic orientation')
    else:
        check(peak(a[:, :, 2]) < 1e-10 and peak(spin[:, :, :, 0]-spin[:, :, :, 1]) < 1e-11,
              f'{d} spin projection')
    check(peak((q0*(a[:, :, 34:40]+a[:, :, 5:6])).sum(2)-a[:, :, 4]) < 1e-11,
          f'{d} global band centroids')
    seeds = np.array([packed(d/(name+'.nml')) for name in labels])
    x = seeds if magnetic else np.repeat(seeds.reshape(2, 3, 2, 3).mean(2, keepdims=True), 2, axis=2).reshape(2, 18)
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
        x = (1-beta)*x+beta*q[t]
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
    if magnetic:
        lines = log.split('Site, mixed electron excess (e), VMAD (Ry), spin (muB)\n')[1].splitlines()
        table = np.loadtxt(lines[:2])
        check(table.shape == (2, 4) and np.isfinite(table).all(), f'{d} site report')
        err = max(err, peak(table-np.column_stack(([1, 2], excess, shifts, mz[-1]))),
                  abs(scalar(log, 'Spin moment z (muB)')-sum(mz[-1])),
                  abs(scalar(log, 'Fermi energy (Ry)')-a[-1, 0, 1]))
        if kind != 'null':
            check(excess[labels.index('Fe')] < 0 < excess[labels.index('Co')], f'{d} transfer direction')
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
                  peak(r-b[:, :, 1]), peak(old[1:]-mixed[:-1]), peak((1-beta)*old+beta*new-mixed),
                  abs(scalar(log, 'Extra mixer residual')-fourth))
        if not magnetic:
            err = max(err, peak(shape[:, :, :, 0]-shape[:, :, :, 1]))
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
    if magnetic:
        row.update(spin1_muB=mz[-1, 0], spin2_muB=mz[-1, 1], spin_cell_muB=sum(mz[-1]))
    return row, channels, x


def compare(left, right, tag, exact):
    a, x, u = left
    b, y, v = right
    if tag == 'swap':
        x, u = x[:, ::-1], u[::-1]
    if tag == 'flip':
        # Restore the original orientation in every (spin, shell) group and signed moment.
        x = x.copy()
        x[:, :, 1] *= -1
        paired = x[:, :, 4:].reshape(len(x), 2, -1, 2, 3)
        x[:, :, 4:] = paired[:, :, :, ::-1].reshape(len(x), 2, -1)
        u = u.reshape(2, -1, 2, 3)[:, :, ::-1].reshape(2, -1)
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
    if tag == 'flip':
        end = max(end, peak(diff[:, 2]), peak(diff[:, 22:28]), peak(u[:, :6].sum(1)-v[:, :6].sum(1)))
    if exact:
        ident = (tag, a['grid'], a['order'], a['ccor'])
        if tag == 'flip':
            # Independent radial rematches change H and O slightly. Their first
            # SCF outputs are not a common-pencil solver test (see test_solver).
            check(common < TOL, f'{ident} spin-reversed rematch mismatch {common}')
        else:
            check(common < 1e-11, f'{ident} common-input mismatch {common}')
        check(end < TOL, f'{ident} SCF endpoint mismatch {end}')
    delta = {f"d{b['site1']}_mixed_e": u[0, :6].sum()-v[0, :6].sum()}
    return dict(test=tag, grid=a['grid'], order=a['order'], ccor=a['ccor'],
                left=a['solver'], right=b['solver'], steps_left=len(x), steps_right=len(y),
                initial_peak=common, endpoint_peak=end, mixed_peak=mixed, dmu_Ry=diff[0, 0],
                **delta, peak_dband_Ry=peak(diff[:, 3]))


def cases(dense, magnetic=False):
    for n, order, cc in product(([8, 12, 16] if dense else [8, 12]), (2, 4), ('no', 'cc')):
        if n < 16:
            yield 'runs', n, order, 'rs', cc
        for mode in ('matched', 'k'):
            yield 'runs', n, order, mode, cc
        if n == 8:
            yield 'swap', n, order, 'matched', cc
            yield 'null', n, order, 'matched', cc
            yield 'gauge', n, order, 'k', cc
            if magnetic:
                yield 'flip', n, order, 'matched', cc


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('root', type=Path)
    action = ap.add_mutually_exclusive_group(required=True)
    action.add_argument('--verify-only', action='store_true')
    action.add_argument('--binary', type=Path)
    ap.add_argument('--dense', action='store_true', help='also run both 16-cubed reciprocal controls')
    ap.add_argument('--magnetic', action='store_true', help='use spin-polarized B2 FeCo and test spin reversal')
    args = ap.parse_args()
    if args.binary:
        check(args.binary.is_file(), f'No executable at {args.binary}')
        args.root.mkdir(parents=True, exist_ok=False)

    def run_case(key, refine=False):
        kind, n, order, mode, cc = key
        base = args.root/'refined' if refine else args.root
        dest = base/kind/f'n{n}_o{order}_{mode}_{cc}'
        files = inputs(kind, n, mode, cc, order, args.magnetic)
        if refine:
            txt = files['input.nml']
            check(scalar(txt, 'conv_thr') == TOL, 'Unexpected SCF threshold')
            files['input.nml'] = txt.replace('conv_thr = 5.0d-9', 'conv_thr = 1.0d-9')
            check(scalar(files['input.nml'], 'conv_thr') == 1e-9, 'Could not tighten SCF threshold')
        if args.binary:
            execute(dest, files, args.binary.resolve())
        result = audit(dest, *key, files, args.magnetic)
        if refine:
            row = result[0]
            check(max(row['max_site_delta'], row['max_extra_delta']) < 1e-9, f'{dest} refinement')
        print(dest, result[0]['steps'], flush=True)
        return result

    results = {key: run_case(key) for key in cases(args.dense, args.magnetic)}
    refined, original = [], []
    comparisons = []
    for (kind, n, order, mode, cc), value in results.items():
        if kind in ('swap', 'gauge', 'flip'):
            comparisons.append(compare(value, results['runs', n, order, mode, cc], kind, True))
        if kind == 'runs' and mode == 'matched':
            rs = results.get(('runs', n, order, 'rs', cc))
            if rs is not None:
                # Solvers may stop one step apart close to the threshold. Keep
                # the original comparison and restart both from identical seeds
                # at higher precision. Never relax a solver or endpoint check.
                pair = compare(rs, value, 'recursion', False)
                if (args.magnetic and pair['steps_left'] != pair['steps_right']
                        and pair['initial_peak'] < 1e-11 and pair['endpoint_peak'] >= TOL):
                    original.append(pair)
                    print('Refining independently stopped SCFs', pair, flush=True)
                    left = run_case((kind, n, order, 'rs', cc), True)
                    right = run_case((kind, n, order, mode, cc), True)
                    refined.extend([left[0], right[0]])
                    comparisons.append(compare(left, right, 'recursion', True))
                else:
                    comparisons.append(compare(rs, value, 'recursion', True))
            comparisons.append(compare(rs or value, results['runs', n, order, 'k', cc], 'occupations', False))
    if refined:
        csvfile(args.root/'refined'/'summary.csv', refined)
        csvfile(args.root/'refined'/'original.csv', original)
    csvfile(args.root/'summary.csv', [data[0] for data in results.values()])
    csvfile(args.root/'comparison.csv', comparisons)
    print('PASS', len(results), 'SCFs', len(comparisons), 'comparisons')


if __name__ == '__main__':
    main()
