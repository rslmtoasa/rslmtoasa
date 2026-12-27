"""Run and audit the collinear NiAs MnTe generalized-ASA fixture. Python 3.9+, NumPy."""
import argparse
from functools import lru_cache
from itertools import product
import json
import math
from pathlib import Path
import re

import numpy as np

from run import HERE, TOL, check, csvfile, execute, packed
from multisite import peak, scalar

NAMES = ('Mn1', 'Mn2', 'Te1', 'Te2')
Z = np.array([7., 7., 6., 6.])
SWAP = [1, 0, 3, 2]


def inputs(kind, n, order, solver, cc, refine=False):
    files = {p.name: p.read_text() for p in (HERE/'afmMnTe').glob('*.nml')}
    t = files['input.nml'].replace("gasa_solver = 'rs'", f"gasa_solver = '{solver}'")
    t = re.sub(r'(    nk?[123] = )8', lambda m: m[1]+str(n), t)
    if order == 4:
        t = t.replace('&self\n', '&self\n    gasa_density_order = 4\n')
    if cc == 'cc':
        t = t.replace('ccor_2c = .false.', """ccor_2c = .true.
    ccor_strict = .true.
    ccor_vmt_mode = 'surface_scalar'""")
    if refine:
        t = t.replace('conv_thr = 5.0e-09', 'conv_thr = 1.0e-09')
    if kind == 'flip':
        # Te seeds have equal populations and potentials for both spins.
        first = files['Mn1.nml']
        files['Mn1.nml'] = files['Mn2.nml'].replace('Mn2', 'Mn1')
        files['Mn2.nml'] = first.replace('Mn1', 'Mn2')
    if kind == 'gauge':
        for site in NAMES:
            files[site+'.nml'] = files[site+'.nml'].replace('vmad = 0.0', 'vmad = 0.125')
    if kind == 'swap':
        # Permute the positions and the labels together.
        lines = files['lattice.nml'].splitlines()
        idx = [i for i, v in enumerate(lines) if v.startswith('crd(')]
        old = lines.copy()
        for i, j in enumerate(SWAP):
            lines[idx[i]] = old[idx[i]].split('=')[0]+'='+old[idx[j]].split('=')[1]
        files['lattice.nml'] = '\n'.join(lines)+'\n'
        t = t.replace("'Mn1', 'Mn2', 'Te1', 'Te2'", "'Mn2', 'Mn1', 'Te2', 'Te1'")
    files['input.nml'] = t
    return files


@lru_cache(None)
def ewald(lattice, alat):
    """Independent 3D tin-foil Coulomb matrix in inverse bohr, no sphere term."""
    def vectors(key):
        rows = [v.split('=')[1] for v in lattice.splitlines() if v.startswith(key+'(')]
        return np.array([np.fromstring(v, sep=',') for v in rows])*alat/.52917721

    a, pos = vectors('a'), vectors('crd')
    vol = abs(np.linalg.det(a))
    eta = 2.3/vol**(1/3)
    h = np.indices((19,)*3).reshape(3, -1).T-9
    r = h @ a
    g = 2*np.pi*(h[np.any(h != 0, axis=1)] @ np.linalg.inv(a).T)
    g2 = np.sum(g*g, axis=1)
    weight = 4*np.pi/vol*np.exp(-g2/(4*eta**2))/g2
    matrix = np.zeros((4, 4))
    for i, j in product(range(4), repeat=2):
        shift = pos[i]-pos[j]
        radii = np.linalg.norm(r+shift, axis=1)
        real = math.fsum(math.erfc(eta*d)/d for d in radii if d)
        reciprocal = np.cos(g @ shift) @ weight
        matrix[i, j] = real+reciprocal-math.pi/(vol*eta**2)-(i == j)*2*eta/math.sqrt(math.pi)
    return matrix


def audit(d, key, files):
    kind, n, order, mode, cc = key
    labels = [NAMES[i] for i in SWAP] if kind == 'swap' else NAMES
    permutation = [labels.index(s) for s in NAMES]
    status = json.loads((d/'status.json').read_text())
    check(status['rc'] == 0, f'{d} failed')
    for filename, expected in files.items():
        check((d/filename).read_text().split() == expected.split(), f'{d} changed {filename}')
    log = (d/'report.out').read_text()
    check('Converged = T' in log and 'status=ok' in log and 'solver = '+mode in log
          and 'CCOR23 enabled = '+('T' if cc == 'cc' else 'F') in log, f'{d} SCF')
    steps = int(scalar(log, 'Iteration'))
    beta = scalar(files['input.nml'], 'beta')
    tol = scalar(files['input.nml'], 'conv_thr')
    check(tol <= TOL and beta == .2, f'{d} controls')

    def history(filename, cols, site):
        data = np.loadtxt(d/filename, ndmin=2)
        check(data.shape == (4*steps, cols) and np.isfinite(data).all()
              and np.array_equal(data[:, 0], np.repeat(np.arange(1, steps+1), 4))
              and np.array_equal(data[:, site], np.tile([1, 2, 3, 4], steps)), f'{d} {filename}')
        return data.reshape(steps, 4, cols)

    a = history('gasa.dat', 43, 40)
    check(peak(a[:, :, 1]-a[:, :1, 1]) == 0, f'{d} chemical potential')
    check(peak(a[:, :, 8]) < 1e-10 and peak(a[:, :, 9]) < 1e-11 and a[:, :, 10].min() > 1e-10
          and peak(a[:, :, 11:13]) < 1e-11, f'{d} pencil')
    check(a[:, :, 6].min() > 1e-12 if cc == 'cc' else peak(a[:, :, 6]) == 0, f'{d} CCOR')
    q = a[:, :, 16:34]
    q0, q2 = q[:, :, :6], q[:, :, 6:12]
    mz = q0[:, :, :3].sum(2)-q0[:, :, 3:].sum(2)
    charge_err = max(peak(a[:, :, 15]), peak(a[:, :, 3].sum(1)-Z.sum()),
                     peak(q0.sum(2)-a[:, :, 3]), peak(q0.sum(2)-Z-a[:, :, 41]))
    check(charge_err < 1e-11 and q0.min() > 0 and q2.min() >= -1e-11
          and np.all(q0 <= np.array([1, 3, 5]*2)+1e-11), f'{d} populations')
    check(peak(mz-a[:, :, 2]) < 1e-11, f'{d} spin sum')
    check(peak((q0*(a[:, :, 34:40]+a[:, :, 5:6])).sum(2)-a[:, :, 4]) < 1e-11,
          f'{d} band centroids')
    init = np.array([packed(d/(s+'.nml')) for s in labels])
    x = init.copy()
    radius = np.array([scalar(files[s+'.nml'], 'ws_r') for s in labels])
    shifts = np.array([scalar(files[s+'.nml'], 'vmad') for s in labels])
    matrix = ewald(files['lattice.nml'], scalar(files['input.nml'], 'alat'))
    factor = 2*(matrix+np.diag(1/radius))
    err, verr = 0., 0.
    for i in range(steps):
        residual = np.linalg.norm(q[i]-x, axis=1)/9
        err = max(err, peak(residual-a[i, :, 42]), peak(np.max(abs(q[i]-x), axis=1)-a[i, :, 7]))
        verr = max(verr, peak(shifts-a[i, :, 5]))
        x = (1-beta)*x+beta*q[i]
        excess = x[:, :6].sum(1)-Z
        charge_err = max(charge_err, abs(excess.sum()))
        shifts = factor @ excess
    for i, site in enumerate(labels):
        for suffix in ('_scf.nml', '_out.nml'):
            path = d/(site+suffix)
            text = path.read_text()
            err = max(err, peak(x[i]-packed(path)))
            verr = max(verr, abs(shifts[i]-scalar(text, 'vmad')))
            for spin in (1, 2):
                def vec(k):
                    return np.fromstring(text.split(f' {k}(:, {spin}) = ')[1].splitlines()[0], sep=',')
                verr = max(verr, peak(vec('center_band')-vec('shifted_band')-vec('enu')-shifts[i]))
    report = np.loadtxt(log.split('Site, mixed electron excess (e), VMAD (Ry), spin (muB)\n')[1].splitlines()[:4])
    err = max(err, peak(report-np.column_stack((np.arange(1, 5), excess, shifts, mz[-1]))),
              abs(scalar(log, 'Native mixer residual')-np.linalg.norm(residual)/4),
              abs(scalar(log, 'Largest site residual')-max(residual)),
              abs(scalar(log, 'Occupied band sum (Ry)')-sum(a[-1, :, 4])),
              abs(scalar(log, 'Fermi energy (Ry)')-a[-1, 0, 1]),
              abs(scalar(log, 'Spin moment z (muB)')-sum(mz[-1])))
    check(max(err, verr, charge_err) < 1e-11 and max(residual) < tol,
          f'{d} mixer, VMAD, charge {err} {verr} {charge_err}')
    fourth = 0.
    channels = np.concatenate([a[:, :, 1:5], a[:, :, 16:40]], axis=2)
    check(('GASA density order = 4' in log) == (order == 4), f'{d} density order')
    if order == 4:
        b = history('gasa4.dat', 57, 56)
        old, new, mixed = b[:, :, 2:20], b[:, :, 20:38], b[:, :, 38:56]
        r = np.linalg.norm(new-old, axis=2)/9
        fourth = max(r[-1])
        err = max(err, peak(old[0, :, :12]), peak(old[0, :, 12:]-init[:, 6:12]**2/init[:, :6]),
                  peak(r-b[:, :, 1]), peak(old[1:]-mixed[:-1]), peak((1-beta)*old+beta*new-mixed),
                  abs(scalar(log, 'Extra mixer residual')-fourth))
        c3, c4 = new[:, :, 6:12], new[:, :, 12:]
        check('GASA density order = 4' in log and scalar(log, 'Fourth-order radial passes') >= 8*steps
              and fourth < tol and err < 1e-11 and c4.min() > -1e-11
              and (q2*(c4-q2**2/q0)-c3**2).min() > -1e-12, f'{d} higher moments')
        channels = np.concatenate([channels, new, mixed], axis=2)

    # Restore physical labels before comparing the independent runs.
    spin = mz[-1, permutation]
    gain = excess[permutation]
    sign = -1 if kind == 'flip' else 1
    check(sign*spin[0] > 0 and sign*spin[1] < 0, f'{d} Mn orientation')
    symmetry = max(abs(sum(spin)), abs(spin[0]+spin[1]), peak(spin[2:]), peak(gain-gain[SWAP]))
    check(symmetry < TOL, f'{d} magnetic or site symmetry {symmetry}')
    row = dict(case=kind, grid=n, order=order, solver=mode, ccor=cc, steps=steps, wall_s=status['wall'],
               mu_Ry=a[-1, 0, 1], cell_muB=sum(spin), Mn_to_Te_e=np.mean(gain[2:]),
               max_site_delta=max(residual), max_extra_delta=fourth,
               max_charge_err=charge_err, max_mixer_err=err, max_vmad_err_Ry=verr,
               min_metric_eigenvalue=a[:, :, 10].min(), max_Hdef_Ry=peak(a[:, :, 8]), max_Odef=peak(a[:, :, 9]),
               max_abs_K=peak(a[:, :, 6]), symmetry_error=symmetry)
    for i, s in enumerate(NAMES):
        row[s+'_muB'] = spin[i]
        row[s+'_gain_e'] = gain[i]
        row[s+'_VMAD_Ry'] = shifts[permutation[i]]
    return row, channels[:, permutation], x[permutation]


def compare(left, right, tag, exact):
    a, x, u = left
    b, y, v = right
    if tag == 'flip':
        # Restore the original orientation in every (spin, shell) group and signed moment.
        x = x.copy()
        x[:, :, 1] *= -1
        paired = x[:, :, 4:].reshape(len(x), 4, -1, 2, 3)
        x[:, :, 4:] = paired[:, :, :, ::-1].reshape(len(x), 4, -1)
        u = u.reshape(4, -1, 2, 3)[:, :, ::-1].reshape(4, -1)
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
    return dict(test=tag, grid=a['grid'], order=a['order'], ccor=a['ccor'],
                left=a['solver'], right=b['solver'], steps_left=len(x), steps_right=len(y),
                initial_peak=common, endpoint_peak=end, mixed_peak=mixed, dmu_Ry=diff[0, 0],
                dMn1_mixed_e=u[0, :6].sum()-v[0, :6].sum(), peak_dband_Ry=peak(diff[:, 3]))


def cases(dense):
    for n, order, cc in product(([4, 8, 12] if dense else [4, 8]), (2, 4), ('no', 'cc')):
        if n < 12:
            yield 'runs', n, order, 'rs', cc
        for mode in ('matched', 'k'):
            yield 'runs', n, order, mode, cc
        if n == 4:
            yield 'swap', n, order, 'matched', cc
            yield 'flip', n, order, 'matched', cc
            yield 'gauge', n, order, 'k', cc


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('root', type=Path)
    action = ap.add_mutually_exclusive_group(required=True)
    action.add_argument('--verify-only', action='store_true')
    action.add_argument('--binary', type=Path)
    ap.add_argument('--dense', action='store_true', help='also run both 12-cubed reciprocal controls')
    args = ap.parse_args()
    if args.binary:
        check(args.binary.is_file(), f'No executable at {args.binary}')
        args.root.mkdir(parents=True, exist_ok=False)

    def run_case(key, refine=False):
        kind, n, order, mode, cc = key
        base = args.root/'refined' if refine else args.root
        dest = base/kind/f'n{n}_o{order}_{mode}_{cc}'
        files = inputs(*key, refine)
        if refine:
            check(scalar(files['input.nml'], 'conv_thr') == 1e-9, 'Could not tighten SCF threshold')
        if args.binary:
            execute(dest, files, args.binary.resolve())
        result = audit(dest, key, files)
        if refine:
            row = result[0]
            check(max(row['max_site_delta'], row['max_extra_delta']) < 1e-9, f'{dest} refinement')
        print(dest, result[0]['steps'], flush=True)
        return result

    results = {key: run_case(key) for key in cases(args.dense)}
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
                if (pair['steps_left'] != pair['steps_right']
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
