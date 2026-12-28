"""Native G-ASA energy tests. Run with --binary in a fresh directory or replay existing outputs."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import re

import numpy as np

import multisite
import run
from run import check, packed
from multisite import MADELUNG, scalar, peak


def cases():
    # Same potential, translated common energy zero. Include both single-site
    # builders, both spin layouts, and a two-site CCOR control.
    for nsp, solver, material in [(1, 'rs', 'Fe'), (2, 'k', 'Fe'), (4, 'matched', 'Fe'),
                                  (3, 'rs', 'Fe'), (1, 'matched', 'CuPt')]:
        for shift in (0, 0.125):
            yield f'zero_{material}_{nsp}_{shift}', material, nsp, solver, 4, 1, 'cc', 1, shift
    # One short, independent run writes the atomic input to iteration two.
    yield 'rematch', 'CuPt', 2, 'matched', 4, 4, 'cc', 1, None
    for mat, nsp, order, windows, cc in [('Fe', 1, 2, 1, 'no'), ('Fe', 2, 4, 1, 'cc'),
                                         ('CuPt', 2, 4, 4, 'cc'), ('FeCo', 4, 4, 4, 'no')]:
        for solver in ('matched', 'rs'):
            yield f'{mat}_{nsp}_{solver}', mat, nsp, solver, order, windows, cc, 160, None


def prepare(mat, nsp, solver, order, windows, cc, steps, shift):
    if mat == 'Fe':
        labels = ['Fe']
        files = run.inputs('bccFe', 4, solver, cc, order)
    else:
        labels = ['Fe', 'Co'] if mat == 'FeCo' else ['Cu', 'Pt']
        files = multisite.inputs('runs', 4, solver, cc, order, mat == 'FeCo')
    inp = files['input.nml'].replace('nsp = 1', 'nsp = '+str(nsp))
    if windows == 4:
        inp = inp.replace('&self\n', '&self\n    gasa_density_windows = 4\n')
    files['input.nml'] = re.sub(r'nstep = \d+', f'nstep = {steps}', inp).replace('channels_ldos = 2500', 'channels_ldos = 128')
    if shift is not None:
        for name in labels:
            files[name+'.nml'] = re.sub(r' vmad = .*', f' vmad = {shift}', files[name+'.nml'])
    return labels, files


def validate(dest, labels, steps):
    check(json.loads((dest/'status.json').read_text())['rc'] == 0, f'{dest} failed, see out')
    report = (dest/'report.out').read_text()
    a = np.loadtxt(dest/'gasa_energy.dat', ndmin=2)
    g = np.loadtxt(dest/'gasa.dat', ndmin=2).reshape(len(a), len(labels), -1)
    check(a.shape[1] == 17 and np.isfinite(a).all() and (a[:, -1] == 1).all(), f'{dest} energy trace')
    check(np.array_equal(a[:, 0], np.arange(1, len(a)+1)), f'{dest} steps')
    inp = (dest/'input.nml').read_text()
    beta = scalar(inp, 'beta')
    z = np.array([multisite.ZVAL[x] for x in labels])
    nv = np.array([sum(packed(dest/(x+'.nml'))[:6]) for x in labels])
    radius = np.array([scalar((dest/(x+'.nml')).read_text(), 'ws_r') for x in labels])
    # Independent Ewald evaluation, including the zero-boundary sphere term.
    factor = 2*(1/radius - MADELUNG/(np.sqrt(3)/2*scalar(inp, 'alat')/.52917721))
    err = 0.
    for j, row in enumerate(g):
        _, band, shift, sev, sec, t, u, exc, spheres, mad, delta, total, net, vh, mu, nuc, _ = a[j]
        dq = nv-z
        v = row[:, 5]
        if j and len(labels) == 2:
            err = max(err, peak(v-factor*dq), abs(mad-0.5*np.dot(dq, factor*dq)))
        # Rebuild the occupied sum from the independent projected centroids.
        eb = np.sum(row[:, 16:22]*(row[:, 34:40]+v[:, None]))
        err = max(err, abs(dq.sum()-net), abs(eb-band), abs(row[:, 4].sum()-band),
                  abs(nv@v-shift), abs(0.5*dq@v-mad), abs(t+u+exc-spheres),
                  abs(eb-shift-sev-delta), abs(sev+sec-vh-mu-t), abs(0.5*(vh+nuc)-u),
                  abs(eb-shift+sec-0.5*vh+0.5*nuc-mu+exc+mad-total))
        nv = (1-beta)*nv + beta*row[:, 16:22].sum(axis=1)
    check(err < 2e-10, f'{dest} energy reconstruction {err}')
    if 'nsp = 1' in inp:
        for x in labels:
            for suffix in ('out', 'scf'):
                atom = (dest/f'{x}_{suffix}.nml').read_text()
                lmom = np.fromstring(atom.split(' lmom = ')[1].splitlines()[0], sep=',')
                check(np.array_equal(lmom, np.zeros(3)), f'{dest} stale scalar orbital moment')
    key = 'G-ASA total energy (Ry)'
    if steps > 1:
        check('Converged = T' in report and abs(scalar(report, key)-a[-1,11]) < 1e-10, f'{dest} final energy')
        if len(labels) == 2:
            check(abs(a[-1,9]) > 1e-8, f'{dest} trivial Madelung term')
    else:
        check('Converged = F' in report and key not in report, f'{dest} premature total')
    return a, g, err


def common_input(args):
    # At this point the independent Fe T2 histories can have different
    # radial subtotals. Start both solvers from exactly one of those states.
    saved = args.dest/'t2_seed'
    if args.binary:
        _, files = prepare('Fe', 1, 'rs', 2, 1, 'no', 36, None)
        run.execute(saved, files, args.binary.resolve())
    check(len(np.loadtxt(saved/'gasa.dat', ndmin=2)) == 36, 'T2 radial seed')
    results = []
    for solver in ('matched', 'rs'):
        labels, files = prepare('Fe', 1, solver, 2, 1, 'no', 1, None)
        files['Fe.nml'] = (saved/'Fe_out.nml').read_text()
        d = args.dest/('t2_replay_'+solver)
        if args.binary:
            run.execute(d, files, args.binary.resolve())
        check((d/'Fe.nml').read_text() == files['Fe.nml'], 'different frozen inputs')
        results.append(validate(d, labels, 1)[0])
    err = peak(results[0]-results[1])
    check(err < 1e-11, f'common-input T2 energy {err}')
    print('common-input T2, all terms', err)


def legacy_check(args):
    outputs = ('totaldos.out', 'magneticdos.out', 'Fe_out.nml', 'Fe_scf.nml',
               'Fe_dos.out', 'Fe_orbital_dos.out', 'fermi.out', 'report.out')
    for nsp in (1, 2):
        files = run.inputs('bccFe', 4, 'off', 'no')
        txt = files['input.nml'].replace('hoh = .false.', 'hoh = .true.')
        txt = txt.replace('nstep = 160', 'nstep = 2').replace('nsp = 1', f'nsp = {nsp}')
        txt = txt.replace('channels_ldos = 2500', 'channels_ldos = 500').replace('lld = 200', 'lld = 80')
        files['input.nml'] = txt.replace('energy_min = -1.5', 'energy_min = -2.0').replace('energy_max = 2.0', 'energy_max = 4.0')
        root = args.dest/f'hoh_{nsp}'
        for name, exe in [('base', args.baseline), ('test', args.binary)]:
            run.execute(root/name, files, exe.resolve())
            check(json.loads((root/name/'status.json').read_text())['rc'] == 0, f'{root/name} failed')
        for name in outputs:
            check((root/'base'/name).read_bytes() == (root/'test'/name).read_bytes(), f'{root} changed {name}')
        print('hoh nsp', nsp, len(outputs), 'identical files')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('dest', type=Path)
    p.add_argument('--binary', type=Path)
    p.add_argument('--baseline', type=Path, help='also compare hoh to a pre-change build with identical compiler flags')
    p.add_argument('--jobs', type=int, default=1)
    args = p.parse_args()
    if args.baseline and not args.binary:
        p.error('--baseline requires --binary')
    if args.binary:
        args.dest.mkdir(parents=True, exist_ok=False)

    def check_case(spec):
        tag, mat, nsp, solver, order, windows, cc, steps, shift = spec
        labels, files = prepare(*spec[1:])
        d = args.dest/tag
        if args.binary:
            run.execute(d, files, args.binary.resolve())
        a, g, err = validate(d, labels, steps)
        print(tag, len(a), 'replay', err, 'closure', a[-1,10], 'total', a[-1,11], flush=True)
        return tag, (a, g)

    with ThreadPoolExecutor(args.jobs) as pool:
        data = dict(pool.map(check_case, cases()))
    for tag, (a, g) in data.items():
        if tag.endswith('_0.125'):
            b, h = data[tag[:-5]+'0']
            err = max(peak(a[:, 3:]-b[:, 3:]), peak(g[..., 1]-h[..., 1]-.125),
                      peak(g[..., 2:4]-h[..., 2:4]), peak(g[..., 16:]-h[..., 16:]),
                      peak(g[..., 4]-h[..., 4]-.125*h[..., 3]))
            print(tag, 'gauge discrepancy', err)
            check(err < 2e-10, f'{tag} energy gauge {err}')
        if tag.endswith('_rs'):
            b, _ = data[tag[:-2]+'matched']
            check(a.shape == b.shape, f'{tag} different iteration counts')
            err = peak(a[:, 11]-b[:, 11])
            final = abs(a[-1, 11]-b[-1, 11])
            corr = peak(a[:, 9:11]-b[:, 9:11])
            print(tag, 'trajectory', err, 'Madelung and closure', corr, 'converged', final)
            check(peak(a[0]-b[0]) < 1e-11 and corr < 1e-9 and final < run.TOL,
                  f'{tag} RS vs matched')
    # Verify that the radial terms are evaluated at the same state as the
    # pencil. Avoid cancellation between atomic double-counting components.
    for suffix in ('out', 'scf'):
        atoms = [(args.dest/'rematch'/f'{s}_{suffix}.nml').read_text() for s in ('Cu','Pt')]
        values = [sum(scalar(t,key) for t in atoms) for key in ('sumev','sumec','ekin','utot','rhoeps','etot')]
        err = peak(data['CuPt_2_matched'][0][1, 3:9]-values)
        check(err < 1e-10, f'{suffix} mismatch against previous radial state {err}')
        print(suffix, 'independent atomic input check', err)
    common_input(args)
    if args.baseline:
        legacy_check(args)


if __name__ == '__main__':
    main()
