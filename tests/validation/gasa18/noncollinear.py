"""Native two-site spin-frame tests on the existing B2 FeCo fixture."""
import argparse
import json
from pathlib import Path
import re

import numpy as np

from axes import moment
from four_windows import inputs
from run import check, execute


def close(label, x, y, tol=1.e-11):
    err = np.max(np.abs(x-y))
    check(err < tol, f'{label} error {err}')
    print(label, err, flush=True)


def normalize(x):
    return x / np.linalg.norm(x, axis=-1, keepdims=True)


def case(args, tag, directions, nsp=4, solver='matched', scale=1., beta=(0., 0.), steps=1, reject=False, forced=False):
    d = args.dest / (args.cc+'_'+tag)
    files = inputs('FeCo', args.n, solver, args.cc, magnetic_soc=True)
    s = re.sub(r'nstep = \d+', f'nstep = {steps}', files['input.nml'])
    s = s.replace('channels_ldos = 2500', 'channels_ldos = 80').replace('nsp = 2', f'nsp = {nsp}')
    s = s.replace('&mix\n', f'&mix\n    magbeta(1:2) = {beta[0]}, {beta[1]}\n')
    if nsp == 4:
        s = s.replace('&self\n', f'&self\n    soc_scale = {scale}\n')
    if forced:
        s = s.replace('force_nonmagnetic(1:2) = .false., .false.', 'force_nonmagnetic(1:2) = .false., .true.')
    files['input.nml'] = s
    for name, v in zip(('Fe.nml', 'Co.nml'), directions):
        files[name] = moment(files[name], v)
    execute(d, files, args.binary)
    rc = json.loads((d/'status.json').read_text())['rc']
    if reject:
        check(rc != 0 and 'magbeta in' in (d/'out').read_text(), 'invalid magbeta accepted')
        return
    check(rc == 0, f'{d} failed')
    def read(file):
        a = np.loadtxt(d/(file+'.dat'), ndmin=2)
        check(len(a) == steps*2 and np.isfinite(a).all(), file)
        return a.reshape(steps, 2, -1)
    data, spin = read('gasa'), read('gasa_spin')
    v = spin[:, :, 3:]
    if nsp >= 3:
        axes = read('gasa_axes')
        old, new = axes[:, :, 2:5], axes[:, :, 5:8]
        initial = normalize(np.asarray(directions))
        if forced:
            initial[1] = (0., 0., 1.)
        close(tag+' input', old[0], initial)
        close(tag+' constraint', axes[:, :, 10], np.array([0., float(forced)]))
        if steps > 1:
            close(tag+' reuse', old[1:], new[:-1])
        z = (v*old).sum(axis=-1)
        close(tag+' projection', spin[:, :, 2], z)
        transverse = np.linalg.norm(v-old*z[..., None], axis=-1)
        if forced:
            check(np.max(np.abs(v[:, 1])) > 1.e-6, 'missing raw hybridization spin')
            close('forced spin', data[:, 1, 2], 0.)
            feedback = data[:, 1, 16:40].reshape(steps, 4, 2, 3)
            close('forced channels', feedback[:, :, 0], feedback[:, :, 1])
            transverse[:, 1] = 0.
        close(tag+' transverse', axes[:, :, 9], transverse)
        b = np.array(beta)[:, None]
        expected = normalize((1-b)*old + b*np.sign(z[..., None])*normalize(v))
        if forced:
            expected[:, 1] = initial[1]
        close(tag+' mixing', new, expected)
        for suffix in ('scf', 'out'):
            saved = []
            for label in ('Fe', 'Co'):
                text = (d/f'{label}_{suffix}.nml').read_text()
                saved.append(np.fromstring(text.split(' mom = ')[1].splitlines()[0], sep=','))
            close(tag+' '+suffix, np.asarray(saved), new[-1])
        if steps > 1 and max(beta) > 0 and not forced:
            check(np.max(np.abs(new-old)) > 1.e-7, 'frozen axes')
    q = np.concatenate([data[:, :, 1:8], data[:, :, 16:], read('gasa4'), read('gasa_windows')], axis=-1)
    return q, v


def suite(args):
    u = np.array([[2., 3., 6.], [-3., 4., -2.]])
    col = u[[0, 0]]
    for k in (3, 4):
        a, m = case(args, 'local'+str(k), col, nsp=k)
        b, n = case(args, 'common'+str(k), col, nsp=k-2)
        close('collinear limit', a, b)
        close('collinear spin', m, n)
    # In the shared frame the second site's channels are reversed.
    opposite = np.array([u[0], -u[0]])
    a, m = case(args, 'opposite', opposite)
    b, n = case(args, 'shared', opposite, nsp=2)
    # Reversing the channel order also reverses the order in which the
    # atomic solver rematches the two spin potentials. Compare at the
    # radial precision, keeping the spin-basis-only checks at 1.e-11.
    close('antiparallel spin', m, n, tol=1.e-9)
    close('antiparallel charge and band energy', a[:, :, 2:4], b[:, :, 2:4], tol=1.e-9)
    local = a[:, 1, 7:31].reshape(-1, 4, 2, 3)
    common = b[:, 1, 7:31].reshape(-1, 4, 2, 3)
    close('antiparallel channels', local, common[:, :, ::-1], tol=1.e-9)
    a, m = case(args, 'scalar', u, nsp=3)
    b, n = case(args, 'zero', u, scale=0.)
    close('zero SOC', a, b)
    close('zero SOC spin', m, n)
    b, n = case(args, 'rotated', np.roll(u, 1, axis=-1), nsp=3)
    close('scalar covariance', a, b)
    close('scalar vector', np.roll(m, 1, axis=-1), n)
    a, m = case(args, 'magnetic', u)
    b, n = case(args, 'reversed', -u)
    close('time reversal', a, b)
    close('spin reversal', m, -n)
    b, n = case(args, 'recursion', u, solver='rs')
    close('real-space moments', a, b)
    close('real-space spin', m, n)
    case(args, 'mix', u, beta=(.35, 0.), steps=2)
    case(args, 'forced', u, beta=(.35, 1.), steps=2, forced=True)
    case(args, 'bad', u, beta=(1.1, 0.), reject=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('dest', type=Path)
    parser.add_argument('--binary', required=True, type=Path)
    parser.add_argument('--n', default=4, type=int)
    args = parser.parse_args()
    args.binary = args.binary.resolve()
    args.dest.mkdir(parents=True)
    for args.cc in ('no', 'cc'):
        suite(args)
