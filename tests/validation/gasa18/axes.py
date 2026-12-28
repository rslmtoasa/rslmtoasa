"""One-step spin-frame checks on existing G-ASA seeds. Run in a new directory."""
import argparse
import json
from pathlib import Path
import re

import numpy as np

import four_windows
from run import check, execute


def moment(text, v):
    text = re.sub(r'(?im)^ *mom *=.*$', '', text)
    return text.replace('&par\n', '&par\n mom = '+', '.join(map(str, v))+'\n')


def first(args, tag, v, solver='matched', *, local=False, second=None,
          scale=1, material='MnTe', cc='cc', scalar=False, reject=False):
    files = four_windows.inputs(material, args.n, solver, cc, magnetic_soc=not scalar)
    inp = re.sub(r'nstep = \d+', 'nstep = 1', files['input.nml'])
    if not scalar:
        inp = inp.replace('&self\n', f'&self\n    soc_scale = {scale}\n')
    if v is not None:
        if material == 'MnTe':
            if local:
                files['Mn2.nml'] = files['Mn1.nml'].replace('Mn1', 'Mn2')
            other = second if second is not None else -np.array(v)
            files['Mn1.nml'] = moment(files['Mn1.nml'], v)
            files['Mn2.nml'] = moment(files['Mn2.nml'], other)
            inp = inp.replace('&mix\n', '&mix\n    magbeta(1:4) = 4*0.0\n')
        else:
            files['Fe.nml'] = moment(files['Fe.nml'], v)
    files['input.nml'] = inp
    d = args.dest/tag
    execute(d, files, args.binary)
    rc = json.loads((d/'status.json').read_text())['rc']
    if reject:
        check(rc != 0 and 'requires collinear mom' in (d/'out').read_text(), 'skew axes accepted')
        return
    check(rc == 0, f'{d} failed, see out')
    data = np.loadtxt(d/'gasa.dat', ndmin=2)
    spin = np.loadtxt(d/'gasa_spin.dat', ndmin=2)
    axis = np.array(v if v is not None else [0, 0, 1], dtype=float)
    axis /= np.linalg.norm(axis)
    check(spin.shape == (len(data), 6) and np.isfinite(spin).all(), tag)
    check(np.max(abs(spin[:, 3:]@axis-data[:, 2])) < 1.e-11, f'{tag} lab projection')
    return data, spin[:, 3:]


def close(a, b, label):
    err = np.max(abs(a-b))
    check(err < 1.e-11, f'{label} mismatch {err}')
    print(label, err)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('dest', type=Path)
    parser.add_argument('--binary', required=True, type=Path)
    parser.add_argument('--n', default=4, type=int)
    args = parser.parse_args()
    args.binary = args.binary.resolve()
    args.dest.mkdir(parents=True)
    x, y, z = np.eye(3)
    first(args, 'reject', x, second=y, reject=True)
    old, _ = first(args, 'default', None)
    named, _ = first(args, 'explicit_z', z)
    close(old, named, 'default and explicit z')
    for cc in ('no', 'cc'):
        def run(tag, axis, **kw):
            return first(args, cc+'_'+tag, axis, cc=cc, **kw)
        a, m = run('signed', 2*y)
        check(m[0, 1] > 1 and m[1, 1] < -1, 'AFM seed')
        check(abs(m[:, 2].sum()) > 1.e-10, 'missing MnTe transverse spin')
        for tag, other in [('local', run('local', y, local=True)),
                           ('shared', run('shared', y, second=y)),
                           ('rs', run('rs', y, solver='rs'))]:
            b, v = other
            # Solver residuals and spectral diagnostics occupy columns 9..16.
            close(a[:, :8], b[:, :8], cc+' '+tag+' observables')
            close(a[:, 16:], b[:, 16:], cc+' '+tag+' feedback')
            close(m, v, cc+' '+tag+' spin')
        _, rev = run('reversed', -y)
        close(m, -rev, cc+' time reversal')
        _, forbidden = run('x', x)
        close(forbidden[:, 2].sum(), 0., cc+' x forbidden z')
        _, tilted = run('tilted', [12, 16, 15], scale=0, material='bccFe')
        _, col = run('collinear', None, scale=0, material='bccFe')
        close(tilted[0], col[0, 2]*np.array([12, 16, 15])/25, cc+' scalar rotation')
        _, sm = run('scalar', y, scalar=True, local=True)
        _, zm = run('zero', y, scale=0)
        close(sm, zm, cc+' zero SOC')


if __name__ == '__main__':
    main()
