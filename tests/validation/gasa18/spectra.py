"""Final-only G-ASA spectra and orbital traces on the native periodic fixtures."""
import argparse
import json
from pathlib import Path
import re

import numpy as np

from axes import moment
from four_windows import inputs
from run import check, execute


def close(tag, actual, expected, tol=1.e-9):
    err = np.max(np.abs(actual-expected))
    check(err < tol, f'{tag}: error {err}')
    return err


def case(args, tag, solver, nsp, cc='cc', skew=False, rows=512, system='FeCo'):
    dest = args.dest / tag
    labels = ('Fe', 'Co') if system == 'FeCo' else ('Pt',)
    files = inputs(system, 4, solver, cc, windows=1 if solver == 'k' else 4,
                   magnetic_soc=system == 'FeCo')
    txt = re.sub(r'nstep = \d+', 'nstep = 1', files['input.nml'])
    txt = txt.replace('nsp = 2', f'nsp = {nsp}')
    txt = txt.replace('channels_ldos = 2500', f'channels_ldos = {rows}')
    # Extend the grid outside the Chebyshev support on purpose.
    txt = txt.replace('energy_min = -1.5', 'energy_min = -4.0')
    txt = txt.replace('energy_max = 2.0', 'energy_max = 4.0')
    if system == 'FeCo':
        files['Fe.nml'] = moment(files['Fe.nml'], [2, 3, 6])
        files['Co.nml'] = moment(files['Co.nml'], [-3, 4, -2] if skew else [2, 3, 6])
        txt = txt.replace('&mix\n', '&mix\n    magbeta(1:2) = 2*0.0\n')
    files['input.nml'] = txt
    execute(dest, files, args.binary)
    check(json.loads((dest/'status.json').read_text())['rc'] == 0, f'{tag} failed, see {dest}/out')
    raw = np.loadtxt(dest/'gasa.dat', ndmin=2)
    mu, mid, half = raw[0, [1, 13, 14]]
    spin = np.loadtxt(dest/'gasa_spin.dat', ndmin=2)[:, 3:6]
    orbital = np.zeros_like(spin)
    if nsp > 1:
        orbital = np.loadtxt(dest/'gasa_orbital.dat', ndmin=2)[:, 2:]
        for label, expected in zip(labels, orbital):
            for suffix in ('out', 'scf'):
                text = (dest/f'{label}_{suffix}.nml').read_text()
                value = np.fromstring(text.split(' lmom = ')[1].splitlines()[0], sep=',')
                close(tag+' saved L', value, expected)
    if system == 'fccPtso':
        close('nonmagnetic SOC L', orbital, 0.)
    total = np.loadtxt(dest/'totaldos.out')
    energy = total[:, 0]
    check(total.shape == (rows+10, 2) and np.all(np.diff(energy) > 0), tag+' grid')
    outside = np.abs(energy+mu-mid) >= half
    check(outside[0] and outside[-1], tag+' support')
    outputs = []

    def read(name, cols):
        a = np.loadtxt(dest/name)
        check(a.shape == (rows+10, cols) and np.isfinite(a).all(), tag+' '+name)
        close(tag+' mesh', a[:, 0], energy)
        close(tag+' outside', a[outside, 1:], 0.)
        outputs.append(a)
        return a[:, 1:]

    mag = read('magneticdos.out', 7)
    close(tag+' half charge', 2*mag[:, 5], total[:, 1])
    close(tag+' half spin', mag[:, 0]-mag[:, 1], 2*mag[:, 4])
    check(np.max(np.linalg.norm(mag[:, 2:5], axis=1)-mag[:, 5]) < 1.e-9, tag+' spin bound')
    summed = np.zeros_like(mag[:, :2])
    for j, label in enumerate(labels):
        site = read(label+'_dos.out', 4)
        pdos = read(label+'_orbital_dos.out', 19)
        check(pdos.min() >= -1.e-9, tag+' negative spectrum')
        close(tag+' site sum', site[:, 0], pdos.sum(axis=1))
        close(tag+' spin sum', site[:, 1:], pdos.reshape(-1, 2, 9).sum(axis=2))
        summed += site[:, 1:]
        if rows >= 4096:
            # Integrate the plotted spherical channels independently.
            # The spacing tolerance is intentionally looser than a trace.
            de = energy[1]-energy[0]
            occ = de / (1+np.exp(np.clip(energy/(0.0258519998/13.605703976), -600, 600)))
            pop = pdos.T @ occ
            m = np.tile([0, 1, 0, -1, 2, 1, 0, -1, -2], 2)
            close(tag+' norm', pdos.sum(axis=0)*de, 1., 2.e-5)
            close(tag+' electrons', pop.sum(), raw[j, 3], 2.e-5)
            close(tag+' Lz', pop@m, orbital[j, 2], 2.e-5)
            close(tag+' spin', 2*mag[:, 2:5].T@occ, spin.sum(axis=0), 2.e-5)
            check(abs(orbital[0, 2]) > 1.e-3, tag+' missing orbital response')
    close(tag+' global spin', summed, mag[:, :2])
    close(tag+' total sum', total[:, 1], summed.sum(axis=1))
    return np.column_stack(outputs), orbital


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('dest', type=Path)
    p.add_argument('--binary', type=Path, required=True)
    args = p.parse_args()
    args.binary = args.binary.resolve()
    args.dest.mkdir(parents=True)

    def compare(tag, a, b):
        print(tag, 'DOS', close(tag, a[0], b[0], 5.e-8),
              'L', close(tag, a[1], b[1], 1.e-10), flush=True)

    rs = {}
    for nsp in range(1, 5):
        kwargs = dict(nsp=nsp, cc='cc' if nsp in (2, 4) else 'no')
        rs[nsp] = case(args, f'rs{nsp}', 'rs', **kwargs)
        compare(f'nsp={nsp}', rs[nsp], case(args, f'matched{nsp}', 'matched', **kwargs))
    for nsp in (1, 2):
        compare(f'collinear nsp={nsp}', rs[nsp], rs[nsp+2])
    compare('skew', case(args, 'skew_rs', 'rs', 4, skew=True),
            case(args, 'skew_matched', 'matched', 4, skew=True))
    case(args, 'dense', 'rs', 2, rows=8192)
    case(args, 'pt', 'matched', 2, system='fccPtso')
    for nsp in (1, 2):
        case(args, f'fd{nsp}', 'k', nsp)
    print('PASS: all four spin modes, DOS/PDOS, spin, spherical Lz and saved orbital moments')


if __name__ == '__main__':
    main()
