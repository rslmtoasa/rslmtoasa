"""Full-volume rutile MnF2 validation with a nonmagnetic interstitial orbit."""
import argparse
import os
from pathlib import Path
import subprocess

import numpy as np


def prepare(path, order, ccor, solver, steps):
    src = Path(__file__).resolve().parent / 'afmMnF2'
    path.mkdir(parents=True)
    for symbol, count in [('Mn', 2), ('F', 4), ('E', 8)]:
        seed = (src / f'{symbol}1.nml').read_text()
        for i in range(1, count + 1):
            name = f'{symbol}{i}'
            data = seed.replace(f"'{symbol}1'", f"'{name}'")
            if name in ('Mn2', 'F3', 'F4'):
                data = data.replace('mom = 1, 0, 0', 'mom = -1, 0, 0')
            (path / f'{name}.nml').write_text(data)
    (path / 'lattice.nml').write_text((src / 'lattice.nml').read_text())
    data = (src / 'input.nml').read_text()
    data = data.replace("'matched'", repr(solver)).replace('nstep = 220', f'nstep = {steps}')
    if order == 2:
        data = data.replace('density_order = 4', 'density_order = 2')
        data = data.replace('density_windows = 4', 'density_windows = 1')
    if ccor:
        data = data.replace('ccor_2c = .false.', "ccor_2c = .true.\n"
                                                  "    ccor_strict = .true.\n"
                                                  "    ccor_vmt_mode = 'surface_scalar'")
    (path / 'input.nml').write_text(data)


def history(path, name):
    a = np.loadtxt(path / name, ndmin=2)
    if len(a) == 0 or len(a) % 14 or not np.isfinite(a).all():
        raise ValueError(f'{path}/{name} has missing or invalid site data')
    return a.reshape(-1, 14, a.shape[1])


def check(path, order, first_only):
    a = history(path, 'gasa.dat')
    spin = history(path, 'gasa_spin.dat')
    np.testing.assert_equal(a[:, :, [0, 40]], spin[:, :, :2])
    np.testing.assert_allclose(a[:, :, 3].sum(axis=1), 42, rtol=0, atol=1.e-9)
    np.testing.assert_allclose(a[:, :, 41].sum(axis=1), 0, rtol=0, atol=1.e-9)
    if a[:, :, 10].min() <= 1.e-10:
        raise ValueError('Overlap lost positive definiteness')
    # Column 8 is the largest individual component. Use the actual
    # per-site norm ||delta q|| / 9 and the separately reported mixer.
    report = (path / 'report.out').read_text()
    mixer = next(float(line.split('=')[-1]) for line in report.splitlines()
                 if line.strip().startswith('Native mixer residual'))
    residual = max(mixer, a[-1, :, 42].max())
    if order == 4:
        for name, index in [('gasa4.dat', 1), ('gasa_windows.dat', 2)]:
            b = history(path, name)
            np.testing.assert_equal(b[:, :, 0], a[:, :, 0])
            residual = max(residual, b[-1, :, index].max())
    x = spin[-1, :2, 3]
    if not x[0] > 0 > x[1] or abs(x.sum()) > 1.e-6:
        raise ValueError(f'Unexpected Mn spin pair {x}')
    if first_only:
        if len(a) != 1:
            raise ValueError('Expected just the initial electronic evaluation')
    elif residual >= 5.e-9 or 'converged=T' not in report:
        raise ValueError(f'Unconverged SCF in {path}')
    print(path.name, 'steps', len(a), 'Mn x', x, 'residual', residual, flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('output', type=Path)
    p.add_argument('--binary', type=Path, required=True)
    p.add_argument('--solver', choices=['rs', 'matched'], default='matched')
    p.add_argument('--order', type=int, nargs='+', choices=[2, 4], default=[2, 4])
    p.add_argument('--ccor', nargs='+', choices=['off', 'on'], default=['off', 'on'])
    p.add_argument('--first-only', action='store_true')
    args = p.parse_args()
    env = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1')
    for order in args.order:
        for ccor in args.ccor:
            path = args.output / f'{args.solver}_t{order}_{ccor}'
            prepare(path, order, ccor == 'on', args.solver, 1 if args.first_only else 220)
            with (path / 'log').open('w') as log:
                subprocess.run([args.binary.resolve()], cwd=path, env=env, stdout=log,
                               stderr=subprocess.STDOUT, check=True)
            check(path, order, args.first_only)


if __name__ == '__main__':
    main()
