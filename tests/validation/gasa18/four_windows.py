"""Run the optional four-window T4 cases and replay their independent mixer history."""
import argparse
from pathlib import Path
import numpy as np

import mnte
import multisite
import run
from run import check, TOL
from multisite import scalar, peak


SYSTEMS = ('MnTe', 'FeCo', 'bccFe', 'fccCu', 'fccPt')
SOC_SYSTEMS = ('fccCuso', 'fccPtso', 'CuPtso')
MAGNETIC = ('bccFe', 'FeCo', 'MnTe')


def inputs(system, n, solver, cc, windows=4, magnetic_soc=False):
    if system == 'MnTe':
        files = mnte.inputs('runs', n, 4, solver, cc)
    elif system in ('FeCo', 'CuPtso'):
        files = multisite.inputs('runs', n, solver, cc, 4, system == 'FeCo')
        if system == 'CuPtso':
            files['input.nml'] = files['input.nml'].replace('nsp = 1', 'nsp = 2')
    else:
        files = run.inputs(system, n, solver, cc, 4)
    if windows == 4:
        files['input.nml'] = files['input.nml'].replace('&self\n', '&self\n    gasa_density_windows = 4\n')
    if magnetic_soc:
        check(system in MAGNETIC and 'nsp = 1' in files['input.nml'], f'{system} needs a magnetic scalar seed')
        files['input.nml'] = files['input.nml'].replace('nsp = 1', 'nsp = 2')
    return files


def replay(d, names):
    """Catch frame, seed, window indexing and mixing errors at every SCF step."""
    report = (d/'report.out').read_text()
    steps, ns = int(scalar(report, 'Iteration')), len(names)
    beta = scalar((d/'input.nml').read_text(), 'beta')
    a = np.loadtxt(d/'gasa.dat', ndmin=2)
    b = np.loadtxt(d/'gasa4.dat', ndmin=2)
    w = np.loadtxt(d/'gasa_windows.dat', ndmin=2)
    check(w.shape == (steps*ns, 372) and np.isfinite(w).all() and
          np.array_equal(w[:, 0], a[:, 0]) and np.array_equal(w[:, 1], np.tile(np.arange(1, ns+1), steps)),
          f'{d} window history')
    cuts = w[0, 3:6]
    check((np.diff(cuts)>0).all() and cuts[-1]<0 and (w[:, 3:6]==cuts).all(), f'{d} moving cuts')
    origin = w[:, 6:12]
    old, new, mixed = np.split(w[:, 12:], 3, axis=1)
    # Reconstruct the neutral symmetric seed independently of the iteration log.
    seed = np.stack([run.packed(d/(name+'.nml')) for name in names])
    # The nonmagnetic fixtures constrain every site before the first pass.
    constrained = all(name in ('Cu', 'Pt') for name in names)
    if constrained:
        seed = np.repeat(seed.reshape(ns, 3, 2, 3).mean(axis=2, keepdims=True), 2, axis=2).reshape(ns, 18)
    pop, std = seed[:, :6], np.sqrt(seed[:, 6:12]/seed[:, :6])
    start = np.zeros((ns, 6, 4, 5))
    for offset in (-std, std):
        bins = np.searchsorted(cuts, origin[:ns] - a[0, 1] + offset)
        start += (.5*pop[..., None, None] * (bins[..., None] == np.arange(4))[..., None]
                  * offset[..., None, None]**np.arange(5))
    residual = np.linalg.norm(new-old, axis=1)/9
    end = max(residual[-ns:])
    err = max(peak(start.reshape(ns, -1)-old[:ns]), peak(old[ns:]-mixed[:-ns]),
              peak((1-beta)*old+beta*new-mixed), peak(residual-w[:, 2]),
              abs(scalar(report, 'Window mixer residual')-end))
    check(err < 1e-11 and end < TOL, f'{d} window mixer {err}, final {end}')
    # Recombine outgoing local powers and translate to the all-band centroid.
    q = new.reshape(len(a), 6, 4, 5)
    dc = a[:, 34:40]+a[:, 5:6]-origin
    central = np.stack([a[:, 16:22], np.zeros_like(dc), a[:, 22:28], b[:, 26:32], b[:, 32:38]], axis=-1)
    back = np.zeros_like(central)
    for j in range(5):
        for k, coeff in enumerate(([1], [1,1], [1,2,1], [1,3,3,1], [1,4,6,4,1])[j]):
            back[..., j] += coeff * central[..., k] * dc**(j-k)
    diff = max(peak(dc-b[:, 20:26]), peak(back-q.sum(axis=2)))
    check(diff < 1e-11, f'{d} translation {diff}')
    # The Hankel matrices for each measure and its linear mixture must be PSD.
    both = np.stack([q, mixed.reshape(q.shape)])
    eig = np.linalg.eigvalsh(both[..., np.add.outer(np.arange(3), np.arange(3))]).min()
    check(eig > -1e-11, f'{d} window moment bound {eig}')
    channel = both.reshape(2, steps, ns, 2, 3, 4, 5)
    partner = 0.
    if ns == 4:
        partner = peak(channel[:, :, ::2]-channel[:, :, 1::2, ::-1])
    elif constrained:
        partner = peak(channel[:, :, :, 0]-channel[:, :, :, 1])
    check(partner < TOL, f'{d} spin partners {partner}')
    row = dict(case=d.name, steps=steps, final_residual=end, mixer_error=err, translation_error=diff,
               min_population=q[..., 0].min(), min_hankel=eig, partner_error=partner,
               cut1_Ry=cuts[0], cut2_Ry=cuts[1], cut3_Ry=cuts[2])
    return row, w.reshape(steps, ns, -1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('--binary', type=Path)
    parser.add_argument('--materials', choices=SYSTEMS + SOC_SYSTEMS, nargs='+')
    parser.add_argument('--magnetic-soc', action='store_true', help='Collinear nsp=2 for bccFe, FeCo and MnTe')
    parser.add_argument('--grid', type=int, help='Override 8 for MnTe or 12 for the others')
    parser.add_argument('--baseline', action='store_true', help='Also run a single-window rs control')
    args = parser.parse_args()
    if args.materials is None:
        args.materials = MAGNETIC if args.magnetic_soc else SYSTEMS
    if args.magnetic_soc and not set(args.materials).issubset(MAGNETIC):
        parser.error('--magnetic-soc accepts only bccFe, FeCo and MnTe')
    rows = []
    for system in args.materials:
        n = args.grid or (8 if system == 'MnTe' else 12)
        if system == 'MnTe':
            names = mnte.NAMES
        elif system in ('FeCo', 'CuPtso'):
            names = multisite.site_labels('runs', system == 'FeCo')
        else:
            names = (run.ELEMENTS[system][0],)
        for cc in ('no', 'cc'):
            pair, data = {}, {}
            cases = [(4, 'rs'), (4, 'matched')]
            if args.baseline:
                cases.insert(0, (1, 'rs'))
            for count, mode in cases:
                d = args.root/f'{system}_{cc}_{count}_{mode}'
                files = inputs(system, n, mode, cc, count, args.magnetic_soc)
                if args.binary:
                    run.execute(d, files, args.binary.resolve())
                if args.magnetic_soc:
                    report = (d/'report.out').read_text()
                    check(scalar(report, 'Radial SOC block size') == 4 and scalar(report, 'Projected SOC scale') == 1,
                          f'{d} missing magnetic SOC')
                key = ('runs', n, 4, mode, cc)
                if system == 'MnTe':
                    r = mnte.audit(d, key, files)
                elif system in ('FeCo', 'CuPtso'):
                    r = multisite.audit(d, *key, files, system == 'FeCo')
                else:
                    r = run.audit(d, system, n, mode, cc, files)
                if count == 4:
                    data[mode] = r
                    row, pair[mode] = replay(d, names)
                    rows.append(row)
            if system in ('MnTe', 'FeCo', 'CuPtso'):
                api = mnte if system == 'MnTe' else multisite
                api.compare(data['rs'], data['matched'], 'solver', True)
            else:
                list(run.compare(system, n, cc, data))
            diff = peak(pair['rs'][0]-pair['matched'][0])
            final = peak(pair['rs'][-1, :, 2:]-pair['matched'][-1, :, 2:])
            check(diff < 1e-11 and final < TOL, f'{system} {cc} windows {diff}, {final}')
            print(system, cc, 'window difference first and last', diff, final)
    run.csvfile(args.root/'window_checks.csv', rows)


if __name__ == '__main__':
    main()
