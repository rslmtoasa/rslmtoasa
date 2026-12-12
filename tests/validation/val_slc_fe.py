#!/usr/bin/env python3
"""bcc Fe spin-lattice coupling by finite displacement (impurity mode): measured numbers for comparison with
Miranda et al., Phys. Rev. Materials 9, 024409 (2025). Prints values; fails only if a run fails.

1. Converged bulk reference (calctype 'B', nsp = 2, block, lld 20, legacy strux) for hoh = F and T; its 'Free Fermi
   energy' is the host E_F of every impurity run, its Fe_out.nml the host and impurity type files.
2. sECA, spin axis z: the site at the origin displaced by +-u along x (u = 0.01 alat). Gamma^{xx,x}_{iji} =
   (T_xx(+u) - T_xx(-u)) / (2 u alat) in mRy/Angstrom for the first-neighbour bonds b = (1,1,1)/2 and (-1,1,1)/2 (alat),
   and the antisymmetry |dJ(+u) + dJ(-u)| / |dJ(+u)| (O(u)).
3. Local region: Gamma^{xx,x} of bond (1,1,1)/2 (hoh = F) at local_radius R0, R0 + 0.5, R0 + 1.0 alat
   (R0 = R_strux + R_hop).
4. Moriya, nsp = 4, spin axis z, sECA on the Chebyshev one-shot route (lld 100): D^z of bond (1,1,1)/2 for u = 0.01
   alat along z and along x. Also Gamma^{xx,x} of bond (1,1,1)/2 on that route (hoh = F).
5. sECA against ECA (hoh = F and T): ECA = impurity SCF of the origin and its eight first neighbours (inclu) with the
   displaced geometry, 40 steps, host E_F fixed; Gamma^{xx,x} of bond (1,1,1)/2 from both, and ECA at u = 0 against
   sECA at u = 0.

usage: val_slc_fe.py --binary rslmto.x --scratch-root DIR [--workers N]
"""

from __future__ import annotations

import argparse
import re
import shutil
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "slc"))
import slc_common as c  # noqa: E402

U = 0.01
ALAT = 2.86120
B1, B2 = (0.5, 0.5, 0.5), (-0.5, 0.5, 0.5)
NN8 = [(sx * 0.5, sy * 0.5, sz * 0.5) for sx in (1, -1) for sy in (1, -1) for sz in (1, -1)]


def run_all(binary, base, jobs, workers):
    def go(k):
        d = c.deck(base / k, **jobs[k])
        rc = c.run(binary, d, threads=1)
        if rc != 0:
            raise RuntimeError(f"{k}: exit {rc}\n{c.log_text(d)[-2000:]}")
        return k, d
    with ThreadPoolExecutor(workers) as ex:
        return dict(ex.map(go, jobs))


def gamma(dp, dm, row=0):
    return (c.jtens(dp)[row, 17] - c.jtens(dm)[row, 17]) / (2 * U * ALAT)


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("--binary", required=True, type=Path)
    p.add_argument("--scratch-root", required=True, type=Path)
    p.add_argument("--workers", type=int, default=4)
    a = p.parse_args()
    base = a.scratch_root.resolve()
    shutil.rmtree(base, ignore_errors=True)
    base.mkdir(parents=True)
    binary, w = a.binary.resolve(), a.workers

    # 1. bulk references
    ham = {"F": "hoh = .false.", "T": "hoh = .true."}
    bulk = run_all(binary, base, {f"bulk_hoh{h}": dict(impurity=False, calc="pre_processing = 'bravais'", nstep=60,
                                                       hamiltonian=ham[h]) for h in ham}, w)
    host = {}
    for h in ham:
        ef = re.findall(r"Free Fermi energy:\s+(\S+)", c.log_text(bulk[f"bulk_hoh{h}"]))
        host[h] = dict(fe=(bulk[f"bulk_hoh{h}"] / "Fe_out.nml").read_text(), fermi=float(ef[-1]), hamiltonian=ham[h])
        print(f"bulk hoh={h}: E_F {ef[-1]} Ry, converged={'converged' in c.log_text(bulk[f'bulk_hoh{h}']).lower()}")

    pairs = (B1, B2, c.NNN)
    seca = "slc_mode = 'seca'"
    jobs = {}
    for h in ham:
        for s, u in (("p", U), ("m", -U), ("0", 0.0)):
            jobs[f"seca_hoh{h}_{s}"] = dict(pairs=pairs, disp=(u, 0, 0), control=seca, **host[h])
    for k, dr in (("r1", 0.5), ("r2", 1.0)):
        for s, u in (("p", U), ("m", -U)):
            jobs[f"seca_{k}_{s}"] = dict(pairs=pairs, disp=(u, 0, 0), control=seca,
                                         lattice=f"local_radius = {4.194044 + dr}", **host["F"])
    cheb = dict(recur="chebyshev", size=dict(c.FULL, lld=100))
    cheb_seca = seca + "\nintersite_mode = 'one_shot'\nexchange_integration = 'moments'"
    for s, u in (("p", U), ("m", -U)):
        jobs[f"seca_cheb_{s}"] = dict(pairs=pairs, disp=(u, 0, 0), control=cheb_seca, **cheb, **host["F"])
    for s, v in (("z", (0, 0, U)), ("x", (U, 0, 0))):
        jobs[f"moriya_{s}"] = dict(pairs=pairs, disp=v, control=cheb_seca, nsp=4, **cheb, **host["F"])
    for h in ham:
        eca = dict(inclu=[(0.0, 0.0, 0.0), *NN8], calc="pre_processing = 'newclubulk'\npost_processing = 'exchange'",
                   nstep=40, control="slc_mode = 'eca'", **host[h])
        for s, u in (("p", U), ("m", -U), ("0", 0.0)):
            jobs[f"eca_hoh{h}_{s}"] = dict(pairs=pairs, disp=(u, 0, 0), **eca)
    d = run_all(binary, base, jobs, w)

    print("\n| quantity | measured | note |\n|---|---|---|")
    for h in ham:
        dp, dm, d0 = d[f"seca_hoh{h}_p"], d[f"seca_hoh{h}_m"], d[f"seca_hoh{h}_0"]
        j0 = c.jtens(d0)[:, 26]
        for row, b in ((0, B1), (1, B2)):
            print(f"| sECA hoh={h} Gamma^xx,x bond {b} | {gamma(dp, dm, row):+.6f} mRy/A | u = {U} alat |")
        jp, jm = c.jtens(dp)[0, 26] - j0[0], c.jtens(dm)[0, 26] - j0[0]
        print(f"| sECA hoh={h} J1(0), dJ(+u), dJ(-u) | {j0[0]:.6f}, {jp:+.3e}, {jm:+.3e} mRy | "
              f"|dJ+ + dJ-|/|dJ+| = {abs(jp + jm) / abs(jp):.3e} |")
    print(f"| sECA hoh=F Chebyshev one-shot lld 100: Gamma bond {B1} | {gamma(d['seca_cheb_p'], d['seca_cheb_m']):+.6f} mRy/A | |")
    print(f"| local_radius R0 = 4.194044: Gamma | {gamma(d['seca_hohF_p'], d['seca_hohF_m']):+.6f} mRy/A | hoh F |")
    for k, dr in (("r1", 0.5), ("r2", 1.0)):
        print(f"| local_radius R0+{dr}: Gamma | {gamma(d[f'seca_{k}_p'], d[f'seca_{k}_m']):+.6f} mRy/A | hoh F |")
    for s in "zx":
        print(f"| Moriya nsp=4 u || {s}: D^z bond {B1} | {c.jtens(d[f'moriya_{s}'])[0, 29]:+.3e} mRy | sECA, Chebyshev |")
    for h in ham:
        gs, ge = gamma(d[f"seca_hoh{h}_p"], d[f"seca_hoh{h}_m"]), gamma(d[f"eca_hoh{h}_p"], d[f"eca_hoh{h}_m"])
        print(f"| ECA hoh={h} Gamma bond {B1} | {ge:+.6f} mRy/A | sECA {gs:+.6f}, (ECA - sECA)/sECA = {(ge - gs) / gs:+.3%} |")
        dj0 = c.jtens(d[f"eca_hoh{h}_0"])[0, 26] - c.jtens(d[f"seca_hoh{h}_0"])[0, 26]
        print(f"| ECA hoh={h} u=0 against sECA u=0, J1 | {dj0:+.3e} mRy | 40 SCF steps |")
    return 0


if __name__ == "__main__":
    sys.exit(main())
