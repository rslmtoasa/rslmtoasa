#!/usr/bin/env python3
"""Spin-lattice coupling (finite displacement, impurity mode) tests. One case per ctest entry (--case):

consistency (mech deck, 3 runs, and 2 runs of the full deck for the sl_ checks: site_eq_prototype with
             strux_backend = 'strux_lib', whose site blocks are not symmetrized like the periodic prototype solve:
             sbar bound 1e-11, measured 1.2e-12 at r2 = 9; at r2 = 7 they miss herm_tol, tests/KNOWN_ISSUES.md)
  site_eq_prototype  local_strux='site' without displacement: |J - J_prototype| <= 1e-10 mRy and the report line
                     max |sbar_site - sbar_prototype| <= 1e-12. Bug caught: site blocks stored in the wrong neighbour
                     slot (seen during development: J1 2.51 against 0.718 mRy).
  disp0_eq_prototype ndisp = 1 with disp_vec = 0 (local region grown to R_strux + R_hop): |J - J_prototype| <= 1e-10.
                     Bug caught: a reordering of the local region or a topology change that alters the Hamiltonian.
smooth (mech deck on the Chebyshev one-shot route, lld 60, 7 runs, displacement of the impurity along x by 0, +-1e-5,
        +-1e-3, +-2e-3 alat; block recursion is not smooth at this level, tests/KNOWN_ISSUES.md)
  even_scaling       e(u) = J(u) + J(-u) - 2 J(0) for the first-neighbour pair: e(2e-3)/e(1e-3) in [3, 5] (a smooth
                     function has e ~ u^2, ratio 4). Bug caught: a jump of J at u != 0 (ratio near 1).
  slope_continuity   (J(u) - J(-u))/2u at u = 1e-5 and 1e-3 agree within 1 %. Bug caught: a change of neighbour lists or
                     cluster with the displacement (a discontinuity at small u).
  positions          jtens.out of the run displaced by 1e-3 alat: r_i (cols 6-8) is the displaced position, r_i_eq
                     (12-14) the origin, r_j = r_j_eq = the input bond (1e-12). Bug caught: equilibrium columns written
                     from the actual positions (found by RS-utils, fixed 2026-12-11).
  hermiticity        the report.out residual max |H_ij - H_ji^+| of every displaced run is <= herm_tol (1e-10 Ry).
                     Bug caught: local and bulk rows built from different structure constants.
guards (mech deck, short runs that stop at set-up)
  small_region       local_radius below R_strux + R_hop with a displacement exits nonzero with 'Local region too small'.
  herm_fatal         herm_tol = 1e-20 exits nonzero with 'Hermiticity residual above'.
  pairs_exclusive    npair_pos with njij exits nonzero.
mpi (mech deck, displacement 1e-3 alat, 1 and 2 ranks)
  ranks_equal        max |jtens(1 rank) - jtens(2 ranks)| over J, D, A <= 1e-12 mRy (the exchange run keeps E_F fixed).
bulk_equal (full deck)
  imp_eq_bulk        Fe impurity with the host potential, legacy structure constants, both local_strux settings, against
                     the bulk run (calctype 'B', same settings): |J1|, |J2| differences <= 1e-10 mRy (measured 2.8e-15 to
                     1.5e-14 on 2026-12-10). Bug caught: a wrong impurity Hamiltonian (the strux_lib impurity bug of
                     tests/KNOWN_ISSUES.md gave J1 -0.33 against 0.72 mRy).
rotation (full deck, bulk, Chebyshev one-shot with moment-space integration, lld 100: the route recommended for
          finite differences; block recursion is not spin-axis invariant, tests/KNOWN_ISSUES.md)
  nsp3_axes          nsp = 3, moments along x, y, z: J of four bonds agree within 1e-8 mRy (measured 6.7e-16).
                     Bug caught: a spin-axis dependent Hamiltonian or exchange kernel (block recursion: 1.1e-2 mRy).
  nsp4_cubic         nsp = 4, moments along z and x: the tensor of bond b at axis z, rotated by R (z->x, x->y, y->z),
                     equals the tensor of bond R b at axis x on the components valid for both, within 2e-5 mRy. The bound
                     is the measured inequivalence of symmetry-equivalent second-neighbour bonds within one run at nsp = 3
                     (7.6e-6 mRy), which enters because R maps a bond onto a different cluster bond (measured 7.5e-6).
                     Bug caught: a wrong validity mask or a frame error in the tensor (block recursion: 9.3e-3 mRy).

usage: test_slc.py --binary rslmto.x --scratch-root DIR --case NAME [--mpi-exec MPIEXEC]
"""

from __future__ import annotations

import argparse
import shutil
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import slc_common as c  # noqa: E402

HERM_TOL = 1.0e-10
CHEB = "intersite_mode = 'one_shot'\nexchange_integration = 'moments'"
R = np.array([[0.0, 0.0, 1.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]])  # R e_z = e_x, R e_x = e_y, R e_y = e_z


class Checks:
    def __init__(self):
        self.ok = True

    def __call__(self, name: str, passed: bool, text: str):
        print(f"{'PASS' if passed else 'FAIL'} {name} {text}", flush=True)
        self.ok = self.ok and passed


def runs(binary: Path, base: Path, jobs: dict, workers: int = 2) -> dict:
    """Build and run every deck of jobs in parallel; returns name -> directory (fails on a nonzero exit)."""
    def go(name):
        d = c.deck(base / name, **jobs[name])
        return name, d, c.run(binary, d, threads=1)
    out = {}
    with ThreadPoolExecutor(workers) as ex:
        for name, d, rc in ex.map(go, jobs):
            if rc != 0:
                raise RuntimeError(f"{name}: exit {rc}\n{c.log_text(d)[-1500:]}")
            out[name] = d
    return out


def case_consistency(binary, base, ck):
    sl = dict(size=c.FULL, strux="strux_lib")  # r2 = 9: at r2 = 7 the strux_lib site blocks miss herm_tol (KNOWN_ISSUES)
    d = runs(binary, base, {"proto": dict(size=c.MECH), "site": dict(size=c.MECH, lattice="local_strux = 'site'"),
                            "disp0": dict(size=c.MECH, disp=(0.0, 0.0, 0.0)), "sl_proto": sl,
                            "sl_site": dict(lattice="local_strux = 'site'", **sl)}, workers=3)
    for k, ref in (("site", "proto"), ("disp0", "proto"), ("sl_site", "sl_proto")):
        dj = np.abs(c.jtens(d[k])[:, 26] - c.jtens(d[ref])[:, 26]).max()
        ck(f"{k}_eq_prototype", dj <= 1e-10, f"max |dJ| {dj:.2e} mRy (<= 1e-10)")
    for k, tol in (("site", 1e-12), ("sl_site", 1e-11)):
        ds = c.report_value(d[k], "slc max |sbar_site - sbar_prototype| (dimensionless)")[0]
        ck(f"{k}_sbar", ds <= tol, f"max |sbar_site - sbar_prototype| {ds:.2e} (<= {tol})")


def case_smooth(binary, base, ck):
    amps = {"u0": 0.0, "p5": 1e-5, "m5": -1e-5, "p3": 1e-3, "m3": -1e-3, "p23": 2e-3, "m23": -2e-3}
    route = dict(recur="chebyshev", control=CHEB, size=dict(c.MECH, lld=60))
    d = runs(binary, base, {k: dict(disp=(u, 0.0, 0.0), **route) for k, u in amps.items()}, workers=4)
    j = {k: c.jtens(v)[0, 26] for k, v in d.items()}
    e1, e2 = j["p3"] + j["m3"] - 2 * j["u0"], j["p23"] + j["m23"] - 2 * j["u0"]
    ck("even_scaling", 3.0 <= e2 / e1 <= 5.0, f"e(2e-3)/e(1e-3) = {e2 / e1:.4f} (in [3, 5]); e(1e-3) = {e1:.3e} mRy")
    s5, s3 = (j["p5"] - j["m5"]) / 2e-5, (j["p3"] - j["m3"]) / 2e-3
    ck("slope_continuity", abs(s5 - s3) <= 0.01 * abs(s3), f"slope 1e-5: {s5:.6f}, 1e-3: {s3:.6f} mRy/alat (1 %)")
    r = c.jtens(d["p3"])[0]
    ck("positions", np.allclose(r[5:8], [1e-3, 0, 0], atol=1e-12) and np.allclose(r[11:14], 0, atol=1e-12)
       and np.allclose(r[8:11], r[14:17], atol=1e-12) and np.allclose(r[14:17], c.NN, atol=1e-12),
       f"jtens.out r_i {r[5:8]}, r_i_eq {r[11:14]}, r_j {r[8:11]}, r_j_eq {r[14:17]} (displaced, equilibrium, input)")
    h = max(max(c.report_value(v, "slc max |H_ij - H_ji^+|")[:2]) for k, v in d.items() if k != "u0")
    ck("hermiticity", h <= HERM_TOL, f"max residual {h:.2e} Ry (<= {HERM_TOL})")


def case_guards(binary, base, ck):
    jobs = {"small_region": (dict(size=c.MECH, disp=(1e-3, 0.0, 0.0), lattice="local_radius = 2.0"), "Local region too small"),
            "herm_fatal": (dict(size=c.MECH, lattice="local_strux = 'site'\nherm_tol = 1.0d-20"), "Hermiticity residual above"),
            "pairs_exclusive": (dict(size=c.MECH, lattice="njij = 1\nijpair(1,:) = 1, 2"), "npair_pos gives the pair list")}
    for name, (kw, msg) in jobs.items():
        d = c.deck(base / name, **kw)
        if name == "pairs_exclusive":  # njij must precede the arrays in &lattice (known issue): put it after nclu
            t = (d / "input.nml").read_text().replace("njij = 1\nijpair(1,:) = 1, 2\n", "")
            (d / "input.nml").write_text(t.replace("nclu = 1\n", "nclu = 1\nnjij = 1\nijpair(1,:) = 1, 2\n"))
        rc = c.run(binary, d, threads=1)
        ck(name, rc != 0 and msg in c.log_text(d), f"exit {rc}, message {'found' if msg in c.log_text(d) else 'missing'}")


def case_mpi(binary, base, ck, mpiexec):
    d1 = c.deck(base / "r1", size=c.MECH, disp=(1e-3, 0.0, 0.0))
    d2 = c.deck(base / "r2", size=c.MECH, disp=(1e-3, 0.0, 0.0))
    rc1, rc2 = c.run(binary, d1, threads=1), c.run(binary, d2, ranks=2, mpiexec=mpiexec, threads=1)
    if rc1 or rc2:
        ck("ranks_equal", False, f"exit {rc1}, {rc2}")
        return
    a, b = c.jtens(d1)[:, 26:39], c.jtens(d2)[:, 26:39]
    dm = np.nanmax(np.abs(a - b))
    ck("ranks_equal", dm <= 1e-12 and np.array_equal(np.isnan(a), np.isnan(b)), f"max |d| {dm:.2e} mRy (<= 1e-12)")


def case_bulk_equal(binary, base, ck):
    d = runs(binary, base, {"bulk": dict(impurity=False), "proto": dict(), "site": dict(lattice="local_strux = 'site'")},
             workers=3)
    jb = c.jtens(d["bulk"])[:, 26]
    for k in ("proto", "site"):
        dj = np.abs(c.jtens(d[k])[:, 26] - jb)
        ck(f"imp_eq_bulk_{k}", dj.max() <= 1e-10, f"|dJ1|, |dJ2| = {dj[0]:.2e}, {dj[1]:.2e} mRy (<= 1e-10)")


def transverse_block_mismatch(tz: np.ndarray, tx: np.ndarray) -> float:
    """max over the components valid in both runs of |R T_z R^T - T_x| (NaN components are not compared)."""
    sigma = [int(np.argmax(R[:, k])) for k in range(3)]  # R e_k = e_sigma(k); a permutation, so NaN stays local
    rt = np.full((3, 3), np.nan)
    for a in range(3):
        for b in range(3):
            rt[sigma[a], sigma[b]] = tz.reshape(3, 3)[a, b]
    return float(np.nanmax(np.abs(rt - tx.reshape(3, 3))))


def case_rotation(binary, base, ck):
    bonds = (c.NN, c.NNN, (-1.0, 0.0, 0.0), (0.0, -1.0, 0.0))
    cheb = dict(impurity=False, pairs=bonds, recur="chebyshev", control=CHEB, size=dict(c.FULL, lld=100))
    jobs = {f"n3{a}": dict(nsp=3, mom=m, **cheb) for a, m in zip("xyz", np.eye(3))}
    jobs["n4z"] = dict(nsp=4, mom=(0, 0, 1), **cheb)
    jobs["n4x"] = dict(nsp=4, mom=(1, 0, 0), **cheb)
    d = runs(binary, base, jobs, workers=4)
    j3 = np.array([c.jtens(d[f"n3{a}"])[:, 26] for a in "xyz"])
    dj = float(np.abs(j3 - j3[2]).max())
    ck("nsp3_axes", dj <= 1e-8, f"max |J(axis) - J(z)| {dj:.2e} mRy (<= 1e-8)")
    # bond b at axis z maps to bond R b at axis x: NN (-1,-1,-1)/2 onto itself (row 1), NNN (0,0,-1) onto (-1,0,0)
    # (row 3), (-1,0,0) onto (0,-1,0) (row 4)
    tz, tx = c.jtens(d["n4z"]), c.jtens(d["n4x"])
    m = max(transverse_block_mismatch(tz[0, 17:26], tx[0, 17:26]), transverse_block_mismatch(tz[1, 17:26], tx[2, 17:26]),
            transverse_block_mismatch(tz[2, 17:26], tx[3, 17:26]))
    ck("nsp4_cubic", m <= 2e-5, f"max |R T_z R^T - T_x| {m:.2e} mRy (<= 2e-5)")


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("--binary", required=True, type=Path)
    p.add_argument("--scratch-root", required=True, type=Path)
    p.add_argument("--case", required=True)
    p.add_argument("--mpi-exec")
    a = p.parse_args()
    base = a.scratch_root.resolve() / a.case
    shutil.rmtree(base, ignore_errors=True)
    base.mkdir(parents=True)
    binary, ck = a.binary.resolve(), Checks()
    if a.case == "consistency":
        case_consistency(binary, base, ck)
    elif a.case == "smooth":
        case_smooth(binary, base, ck)
    elif a.case == "guards":
        case_guards(binary, base, ck)
    elif a.case == "mpi":
        case_mpi(binary, base, ck, a.mpi_exec)
    elif a.case == "bulk_equal":
        case_bulk_equal(binary, base, ck)
    elif a.case == "rotation":
        case_rotation(binary, base, ck)
    else:
        raise SystemExit(f"unknown case {a.case}")
    return 0 if ck.ok else 1


if __name__ == "__main__":
    sys.exit(main())
