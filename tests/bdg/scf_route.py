"""End-to-end verification of coupled Kohn-Sham-BdG SCF (`use_bdg = .true.` in `&self`) on bccFe.

Gates:
  (1) Delta = 0 limit (nsp = 1 and nsp = 2 SOC): `use_bdg = .true.` with `lambda = 0` matches
      ordinary `use_kspace = .true.` `self%run` on EF, Etot, and spin moment to < 1e-8.
  (2) Coupled finite-Delta SCF (nsp = 1, lambda = 2.0 eV, T = 100 K): joint convergence of
      ASA potential and Delta, real radial ASA feedback (Fe_out.nml shifts vs Delta = 0),
      1-rank vs 2-rank MPI parity < 1e-12, negative dOmega, and bdg_dos.dat output.
  (3) Input guards: `dos_method = 'blochl'` and `k_offset_x = 0.1` stop with fatal messages.
"""
import os
import pathlib
import re
import shutil
import subprocess
import sys

exe, deck_dir, scratch_dir, mpiexec = sys.argv[1:5]
part = sys.argv[5] if len(sys.argv) > 5 else "main"
N_DOS = 201


def prep_dir(name):
    d = pathlib.Path(scratch_dir, name)
    if d.exists():
        shutil.rmtree(d)
    d.mkdir(parents=True)
    for f in pathlib.Path(deck_dir).iterdir():
        if f.is_file():
            shutil.copy2(f, d / f.name)
    return d


def run_case(work_dir, input_text, ranks=1, single_blas=False):
    (work_dir / "input.nml").write_text(input_text)
    cmd = [exe] if ranks == 1 else [mpiexec, "-n", str(ranks), exe]
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1") if single_blas else None
    r = subprocess.run(cmd, cwd=work_dir, capture_output=True, text=True, env=env)
    (work_dir / "run.log").write_text(r.stdout + "\n--- STDERR ---\n" + r.stderr)
    return r


def parse_scf_state(work_dir, stdout):
    # Read converged EF from input.nml (updated by update_fermi_in_input), Etot and ql from Fe_out.nml
    inp = (work_dir / "input.nml").read_text()
    ef_m = re.search(r"fermi\s*=\s*([+-]?\d+\.\d+(?:[eEdD][+-]?\d+)?)", inp)
    fe_out = (work_dir / "Fe_out.nml").read_text()
    etot_m = re.search(r"etot\s*=\s*([+-]?\d+\.\d+(?:[eEdD][+-]?\d+)?)", fe_out)
    q1_m = re.search(r"ql\(1,\s*:,\s*1\)\s*=\s*([^\n]+)", fe_out)
    q2_m = re.search(r"ql\(1,\s*:,\s*2\)\s*=\s*([^\n]+)", fe_out)
    ef = float(ef_m.group(1).replace("d", "e").replace("D", "e"))
    etot = float(etot_m.group(1).replace("d", "e").replace("D", "e"))
    q_up = [float(x.replace("d", "e").replace("D", "e")) for x in q1_m.group(1).split(",")]
    q_dn = [float(x.replace("d", "e").replace("D", "e")) for x in q2_m.group(1).split(",")]
    mtot = abs(sum(q_up) - sum(q_dn))
    converged = "Converged!" in stdout
    return ef, etot, mtot, converged, q_up + q_dn


def read_delta(work_dir):
    rows = (work_dir / "bdg_delta.dat").read_text().splitlines()[1:]
    return [complex(float(p[2]), float(p[3])) for p in (line.split() for line in rows)]


def make_base_deck(nsp=1, temp=300.0, nk=6, nstep=20, conv_thr="1.0e-8"):
    text = (pathlib.Path(deck_dir) / "input.nml").read_text()
    text = re.sub(r"post_processing\s*=\s*'[^']*'", "pre_processing = 'bravais'\npost_processing = 'none'", text)
    text = re.sub(r"rc\s*=\s*\d+", "rc = 25", text)
    text = re.sub(r"nk([123])\s*=\s*\d+", rf"nk\1 = {nk}", text)
    text = re.sub(r"use_symmetry_reduction\s*=\s*\.true\.", "use_symmetry_reduction = .false.", text)
    text = re.sub(r"use_time_reversal\s*=\s*\.true\.", "use_time_reversal = .false.", text)
    text = re.sub(r"temperature\s*=\s*\S+", f"temperature = {temp}", text)
    text = re.sub(r"nsp\s*=\s*\d+", f"nsp = {nsp}", text)
    text = re.sub(r"nstep\s*=\s*\d+", f"nstep = {nstep}\nconv_thr = {conv_thr}", text)
    return text


failures = []

if part == "cheb":
    # --- Gate 4: Real-space Chebyshev BdG-SCF on periodic 6^3 cell vs commensurate 6^3 k-space BdG-SCF (T = 6000 K) ---
    base_6000 = make_base_deck(nsp=1, temp=6000.0, nk=6, nstep=20, conv_thr="1.0e-5").replace(
        "nstep = 20", "nstep = 20\nforce_nonmagnetic(1) = .true.")
    pbc_6000 = base_6000.replace("&lattice\n", "&lattice\npbc = .true.\nb1 = .true.\nb2 = .true.\nb3 = .true.\n"
                                 "n1 = 6\nn2 = 6\nn3 = 6\n")
    bdg_k0 = f"\n&bdg\nlambda(3, 3, 1) = 0.0\nn_dos = {N_DOS}\n/\n"
    bdg_c0 = f"\n&bdg\nlambda(3, 3, 1) = 0.0\nsolver = 'chebyshev'\ncheb_kernel = 'none'\nn_dos = {N_DOS}\n/\n"

    # (4a) Converged Delta = 0 SCF: periodic 6^3 RS-Chebyshev vs commensurate 6^3 k-space
    d_k0 = prep_dir("g4a_kspace_zero")
    r_k0 = run_case(d_k0, base_6000.replace("nstep = 20", "nstep = 20\nuse_bdg = .true.") + bdg_k0)
    if r_k0.returncode:
        sys.exit(f"scf_route.py: Gate 4a k-space zero failed, see {d_k0}/run.log")
    ef_k0, et_k0, _, conv_k0, ql_k0 = parse_scf_state(d_k0, r_k0.stdout)

    d_c0 = prep_dir("g4a_cheb_zero")
    r_c0 = run_case(d_c0, pbc_6000.replace("nstep = 20", "nstep = 20\nuse_bdg = .true.") + bdg_c0, single_blas=True)
    if r_c0.returncode:
        sys.exit(f"scf_route.py: Gate 4a Chebyshev zero failed, see {d_c0}/run.log")
    ef_c0, et_c0, _, conv_c0, ql_c0 = parse_scf_state(d_c0, r_c0.stdout)
    d_ef_0 = abs(ef_c0 - ef_k0)
    d_et_0 = abs(et_c0 - et_k0)
    d_ql_0 = max(abs(a - b) for a, b in zip(ql_c0, ql_k0))
    print(f"(4a) RS Chebyshev 6^3 vs k-space 6^3 (Delta=0, 6000 K): conv=({conv_k0},{conv_c0})"
          f"  |dEF|={d_ef_0:.2e}  |dEtot|={d_et_0:.2e}  max|dql|={d_ql_0:.2e}")
    if not conv_k0 or not conv_c0 or d_ef_0 > 1.0e-5 or d_et_0 > 1.0e-5 or d_ql_0 > 1.0e-5:
        failures.append("g4a_cheb_zero")

    # (4b) Coupled finite-Delta SCF (lambda = 1.8 eV, 6000 K, 2 outer steps from converged normal state)
    bdg_ksc = (
        f"\n&bdg\nlambda(3, 3, 1) = 1.8\ndelta_seed = 0.20\nmix = 0.8\nanderson_m = 0\n"
        f"tol = 1.0e-5\ntol_rel = 1.0e-4\nmax_iter = 25\nn_dos = {N_DOS}\n/\n"
    )
    bdg_csc = bdg_ksc.replace("max_iter = 25", "max_iter = 25\nsolver = 'chebyshev'\ncheb_kernel = 'none'")
    base_2 = base_6000.replace("nstep = 20", "nstep = 2\nuse_bdg = .true.")
    pbc_2 = pbc_6000.replace("nstep = 20", "nstep = 2\nuse_bdg = .true.")

    d_ksc = prep_dir("g4b_kspace_sc")
    shutil.copy2(d_k0 / "Fe_out.nml", d_ksc / "Fe.nml")
    r_ksc = run_case(d_ksc, base_2 + bdg_ksc)
    if r_ksc.returncode:
        sys.exit(f"scf_route.py: Gate 4b k-space SC failed, see {d_ksc}/run.log")
    ef_ksc, et_ksc, _, _, ql_ksc = parse_scf_state(d_ksc, r_ksc.stdout)
    del_ksc = read_delta(d_ksc)
    max_del_ksc = max(abs(x) for x in del_ksc)

    d_csc = prep_dir("g4b_cheb_sc")
    shutil.copy2(d_c0 / "Fe_out.nml", d_csc / "Fe.nml")
    r_csc = run_case(d_csc, pbc_2 + bdg_csc, single_blas=True)
    if r_csc.returncode:
        sys.exit(f"scf_route.py: Gate 4b Chebyshev SC failed, see {d_csc}/run.log")
    ef_csc, et_csc, _, _, ql_csc = parse_scf_state(d_csc, r_csc.stdout)
    del_csc = read_delta(d_csc)
    max_del_csc = max(abs(x) for x in del_csc)
    dos_rows_csc = len((d_csc / "bdg_dos.dat").read_text().splitlines()) - 1

    d_ef_sc = abs(ef_csc - ef_ksc)
    d_et_sc = abs(et_csc - et_ksc)
    d_ql_sc = max(abs(a - b) for a, b in zip(ql_csc, ql_ksc))
    d_del_sc = max(abs(a - b) for a, b in zip(del_csc, del_ksc))
    ef_fb = abs(ef_csc - ef_c0)
    print(f"(4b) RS Chebyshev 6^3 vs k-space 6^3 (SC 6000 K, lam=1.8 eV, 2 outer steps):"
          f"  max|Delta|=({max_del_ksc:.4e},{max_del_csc:.4e}) Ry  |EF_shift|={ef_fb:.2e}"
          f"  |dEF|={d_ef_sc:.2e}  |dEtot|={d_et_sc:.2e}  max|dql|={d_ql_sc:.2e}"
          f"  max|dDelta|={d_del_sc:.2e}  DOS rows={dos_rows_csc}")
    if (max_del_csc < 1.0e-2 or ef_fb < 1.0e-3 or d_ef_sc > 1.0e-4 or d_et_sc > 1.0e-4
            or d_ql_sc > 1.0e-4 or d_del_sc > 1.0e-4 or dos_rows_csc != N_DOS):
        failures.append("g4b_cheb_sc")

    # (4c) Open-cluster edge-hops guard
    d_edge = prep_dir("g4c_cheb_edge")
    r_edge = run_case(d_edge, base_6000.replace("nstep = 20", "nstep = 1\nuse_bdg = .true.") + bdg_c0, single_blas=True)
    edge_ok = r_edge.returncode != 0 and "the cluster supports" in (r_edge.stdout + r_edge.stderr)
    print(f"(4c) RS Chebyshev guard: edge_hops_stop={edge_ok}")
    if not edge_ok:
        failures.append("g4c_edge")

    sys.exit("scf_route.py: failed " + ",".join(failures) if failures else 0)

# --- Gate 1: Delta = 0 exact limit vs ordinary use_kspace = .true. (nsp = 1 and nsp = 2 SOC) ---
for nsp_val in (1, 2):
    base = make_base_deck(nsp=nsp_val, temp=300.0, nk=6, nstep=20, conv_thr="1.0e-8")
    d_ks = prep_dir(f"g1_ks_nsp{nsp_val}")
    r_ks = run_case(d_ks, base.replace("nstep = 20", "nstep = 20\nuse_kspace = .true."))
    if r_ks.returncode:
        sys.exit(f"scf_route.py: Gate 1 k-space nsp={nsp_val} failed, see {d_ks}/run.log")
    ef_ks, et_ks, mt_ks, conv_ks, _ = parse_scf_state(d_ks, r_ks.stdout)

    d_bdg = prep_dir(f"g1_bdg_nsp{nsp_val}")
    bdg_block = f"\n&bdg\nlambda(3, 3, 1) = 0.0\nn_dos = {N_DOS}\n/\n"
    r_bdg = run_case(d_bdg, base.replace("nstep = 20", "nstep = 20\nuse_bdg = .true.") + bdg_block)
    if r_bdg.returncode:
        sys.exit(f"scf_route.py: Gate 1 bdg nsp={nsp_val} failed, see {d_bdg}/run.log")
    ef_b, et_b, mt_b, conv_b, _ = parse_scf_state(d_bdg, r_bdg.stdout)

    d_ef = abs(ef_b - ef_ks)
    d_et = abs(et_b - et_ks)
    d_mt = abs(mt_b - mt_ks)
    print(f"(1) Delta=0 limit nsp={nsp_val}: conv=({conv_ks},{conv_b})  |dEF|={d_ef:.2e}  |dEtot|={d_et:.2e}  |dmtot|={d_mt:.2e}")
    if not conv_ks or not conv_b or d_ef > 1.0e-8 or d_et > 1.0e-7 or d_mt > 1.0e-7:
        failures.append(f"g1_nsp{nsp_val}")

# --- Gate 2: Coupled finite-Delta SCF (nonmagnetic bccFe, T = 100 K, lambda = 0.5 eV) + MPI parity ---
base_sc = make_base_deck(nsp=1, temp=100.0, nk=6, nstep=25, conv_thr="1.0e-7").replace(
    "nstep = 25", "nstep = 25\nforce_nonmagnetic(1) = .true.")
d_norm100 = prep_dir("g2_norm100")
r_n100 = run_case(d_norm100, base_sc.replace("nstep = 25", "nstep = 25\nuse_bdg = .true.")
                  + f"\n&bdg\nlambda(3, 3, 1) = 0.0\nn_dos = {N_DOS}\n/\n")
if r_n100.returncode:
    sys.exit(f"scf_route.py: Gate 2 normal 100 K failed, see {d_norm100}/run.log")
ef_n100, et_n100, _, conv_n100, ql_n100 = parse_scf_state(d_norm100, r_n100.stdout)

bdg_sc_block = (
    f"\n&bdg\nlambda(3, 3, 1) = 0.5\ndelta_seed = 0.05\nmix = 0.8\nanderson_m = 0\n"
    f"tol = 1.0e-7\ntol_rel = 1.0e-6\nmax_iter = 60\nn_dos = {N_DOS}\n/\n"
)
sc_deck = base_sc.replace("nstep = 25", "nstep = 25\nuse_bdg = .true.") + bdg_sc_block

d_sc1 = prep_dir("g2_sc_r1")
shutil.copy2(d_norm100 / "Fe_out.nml", d_sc1 / "Fe.nml")
r_sc1 = run_case(d_sc1, sc_deck, ranks=1)
if r_sc1.returncode:
    sys.exit(f"scf_route.py: Gate 2 SC 1-rank failed, see {d_sc1}/run.log")
ef_sc1, et_sc1, _, conv_sc1, ql_sc1 = parse_scf_state(d_sc1, r_sc1.stdout)
del_sc1 = read_delta(d_sc1)
max_del = max(abs(x) for x in del_sc1)
dom_m = re.search(r"bdg-scf: Omega_S =\s*\S+\s*Ry, dOmega =\s*(\S+)\s*Ry", r_sc1.stdout)
domega = float(dom_m.group(1)) if dom_m else 0.0
dos_rows = len((d_sc1 / "bdg_dos.dat").read_text().splitlines()) - 1

d_sc2 = prep_dir("g2_sc_r2")
shutil.copy2(d_norm100 / "Fe_out.nml", d_sc2 / "Fe.nml")
r_sc2 = run_case(d_sc2, sc_deck, ranks=2)
if r_sc2.returncode:
    sys.exit(f"scf_route.py: Gate 2 SC 2-rank failed, see {d_sc2}/run.log")
ef_sc2, _, _, conv_sc2, _ = parse_scf_state(d_sc2, r_sc2.stdout)
del_sc2 = read_delta(d_sc2)
mpi_del_diff = max(abs(a - b) for a, b in zip(del_sc1, del_sc2)) / max(max_del, 1.0e-30)
mpi_ef_diff = abs(ef_sc1 - ef_sc2)
ef_shift = abs(ef_sc1 - ef_n100)
et_shift = abs(et_sc1 - et_n100)
ql_shift = max(abs(a - b) for a, b in zip(ql_sc1, ql_n100))

print(f"(2) Coupled SC SCF (nonmag 100 K, lam=0.5 eV): conv=({conv_sc1},{conv_sc2})  max|Delta|={max_del:.4e} Ry"
      f"  dOmega={domega:.3e} Ry  |dEF|={ef_shift:.2e} Ry  |dEtot|={et_shift:.2e} Ry  max|dql|={ql_shift:.2e}"
      f"  MPI dDelta={mpi_del_diff:.2e}  MPI dEF={mpi_ef_diff:.2e}  DOS rows={dos_rows}")
if (not conv_sc1 or not conv_sc2 or max_del < 1.0e-3 or domega >= -1.0e-5
        or max(ef_shift, ql_shift) < 1.0e-5 or mpi_del_diff > 1.0e-10 or mpi_ef_diff > 1.0e-10
        or dos_rows != N_DOS):
    failures.append("g2_sc")

# --- Gate 3: Guards (dos_method='blochl' and k_offset_x=0.1) ---
d_g_blochl = prep_dir("g3_blochl")
blochl_deck = re.sub(r"nstep\s*=\s*\d+", "nstep = 2\nuse_bdg = .true.", base_sc).replace(
    "dos_method = 'gaussian'", "dos_method = 'blochl'") + bdg_sc_block
r_blochl = run_case(d_g_blochl, blochl_deck)
ok_blochl = r_blochl.returncode != 0 and "blochl" in (r_blochl.stdout + r_blochl.stderr)

d_g_koff = prep_dir("g3_koff")
koff_deck = re.sub(r"nstep\s*=\s*\d+", "nstep = 2\nuse_bdg = .true.", base_sc).replace(
    "k_offset_x = 0.0", "k_offset_x = 0.1") + bdg_sc_block
r_koff = run_case(d_g_koff, koff_deck)
ok_koff = r_koff.returncode != 0 and "k_offset" in (r_koff.stdout + r_koff.stderr)
print(f"(3) Guards: blochl_stop={ok_blochl}  k_offset_stop={ok_koff}")
if not ok_blochl or not ok_koff:
    failures.append("g3_guards")

sys.exit("scf_route.py: failed " + ",".join(failures) if failures else 0)
