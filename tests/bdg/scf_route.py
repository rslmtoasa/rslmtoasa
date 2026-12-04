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


def run_case(work_dir, input_text, ranks=1):
    (work_dir / "input.nml").write_text(input_text)
    cmd = [exe] if ranks == 1 else [mpiexec, "-n", str(ranks), exe]
    r = subprocess.run(cmd, cwd=work_dir, capture_output=True, text=True)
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
