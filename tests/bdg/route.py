"""post_processing = 'bdg' on the bcc-Fe density_of_states deck (6x6x6 full-BZ mesh, 300 K, E_F solved for 8 electrons).

Usage: route.py <rslmto.x> <deck directory> <scratch directory> <mpiexec> [main|cheb]
Part "main" (default, test BdgRoute) runs every check except (j); part "cheb" (test BdgRouteCheb) runs the E_F
solve of (a) and then only (j), the real-space Chebyshev checks.
The deck directory is only read. Checks:
  (a) post_processing = 'density_of_states' with auto_find_fermi solves E_F; that E_F goes into &energy fermi of the BdG
      deck. N_normal of the BdG route (Delta = 0 pass) against the N printed by the density_of_states route:
      tolerance 1e-7 electrons, the printed precision (EF to 1e-10 Ry, N to 9 digits) plus eigensolver round-off of two
      independent codes.
  (b) consistency: Delta after 15 iterations at lambda_dd = 2 eV from 1 and 2 MPI ranks, max|diff|/max|Delta| <= 1e-12.
  (c) the run with reciprocal_mode = 'generalized_overlap_proxy' exits non-zero with the guard message.
  (d) lambda = 0: bdg_dos.dat total DOS (electron-projected, |u|^2 = 1 on electron states and 0 on hole states at
      Delta = 0) against dos_kspace.dat of the density_of_states run (gaussian, same sigma, same mesh, same E_F). Both grids
      are 1001 points on E_F +- 0.5 Ry (the DOS deck range is absolute, so it is centred on E_F); dos_kspace.dat prints 6
      decimals (states/Ry), so the tolerance is 5e-6 per point (rounding 5e-7 plus 1e-10 Ry of E_F truncation times the
      DOS slope of about 1e4 states/Ry^2; here mu_dos - E_F is below 3e-8 Ry).
  (f) cubic symmetry: chi of the d orbitals (cubic order xy yz zx | x2-y2 3z2-r2) of the 1-rank run of (b) is equal within
      t2g and within eg (bcc, nsp = 1, Gamma-centred full mesh, all d orbitals seeded alike), max spread/max|chi_d|
      <= 1e-10. Pairing in the complex-harmonic basis gives m = +-2 and m = +-1 pairs instead and fails it.
  (e) restart: a max_iter = 0 run with delta_file = the bdg_delta.dat of the lambda = 2 eV run. Delta of the new file
      equals the old to 1e-14 relative (I/O round trip, plumbing) and bdg_dos.dat has n_dos rows.
"""
import pathlib
import re
import shutil
import subprocess
import sys

binary, deck, scratch, mpiexec = sys.argv[1:5]
part = sys.argv[5] if len(sys.argv) > 5 else "main"
if part not in ("main", "cheb"):
    sys.exit("route.py: part must be main or cheb, got " + part)
RY2EV, N_DOS, SIGMA, WINDOW = 13.605703976, 1001, 0.005, 0.5  # sigma and window in Ry
DOS_KEYS = f"dos_window = {WINDOW * RY2EV!r}\ndos_sigma = {SIGMA * RY2EV!r}\nn_dos = {N_DOS}\n"
BDG = "\n&bdg\nlambda(3,3,1) = {lam}\nmix = 0.5\ntol = 1.0e-12\nmax_iter = {iters}\n" + DOS_KEYS + "/\n"
TOL_N, TOL_RANK, TOL_DOS, TOL_RESTART, TOL_CUBIC = 1.0e-7, 1.0e-12, 5.0e-6, 1.0e-14, 1.0e-10

shutil.rmtree(scratch, ignore_errors=True)
shutil.copytree(deck, scratch)
text = pathlib.Path(deck, "input.nml").read_text()
text = text.replace("post_processing = 'density_of_states'", "post_processing = 'bdg'")
text = re.sub(r"use_symmetry_reduction = \.true\.", "use_symmetry_reduction = .false.", text)
text = re.sub(r"^(\s*nk[123]) = 12$", r"\1 = 6", text, flags=re.M)
for key in ("post_processing = 'bdg'", "use_symmetry_reduction = .false.", "nk3 = 6"):
    if key not in text:
        sys.exit("route.py: " + key + " not set in " + deck + "/input.nml")


def run(name, deck_text, ranks=1):
    pathlib.Path(scratch, name + ".nml").write_text(deck_text)
    command = [binary, name + ".nml"]
    if ranks > 1:
        command = [mpiexec, "-np", str(ranks)] + command
    result = subprocess.run(command, cwd=scratch, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    pathlib.Path(scratch, name + ".log").write_text(result.stdout)
    return result


def delta_file(cols=slice(2, 4)):
    rows = [line.split() for line in pathlib.Path(scratch, "bdg_delta.dat").read_text().splitlines()[1:]]
    return [float(x) for row in rows for x in row[cols]]


failures = []

# (a) lambda = 0 against the normal-state k-space occupation sum
dos_text = text.replace("post_processing = 'bdg'", "post_processing = 'density_of_states'")
dos_text = dos_text.replace("auto_find_fermi = .false.", "auto_find_fermi = .true.")
dos = run("dos", dos_text)
n_ref = re.search(r"Canonical k-space occupations: EF=\s*(\S+) Ry, N=\s*(\S+),", dos.stdout)
if not n_ref:
    sys.exit("route.py: (a) density_of_states run failed, see " + scratch + "/dos.log")
text = re.sub(r"^fermi = .*$", "fermi = " + n_ref.group(1).replace("E", "d"), text, flags=re.M)

# Part "cheb" runs only (j), on the deck with the E_F of (a); part "main" runs all other checks.
if part == "cheb":
    # (j) real-space Chebyshev BdG (solver = 'chebyshev') on a periodic 8x8x8 bccFe supercell (512 sites, no truncated
    #     edge) at 3000 K with the automatic moment count M_req and cheb_kernel = 'none', against k-space on the commensurate
    #     Gamma-centred 8^3 mesh at the same T (same Hamiltonian, so no k-mesh error). Tolerance: M_req puts the first
    #     neglected Fermi coefficient at |c_M| ~ (4 kT/a) eps, the tail is a geometric series with ratio exp(-pi kT/a), so
    #     sum_{m>=M} |c_m| <= (4/pi) eps with eps = 1e-6; every moment element has |mu_m(p,q)| <= 1, so a chi element differs
    #     by at most (4/pi) eps and N (18 electron diagonal elements) by 18 (4/pi) eps. k-space round-off: N is printed to
    #     1e-10, chi comes from LAPACK eigenpairs (1e-12). Also 1-rank vs 2-rank parity, finite Delta and non-negative Jackson
    #     LDOS on the periodic cell, and the two stops: an open rc = 25 cluster (5 hops) too small for M_req, and an
    #     explicit cheb_moments below M_req, and the stop at temperature = 0.
    EPS_CHEB = 1.0e-6
    TOL_CHEB_CHI = 4.0 / 3.141592653589793 * EPS_CHEB + 1.0e-12
    TOL_CHEB_N = 18 * 4.0 / 3.141592653589793 * EPS_CHEB + 1.0e-10
    t3000 = re.sub(r"temperature\s*=\s*\S+", "temperature = 3000.0", text)
    cheb_kdeck = re.sub(r"nk([123])\s*=\s*\d+", r"nk\1 = 8", t3000)
    cheb_pdeck = t3000.replace("&lattice\n", "&lattice\npbc = .true.\nb1 = .true.\nb2 = .true.\nb3 = .true.\n"
                               "n1 = 8\nn2 = 8\nn3 = 8\n")
    if cheb_pdeck == t3000:
        sys.exit("route.py: (j) &lattice not found in " + deck + "/input.nml")


    def cheb_keys(lam, iters, extra):
        return BDG.format(lam=lam, iters=iters).replace(f"max_iter = {iters}", f"max_iter = {iters}\nsolver = 'chebyshev'\n" + extra)


    def n_normal(result, name):
        if result.returncode:
            sys.exit("route.py: (j) " + name + " failed, see " + scratch + "/" + name + ".log")
        return float(re.search(r"bdg: N_normal =\s*(\S+) electrons", result.stdout).group(1))


    cheb_nk = n_normal(run("cheb_kn", cheb_kdeck + BDG.format(lam=0.0, iters=0)), "cheb_kn")
    cheb_nc = n_normal(run("cheb_cn", cheb_pdeck + cheb_keys(0.0, 0, "cheb_kernel = 'none'\n")), "cheb_cn")
    if run("cheb_kchi", cheb_kdeck + BDG.format(lam=2.0, iters=0)).returncode:
        sys.exit("route.py: (j) cheb_kchi failed, see " + scratch + "/cheb_kchi.log")
    chi_k = delta_file(slice(4, 6))
    if run("cheb_cchi", cheb_pdeck + cheb_keys(2.0, 0, "cheb_kernel = 'none'\n")).returncode:
        sys.exit("route.py: (j) cheb_cchi failed, see " + scratch + "/cheb_cchi.log")
    chi_c = delta_file(slice(4, 6))
    cheb_n_diff = abs(cheb_nc - cheb_nk)
    cheb_chi_diff = max(abs(x - y) for x, y in zip(chi_c, chi_k))

    cheb_deck = cheb_pdeck + cheb_keys(2.0, 2, "cheb_kernel = 'jackson'\n")
    cheb_r1 = run("cheb_r1", cheb_deck)
    if cheb_r1.returncode:
        sys.exit("route.py: (j) chebyshev 1-rank failed, see " + scratch + "/cheb_r1.log")
    cheb_d1 = delta_file()
    cheb_dos_rows = [[float(x) for x in line.split()] for line in pathlib.Path(scratch, "bdg_dos.dat").read_text().splitlines()[1:]]
    cheb_min_dos = min(r[1] for r in cheb_dos_rows)
    cheb_r2 = run("cheb_r2", cheb_deck, ranks=2)
    if cheb_r2.returncode:
        sys.exit("route.py: (j) chebyshev 2-rank failed, see " + scratch + "/cheb_r2.log")
    cheb_d2 = delta_file()
    cheb_scale = max(abs(x) for x in cheb_d1)
    cheb_mpi_diff = max(abs(x - y) for x, y in zip(cheb_d1, cheb_d2)) / cheb_scale

    open_deck = re.sub(r"^rc\s*=\s*\d+", "rc = 25", t3000, flags=re.M) + cheb_keys(0.0, 0, "cheb_kernel = 'none'\n")
    stop_edge = run("cheb_stop_edge", open_deck)
    edge_ok = stop_edge.returncode != 0 and "the cluster supports" in stop_edge.stdout
    stop_mreq = run("cheb_stop_mreq", cheb_pdeck + cheb_keys(0.0, 0, "cheb_kernel = 'none'\ncheb_moments = 100\n"))
    mreq_ok = stop_mreq.returncode != 0 and "is below M_req" in stop_mreq.stdout
    stop_t0 = run("cheb_stop_t0", re.sub(r"temperature\s*=\s*\S+", "temperature = 0.0", cheb_pdeck)
                  + cheb_keys(0.0, 0, "cheb_kernel = 'none'\n"))
    t0_ok = stop_t0.returncode != 0 and "needs &reciprocal temperature > 0" in stop_t0.stdout
    print(f"(j) chebyshev periodic 8^3 vs k-space 8^3 (3000 K): |N diff| {cheb_n_diff:.2e} tol {TOL_CHEB_N:.2e}"
          f"  max|chi diff| {cheb_chi_diff:.2e} tol {TOL_CHEB_CHI:.2e} (max|chi| {max(abs(x) for x in chi_k):.3e})"
          f"  max|Delta| {cheb_scale:.6e} Ry  MPI diff {cheb_mpi_diff:.2e}  DOS rows {len(cheb_dos_rows)}"
          f"  min DOS {cheb_min_dos:.2e}  stop edge {edge_ok}  stop M_req {mreq_ok}  stop T=0 {t0_ok}")
    if (cheb_n_diff > TOL_CHEB_N or cheb_chi_diff > TOL_CHEB_CHI or cheb_scale < 1.0e-6 or cheb_mpi_diff > TOL_RANK
            or len(cheb_dos_rows) != N_DOS or cheb_min_dos < -1.0e-12 or not edge_ok or not mreq_ok or not t0_ok):
        failures.append("j")
    sys.exit("route.py: failed j" if failures else 0)

zero = run("lambda0", text + BDG.format(lam=0.0, iters=0))
n_bdg = re.search(r"bdg: N_normal =\s*(\S+) electrons", zero.stdout)
if dos.returncode or zero.returncode or not n_bdg:
    sys.exit("route.py: (a) runs failed, see " + scratch + "/dos.log and lambda0.log")
ef, n_ref, n_bdg = n_ref.group(1), float(n_ref.group(2)), float(n_bdg.group(1))
# same run on the BdG grid: the energy range of the DOS deck is absolute and is read in single precision, so centre it on
# mu_dos, E_F rounded to a multiple of 2**-24 (mu_dos +- 0.5 are then exact in single precision)
mu_dos = round(float(ef) * 2**24) / 2**24
for key, shift in (("dos_energy_min", -WINDOW), ("dos_energy_max", WINDOW)):
    dos_text = re.sub(r"^(\s*" + key + r") = .*$", r"\1 = " + repr(mu_dos + shift), dos_text, flags=re.M)
dos_text = re.sub(r"^(\s*n_energy_points) = .*$", r"\1 = " + str(N_DOS), dos_text, flags=re.M)
if run("dos_grid", dos_text).returncode:
    sys.exit("route.py: (d) density_of_states run on the BdG grid failed, see " + scratch + "/dos_grid.log")
print(f"(a) E_F {ef} Ry  N_normal bdg {n_bdg:.10f}  density_of_states {n_ref:.10f}  |diff| {abs(n_bdg - n_ref):.2e}  tol {TOL_N:.0e}")
if abs(n_bdg - n_ref) > TOL_N:
    failures.append("a")

# (d) lambda = 0 DOS of the BdG route (mu = mu_dos) against the normal-state DOS
if run("lambda0_dos", re.sub(r"^fermi = .*$", "fermi = " + repr(mu_dos).replace("e", "d"), text, flags=re.M)
       + BDG.format(lam=0.0, iters=0)).returncode:
    sys.exit("route.py: (d) lambda = 0 run at mu_dos failed, see " + scratch + "/lambda0_dos.log")
ref = [[float(x) for x in line.split()] for line in pathlib.Path(scratch, "dos_kspace.dat").read_text().splitlines()
       if not line.startswith("#")]
mine = [[float(x) for x in line.split()] for line in pathlib.Path(scratch, "bdg_dos.dat").read_text().splitlines()[1:]]
if len(ref) != N_DOS or len(mine) != N_DOS:
    sys.exit("route.py: (d) grid sizes " + str(len(ref)) + " and " + str(len(mine)) + ", expected " + str(N_DOS))
grid = max(abs(r[0] - m[0] / RY2EV - (mu_dos - float(ef))) for r, m in zip(ref, mine))
diff = max(abs(r[1] - m[1] * RY2EV) for r, m in zip(ref, mine))
print(f"(d) lambda = 0 DOS: max|E grid diff| {grid:.2e} Ry (6 printed decimals)  max|DOS diff| {diff:.2e} states/Ry (peak {max(r[1] for r in ref):.3f})  tol {TOL_DOS:.0e}")
if grid > 1.0e-6 or diff > TOL_DOS:
    failures.append("d")

# (b) 1 rank against 2 ranks
nonzero = text + BDG.format(lam=2.0, iters=15)
if run("rank1", nonzero).returncode:
    sys.exit("route.py: (b) 1-rank run failed, see " + scratch + "/rank1.log")
d1 = delta_file()
chi = delta_file(slice(4, 6))
chi_d = [complex(chi[2 * L], chi[2 * L + 1]) for L in range(4, 9)]  # orbitals 5..9 of site 1
spread = max(max(abs(a - b) for a in group for b in group) for group in (chi_d[:3], chi_d[3:])) / max(map(abs, chi_d))
print(f"(f) |chi| t2g {' '.join(f'{abs(c):.6e}' for c in chi_d[:3])}  eg {' '.join(f'{abs(c):.6e}' for c in chi_d[3:])}"
      f"  max spread/max|chi_d| {spread:.2e}  tol {TOL_CUBIC:.0e}")
if spread > TOL_CUBIC:
    failures.append("f")
if run("rank2", nonzero, ranks=2).returncode:
    sys.exit("route.py: (b) 2-rank run failed, see " + scratch + "/rank2.log")
d2 = delta_file()
scale = max(abs(x) for x in d1)
diff = max(abs(x - y) for x, y in zip(d1, d2)) / scale
print(f"(b) max|Delta| {scale:.6e} Ry  max|diff|/max|Delta| {diff:.2e}  tol {TOL_RANK:.0e}")
if scale < 1.0e-5 or diff > TOL_RANK:
    failures.append("b")

# (e) restart from the bdg_delta.dat of the 2-rank run
first = pathlib.Path(scratch, "bdg_delta.dat").read_text()
pathlib.Path(scratch, "restart_in.dat").write_text(first)
restart = run("restart", text + BDG.format(lam=2.0, iters=0).replace("max_iter = 0", "max_iter = 0\ndelta_file = 'restart_in.dat'"))
if restart.returncode:
    sys.exit("route.py: (e) restart run failed, see " + scratch + "/restart.log")
d3 = delta_file()
n_rows = len(pathlib.Path(scratch, "bdg_dos.dat").read_text().splitlines()) - 1
rt = max(abs(x - y) for x, y in zip(d2, d3)) / scale
print(f"(e) restart: max|Delta diff|/max|Delta| {rt:.2e}  tol {TOL_RESTART:.0e}  bdg_dos.dat rows {n_rows}  expected {N_DOS}")
if rt > TOL_RESTART or n_rows != N_DOS:
    failures.append("e")

# (c) generalized S(k) must stop before any BdG work
guard = run("guard", nonzero.replace("&reciprocal", "&reciprocal\n   reciprocal_mode = 'generalized_overlap_proxy'", 1))
ok = guard.returncode != 0 and "reciprocal_mode must be 'ham_only'" in guard.stdout
print(f"(c) reciprocal_mode = generalized_overlap_proxy: exit code {guard.returncode}, guard message {'found' if ok else 'missing'}")
if not ok:
    failures.append("c")

# (g) nonzero k_offset must stop before any BdG work
koff = run("koffset", re.sub(r"^(\s*k_offset_x) = .*$", r"\1 = 0.1", nonzero, flags=re.M))
ok = koff.returncode != 0 and "k_offset must be zero" in koff.stdout
print(f"(g) k_offset_x = 0.1: exit code {koff.returncode}, guard message {'found' if ok else 'missing'}")
if not ok:
    failures.append("g")

# (h) adaptive Fermi-surface refinement:
#     (h1) 2x2x2 with odd fs_refine = 3 and wide fs_window reproduces the Gamma-centered 6x6x6
fs_deck = re.sub(r"^(\s*nk[123]) = 6$", r"\1 = 2", nonzero, flags=re.M).replace(
    "max_iter = 15", "max_iter = 15\nfs_refine = 3\nfs_window = 50.0")
fs_run = run("fs_refine", fs_deck)
if fs_run.returncode:
    sys.exit("route.py: (h) fs_refine run failed, see " + scratch + "/fs_refine.log")
d_fs = delta_file()
fs_diff = max(abs(x - y) for x, y in zip(d1, d_fs)) / scale
#     (h2) narrow fs_window refines strictly fewer than all coarse cells (selective refinement)
fs_narrow_deck = re.sub(r"^(\s*nk[123]) = 6$", r"\1 = 4", nonzero, flags=re.M).replace(
    "max_iter = 15", "max_iter = 2\nfs_refine = 2\nfs_window = 0.2")
fs_narrow = run("fs_refine_narrow", fs_narrow_deck, ranks=2)
if fs_narrow.returncode:
    sys.exit("route.py: (h) narrow fs_refine run failed, see " + scratch + "/fs_refine_narrow.log")
m_ref = re.search(r"refined\s+(\d+)/(\d+)\s+coarse", fs_narrow.stdout)
sel_ok = m_ref is not None and 0 < int(m_ref.group(1)) < int(m_ref.group(2))
sel_str = f"{m_ref.group(1)}/{m_ref.group(2)}" if m_ref else "missing"
print(f"(h) fs_refine = 3 (2^3 -> 6^3): max|Delta diff|/max|Delta| {fs_diff:.2e}  tol {TOL_RANK:.0e};"
      f" narrow window refined {sel_str} coarse cells")
if fs_diff > TOL_RANK or not sel_ok:
    failures.append("h")

# (i) magnetic + SOC (nsp = 2) and non-collinear + SOC (nsp = 4) end-to-end on a 4x4x4 mesh
soc_base = re.sub(r"^(\s*nk[123]) = 6$", r"\1 = 4", text, flags=re.M)
soc_base = re.sub(r"^(\s*nsp) = 1\b", r"\1 = 2", soc_base, flags=re.M)
soc_dos_text = soc_base.replace("post_processing = 'bdg'", "post_processing = 'density_of_states'")
soc_dos_text = soc_dos_text.replace("auto_find_fermi = .false.", "auto_find_fermi = .true.")
soc_dos = run("soc_dos", soc_dos_text)
soc_ref = re.search(r"Canonical k-space occupations: EF=\s*(\S+) Ry, N=\s*(\S+),", soc_dos.stdout)
if soc_dos.returncode or not soc_ref:
    sys.exit("route.py: (i) nsp=2 density_of_states failed, see " + scratch + "/soc_dos.log")
soc_ef, soc_nref = soc_ref.group(1), float(soc_ref.group(2))
soc_bdg_base = re.sub(r"^fermi = .*$", "fermi = " + soc_ef.replace("E", "d"), soc_base, flags=re.M)
soc_zero = run("soc_lambda0", soc_bdg_base + BDG.format(lam=0.0, iters=0))
soc_nbdg_m = re.search(r"bdg: N_normal =\s*(\S+) electrons", soc_zero.stdout)
if soc_zero.returncode or not soc_nbdg_m:
    sys.exit("route.py: (i) nsp=2 lambda=0 failed, see " + scratch + "/soc_lambda0.log")
soc_nbdg = float(soc_nbdg_m.group(1))
soc_nz = soc_bdg_base + BDG.format(lam=2.0, iters=5)
if run("soc_r1", soc_nz).returncode:
    sys.exit("route.py: (i) nsp=2 1-rank failed, see " + scratch + "/soc_r1.log")
soc_d1 = delta_file()
if run("soc_r2", soc_nz, ranks=2).returncode:
    sys.exit("route.py: (i) nsp=2 2-rank failed, see " + scratch + "/soc_r2.log")
soc_d2 = delta_file()
soc_scale = max(abs(x) for x in soc_d1)
soc_mpi_diff = max(abs(x - y) for x, y in zip(soc_d1, soc_d2)) / soc_scale

# nsp = 4 non-collinear + SOC spin-rotation invariance: mom = (0,0,1) vs mom = (1,0,0)
nc_nz = re.sub(r"^(\s*nsp) = 2\b", r"\1 = 4", soc_nz, flags=re.M)
nc_z = run("nc_z", nc_nz)
if nc_z.returncode:
    sys.exit("route.py: (i) nsp=4 mom=(0,0,1) failed, see " + scratch + "/nc_z.log")
nc_dz, nc_chiz = delta_file(), delta_file(slice(4, 6))
nc_nz_m = re.search(r"bdg: N_normal =\s*(\S+) electrons", nc_z.stdout)
fe_path = pathlib.Path(scratch, "Fe_out.nml")
fe_orig = fe_path.read_text()
fe_rot = re.sub(
    r"mom\s*=\s*0\.0+,\s*0\.0+,\s*1\.0+",
    "mom = 1.0000000000000000, 0.0000000000000000, 0.0000000000000000",
    fe_orig,
)
if fe_rot == fe_orig:
    sys.exit("route.py: (i) failed to rotate mom in Fe_out.nml")
fe_path.write_text(fe_rot)
try:
    nc_x = run("nc_x", nc_nz)
    if nc_x.returncode:
        sys.exit("route.py: (i) nsp=4 mom=(1,0,0) failed, see " + scratch + "/nc_x.log")
    nc_dx, nc_chix = delta_file(), delta_file(slice(4, 6))
    nc_nx_m = re.search(r"bdg: N_normal =\s*(\S+) electrons", nc_x.stdout)
finally:
    fe_path.write_text(fe_orig)

# Under z -> x rotation in cubic Fe with SOC:
# (1) shell-averaged |Delta_d| and N_normal are invariant;
# (2) t2g orbitals (xy=orb 5, yz=orb 6, zx=orb 7) swap their unique axis from xy (mom||z) to yz (mom||x).
def shell_d_avg(vals):
    return sum(abs(complex(vals[2 * L], vals[2 * L + 1])) for L in range(4, 9)) / 5.0

nc_avg_z, nc_avg_x = shell_d_avg(nc_dz), shell_d_avg(nc_dx)
nc_rot_diff = abs(nc_avg_x - nc_avg_z) / nc_avg_z
nc_n_diff = abs(float(nc_nx_m.group(1)) - float(nc_nz_m.group(1)))
chi_xy_z = abs(complex(nc_chiz[2 * 4], nc_chiz[2 * 4 + 1]))
chi_yz_z = abs(complex(nc_chiz[2 * 5], nc_chiz[2 * 5 + 1]))
chi_xy_x = abs(complex(nc_chix[2 * 4], nc_chix[2 * 4 + 1]))
chi_yz_x = abs(complex(nc_chix[2 * 5], nc_chix[2 * 5 + 1]))
swap_err = abs(chi_yz_x - chi_xy_z) / chi_xy_z
aniso = abs(chi_xy_z - chi_yz_z) / chi_xy_z
print(f"(i) nsp=2 SOC: |N diff| {abs(soc_nbdg - soc_nref):.2e}  MPI diff {soc_mpi_diff:.2e}  max|Delta| {soc_scale:.6e} Ry;"
      f" nsp=4 rot: |N diff| {nc_n_diff:.2e}  |d_avg diff|/d_avg {nc_rot_diff:.2e}"
      f"  t2g swap {swap_err:.2e} (SOC aniso {aniso:.2e})")
if (abs(soc_nbdg - soc_nref) > TOL_N or soc_scale < 1.0e-6 or soc_mpi_diff > TOL_RANK
        or nc_n_diff > 1.0e-10 or nc_rot_diff > 1.0e-10 or swap_err > 1.0e-10 or aniso < 1.0e-4):
    failures.append("i")

# (k) Stage 5.1 + 6.1 + 6.3 end-to-end: adjust_mu + write_triplet + negative condensation energy dOmega on nsp=2 SOC bccFe
scf_deck = soc_bdg_base + BDG.format(lam=2.0, iters=3).replace(
    "max_iter = 3", "max_iter = 3\nadjust_mu = .true.\nwrite_triplet = .true.")
scf_run = run("thermo_triplet", scf_deck)
if scf_run.returncode:
    sys.exit("route.py: (k) adjust_mu + triplet run failed, see " + scratch + "/thermo_triplet.log")
domega_m = re.search(r"bdg: Omega_S =\s*\S+\s*Ry, dOmega =\s*(\S+)\s*Ry", scf_run.stdout)
domega_val = float(domega_m.group(1)) if domega_m else 0.0
trip_rows = [[float(x) for x in line.split()] for line in pathlib.Path(scratch, "bdg_triplet.dat").read_text().splitlines()[1:]]
max_fz = max(abs(complex(r[3], r[4])) for r in trip_rows)
max_fuu = max(abs(complex(r[5], r[6])) for r in trip_rows)
print(f"(k) adjust_mu + triplet + dOmega (nsp=2 SOC, 300 K): dOmega={domega_val:.2e} Ry"
      f"  triplet rows={len(trip_rows)}  max|Fz|={max_fz:.2e}  max|Fuu|={max_fuu:.2e}")
if domega_val >= -1.0e-9 or len(trip_rows) != N_DOS or max_fz < 1.0e-6:
    failures.append("k")

sys.exit("route.py: failed " + ",".join(failures) if failures else 0)
