"""Deck builder and readers for the spin-lattice coupling (finite displacement) tests: bcc Fe host (tests/slc/Fe.nml,
the potential of tests/postproc/cases/exchange/bccFe) with an Fe impurity of identical parameters."""

from __future__ import annotations

import re
import shutil
import subprocess
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
FERMI = -0.069291
# bonds from the site at the origin: first and second neighbours, used as (pair_ri, pair_rj)
NN, NNN = (-0.5, -0.5, -0.5), (0.0, 0.0, -1.0)

DECK = """&calculation
{calc}
/
&lattice
strux_backend = '{strux}'
rc = {rc}
alat = 2.86120
crystal_sym = 'bcc'
wav = 1.40880
ntype = {ntype}
{nclu}npair_pos = {npair}
ct(:) = {ntype}*{ct}
r2 = {r2}
{inclu}{pairs}{lattice}
/
&atoms
database = './'
{labels}
/
&self
nstep = {nstep}
/
&energy
fermi = {fermi}
energy_min = -1.0
energy_max = 1.2
channels_ldos = 2500
/
&control
calctype = '{calctype}'
nsp = {nsp}
lld = {lld}
recur = '{recur}'
{control}
/
&hamiltonian
{hamiltonian}
/
&mix
beta = 0.1
mixtype = 'broyden'
/
"""

# full: the settings of tests/postproc/cases/exchange/bccFe; mech: a smaller, faster deck for code-path checks
FULL = dict(rc=80, ct="3.0d0", r2="9.0d0", lld=20)
MECH = dict(rc=60, ct="2.65d0", r2="7.0d0", lld=12)


def imp_labels(n: int) -> list[str]:
    return ["Fe-imp"] if n == 1 else [f"Fe-i{k}" for k in range(1, n + 1)]


def deck(work: Path, *, impurity=True, size=FULL, nsp=2, recur="block", strux="legacy", pairs=(NN, NNN), disp=None,
         lattice="", control="", calc="post_processing = 'exchange'", nstep=1, mom=None, fermi=FERMI, fe=None,
         hamiltonian="", inclu=((0.0, 0.0, 0.0),)) -> Path:
    """Write input.nml, Fe.nml and the impurity type files into a fresh directory work. disp: displacement vector
    (alat) of the site at the origin, or None. mom: moment direction written into the type files. fe: text of the
    host type file (default tests/slc/Fe.nml); every impurity type is a copy with its own symbol. inclu: impurity
    sites (alat)."""
    shutil.rmtree(work, ignore_errors=True)
    work.mkdir(parents=True)
    fe = (HERE / "Fe.nml").read_text() if fe is None else fe
    if mom is not None:
        fe = re.sub(r"(?m)^ mom = .*$", " mom = " + ", ".join(f"{x:.16f}" for x in mom), fe)
    (work / "Fe.nml").write_text(fe)
    labels = imp_labels(len(inclu)) if impurity else []
    for lab in labels:
        (work / f"{lab}.nml").write_text(fe.replace("symbol = 'Fe'", f"symbol = '{lab}'"))
    lat = lattice
    if disp is not None:
        lat = "ndisp = 1\ndisp_site(1,:) = 0.0, 0.0, 0.0\ndisp_vec(1,:) = " + ", ".join(f"{x:.17e}" for x in disp) + "\n" + lat
    pp = "".join(f"pair_ri({n},:) = 0.0, 0.0, 0.0\npair_rj({n},:) = {p[0]}, {p[1]}, {p[2]}\n" for n, p in enumerate(pairs, 1))
    (work / "input.nml").write_text(DECK.format(
        calc=calc, strux=strux, ntype=1 + len(labels), nclu=f"nclu = {len(labels)}\n" if impurity else "",
        npair=len(pairs), pairs=pp, lattice=lat, hamiltonian=hamiltonian,
        inclu="".join(f"inclu({n}, :) = {r[0]}, {r[1]}, {r[2]}\n" for n, r in enumerate(inclu, 1)) if impurity else "",
        labels="\n".join(f"label({n}) = '{lab}'" for n, lab in enumerate(["Fe", *labels], 1)), nstep=nstep, fermi=fermi,
        calctype="I" if impurity else "B", nsp=nsp, recur=recur, control=control, **size))
    return work


def run(binary: Path, work: Path, ranks: int = 1, mpiexec: str | None = None, threads: int = 2) -> int:
    cmd = [str(binary), "input.nml"]
    if ranks > 1:
        cmd = [mpiexec, "-n", str(ranks), *cmd]
    with open(work / "testrun.log", "w") as log:
        return subprocess.run(cmd, cwd=work, stdout=log, stderr=subprocess.STDOUT,
                              env={**__import__("os").environ, "OMP_NUM_THREADS": str(threads)}).returncode


def jtens(work: Path) -> np.ndarray:
    """Rows of jtens.out: columns as documented (0-based: 17:26 T, 26 J, 27:30 D, 30:39 A)."""
    return np.atleast_2d(np.genfromtxt(work / "jtens.out", comments="#"))


def report_value(work: Path, key: str) -> list[float]:
    """Numbers on the report.out line that starts with key."""
    for line in (work / "report.out").read_text().splitlines():
        if line.startswith(key):
            return [float(x) for x in re.findall(r"[-+]?\d\.\d+E[-+]\d+", line)]
    raise KeyError(key)


def log_text(work: Path) -> str:
    return (work / "testrun.log").read_text(errors="replace")
