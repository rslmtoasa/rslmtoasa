#!/usr/bin/env python3
"""Run one matched archive benchmark in a fresh directory (Linux, GNU time).
Unpack both supplied benchmark zip files into archive/. Example
python scf.py ./build/bin/rslmto.x FeCo legacy
python scf.py ./build/bin/rslmto.x FeCo generalized
Reruns need another --output. Frozen DOS uses the same backend's new SCF output.
"""
import argparse
import hashlib
import os
from pathlib import Path
import re
import shutil
import subprocess
import time

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("exe", type=Path)
p.add_argument("system", choices=["FeCo", "FeFe", "PtCu", "Pt2", "Pt4"])
p.add_argument("backend", choices=["baseline", "omitted", "legacy", "generalized"])
p.add_argument("--archive", type=Path, default=Path("archive"))
p.add_argument("--output", type=Path, default=Path("runs"))
p.add_argument("--lld", type=int)
p.add_argument("--steps", type=int)
p.add_argument("--tight", action="store_true", help="Use conv_thr=1e-8 for both paired SCF runs")
p.add_argument("--size", type=int)
p.add_argument("--mode", choices=["normal", "sharp", "frozen"], default="normal")
args = p.parse_args()
dimer = args.system.startswith("Fe")
template = args.archive / (args.system + ("_3d_lorentz" if dimer else "_3d"))
deck = (template / ("input_initial.nml" if dimer else "input.nml")).read_text()
name = f"{args.system}_{args.backend}"
src = args.output / name
for tag in ("lld", "steps", "size", "mode"):
    value = getattr(args, tag)
    if value and value != "normal":
        name += f"_{tag}{value}"
if args.tight:
    name += "_tight"
    deck = deck.replace("conv_thr=1e-6","conv_thr=1e-8")
dst = args.output / name
dst.mkdir(parents=True, exist_ok=False)
if args.backend in ("legacy", "generalized"):
    deck = deck.replace("&charge", f"&charge\nmadelung_backend='{args.backend}'")
if args.lld:
    deck = re.sub(r"\blld=\d+", f"lld={args.lld}", deck)
if args.steps:
    deck = re.sub(r"\bnstep=\d+", f"nstep={args.steps}", deck)
if args.size:
    deck = re.sub(r"\bn([12])=\d+", rf"n\1={args.size}", deck)
if args.mode == "sharp" and not dimer:
    p.error("Sharp SCF applies to the Chebyshev dimers")
if args.mode != "normal" and dimer:
    deck = deck.replace('"lorentz"', "'jackson'").replace("channels_ldos=1500", "channels_ldos=4000")
if args.mode == "frozen":
    assert "Converged!" in (src / "run.log").read_text()
    ef = re.search(r"Fermi energy:\s*(\S+)", (src / "report.out").read_text())[1]
    deck = re.sub(r"fermi=\S+", "fermi=" + ef, deck.replace("pre_processing='bravais'", "post_processing='dos_frozen'"))
for label in re.findall(r"label\(\d+\)='([^']+)'", deck):
    atom = template / (label + ".nml")
    if args.mode == "frozen":
        atom = src / ((label[:-1] if dimer else label) + "_out.nml")
    shutil.copyfile(atom, dst / (label + ".nml"))
shutil.copyfile(template / "lattice.nml", dst / "lattice.nml")
(dst / "input_initial.nml").write_text(deck)
(dst / "input.nml").write_text(deck)
(dst / "sha256").write_text("".join(f"{hashlib.sha256(f.read_bytes()).hexdigest()}  {f.name}\n"
                                   for f in sorted(dst.glob("*.nml"))))
env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
with (dst / "run.log").open("wb") as log:
    result = subprocess.Popen(["time", "-v", "-o", "time.log", str(args.exe.resolve()), "input.nml"],
                              cwd=dst, env=env, stdout=log, stderr=subprocess.STDOUT)
    # Save native checkpoints externally. Consumers require a complete series
    # matching the number of completed iterations and printed q and vmad.
    previous = {}
    while True:
        done = result.poll() is not None
        for f in dst.glob("*_scf.nml"):
            stamp = f.stat().st_mtime_ns
            if stamp == previous.get(f):
                continue
            value = f.read_text()
            if value.rstrip().endswith("/") and "vmad =" in value:
                with (dst / (f.stem + ".history")).open("a") as fp:
                    fp.write(value + "\n")
                previous[f] = stamp
        if done:
            break
        time.sleep(0.05)
(dst / "exit_code").write_text(str(result.returncode))
print(dst, result.returncode, flush=True)
raise SystemExit(result.returncode)
