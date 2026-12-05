#!/usr/bin/env python3
"""
GPU-vs-CPU consistency matrix for the CUDA recursion plugin.

Not part of CI (no GPU there) - this is the manual pre-release step described
in tests/README.md, run by hand on a workstation with an NVIDIA GPU and a
build configured with -DENABLE_CUDA_PLUGIN=ON.

For every recur='chebyshev' case in tests/regression/cases.json (gpu_plugin
dispatch bypasses cheb_backend entirely - see recursion_chebyshev.f90's
gpu_plugin_ready() gate - so cheb_backend variants are a CPU-side concern
only), runs the case twice: once with gpu_plugin=false (the case's own
cheb_backend) and once with gpu_plugin=true (CUDA), then diffs
etot/ws_r/vmad between the two runs directly. This does not need or use the
committed CPU references - it is a pairwise CPU/GPU check, not a regression
check against history.

A second pass checks gpu_precision = 'fp64' with two criteria: the fp64 GPU run
must differ from the fp32 GPU run by at least --min-shift in etot (the setting
took effect), and it must stay within --tol64 of the CPU legacy run (no gross
error). The CPU legacy run is not a pure fp64 oracle: the Chebyshev DOS
reconstruction on the CPU is single precision (cheb_green_fast), which limits
the agreement to about 5e-8 in etot, so --tol64 is not a tight bound.

A third pass runs the damping-kernel variants (KERNEL_VARIANTS below): the same
control keys on the CPU and on the GPU (fp32), compared directly with --tol. The
GPU takes the kernel as a host-built vector (cheb_kernel = 'lorentz', or 'none'
with cheb_lp). There is no intersite (eta) variant in this matrix, so the
exchange route with a non-Jackson kernel is not covered here.

A fourth pass runs the conductivity rows (TRANSPORT_ROWS below, decks from
tests/postproc/cases.json) with the CPU legacy moments and with the GPU moments
(fp64), and compares response_total.out: max |GPU - CPU| of the Re and of the Im
column divided by max |CPU| over both columns, against --tol-transport. A row whose
GPU run fell back to the CPU route (no 'GPU transport moments' log line) is an
ERROR, not a pass.

Usage:
  run_gpu_matrix.py --binary build/bin/rslmto.x
"""

from __future__ import annotations

import argparse
import json
import shutil
import subprocess
import sys
from pathlib import Path

import f90nml

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from manifest_defaults import apply_manifest_defaults, resolve_extends


# Non-Jackson damping kernels: label -> control keys given to both the CPU and the GPU run.
# 'none' needs cheb_lp (control check_all); lambda is set away from its default of 3.0.
KERNEL_VARIANTS = {
    "lorentz": {"cheb_kernel": "lorentz", "cheb_kernel_lambda": 4.0},
    "none+lp": {"cheb_kernel": "none", "cheb_lp": True},
}


# Conductivity rows: (label, postproc case, namelist overrides). The decks give the spin
# current sigma^z_yx. The charge rows take sigma_xx: sigma_yx of fcc Pt vanishes by symmetry,
# so it cannot show an error. They cover hoh, where the GPU runs charge operators only.
SIGMA_XX = {"control": {"linear_out": "charge"}, "hamiltonian": {"v_alpha": [1, 0, 0], "v_beta": [1, 0, 0]}}
TRANSPORT_ROWS = [
    ("sigma spin yx, no hoh", "Example_exchange_conductivity_fccPt_periodic", {}),
    ("sigma charge xx, no hoh", "Example_exchange_conductivity_fccPt_periodic", SIGMA_XX),
    ("sigma charge xx, hoh", "Example_exchange_conductivity_fccPt_periodic_hoh", SIGMA_XX),
]


def load_chebyshev_cases(cases_json: Path) -> list[dict]:
    with cases_json.open() as fh:
        data = resolve_extends(json.load(fh))
    cases = [apply_manifest_defaults(data, c) for c in data["cases"]]
    return [c for c in cases if c["namelists"]["control"].get("recur") == "chebyshev"]


def cmake_option_enabled(binary: Path, option: str) -> bool:
    cache = binary.parent.parent / "CMakeCache.txt"
    if not cache.exists():
        return False
    needle = f"{option}:BOOL="
    for line in cache.read_text().splitlines():
        if line.startswith(needle):
            return line.rsplit("=", 1)[-1].upper() in {"ON", "TRUE", "1"}
    return False


def setup_workdir(base_dir: Path, workdir: Path) -> None:
    if workdir.exists():
        shutil.rmtree(workdir)
    shutil.copytree(base_dir, workdir)
    for pattern in ("*_out.nml", "data.nml", "ref.nml", "testrun.log"):
        for path in workdir.glob(pattern):
            path.unlink()


def run_case(binary: Path, base_dir: Path, namelists: dict, workdir: Path, gpu: bool, **control) -> str:
    setup_workdir(base_dir, workdir)
    patch = dict(namelists)
    patch["control"] = dict(patch.get("control", {}))
    patch["control"]["gpu_plugin"] = gpu
    patch["control"].update(control)
    tmp_path = workdir / "input.nml.tmp"
    f90nml.patch(str(workdir / "input.nml"), patch, str(tmp_path))
    tmp_path.replace(workdir / "input.nml")

    result = subprocess.run([str(binary)], cwd=workdir, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    (workdir / "testrun.log").write_text(result.stdout)
    if result.returncode != 0:
        raise RuntimeError(f"binary exited {result.returncode}; see {workdir / 'testrun.log'}")
    return result.stdout


def run_variant(binary: Path, tests_dir: Path, case: dict, workdir: Path, gpu: bool, **control) -> dict:
    run_case(binary, tests_dir / case["base"], case["namelists"], workdir, gpu, **control)
    output_file = case.get("output_file", "Fe_out.nml")
    out = f90nml.read(str(workdir / output_file))["par"]
    return {"etot": float(out["etot"]), "ws_r": float(out["ws_r"]), "vmad": float(out.get("vmad", 0.0))}


def response_columns(workdir: Path) -> list[list[float]]:
    """Re and Im columns of response_total.out."""
    rows = [line.split() for line in (workdir / "response_total.out").read_text().splitlines()
            if line.strip() and not line.lstrip().startswith("#")]
    return [[float(r[1]) for r in rows], [float(r[2]) for r in rows]]


def transport_rows(binary: Path, scratch: Path, tol: float) -> list[tuple[str, str, str]]:
    postproc = Path(__file__).resolve().parents[1] / "postproc"
    with (postproc / "cases.json").open() as fh:
        data = resolve_extends(json.load(fh))
    cases = {c["name"]: apply_manifest_defaults(data, c) for c in data["cases"]}
    rows = []
    for label, name, overrides in TRANSPORT_ROWS:
        case = cases[name]
        base = postproc / "cases" / case["case"]
        tag = label.replace(" ", "_").replace(",", "")
        namelists = {group: dict(keys) for group, keys in case["namelists"].items()}
        for group, keys in overrides.items():
            namelists.setdefault(group, {}).update(keys)
        try:
            run_case(binary, base, namelists, scratch / f"{tag}_cpu", gpu=False)
            log = run_case(binary, base, namelists, scratch / f"{tag}_gpu", gpu=True)
        except Exception as exc:  # noqa: BLE001 - report and continue the matrix
            rows.append((f"{label}", "ERROR", str(exc)))
            continue
        if "GPU transport moments" not in log:
            rows.append((f"{label}", "ERROR", "the GPU run used the CPU route; see its testrun.log"))
            continue
        cpu = response_columns(scratch / f"{tag}_cpu")
        gpu = response_columns(scratch / f"{tag}_gpu")
        # One scale for both columns: a column that is zero up to round-off must not divide by itself.
        scale = max(max(abs(v) for v in col) for col in cpu)
        rel = [max(abs(g - c) for g, c in zip(g_col, c_col)) / scale for c_col, g_col in zip(cpu, gpu)]
        status = "PASS" if max(rel) <= tol else "FAIL"
        rows.append((f"{label}", status, f"rel_Re={rel[0]:.3e}, rel_Im={rel[1]:.3e}"))
    return rows


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", required=True, help="Path to a rslmto.x built with -DENABLE_CUDA_PLUGIN=ON")
    parser.add_argument("--cases-json", default=None, help="Defaults to tests/regression/cases.json next to this script")
    parser.add_argument("--scratch-root", default=None, help="Scratch directory (default: temp dir)")
    parser.add_argument("--tol", type=float, default=1e-5, help="Absolute tolerance for CPU-vs-GPU etot/ws_r/vmad")
    parser.add_argument("--tol64", type=float, default=1e-7, help="Absolute tolerance for GPU fp64 vs CPU legacy")
    parser.add_argument("--min-shift", type=float, default=1e-9, help="Minimum etot change between GPU fp32 and fp64 runs")
    parser.add_argument("--tol-transport", type=float, default=1e-8,
                        help="Relative tolerance for GPU vs CPU response_total.out")
    args = parser.parse_args()

    script_dir = Path(__file__).resolve().parent
    cases_json = Path(args.cases_json) if args.cases_json else script_dir / "cases.json"
    binary = Path(args.binary).resolve()

    import tempfile
    use_tmp = args.scratch_root is None
    scratch = Path(args.scratch_root).resolve() if args.scratch_root else Path(tempfile.mkdtemp(prefix="rslmto_gpu_matrix_"))

    if not cmake_option_enabled(binary, "ENABLE_CUDA_PLUGIN"):
        print(f"ERROR: {binary} was not built with -DENABLE_CUDA_PLUGIN=ON (no CMakeCache.txt match).")
        return 1

    cases = load_chebyshev_cases(cases_json)
    rows: list[tuple[str, str, str]] = []
    failures = 0

    for case in cases:
        name = case["name"]
        required = case.get("requires_cmake_option")
        if required and not cmake_option_enabled(binary, required):
            rows.append((name, "SKIP", f"{required}=OFF"))
            continue
        try:
            cpu = run_variant(binary, cases_json.parent, case, scratch / f"{name}_cpu", gpu=False)
            gpu = run_variant(binary, cases_json.parent, case, scratch / f"{name}_gpu", gpu=True)
        except Exception as exc:  # noqa: BLE001 - report and continue the matrix
            rows.append((name, "ERROR", str(exc)))
            failures += 1
            continue

        diffs = {k: abs(cpu[k] - gpu[k]) for k in ("etot", "ws_r", "vmad")}
        worst = max(diffs.values())
        status = "PASS" if worst <= args.tol else "FAIL"
        if status == "FAIL":
            failures += 1
        detail = ", ".join(f"{k}={v:.3e}" for k, v in diffs.items())
        rows.append((name, status, detail))

        for label, keys in KERNEL_VARIANTS.items():
            try:
                cpu_k = run_variant(binary, cases_json.parent, case, scratch / f"{name}_cpu_{label}", gpu=False, **keys)
                gpu_k = run_variant(binary, cases_json.parent, case, scratch / f"{name}_gpu_{label}", gpu=True, **keys)
            except Exception as exc:  # noqa: BLE001 - report and continue the matrix
                rows.append((f"{name} [{label}]", "ERROR", str(exc)))
                failures += 1
                continue
            diffs_k = {k: abs(cpu_k[k] - gpu_k[k]) for k in ("etot", "ws_r", "vmad")}
            status = "PASS" if max(diffs_k.values()) <= args.tol else "FAIL"
            if status == "FAIL":
                failures += 1
            rows.append((f"{name} [{label}]", status, ", ".join(f"{k}={v:.3e}" for k, v in diffs_k.items())))

        try:
            cpu64 = run_variant(binary, cases_json.parent, case, scratch / f"{name}_cpu64", gpu=False, cheb_backend="legacy")
            gpu64 = run_variant(binary, cases_json.parent, case, scratch / f"{name}_gpu64", gpu=True, gpu_precision="fp64")
        except Exception as exc:  # noqa: BLE001 - report and continue the matrix
            rows.append((f"{name} [fp64]", "ERROR", str(exc)))
            failures += 1
            continue
        shift = abs(gpu64["etot"] - gpu["etot"])
        dev = max(abs(cpu64[k] - gpu64[k]) for k in ("etot", "ws_r", "vmad"))
        status = "PASS" if shift >= args.min_shift and dev <= args.tol64 else "FAIL"
        if status == "FAIL":
            failures += 1
        rows.append((f"{name} [fp64]", status, f"shift_vs_fp32={shift:.3e}, dev_vs_legacy={dev:.3e}"))

    for row in transport_rows(binary, scratch, args.tol_transport):
        rows.append(row)
        if row[1] != "PASS":
            failures += 1

    print(f"{'Case':<40} {'Status':<7} Detail")
    print("-" * 80)
    for name, status, detail in rows:
        print(f"{name:<40} {status:<7} {detail}")
    print("-" * 80)
    print(f"{len(rows) - failures}/{len(rows)} passed")

    if use_tmp:
        shutil.rmtree(scratch, ignore_errors=True)

    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
