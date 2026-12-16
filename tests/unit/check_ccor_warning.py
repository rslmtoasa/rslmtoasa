"""Catch missing, repeated or spurious reduced-dimensional CCOR warnings."""

from pathlib import Path
import subprocess
import sys
import tempfile


def main() -> None:
    exe = Path(sys.argv[1]).resolve()
    # Same 1x1x1 replica throughout. In 'open' the axis flags are all true
    # but global PBC is off. Each active case builds the operator twice.
    for mode in ("off", "periodic", "open", "wire", "standard", "taper"):
        with tempfile.TemporaryDirectory() as work:
            run = subprocess.run([exe, mode], cwd=work, text=True,
                                 stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        expected = 0 if mode in ("off", "periodic") else 1
        count = run.stdout.count("Reduced-dimensional CCOR is experimental")
        if run.returncode or count != expected:
            raise SystemExit(f"{mode}: exit {run.returncode}, {count} warnings, "
                             f"expected {expected}\n{run.stdout}")


if __name__ == "__main__":
    main()
