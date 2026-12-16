"""Exercise the private radial matcher without linking an SCF or exposing a test API."""

import os
from pathlib import Path
import re
import shlex
import subprocess

import pytest


@pytest.fixture(scope="module")
def radial_executable(tmp_path_factory):
    work = tmp_path_factory.mktemp("radial_matching")
    here = Path(__file__).resolve().parent
    source = (here.parents[1] / "source" / "self.f90").read_text()
    # Compile the production procedures verbatim. The isolated logger preserves
    # the fatal contract of logger_mod without requiring its MPI dependencies.
    module = """
module isolated_radial
   use iso_fortran_env, only: rp => real64
   implicit none
   type :: logger
   contains
      procedure :: fatal
   end type
   type(logger) :: g_logger
contains
   subroutine fatal(this, message, file, line)
      class(logger), intent(in) :: this
      character(len=*), intent(in) :: message, file
      integer, intent(in) :: line
      write (*, *) message, file, line
      error stop 1
   end subroutine fatal
"""
    for name in ("RSEQSR", "FCTP0", "FCTP", "RSQSR1", "RSQSR2", "PHDFSR", "GINTSR"):
        block, = re.findall(
            rf"^   subroutine {name}\(.*?^   end subroutine {name}\n",
            source, flags=re.I | re.M | re.S,
        )
        module += block
    (work / "isolated.f90").write_text(module + "end module isolated_radial\n")
    exe = work / "radial"
    subprocess.run(
        shlex.split(os.environ.get("FC", "gfortran")) + [
            "-cpp", "-O2", "-ffree-line-length-none", "-fcheck=all",
            "isolated.f90", str(here / "radial_matching_driver.f90"), "-o", str(exe),
        ],
        cwd=work, check=True,
    )
    return exe


@pytest.mark.parametrize("case", ["switch", "derivatives", "outside", "wrong_nodes", "displaced_failure", "second_failure"])
def test_radial_matching(radial_executable, case):
    result = subprocess.run(
        [str(radial_executable), case], cwd=radial_executable.parent,
        text=True, capture_output=True,
    )
    output = result.stdout + result.stderr
    if case.endswith("_failure"):
        which = "first" if case == "displaced_failure" else "second"
        assert result.returncode != 0 and f"RSEQSR failed in PHDFSR ({which} displacement)" in output, output
    else:
        assert result.returncode == 0 and "PASS" in output, output
    if case not in ("switch", "derivatives"):
        assert "RSEQSR unresolved" in output, output
