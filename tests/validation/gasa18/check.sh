#!/usr/bin/env bash
# GNU Fortran / OpenBLAS. Set FFTW_LIB for the optional second backend.
set -euo pipefail
V=$(cd "$(dirname "$0")" && pwd)
SRC=$(cd "$V/../../.." && pwd)
B=$(cd "${1:?pass the build directory}" && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cd "$tmp"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
ulimit -s unlimited
fc=${FC:-gfortran}
opts=(-cpp -O1 -fcheck=all,no-array-temps -ffree-line-length-none -I"$B/modules")
flags=()
for m in plain fftw; do
  if [[ $m == fftw ]]; then
    [[ -n ${FFTW_LIB:-} ]] || break
    flags=(-DUSE_GASA_FFTW "$FFTW_LIB")
  fi
  echo "$m"
  "$fc" "${opts[@]}" "$SRC/source/gasa_convolution.f90" "$V/test_convolution.f90" "${flags[@]}" -lopenblas -o convolution
  ./convolution
  "$fc" "${opts[@]}" "$SRC/source/gasa_convolution.f90" "$SRC/source/gasa_solver.f90" "$V/test_solver.f90" "${flags[@]}" -lopenblas -o solver
  ./solver
  if ./solver bad_metric >metric.log 2>&1; then exit 2; fi
  grep 'GASA invalid overlap' metric.log
  if ./solver bad_h >hermit.log 2>&1; then exit 2; fi
  grep 'GASA non-Hermitian' hermit.log
  "$fc" "${opts[@]}" "$SRC/source/gasa_convolution.f90" "$SRC/source/gasa_solver.f90" "$V/test_projected.f90" "${flags[@]}" -lopenblas -o projected
  ./projected
  for arg in missing_xyz missing_a missing_b missing_maps bad_wave bad_xyz bad_mode; do
    if ./projected "$arg" >reject.log 2>&1; then exit 2; fi
    case "$arg" in
      missing_*) grep 'GASA incomplete radial projection' reject.log ;;
      bad_*) grep 'GASA invalid radial projection' reject.log ;;
    esac
  done
  "$fc" "${opts[@]}" "$SRC/source/gasa_convolution.f90" "$SRC/source/gasa_solver.f90" "$SRC/source/gasa_density.f90" \
    "$V/test_windows.f90" "${flags[@]}" -lopenblas -o windows
  ./windows
  "$fc" "${opts[@]}" "$SRC/source/gasa_convolution.f90" "$SRC/source/gasa_solver.f90" "$V/test_onsite.f90" \
    "$B/source/librslmto.a" "$B/source/include_codes/abspinlib/libabspinlib.a" \
    "$B/source/include_codes/strux_lib/libstrux_lib.a" -lopenblas -fopenmp -ldl "${flags[@]}" -o onsite
  ./onsite
  for arg in bad_k no_higher no_cuts bad_cuts short_grid bad_rot bad_rows; do
    if ./windows "$arg" >reject.log 2>&1; then exit 2; fi
    case "$arg" in
      bad_k|no_higher) grep 'GASA windows require rs or matched fourth order' reject.log ;;
      no_cuts) grep 'GASA needs windows and cuts together' reject.log ;;
      bad_cuts) grep 'GASA invalid window boundaries' reject.log ;;
      bad_rot) grep 'GASA nonunitary spin projectors' reject.log ;;
      bad_rows) grep 'GASA inconsistent spin row dimensions' reject.log ;;
      short_grid) grep 'GASA insufficient occupied windows' reject.log ;;
    esac
  done
done
"$fc" "${opts[@]}" "$V/test_gasa_soc.f90" "$B/source/librslmto.a" \
  "$B/source/include_codes/abspinlib/libabspinlib.a" "$B/source/include_codes/strux_lib/libstrux_lib.a" \
  -lopenblas -fopenmp -ldl "${flags[@]}" -o soc
./soc
"$fc" "${opts[@]}" "$SRC/source/gasa_density.f90" "$V/test_density.f90" -o density
./density
