# Periodic one-site generalized ASA SCF

This opt-in native benchmark uses nine cubic s, p and d harmonics for each of two spin projections. The collinear implementation processes two independent 9 × 9 blocks. The nonmagnetic spin–orbit case couples all 18 components. The SCF state consists of six channel populations, six centered second moments and six PL values. Its length happens to equal the basis size.

## Reproduction

The CPU reference uses GNU Fortran, CMake, Ninja, OpenBLAS, one process, one thread and double precision. FFTW3 is optional. The fallback uses separable direct Fourier transforms with BLAS. From the project root run

```bash
cmake -S . -B build-gasa -G Ninja -DENABLE_SPGLIB=OFF -DENABLE_MPI=OFF \
  -DENABLE_OPENMP=ON -DBLA_VENDOR=OpenBLAS -DBUILD_TESTING=OFF \
  -DCMAKE_BUILD_TYPE=Release -DENABLE_MARCH_NATIVE=ON \
  -DCMAKE_Fortran_FLAGS_RELEASE="-O1 -fbacktrace -g0" -DUSE_GASA_FFTW=ON
cmake --build build-gasa -j 2
ulimit -s unlimited
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
V=tests/validation/gasa18
FFTW_LIB=/usr/lib/x86_64-linux-gnu/libfftw3.so.3 bash "$V/check.sh" build-gasa
python3 "$V/run.py" runs --binary build-gasa/bin/rslmto.x --grid 8 12 --dense-fe
python3 "$V/run.py" runs --verify-only --grid 8 12 --dense-fe
```

Adjust FFTW_LIB to the local shared library, or omit it and disable USE_GASA_FFTW. The standalone tests check cyclic convolution against direct summation, generalized Chebyshev against diagonalization for both layouts, energy-zero covariance, rejection of indefinite O and non-Hermitian H, and the radial and angular SOC contractions. Two expected ERROR STOP messages appear per backend. The Python driver requires NumPy. It creates a new output directory, refuses to overwrite it and runs every solver from a fresh atomic seed. Verification only rewrites summary.csv and comparison.csv. For a smaller run use `--grid 8 --materials bccFe` in both Python commands.

## Input and scope

Use `pre_processing = 'bravais'`, `calctype = 'B'`, all periodic axes, one spd site, fitted strux_lib and a cubic repetition count n1 = n2 = n3. The implementation takes its unshifted, equal-weight Fourier grid from the periodic cell dimensions. It does not use the legacy reciprocal grid, smearing options or DOS integration window. Temperature is fixed at 300 K. The benchmark uses a 4 Å pair cutoff, an 8 Å screening solve, Barth–Hedin XC, lld = 200, linear beta = 0.45 and conv_thr = 5e-9. The supplied real-space inputs can be run directly from individual copies of their directories.

Set `gasa_solver` in `&self`. Keep `use_kspace = .false.` on all three generalized paths.

| Value | Electronic calculation |
|---|---|
| off | Existing code, the default |
| rs | Origin-seeded Chebyshev propagation on the periodic lattice, using Fourier convolution for the block action |
| matched | Generalized eigensolve with the same 402 Jackson occupation coefficients as rs, evaluated by Clenshaw at lld = 200 |
| k | Generalized eigensolve and ordinary 300 K Fermi–Dirac occupations |

All paths rebuild the scalar pencil and determine a chemical potential at fixed valence in every iteration. Switch on `ccor_2c` together with `ccor_strict`, `ccor_vmt_mode = 'surface_scalar'` and `strux_want_sdot` for the combined correction. The branch adds K₂ + K₃ to O₀ and the global scalar surface potential times K₂ + K₃ to H₀. With the correction disabled the generalized H₀, O₀ pencil remains. The Pt SOC test sets nsp = 2 and adds the projected B.5 radial SOC operator once. The other runs use nsp = 1.

The electronic projection uses symmetric orthogonalization. In reciprocal space, site-orbital weights are the squared moduli of O^(1/2) times each O-normalized eigenvector. The real-space operator is O^(-1/2) H O^(-1/2). It diagonalizes the overlap, uses translated Cholesky tests for the spectral bounds and propagates a site-local identity. The E and E² products use two additional moments. No band eigenvectors are used for recursion. The real-space action requires a periodic Fourier symbol, so these tests do not establish open-boundary performance or locality.

The native mixer, bulk electrostatics, radial solver, XC, potential parameters and PL update remain in the SCF loop. For each spin and l, the native ASA closure uses the population, the centroid minus the incoming Madelung shift, and the unnormalized centered variance. This is a spectral closure. Full spatial X,Y,Z, augmented interior functions, interstitial and overlap charge reconstruction are outside this benchmark. Only one-site calculations on one MPI rank are supported. Collinear magnetism is allowed without SOC. SOC requires a forced nonmagnetic site. No HOH, U, BdG, magnetic constraints, fixed Fermi level or legacy DOS postprocessing are supported. Occupied band sums are diagnostics only. No generalized total energy is supplied.

Element seeds are from revision ba6262e619ee3c96b702f1e0774e928130c71d2b. Whitespace at line ends was removed.

| Fixture | Starting file | Spin treatment |
|---|---|---|
| bccFe | example/k_space_scf/bccFe/Fe.nml | Spin polarized |
| fccCu | tests/scf/cases/interface/fccCu111/A.nml with symbol A changed to Cu | Forced nonmagnetic |
| fccPt, fccPtso | example/conductivity/fccPt/Pt.nml | Forced nonmagnetic, without and with SOC |

## Checks and interpretation

The solver writes gasa.dat at each iteration and report.out on exit. The header names the columns. Q0, Q2 and PL are grouped by up s,p,d then down s,p,d. Ry_offset is the incoming site shift. The eigensolver residual column is unused for rs. The maximum feedback difference is an infinity norm. The native convergence criterion for one spd site is the Euclidean norm of the difference between the 18 output and input parameters divided by nine.

The audit verifies completion, all electron counts, positive metric, Hermiticity, spin, CCOR activity and convergence. It reconstructs the linear mix from the input deck at every step and checks both final output files. At common input the rs and matched raw feedback must agree within 1e-11. At independently converged endpoints the comparison uses the stated SCF tolerance. The k differences measure finite occupation resolution on that particular grid. The 16³ Fe controls compare two reciprocal occupations only. All signed differences in the CSV are left minus right. Peak component differences are absolute. Mesh convergence requires separate tests.
