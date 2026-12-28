# Periodic generalized ASA SCF

This opt-in native benchmark uses nine cubic s, p and d harmonics for each of two spin projections. The collinear scalar implementation processes two independent 9 × 9 blocks per site. Local noncollinear axes require all 18 components even without SOC. Spin–orbit coupling (SOC) couples all 18 components for magnetic and nonmagnetic inputs. Each independent site contributes six channel populations, six centered second moments and six PL values. The 18 entries per site happen to equal the spin-orbital basis size. See [Multisite charge transfer](#multisite-charge-transfer) for the two-species test.

## SCF outputs and continuation

- [Restart a T4 run](restart.md) with the mixed higher moments, spin state and window cuts from `gasa_restart.bin`.
- [Read the DOS, PDOS and orbital moments](spectra.md) generated directly at the last electronic solve. Leave `processing` and `post_processing` set to `'none'`.
- [Audit the total energy](energy.md) from the occupied band sum, radial terms and monopole electrostatics. Use `gasa_energy.dat` for iteration diagnostics and `report.out` for the converged result.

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

Adjust FFTW_LIB to the local shared library, or omit it and disable USE_GASA_FFTW. The standalone tests check cyclic convolution against direct summation, generalized Chebyshev against diagonalization for both layouts, energy-zero covariance, rejection of indefinite O and non-Hermitian H, and the radial and angular SOC contractions. Each backend prints nine expected ERROR STOP messages from two matrix checks and seven window input checks. The Python driver requires NumPy. It creates a new output directory, refuses to overwrite it and runs every solver from a fresh atomic seed. Verification only rewrites summary.csv and comparison.csv. For a smaller run use `--grid 8 --materials bccFe` in both Python commands.

## Frozen radial projections in the electronic solver

The optional `wave_a`, `wave_b` and `xyz` arguments of `gasa_solve` enable
a second Chebyshev pass for the occupied radial products in `rs` mode.
This interface is for frozen pencils. It has no namelist switch and does
not feed the SCF mixer, potential, charges or total energy.

~~~fortran
call gasa_solve('rs',n,lld,target,h,o,mu,raw,stats,nz=nz, &
                wave_a=a,wave_b=b,xyz=xyz)
~~~

Use complex regular and energy-derivative amplitude maps A and B for the
same incoming basis, spin layout and Fourier grid as H and O. All four
arrays have shape `(m,m,n*n*nz,ns)`. Rows are the output partial waves,
columns are the generalized coefficients. For the scalar pencil these
are the regular map and hbar from the pencil construction. When passing
`rot`, supply **lab-frame** maps so the solver rotates the rows once.
Supply one pair of maps per sector. Multiple quadrature maps sharing a
sector require a weighted sum of their quadratic products. Averaging
the maps before projection loses the variance.

Each row of the real array `xyz(ns*m,3)` follows the spin-orbital order
of `raw` and gives the diagonal entries of
\(A P A^\dagger, \operatorname{Re}(B P A^\dagger), B P B^\dagger\),
averaged over the grid. Here \(R=O^{-1/2}\) and
\(P=R f(RHR) R\). Sum over magnetic substates before contracting the
radial products as \(X K_{00}+2\operatorname{Re}(Y)K_{01}+Z K_{11}\).
The cross term in the array has **no factor of two**. Only the spherical
diagonal products are returned. The separate metric count remains
\(\operatorname{Tr}(OP)\), including the CCOR part of O when present.

The projected seeds are columns of \([R A^\dagger,R B^\dagger]\).
Both families use the same scaled Hamiltonian and occupation coefficients
as the filling pass. The doubling identities subtract the actual zeroth
and first seed products. The default projection streams independent
Fourier blocks of the periodic convolution and uses Parseval's identity.
Passing `xyz_fft=.true.` instead inverse-transforms groups of seeds and
applies the real-space convolution at each step. Both paths use the
ordinary real-space filling pass. Neither stores the occupied matrix
over the lattice or an energy grid of Green functions.

Run `bash tests/validation/gasa18/check.sh "$BUILD"` for the analytic
projection checks. Set `FFTW_LIB` to run the FFTW checks as well as the
direct transform. The tests exercise noncommuting H and O, nonorthogonal
seeds, scalar bulk and rotated spinor sheet layouts, gauge shifts and
invalid arguments.

## One-site input and scope

Use `pre_processing = 'bravais'`, `calctype = 'B'`, all periodic axes, one spd site, fitted strux_lib and a cubic repetition count n1 = n2 = n3. The implementation takes its unshifted, equal-weight Fourier grid from the periodic cell dimensions. It does not use the legacy reciprocal grid, smearing options or DOS integration window. Temperature is fixed at 300 K. The benchmark uses a 4 Å pair cutoff, an 8 Å screening solve, Barth–Hedin XC, lld = 200, linear beta = 0.45 and conv_thr = 5e-9. The supplied real-space inputs can be run directly from individual copies of their directories.

Set `gasa_solver` in `&self`. Keep `use_kspace = .false.` on all three generalized paths.

| Value | Electronic calculation |
|---|---|
| off | Existing code, the default |
| rs | Origin-seeded Chebyshev propagation on the periodic lattice, using Fourier convolution for the block action |
| matched | Generalized eigensolve with the same 402 Jackson occupation coefficients as rs, evaluated by Clenshaw at lld = 200 |
| k | Generalized eigensolve and ordinary 300 K Fermi–Dirac occupations |

All paths rebuild the scalar pencil and determine a chemical potential at fixed valence in every iteration. Switch on `ccor_2c` together with `ccor_strict`, `ccor_vmt_mode = 'surface_scalar'` and `strux_want_sdot` for the combined correction. The branch adds K₂ + K₃ to O₀ and the global scalar surface potential times K₂ + K₃ to H₀. With the correction disabled the generalized H₀, O₀ pencil remains. The SOC tests set nsp = 2 and add the projected B.5 radial SOC operator once per electronic solve. The scalar runs use nsp = 1.

The electronic projection uses symmetric orthogonalization. In reciprocal space, site-orbital weights are the squared moduli of O^(1/2) times each O-normalized eigenvector. The real-space operator is O^(-1/2) H O^(-1/2). It diagonalizes the overlap, uses translated Cholesky tests for the spectral bounds and propagates a site-local identity. The E and E² products use two additional moments. No band eigenvectors are used for recursion. The real-space action requires a periodic Fourier symbol, so these tests do not establish open-boundary performance or locality.

The native mixer, bulk electrostatics, radial solver, XC, potential parameters and PL update remain in the SCF loop. For each spin and l, the native ASA closure uses the population, the centroid minus the incoming Madelung shift, and the unnormalized centered variance. This is a spectral closure. Full spatial X,Y,Z, augmented interior functions, interstitial and overlap charge reconstruction are outside this benchmark. All benchmarks run on one MPI rank. Collinear magnetism is supported with and without SOC. Collinear SOC supports a common axis and excludes orbital polarization. HOH, U, BdG, magnetic constraints, fixed Fermi level and separate legacy processing are unsupported in this path. The reported internal energy uses the same spherical spectral approximation as SCF.

Element seeds are from revision ba6262e619ee3c96b702f1e0774e928130c71d2b. Whitespace at line ends was removed.

| Fixture | Starting file | Spin treatment |
|---|---|---|
| bccFe | example/k_space_scf/bccFe/Fe.nml | Spin polarized |
| fccCu | tests/scf/cases/interface/fccCu111/A.nml with symbol A changed to Cu | Forced nonmagnetic |
| fccPt, fccPtso | example/conductivity/fccPt/Pt.nml | Forced nonmagnetic, without and with SOC |

## Checks and interpretation

The solver writes gasa.dat at each iteration and report.out on exit. The header names the columns. Q0, Q2 and PL are grouped by up s,p,d then down s,p,d. Ry_offset is the incoming site shift. The eigensolver residual column is unused for rs. The maximum feedback difference is an infinity norm. The native convergence criterion for one spd site is the Euclidean norm of the difference between the 18 output and input parameters divided by nine.

The audit verifies completion, all electron counts, positive metric, Hermiticity, spin, CCOR activity and convergence. It reconstructs the linear mix from the input deck at every step and checks both final output files. At common input the rs and matched raw feedback must agree within 1e-11. At independently converged endpoints the comparison uses the stated SCF tolerance. The k differences measure finite occupation resolution on that particular grid. The 16³ Fe controls compare two reciprocal occupations only. All signed differences in the CSV are left minus right. Peak component differences are absolute. Mesh convergence requires separate tests.

## Optional fourth-order radial density

Use the existing scalar-relativistic fixtures and set the following in the existing namelists.

```fortran
&self
    gasa_solver = 'rs'
    gasa_density_order = 4
/
&control
    nsp = 1
    lld = 200
    fresh_start = .true.
/
&mix
    mixtype = 'linear'
    beta = 0.45
/
```

The default is 2. Order 4 is available to rs, matched and k with CCOR off or on. It requires spd states, linear mixing with 0 < beta ≤ 1, six occupied radial channels and full-sphere radial waves. Hyperfine and multipole wave derivative outputs are unsupported. Start from a fresh atomic seed or resume with `fresh_start = .false.` and the T4 checkpoint. The usual output namelists contain the rematched potential parameters. A checkpoint supplies the additional state for an exact continuation.

For a separate fourth-order campaign and independent replay of all mixer steps, use the same build as above.

```bash
V=tests/validation/gasa18
python3 "$V/run.py" runs4 --binary build-gasa/bin/rslmto.x --grid 8 12 --dense-fe --density-order 4
python3 "$V/run.py" runs4 --verify-only --grid 8 12 --dense-fe --density-order 4
```

The default fourth-order set omits Pt SOC. For a cost comparison run the same three scalar systems at order 2 in a separate directory. Record both wall time and the self-consistency timer divided by the number of steps. The latter includes the initial atomic rematch. Use the same compiler, thread count and processor affinity.

### What enters the radial equation

The 402 Jackson coefficients at lld = 200 are unchanged. In the real-space solver the highest Chebyshev degree increases from 403 to 405. The doubled recurrence takes one extra block application per spin. The independent reciprocal controls accumulate the same third and fourth powers directly.

For each spin and shell let q be the population, c the global occupied centroid and Cj the unnormalized central moments. At the start of a band pass the local offset is d = c − VMAD − Eν, using the linearization energy of the potential that generated the bands. The 18 native entries (q, C2, PL) keep the original mixer. Another 18 entries (d, C3, C4) are updated with the same linear weight. This interpolates the centroid offset and the centered shape separately. Before the first electronic calculation the ordinary atomic solver rematches the input. For mixing only, the legacy seed is represented by a symmetric two-point distribution with d = C3 = 0 and C4 = C2²/q.

Translate the mixed central moments once in the frame of the moving linearization energy. The contracted powers in increasing order are

```text
q
d q
C2 + d² q
C3 + 3 d C2 + d³ q
C4 + 4 d C3 + 6 d² C2 + d⁴ q
```

These five weights stay fixed inside ATOMSC. Each inner trial recomputes the radial coefficients at its own potential and EVAL. Holding an absolute band centroid fixed while subtracting trial EVAL would fold a trial energy shift into the spectral moments. The next outer electronic calculation refreshes d and all central moments. At a fixed point both energies refer to the same potential.

The kernel integrates both regular scalar-relativistic components through fourth order on a refined logarithmic mesh, including the energy-dependent angular metric. It divides the density series by its Simpson norm series before contraction. NEWRHO adds these valence profiles to the native core exactly once. It retains the normalized radial wave for FUN2. The native Poisson, XC, RACSI and POTPAR updates remain active. POTPAR still evaluates the wave derivatives it needs. No negative density clipping or order fallback is used. The atomic solver must satisfy its original density threshold. The generalized total energy remains outside this benchmark.

### Audit

The original gasa.dat format is unchanged. Order 4 additionally writes gasa4.dat with iteration, extra residual, 18 input values, 18 outgoing values and 18 mixed values. Each group has six offsets (Ry), six C3 (e Ry³) and six C4 (e Ry⁴) in the same shell and spin order as gasa.dat. Both the native and extra Euclidean residuals divided by nine must fall below conv_thr. The report records both residuals and the number of fourth-order radial passes, excluding the initial seed rematch. The Python driver checks both histories, the centered moment inequality, agreement of real-space and matched reciprocal endpoints and both output namelists.

## Multisite charge transfer

For a simple chemically ordered test, run the same executable with `b2CuPt/input.nml`, `fccCu/Cu.nml` and `fccPt/Pt.nml` in a fresh directory. The B2 preset generates the two primitive positions. This is an ideal test structure. Its cubic lattice parameter 2.99760797767940 Å preserves the sum of the two input sphere volumes. Both sites have equal spin populations by constraint. The cell has 21 valence electrons. A positive electron excess means an increase in the site's projected occupation relative to its elemental seed. These Löwdin populations in a symmetric orthogonal basis depend on the chosen basis and sphere partition.

### Reproduction

Use the CPU build above and a new directory for the run. The two commands run the validation then replay it without launching new SCF calculations. Omit `--dense` from both commands to skip the two 16³ reciprocal methods.

```bash
V=tests/validation/gasa18
python3 "$V/multisite.py" cupt --binary build-gasa/bin/rslmto.x --dense
python3 "$V/multisite.py" cupt --verify-only --dense
```

For both density orders with CCOR off and on, the driver runs rs, matched and k from the same seeds at 8³ and 12³. It exchanges Cu and Pt in the 8³ matched calculation and repeats the calculation with identical Cu sites, preserving two independent labels. A separate 8³ Fermi–Dirac test adds 0.125 Ry to the seed site potentials. The first band spectrum and chemical potential must translate together, leaving local occupations and centers unchanged. The native Madelung update then restores the self-consistent electrostatic reference.

### Magnetic B2 FeCo

Use `--magnetic` for collinear FeCo at a fixed cubic lattice parameter of 2.859 Å. The two equal spheres have radius 2.660154062556524 bohr. Fe occupies the origin and Co the body center. The neutral seeds in `b2FeCo` start with 8 and 9 valence electrons, parallel spin moments of 2.135174302 and 1 μB and zero VMAD. Co uses trial s, p, d populations (0.5, 0.5, 4) and (0.5, 0.5, 3). The atomic solver rematches the trial parameters before the first band calculation. Both sites can polarize freely. The linear mixing weight is 0.2.

```bash
python3 "$V/multisite.py" feco --magnetic --binary build-gasa/bin/rslmto.x --dense
python3 "$V/multisite.py" feco --magnetic --verify-only --dense
```

The same grid, density-order and CCOR controls apply. The equal-site test uses two Fe labels. Four additional 8³ matched runs reverse both atomic spin seeds. The audit restores the spin order before comparing moments, populations and feedback. It checks 17 electrons per FeCo cell, electron transfer from Fe to Co and the signed site moments from the spin populations. The summary uses mixed charge excess and the final electronic spin moments, as in the native report.

The spin reversal checks distinguish two inputs. The solver test in `check.sh` exchanges the spin blocks of fixed H and O and requires 1e-11 agreement through fourth order. The `flip` SCFs instead rematch both atoms independently from reversed seeds. The input matrices then differ slightly before the first electronic solution. Both the first electronic output and the final feedback for this test are checked at the SCF tolerance of 5e-9. The driver records both differences in comparison.csv. The 1e-11 common-input checks for recursion, site exchange and gauge shifts are unchanged.

If two magnetic solvers converge on different steps and miss the 5e-9 endpoint comparison despite passing the common-input check, the driver repeats both from the original seeds at a tighter 1e-9 SCF threshold. It retains the initial runs in summary.csv and records the failed comparison in refined/original.csv. The new runs appear in refined/summary.csv. The final comparison.csv uses the refined pair for that recursion test. The common-input and endpoint comparison limits stay at 1e-11 and 5e-9. The driver stops if refinement fails.

### Antiferromagnetic NiAs MnTe

Use the four independent sites in `afmMnTe` for collinear bulk MnTe without SOC or a Hubbard correction. Mn1 and Mn2 start at +4.1 and −4.1 μB along a common spin axis. Both Te sites start unpolarized. All four sites are free to polarize. No operation restores compensation during mixing. The hexagonal cell has a = 4.1501998901 Å and c/a = 1.6190304082. The sphere radii preserve the starting Mn/Te ratio and fill the cell. The seeds use the shell and radial parameters of a bulk MnTe calculation with neutral initial occupations, spin-reversed Mn and spin-averaged Te. The charge reference is 7 valence electrons per Mn and 6 per Te.

```bash
python3 "$V/mnte.py" mnte --binary build-gasa/bin/rslmto.x --dense
python3 "$V/mnte.py" mnte --verify-only --dense
```

The driver runs both radial orders with and without the two CCOR terms. It uses linear mixing with β = 0.20, lld = 200, the Jackson kernel, 300 K and the generalized periodic Madelung backend. The four-site problem has two 36 × 36 spin blocks. The retained sphere for structure constants is 5 Å with a 10 Å solve radius. The two recursion grids are 4³ and 8³. Both have independent reciprocal controls using matched polynomial occupations and ordinary Fermi–Dirac occupations. The optional dense test adds the two reciprocal controls on a 12³ grid, for 44 SCFs in total.

On 4³ the driver also exchanges the site labels and positions together, reverses both Mn spin seeds, and translates the incoming electrostatic reference by 0.125 Ry in separate tests. Each comparison undoes its transformation first. The first electronic output must agree to 1e-11 for common inputs. Independent spin rematches and final feedback use 5e-9, with the same paired refinement rule as FeCo. The occupation comparison measures a physical integration difference and has no equality gate.

The audit checks the full 26-electron population, the mixer, the fourth-order moment bound, the electrostatic potential against an independent Ewald sum, the two output files per site, and the final site and cell residuals. It requires opposite Mn spins, a compensated cell, zero Te spin and equivalent charges within each species to 5e-9. The Mn_to_Te_e column reports the mean mixed electron gain per Te. Its sign is unconstrained. The site moments use the final electronic occupations. Numerical agreement of the solvers does not establish the accuracy of the radial expansion far from its linearization energy.

### Multisite equations and limits

The periodic bulk cell must have one independent type per site in primitive order with nbas = ntot = nrec = ntype. Use strux_lib, linear mixing and vmix = 1. Choose nsp = 1 or 2 for a shared axis and nsp = 3 or 4 for local axes. The even choices include SOC. Repeated elements must have distinct type symbols for their output files. Symmetry-reduced classes, Morton ordering and distortions are outside the multisite path. The fixture uses the generalized three-dimensional Madelung backend. The one-site conventions and defaults are retained.

For N sites the scalar problem has two 9N × 9N spin blocks. Each site's STRUX row has its own neighbor order. For the bond i to j in cell T, use the phase exp(2πi k·T) after removing the internal basis displacement. Build H₀, O₀ and both CCOR terms on the full cell including intermediate sites in K₃. ATOMSC evaluates the surface potential in a local electrostatic reference. In the multisite path the coefficient multiplying K₂ + K₃ in H is the area-weighted mean of VRMAX(1) + VMAD. This restores the common energy zero for unequal spheres without changing the frozen scalar builder. The generalized recurrence uses a whole-cell seed in the origin cell and a single chemical potential fixed by the sum of the elemental valences. Dense cell blocks cost quadratic storage and cubic work in N at fixed torus size. This is a periodic reference implementation for small cells.

Project each shell from its own nine-orbital spin slice. For a forced nonmagnetic site, combine spin measures before forming central moments. Subtract only the incoming local VMAD from the occupied centroid. The band pass populates every site before the native PL update and mixer. Mixed occupations supply the excess electrons Δn. The electrostatic update is VMADᵢ = 2 Σⱼ Aⱼᵢ Δnⱼ + 2 Δnᵢ/Rᵢ in Ry. The driver checks this independently with an Ewald sum over the alternating B2 lattice and verifies the next incoming offset and both atomic output files. At second order, after the common seed rematch, the valence and displaced radial eigenvalue solves use 1e-13 Ry accuracy to limit noise in the finite-difference second derivative. The SCF threshold remains 5e-9. At fourth order each radial solve uses only its own mixed offset, C₃ and C₄.

The original convergence gate remains active. The largest site norm divided by nine must also converge for the native history and for the extra fourth-order history when enabled. Each iteration writes one row per site to gasa.dat with local spin, population, occupied band sum and shift. The last three columns give the one-based site, unmixed electron excess and site residual. The charge error and pencil checks apply to the whole cell. The optional gasa4.dat adds the site index after each site's mixed values. The report gives final mixed charge transfer and updated VMAD. The validation compares the common input to 1e-11 and the independently converged feedback to 5e-9. The k controls measure the effect of the occupation rule separately.

### Optional four-window fourth-order reconstruction

To use four windows, add the following entries to the existing `&self` block of a generalized ASA input.

```fortran
    gasa_solver = 'rs'
    gasa_density_order = 4
    gasa_density_windows = 4
```

The default window count is 1. Four windows require order 4 and either `rs` or `matched`. The latter diagonalizes the generalized pencil and evaluates each window directly on the eigenstates. The ordinary Fermi–Dirac `k` mode has no Jackson occupation to partition. Use linear mixing throughout and keep the same settings on restart. This option changes only the radial density closure. It has no additional Hamiltonian propagation and no separate chemical potentials. On continuation the checkpoint supplies the mixed window powers and all three cuts.

On the first electronic pass the cell trace determines three boundaries. A dynamic program minimizes the sum of the four unnormalized fourth central moments on the angular grid `x = -cos(j*pi/(2*lld+3))`, from −0.90 to the scaled Fermi level. Every selected interval initially carries at least 0.1% of cell occupation. Subsequent passes hold the three offsets relative to the current Fermi level in Ry. At each pass the native thermal step integrals are limited by successive boundaries, Jackson damped once and subtracted. The final cumulative vector is the original occupation. The sum over windows therefore retains all occupied tails by construction. At lld = 200 the occupation uses 402 coefficients and its four energy products use 406 traces in total.

Each window has a measure for each site, spin and shell. The moments of degrees 0 through 4 are linear sums of powers of `E − VMAD − E_nu` using the incoming site offset and basis energy. For a forced nonmagnetic site, average the two spectral measures before translating. The symmetric two-point fourth-order seed assigns each point to one bin. Mix these unnormalized powers with the same beta as QL and PL. The normalized density Taylor series uses each mixed centroid, with its offset carried along as the atomic basis rematches. Components with occupation at most 1e-12 e are combined with the largest component of the same channel before division, retaining all powers. The existing full-band feedback continues to drive PL, electrostatics and the original convergence tests. A further stop condition requires each site's Euclidean residual over the 120 window values divided by nine to be below conv_thr.

The extra `gasa_windows.dat` file contains one row per iteration and site. It starts with iteration, site, residual, three Fermi-relative cuts (Ry) and six incoming E_nu + VMAD (Ry). The three blocks of 120 entries give the old, outgoing and mixed powers in e Ryⁿ. The fastest index is degree 0–4, followed by window, shell and spin. The ordinary `gasa.dat` and `gasa4.dat` layouts are unchanged.

For the five-system matrix use a new output directory. This runs one-window real space plus four-window real space and matched diagonalization for both CCOR settings. Omit `--binary` to audit stored runs without launching new calculations. The standalone tests in `check.sh` exercise both electronic projections, energy shifts, site and spin permutations, changes in the Fermi level at fixed relative cuts, nearly empty components and invalid inputs.

```bash
ulimit -s unlimited
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
V=tests/validation/gasa18
python3 "$V/four_windows.py" runs4w --binary build-gasa/bin/rslmto.x --baseline
python3 "$V/four_windows.py" runs4w --baseline
```

The driver uses 8³ for NiAs MnTe and 12³ for B2 FeCo, bcc Fe, fcc Cu and fcc Pt. For a smaller test use `--materials bccFe --grid 8`. The driver reuses the existing charge, spin, mixer, site and electrostatic checks and verifies the window seed, every mixer update, moment translation, Hankel positivity, and matched first and last electronic solutions. The older `multiwindow/` directory contains the external frozen tests.


## Self-consistent nonmagnetic spin–orbit coupling

Use `nsp = 2` in `&control`, set `force_nonmagnetic` for every site in `&self`, and keep the default `soc_scale = 1` for physical SOC. The calculation follows a scalar-relativistic radial rematch with a projected spinor band problem at every iteration. It preserves a nonmagnetic radial potential and allows the charge to change. It does not include noncollinear magnetism or a four-component Dirac radial solver.

Each accepted radial solve supplies a fresh 2 × 2 matrix of SOC integrals for p and d, including the energy derivative of the radial wave. The local potential includes the nuclear term and shares the radial energy zero. For each atom and shell the corresponding rows of A and h multiply all cell columns. Contract these rows with the radial integrals and L·σ/2, then sum over sites. Add the result once to the doubled scalar Hamiltonian. The metric contains two copies of the scalar overlap. When enabled, CCOR enters both scalar matrices. The solver uses one 18N × 18N block, with all spin-up sites followed by all spin-down sites.

The spinor spectrum enters the common electron-count equation and the symmetric orthogonalization. Combine the two projected spectral measures before forming the nonmagnetic shell populations, centroids, higher moments and window moments. The mixed charge updates the Madelung potential and the radial Hartree and XC contributions. The new radial basis and integrals enter the next iteration. Setting `soc_scale = 0` retains the spinor layout as a control.

The native driver accepts equal periodic grid counts n × n × n or an open-z n × n × 1 layer. For a layer specify `pbc=.true.`, `b1=.true.`, `b2=.true.`, `b3=.false.`, `n1=n2` and `n3=1` in the lattice settings. Use `madelung_backend='generalized'` in `&charge`. The two in-plane lattice vectors can have different lengths. The physical z coordinates enter the atom distances and electrostatic problem. There is no z image in the electronic transform. Use an even total site count with the existing Bravais builder and check that all retained translations fit the chosen torus.

To compare independently converged real-space and matched fourth-order spinor calculations, use fresh output directories and the build environment above.

~~~bash
V=tests/validation/gasa18
python3 "$V/four_windows.py" spinor-elements --binary build-gasa/bin/rslmto.x --materials fccCuso fccPtso --grid 12
python3 "$V/four_windows.py" spinor-pair --binary build-gasa/bin/rslmto.x --materials CuPtso --grid 4
~~~

Omit the binary argument to audit stored histories. The spinor cases are opt-in. The standard tests in `check.sh` also compare a two-site SOC operator with an independent projection, permute sites, check the one-site limit and compare four-window feedback from both solvers on a two-site layer with complex spin mixing. Run both Fourier backends for the layer check. The standalone SCF driver uses the ordinary linear mixer. The separate monolayer validation uses an external safeguarded Pulay step.


## Self-consistent collinear magnetic SOC

Select `nsp = 2` and leave the magnetic sites free to polarize. The common spin axis defaults to +z. Each iteration rematches both spin-dependent radial channels. Each site's p and d shells use the four upper radial functions
`u = (P↑, ∂E P↑, P↓, ∂E P↓)`. The local approximation uses the spin mean of the total radial potential V and the spin mean of the shell linearization energy Eν, both in the same local gauge. With c = 274.074 in Ry units, form

~~~
M(r) = 1 + (mean(Eν) − mean(V(r))) / c²
Ξᵢⱼ = ∫ uᵢ(r) uⱼ(r) [2 ∂r mean(V(r)) / (c² r M(r)²)] dr .
~~~

The mixed 2 × 2 blocks transpose into each other. Their two wave–derivative elements can differ. For spin s, take the shell rows of both Aₛ and hₛ with every cell column, denoted by Xₛ₀ and Xₛ₁. For each spin pair (s,t), sum Xₛᵢ† (L·σ/2)ₛₜ Xₜⱼ times the corresponding radial integral over sites, shells and both radial indices. Build the down–down projection independently even though its angular factor is −(L·n)/2 for common axis n. The negative of the projected up–up term is valid only in the equal-channel limit.

Keep both scalar pencils, including their own overlap and optional K₂ + K₃ terms. Add the scaled SOC projection once to H. The electronic solver uses one spinor block, one chemical potential and symmetric orthogonalization with the full block-diagonal metric. Feed the two separate longitudinal measures back into the radial solver and mixer on magnetic sites. A forced nonmagnetic site still uses their average. The all-forced case retains the 2 × 2 radial path. No off-diagonal spin density is mixed. Read the signed longitudinal valence spin moments from `report.out` or `gasa.dat`. The `mom` vector in an atomic namelist can retain the common-axis direction even for a negative site moment. The collinear solver keeps the direction fixed and reports the full orbital vector at the endpoint.

Run the magnetic four-window tests in a new directory. Omit `--binary` to audit existing output. The script defaults to bcc Fe, B2 FeCo and AFM NiAs MnTe for this flag. It checks both CCOR settings, both solvers, the SOC mode and the complete mixer histories.

~~~bash
V=tests/validation/gasa18
python3 "$V/four_windows.py" magnetic-soc --magnetic-soc --binary build-gasa/bin/rslmto.x
python3 "$V/four_windows.py" magnetic-soc --magnetic-soc
~~~

Use the default grids of 12³, 12³ and 8³ for the full comparison. The fixtures use lld = 200, 300 K and fourth-order density in four windows. The matched diagonalization uses the same finite-order Jackson filters as the periodic real-space recursion. Agreement tests the solver at that resolution. Grid and resolution convergence are separate questions. The manufactured test in `check.sh` integrates the projected spinor waves directly, exercises distinct bra and ket channels, checks Hermiticity and verifies reduction to the original equal-channel projection.

### Choose a collinear axis in the atomic potentials

Set the existing Cartesian `mom` entry in each polarized site's `&par` block. For a Néel vector along y, use `mom = 0, 1, 0` for Mn1 and `mom = 0, -1, 0` for Mn2. For x use `mom = 1, 0, 0` and `mom = -1, 0, 0`. A common direction of any inclination is supported. Use `nsp = 2` for SOC and `nsp = 1` for its scalar control. The basis follows the fixed axis for the entire SCF. The usual `beta` controls the longitudinal update. The existing `magbeta` input is accepted, e.g. `magbeta(1:4) = 4*0.0`, but the collinear driver never mixes directions. Changing it cannot relax the spin orientation.

The first unforced site with an initial net spin above 1e−8 μB in magnitude defines the reference axis. All other polarized sites must have parallel or antiparallel markers within 1e−8 in unit-vector norm. Unpolarized sites inherit the axis and can acquire a signed longitudinal spin. A forced nonmagnetic site retains its usual constraint. Supply a spin-split seed to start a magnetic calculation. A direction alone does not impose an exchange splitting.

- If all polarized sites use the same marker, their signed PL and QL channels are preserved. This includes legacy inputs with omitted `mom` and reversed channels on the second Mn.
- If antiparallel markers are present, the signed seeds are aligned with those directions once before the first radial rematch. A local majority-first seed and an already reversed seed then give the same AFM initialization. The SCF can change magnitudes and signs within the common frame.
- Saved potential files use the **same reference axis** for the unconstrained sites. The signs are carried by their two ordered radial channels. To rotate such files together, set the same new `mom` on every polarized site, including any induced moments. Retain the channel order. Use `fresh_start = .true.` for a new direction. A T4 continuation restores the saved direction and mixed higher moments.

The rotated spin basis changes only the angular factors in the projected SOC. The lattice and orbitals stay fixed. In the common frame H, O, CCOR and the radial reconstruction all use the same channel ordering. The spin-independent limit is invariant under a common rotation.

`gasa.dat` column 3 is the signed longitudinal population difference. `gasa_spin.dat` contains one row per iteration and site with columns `iteration, site, longitudinal, Mx, My, Mz` in μB. The last three components are in laboratory coordinates. They are computed from the occupied Löwdin valence spin density before any forced-site averaging. `report.out` includes the axis and the vector sum. The transverse components are diagnostics. The collinear path holds the spin axis fixed. Onsite angular momentum is available with SOC. It excludes itinerant orbital magnetization.

To check the interface, run the following in a fresh output directory.

~~~bash
python3 tests/validation/gasa18/axes.py axis-checks --binary build-gasa/bin/rslmto.x
~~~

The short tests cover the default limit, both AFM input conventions, a non-unit marker, domain reversal, a tilted single-site axis, rejection of incompatible directions, the scalar limit, both CCOR settings and real-space versus matched spin projections. Use `check.sh` for the spinor rotation and complex coherence unit tests.

## Noncollinear periodic G-ASA

Keep the bulk settings above and use the existing per-site `mom` in each potential file. Choose `nsp = 3` without SOC or `nsp = 4` with projected SOC. The periodic noncollinear representation and default `relaxed_reference` density policy apply. This path does not implement constraining fields, spin spirals or orbital polarization. No new namelist is needed.

For a six-Mn, two-Sn cell with the Mn types first, the following entries hold the first two directions and relax the others. Merge the entries into the corresponding groups of a complete bulk input.

~~~fortran
&control
    nsp = 4
    fresh_start = .true.
/
&mix
    mixtype = 'linear'
    beta = 0.115
    magbeta(1:8) = 2*0.0, 6*1.0
/
~~~

- Set `magbeta(1:8) = 8*0.0` to hold all eight directions. Each `magbeta` lies in [0,1] and defaults to 1. Setting one array entry only affects that site. A zero entry still allows charge and longitudinal spin feedback.
- Local spin channels remain signed relative to the supplied unit vector. Use majority-first PL and QL on each Mn when its marker represents the desired physical polarization. A negative longitudinal seed places its spin opposite the marker. When reusing a common-axis AFM pair, keep its signed channels and shared markers together, or exchange the two channels on the negative site when reversing its marker. Local mode never infers a second sign reversal.
- Both noncollinear modes assemble H and O in a common laboratory spin basis. The first 9N rows correspond to spin up and the last 9N to spin down. Interleave those sectors site by site when comparing to HoH blocks. For each radial factor f use (f₊ + f₋) I / 2 + (f₊ − f₋) **n**ᵢ·**σ** / 2, with the incoming unit marker **n**ᵢ. S and its derivative stay spin scalar. Include both endpoint widths in the CCOR products. Project the radial amplitude rows onto the local spin pair when forming the full SOC integral. Its external indices stay in laboratory coordinates.
- For each shell, energy power and window, retain the diagonal populations and complex upper coherence of the incoming local spin pair. Matched uses the Löwdin eigenvector rows. Real-space recursion uses the existing 18 columns per site, including the two spinors for each real harmonic. The original incoming frame still defines the initial norm for spectral enclosure.
- Sum the occupied blocks to measure the spin **m** in the laboratory. For a resolved moment choose **t** = sign(**n** · **m**) **m** / |**m**| with a positive sign at zero, then normalize the existing magnetic mix of **n** and **t**. A negative longitudinal moment stays in the minus channel. For |**m**| ≤ max(10⁻¹², min(10⁻¹¹, 0.1 conv_thr)) μB the input marker stays fixed. The raw spin is retained. This avoids rotating a degenerate sphere in response to noise in the population difference. The old 10⁻¹² floor remains the lower bound. Use a convergence tolerance above this lower bound.
- Express the mixed unit marker **e** in the incoming spin frame. The HoH spin-density projection gives (Tr ρ ± **e** · Tr(ρ **σ**)) / 2 in that frame. Apply it separately to every power before centering or translating energy origins. The ordinary three-order object handles Q₀, the centroid and Q₂. Higher and window moments use its linear projector. The four-window seed still uses the original QL. Linear mixing, charge, VMAD, PL, radial rematching and all convergence tests remain in the standard driver.
- `gasa_axes.dat` reports iteration, site, incoming and mixed unit axes, magbeta, transverse residual and forced-site flag. The free-site residual is measured on the input axis before alignment. A forced nonmagnetic site has equal radial feedback channels, a +z marker and zero transverse feedback. Its raw spin can remain finite.
- `gasa_spin.dat` contains the raw incoming-axis projection and laboratory xyz components before constraints. Sum the last three columns for the cell vector. In `gasa.dat` the third column is the outgoing radial population difference on the mixed axis after constraints. These two projections need only agree for unchanged axes on free sites. The saved atomic markers are the mixed axes. Order four always starts a fresh higher-moment history.

### Onsite orbital diagnostic

At the end of a collinear SOC or noncollinear run, `gasa_orbital.dat` records the final electronic iteration, site, Lx, Ly and Lz in units of ℏ. Verify `Converged = T` in `report.out` before interpreting an endpoint as self-consistent. The last input H and O, chemical potential and scale are retained to make the spin and orbital traces refer to the same electronic state. This includes a diagnostic endpoint on exhaustion of the iteration budget.

The RS path reconstructs the full origin block of the occupied density D using the undoubled Chebyshev recursion with the very same coefficients. The matched path uses the independent generalized eigenvectors and scalar Clenshaw occupations. The direct k control uses Fermi–Dirac occupations. The site charge and laboratory spin provide trace checks. The orbital vector uses the native real cubic operators and +Tr(L D) summed over spin as in HoH. The electron orbital magnetic moment in μB would have the opposite sign. This is a local Löwdin projection, with no alignment to spin, orbital-polarization feedback or itinerant orbital term. The two atomic output sets store `lmom`, and `report.out` includes the sum. The extra pass happens once per run.

The analytic `test_onsite.f90` control includes six distinct spin directions across the shells of two sites, T2 and T4, all four windows, the density-matrix trace, and an occupied pₓ + i pᵧ pair with known positive Lz. Run `check.sh` with FFTW_LIB set to exercise both convolution options.

Run the two-site checks with a fresh destination.

~~~bash
python3 tests/validation/gasa18/noncollinear.py nc-checks --binary build-gasa/bin/rslmto.x
~~~

These tests cover the parallel and antiparallel limits, global scalar rotations, zero SOC, time reversal, real-space recursion, axis mixing, forced nonmagnetic feedback, saved markers and invalid mixing factors with CCOR off and on. The Fortran tests in `check.sh` compare local spin links and SOC against a laboratory-frame transformation and verify all projected window powers in both solvers.

## Full-volume MnF₂ with interstitial spheres

The `afmMnF2` fixture uses a 4³ rutile mesh, fixed ±x Mn axes, projected SOC, lld = 200 and 42 electrons per cell. Its eight equivalent interstitial sites have zero nuclear charge, core and nominal valence. Their spd basis and electrostatic updates remain active. The atomic feedback on those sites is constrained to equal spin channels. Initial populations of 0.1 electron per interstitial and 6.8 per F keep the cell neutral. The four-window initialization requires every spin and shell seed to have Q₀ ≥ 10⁻⁵ and Q₂ ≥ 0. The full-volume sum is a nominal volume constraint. It does not ensure pointwise coverage.

At zero nuclear charge the fourth-order solver integrates the regular large and small components divided by r^(ℓ+1) and r^ℓ respectively. The normalization restores their relative radial power and includes the angular metric. Tests check the free solutions at threshold and at finite positive and negative energies. For both density orders G-ASA checks the final atomic density residual at each site before accepting an update. A rebound after the penultimate trial may consume the remaining original iteration budget. The threshold is unchanged.

Run the four matched trajectories or check the first real-space update with the same inputs. Each command requires a fresh output directory. Omit `--first-only` for full real-space iteration. The matched solver evaluates the same finite Jackson filter by diagonalization. The solver option selects the electronic step independently of density order.

~~~bash
ulimit -s unlimited
python3 tests/validation/gasa18/mnf2.py mnf2-scf --binary build-gasa/bin/rslmto.x
python3 tests/validation/gasa18/mnf2.py mnf2-rs --binary build-gasa/bin/rslmto.x --solver rs --first-only
~~~

Order two uses a single window. Order four uses four windows. The driver checks the site history, electron and charge sums, metric positivity and AFM spin pair. Full runs also require the SCF flag and all active residuals below 5 × 10⁻⁹. The fixture demonstrates one admissible partition for this crystal. Sphere radii and positions are explicit inputs.
