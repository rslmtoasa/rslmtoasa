# Frozen multi-window G-ASA density

These external diagnostics exercise a prospective radial density reconstruction on the existing scalar-relativistic, collinear spd traces at lld = 200. They make no change to the native solver, charge mixer, energy parameters, overlap, CCOR or build configuration. The calculation is a postprocessing pass on frozen data. It cannot test the new SCF fixed point.

## Method

For each common cell boundary, integrate the 300 K thermal occupation up to that boundary. Apply the existing Jackson kernel once, then subtract adjacent cumulative coefficients. The last cumulative vector is the original occupation itself. All windows together recover the original occupation, including its tails.

Use the undamped recursion traces with the filtered coefficients. For local energy E minus the incoming site shift, each window gets a separate centroid for every site, spin and shell. Multiply each filter polynomial by powers about that centroid before contraction. Taylor-expand the unit-normalized radial density at the same centroid and contract it with these unnormalized moments through order two or four. The single-window control uses the captured linearization energies. The second-order control uses a Taylor series of the normalized density. It is distinct from the legacy wave-function approximation and from any mixed density.

The occupation uses 402 coefficients. Multiplication through fourth order uses degrees 0 through 405, regardless of the number of windows. Fixed-edge second-order contractions need 404 traces. Selecting the edges by fourth moments still needs 406. The independent Taylor kernel is compiled in a temporary directory by deriv/powers.py and is never linked to RS-LMTO-ASA.

The moment4 policy selects **four windows** by dynamic programming on the cell trace. It minimizes the sum of the unnormalized central fourth moments about the cell centroid of each interval, using the actual soft weights. This measures energy spread. It is independent of the reference density and does not optimize the potential error. Interior candidates are −cos(jπ/403) between −0.9 and the scaled Fermi level. Each interval requires at least 0.1% of occupied cell mass. The outer windows extend to both spectral limits. The trace scale in these archives satisfies |x| ≤ 0.85.

A shell and spin with weight at or below 1e-12 raises an error. No tested physical channel reached that guard. A production version would need a tested rule to merge or bypass empty channels without discarding charge.

## Standalone tests

Use Python 3.11 or later with NumPy and SciPy, assertions enabled. From this directory run

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 test_filters.py
python3 test_selection.py
```

The tests use noncommuting generalized Hamiltonian and overlap matrices with two independent sites and two spin blocks. They check measured recurrence against direct projections, thermal quadrature, moment translation, reversals, common energy shifts, invalid inputs and exhaustive coarse-grid partition selection on connected and separated spectra. No private archive is required.

## Material replay

The separate GASA_multiwindow_replay.zip supplies materials, the reference densities, per-window results, frozen potential tests and trajectory controls. Extract it into a writable directory. Run the following in the extracted directory containing filters.py. Alternatively place its materials directory beside this file. A C11 compiler is required for the radial solver.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 validation.py --output repeat --jobs 4
python3 audit.py --output repeat --jobs 4
python3 sensitivity.py --output repeat --jobs 4
```

The archive uses 30 site and state records with measured real-space traces for MnTe, FeCo, Fe, Cu and Pt, plus 10 supplemental matched spectral controls for CuPt and Fe, Cu and Pt. Each system has both CCOR settings. The archive labels matched controls separately. See each materials subdirectory for original revisions, mesh, projection conventions, local potential provenance and reconstruction checks.

The main L1 error in electrons per site first sums the shells of the trial minus reference at each radius and spin, then integrates the absolute difference and sums the spins. Profiles include the radial volume factor. The independent reference solves the regular scalar-relativistic equation at the occupied spectral energies on the identical potential. Only audit.py uses band arrays for direct moment and sharp-bin comparisons. The boundary and moment path in filters.py has no band or reference input.

On the 40 records the four-window fourth-order error was smaller than the fixed fourth-order error by at least 52 times. Its largest error was 5.16e-5 electrons per site. The largest cell charge residual across all policies was 2.15e-13 electrons. The measured subset alone also passed with the same minimum improvement and worst error. These observations are specific to the captured states. They are not universal tolerances.
