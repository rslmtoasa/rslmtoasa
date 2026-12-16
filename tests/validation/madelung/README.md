# Real-space Madelung benchmarks

Run outside CI, from a new private working directory. Set REPO to the
checkout, BASE to the original executable and FEATURE to the new binary
built with the same configuration. Set REF to reference_benchmarks
from the supplied package. GNU time must be on PATH. No diagnostic patch
or override file is read. The input decks and genuine potentials come from
the two original archives. Extract only the individual system folders.

```bash
mkdir archive
unzip -q "$REF/Fe_dimer_madelung_benchmark.zip" 'Fe*_3d_lorentz/*' -d archive
unzip -q "$REF/rs_madelung_scf_test.zip" 'Pt*_3d/*' -d archive
driver="$REPO/tests/validation/madelung/scf.py"
for system in FeFe FeCo PtCu Pt2 Pt4; do
    python "$driver" "$BASE" "$system" baseline
    for mode in omitted legacy generalized; do
        python "$driver" "$FEATURE" "$system" "$mode"
    done
done
for mode in legacy generalized; do
    python "$driver" "$FEATURE" PtCu "$mode" --tight
    python "$driver" "$FEATURE" FeCo "$mode" --mode frozen
    for depth in 21 50 100 200; do
        python "$driver" "$FEATURE" PtCu "$mode" --mode frozen --lld "$depth"
    done
done
```

The default runs directory must not contain the target case already.
Use --output with a fresh name for repetitions. A frozen run requires a
converged case with the same backend in its output tree. It uses
dos_frozen, not a new SCF solution. The historical FeFe inputs use a
shared element symbol, so only one distinct site output survives. Do
not infer two independent Fe potentials from that file.

Each directory has initial hashes, pristine input, log, elapsed time and
peak RSS. History files are best-effort snapshots. Count iterations and
compare against the printed charge and mixed potential before using
them. Require a native convergence message and check the final unmixed
potential residual independently. A process exit of zero alone is
insufficient. The original Pt bilayer and four-layer settings can
oscillate or trigger a neutrality failure. Retain those logs. Do not
force a charged periodic iteration through the guard.

For resource planning, single-thread GNU runs with OpenBLAS used about
0.82 GiB peak RSS for the archived dimers and Pt/Cu. Representative
elapsed times under shared load were 61–87 s for FeCo, 81 s for the 2D
Pt/Cu case and 295 s for the legacy Pt four-layer case. Allow substantial
headroom for concurrent jobs, larger clusters and deeper recursion.

The optional independent_theta.py uses mpmath. The separate
../generalized_madelung_reference.py uses NumPy and SciPy for direct
extrapolation and screened 3D reference values. None are runtime
dependencies of the solver.
