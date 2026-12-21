# Known issues

Bugs found during other work and recorded here rather than fixed in place (see "Scope
discipline" in `CLAUDE.md`). This file keeps open items only. Each entry is a candidate
for a future bug-fix task and separates what was verified from what is suspected.
Entries that were fixed, resolved or superseded were dropped; they are recoverable from
the archive tags `archive/fable_v4b-2026-11-05`, `archive/fable_v4b_u-2026-11-05`,
`archive/fable_v4b_gbt-2026-11-05` and `archive/main-2026-11-05`. Campaign evidence for
fixed-U LDA+U is summarised in `docs/validation/fixed_ldau/VALIDATION_SUMMARY.md`.
Issues in the linear-response code removed in Stage 0b (`lr-campaign-archive-2026-10`)
are not tracked here; see `docs/DECISIONS.md`.

## Reference and tolerance questions

### The n = z spinor kernel and the S4 z-block loop differ by one rounding step on some builds — 2026-11-05
- **Verified:** sub-case `spinor_frame_kernel` (`test_hubbard_spinor_moments.f90`, check "(f) n = z vs the S4 z-block loop") gave 2.2e-16 against a bitwise
  tolerance of 0 on x86_64 Linux, gfortran 13, OpenBLAS, `-DENABLE_MARCH_NATIVE=ON`, and 0.0 with `-DENABLE_MARCH_NATIVE=OFF`. The result was the same on the
  unmodified `fable_v4c` (`9a87c09`) as test `UnitHubbardSpinorMoments`.
- **Verified (2026-11-17, GitHub Actions `ubuntu-latest`, GNU Fortran 15.2.0, `-DENABLE_MARCH_NATIVE=OFF`, MPI ON):** 8.9e-16 against 0; the largest deviation among the
  other checks of the sub-case is 8.9e-15 (`(f) global covariance`) against 1e-13.
- **Owner decision, 2026-11-17:** the tolerance of this check is 1e-14, the level of its sibling checks, and the label no longer says bitwise.
- **Suspected, not diagnosed:** fused multiply-add contraction in `correct_d_shell_moments_spinor` and the S4 z-block loop. That does not fit the CI build, because
  `-DENABLE_MARCH_NATIVE=OFF` generates generic x86-64 code without FMA instructions; BLAS kernels selected at run time are another candidate. Neither was tested.

### LDA+U stored-reference rows: tolerances were set on the developer platform — 2026-11-05
- **Verified (x86_64 Linux, gfortran 13, OpenBLAS, 4 steps, single thread):** `imp_rs_soc0` (RS-host impurity, nsp=2 with SOC = 0 against nsp=1) differs by
  1.0e-6 in the 4-step signature against the tolerance 1e-7 (iteration 1: 0.0 native, 1.6e-8 CI configuration against 1e-9); the KS-host row
  `imp_ks_soc0` gives 1.7e-7 (native) and 5.1e-8 (CI configuration). `LdaURefRsImpurityNsp2` is therefore tier `validation`. The surface row
  `surf_soc0` agrees to 0.0.
- **Verified:** the committed SOC-on snapshot (developer platform) is matched to 6e-10 (KS) and 2e-6 (RS `rs_soc_u2`) against the tolerance 1e-10, so
  `ks_soc_u2_x` has a `linux-x86_64` variant (`tests/ldau/references/ks_soc_u2_x.linux-x86_64.json`, written from the CI configuration with a recorded reason).
- **Verified:** the stored references (`tests/ldau/references/`) are bound to the CI configuration (`-DENABLE_MARCH_NATIVE=OFF`; reference build `90f57c3` built the
  same way). A `-march=native` build on this FMA CPU deviates from them: `noU_rs` 1.2e-6, `U_rs` 7.6e-9, `ks_soc_u2_x` 6.0e-10, against a tolerance of 1e-10;
  `surf_soc0` agrees to 0.0. With the CI configuration the candidate matches the reference build to 0.0 on the no-U, `U_rs`, `U_imp` and `U_ks` rows.
- **Measured 2026-11-16 (cloud container, gfortran 13.3, `-mtune=generic`, MPI ON):** `LdaURefKsBulkNsp2SocUTilted` (`ks_soc_u2_x`, using the
  `linux-x86_64` variant) fails with max |delta| 6.71e-10 against 1e-10, identically at `origin/main_rc` (8d68cafb) and on `cleanup/rc-final`.
- **Not diagnosed:** whether the 1e-6 impurity difference is only the documented local-mode transient amplification (see "RS +U transient") or a platform
  effect of the BLAS used. Owner decision needed: platform tolerance, or a different row.

### Two-rank example output interleaves in `testrun.log` and breaks log-regex assertions — 2026-11-17
- **Verified (one run, GitHub Actions `macos-15` arm64, Homebrew Open MPI):** `Example_k_space_scf_diamondSi_sp_tetrahedron_mpi` (2 ranks) fails in 1.49 s with
  `log assertion pattern did not match testrun.log: k-space energy cross-checks:.*?DOS N=...`. The binary finished (`Calculation finished`, DOS N = 8.00001464,
  deltaN = 1.4644E-05). In `testrun.log` the rank-0 record `k-space energy cross-checks: ... total-DOS EBAND= -4.10448330` is cut by a line from the other rank
  (`calculate_band_moments: Using canonical/fixed Fermi level`) and continues on the next line. The regex is applied by `re.search` without `DOTALL`
  (`tests/run_test.py`), so it cannot match across the break; it does match once the other rank's line is removed.
- **Verified:** `tests/run_binary.sh` sends stdout and stderr of all ranks to one file; `root_info` prints on rank 0 only, other `g_logger%info` calls print on every rank
  (many lines appear twice in the log).
- **Suspected, not diagnosed:** `mpirun` forwards rank output in chunks that do not end on line boundaries. The same case passed on `ubuntu-latest`, so the failure is
  probably timing dependent; one observation only.
- **Not changed.** Owner decision needed: per-rank output files with `testrun.log` taken from rank 0, or a different capture; the assertion regex is not loosened.

### Long examples time out under `ctest -j4` — 2026-10-03
- **Observed:** `Example_orbital_modern_bccFe` (about 480 s serial), `Example_exchange_bccFe_hoh` and `Example_exchange_conductivity_fccPt_hoh` hit
  their 600-900 s limits under `ctest -j4`; serially they finish within the limits. Not investigated. **2026-11-16:** the named `_hoh` tests are no longer registered (`ctest -N`); the underlying behaviour was not re-checked.

### Example-suite etot tolerance is 5.8e-4 to 0.37 Ry — 2026-10-04
- **Verified:** `_check_value` in `tests/run_test.py` fails a value only when both `abs_tol` and `rel_tol` are exceeded, so for etot of order 1e3 Ry
  the effective tolerance is `rel_tol * max(abs(ref), 1)`. Of 50 example cases in `tests/scf/cases.json` and `tests/postproc/cases.json`, 34 compare
  etot and all 34 are looser than 1e-5 Ry (diamond Si 5.8e-4, Fe cases 2.5e-3 to 2.5e-2, `Pt2MnGa` 0.37).
- **Consequence:** etot shifts of 5.8e-6 to 1.9e-5 Ry, which the `Regression_*` matrix detects (absolute 1e-6), are invisible to every example case. A
  reference shifted by +2e-6 passes.
- **Proposal, not done:** per-quantity absolute etot tolerances chosen from measured run-to-run and platform spread (or compare with "or" instead of
  "and"). The `Regression_*` and Triad tests use their own rules and are not affected.

### Triad J_ij and the recursion noise floor — 2026-10-04
- **Verified:** the recursion-route J_ij of the Triad deck (bcc Fe) reproduces only to about 5e-8 relative: a `lattice%alat` perturbation of 1e-12
  gives |dJ/J| = 5.1e-8 (J[1_335]), `-O0` against default differs by 5.0e-8 and 2.3e-8; lehmann and dyson agree at 1e-15. It does not scale with the
  perturbation, so it is rounding noise. Its source in the recursion is not diagnosed. A check on recursion J tighter than about 1e-6 relative would
  be below this floor.
- **Open accuracy question (not measured):** after the `simpson_f` Fermi-level fix (`source/exchange.f90` now passes the grid point `en%ene(enpt +
  1)`), with `enpt` = 141 the E_F point is the centre of a Simpson panel, with f = 0.5 there. Whether the integral up to E_F is accurate, and how it
  depends on the parity of `enpt` or on `channels_ldos`, was not measured. The fixed lehmann J[1_335] moved +0.4% (0.257612 to 0.255696); neither
  value is known to be the correct J.
- **Measured 2026-11-25 (parity of `enpt`):** triad deck, `recur = 'chebyshev'`, lld = 150, `intersite_mode = 'one_shot'` (equal to 'pairs' to
  1e-12), T = 0, window [-1.2, 1.2] Ry, J[1_335] against 8002 channels (even `enpt`, 0.5004726136): even `enpt` gives -4.3e-5 (500 channels),
  -2.8e-6 (1002), -1.8e-7 (2000), -1e-8 (4004) relative; odd `enpt` gives +1.5e-3 (1000), +3.8e-4 (2002), +1.7e-4 (3000), +9.5e-5 (4000), about
  134*edel^2 absolute. With odd `enpt` E_F is the midpoint of a Simpson triplet (f = 0.5 there), which matches an O(h^2) error. Not checked at T > 0.
  Proposal, not done (a few lines): force even `enpt` in `energy%e_mesh`, or treat the last panel in `simpson_f`. The fix would change J at the
  1e-4 to 1e-3 level for odd-`enpt` inputs, including the triad deck (`enpt` = 141).
- **Measured 2026-11-25 (block, real axis):** same deck with `recur = 'block'`, lld = 40, one_shot: J[1_335] scatters with a standard deviation of
  1.9% over even-`enpt` channels from 500 to 8002 and does not converge with the mesh. Not diagnosed; suspected, not tested: poles of the finite
  chain outside the terminator band [ebot, etop], where the terminator has no imaginary part.
- **Suspected, not tested:** the original residual dependence came from `energy_min + edel*i` (`source/energy.f90:214`) contracted to FMA at `-O2`;
  the regression tests were not rebuilt with `-ffp-contract=off`. Tests: `tests/regression/triad_bccFe_exchange` (`Triad_triad_bccFe_jij`,
  `golden_rtol` 1e-2).

### Lanczos etot shift at `2cae269`, three screening-alpha tables — 2026-10-05
- **Verified:** the legacy Lanczos deck etot moves +6.693e-6 Ry at `2cae269` ("Repair DRESP-03TG screening representation consistency"); Block and
  Chebyshev move 3e-7 and 4e-7; strux_lib is bitwise unchanged. Located in the `qm` read of `predls` (`source/symbolic_atom.f90`): `micha` constants
  are unchanged, but `potential%screening_alpha` is now filled on the legacy path, so `qm(1)` goes from 0.348485 to 0.3485. Why Lanczos moves ten
  times more than Block/Chebyshev is not diagnosed. `Regression_bccFe_lanczos` pins the current value (reference regenerated, no provenance recorded);
  cross-platform agreement at 1e-6 is not known.
- **Open decision, three alpha tables:** `legacy_micha_alpha = [0.3485, 0.05303, 0.010714, 0.00337]` (`source/lattice.f90:52`),
  `default_screening_alpha_values = [0.3485, 0.0530, 0.0107, 0.00674]` (`lattice.f90:48`, used by strux_lib; 0.00674 = 2 x 0.00337 has no source in
  the repository history before `1355a50`; the vendored `strux_tb.f90` has 0.00535), and `qm_canonical = [.348485, .053030, .010714]`
  (`source/math.f90:110`, used when `screening_alpha` is unallocated). `qm_lmto47` (`math.f90:112`) has no reader. Which table each backend should
  use, and the l=3 value, is not decided.
- **Suspected, from code reading only:** `ccor_2c` also reads `potential%screening_alpha` (`source/hamiltonian_ccor.f90:496-499`), so a legacy-backend
  `ccor_2c` deck changed at `2cae269`.
- **Related, not diagnosed:** the k-space SCF reference `Example_k_space_scf_bccFe_nsp1/ref.json` is 7.047e-6 Ry above the current etot; the step localizes
  to the commit "Reconcile legacy LDA XC kernels against fixed-density references" (mechanism inferred from the title only).

### Four validation scripts fail in the CI full run — 2026-10-04
- **Verified (last full run, 4 of 179 failing):** `Val04LdaUPhysics` (Hermiticity residual of the stored occupation matrix 1.08e-7 against 1e-7 for
  the u4 deck; later also stops at the Fixed-U guard, see below), `Val12LmtoFieldsTorques` (SOC-free global rotation changes the torque invariant by
  8.281e-03 T against 5.0e-3), `Val16GbtCommensurateSupercells` (the `nstep = 100` reference supercell run does not reach `Converged!`; script
  retired, archive tag) and `Val17GbtHarmonicGoldstone` (`tests/validation/val_gbt_harmonic.py`, script retired, at tag `archive/fable_v4b_gbt-2026-11-05`: canonical occupation N = 8.0069 against `|N-8| <
  1e-8`, and sin^2(theta) spread 10.39% against 5%). A later cone-angle remeasurement gives a 1.49% spread, so the Val17 status is not reconciled.
- **Not diagnosed.** Scripts in `tests/validation/` (`val04_lda_u.py`, `val12_lmto_fields_torques.py`).
- **2026-11-16:** `Val04LdaUPhysics` is no longer registered and `val04_lda_u.py` is not in the tree; Val12 was not re-run.

### bccFe nsp=2 tetrahedron DOS differs on CI; tier `validation` — 2026-11-23
- **Verified (GitHub Actions, ubuntu gfortran 15.2 / OpenBLAS 0.3.32 / spglib 2.7.0 and macos-15 arm64 gfortran 16.2):** `Example_k_space_scf_tetra_bccFe_nsp2`
  and `_symon` give, identically on both runners, `totaldos.out` row 200 10.45724 (ref 10.48684), row 280 12.51692 (ref 12.55108),
  `dos_occupied_count_last` 8.042396 (ref 8.042534). EF, moments and band energies are within tolerance. Both cases moved from `quick` to `validation`.
- **Verified (cloud container, x86_64):** the reference is reproduced to the printed digit by gfortran 13.3 and 14.2 (`totaldos.out` byte-identical),
  -O0 and -O3, spglib 2.3.1, 2.6.0 and 2.7.0, and a Debug build with `-finit-real=snan -ffpe-trap=invalid,zero,overflow -fcheck=all` (no trap; output
  byte-identical to an `-finit-real=inf` build).
- **Verified:** the nsp=4 twin (`Example_k_space_scf_tetra_bccFe_nsp4`, m along z) passes on CI. Its reference rows are 10.44767 / 12.51165 / 8.042372;
  the CI nsp=2 values lie closer to these than the nsp=2 reference does (row 200: 0.0096 against 0.039).
- **Suspected, not diagnosed:** the tetrahedron total DOS uses eigenvalues only, so the nsp=2 H(k) differs by about 1e-4 Ry between platforms; an
  nsp=2-only step before the k-space assembly (potential or real-space Hamiltonian setup) is the candidate. Not tested: gfortran 15/16 locally,
  OpenBLAS 0.3.32, an nsp=2 against nsp=4 eigenvalue diff.

### The lmax=3 symmetry twins do not exercise the f block of symmetrize_site_dm — 2026-11-20
- **Verified:** both twins check the HUBBARD_SPINOR_DM log line (8 values). With `symmetrize_site_dm` damaged locally (not committed), zeroing the d rows/columns of the orbital rotation (`d(5:9,:)`, `d(:,5:9)`) makes `_symon` fail on all 8; zeroing the f rows/columns (`d(10:16,:)`, `d(:,10:16)`) still passes at 1e-8.
- **Why (verified for the spinor path, inferred for the rest):** the spinor DM embeds the d block only, and no checked quantity at U = 0 depends on the f block (reached through `calculate_ldm_from_eigenvectors`). **Not tested:** the f block stays uncovered until a case with U at lmax = 3 exists (`validate_fixed_u_scope` aborts it).

## Fixed-potential and frozen-magnon (GBT) findings

### Small-q GBT stiffness is mesh sensitive; multi-sublattice k-space not re-tested — 2026-08-16
- **Verified:** the fine-mesh small-q frozen-magnon energies are quadratic in q at 12^3 and 16^3, but the inferred stiffness changes by about 55%
  between those meshes. The material stiffness and the multi-sublattice maturity claim stay open until denser or shifted meshes and an independent
  finite-q reference exist.
- **Verified:** the reciprocal FeCo acoustic Gamma value is 6.48e-15 Ry (real-space route -4.16e-17 Ry, in-phase eigenvectors; two-sublattice bcc
  FeCo, `branch_mode = 'auto'`). The original ~0.28 Ry violation was measured on the pre-WP1 k-space route and was not re-checked for every system;
  one system, one theta_probe.
- **Test impact:** `Example_frozen_magnon_bccFe_auto` and `_auto_scf` are single-sublattice smoke cases only; they pin no multi-sublattice values.
  `GBT+SOC`, GBT local-cluster/impurity and GBT intersite Hubbard-V are unsupported combinations (`docs/DECISIONS.md`).

### k-space EBAND mesh refinement is mildly non-monotonic at some q — 2026-08
- **Verified (bcc Fe, `q_ss = (0,0,0.5)`, nk = 8/12/16):** `eband` = -1.98668388, -1.98714329, -1.98785909 Ry; the step grows (4.59e-4 then 7.16e-4
  Ry). At H the same sweep shrinks. Not diagnosed; plausibly tetrahedron discretization noise.

### GBT: suspected double sign flip for sites with `mom(3) < 0` (F1) — 2026-10-17
- **Read in the source:** `gbt_endpoint_angles` (`source/hamiltonian_build.f90`) sets `axis_sign = -1` and returns `theta = pi - theta_ss`, `phi = pi`
  when `potential%mom(3) < 0`; the two flips may cancel or be one intended flip, depending on the stored `wx1`/`cx1` convention. Not traced.
- **Measured (AFM bcc Cr, `nsp = 3`, q = 0, one iteration):** with `mom(3) < 0` on a site, `gbt_single_q` bands are 4.2e-2 Ry from `periodic_nc` and
  the moment is about 4.3 times smaller (0.207 against 0.884 muB); the same antiferromagnet with swapped channels and `mom(3) = +1` agrees to 2.7e-15
  Ry. Real-space GBT is frozen for the restart.
- **Measured again (2026-11-10, real space, two-atom Fe cell, `nsp = 3`, block recursion, q = 0, U = 0, no `hoh`, one step, hand-built deck):** with `mom = +z, -z` on the two sites `gbt_single_q` gives E_F -0.069256 Ry and |m| 2.104043 muB against `periodic_nc` -0.043287 Ry and 2.179464 muB; with U = 2 eV and `hoh` the antiferromagnet under `gbt_single_q` reproduces the ferromagnet to all printed digits. Not traced.

### `cmplx` without `kind` rounds double-precision arguments to single in four places — 2026-10-18
- **Read, not run:** `source/bands.f90:1639` and `:1717` (`cmplx(0.0_rp, res)`, Gauss-Legendre nodes), `source/green_block.f90:214`,
  `source/hamiltonian_paoflow_io.f90:134` and `:235` (PAOFLOW hoppings; line numbers 2026-11-16). Expected size about 1e-8 relative in the real-space Green-function quadrature. Not
  measured; fixing changes reference values.

### Real-space LKAG exchange does not follow the full-ASA reference with Hamiltonian order — 2026-10-22
- **Measured (bcc Fe, `fe_bcc` potential, zero SCF steps), J(0)-J(q) at q1 / q2 [mRy]:** rigid rotation oracle 3.82 / 11.01; recursion `hoh = .false.`
  2.26 / 6.82; recursion `hoh = .true.` 4.54 / 15.64; k-space GBT first order 3.35 / 9.64, second order 3.60 / 10.20. J_01 from recursion 0.755 (`hoh`
  off) and 2.175 mRy (`hoh` on). Not matched between routes: temperature (0 against 300 K), energy window, terminator, 5a cutoff (about 1%).

### `tests/spin_response/oracles/fe_lswt.dat` is not reproducible from the repository — 2026-10-22
- **Verified:** `make_fe_lswt.py` only converts UppASD output; the Hamiltonian order, temperature, window and `nsp` of the run behind the file are not
  recorded.

### k-space GBT constrained spiral: controller diverges, S9 relation does not hold — 2026-10-20
- **Measured (bcc Fe, 16^3, 300 K, first order, q = (0,0.25,0), theta_ss = 30 deg):** with the `constrain.f90` controller (`i_cons = 3`, lambda = 10),
  m_perp goes 3.0e-4 -> 0.035 -> 2.8 -> 8.0 muB in three iterations and the eigensolver fails; the other sign overshoots equally.
- **Verified:** dE/dtheta = -M B^x does not hold in this scheme (SCF dE/dtheta 2.318e-3 Ry/rad at 30 deg against -M B^x = -7.026e-4; the force theorem
  gives 2.279e-3). The transverse moment in `write_gbt_scf_diagnostics` (`source/self.f90`) is a square root of a difference of squares and carries
  cancellation error near convergence (4.03e-8 against 4.17e-8 muB).

### Real-space constrained SCF (`constraints_i_cons = 3`) runs away: the field moves the moment along −B — 2026-12-13
- **Measured (bcc Fe a = 2.86 Å, 2×2×2 primitive supercell, eight types, `nsp = 3`, `periodic_nc`, block recursion, start from a converged FM
  potential, site 1 target (0.6, 0, 0.8), others +z):** iteration 1 site 1 output 4.8e-3 rad from target towards z, controller field
  B = (0.038, 0, −0.029) Ry (along +θ̂); iteration 2 output 0.548 rad from target towards z, |B| = 5.0 Ry; iteration 3 |m| = 0.03 μB; from
  iteration 4 all moments 0 and |B| 15-22 Ry. Site 2: output −4e-4 along x, field +x, next output −0.053 along x. A one-site primitive run
  started antiparallel to its target diverged the same way (|B| 28 Ry after 15 iterations, total energy 15 Ry off). The supercell run
  above used the code default `density_policy = 'relaxed_reference'`; with `density_policy = 'constrained_spiral'` the same deck gives
  0.544 rad at iteration 2 and |m| = 0.03 μB at iteration 3 (site 1), the same course.
- **Verified, from the source:** the field enters as `B·σ` with full Pauli matrices (`add_constraining_field_hmag`, `hamiltonian_build.f90`:
  `ee = H0 ± Hz`, off-diagonal `Hx ∓ iHy`); `constrain.f90` method 3 updates `bfield = bfield − λ_t (ê_out − ê_ref)⊥` with λ_max = 10 Ry.
  With the measured response (moment moves along −B) this update is anti-restoring.
- **Suspected, not tested:** a sign mismatch between the controller and the `B·σ` convention, made worse by the gain (λ = 10 Ry turns a
  5e-3 rad deviation into a field of about a third of the Fe exchange splitting). The 2026-10-20 k-space GBT entry above may be the same issue.
- **Impact:** constraining-field data (`constraint_diagnostics.dat`) cannot be produced on this route; RS-utils `mope fields` output is blocked.
- **After `fb4254e` (restoring sign, per-site secant gain, λ0 = 0.02, α = 0.5, cap λ = 10), same deck:** no collapse for 21 iterations
  (|m| 2.11-2.13 μB, |B| ≤ 1.3 mRy), but site 1 drifts past its target (x 0.586 at iteration 4, 0.704 at iteration 21, target 0.6) while
  the field changes little. At iteration 21 the output direction did not move while the field had changed, the secant response came out
  near zero, the gain went to the cap, B jumped to 0.096 Ry and site 1 swung 0.9 rad; |B| = 16.7 Ry at iteration 40. The closed-form
  oracle (`UnitConstraintControllerOracle`) responds instantly and cannot see this lag. **Suspected, not tested:** the two-call secant
  measures SCF-mixing lag, not the field response; a field update only after the SCF at fixed field has settled would avoid it.
- **After `b0d1922` (`constraints_lambda`), same deck, 60 iterations:** a smaller cap delays but does not stop the divergence. With λ = 0.05 Ry
  site 1 drifts from x 0.587 (iteration 5) to 0.669 (iteration 25) with |B| ≤ 1.7 mRy, then swings to x −0.58 at iteration 60 (angular
  error 1.26 rad) while |B| stays ≤ 0.026 Ry. With λ = 0.5 Ry: x 0.703 at iteration 20, error 0.67 rad at 35, rms angle 1.59 rad at 60.
- **Measured, same deck with `constraints_enable = .false.` (60 iterations, 4 threads):** site 1 relaxes smoothly towards +z, angle from z
  0.6387 rad (iteration 1), 0.6153 (5), 0.5579 (20), 0.5046 (40), 0.4679 (60), about 3e-3 rad per iteration and slowing; |m| 2.112-2.125
  μB; site 2 tilts to −x by 0.042 rad; Diff stalls near 2.8e-5. So the unconstrained SCF is stable but slow, and the drift past the target in
  the constrained runs comes from the field. **Suspected, not tested:** the moment answers a field change over many iterations, so the
  per-iteration secant measures this lag and the field winds up.

### Constraint controllers: sign of methods 2, 4, 5; frame not held at the target under `relaxed_reference`; theory doc out of date — 2026-12-20
- **Verified, from the source:**
  - Methods 2, 4 and 5 move the field along −m⊥: `constrain.f90:200`, `:268` with `:300`, and
    `:355-357`. Under the +B·σ convention (`add_constraining_field_hmag`) that is anti-restoring,
    the same sign method 3 had before `fb4254e`.
  - Method 5 sets B = −λ(m − |m|e). Ma & Dudarev, PRB 91, 054420, Eqs. 5–7, add +λ(M̂ − e)·σ, so
    method 5 has the opposite sign. It is also computed from the unmixed output moment rather
    than as part of the potential.
- **Verified, from the source — frame under `relaxed_reference`:** `mix_magnetic_state`
  (`self.f90:1645`) sets the Hamiltonian frame `potential%mom` to the Broyden-mixed output
  direction, so the frame follows the output.
  - Under `constrained_spiral` the frame is the target, which is the constrained-local-moment setup
    of Újfalussy et al., JAP 85, 4824 (1999), Eq. 8. There the update runs every SCF iteration and
    converges in about 10 iterations.
  - Every constrained run since `fb4254e` used the default `relaxed_reference`.
- **Verified, from the source — theory doc:** `docs/source/theory/constraining_fields.rst` still
  says a moment canted in +x gets a field in −x (anti-restoring). It also describes method 3 with
  the old logistic λ schedule and λ_max = 10.
- **Suspected, not tested:** under `relaxed_reference` the moment direction integrates the output
  tilt through the mixer, while the controller also integrates the field. That explains the
  overshoot and the divergence measured above. A run with `constrained_spiral` and the current
  controller would test this.
- **Measured (same 2×2×2 deck, `density_policy = 'constrained_spiral'`, method 3, λ = 5 Ry):**
  - The run reaches `Converged!` at iteration 51 (`conv_thr` 1e-10).
  - Site 1 angle error: 1.3e-3 rad at iteration 5, 5.1e-5 at 10, 3.0e-9 at 30, 1.5e-10 at 51.
  - All sites end below 3e-10 rad.
  - Site 1 final field B = (−3.238e-4, 0, 2.429e-4) Ry, with |m| = 2.11448 μB. B·ê = 0 to the
    printed digits, and B = −4.048e-4 θ̂ Ry.
  - Total energy −20335.8582098761 Ry. The printed ⟨V_con⟩ is 0.
  - So the drift and divergence above are tied to `relaxed_reference`, not to the controller gain.
- **Measured, torque check (same deck, `constrained_spiral`, five converged runs with site 1 at θ =
  0.6435 ± 0.005 and ± 0.020 rad, rotation about +y):**
  - The field gives −M B·θ̂ = 8.56e-4 Ry/rad at the centre, with B·θ̂ = −4.048e-4 Ry.
  - Total-energy differences give dE/dθ = 1.100e-2 Ry/rad (h = 0.005) and 1.204e-2 Ry/rad (h = 0.020),
    about 14 times larger, with the same sign.
  - At h = 0.005 the one-sided slopes disagree (1.68e-2 against 5.25e-3 Ry/rad), so the total energies
    scatter at the few-1e-5 Ry level between configurations.
  - A Heisenberg estimate using this session's k-space spiral J (bcc Fe, θ = 15° SCF fit, shells 1–4)
    gives sinθ Σ J ≈ 1.3e-2 Ry/rad. That estimate comes from a different route and is not an oracle.
  - The centre run reproduces the earlier run's total energy to all printed digits.
- **Measured, diagnostics (same deck; site 1's axis held at its target; controller gain set to
  1e-12, so the field stays at its seed):**
  - Converged output tilt of site 1 at B = 0: −4.994e-3 rad.
  - With B = −4.048e-3 θ̂ Ry: +4.480e-2 rad.
  - So dθ/dB = 12.30 rad/Ry, against a rigid-splitting estimate 1/B_xc ≈ 13.5 rad/Ry.
  - Zero crossing at |B| = 4.06e-4 Ry, against the converged controller field 4.048e-4 Ry.
- **Measured, one iteration from the centre potential, |B| = 4.048e-3 Ry:**
  - The tilt response is linear in ±B along θ̂.
  - A field along ±ê gives χ∥ = 17.3 μB/Ry.
  - The part of Δ|m| that is odd in a transverse field, 5.5e-3 μB, bounds any effective longitudinal
    component at about 8 % of |B|.
- **Measured, rigid rotation of all eight sites by 0.02 rad about +y (no SOC):**
  - E changes by −2.91e-5 Ry, against 0 expected.
  - Site fields change by 0.4–4 % relative to the rotated centre fields.
- **Suspected, not tested:** the field matches the output response, and the field term acts with
  about the rigid-splitting strength. That leaves two possibilities:
  - The hybridization-induced transverse output in block recursion, with the frame fixed, is too
    small. Measured: 5.0e-3 rad. The energy slope implies about 0.077 rad.
  - The total energy carries an angle-dependent term beyond the rigid-rotation error measured above,
    which is about 11 % of the ±0.020 rad energy difference.
  - A k-space (`use_kspace`, `periodic_nc`) run of the same supercell would separate the two.
- **Measured, k-space (same deck, `use_kspace = .true.`, `periodic_nc`, 12³ Γ-centred, 300 K; centre and ±0.020 rad; all `Converged!`, site errors ≤ 2.4e-9 rad):**
  - dE/dθ = 1.2253e-2 Ry/rad; the one-sided slopes are 1.208e-2 and 1.242e-2.
  - This agrees with the real-space 1.204e-2 to 1.8 %, so the energy slope does not depend on the route.
  - Centre field: B·θ̂ = −1.187e-4 Ry, against −4.048e-4 in real space.
  - The k-space `constraint_diagnostics.dat` reports `moment_magnitude` = 1.000000 for every site. The
    controller input is a unit vector on this path; not traced.
  - With M ≈ 2.11 μB the field torque is about 2.5e-4 Ry/rad, about 49 times smaller than dE/dθ.
- **Suspected, not tested:**
  - The energy slope agrees between routes and with MFT spiral J (force theorem), while the field
    differs between routes by 3.4×. So the explicit field under `constrained_spiral` does not carry
    the torque.
  - Two candidates: (a) the reported transverse output moment (`potential%mx,my,mz`) underestimates
    ⟨σ⊥⟩, so the field only cancels part of it; (b) holding the xc axis at the target acts as a second,
    implicit constraint that carries most of the torque.
  - The next check is to compare `mx,my` with ⟨σ⊥⟩ computed directly from the k-space eigenvectors at
    a fixed potential.
- **Verified, from the source (2026-12-21):**
  - On the k-space path the controller input already is that eigenvector ⟨σ⟩:
    `compute_kspace_spin_moments_spinor` (`self_reciprocal.f90:151`) sums 2Re(u*d), 2Im(u*d) and
    |u|²−|d|² over the site's orbitals. The numerical comparison would therefore hold by
    construction, and candidate (a) does not apply to k-space.
  - The unit magnitude comes from `copy_mom_to_scal` (`self.f90`, after the k-space moment loop). It
    overwrites `mx,my,mz` with the normalized `mom` before `apply_constraints`. The controller gets the
    correct output direction; only the `moment_magnitude` column is wrong.
  - In real space, `dx,dy` (`bands.f90:2418-2420`) are the on-site spin-off-diagonal Green's function.
- **Verified, from the source — the site frame also enters the bonds:** `ham0m_nc` →
  `lmto_bond_value` (`hamiltonian_build.f90`) builds the magnetic parts of every bond block from wx1
  (the spin difference of √Δ) and the frames `mom_ia`, `mom_ja` of both sites. The constraining field
  is added only to the on-site block (`add_constraining_field_hmag`, bond slot m = 1).
  - For Fe d, srdel is 0.1156 (↑) and 0.1298 (↓) in `Fe1.nml`, so the spin-dependent part of the d
    hopping is about 6 % of the d hopping.
- **Suspected, not tested (candidate b, sharpened):** rotating a site's frame also rotates its
  spin-dependent bond terms. The torque dE/dθ therefore contains bond contributions that the on-site
  field cannot carry. The controller only drives the site-projected ⟨σ⊥⟩ to zero, so B measures the
  on-site part alone.
  - Testing this needs diagnostic code: ⟨∂H/∂θ₁⟩ from the k-space eigenvectors, split into on-site and
    bond parts, compared with dE/dθ.

### `density_policy` defaults to `relaxed_reference`; frozen-magnon `mode = 'scf'` stops at the second q — 2026-12-13
- **Verified, from the source:** `control%restore_to_default` sets `density_policy = 'relaxed_reference'` (`source/control.f90:667`); the member
  docstring and `DEVELOPER_MAP.md` say the default is `'constrained_spiral'`.
- **Measured (bcc Fe primitive, `nsp = 3`, `mode = 'scf'`, `branch_mode = 'acoustic'`, θ = 15° and 90°, no `density_policy` in the deck):**
  the Γ reference and the first q converge, then `self%build_from_file` stops with "gbt_single_q with density_policy="relaxed_reference" is
  unsupported" (`self.f90:1436`, from `calculation.f90:1439`), exit code 1, no `frozen_magnon.dat`. Setting
  `density_policy = 'constrained_spiral'` in `&control` avoids the stop. `mode = 'mft'` is not affected.
- **Behaviour now (2026-12-20):** when `density_policy` is not set in `&control`, runs with `&constraints constraints_enable = .true.` use `constrained_spiral` and all other runs use `relaxed_reference`; an explicit setting wins. The unconstrained frozen-magnon `mode = 'scf'` case above is unaffected by this change.

### `pbc = T` cluster breaks the cubic symmetry of real-space GBT frozen-magnon energies — 2026-12-13
- **Measured (bcc Fe a = 2.86 Å, explicit primitive lattice from `rsutil setup bulk`, `pbc = T`, `n1 = n2 = n3 = 10`, `rc = 80`, `nsp = 3`,
  `mode = 'mft'`, θ = 90°):** ΔE = +10.04 mRy at q = (0.25, 0.25, 0) and −80.93 mRy at the equivalent (0.25, 0, 0.25) and (0, 0.25, 0.25)
  (Cartesian, 2π/alat). The same deck without `pbc`, `b1-b3`, `n1-n3`, `ndim` gives 5.165, 5.182, 5.182 mRy; the `tests/scf/cases/frozen_magnon`
  deck (`crystal_sym = 'bcc'`) gives 5.027, 5.062, 5.062 mRy at a = 2.8612 Å. The `pbc` reference moment is 2.0542 μB against 2.1025 μB without it.
- **Not traced:** whether the periodic cluster is unsupported for GBT bond phases or for spirals in general. No guard refuses the combination.

### Explicit-supercell SCF diverges at default mixing; Cr flat spirals collapse — 2026-10-20
- **Measured:** collinear `nsp = 1` SCF of the 8-atom bcc Fe supercell (`tests/gbt/fixtures`, `beta = 0.1`, Broyden) drops to Diff 1e-5 after about 10
  iterations, then grows. For `tests/spin_response/cr_bcc` (2.95 A, AFM) the flat spiral at q = (0,0,1/4) on 8x8x16 converges to |m| = 0 on both sites
  (GBT and supercell); on 4x4x8 even the collinear AFM state collapses. Not diagnosed.

### `ccor_vmt_mode = 'pair_surface'` is not invariant under the spin-swapped encoding — 2026-10-22
- **Measured (AFM-II NiO, `periodic_nc`, `nsp = 3`, 4x4x4, `ccor_2c`, fixed potentials):** max |E(mirrored) - E(B1)| is 1.42e-3 Ry (first order) and
  1.43e-3 Ry (second order) for `pair_surface`, against 5e-15 and 1e-14 Ry for `surface_scalar`. The k-space GBT route with the B1 file matches
  `periodic_nc` to 1e-14 Ry, so the difference is in the ordinary route.
- **Suspected, from reading:** `ccor_vmt_pair_surface` (`source/hamiltonian_ccor.f90:598-603`) averages `vrmax` index by index before the moment
  orientation is applied (`:661-673`); the same average is in `build_ccor_pair_block_gbt` (`:210-215`), not run. The k-space GBT glue refuses
  `pair_surface`. Which encoding is intended is a developer decision. Test retired; archive tag.

### I3 with `ccor_2c` needs a tighter SCF criterion — 2026-10-22
- **Measured:** with the default `conv_thr` (5e-9) the two collinear SCFs of the CsCl cell and the 8-atom supercell differ by |dE/atom| = 1.39e-7 Ry
  (limit 1e-7) at second order although both report `Converged!`; `conv_thr = 5e-10` gives 3.3e-9. First order needed `conv_thr = 1e-9` and
  `OMP_NUM_THREADS=1` (1.84e-7 Ry before). The effect of `conv_thr` and of the thread count was not separated; a stall at Diff about 6e-10 in a Debug
  `-O0 -fcheck=all` build was not reproduced. Test: `test_kspace_scspiral.py` family; the I3 script is retired (archive tag).

### k-space `'orthogonal'` SCF of AFM NiO without CCOR collapses, then LAPACK fails — 2026-10-22
- **Measured (NiO AFM fixture, `nsp = 1`, 6x6x6, 300 K, no `hoh`, no `ccor_2c`):** with `beta = 0.1` the SCF difference runs 0.23, 0.50, 1.2, 3.4 and
  `LAPACK eigensolver failed` follows in iteration 3; with `beta = 0.02` Broyden the Ni moment falls 1.53 -> 0.004 muB in eight iterations, then the
  same failure. Untriaged: physics of the full-ASA Hamiltonian without CCOR, the start, or the mixing. Fe converges. An NiO `'orthogonal'` SCF waits
  for CCOR with `'orthogonal'`.

### `nsp = 1` AFM with `mom = -z` in a potential file collapses the moment — 2026-10-21
- **Verified (12^3, `tests/spin_response/cr_bcc` as an `nsp = 1` deck):** `Cr1.nml` with `mom = -z` gives site moments 0, 0 (E = -4195.4943 Ry)
  against 0.919776 for the shipped `+z`; the same collapse at first order and `'orthogonal'`.
- **Suspected, not checked:** other code reads `mom(3)` in the `nsp = 1` path (`source/hamiltonian_build.f90`, obarm/enim lines;
  `source/calculation.f90`), swapping the channels of a mirrored file. Convention: `nsp = 1` AFM is encoded by mirrored potentials with `mom = +z`.

## Recursion, Green-function and GPU findings

### Fast block Lanczos with `hoh` appears to count `lsham` twice — 2026-10-20
- **Read, not run:** `block_lanczos_sp` folds `lsham` into the shell-1 block of `he`/`ha`, so the eeo sweep acts on it and the hoh combine adds `lsham
  psi` again (`ons = enim + lsham`); legacy `hop_b_hoh` applies `lsham` once and outside the sweep. The operators would differ by `lsham psi - eeo
  (lsham psi)`.
- **Measured (block exchange, `tests/postproc/cases/exchange/bccFe`, `hoh`, `lld = 20`):** J of the first two shells at `nsp = 2` is 1.919232,
  0.371056 (legacy) against 1.908953, 0.369334 (fast, fp32 and `fast_dp` agree, so not precision); at `nsp = 1` legacy and `fast_dp` agree (1.933942).
  Cause untested: `nsp = 2` differs from `nsp = 1` in more than `lsham`.
- **Proposal, not started:** one fast-versus-legacy case with SOC on and `hoh = .true.`; if it differs, remove the shell-1 fold from the hoh branch of
  the two kernels (about 10 lines).

### RS block recursion at `nsp = 2` is not invariant under spin-axis rotation — 2026-11-01
- **Verified (bcc Fe, U=0, `soc_scale=0` with `fix_soc`, `mom` along z and along x, iteration 1):** block recursion (lld 21) differs, dE_F 3e-4 Ry,
  dmoment 1.8e-4 muB; Chebyshev about 1e-7; the KS solver agrees within 1e-9. `sym_term = .true.` does not resolve it (converged E_F -0.068999 z,
  -0.068975 x; moment 2.099999 and 2.10006). With U=2/J=0 local mode the converged moment differs by 1.1e-2 muB. Cause open; a termination in the
  global frame is a suspect.
- **Handling:** `nsp = 2` U runs with a tilted spin axis (RS, `recur` other than `chebyshev`) stop with a fatal. Related: global-frame recursion
  (`local_axis = F`) is not rotation invariant even without SOC (band energy +2.3e-4 Ry at lld 13, -1.9e-5 at lld 25); `local_axis = T` reproduces z
  to 6e-6 Ry. Block recursion at `nsp = 4` breaks down at large lld (|m| 2.104, 2.087, 1.776 muB at lld 21, 31, 41), consistent with the lld <= 28
  bound in `docs/DECISIONS.md`; cause not diagnosed.

- **Measured 2026-12-10 (exchange, bulk bcc Fe `tests/slc/Fe.nml`, block, lld 20, legacy strux):** at `nsp = 3` the first-neighbour J is
  0.735156 mRy with the moments along x or y and 0.724121 along z (1.1e-2), and the symmetry-equivalent second-neighbour bonds (0,0,-1) and
  (-1,0,0) differ by 2.2e-4 at axis z; at `nsp = 4` the tensor at axis z rotated onto axis x misses the axis-x tensor by up to 9.3e-3 mRy. The
  Chebyshev one-shot route (moments, lld 100) gives J(x) = J(y) = J(z) to 6.7e-16 at `nsp = 3` and 7.5e-6 at `nsp = 4`, the size of its own
  second-neighbour bond inequivalence within one run (7.6e-6). `sym_term = .true.` was not tried for the axis test.
- **Measured 2026-12-10 (impurity, block, lld 20):** J of a displaced impurity jumps by about 3e-8 mRy between u = 0 and |u| >= 1e-7 alat
  (finite-difference slopes at 1e-7 and 1e-6 alat scatter by 30 %), also with `sym_term = .true.`; the Chebyshev route is smooth to about 1e-13.
  With the smaller deck of `tests/slc` (r2 = 7, lld 12) the jump is about 3e-5 mRy: e(u) = J(u) + J(-u) - 2 J(0) is -3.6e-5 at
  u = 1e-3 and -4.3e-5 at 2e-3 alat (ratio 1.2 instead of 4); the same deck on the Chebyshev route (lld 60) gives the ratio 3.9999.
  With `strux_backend = 'strux_lib'` and `local_strux = 'site'` (block, lld 20) the even offset at u = 1e-5 is +9.0e-8 (pair 1-2) against
  about -1.6e-10 expected from the u = 1e-2 curvature. Displacements of 1e-9 and 1e-8 alat (legacy, block) follow the linear slope without a
  jump, so u = 0 does not take a separate code path.
  Not diagnosed; a threshold in the block terminator is a suspect. `docs/slc_finite_displacement.md` recommends the Chebyshev route.

### Chebyshev and block routes give different d moments and first-neighbour J on bcc Fe (`do_chi0`) — 2026-11-26
- **Measured (bcc Fe `tests/postproc/cases/exchange/bccFe`, `nsp = 1`, `lld = 21`):** the d moment of the self pair from G_ii (coefficient basis, `m_d`
  of `chi0_types.dat`) is 1.80273 muB on the Chebyshev route (pairs and one-shot, energy mesh and moment space agree to 3e-11) and 2.19925 muB on the
  block route. First-neighbour J is -0.160 (Chebyshev) against 0.739 (block); first-neighbour chi0 is +0.0637 against -0.0414 1/Ry.
- **Measured, one extra run (Chebyshev, one-shot, moment space, `lld = 61`, otherwise the same deck):** `m_d` = 2.14902 muB, J_1 = 0.7242, first-neighbour
  chi0 = -0.0431 1/Ry. The Chebyshev numbers move strongly with depth, toward the block values; no further depth was run, so the converged values and
  whether the routes meet are not known.
- **Not diagnosed:** whether `lld = 21` is simply under-converged on the Chebyshev route (the lld = 61 run points that way), and why the two routes differ by
  this much at equal `lld`. No other deck was tried.

### Block-route static chi0 differs between symmetry-equivalent neighbours — 2026-11-26
- **Measured (`do_chi0`, block route, bcc Fe):** the spread of chi0 over symmetry-equivalent pairs is 1.8e-7 (8 first neighbours) and 4.0e-5 (6 second
  neighbours) at `nsp = 1`, and 3.3e-4 for the second neighbours at `nsp = 2`. On the Chebyshev route (`lld = 21`) they agree to 11 digits.
- **Suspected, not tested:** the finite-depth rotation non-invariance of block Haydock (the `lld`-dependent entry "RS block recursion at `nsp = 2` is not
  invariant under spin-axis rotation" above; the documented finite-depth non-invariance of block Haydock). Not tested here: that the spread shrinks with
  `lld`. Note that the one Chebyshev run at `lld = 61` (15 pairs) shows spreads of 1.4e-7 (8 first neighbours) and 1.3e-7 (6 second neighbours),
  so the 11-digit agreement holds at `lld = 21` only.

### CPU Chebyshev DOS reconstruction is single precision for every `cheb_backend` — 2026-10-21
- **Read:** `chebyshev_green_core` (`source/green_chebyshev.f90`) reconstructs the DOS on the CPU with `cheb_green_fast` (single precision) in every
  branch without `eta`; `cheb_backend` is not consulted. So `legacy` is not an fp64 oracle for the SCF energy.
- **Measured (one SCF step):** |etot(GPU fp64) - etot(CPU legacy)| is 9.5e-10 (diamond Si), 5.8e-9 (`bccFe_chebyshev_fast_hoh`) but 2.6e-8
  (`bccFe_chebyshev_legacy_hoh`) and 2.3e-8 (`_fast_hoh_ccor_2c`). That the 2e-8 to 5e-8 comes from the CPU reconstruction was not verified. The fp64
  rows of `tests/regression/run_gpu_matrix.py` therefore use two loose criteria and cannot detect an fp64 kernel error below about 1e-7.
- **Update:** `cheb_backend` is consulted since the default became `fast_dp`: `fast_dp` and `legacy` reconstruct with `cheb_green_dp` (double precision, 4e-16 against a literal sum in `UnitChebyshevGreenPrecision`); `fast` and the other fast backends keep `cheb_green_fast` (single precision, 2e-7). The 2e-8 to 5e-8 attribution to the reconstruction above was not re-measured.

### `SpinResponseOmpIdentity` fails in the CUDA/MKL build — 2026-10-21
- **Measured:** `tests/spin_response/omp_identity.py` on `fe_bcc` reports differing `spin_response_q*.dat` files between 1 and 4 threads in the
  `build_gpu` binary. Not diagnosed; suspects: MKL threading of the CUDA build, and a library mismatch in that setup (binary linked to MKL 2026.2,
  `LD_LIBRARY_PATH` at 2026.1). **2026-11-16:** the named tests are no longer registered (`ctest -N`); the underlying behaviour was not re-checked.

### Stray double comma in the `USE_SAFE_ALLOC` branch of `recursion%restore_to_default` — 2026-11-11
- **Read:** `source/recursion_core.f90`, `g_safe_alloc%allocate('recursion.b2_b', this%b2_b, (/nb, nb, this%control%lld,, this%lattice%nrec/))` has `,,`.
- **Verified:** `USE_SAFE_ALLOC` is not defined by any CMake file in the repository (grep over `CMakeLists.txt`, `cmake/`, `source/CMakeLists.txt`), so the branch is not compiled in the standard build.
- **Not verified:** that the branch fails to compile when the macro is defined (no such build was made).

### GPU branch of `chebyshev_green_core` indexed with the global atom range (fixed, not rerun on a GPU) — 2026-11-13, 2026-12-04
- **Read:** the `do_gpu` branch passed `mu_n(:,:,:,start_atom:end_atom)` and `g0(:,:,1:nv,start_atom:end_atom)` to `chebyshev_dos`, while the moments of atom `i` sit at the local slot `g2l_map(i) = i - start_atom + 1` and the CPU branch uses `1:n_local`.
- **Reproduced (developer workstation, 2x RTX A4000, 2026-12-04):** conductivity deck, one atom type, `gpu_plugin = .true.`, `mpirun -np 2`: rank 1 owns no atom and `rsrec_cuda_chebyshev_dos` stopped with "bad sizes" (called from `finish_conductivity_moments`, after the transport moments).
- **Fixed:** the GPU branch slices `1:n_local` and returns when a rank owns no atom, as the CPU branch does. Rerun on the same workstation (62d1b2f, `random_vec` deck, `mpirun -np 2`, one device per rank): exit 0, output byte-identical to the single-rank GPU run.

### Persistent `mu_ng` removed; legacy readers remain — 2026-11-13
- **Verified:** `recursion%mu_ng` is no longer allocated. The only readers are `density_of_states.f90` (the `chebyshev_dos` routines; no callers found by grep) and `bands.f90` `calculate_moments_chebgauss` (its only call in `calculation.f90` is commented out).
- **Not verified:** nothing else was checked beyond the grep over `source/`.
- **Proposal:** delete those two legacy routines in a separate task.

### Self-energy moment count can leave the tail bound just above `sigma_tol` (fixed) — 2026-11-27
- Fixed: the a-priori moment estimate in `self_energy%compute_gloc` now includes the factor 2 of the n >= 1 coefficients (bcc Fe offset 2.1049i: 13 moments, tail bound 1.02e-6 before; covered by block D of `SigmaGloc_bccFe`).

### `Example_impurity_B2FeCo_block_hoh_mpi` fails intermittently under `ctest -j 8` — 2026-11-27
- **Verified:** in 5 quick-tier runs with `-j 8` (CUDA build and CPU-only build, RTX A4000 workstation) it failed twice, once per build; it passed
  each time it was rerun alone and on each full rerun. The failure output was not kept.
- **Suspected, not tested:** MPI rank oversubscription or a timeout when it runs alongside other tests.
- **Observed 2026-12-04 (same workstation, fresh CUDA build):** it failed when CMake had picked Intel `mpirun`, which started
  two separate single-rank processes that both read `clust` at once (EOF); with the Open MPI launcher it passed. Whether
  the earlier intermittent failures had this cause was not checked (their output was not kept).

### Workstation MPI setup: `env/openmpi.sh` and oneAPI — 2026-12-04
- **Observed (2x RTX A4000 workstation):** with `env/openmpi.sh` sourced, oneAPI stayed on `CMAKE_PREFIX_PATH` (the
  script does not filter it) and CMake refused to configure or chose Intel MPI. `/usr/bin` was already on `PATH`, so the
  script did not move it ahead of the `/bin` it prepends; CMake then found `/bin/mpiexec` and the three
  `UnitParallelContext_mpi_*` tests failed with "A prefix was supplied to mpiexec that only contained slashes".
  `MPIEXEC_EXECUTABLE` exported by the script is an environment variable, which FindMPI does not read as the cache variable.
- **Worked:** `CMAKE_PREFIX_PATH` without `/opt/intel/oneapi/...` and `-DMPI_Fortran_COMPILER=/usr/bin/mpif90
  -DMPIEXEC_EXECUTABLE=/usr/bin/mpiexec` at configure.
- **Proposal (not done):** filter `CMAKE_PREFIX_PATH` in the script, prepend the Open MPI bin directory even when it is
  already on `PATH`, and pass the two MPI paths as `-D` options; developer decision.

### Real-space Chebyshev SCF: Fermi level differs between serial and 2 ranks after one step — 2026-11-27
- **Verified:** `tests/scf/cases/bulk/diamondSi` (2 types, `recur = 'chebyshev'`, `nstep = 1`, same input files) with `do_sigma = .true.`:
  "Free Fermi energy" 0.018224 serial, 0.018233 with `mpirun -np 2`. With `fix_fermi = .true.` and the same potential, `gloc_sigma.dat`
  agrees to 5e-16 between 1 and 2 ranks, so the difference is upstream of the self-energy step.
- **Suspected, not tested:** last-bit differences in the DOS under MPI ending the Fermi-level search at a different point within its tolerance.

### Chebyshev scaling window does not contain the `hoh` spectrum: transport diverges with cond_ll — 2026-12-05
- **Measured:** `Example_exchange_conductivity_fccPt_periodic_hoh` deck with `linear_out = 'charge'`, `v_alpha = v_beta = x` (sigma_xx), window from `&energy` [-2.5, 1.2] Ry. GPU fp64 (developer workstation): max |Re| 5.9e3, 4.9e5, 7.1e44 S/cm at cond_ll = 30, 120, 480; the CPU legacy route gives the same 7.1e44 at 480. CPU (cloud container): cond_ll = 120 gives Re(E_F) = -3.7e4 S/cm (negative). With the Gershgorin window [-3.83, 4.82] Ry the same deck gives Re(E_F) = 2226 (cond_ll 30) and 5312 S/cm (120), max |Re| 2296 and 5835. Without `hoh` the window run stays bounded up to cond_ll = 480.
- **Read:** `compute_hamiltonian_bounds` (`source/hamiltonian_build.f90`) builds both its Gershgorin and its Sturm bound from `ee`, `eecc` (with `ccor_2c`) and `lsham`; the `hoh` terms (`eeo`/`obarm`, `enim`) are not included. Its Sturm window for this deck, [-0.35, 1.21] Ry, lies inside the `&energy` window, so the bounds do not cover the `hoh` operator. No code checks that the moments stay bounded (|mu_n| <= mu_0 for the DOS moments with the spectrum inside [-1, 1]).
- **Measured (2026-12-05, cloud container, e48824f):** the periodic `hoh` operator of this deck, exported with `export_scope = 'periodic'` and diagonalised outside the code (numpy, H(k) on 12^3 and 48^3 grids plus refinement), spans [-0.8762, 1.5571] Ry, both edges at Gamma (without `hoh`: [-0.9309, 0.7576] Ry). The `&energy` window maps onto [-2.8265, 1.5265] Ry, so the top edge sits at x = 1.0141. The code's own bounds of the same deck: H(Gamma) [-0.3155, 1.1684], Gershgorin [-3.6215, 4.6117] Ry. Plain Lanczos on the exported operator (12^3 cell) reaches both edges to 0.01 Ry in 20-27 steps and to 0.001 Ry in 29-34 steps from a start with weight on all orbitals; single-orbital starts stall up to 0.034 Ry short until about step 120.
- **Guard (2026-12-05):** the moment guard (`check_cheb_moments`, `source/bounds.f90`) stops this deck from cond_ll = 60 (max|mu|/bound 8.2 at 60, 195 at 80, 1.4e5 at 120); at cond_ll = 30 and 40 the ratio is 1.0000, i.e. any contamination stays below the bound and is not detected.
- **Not checked:** whether the committed `_periodic_hoh` reference (cond_ll = 30) is already affected; `ccor_2c` decks (the bounds include `eecc`, but no `ccor_2c` transport deck was run).
- **Proposal (separate bounds task):** include the `hoh` operator in the bounds (or measure its extreme eigenvalues with a few Lanczos steps), and stop or warn when the moments exceed their bound.

### Real-space GPU transport moments: first GPU measurements — 2026-12-04
- **Measured (developer workstation, 2x RTX A4000, nvcc 13.3, c83accf):** `run_gpu_matrix.py` transport rows, GPU fp64 against CPU legacy `response_total.out`, max |difference| over max |CPU|: spin sigma^z_yx 1.45e-15 (Re up to 62.5 S/cm); charge sigma_xx 5.9e-16 without and 7.7e-16 with `hoh` (Re up to 3882 and 5917 S/cm; `hoh` changes the CPU result by up to 5584 S/cm, so the `hoh` velocity term of 72e17f2 is exercised). `random_vec` (4 vectors, triad bcc Fe 6^3): `gpu_stochastic_block` 1 and 4 and `mpirun -np 2` byte-identical; against the CPU 1.8e-12 on values up to 3794. Moment phase 2.01 s CPU, 0.24 s GPU, 0.16 s with blocks of 4 (one small deck).
- **fp32 (measured 2026-12-05, same workstation, scratch build with transport following `gpu_precision`):** GPU fp32 against GPU fp64, max |difference| / max |fp64 Re|, cond_ll = 30 / 120 / 480: spin sigma^z_yx 9.0e-7 / 1.9e-6 / 2.3e-6; charge sigma_xx without `hoh` 3.6e-7 / 6.4e-7 / 8.0e-7; `random_vec` bcc Fe (cond_ll 30, 240) 4.4e-8, 8.7e-8. Moment phase 4x (M = 480) to 12x (M = 30) faster than fp64. The `hoh` row diverges with M (next entry); at M = 480 its fp32 output is NaN. Since decdd50 transport runs fp64 unless `gpu_precision` is set.
- **Not measured:** larger decks, more than 2 ranks.
- **Read:** the engine keeps all M left states on the device (16 nb^2 kk M bytes per state in fp64).

### Transport velocity omitted the `ccor_2c` blocks of the propagated Hamiltonian (fixed) — 2026-12-04
- **Fixed:** `velo_vec_matmul`, `velo_hoh_vec_matmul` and `build_realspace_velocity_operators` (k-space route) add the `eecc`/`hallcc` hopping, so v = i[H, x] for the H the recursion or H(k) uses; with `hoh` the term stays out of the h*O products, as in `ham_hoh_vec_matmul`.
- **Check:** `UnitVelocityCommutator` (five-site open chain): max |v - i[H,x]| / max |i[H,x]| 0 without and 1.6e-16 with `hoh`; without the fix 0.59 and 0.41, and 0.59 for the k-space blocks. This is a consistency check between production routines, not a reference value.
- **Not checked:** the size of the change on a physical `ccor_2c` conductivity deck (none is in the tests). `fast_sp`, the GPU route and the Stage-1 projection still refuse `ccor_2c`.

### `random_vec` conductivity divided a per-site average by the cell measure (fixed) — 2026-12-04
- **Fixed:** `response_normalization` multiplies the `random_vec` weight by the atoms per cell (`lattice%ntot`), and `compute_moments_stochastic` stops for `random_vec` without `pbc`.
- **Check (cloud container, diamond Si 12^3 periodic, 2 atoms of 2 types per cell, sigma_xx, cond_ll = 30):** `random_vec` with 16 vectors against `per_type` (exact cell trace), max |difference| / max |per_type|: 1.3e-3 (seed 777) and 1.1e-3 (seed 778); the two seeds differ by 1.3e-3. Before the fix the ratio of the integrals was 0.49997.
- **Not checked:** more than two atoms per cell; a type with several atoms per cell (`per_type` then counts the representative atom once).

### Periodic supercells with an odd number of sites lose one site — 2026-12-04
- **Read, not run:** the cluster builder in `source/lattice_lifecycle.f90` sets kk = n1*n2*n3*ntot for `pbc` and then applies `if (int(kk/2) /= kk/2.d0) kk = kk - 1`, so an odd product drops the last site and the supercell is no longer periodic (e.g. ntot = 1 with n1 = n2 = n3 = 5).
- **Proposal:** skip the even-kk rule for `pbc` or stop with a fatal; developer decision.

### Raising `&charge nlay_a/nlay_b` breaks the alignment fixed point — standing trap
- **Verified (`example/interface/fccCu111_AA`, 5 iterations):** `&lattice nlay_a/nlay_b` 4/4 keeps `V(B) = 0.000000` Ry; `&charge nlay_a/nlay_b` 4/4
  gives `V(B) = -0.4498` Ry. `&charge` counts rows of the synthetic 2D Madelung stack (fixed size `max(49, ...)`, `source/lattice_cluster.f90:709`),
  so raising it relabels charged interior rows as frozen (`source/charge.f90:1711`). Widen the buffer with `&lattice` and keep `&charge` at 1.
- **Open:** the `align_regions` "widen the active zone" drift warning also fires in runs where the identity holds; whether the deep-probe drift
  threshold needs recalibration is open.

### `A | vacuum` and `A | vacuum-gap | B` — 2026-08-16
- **Open:** `A | vacuum-gap | B` needs a four-region layout and a rework of the type-block arithmetic in `build_interface_full`, which hardcodes three
  regions; unavailable.
- **Residual, `A | vacuum` at `nlay = 3`:** the undamped alignment/vacuum feedback can still oscillate or grow from a bad initial offset; `vmix` is
  exposed in `&charge` (0.2 used in the multilayer test); the vacuum-onset warning is intentional. Example: `example/interface/fccCu111_Avac`.

### `processing = 'sd'` workflow scope — 2026-08
- **Limitation:** `Example_bulk_bccFe_sd_smoke` is an execution smoke test only. Broader impurity and multi-site spin dynamics are untested; MPI
  launch of the B2FeCo deck was not reproduced.

### `write_strux_block` / `buildsurf` with `strux_lib`: multi-species surfaces unchecked — 2026-10-25
- **Not checked:** the local branch of `structb_strux` (`source/lattice_strux.f90`) reads the species of each cluster atom from `this%izp(1:kk)`,
  which `build_surf_full` does not fill per cluster atom (`this%iz` holds the types). Single-species surface decks run; multi-element surfaces and
  interfaces were not run.

### `strux_lib` with an impurity in a surface host (`calctype = 'I'`, `nlay > 0`) not checked — 2026-12-10
- **Read, not run:** the bulk-host case was fixed (`lattice_strux.f90:317`): `newclu` sets `nbas` to the impurity shell count, which the
  periodic `structb_strux` branch took as the primitive basis size (9 coincident sites at the origin for Fe in bcc Fe). The surface-host
  route still takes that branch with `nbas` from `newclu`; no surface-impurity deck was run with `strux_lib`.

### `strux_lib` screened constants depend on the member order of the solve cluster at 1e-9 — 2026-12-10
- **Measured** (Fe in bcc Fe, `local_strux = 'site'`, r2 = 9, 259-site solve): the same finite solve with members ordered by cartesian
  coordinate (as `structb_strux_local`) instead of the periodic `strux_pairs` order changed the (1,0,0) block by 8.6e-10 (max |S| 3.09),
  other blocks by <= 4.5e-12; the site path now uses the periodic order (`lattice_strux.f90`, `skey`) and agrees to 1.2e-12.
- **Measured:** the periodic solve averages S_ij and S_ji^T (`symstr`); the source-only finite solve does not (asymmetry 2.4e-12 here).
- **Not checked:** the order dependence of the surface / crystal_sym = 'file' local path, and `screening = 'fitted'`, where the local solve
  passes `hcr` and the periodic one does not.
- **Measured 2026-12-11 (smaller deck of `tests/slc`, r2 = 7, ct = 2.65, no displacement):** `local_strux = 'site'` with strux_lib gives
  max |sbar_site - sbar_prototype| 1.3e-8 and a Hermiticity residual of 8.0e-10 (local block) and 4.0e-10 Ry (local-bulk boundary), so the run
  stops at `herm_tol = 1e-10`; at r2 = 9 the same quantities are 1.2e-12 and 1.5e-13. Legacy gives 7.6e-15 and 3.3e-13 on both decks.
- **Proposal, not started:** symmetrize the strux_lib site blocks of local-local pairs (S_ij and S_ji^T, as `symstr` does for the periodic
  solve) and copy the prototype block for local sites with no displaced site within the solve radius (about 40 lines).

### Exchange tensor: absolute DM sign and the factor of A not checked against an independent calculation — 2026-12-10
- **Convention chosen (owner, 2026-12-10):** `jtens.out` and the stdout tensor use T = J 1 + A + S(D), S(D)_ab = -eps_abc D_c, so that
  H = -sum e_i.T.e_j has the DM term +D.(e_i x e_j), as in `docs/source/reference/exchange_module.rst`. Before, the stdout tensor had S(D)_ab = +eps_abc D_c.
- **Read, not run:** expanding Tr_spin[sigma^a G_ij sigma^b G_ji] with G = G0 + G.sigma gives J delta_ab + eps_abc ReTr(a0 b_c - a_c b0) + (a_a b_b + a_b b_a),
  a = Delta_i G_ij, b = Delta_j G_ji. If `green%Gi*` is the Pauli part of G_ij (i to j) the kernels' antisymmetric part is +eps_abc D_c, i.e. the old stdout
  sign and a DM term -D.(e_i x e_j); if it is G_ji the sign is the chosen one. The orientation of `gij` was not checked. The same expansion gives the
  symmetric part a_a b_b + a_b b_a, while `dGdG_Anc` has half of it.
- **Proposal, not started:** one independent check of the D sign (a frozen spin spiral or a published noncentrosymmetric reference) and of the A factor.

### `&lattice`: size keys must precede the arrays they size — 2026-12-10
- **Verified:** `lattice%build_from_file` reads the namelist twice; the first read stops at the first out-of-range array element, so a size key
  (`nclu`, `njij`, ...) after such an element is never seen and the second read fails with `iostatus = 5010`. Example: `njij = 2` and
  `ijpair(...)` before `nclu = 1` and `inclu(...)`. Workaround: put all size keys first.

### Constraining-field theory page quotes a different Ry-to-tesla factor — 2026-12-13
- **Read, not run:** `docs/source/theory/constraining_fields.rst` gives b_2T = 235298.924; `source/math.f90` uses `ry2tesla = 2.35051754997e5`
  (Ry/μB in eV divided by μB in eV/T); the two differ by 0.1 %. Docs only; the code value is the one used.

### `constraints_bfield` is pre-sized like the former `constraints_mom_ref` — 2026-11-01
- **Not tested:** `source/control.f90` pre-sized `constraints_mom_ref` (1,1), which made indexed input fail; that array was fixed.
  `constraints_bfield` has the same pattern. A zero field is valid there, so the trailing-column cut used for `constraints_mom_ref` does not apply.

## spin_response

### kB defined twice — 2026-10-05, updated 2026-11-15
- **Verified:** `kB_Ry_per_K = 6.3336814e-6_rp` is the public parameter of `source/reciprocal.f90`, used by the reciprocal submodules and
  `self_reciprocal.f90`; `math.f90` holds
  `0.633362019d-5` (`kB_simpson_f`), a relative 9.7e-6 different, not unified because `simpson_f` is on the bit-identical exchange path.
  Proposal: one definition (about 5 lines; a 1e-5 relative change in kT at finite T).

### Radial data at r = 0 — 2026-10-11
- **Verified (bcc Fe):** `radial_ground_state` holds `vxc_up(1) = vxc_down(1) = 0` at r = 0 while `n_up(1) - n_down(1) = -0.8069` bohr^-3
  (`source/radial_ground_state.f90:257`), so dV/m is 0 there, not its limit; `radial_kernel_matrix` starts every sum at the second point.

### Experimental ALSDA kernel: gaps in the checks — 2026-10-11
- **Verified (bcc Fe, 12^3, `alsda`, Juelich, lambda 1.195):** the projector arithmetic of `site_radial_data` has no independent check: x from the
  opposite spin moves lambda to 1.362 (+14%), flipping the sign of x to 1.675 (+40%), core left out of m to 1.1897; all pass. A transposed or
  conjugated vertex in `accumulate_chi0` passes A4.
- **Measured (24^3 and 60^3, scripts not committed):** the q = 0 mode stays gapped with spd (smallest eigenvalue of 1 + chi0 U -3.3e-3 Juelich,
  -2.1e-2 Mills at 24^3); Fe at 60^3 has delta_q < 0 for `alsda_scaled` spd at several xi (-0.022 to -0.112 for Mills). Per-channel scaling not
  pursued.

### bcc Cr antiferromagnet: response frequencies 1.6 to 2.4 times LSWT — 2026-10-13
- **Measured (32^3, `tests/validation/spin_response_cr`, 94 q):** the adiabatic frequency over the LSWT `omega_plus` of `oracles/cr_lswt.dat` is 1.626
  to 2.374 (median 1.727; 64^3 the same); the force-theorem route is within 0.968 to 1.087 of LSWT for q >= 1/8, and Omega_RPA / Omega_force equals
  1/sqrt(1 - lambda_u) = 1.9657 on Gamma-X. So the factor is the ratio of two routes built from one chi0. Cause of the route ratio not diagnosed; the
  dynamic tr L peak (1.6 to 1.8 times Omega_RPA) and its maximum at the window edge for 68 of 94 q (eta = 2e-3 Ry, window +-0.06 Ry) were not
  examined; the Fe-style pole weight is not defined here.
- **Verified:** `spin_swapped` follows the sign of the total d moment, +5e-14 to +2.5e-13 muB here; a flip on another compiler would change
  `_state.dat` and fail `SpinResponseCrBaselineRepro` (no longer registered, 2026-11-16).
- **Deferred:** site-resolved spectral output (L per row) is not written. Proposal: a dynamic run with a wider window and several `eta` (about 20
  lines).

### Real-space dynamic chi0: far shells need a cluster well beyond the pair radius — 2026-11-27
- **Measured (bcc Fe, `do_chi0`, Chebyshev one-shot, energy mesh, lld = 241, `eta = 1e-3` Ry, dE = 0.8797 mRy, 5 q along Gamma-H):**
  chi0_0j(omega = 0) changes by 3-20 % for pairs within 5a and by 34-73 % for pairs at 5-8a between `rc = 080` (cluster radius 8.94a)
  and `rc = 160` (12.65a), i.e. the far shells of the smaller cluster are set by its open boundary. Wrong-sign Im tr chi0 points
  (omega > 0, 4 q x 68 omega) / tr L peaks at 1/12, 1/6, 1/4, H (mRy): rc 80 pairs to 5a: 20 / 2.64, 6.16, 16.7, 34.3; rc 80 to 8a:
  1 / 0.88, 4.40, 17.6, 26.4; rc 160 to 8a: 0 (min tr L +0.087) / 1.76, 6.16, 15.8, 36.1; k-space k48 at the same eta: 0 / 1.76, 6.16,
  19.4, 33.4. With `eta = 0` (rc 80, 5a) there were 34 wrong-sign points and a negative tr L at the q = 1/12 pole.
- **Tested and dropped:** a cosine taper of the outer shells (offline and as a code option): its results move with the taper start
  (H peak 24.6-30.8 mRy, up to 18 wrong-sign points at 8a in the small cluster), i.e. it damps boundary-distorted shells rather than
  regularizing a converged sum; a positive-definite sphere window halves the dispersion. Not committed.
- **Open:** a cluster-size study (rc and lld together) to find where the q-dependent sums converge; the remaining 1/4 offset (15.8 vs
  19.4 mRy) and the larger width at H are not diagnosed.

### `&self soc_scale` has no effect in the exchange post-processing — 2026-11-26
- **Measured (bcc Fe exchange deck, nsp = 2, block):** the `xi_d` printed by `build_lsham` is the same for `soc_scale` = 1.0, 0.5 and 0.0.
- **Suspected, from reading:** the scaling is applied in `self%build_from_file` (`source/self.f90`, the `soc_scale` lines), and the exchange
  post-processing stack may not build a `self` object. Not checked. Workaround used: scale `xi_p`, `xi_d` in the potential file.

### Real-space chi0 with SOC is not smooth in the SOC strength at the 1e-3 level — 2026-11-26
- **Measured (bcc Fe, nsp = 2, block, lld = 21, 59 pairs, `xi_p`/`xi_d` scaled in Fe.nml by 0, 0.001, 0.1, 0.5, 1):** the q = 0 sum of chi0^{+-}
  is -11.96915, -11.96914, -11.96645, -11.98157, -11.98207 1/Ry and m_d is 2.199247, 2.199254, 2.201647, 2.199536, 2.199610 muB (a +2.4e-3 step
  at scale 0.1 that falls back), so 1 + U chi0^{+-} moves by about 1e-3, far above an O(xi^2) gap of order 1e-5 Ry.
- **Not diagnosed.** Suspects: the block recursion at lld = 21 with SOC (see the block-recursion rotation entry), truncation. A larger lld
  was not tried. Consequence: the real-space route is not usable as a gap oracle for NC-2 at these settings.

### SOC gap in cubic bcc Fe carries an O(xi^2) bias (NC-2, Gate 1) — 2026-10-14
- **Measured (`tests/validation/spin_response_fe_soc`, `nsp = 2`, q = 0, omega = 0):** omega_adiabatic -8.0e-6 (12^3) to -2.3e-5 Ry (48^3), scaling as
  xi^2 (log-slope 1.995, 1.998); symmetry expects fourth order (K_1 about 1e-10 Ry) and a gap below 1e-8 Ry. SOC runs print a warning.
- **Suspects:** (1) the Juelich factor multiplies up and down components with different (enu, p) (a one-site toy with per-spin vertex scaling
  reproduces the sign and xi^2 slope); (2) the `K = U m0/m` prescription; (3) on-site L.S of the first-order k-space H; (4) deck handling. Only the xi
  = 0 identity (`SpinResponseSocZeroIdentity`) checks the setup.

### Symmetry log cannot check physical inversion — 2026-10-14
- **Measured:** two Fe atoms with different type labels, second atom at (1/2 + 0.05, 1/2, 1/2): the log prints P4mm (#99) (no inversion) while spglib
  with element labels gives P4/nmm (#129) with inversion; omega(q) = omega(-q) to 1e-16 Ry. Likely cause (read): `source/symmetry.f90` passes
  `lattice%iz(i)` as the species. Check inversion with spglib and element labels.

## Fixed-U LDA+U (RS and KS)

Evidence and run history: `docs/validation/fixed_ldau/VALIDATION_SUMMARY.md`; older records in
the archive tags.

### k-space `second` SCF of AFM NiO with `hoh` and `ccor_2c` breaks the Ni1/Ni2 symmetry at U=0 — 2026-11-07
- **Verified (user-supplied deck `NiO_AF_v2`: 4-atom AFM-II cell, `nsp=1`, `hoh=.true.`, `ccor_2c=.true.`, `use_kspace=.true.`, `kspace_ham_order='second'`, nk=8, beta 0.1, 20 steps, pristine potentials, no U):**
  Ni1/Ni2 spin moments (muB) 0.774/0.774 (step 1), 0.753/0.713, 0.593/0.001 (step 3), 0.568/0.034 (step 10), 0.509/0.021 (step 20); Diff 3.0e-2 -> 4.9e-4 (looks like convergence). beta 0.05: 0.508/0.019 at step 20. beta 0.2: erratic, E_F between -0.158 and -0.010 Ry.
  The same deck in real space (Chebyshev, lld 200) keeps Ni1/Ni2 = 0.7117/0.7109 -> 0.7142/0.7143 over 4 steps (0.74 by step 9).
- **Not verified:** the cause (candidates not tested: k-mesh and symmetry handling for the spin-polarised cell, E_F in the gap at 300 K). The deck is hand-built and not reproduced with a second NiO deck.
- **Possibly the same cause as a fixed k-space `nsp=1` AF bug** (a mirrored-channel site had `potential%mom` flipped to -z each iteration and its density projected on the measured axis; fixed for the two-atom Fe cell and MnO, `ks_af_mirror_nsp1`): this deck was not re-run.
- **Related:** real-space +U on the same deck: Ni moment falls with the SCF steps at U=6 and 8 (0.39 to 0.52 and 0.14 to 0.19 muB after 6 to 8 steps) while E_F drifts to -0.4 Ry; not diagnosed. k-space with U not run.

### AFM bcc Fe cell with U=2 eV: block recursion at `nsp=3` depends on the quantization axes (mostly the terminator) — 2026-11-08
- **Verified (`af_deck` in `tests/ldau/test_nsp34_u.py`, bcc Fe 2-atom AF cell, U=2 eV, J=0, spectral radial moments):**
  Block recursion, `nsp=3`, 2 steps, moments (z, x) against the same state rotated to (x, -z): E_F identical (+0.01929, -0.04356 Ry), site |m| step 1 2.33066/2.32922 against 2.32922/2.33066 and step 2 2.50357/2.50950 against 2.50950/2.50357 muB: the two sites swap their values, i.e. the result is not invariant under a global spin rotation. With `sym_term = .true.` (orbital-independent terminator, &control) the same pair gives E_F +0.018950, -0.043334 Ry on both and site |m| step 1 2.333923/2.333990 against 2.333990/2.333923, step 2 2.508328/2.508447 against 2.508447/2.508328 muB: the swap shrinks from 1.4e-3 / 5.9e-3 to 6.7e-5 / 1.2e-4 muB but is still above the log precision. The default (`sym_term = .false.`, orbital-dependent terminator) is what the numbers above were run with. The same rotated pair with Chebyshev agrees to the log precision (the `af_angle` check).
  Block recursion for the collinear AF (m2 = -z) at `nsp=3` and at `nsp=1` (swapped files) agree with each other (|m| 2.29663, 2.59689 on both sites).
- **Not verified:** causes; the `sym_term` comparison suggests the default orbital-dependent terminator is the main part, the 1e-4 residual is not explained. Nothing else was triaged: the block-recursion spinor path for non-collinear starting axes and the k-space `nsp=1` AF assembly are untouched suspects. The k-space `nsp=1` behaviour looks like the NiO entry above (same symmetry breaking, there at U=0). A hand-built deck is a live suspect for the block case until a second deck reproduces it.
- **Coverage:** `LdaUNsp34Noncollinear` uses Chebyshev for the rotation checks and k-space `nsp=3` for the mirror check; block recursion at `nsp>=3` with non-collinear axes is not tested.
- **Proposal (not started, owner decision):** one fatal or warning for block recursion with `nsp>=3` and U; or a triage of the block path (size not estimated).

### `Example_bulk_bccFe_nsp2_hubbard` stops at the Fixed-U guard — 2026-10-18
- **Verified:** the run stops with "Fixed-U LDA+U currently requires collinear scalar-spin input" (`source/hamiltonian_build.f90:768`);
  `Val04LdaUPhysics` stops at the same guard (its script rewrites `nsp = 1` to `nsp = 2`). In a scratch copy with `nsp = 1` the guard passes and the
  run aborts in `update_fixed_u_residuals` (`source/self.f90:1843`), "Index '4' of dimension 2 of array `this%mix%_data%ldm_new` above upper bound 3".
  Not checked: Release behaviour, Val04 at `nsp = 1`.
- Both tests were disabled (`DISABLED TRUE`, 2026-10-26). Either they move to `nsp = 1` after the bound is triaged, or the guard is extended once a
  spinor-basis oracle exists; developer decision. **2026-11-16:** the named tests are no longer registered (`ctest -N`); the underlying behaviour was not re-checked.

### Co bulk U=0 non-finite — OPEN
- **Verified:** RS records of the fixed Co bulk deck become non-finite after about 19-40 iterations at U=0; reproduces on `8b8f7ef`. A fixed Co block
  deck run to its `nstep = 25` cap stayed finite and ended at Diff = 0.0054412342 Ry with 19 valid checkpoints (not accepted). Cause not diagnosed.

### Fe U>0 embedding offset — OPEN, low priority
- **Verified:** an Fe impurity in an Fe host at U=3.8 eV, J=1.1 eV differs from RS bulk by -6.6e-3 muB, about 735 times the U=0 control, with
  identical Hubbard operators, Fermi level and Green's-function evaluation. Ni does not show it.
- **Probable cause (not tested):** cluster mismatch, rc=80 for bulk against rc=100 for the impurity; the matched test is blocked by the rc=100 entry
  below.

- **Update (impurity-in-host test decks, 2026-11): the dominant offset is the fixed Fermi energy of the impurity deck, not the Hamiltonian.** `calctype I`
  keeps E_F at its input value; the bulk step determines E_F from the electron count and it moves with hoh and U. bcc Fe, nsp = 1, one step from the same
  state, rc = 40 (impurity 'Fe-imp' copy of the host, identical potentials, same cluster size of 748 atoms in the bulk and impurity `clust` files).
  Verified (bulk against impurity spin moment, muB): U = 0 first order 2.0837 against 2.2215 with the deck's E_F = -0.042265 Ry, 2.0797 with the bulk step's
  E_F (-0.069773); U = 0 hoh 2.273531 against 2.273516 (E_F -0.084057, max parameter difference 8e-6); U = 2 hoh local 2.521310 against 2.521297 (E_F
  -0.110565, 9e-6); U = 2 first order local 2.349640 against 2.349847. The earlier offsets (hoh 2.52 against 2.35) were the stale E_F: the bulk E_F moves
  by 0.04 to 0.07 Ry with hoh, U. Registered as `LdaUImpurityEqualsBulk` (rc = 20, hoh, local, U = 2: 2.471169 against 2.471392; with the stale E_F the
  impurity gives 2.3775, so the test can fail). So build_locham and build_bulkham agree for the hoh local route (the hoh blocks, enim/obarm at the cluster
  edge, V_U insertion): no builder bug found.
- **Residuals, open (not diagnosed):** first order (non-hoh) at U = 0: 4e-3 muB; first order U = 2: 2e-4; hoh spectral U = 2: 3.5e-3 (2.514966 against
  2.518487, parameters 7e-4). The impurity run reports a nonzero charge transfer at the central atom (-2.9e-3 e first order U = 0, -9.8e-3 e hoh
  spectral; zero to 4e-6 where the moments agree to 1e-5), i.e. the cluster electron count at the bulk E_F is not the bulk count. Moving E_F by +1e-4 and
  +5e-4 Ry changes the first-order impurity moment by -5.4e-3 and +2.4e-3 muB (non-monotonic, 2.0797, 2.0743, 2.0821), so these residuals are within the
  sensitivity to E_F (the bulk E_F is printed with six decimals and the Green's-function energy integration is noisy); SPECULATIVE that this is all there is.
  Excluded by runs: cluster size (same atom count), different E_F precision is not excluded. Not checked: recursion start vectors/terminator differences, Madelung.

### Spectral radial moments under PBE: NaN potential, stop in the k-space eigensolver — OPEN (partly diagnosed)
- **Verified (instrumented run, NiO AFM-II 4-atom cell, k-space nsp = 1, hoh + ccor_2c, txc = 108, spectral, U = 2, J = 0, restart from the converged PBE U = 0
  state, `ldm_beta` = beta = 0.1, one thread; stops at step 33 in every run):** the cause is **not** `calculate_pl`/POTPAR. At the failing step PL(s,p,d) of Niu
  are 4.607, 4.317, 3.786 (the previous step: 4.607, 4.317, 3.787, all POTPAR solves finite, p eigenvalue -0.55 Ry); the atomic self-consistency loop of that step
  (`atomsc`, fixed PL and Q) does not converge: its radial-density residual DRHO starts at 3.4e3 in every step (as in the earlier ones, 57-59 iterations to the
  tolerance), but at steps 24, 26, 27 and 32 it hits the 80-iteration cap and at step 33 it grows to 1e2 and then, at iteration 60, becomes NaN. During these
  iterations the spin-2 radial density goes negative (min -0.9 to -0.1 e/bohr), the spin-2 valence eigenvalues oscillate (s: 0.31, -0.54, 1.25, 2.1 Ry), the
  radial eigenvalue search finds no solution (`RSEQ NIT GT 400 AND BAD NODES`, E = 10 to 50), the density and then V become NaN (495 of 495 radial points), and
  POTPAR returns NaN C, Q, srdel and enu(d) with the sentinel 10 for enu(s,p). The NaN reaches the k-space Hamiltonian and the run stops in
  `reciprocal_backend.f90:810`. With the Fermi energy of the base deck (-0.093245 instead of -0.263911) the run did not crash within 80 steps (Diff 4e-3), and with
  `ldm_beta` 0.3 / radial beta 0.03 it still crashed in earlier runs, so the trigger is the state of the atomic loop and not the outer mixing.
- **Changed:** `reciprocal_fourier.f90` (`build_kspace_hamiltonian`) stops at the first non-finite C, Q or srdel with `B1 non-finite guard: atom=Niu site=1 channel=s l=0
  spin=1 ... field=potential parameter C (atomic radial solve failed)`; the run stops at the same step as before, only with a clear message (test
  `LdaUNonfinitePotentialGuard`, fails without the guard). The Diff of the LDA NiO local U = 2 run (4 steps) is identical to the stored log to ten digits.
- **Not fixed (needs `self.f90`, off-limits):** the atomic loop in `atomsc` (about line 3915; `rho_in = BETA1*RHO + (1-BETA1)*rho_in` with `BETA1` 0.3/0.5 from
  `atomsc_mixing_beta`, no guard on the sign of `rho_in`, GGA gradient taken from the negative density in `VXC0SP`) is the place to act. SPECULATIVE proposals,
  untested: clamp `rho_in` to non-negative before `VXC0SP` (PBE only), lower the atomic BETA when DRHO grows between iterations, and stop with a message naming
  the atom and iteration when `rho` is not finite. It is not known why PBE does so and LDA (txc = 106) does not at this U; not investigated whether the negative
  density comes from the spectral correction terms (Q2, hoh) or from the GGA potential.

### RS rc=100 runs non-finite or non-converging — OPEN
- **Verified:** the Fe rc=100 impurity-style deck becomes non-finite after 102 iterations at U>0 and 34 at U=0; the rc=100 U=0 bulk is not accepted
  after 600 steps; reproduces on `8b8f7ef`. In a Debug trajectory the d-spin occupation exceeded its five-state capacity at iteration 90 (`ql =
  16.0232`). Collinear `nsp = 1` SCF now stops when q0 exceeds `2l+1` per spin by more than 1e-6 and rejects non-finite mixed values. A Chebyshev
  rc=100 run reached Diff 1.40e-8 Ry. Fe rc=140 decks are invalid setups and not part of this entry.
- **Note:** RS/KS results are not bitwise reproducible across thread counts (about 1e-15 relative); use one thread for identity checks.

### Ni impurity W1 lambda-zero SIGSEGV in optimized builds — 2026-10-21
- **Verified:** the frozen Ni lambda=0 W1 deck exits SIGSEGV in the first recursion in Release and RelWithDebInfo; the Debug bounds run passed 36
  loops. One cause was found: an unassociated `pl_bands%control` read in fixed-U replay (`source/self.f90` replay setup, `source/bands.f90:2254`).
  After binding the pointer, one complete iteration ran in Release without a crash.
- **Open:** longer-run behaviour and impurity energy (RD4) are untested; impurity energy routing stays off.

### KS-local host to RS impurity equivalence for Ni — 2026-10-22
- **Not established:** `auto` selects local impurity moments only when every U-carrying frozen host records local mode, for RS-local and KS-local
  hosts. No accepted Ni KS host exists, so the Ni KS-host-to-RS-impurity comparison is untested. Impurity Hubbard energy is excluded.

### Surface LDA+U (experimental): Ni baseline and local-density physicality — 2026-10-22
- **Verified:** Ni(001) U=3/J=0.7 probes with local mode stop on NaN projected DOS / `g0` or on a negative rotating-frame density eigenvalue (site 2,
  l=0, `lambda_min = -3.16e-6`); widening the window from 0.5 to 1.5 Ry does not change it. Two-step Diffs on a two-layer fixture are 0.0163 and 0.387
  (U=3) against 0.0162 and 0.384 (U=0), so the large Diff is not isolated to LDA+U; it arises in the surface charge response from the bulk-potential
  seed and is not fixed by lowering beta.
- **Update 2026-11-04:** collinear Ni(001) U=3/J=0.7 (types 1, 3, 4, U=3 bulk host) ran 200 steps to Diff 3.5e-6 (first below 5e-6 at step 179;
  spreads 1e-6 to 3e-5); no accepted no-U surface reference exists. Surface Hubbard-energy routing stays off.
- **nsp=2 surface (S6c), short runs only:** the SOC->0 surface equals the `nsp = 1` surface at iteration 1; with SOC on, the orbital moment keeps
  rising (Ni-S 0.066 -> 0.109 muB in 5 steps) and a 20-step Tier 2 run shows a Diff excursion near iteration 15-18 in three runs (unconverged host,
  converged host, J=0); a mixing-history cause is a hypothesis, not tested. No `nsp = 2` surface was run to its convergence floor.

### `calctype='B'` with an impurity cluster stops in the local Hubbard correction at U=0 — 2026-10-26
- **Verified:** the Ni impurity deck (`pre_processing='newclubulk'`, two types, Chebyshev, `hubbard_radial_moments='local'`, all U/J zero) with
  `calctype='B'` stops with a fatal in the local Hubbard correction. **Not verified:** the cause; the `B` path uses `itype_local = ib(na_glob)`, which
  can exceed the number of Hubbard types.
- **Proposal (not done):** a fatal at input time, or skip the correction when no atom carries U/J (about 10 lines).

### `soc_scale` rescales only the restart SOC strength — 2026-10-26
- **Verified:** `soc_scale` multiplies `xi_p` and `xi_d` once at `&self` read (`source/self.f90:1787`); after each atomic SFC they are recomputed from
  the radial potential unless `fix_soc = .true.`. So `soc_scale=0` needs `fix_soc`. Proposal: document it, or apply `soc_scale` after the
  recomputation (about 3 lines).

### RS local-mode +U transient amplifies 1e-13 seed perturbations — 2026-10-26
- **Verified (bcc Fe, RS block, `nsp = 1`, U=2 eV, J=0, local, beta 0.01 Broyden, 20 steps):** a 1e-13 relative change in one seed occupation changes
  the logged Diff substantially, so two implementations that differ at round-off cannot be required to agree to 1e-10 over the first 20 iterations.
  Converged `nsp = 1` +U RS runs stall at Diff about 2e-6 with beta 0.01.
- **Not diagnosed:** which step amplifies (suspect the discrete Fermi-level grid search).

### SOC+U bulk adoption: untested corners — 2026-10-27
- **Not tested:** RS J derivative at `nsp = 2`; k-space meshes other than 12^3 and materials other than bcc Fe; multi-site cells; `nsp = 2` with U on
  more than one shell. The RS U=2.05 eV Hellmann-Feynman run ended at Diff 1.57e-6 after 150 steps (the transient above).
- **Unchanged limits:** `calctype S` with U at `nsp = 2`, and `nsp = 3/4` with U, stop with a fatal.

### SOC+U impurity at `nsp = 2`: untriaged findings — 2026-10-30
- **Verified:** Ni (RS Chebyshev, local) U=3/J=0.7 impurity runs at beta 0.05 and `ldm_beta=1` oscillate (Diff 1e-4 to 7e-2 over 200 steps) at `nsp =
  1`, SOC->0 and SOC on; they need damping. The KS-host smoke (bcc Fe `nsp = 2`, U=2/J=0, `auto` resolves to local) ended at Diff 1.3e-7
  (`ldm_beta=1`) and 2.5e-6 (`ldm_beta=0.3`) after 100 steps; the 20-step spread criterion was not met. The impurity local-mode transient amplifies
  round-off between the `nsp = 2` (10x10) and `nsp = 1` (5x5) paths over 4 steps (7.15e-9 measured against a 1e-7 row tolerance).
- **Note:** the element `symbol` in the impurity seed names the output files; relabel a copied seed.

### Constraint controller diverges in a KS `nsp = 2` bcc Fe smoke (untriaged) — 2026-11-01
- **Verified:** KS bcc Fe (`k_space_scf/bccFe`, 12^3, `nsp = 2`, SOC on) with `&constraints`, `constraints_enable`, `constraints_mom_ref(:,1) =
  1,0,0`, seed `mom` along x: the target is read and resolved, then the controller diverges.
- **Not verified:** whether the hand-built deck is wrong; the only constraint deck in the repository
  (`example/bulk/bccFe/input_frozen_magnon_constrained.nml`) is an `nsp = 4` frozen-magnon run. So there is no converged constraint-target result for
  the S6b path.


### Radial moments with U: `spectral` moves the Mn d band against O p about twice as far as `U/2` and as Quantum ESPRESSO; `local` agrees with QE — 2026-11-08
- **Measured (MnO AFM-II, ideal rocksalt a = 4.446 A, PBE `txc = 108`, U = 2 eV, J = 0; shifts U=2 minus U=0 of the occupied d-up centroid against the occupied O p centroid):** HOH + ccor_2c `nsp = 3` spectral -2.00 eV (RS and k-space agree to 0.005 eV,
  start from the no-U state gives -1.99); first order `nsp = 1` spectral -1.72 to -1.75 eV (not fully settled, `Diff` ~2e-5 to 1.8e-4); first order `nsp = 1` `local` -1.11 eV; Quantum ESPRESSO PBE (GBRV Mn, PAW O, U_eff = 2, `ortho-atomic` / `atomic`) -1.24 / -1.29 eV.
  `V` alone gives about -0.9 eV. The Mn charge change is +0.05 e (spectral, HOH) and -0.014 e (`local`); QE -0.011 e.
- **Measured, isolating the part (first order, `nsp = 1`, 30 steps, temporary switch, not committed):** applying only the centre correction `c' = c - Tr(VP)/q0` reproduces `local` (-1.02 eV, bare Mn-O -0.20/-0.33 eV); applying only the `q2` correction stays near `spectral` (-1.58 eV, -0.89/-0.81 eV).
  First order against HOH + ccor_2c at `nsp = 3`: the extra shift of HOH is about 0.2 to 0.25 eV; `nsp = 1` and `nsp = 3` first order give identical `Diff` sequences to seven digits.
- **Measured with `local` under HOH (k-space `second`, HOH + ccor_2c, `nsp = 1`, 40 steps, `Diff` 3e-5 to 5e-5; the real-space twin of the same deck agrees on the Mn moment to 0.1% over its first two steps):** d-up -1.12 eV, d-down -0.25 eV, split -0.87 eV against the same deck's no-U state; Mn charge -0.019 e; Mn moment +0.127 muB
  (HOH `spectral`: -1.93, -0.21, -1.72 eV, +0.046 e, +0.104 muB; QE PBE: -1.24 / -1.29, -0.45 / -0.34, -0.80 / -0.95 eV, -0.011 e, +0.11 / +0.12 muB). The committed HOH `local` test (`af_fe_local_hoh`) compares `nsp = 3` with `nsp = 1`; there is no independent reference for the HOH correction itself except this comparison.
- **Read in the source:** `gravity_center` (the linearization energy, through `calculate_pl`) includes `V` in `spectral` mode and excludes it in `local` (`correct_d_shell_moments`, `math.f90`).
- **Not verified:** the mechanism beyond the above (a derivation from `psi = phi u + phidot (h u)` makes `local` the h-moment construction, algebra checked against `correct_d_shell_moments`; no literature source for the ASA radial-moment step was found); one material; QE at 6^3 k and one cutoff.

### Ni(001) surface at `nsp = 3` differs from `nsp = 1` with the default `density_policy` (U, empty-sphere moment changes sign) — 2026-11-10
- **Verified:** `tests/ldau/decks/ni001_soc_u3` (calctype S, U = 3, J = 0.7, 4 steps, Chebyshev, window -3 to 3 Ry, moments along +z, `host_soc0` host relabelled `hubbard_nsp = 3`) at `nsp = 3` with the default `density_policy = 'relaxed_reference'` differs from `nsp = 1` from step 2 (empty-sphere moment 0.0310 against 0.0051 muB, Ni-S 0.7999 against 0.7858; max over 112 signature quantities 2.6e-2), also in `spectral` mode and with hoh (1.1e-2). The log shows the empty-sphere (atom 1) axis taken as -z at `nsp = 3` after step 1, where its small moment (0.003 muB) is negative; `nsp = 1` keeps +z. Controls: U = 0 (the same moment stays positive, 0.0186) is bit-identical at `nsp = 1` and `nsp = 3`; `nsp = 2` with SOC held at zero is identical to `nsp = 1`; `nsp = 3` with `density_policy = 'constrained_spiral'` is identical to `nsp = 1` (all atom moments, 4 steps).
- **Measured 2026-11-14, `magbeta` control (same deck, `nsp = 3`, default `density_policy = 'relaxed_reference'`, `magbeta(1:3) = 0` in `&mix`, which the docs say keeps the axes fixed; final-tree binary, 4 steps):** max over 112 signature quantities against `nsp = 1` 1.51e-8 (tolerance 1e-7), empty-sphere moments 0.003076, 0.004828, 0.00532, 0.005258 muB, identical to `nsp = 1` to the printed digits, empty-sphere axis +z at every step. With the default `magbeta` (1.0) the same deck gives 2.62e-2, empty-sphere moments 0.003076, 0.030757, 0.031473, 0.031206, and the empty-sphere axis -1.000000 (z) at every step. So the departure comes from the axis update of `relaxed_reference`, not from the `nsp = 3` spinor route.
- **Not verified:** why `relaxed_reference` goes wrong once the axis of a site flips at `nsp = 3` (the AF bulk tests with mom +z, -z are unaffected); whether the empty-sphere moment sign change is what matters or the flip of any near-zero moment. Same family as the ferromagnet-like drift noted in `docs/source/theory/lda_u_workflow.rst` for the `nsp = 1` file convention.

### dE/dU of the routed total energy against E_Hub/U: bulk bcc Fe within 0.41%, B2FeCo impurity 9.7% off (untriaged) — 2026-11-13
- **Verified (J = 0, so E_Hub is linear in U and dE_Hub/dU at fixed P is E_Hub/U; central differences of `physical_total_energy` of fully converged runs, U = 1.8, 1.9, 2.0, 2.1, 2.2 eV, `local`, first order, `conv_thr` 1e-9, one thread, Release, gfortran 13, no OpenMP):**
  bcc Fe `nsp = 1` RS block (`tests/scf/cases/bulk/bccFe_hubbard_nsp1`, 71 to 102 steps, last Diff 1.1e-9 to 4.1e-9): FD 0.05419967 (h = 0.1) and 0.05424315 (h = 0.2) Ry/eV against E_Hub/U = 0.05442266 at U = 2, relative -4.1e-3 and -3.3e-3
  (criterion set before the runs: 5e-3; the documented base ASA residual is 1.4e-3 to 1.7e-3, so this is 2 to 3 times that residual, not within it).
  B2FeCo impurity (calctype I, `hubbard_u_impurity` varied on the cluster only, k-space Fe host converged at U = 2 and frozen, E_F fixed at -0.041385 Ry; 60 to 68 steps, last Diff 1.0e-9 to 2.1e-9): FD 0.05102494 (h = 0.1) and 0.05102763 (h = 0.2) against E_Hub/U = 0.04650623, relative +9.7e-2 (criterion 5e-3 not met). Independent of h.
- **Verified, one explanation tested:** at fixed E_F the cluster charge changes, N(Co + Fe-imp) 17.02607892 to 17.02018473 over U = 1.8 to 2.2 (dN/dU = -0.01474 e/eV); the term E_F dN/dU = +6.1e-4 Ry/eV removes 13% of the gap, leaving +7.7e-2.
- **Not verified:** the cause. Guesses, none tested: the embedded total energy (sum of `etot` over all types with a frozen host and fixed E_F) is not stationary in the cluster density to better than about 10%; an energy term that depends on U outside E_Hub; the impurity-form U path. The bulk number was not checked at `nsp = 3` or for J != 0, and no other cluster (surface) was run. Scratch drivers were not committed.
- **Verified, E_F mismatch in the impurity runs above:** those runs used the deck's `fermi = -0.041385` Ry (the `tests/scf/cases/impurity/B2FeCo_nsp1` fixture value), but the k-space Fe host they were embedded in (U = 2, J = 0, `local`, nsp = 1, converged in 60 steps, Diff 8e-10) has E_F = -0.084474 Ry, 43 mRy lower. `docs/source/theory/lda_u_workflow.rst` says a preflight rejects a deck E_F that differs from the host's by more than 1e-6 Ry; no such check exists in `source/` or `tests/` (grep for `preflight` and `C5.4`), and the runs started. The existing impurity tests (`test_impurity_nsp3_u.py` and others) use the same fixture deck with 4-step hosts; their nsp = 3 against nsp = 1 comparisons are not affected by it, their absolute physics may be.
- **Measured, impurity finite difference repeated with the host's E_F (-0.084474) and energy window (-1.0 to 0.5), 61 to 72 steps each, Diff 1.1e-9 to 1.4e-9:** FD 0.05151459 (h = 0.1) and 0.05151809 (h = 0.2) against E_Hub/U = 0.04780857, relative +7.75e-2 (was +9.7e-2); with E_F dN/dU = +1.26e-3 Ry/eV added (dN/dU = -0.01491 e/eV): 0.04906740, relative +4.75e-2 (was +7.7e-2). The cluster charge N(Co + Fe-imp) is 17.0039 at U = 2 (17.0231 with the mismatched E_F). So the E_F mismatch accounts for part of the gap, not all of it.
- **Not verified:** the remaining +4.75e-2. A bulk run at fixed E_F (bcc Fe nsp = 1, E_F = -0.083263, U = 1.8 to 2.2) did not converge in 130 to 150 steps (Diff 0.04 to 0.25), so no bulk number at fixed E_F exists.
- **Changed 2026-11-13:** `host_and_impurity` in `tests/ldau/test_impurity_nsp3_u.py` (used by `LdaUImpurityNsp3`, `LdaUClusterEnergy`, `LdaULocalNsp4Workflows`) now converges the k-space host (conv_thr 1e-10, 60 to 80 steps, about 30 s) and sets the impurity deck's `fermi` and energy window from it. Measured with the new fixture: `LdaUImpurityNsp3` nsp = 3 against nsp = 1 max |delta| 1.5e-9 (hoh 0), `LdaUClusterEnergy` impurity max |dE_Hub| 4.8e-10 Ry, `LdaULocalNsp4Workflows` all differences 0; local against spectral |dm| 1.6 muB (hoh 2.5) where it was 0.43 (0.18). Still on the old fixture (deck E_F -0.041385, 4-step host): `tests/ldau/test_impurity_hoh_u.py` (own `host_and_impurity`) and the stored-reference impurity rows of `reference_rows.py` (not changed: stored references are not re-baselined).
- **Measured, same finite difference for an Fe impurity in an Fe host (first order, hoh off, nsp = 1, block recursion, rc = 80, host = converged bulk at U = 2, E_F fixed at the bulk's -0.083263 Ry, `hubbard_u_general(2,3)` varied on the impurity, U = 1.8, 2.0, 2.2, 25 to 74 steps, Diff 1.2e-9 to 1.6e-9; bulk at the same rc and settings for comparison):** bulk FD 0.05424312 against E_Hub/U 0.05442266, relative -3.3e-3 (as at the other settings); impurity FD 0.05383704 against 0.05442260, relative -1.08e-2. At U = 2 the impurity state equals the bulk one (|dE_Hub| 1.2e-7 Ry, |dm| 8e-6 muB, |dN| 3.7e-6), so the embedding itself reproduces the bulk. The cluster charge still changes with U (dN/dU = -0.01685 e/eV); adding E_F dN/dU (+1.40e-3 Ry/eV) moves the prediction away from the FD (relative -3.7e-2), so the term that reduced the B2FeCo gap does not help here. The Fe-in-Fe gap is 3 times the bulk one and 7 times smaller than the B2FeCo one.
- **Not verified:** why B2FeCo (+7.75e-2 raw with the host E_F) differs from Fe in Fe (-1.08e-2). Untested guesses: an energy term between the two inequivalent cluster types (charge transfer, electrostatics) that is not stationary; the Co site's non-U response. `hoh` was not run on a cluster; on bulk bcc Fe it is routed and its finite difference is -2.5e-3 (U = 1.8/2.2), see `docs/validation/fixed_ldau/ENERGY_ACCOUNTING.md`. The first-order bulk at rc = 20 stops at iteration 1 in the s-occupation guard (q0 = 1.89, capacity 1), so the equals-bulk test's rc = 20 deck needs hoh.

## BdG (`post_processing = 'bdg'`)

### k-space solver: stopping rule, Tc finder and dOmega gaps — 2026-12-03
- **Verified by reading:** the decay warning (`source/bdg.f90:1190`) tests max|Delta| after mixing, while `bdg_converged`
  (`:1171`) uses max|Delta_new| before mixing, so a run can stop at |Delta| about tol without the warning; no test
  exercises the warning. With `tol_rel = 0` a slow decay near Tc stops on the absolute rule alone.
- **Verified by reading:** `bdg_find_tc` (`:1384`) assumes one crossing of 1 between `tc_min` and `tc_max`, uses the
  superconducting mu at every T, and the caller logs the same "Tc not bracketed" message whether the system is
  superconducting at `tc_max` or not at `tc_min` (`source/calculation_reciprocal.f90:694`). Unit case (2b) uses
  identical bands, so it reduces to the 1x1 case by construction.
- **Verified by reading:** the dOmega double counting uses the pseudoinverse of K, so Delta components outside the
  range of K (possible only through `delta_file`) are dropped without a message. **Suspected:** the 1e-10 tolerance of
  the BCS closed-form unit check applies to a difference of sums of order 0.1 Ry and may fail on another BLAS.
- **Verified by reading:** no external check of the (k, -k) halving at nonzero Delta with a complex or SOC H(k)
  (route (i) compares 1 and 2 ranks); `fs_refine` route check (h1) compares with the code's own 6^3 run; the defaults
  `tol_rel = 1e-5`, halving and spin-block decoupling are on with no way to turn them off; `fs_refine` screens only the
  cell centre while `bdg.rst` says any band within `fs_window`; `k_orb_scale` is in no test and `bdg.rst` still says
  K is the same for all m of a shell.
- **Reported by the developer's local GPU run (2026-12-04), not reproduced here:** on the k-space deck of the local
  GPU/CPU parity script, Anderson mixing (`anderson_m > 0`) drove Delta to about 1e-17 Ry, while linear mixing on the
  same deck kept a finite gap. Delta = 0 is always a fixed point, and Anderson mixing can converge onto it. Not checked:
  whether the "Delta decayed" warning fired in that run, and the deck settings.

### Real-space Chebyshev solver: coverage and scale — 2026-12-03
- **Verified (route (j) and `bdg.rst` hop table):** open clusters stop at physical temperatures (rc = 120 supports
  10 hops against 153 needed at 3000 K), so only fully periodic cells run. No test covers an inhomogeneous cell with
  `nmax > 0`, several recursion sites, SCF mixing (route (j) uses `max_iter = 0`), the Jackson kernel against the
  eps bound, or low T.
- **Reported by the developer's local run, not reproduced here:** halving the moment count (eps = 1e-3, 154 moments)
  gives max|dchi| 2.66e-8 against the route (j) tolerance 1.27e-6, so (j) does not detect a wrong moment count; the
  M_req unit check re-derives the formula (by construction).
- **Verified by reading:** the scale is not a guaranteed spectral bound: by default a 25-step Lanczos from the first
  recursion site, otherwise `hamiltonian%bounds`, which leave out `hall`. Spectra outside [-a, a] are caught by the
  moment guard at 1 + 1e-8. The docs still describe the scale as Gershgorin.
- **Verified by reading:** `dos_sigma`, `fs_refine` and `fs_window` are ignored without a message on this path, and
  dOmega is not computed. `edge_hops` (`source/bdg_chebyshev.f90:727`) stops one hop earlier than needed.
  **Suspected:** a small periodic cell whose neighbour vectors map to the same site leaves an empty slot and stops
  with "increase rc".
- **Reported by the developer's local run (2026-12-04), untriaged:** a hand-built two-site deck (simple-cubic `file`
  lattice with two Fe atoms, periodic 6x6x6 cell, `ntype = 2` with type 2 unused) stops on the moment-overflow guard
  with max|mu| = 1.36e28 at a = 4.87 Ry, M = 1128, on the CPU. The deck is the main suspect: a is 4.87 Ry against
  1.32 Ry for primitive bcc Fe. Not checked: a known-good two-site deck, and the k-space band width of the same deck.

### GPU paths and duplicated code — 2026-12-03
- **Verified by reading:** the batched k-space loop runs only with an active device (`source/bdg.f90:1034-1038`); on a
  CPU build the "gpu O2xb" unit case takes the normal path, so the batch chunk indexing is only exercised on GPU hosts.
  No test runs the real-space GPU path.
- **Verified by reading:** a final k chunk with one matrix switches the cuSOLVER strategy and reallocates the device
  workspace twice per pass (`source/cuda/reciprocal_cuda.cpp:507-512`).
- **Verified by reading, cleanup candidates:** 15 hand-written `zheev`/`zgeev` calls in `bdg.f90` instead of
  `hermitian_eigensystem`; a separate Chebyshev SCF loop, matrix-free pairing signs and three scale routes in
  `bdg_chebyshev.f90`; k-space C interfaces re-declared in `bdg_gpu.f90`; `ctx%device` written but never read.
- **Measured (cloud container, 4 cores, `ctest -L '^quick$' -j4`):** `UnitBdg` took 7.5, 11.6 and 13.4 s and once
  timed out at 30 s; alone it takes 2.6-3.0 s. Not diagnosed beyond load from the parallel quick tier.

## Input reading and output findings

### `control%print_state` writes uninitialised values — 2026-11-15
- **Read:** `source/control.f90` `print_state` copies the object into the namelist locals before `write(nml=control)` but never copies `recur`, `lmax`, `random_vec_num`, `cond_ll`, `cond_calctype`, `linear_in` or `linear_out`; it also calls `close(newunit)` at the end on the `unit=` and stdout paths, where `newunit` was never opened. `print_state_formatted` omits the same keys.
- **Verified:** no caller of `control%print_state` exists in `source/` or `tests/` (latent).
- **Proposal:** copy the missing keys and drop the final `close`; about 10 lines.

### `cond_calctype` is never validated — 2026-11-15
- **Read:** `check_all` in `source/control.f90` does not check `cond_calctype`; the `select case` blocks in `source/recursion_transport.f90` (`loop_over`, about line 963) and `source/conductivity.f90` (about line 562) have no `case default`, so a value other than `'per_type'` or `'random_vec'` leaves `loop_over` undefined and the run continues.
- **Proposal:** a fatal check in `check_all`; about 4 lines.

### `&reciprocal total_electrons` is read and discarded — 2026-11-15
- **Read:** `source/reciprocal_lifecycle.f90` `build_from_file` lists `total_electrons` in the namelist but neither seeds the local from the object before the read nor copies it back; the constructor always recomputes it from the valence charges. A value given in a deck is ignored.
- **Proposal:** either wire it through (changes behaviour for decks that set it) or remove the key.

### `explicit_texture` moment directions are frozen after the first build — 2026-11-15
- **Read:** `prepare_explicit_texture_moments` in `source/hamiltonian_build.f90` returns early once `texture_moments` is allocated with at least `kk` columns; the array is only deallocated in the destructor and `restore_to_default`. Later SCF updates of `potential%mom` do not reach the Hamiltonian or CCOR in this mode.
- **Verified:** no deck in `example/` or `tests/` sets `magnetic_representation = 'explicit_texture'`.

### `debug_hamiltonian_lsham.txt` is written unconditionally for an f basis — 2026-11-15
- **Read:** `source/hamiltonian_build.f90` (about line 1174) opens `debug_hamiltonian_lsham.txt` with `status='replace'` whenever `norb == 16`, inside the loop over types, so every run with an f basis writes the file and only the last type survives.
- **Proposal:** remove the debug dump (changes the output files) or put it behind a flag.

### `example/bulk/B2Fe/input.nml` cannot run — 2026-11-15
- **Read:** the deck sets `hubbard_orb(1) = 'spd'` in `&hamiltonian`; `hubbard_orb` is not a key, and a bad `&hamiltonian` read is fatal (`source/hamiltonian_build.f90`, about line 495).
- **Proposal:** use the current Hubbard keys or remove the example.

### Quick-tier k-space and DOS examples fail with `ENABLE_SPGLIB=OFF` — 2026-11-15
- **Measured:** Release, MPI ON, `-DENABLE_SPGLIB=OFF`: 13 quick tests fail (`Example_k_space_scf_*`, `Example_density_of_states_bccFe*`), for example `Example_k_space_scf_bccFe_nsp1`: 9 of 18 values out of tolerance. Same 13 failures and counts at `origin/main_rc` (8d68cafb).
- **Not checked:** whether the difference is only the k-mesh reduction without spglib (references were made with spglib) or a defect.
- **Proposal:** decide whether these tests require spglib (skip them when it is off) or need spglib-off references; the developer owns that choice.

### `fort.*` files written by legacy routines — 2026-11-16
- **Measured:** after a quick-tier run, `build_base/Testing` holds `fort.800` (136 directories), `fort.805` (135), `fort.99` (28), `fort.120` (8) and `fort.1122`/`fort.2122`/`fort.4122` (16, `recursion_haydock.f90` `recur_b`, one file per rank). Writers: `lattice_lifecycle.f90` (800), `lattice_cluster.f90` (805), `exchange.f90` (99), `charge.f90` (120), `recursion_haydock.f90` (1122+). All pre-AI; kept deliberately.
- **Proposal:** remove or put behind a flag; developer decision.

### `kspace_ham_order = 'second'` without `hoh` builds the first-order H(k) silently — 2026-11-16
- **Read:** `source/reciprocal_fourier.f90` (about line 154): `second_order = this%use_second_order .and. this%hamiltonian%hoh .and. allocated(this%hamiltonian%eeo)`; with `hoh = .false.` an explicit `'second'` falls back to first order without a message.
- **Proposal:** stop with a fatal (or warn) when `'second'` is requested without `hoh`; developer decision.

### Namelist keys read but not used — 2026-11-16
- **Read (grep, docs review):** about 25 keys are read into the type and only echoed (`nml%add`, `print`), e.g. `&control` `idos`, `mext`, `lrot`, `incorb`, `nlim`, `svac`, `blockrec`, `partype`, `terminator`, `conca`, `concb`, `ruban`, `do_cochg`, `do_asd`, `asd_jij`; `&self` `mix_all`, `mixmag`, `mixmag_all`, `magnetic_mixing`, `freeze`, `rigid_band`, `all_inequivalent`, `orbital_polarization`, `init`, `ws`, `rb`; `&mix` `var`; `&sd` `integrator`, `nt`, `t_i`, `t_f`. The docs now say "read but currently not used".
- **Proposal:** remove the keys with their deck entries, or wire them in; developer decision.

### Conductivity comments name the Jackson kernel; the code uses Lorentz (lambda = 6) — 2026-11-16
- **Read:** `source/conductivity.f90` about lines 327-339 describe a Jackson kernel; line 391 (`jackson_kernel`) is commented out and line 392 calls `lorentz_kernel(..., 6.0d0)`.
- **Proposal:** correct the comments (or restore Jackson if Lorentz was a debugging change); developer decision.

### Stale PL on the k-space route under MPI (fixed) — 2026-11-19
- Fixed in 101c8985 (`bands%calculate_pl` now shares `potential%pl`; Fermi level differed between serial and 2 or 3 ranks on diamond Si, nstep = 3).
- **Open, read not run:** `replay_fixed_u_m0_moments` (rank 0 only, fixed-U trace) calls `calculate_pl`, which now contains a collective (MPI_ALLREDUCE of PL); with the trace enabled and more than one rank it would hang.

### Fixed-U k-space trace writes only rank 0's k slice under a distributed mesh — 2026-11-20
- **Read, not run:** `source/ldau_diagnostics.f90` `write_fixed_u_kspace_trace` (about lines 1634-1769) returns on `rank /= 0` and loops over the local k points only (`k_global_index(ik)` maps them to global indices), so with the distributed tetrahedron/Blochl mesh the trace would hold rank 0's slice. Not checked with more than one rank. **Proposal:** gather the per-k data on rank 0 (`gather_k_columns`) or document the trace as serial-only; developer decision.

### Spglib structure and reciprocal basis read `lattice%a` by rows, `lattice%cr` as fractional (fixed) — 2026-11-20
- Symptom: wrong magnetic group and reciprocal vectors for non-symmetric `a` (2-atom hcp P1 instead of P-6m2 #187; bcc supercells stopped in the B1 capacity guard); fixed in 21ac899b, 7b1bacbb, 9aee418e, c5b1017a (tests `UnitSymmetryInit`, `UnitReciprocalVectors`, case `bccFeSkew3`).

### LdaURefKsBulkNsp2SocUTilted: max |delta| 6.71e-10 against tolerance 1e-10, also with the unchanged main binary — 2026-11-19
- **Measured:** `reference_rows.py ks_soc_u2_x` gives 6.71e-10 with main and with this branch (the row sets `use_symmetry_reduction = .false.`); the stored reference is not from this platform. **Not checked:** a `ks_soc_u2_x.linux-x86_64.json` variant (not written).
- **Measured 2026-11-28 (cloud container, gfortran 13.3, Release, MPI ON):** 6.47e-10, identical at `c6e1bb4` and `09bfa1f`.

### lmax_basis = 3: L_d, L_f, `hcpx` n = 16 and the strux `cy` table were wrong (fixed in part) — 2026-11-19
- Fixed in 9e38c42b, 59d55f9d, 260827e5 (L matrices, `hcpx`, `cy`, k-space symmetry at lmax = 3; checks `UnitOrbitalRotation`, `UnitStruxLmax3PairBlocks`).
- **Open:** f-f SOC prefactor is 0 in `build_lsham`; the `norb == 16` debug dump is its own entry above; no quick-tier deck runs lmax = 3 through U (`validate_fixed_u_scope` aborts it).

### dos_method = 'blochl': corner weights and Bloechl correction implemented, formula awaits developer check — 2026-11-20
- Implemented in e066cd6b, 079e5770, c29d5450 (paper PRB 49, 16223 Eqs. B, C, 22; test `UnitTetraCornerWeights`); the developer has not signed off.
- **Measured, not diagnosed:** bcc Fe 4x4x4, 1 step: the projected-DOS normalisation factor printed by `project_dos_orbitals_tetrahedron` is 1.804459 (nsp 1) and 2.343681 (nsp 4, moment along x) for `'tetrahedron'`, 1.000000 for `'blochl'`. Suspect (unverified): the `'tetrahedron'` branch skips tetrahedra with two equal corner energies (`abs(e_i - e_j) < TOL` cycle), `'blochl'` keeps them.

### Projected-DOS group average cannot remove the tetrahedron noise of antiferromagnetic nsp = 3 decks — 2026-11-20
- **Measured** (scratch decks, tetrahedron 8x8x8, symmetry on): AF Fe2, moments +-z or +-x, nsp = 3: 48 operations, 0 time-reversal-combined; `magneticdos.out` global m along the moment axis peaks at 4.1 and 4.7 states/Ry (up peak about 50) and is not changed by `symmetrize_projected_dos`. With nsp = 4 (16 operations, 8 time-reversal-combined) total m is 0.00000 in every row.
- **Read, not run:** the stored group (nsp = 1, 3) keeps only operations that map a site onto a site with the same moment vector, so no sublattice-exchanging operation (translation combined with time reversal) is in it. **Proposal (not started):** return that operation from `setup_magnetic_symmetry`; size not estimated.

### Per-atom atomic SCF amplifies input changes of 1e-14 to 1e-12..1e-7 in the next step — 2026-11-20
- **Measured** (hcp and bcc scratch decks, same binary): a 1e-14 change in `ql` after step 1 gives 1e-12 to 1e-11 in `c`, `vl`, `ppar` and 6e-8 to 8e-7 relative in `*_out.nml` after step 2 (5.5e-2 for a 1e-13 change on bcc). `atomsc` stops at ITER = 56 with DRHO about 9.2e-7 just under TOL = 1e-6 (`self.f90` about line 3200); TOL = 1e-8 reaches the iteration cap and the noise remains. Path: `run_scf` -> `lmtst` -> `atomsc` + `POTPAR`. The cause inside them is not diagnosed.
- **Consequence:** sym-on against sym-off and serial against MPI comparisons beyond step 1 are meaningful only if the step-1 inputs are bitwise equal.

### hcp preset (`crystal_sym = 'hcp'`, k-space): site occupations differ and non-Hermitian H(k) (fixed) — 2026-11-20
- Fixed in 1aebcd47 (`primitive_basis_label` read `izp` instead of `iz`) and 35d78311 (truncated `a(:,2)`, `crd(:,2)` constants); `hcpFe` is the physical deck (alat 2.47 A, 1 step).
- **Open:** 2-step sym-on against sym-off residual 9.3e-8 absolute in `Fe_out.nml` (attributed, not separated, to the atomic-solver amplifier above), so the twins run 1 step. The former `hcpFe2_nsp1` pair was removed: with `symmetrize_spin_density`, the orbital rotation in `symmetrize_site_dm` or `symmetrize_projected_dos` made a no-op, both cases still passed; `hcpFe2_nsp4` covers hcp symmetry.

### hcpFe2 nsp = 4 twin: `magneticdos.out` differs between symmetry on and off (not compared by the case) — 2026-11-20
- **Measured** (be80d5c7, `Example_k_space_scf_tetra_hcpFe2_nsp4` vs `_nsp4_symon`, moment along x, 1 step): `Fe_out.nml`, `totaldos.out`, `projected_dos.dat`, `band_moments.dat` agree (1.6e-9 absolute or identical), printed `magneticdos.out` values differ by up to 2.4e-2 (symmetry-off up/dw split and `dos_my` about 1.6e-4 where symmetry-on prints 0.00000); the cases check it only through `min_lines`.
- **Not diagnosed.** Suspect (guess): tetrahedron-split noise in the symmetry-off magnetic DOS that the group average of the final per-site DOS (abd78639) removes.

### Example_bulk_bccFe_nsp2_block_hoh: output differs between identical runs of the same binary — 2026-11-21
- **Measured** (coordinator): same binary, fresh scratch dir, `OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`, `--force-serial`: `Fe_out.nml`, `Fe_scf.nml`, `totaldos.out`, `magneticdos.out`, `Fe_dos.out`, `Fe_orbital_dos.out`, `Fe_orbene.out`, `Fe_orbquadene.out`, `Fe_1_spinene.out`, `report.out` differ. On this branch etot -2541.98228230631 vs ...62041, `ql` differs by about 1e-14; on main (adc3318) etot differs by up to 4.9e-10 absolute.
- **Correction (measured):** the harness is not single-threaded: `run_test.py` passes the case's `omp_threads` (2 here, also `sd_smoke`) to `run_binary.sh`, which overrides `OMP_NUM_THREADS`. With `omp_threads` = 1, 3 runs are byte-identical (timing files `testrun.log`, `str.out`, `report.out` excluded). Cases without `omp_threads` (nsp3/nsp4 bccFe, fccCu001 hoh, B2FeCo hoh, Pt2MnGa) and the chebyshev case are identical in 2 runs.
- **Cause (measured):** `reduction(+:SUMM)` with `schedule(dynamic, 100)` in `hop_b_hoh` and `hop_b` (`recursion_haydock.f90`): iteration-to-thread assignment, hence partial-sum order, varies between runs. With `schedule(static)` the 2-thread case and `sd_smoke` (no hoh, 2 threads) are byte-identical over 5 and 4 runs; the 2-thread result differs from the 1-thread result.
- **Open (measured, not fixed):** at 4 threads, 4 runs still differ (3 reductions, incl. `crecal_b`, combine thread partials in arrival order). A fixed-order reduction would be needed; not started.
- **Consequence:** byte-compare baselines must use `omp_threads` = 1 for these cases, or exclude them.

### Inertia output differs between identical runs (OpenMP); finite-difference d²B/dE² — 2026-11-25
- **Measured** (local copy of `triad_bccFe_damping` with `do_inertia = T`, pairs (1,1), (1,3), (2,9), same binary): with default threads, `allinertias.out`, `inertia-energy.out` and `example-{real,imag}.out` differ between two runs; `alldampings.out` differs by at most 2e-21. With `OMP_NUM_THREADS=1` two runs are byte-identical. The summed kernel in `inertia-energy.out` is about 1e-14 for bcc Fe (cancellation), so its run-to-run difference is of the same size as the value.
- **Not diagnosed:** which OpenMP reduction in the Green-function fill varies (compare the `hop_b`/`crecal_b` entry above). `calculate_moment_of_inertia` takes `d²B/dE²` by a 3-point difference divided by `edel**2`, which magnifies last-bit differences in `B = G_ij + G_ji^dagger`.
- **More stable options (proposals, not started):** (1) fixed-order reductions in the Green-function fill (also needed by the entry above); (2) analytic energy derivatives instead of differences: from the Chebyshev moments (derivative of the T_n series) on the recursion route, from the poles 2/(E - e_n + i eta)^3 on the Lehmann route; (3) a Cauchy-integral derivative on a circle of radius about eta in the upper half plane, which averages instead of differencing; (4) at least, report the kernel in absolute units with a noise floor instead of a relative value.

### Damping and inertia: no test covers nonlocal pairs — 2026-11-25
- `Triad_triad_bccFe_damping` and `Val08DampingInertia` use only the on-site pair (1,1). Not covered: nonlocal alpha_ij, pairs with different first atoms i (the energy-resolved total sums all pairs with their own prefactors), a k<->l swap in `torque_trace` (all tensors in the bcc Fe decks are symmetric), `lmax /= 2`, MPI. Skipped by developer decision for now.

### Torque operator omits the orbital-polarization terms of H_so — 2026-11-25
- With `orb_pol = .true.`, `build_lsham` adds `rac*lz_loc*Lz` to the spin-diagonal blocks of H_so; `torque_operator_collinear` leaves them out, so T = [sigma, H_so] holds only without `orb_pol`. Kept out by developer decision (2026-11-25). The signed-SOC mismatch and the `prefac` carry-over listed here before are fixed.

### Exchange kernels form dense products with the diagonal d_matrix — 2026-11-25
- **Read, not run:** `dGdG_Jnc`, `dGdG_Dnc`, `dGdG_Anc` (`exchange.f90`) multiply by `d_matrix` (diagonal) with `matmul` and recompute the same `matmul(di, G)` / `matmul(dj, G)` inside their k/l loops (`dGdG_Anc` forms 8 products per (k,l)). **Proposal (deferred):** scale rows by the diagonal, form each product once, take traces as `sum(P*transpose(Q))` as in `torque_trace` (about 60 lines; changes results at rounding level).

### Contour inter-site Green function halves self-pairs (i == j) — 2026-11-25
- **Read, not run:** the eta (complex-contour) branch of `calculate_intersite_gf_core` (`green_block.f90`) applies `gij = 0.5*[(y1 - y2) - i(y3 - y4)]` to every pair. For a self-pair only slot 1 is filled (unit seed; slots 2–4 are skipped by `recur_b_ij` / `chebyshev_recur_ij`), so `gij = gji = 0.5*G_ii`, provided slots 2–4 hold zeros (not checked). The real-mesh branch special-cases i == j (`gij = gji = g0(:,:,:,1)`).
- The one-shot routes (`intersite_mode = 'one_shot'`) return G_ii and the contour branch applies the same 0.5 for i = j to match the pairs route. No contour test uses a self-pair. Proposal: copy the real-mesh special case into the eta branch (a few lines).


### Exchange two-index outputs differ in the last bits with OpenMP (pairs route) — 2026-11-25
- **Measured:** triad exchange deck, Chebyshev, `intersite_mode = 'pairs'`, `OMP_NUM_THREADS = 4`, two identical runs: `dij.out` (a `-0.000000` sign), `dijso/dijfo/dijparts/jijparts/aijparts.out` and the full-precision pair lines differ by up to 3.7e-15; `jij.out` is identical. With `OMP_NUM_THREADS = 1`, and with `one_shot` at 4 threads, the runs were bit-identical. Not diagnosed.

### PAOFLOW exchange input: pair list before `ntype`/`ct` fails to read — 2026-11-25
- **Observed, not triaged:** in `tests/postproc/cases/paoflow/bccFe_exchange/input.nml`, placing `njij`/`ijpair` before `ntype`/`ct` in `&lattice` gives "Invalid &lattice namelist, iostat=5010"; placing them after works.

### Orbital basis audit: in-shell order and basis mismatches — 2026-11-27
Measured basis (Hamiltonian export blocks rotated by the cubic symmetries, fit to 2e-15; `hcpx`/L matrices transcribed): H, G, `ldm`, H(k) and `nonlocal_dm*.out` use complex harmonics, within each shell m = +l..-l, functions (-1)^m Y_lm (Condon-Shortley); two-centre blocks are built in real cubic order (s | x y z | xy yz zx x2-y2 3z2-r2) and converted once by `hcpx('cart2sph')`. Comments, contracts and export metadata that state "m increasing" or plain Y_lm disagree with the matrices (docs only).

#### `ROTMAT` orbital block is conj(D) for azimuth != 0 (local_axis)
- **Measured (operator level, scratch program):** for D = ROTMAT(alpha, beta, 0) and R = Rz(alpha) Ry(beta), D L_i D^H - sum_j R_ji L_j (L from `math.f90` through `hcpx`) is 0 for alpha = 0 and 1.7 to 2.5 for alpha != 0 (y axis, (111), (1,2,3)); D^H (L.sigma) D - L.sigma reaches 4.0; the spin part is correct (<1e-16). Conjugating the orbital block (or reversing M with (-1)^(M+M')) gives <1e-15 at all angles.
- **Measured (end to end):** bcc Fe, nsp = 4, `local_axis = .true.`, nstep = 1: Eband changes by <= 3e-10 Ry with the corrected D; inferred cause: conj(D) = C2y D C2y^H and C2y is a symmetry of bcc. Not covered by any test or example. Low-symmetry cells (e.g. in-plane moments in Mn3Sn) not run.
- **Also observed, not triaged:** with `local_axis = .true.`, nsp = 4, moments exactly along x, y, z or (111) print NaN global spin moments and NaN density axes in `bands%calculate_moments` (not for (1,2,3)/sqrt14); for generic directions the printed global moment stays along local z. Separate task for the NaN path.
- **Fixed:** the orbital block is conjugated (`UnitRotmatOrbital`: residual 8.9e-16 at four angle pairs, 4.0 before); bcc Fe nsp = 4, `local_axis = T`, (1,2,3)/sqrt14, lld 21: Eband -1.9978245975 before, -1.9978245973 Ry after.

#### ACBN0 / SC-U contract the real-Gaunt Coulomb tensor with the spherical-basis density matrix
- **Measured (scratch program, code tensors):** `Coulomb_mat` (real harmonics) contracted directly with a generic Hermitian d-shell n given in the code's basis differs from the basis-consistent contraction (n -> real harmonics -> back) by 0.24 Ry max (Frobenius ratio 0.11); its potential is not rotation covariant (residual 0.14 against 7e-14 consistent, 2e-15 for the fixed Liechtenstein path `Coulomb_mat_spherical`). Cubic-symmetric or m <-> -m symmetric diagonal n hide it (5e-14). Sites: `hamiltonian_hubbard.f90` ACBN0 form (~414-499), `bands.f90` SC-U (~380). Experimental paths. Proposal: transform n (and V back) with the unitary between the two bases, or use `Coulomb_mat_spherical`.
- **Fixed:** both sites use `Coulomb_mat_spherical` with the fixed path's index convention; the ACBN0 guard against complex n is removed. `UnitAcbn0Covariance` (Rz(alpha), Ry(pi), products; generic complex Hermitian n): residual 5e-16 after, 1.6e-3 before (real n, Ry(pi); complex n stopped at the guard). Full rotations are not covariant by design: ACBN0 renormalises with the diagonal of n. The contraction added to `hub_pot` before the overwrite in the ACBN0 branch has no effect on the result. SC-U has no routine a test can call; unchanged by a test.

#### `paoflow2rs` reader takes its file in the spherical basis without saying so
- **Measured (bcc Fe round trip):** `build_from_paoflow_opt` copies the 7-column file into `ee` unchanged. Fed the code's own legacy export (`rs_tb_paoham.dat`, real cubic order) it permutes the d orbitals (orbital DOS differences up to 11 states/Ry; total DOS and E_F unchanged); fed the same blocks in the spherical basis it reproduces the native run exactly. The `effective_import` legacy (cubic + `cart2sph`) and canonical (spherical) importers reproduce the native orbital DOS exactly. The basis of external PAOFLOW files is not documented in the repo. Proposal: document the expected basis, or convert on read like the legacy effective importer.

#### `disp_matrix` (real cubic order) used with spherical-basis Green functions in `calculate_jijk`
- **Measured (scratch call):** for a displacement along z, `disp_matrix` couples s-z, x-zx, y-yz, z-3z2 (cubic order, indices (1,4), (2,7), (3,6), (4,9)), which violate dm = 0 if read as the code's basis; after `hcpx('cart2sph')` all elements obey the selection rules. The f block (lmax = 3) is in real m order, not the structure-constant f order, and `hcpx` does not fix it. `udisp_matrix` uses transpose, not conjugate transpose. `calculate_jijk` has no caller (no driver dispatches it; no deck sets `njijk`). Proposal: convert in `disp_matrix`'s callers when the route is revived.
- **Fixed (l <= 2):** `calculate_jijk` builds U in the cubic basis (`hcpx` before and after `udisp_matrix`) and stops with a fatal for lmax > 2. `UnitJijkDispBasis` calls `udisp_matrix` and the conversion for a z displacement: elements with Delta m /= 0 are 1.6e-16 after, 1.55 before. `calculate_jijk` itself still has no caller and was not run.

#### Smaller items
- `Coulomb_mat_spherical` callers label the shell m = -l..l by index against descending storage; inferred (not run) to be harmless because the Liechtenstein tensor is invariant under m -> -m with (-1)^m.
- `lattice_strux.f90:1519` comment says the Ylm order is changed; the map `ip` is the identity.
- Not triaged: `bands%calculate_projected_green` (`bands.f90:2474`) accumulates `g0(i,i) - g0(i+spin_off,i+spin_off)` into `g0_z(i,j)` inside the j loop (same for `g0_x`, `g0_y`), so the value does not depend on j; may be intentional.
