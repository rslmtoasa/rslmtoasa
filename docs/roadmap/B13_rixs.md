# B13 — Resonant inelastic X-ray scattering (RIXS)

**In progress** on `rixs_sl_ivan`. The [first routines in math.f90](https://github.com/rslmtoasa/rslmtoasa/blob/e31a5880e71b8f598cf6ef0e73e64580e52dd591/source/math.f90#L1055-L1235)
cover part of the dipole and Slater calculations. The convergence driver is a stub.

**First target.** Compute a local, polarization-resolved transition-metal
L₂,₃ (2p → 3d → 2p) spectrum directly from a converged RS-LMTO-ASA calculation.
Use Quanty only as an independent benchmark.

## 1. Local matrix elements

Use reduced radial functions `u(r) = r R_nl(r)` on the sphere of radius R.
For products A and B, integrate `A(r) B(s) min(r,s)^k / max(r,s)^(k+1)`
over both radii from 0 to R ([Slater convention, Eq. A6](https://doi.org/10.1103/PhysRevB.109.115126)).

- [ ] **13.1 Finish the two Slater routines.** Compile both in `math_mod`.
  Pass full quadrature weights to `slater_rk` and only `dr/di` to
  `slater_rk_mesh`. Apply the outer Simpson weights, including the final
  3/8 panel when needed. Test 101 points (Simpson 1/3) and 103 (mixed 1/3 and 3/8).
- [ ] **13.2 Check an exact integral.** On `0 ≤ r ≤ R` (bohr), set both
  products to `3r²/R³`. For `k = 0, 2, 4`, verify that both routines approach
  `18/[5R(k+3)]` Hartree under refinement. Double R and check that the value halves.
- [ ] **13.3 Distinguish direct and exchange terms.** Set `x = r/R`,
  `p = √(5/R) x²` and `d = √(7/R) x³`. With products `(p²,d²)`, check
  `F⁰_pd = 12/(11R)` and invariance under swapping the products. With
  `(pd,pd)`, check `G¹_pd = 10/(11R)`. Both results are in Hartree.
- [ ] **13.4 Implement and test the dipole.** With the 13.3 functions check
  `∫ d(r) r p(r) dr = √35 R/7`. For `C¹_q = √(4π/3) Y₁q` in the Condon–Shortley
  convention, check `dipole_angular(2,0,1,0,0) = 2/√15` and
  `dipole_angular(2,1,1,0,1) = 1/√5`. Require zero for `m_final ≠ m_initial + q`.

## 2. From the atomic sphere to the local Hamiltonian

- [ ] **13.5 Supply the orbitals.** For the selected absorber, obtain the
  reduced 2p core and 3d valence radials from the converged potential.
  Check their normalization on the ASA sphere and document the relativistic
  components, phase convention and energy units used.
- [ ] **13.6 Complete `slater_rk_converged`.** Keep `R = atom%potential%ws_r`
  fixed. Refine the logarithmic grid from N to 2N−1 points, recompute the
  radial solutions and weights, and require two successive changes below
  `max(atol, rtol × |Rᵏ|)`. Report N, the last change and any failure to
  converge. Label runs on interpolated orbitals as quadrature checks only.
- [ ] **13.7 Build the Coulomb matrices.** Compute F⁰, F², F⁴ for d–d and
  F⁰, F², G¹, G³ for p–d. Combine them with Gaunt coefficients and verify
  Hermiticity. Record bare values separately from any screening corrections.
- [ ] **13.8 Extract the one-electron terms.** Project the site Hamiltonian
  onto the five 3d orbitals and extract the crystal field. Add the 2p and 3d
  spin–orbit couplings once. Document how to avoid double counting DFT
  interactions. In an octahedral field without spin splitting or spin–orbit
  coupling, verify an e_g doublet and a t₂g triplet.
- [ ] **13.9 Build the multiplets.** Diagonalize the initial/final
  2p⁶ 3dⁿ and intermediate 2p⁵ 3dⁿ⁺¹ sectors. For Ni²⁺ (n = 8), check
  45 and 60 determinants, respectively, before symmetry reduction.

## 3. From absorption to a RIXS map

- [ ] **13.10 Check absorption first.** Construct the dipole operator for
  each polarization. Use the adjoint for the outgoing polarization in
  emission. Check that the summed absorption strengths equal the squared
  norm of the dipole-excited state.
- [ ] **13.11 Compute the Kramers–Heisenberg intensity.** For each final
  state, sum the complex paths with denominators `E_in + E_g − E_n + iΓ`
  before squaring. Use the core-hole half-width Γ and apply instrumental
  broadening separately. Check destructive interference between opposite
  amplitudes and the elastic peak at zero loss.
- [ ] **13.12 Benchmark and document a native run.** Provide a Ni L₃ input
  for NiO and a map of intensity versus incident energy and energy loss in eV.
  Compare peak positions and relative intensities with Quanty at identical
  parameters and geometry. Compare d–d peak separations with
  [NiO measurements](https://doi.org/10.1088/0953-8984/17/35/007) and list
  which inputs were computed, assumed or fitted.
