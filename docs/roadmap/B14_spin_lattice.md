# B14 — Perturbative spin–lattice coupling in real space

**In progress.** The perturbative derivation is complete. Implementation
and material tests are planned for the same release as [B13](B13_rixs.md)
on `rixs_sl_ivan`.

**Goal.** Compute the spin–lattice tensor from the equilibrium Green function.
For a pair i ≠ j, a and b label transverse spin directions in fixed local frames.
The perturbation u moves atom k along Cartesian direction μ. The result is
the first derivative of the projected exchange, `Γ_ij,k^{abμ} = ∂J_ij^{ab}/∂u_k^μ`.
[B12, section 3](B12_couplings.md) obtains this derivative by displacing
atoms. Use that route for independent checks under matching assumptions.

## 1. Define the reference and differentiate the Hamiltonian

- [ ] **14.1 Fix conventions.** Start with collinear bcc Fe without spin–orbit
  coupling (SOC). Freeze the radial potentials, ASA radii, screening parameters
  and Fermi energy. Check the sign and factor of two on a ferromagnetic dimer
  using `E = −½ Σᵢ≠ⱼ eᵢᵀ Jᵢⱼ eⱼ` over ordered pairs. Report Γ in mRy/Å.
- [ ] **14.2 Identify the operator used by recursion.** Trace one exchange pair
  through `source/exchange.f90` and the Hamiltonian action. Compare a small
  dense matrix with that action, checking the overlap sign and the order
  retained in `h`, `−hoh` and `+hohoh`. Use that same order throughout.
- [ ] **14.3 Differentiate the geometry.** With orbitals moving with the atoms,
  differentiate the bare structure constants S⁰ at fixed neighbours. Compare
  each orbital block with S⁰ rebuilt at opposite displacements, including s–pμ.
- [ ] **14.4 Differentiate screening.** For fixed screening α, apply
  `(I − S⁰α)⁻¹ (∂u S⁰) (I − αS⁰)⁻¹` in that order. Compare with numerical
  derivatives of screened blocks on a test where S⁰ and α do not commute.
- [ ] **14.5 Build the vertices.** Let x and y be small spin rotations at i
  and j. Differentiate every retained factor of H to obtain Hx, Hy, Hu,
  Hxy, Hxu, Hyu and Hxyu. Check the mixed derivatives against independent
  rotations and displacements on a small Hermitian model.

## 2. Evaluate the response at equilibrium

- [ ] **14.6 Recover the reference exchange.** With `G = (zI − H)⁻¹`, integrate
  `Tr(G Hxy + G Hx G Hy)` using the imaginary part divided by π up to the
  fixed Fermi energy. Check `J = −∂²Ω/(∂x ∂y)` by varying both spins in the
  model grand potential Ω.
- [ ] **14.7 Differentiate J.** Apply `∂u G = G Hu G` to each propagator and
  differentiate each vertex in 14.6. Test all six terms on a three-site model
  with nonzero mixed derivatives. Retain diagonal Green blocks for k = i or j.
- [ ] **14.8 Check representation equivalence.** Compare the total Γ in a
  fixed basis with explicit translation vertices and a co-moving basis with
  the displacement in S. In the fixed basis, check the derivative of the
  local spin vertex when k = i or j. Count each displacement once. Test exact
  basis transformations first, then measure angular and Hamiltonian truncation errors.
- [ ] **14.9 Connect to real-space recursion.** For selected triplets (i,j,k),
  recover the required complex Green blocks and compare with dense inversion.
  Converge the energy grid, recursion depth, terminator, cluster and vertex
  range. Write the pair, displaced site, spin axes, direction and Γ with units.

## 3. Validate on bcc Fe and a single substitution

- [ ] **14.10 Check three displacement cases.** For k = i, k = j and a third
  site, rebuild J independently at ±δ for δ = 0.02, 0.01 and 0.005 Å.
  Compare `[J(+δ) − J(−δ)]/(2δ)` with Γ. Look for a fourfold error decrease
  per halving before noise dominates. Use absolute errors near zero.
- [ ] **14.11 Match the physical approximation.** Use the same contour and
  frozen Hamiltonian for both sides of 14.10. The existing
  [sECA calculation](../slc_finite_displacement.md) shifts the Madelung
  potential. Isolate that shift or include its derivative before comparing.
  Use self-consistent ECA separately to measure relaxation effects.
- [ ] **14.12 Test symmetries.** Exchange i and j and transpose the spin block.
  Check symmetry-forbidden components and the raw sum `Σₖ Γ_ij,k^{abμ} = 0` for
  rigid translation of the entire system, including the environment and empty
  spheres. Track the residual as the response radius grows.
- [ ] **14.13 Measure cost.** Compare time and peak memory with sECA for the
  same pairs, perturbations and accuracy. Separate the initial equilibrium
  calculation from the cost of each additional displacement direction.
- [ ] **14.14 Test a defect.** Compare pristine and Co-substituted Pd/Fe/Ir(111)
  (one Co replacing Fe) after validating SOC vertices, or use Co in bcc Fe
  without SOC. Converge each equilibrium state. For the same distortion
  `u = Qv`, compare
  `∂J_ij/∂Q = Σₖμ Γ_ij,k^μ v_k^μ` with displaced calculations. A distance-only J(r)
  predicts zero response when only a third site moves.
- [ ] **14.15 Check a physical observable.** Form the angular Hessian C with
  on-site terms and off-site blocks −J. For a normalized spin pattern w,
  compare `wᵀ(∂C/∂Q)w` with the slope in Q of
  `[E(+θw,Q) + E(−θw,Q) − 2E(0,Q)]/θ²` from independent electronic energies.
  Halve θ to check convergence before interpreting the impurity effect.
