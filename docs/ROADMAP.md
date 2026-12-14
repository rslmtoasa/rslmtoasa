# RS-LMTO-ASA roadmap

Compact index of the B-item plans. Statuses were checked against the tree on
2026-10-11 for B4 and B11, and on 2026-10-03 for the rest; the Evidence column
says where each status comes from.

| ID | Title | Status | Evidence / plan |
|---|---|---|---|
| B1 | GBT fix + frozen magnons | Operator-level gates pass; G9 failed; converged small-q curvature not established. Single-sublattice frozen magnon implemented; multi-sublattice acoustic branch open | `docs/DECISIONS.md` (GBT, GBT re-audit); VAL-16 and VAL-17 (`docs/validation/` at tag `archive/fable_v4b_gbt-2026-11-05`); `tests/KNOWN_ISSUES.md`; restart spec `cleanup/gbt_kspace_restart_spec.md` (old tests at tag `gbt-campaign-archive-2026-10`) |
| B2 | k-space Green functions, two backends | Done, both gates signed | G-B2-1 and G-B2-2 (`docs/validation/` at tag `archive/fable_v4b-2026-11-05`); [reciprocal_green_convergence](validation/reciprocal_green_convergence.md) |
| B3 | Bloch spectral functions | Done; one unit test (`UnitBsfSumRule`), no example case or keyword page | — |
| B4 | Batched GPU eigensolver | Partial: a CUDA reciprocal backend (batched Hermitian eigensolver, strict-Lehmann contraction) since 2026-08-18, behind `ENABLE_CUDA_RECIPROCAL` (off by default), with four GPU tests. Batched inversion and the response's χ⁰ sums not started; not audited on `fable_v4b` | [plan](roadmap/B4_gpu_kspace.md); `docs/DECISIONS.md` (ACC); `source/cuda/reciprocal_*` |
| B5 | Route-agnostic post-processing via Lehmann | Done | [route-agnostic estimators](validation/route_agnostic_estimators.md) |
| B6 | Surface electrostatics | Done at narrower scope; gate open | `UnitMadl2dExhGuard`; [VAL-15](validation/VAL-15_MULTILAYER_VACUUM_ELECTROSTATICS.md) |
| B7 | Interfaces and vacuum leads | Done, with open items in `tests/KNOWN_ISSUES.md` | [VAL-14](validation/VAL-14_CU111_INTERFACE_MAPPING.md), [VAL-15](validation/VAL-15_MULTILAYER_VACUUM_ELECTROSTATICS.md) |
| B8 | k-space CPA + DLM | Not started | [plan](roadmap/B8_cpa_dlm_kspace.md) |
| B9 | Real-space CPA / DLM | Not started | [plan](roadmap/B9_rs_cpa_dlm.md) |
| B10 | DMFT self-energy provider API | Not started | [plan](roadmap/B10_dmft_sigma_provider.md) |
| B11 | Transverse spin response (RPA χ, magnons) | Collinear Juelich-d k-space response in the tree (`spin_response`), one or several sites per cell. Baseline verified (Stage 2); physical fidelity shown for bcc Fe and fcc Ni (Stage 3); antiferromagnet and ferrimagnet in the global spin frame (NC-1), run on the two-atom bcc Cr deck `tests/spin_response/cr_bcc` (static 32^3 and 64^3, dynamic 32^3 along Gamma-X-M-Gamma-R-X\|M-R); `_adiabatic.dat` also carries the force-theorem frequencies N U (I + chi0 U). Channels s, p, d, f (3c) and the experimental ALSDA kernel (3d) are in the tree; 3e is part of NC-1. NC-2 (SOC anisotropy gap) stopped as a negative result: the projected vertex biases the q = 0 gap at O(ξ²); SOC runs warn (DECISIONS, KNOWN_ISSUES). Next: NC-3 (DMI through magnon nonreciprocity), feasibility first. The first campaign (2026-08-09 to 2026-10-03) closed without a validated dispersion. Real-space static χ⁰_ij in the exchange pair loop (`do_chi0`, module `spin_response_rs`, 2026-11): d channel, nsp = 1 or 2, coefficient vertex on every route and Jülich vertex on the Chebyshev route, Goldstone diagnostics per atom type; consistency checks only, no independent reference. Next: R3a (adiabatic spectrum from the pair list) | `docs/DECISIONS.md` (spin response restart); tags `spin-response-baseline-v1`, `spin-response-stage3a`; implementation spec held by the developer (not committed) |
| B12 | Electron-phonon / electron-magnon couplings | Not started; the e–magnon part depends on B11 | [plan](roadmap/B12_couplings.md) |
| B13 | Resonant inelastic X-ray scattering (RIXS) | In progress on `rixs_sl_ivan` — dipole and Slater integrals partially implemented | [plan](roadmap/B13_rixs.md) |
| B14 | Perturbative spin–lattice coupling (∂J/∂u) | In progress — derivation complete, implementation planned alongside B13 on `rixs_sl_ivan` | [plan](roadmap/B14_spin_lattice.md) |
