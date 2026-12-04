.. _theory/bdg_chebyshev_gpu_spec:

====================================================================
Bogoliubov–de Gennes: Real-Space Chebyshev (Stage 3) & GPU (Stage 4)
====================================================================

This specification defines the real-space Chebyshev (Kernel Polynomial Method, KPM)
Bogoliubov–de Gennes (BdG) solver (Stage 3) and the GPU acceleration contract for
both k-space and real-space BdG (Stage 4).

.. contents:: Contents
   :local:
   :depth: 2

1. Real-Space Chebyshev BdG (Stage 3)
=====================================

1.1 Real-Space Nambu Hamiltonian in the Cubic Basis
---------------------------------------------------

In ``rslmtoasa``, the real-space normal-state LMTO-ASA Hamiltonian blocks
(``hamiltonian%ee``, ``hamiltonian%hall``, ``hamiltonian%lsham``) are stored in the
complex spherical-harmonic basis :math:`Y_{lm}` with block size
:math:`n_b = 2 n_{\text{orb}}` (:math:`n_{\text{orb}} = 9` for *spd*, :math:`n_b = 18`).

The Stage 1–2 BdG pairing potential :math:`\Delta_{i,L}` is defined in the real cubic
orbital basis :math:`|i, L, \sigma\rangle` obtained via the unitary ``sph2cart``
transform :math:`H_{\text{cubic}} = V^\dagger H_{\text{sph}} V` (``hcpx(..., 'sph2cart')``).
Transforming the compact on-site and hopping blocks into the real cubic basis once before
the BdG self-consistency loop yields:

- On-site blocks :math:`H_{ii}^{\text{cubic}} \in \mathbb{C}^{n_b \times n_b}`
- Hopping blocks :math:`H_{ij}^{\text{cubic}} \in \mathbb{C}^{n_b \times n_b}` (:math:`j \in \mathcal{N}(i)`)

In the Nambu basis :math:`\Psi_i = (c_{i,1..n_b},\, c^\dagger_{i,1..n_b})^T \in \mathbb{C}^{2 n_b}`
at each cluster site :math:`i \in \{1, \dots, N_{\text{sites}}\}`, the real-space BdG
Hamiltonian is:

.. math::

   (H_{\text{BdG}})_{ij} =
   \begin{pmatrix}
     H_{ij}^{\text{cubic}} - \mu \delta_{ij} I & \delta_{ij}\,\boldsymbol{\Delta}_i \\
     \delta_{ij}\,\boldsymbol{\Delta}_i^\dagger & -(H_{ij}^{\text{cubic}})^* + \mu \delta_{ij} I
   \end{pmatrix}
   \in \mathbb{C}^{2 n_b \times 2 n_b}

where the on-site spin-singlet pairing block is:

.. math::

   (\boldsymbol{\Delta}_i)_{L\uparrow,\, L\downarrow} = +\Delta_{i,L}, \qquad
   (\boldsymbol{\Delta}_i)_{L\downarrow,\, L\uparrow} = -\Delta_{i,L},

and zero for all other orbital/spin pairs. Because :math:`H_{\text{BdG}}` is constructed
directly in the real cubic basis, the hole block is strictly :math:`-(H^{\text{cubic}})^* + \mu I`
with no extra orbital time-reversal conjugation required, and :math:`H_{\text{BdG}}` is
manifestly Hermitian and particle–hole symmetric (:math:`\mathcal{C} H_{\text{BdG}} \mathcal{C}^{-1} = -H_{\text{BdG}}`).

1.2 Spectral Rescaling
----------------------

Because the spectrum of :math:`H_{\text{BdG}}` is symmetric about :math:`E = 0`, the shift
is identically :math:`b = 0`. The rescaled Hamiltonian is:

.. math::

   \tilde{H} = \frac{H_{\text{BdG}}}{a}, \qquad \|\tilde{H}\|_2 < 1.

The half-width :math:`a > 0` is chosen from the explicit keyword ``cheb_scale`` (if
:math:`> 0`), or automatically from the Gershgorin / spectral bound of
:math:`H^{\text{cubic}} - \mu I` plus :math:`\max|\Delta|` with a 5% safety margin:

.. math::

   a = 1.05 \left( \max_i \sum_{j} \|H_{ij}^{\text{cubic}} - \mu \delta_{ij} I\|_\infty + \max_{i,L}|\Delta_{i,L}| \right).

If ``hamiltonian%bounds`` or ``&energy`` bounds are tighter and strictly bracket
:math:`H^{\text{cubic}} - \mu I`, those may be used instead; Gershgorin guarantees
:math:`\|\tilde{H}\|_2 < 1` unconditionally without divergence.

1.3 Light-Cone Double-Trick Chebyshev Recurrence
------------------------------------------------

For each inequivalent site :math:`i \in \{1, \dots, N_{\text{rec}}\}`, let
:math:`|\Phi_0\rangle = |i\rangle \otimes I_{2 n_b}` be the block starting state
(:math:`2 n_b` columns). The three-term Chebyshev recurrence is:

.. math::

   |\Phi_1\rangle = \tilde{H} |\Phi_0\rangle, \qquad
   |\Phi_{m+1}\rangle = 2 \tilde{H} |\Phi_m\rangle - |\Phi_{m-1}\rangle \quad (m = 1, \dots, N_{\text{step}}).

Using the standard double-trick (matching ``recursion_chebyshev.f90``), each step produces
two matrix moments :math:`\mu_k^{(i)} = \langle \Phi_0 | T_k(\tilde{H}) | \Phi_0 \rangle \in \mathbb{C}^{2 n_b \times 2 n_b}`:

.. math::

   \mu_0^{(i)} = \langle \Phi_0 | \Phi_0 \rangle = I_{2 n_b}, \qquad
   \mu_1^{(i)} = \langle \Phi_0 | \Phi_1 \rangle,

.. math::

   \mu_{2m}^{(i)} = 2 \langle \Phi_m | \Phi_m \rangle - \mu_0^{(i)}, \qquad
   \mu_{2m+1}^{(i)} = 2 \langle \Phi_m | \Phi_{m+1} \rangle - \mu_1^{(i)}.

A dynamic light-cone mask ``active(site)`` restricts the SpMV to sites reachable within
:math:`m` hops of site :math:`i`, matching the O(:math:`N_{\text{mom}}`) scaling of
``cheb_moments_legacy``; on a finite cluster the masked recursion gives the same moments as the unmasked one.

1.4 Direct Fermi-Dirac Density & Anomalous Pairing Extraction
-------------------------------------------------------------

The Nambu density matrix at site :math:`i` is:

.. math::

   P^{(i)} = \langle i | f_T(H_{\text{BdG}}) | i \rangle
   = \begin{pmatrix} P_{ee}^{(i)} & P_{eh}^{(i)} \\ P_{he}^{(i)} & P_{hh}^{(i)} \end{pmatrix},
   \qquad f_T(E) = \frac{1}{e^{E/(k_B T)} + 1}.

Expanding :math:`f_T(a x)` on :math:`x \in [-1, 1]` in Chebyshev polynomials with damping
kernel :math:`g_m` (Jackson, Lorentz, or none):

.. math::

   P^{(i)} \approx \sum_{m=0}^{M-1} (c_m g_m)\, \mu_m^{(i)}, \qquad
   c_m = \frac{2 - \delta_{m,0}}{N_q} \sum_{j=0}^{N_q-1} f_T(a \cos\theta_j) \cos(m\theta_j),

where :math:`\theta_j = \pi(j + \tfrac{1}{2}) / N_q` and :math:`N_q = \max(4 M, 4096)`
(Gauss–Chebyshev quadrature; :math:`c_0 = \frac{1}{2}` and :math:`c_{2k} = 0` for all even
:math:`m \ge 2`).

From :math:`P^{(i)}`, the observables in the Stage 1–2 conventions are:

.. math::

   n_{i,\sigma} = \sum_{L=1}^{n_{\text{orb}}} \text{Re}\, P_{ee}^{(i)}(L\sigma, L\sigma),

.. math::

   \chi_{i,L} = \frac{1}{2} \Big[ P_{eh}^{(i)}(L\downarrow, L\uparrow) - P_{eh}^{(i)}(L\uparrow, L\downarrow) \Big].

The singlet antisymmetrization enforces :math:`\chi_{\uparrow\downarrow} = -\chi_{\downarrow\uparrow}`
explicitly and agrees identically with ``bdg_accumulate`` (where
:math:`\chi_{i,L} = \sum_\nu u_\nu(i,L\uparrow) v_\nu^*(i,L\downarrow)(1 - f_T(E_\nu)) = -P_{eh}^{(i)}(L\uparrow,L\downarrow)`).

1.5 Electron-Projected Superconducting LDOS
-------------------------------------------

On the output energy grid :math:`E_k \in [-W, W]` (relative to :math:`\mu`, :math:`|E_k| < a`),
the local electron-projected superconducting DOS at site :math:`i` is:

.. math::

   \rho_i(E_k) = \frac{1}{\pi \sqrt{a^2 - E_k^2}}
   \sum_{m=0}^{M-1} (2 - \delta_{m,0})\, g_m\, \text{Re}\,\text{Tr}_{ee}\!\big(\mu_m^{(i)}\big)\, T_m(E_k / a),

where :math:`\text{Tr}_{ee}(\mu_m^{(i)}) = \sum_{p=1}^{n_b} \mu_m^{(i)}(p, p)`.

1.6 Namelist Contract (``&bdg``)
--------------------------------

The following optional keywords are added to ``&bdg`` (all defaults preserve Stage 1–2
k-space behavior):

- ``solver`` (character, default ``'kspace'``): ``'kspace'`` or ``'chebyshev'``.
- ``cheb_moments`` (integer, default ``0``): total number of Chebyshev moments :math:`M`
  (:math:`M = 0` uses :math:`M_\mathrm{req}`, the even ceiling of :math:`a \ln(10^6)/(\pi k_B T)`).
  Must be even, :math:`\ge 4` and :math:`\ge M_\mathrm{req}` when positive; :math:`M/2` hops must
  stay inside the cluster (keywords/bdg.rst, Real-space Chebyshev solver).
- ``cheb_kernel`` (character, default ``'jackson'``): damping kernel
  (``'jackson'``, ``'lorentz'``, or ``'none'``).
- ``cheb_scale`` (real, Ry, default ``0.0``): explicit spectral half-width :math:`a`
  (:math:`\le 0` selects the automatic Gershgorin bound).

1.7 Verification Criteria (Stage 3)
-----------------------------------

1. **Finite-cluster reference (``UnitBdg`` subcase ``cheb``):**
   On a 4-site real-space cluster with hopping, Zeeman exchange splitting, spin-orbit
   coupling, and site-inhomogeneous :math:`\Delta_i`, compare ``bdg_rs_cheb_site_moments`` +
   ``bdg_rs_cheb_reconstruct`` (200 moments, no kernel, :math:`k_BT = 0.05` Ry) against LAPACK
   diagonalization of the full :math:`(2 N_{\text{sites}} n_b)` Nambu matrix, which the test
   builds itself (``ed_bdg_matrix``, not ``bdg_assemble``):
   - :math:`\max |\chi_{\text{cheb}} - \chi_{\text{ED}}| / \max|\chi_{\text{ED}}| < 10^{-11}`
   - :math:`|N_{\text{cheb}} - N_{\text{ED}}| < 10^{-11}`
2. **End-to-End Bulk Route Check (``BdgRouteCheb``, check ``(j)`` of ``tests/bdg/route.py``):**
   Run ``post_processing = 'bdg'`` with ``solver = 'chebyshev'`` on a periodic 8x8x8 ``bccFe``
   cell at 3000 K (``cheb_kernel = 'none'``, :math:`M = M_\mathrm{req}`) against k-space on the
   Gamma-centred 8^3 mesh: :math:`|N|` within :math:`18 (4/\pi) 10^{-6} + 10^{-10}` and
   :math:`\chi` within :math:`(4/\pi) 10^{-6} + 10^{-12}`; 1-rank vs 2-rank consistency, finite
   :math:`\Delta`, ``bdg_dos.dat`` row count; an open ``rc = 25`` cluster and an explicit
   ``cheb_moments`` below :math:`M_\mathrm{req}` stop with their messages.

2. GPU Acceleration Contract (Stage 4)
======================================

2.1 K-Space Batched Eigensolver GPU Path
----------------------------------------

- Controlled by ``&reciprocal reciprocal_backend = 'cuda'`` (reusing the existing
  ``source/cuda/reciprocal_cuda.cpp`` infrastructure).
- Batches local k-points into chunks of :math:`2n \times 2n` Hermitian BdG matrices (the
  batched path does not use the collinear spin-block decoupling of the CPU path) and solves
  them on GPU via ``cusolverDnZheevjBatched`` (for :math:`n \le 32`) or
  ``cusolverDnXsyevBatched`` (for :math:`n > 32`), with ``cusolverDnZheevd`` for single
  matrices.
- Accumulates :math:`\chi`, :math:`N`, and DOS from the returned eigenpairs using the
  same reduction and mixing path as CPU.

2.2 Real-Space Chebyshev GPU Path
---------------------------------

- Controlled by ``&control gpu_plugin = .true.``; always fp64 (``gpu_precision`` is
  ignored for BdG). Extends ``source/cuda/rsrec_gpu.cu`` to Nambu block size :math:`2 n_b \le 36`
  (covering *spd* Nambu blocks within the 48 KB default shared-memory limit), running the
  three-term Chebyshev SpMV and double-trick moment contractions on device with one CUDA
  context per solve and one Hamiltonian upload per iteration pass.
- Beyond ``nmax`` the device holds one on-site block per type, built from the first
  recursion site of that type, while the CPU path gives every recursion site its own
  :math:`\Delta`. The run stops when a recursion site beyond ``nmax`` is not the first of its
  type (``bdg_rs_gpu_delta_ok``); raise ``nmax`` to cover the recursion sites.
- Reuses CPU ``bdg_cheb_fermi_coeffs`` and ``bdg_rs_cheb_reconstruct`` on the small
  :math:`(2 n_b \times 2 n_b \times M)` moment tensor transferred back to host.

2.3 Fallback & Parity Requirements
----------------------------------

- K-space: when built without ``ENABLE_CUDA_RECIPROCAL``, or when no CUDA device can be used
  (device choice as in the reciprocal CUDA backend, including ``RSLMTO_CUDA_DEVICE``), the
  CPU path runs with a warning; a failed cuSOLVER call stops the run.
- Real space: ``gpu_plugin = .true.`` follows every other ``gpu_plugin`` route
  (``rsrec_cuda_backend``): a build without ``ENABLE_CUDA_PLUGIN``, no usable device, or a
  failed device call stops the run.
- Parity against CPU:
  :math:`\max|\Delta_{\text{GPU}} - \Delta_{\text{CPU}}| / \max|\Delta| \le 10^{-11}`.
