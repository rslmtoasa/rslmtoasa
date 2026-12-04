.. _keywords/bdg:

=============================================
Bogoliubov-de Gennes pairing (&bdg)
=============================================

Overview
========

The ``&bdg`` namelist is read by ``post_processing = 'bdg'``. The route works on the frozen
k-space state: the k mesh (full Brillouin zone, ``k_offset = 0``) and the temperature come from
``&reciprocal`` (:ref:`keywords/reciprocal`; note ``temperature`` defaults to 300 K and must be
set below :math:`T_c`), the chemical potential :math:`\mu` from ``&energy``. The
on-site singlet gap :math:`\Delta_{iL}` is iterated with
:math:`\Delta_{iL} = \sum_{L'} K_{LL'}\,\chi_{iL'}`, where :math:`\chi_{iL}` is dimensionless
and ``lambda`` is an effective band-wide phenomenological pairing coupling in eV (calibrated to
reproduce the experimental gap, not the dimensionless Eliashberg :math:`\lambda_\mathrm{ep}`).
The namelist is optional; every key has a default, and a read error stops the run.

.. code-block:: fortran

   &calculation
      pre_processing = 'none'
      post_processing = 'bdg'
   /

   &bdg
      lambda(1, 1, 1) = 0.2
      lambda(3, 3, 1) = 0.5
      delta_seed = 1.0e-3
      mix = 0.3
      tol = 1.0e-6
      max_iter = 50
   /

Keys
====

.. list-table::
   :header-rows: 1
   :widths: 30 10 18 42

   * - Key
     - Type
     - Default
     - Meaning
   * - ``lambda(l+1, l'+1, t)``
     - real
     - 0.0 (eV)
     - Pairing coupling between shells l and l' of atom type t, array of size
       (lmax+1, lmax+1, ntype). Namelist rule: a section given one value sets only its
       first element, so ``lambda(1:3, 1:3, 1) = 0.5`` sets only ``lambda(1, 1, 1)``; write
       ``lambda(1:3, 1:3, 1) = 9*0.5`` or explicit entries.
   * - ``delta_seed``
     - real
     - 1.0e-3 (eV)
     - Starting gap, the same on every orbital whose row of K is nonzero.
   * - ``delta_file``
     - character
     - ``''``
     - Restart from a ``bdg_delta.dat`` written by an earlier run; takes precedence over
       ``delta_seed``.
   * - ``mix``
     - real
     - 0.3
     - Mixing damping factor (linear mixing when ``anderson_m = 0``, Anderson damping otherwise);
       must be above 0.
   * - ``anderson_m``
     - integer
     - 0
     - Anderson acceleration history depth (0 = plain linear mixing; e.g. 5 accelerates
       convergence near :math:`T_c`); must not be negative.
   * - ``tol``
     - real
     - 1.0e-6 (eV)
     - Absolute convergence threshold on :math:`\max|\Delta_\mathrm{new} - \Delta_\mathrm{old}|`
       (also the normal-state decay floor); must be above 0.
   * - ``tol_rel``
     - real
     - 1.0e-5
     - Relative convergence threshold on
       :math:`\max|\Delta_\mathrm{new} - \Delta_\mathrm{old}| / \max|\Delta_\mathrm{new}|`
       (0 disables the relative check); must not be negative.
   * - ``max_iter``
     - integer
     - 50
     - Maximum number of gap iterations; must not be negative. 0 does one pass at the given
       gap, for a DOS on a denser mesh.
   * - ``dos_window``
     - real
     - 0.01 (eV)
     - Half width of the energy window of the DOS around :math:`\mu`; must be above 0.
   * - ``n_dos``
     - integer
     - 401
     - Number of DOS energy points; at least 1.
   * - ``dos_sigma``
     - real
     - 1.0e-4 (eV)
     - Gaussian broadening of the DOS; must be above 0.
   * - ``fs_refine``
     - integer
     - 1
     - Adaptive Fermi-surface subdivision factor per reciprocal axis (1 = off; r > 1 subdivides
       coarse cells with any band within ``fs_window`` of :math:`\mu` into :math:`r^3` sub-points);
       must be at least 1.
   * - ``fs_window``
     - real
     - 0.1 (eV)
     - Half-width around :math:`\mu` used to select coarse k-cells for ``fs_refine``; must be above 0.
   * - ``solver``
     - character(16)
     - ``'kspace'``
     - BdG solver backend: ``'kspace'`` (k-space diagonalization) or ``'chebyshev'`` (real-space KPM recursion).
   * - ``cheb_moments``
     - integer
     - 0
     - Total number of Chebyshev moments :math:`M` for ``solver = 'chebyshev'`` (0 uses :math:`M_\mathrm{req}`, see `Real-space Chebyshev solver`_; positive values must be even, at least 4 and at least :math:`M_\mathrm{req}`, or the run stops).
   * - ``cheb_kernel``
     - character(16)
     - ``'jackson'``
     - Chebyshev damping kernel for ``solver = 'chebyshev'``: ``'jackson'``, ``'lorentz'``, or ``'none'``.
   * - ``cheb_scale``
     - real
     - 0.0 (Ry)
     - Explicit spectral half-width :math:`a` for ``solver = 'chebyshev'`` (0 selects the automatic Lanczos/Gershgorin bound).
   * - ``adjust_mu``
     - logical
     - ``.false.``
     - Adjust the chemical potential :math:`\mu` self-consistently during ``solver = 'kspace'`` BdG iterations to conserve :math:`N(\mu, \Delta) = N_{\text{normal}}`.
   * - ``write_triplet``
     - logical
     - ``.false.``
     - Write energy-resolved singlet and odd-frequency spin-triplet anomalous spectral functions to ``bdg_triplet.dat`` (``solver = 'kspace'`` only).
   * - ``find_tc``
     - logical
     - ``.false.``
     - Run the linearized-gap :math:`T_c` bisection driver over ``[tc_min, tc_max]`` and log the critical temperature (``solver = 'kspace'`` only).
   * - ``tc_min``
     - real
     - 0.1 (K)
     - Lower temperature bracket for ``find_tc``; must be above 0.
   * - ``tc_max``
     - real
     - 100.0 (K)
     - Upper temperature bracket for ``find_tc``; must be above ``tc_min``.
   * - ``tc_tol``
     - real
     - 1.0e-3 (K)
     - Temperature convergence tolerance for ``find_tc``; must be above 0.
   * - ``k_orb_scale``
     - real(norb, ntype)
     - 1.0
     - Optional non-negative per-orbital rank-1 scaling factor :math:`s_{L,t} \ge 0` applied as :math:`K_{LL',t} \leftarrow s_{L,t}\, K_{LL',t}\, s_{L',t}`. It weights individual orbitals of a shell; it cannot make :math:`K` differ between orbitals beyond this product form.

Pairing kernel
==============

The kernel is built from ``lambda``: :math:`K_{LL'} = \lambda(l(L)+1,\, l(L')+1,\, t)`, where
:math:`l(L)` is the shell of orbital L (s: 1, p: 2 to 4, d: 5 to 9, f: 10 to 16). It is the
same for all m of a shell. Values are read in eV and used in Ry.
Orbitals are in the real cubic order ``s | x y z | xy yz zx x2-y2 3z2-r2 | f``
(``theory/orbital_basis``), also in ``bdg_delta.dat``.

Real-space Chebyshev solver
===========================

The Chebyshev coefficients of the Fermi function decay as :math:`e^{-\pi k_B T m / a}`, where
:math:`a` is the spectral half-width used (``cheb_scale`` or the automatic bound, printed in the
log). ``cheb_moments = 0`` uses

.. math::

   M_\mathrm{req} = \text{even ceiling of } \frac{a \ln(1/\varepsilon)}{\pi k_B T}, \qquad \varepsilon = 10^{-6},

at least 4 (``cheb_fermi_eps`` in ``source/bdg_chebyshev.f90``). An explicit ``cheb_moments`` below
:math:`M_\mathrm{req}` stops the run. :math:`M` moments need :math:`M/2` hops from each recursion
site; if a site with a truncated neighbour shell (the open cluster edge) is closer than that, the
run stops. The moment guard stops the run when any :math:`|\mu_m|` exceeds :math:`1 + 10^{-8}`
(spectrum outside :math:`[-a, a]`).

Open clusters support few hops. Measured for bcc Fe (``r2 = 16``, one hop is about one lattice
constant; :math:`a = 1.32` Ry, 3000 K needs :math:`M_\mathrm{req} = 306`, i.e. 153 hops):

.. list-table::
   :header-rows: 1

   * - ``rc``
     - sites
     - hops to the edge
   * - 25
     - 1066
     - 5
   * - 40
     - 2108
     - 6
   * - 80
     - 5984
     - 8
   * - 120
     - 11016
     - 10

Low-temperature meV gaps need of order :math:`a/k_B T` moments (:math:`a/k_B T \approx 2\cdot 10^5` and
:math:`M_\mathrm{req} \approx 9\cdot 10^5` at 1 K for :math:`a = 1.32` Ry), which an
open cluster cannot supply. For bulk use ``solver = 'kspace'``. The real-space route is for
inhomogeneous systems; for bulk cross-checks use a periodic cluster (``pbc = .true.``,
``b1 = b2 = b3 = .true.``, ``n1``, ``n2``, ``n3`` in ``&lattice``), which has no truncated edge and
matches k-space on the commensurate Gamma-centred mesh (``tests/bdg/route.py`` check (j)).

Coupled Kohn-Sham-BdG SCF (``use_bdg = .true.``)
================================================

Setting ``use_bdg = .true.`` in ``&self`` (:ref:`keywords/scf_settings`) promotes the BdG solver
from frozen-potential post-processing into a full Kohn-Sham-BdG self-consistency loop inside
``self%run`` (implemented in ``source/self_bdg.f90``). At each outer SCF iteration:

1. A warm-started inner BdG solve converges the pairing field :math:`\Delta` and chemical potential
   :math:`\mu` (enforcing charge neutrality :math:`N(\mu, \Delta) = N_\mathrm{val}`) at the current
   normal-state Hamiltonian :math:`H^{(n)}`.
2. Normal-channel ASA band moments (:math:`q_0`, :math:`c_g`, :math:`q_2`), spinor moments
   :math:`\mathbf{m}_i`, and band energy are extracted from the converged BdG eigensystem
   (``solver = 'kspace'`` via ``bdg_compute_scf_moments``) or directly from the Nambu Chebyshev
   moments (``solver = 'chebyshev'`` via ``bdg_rs_cheb_scf_moments``, with no extra SpMVs).
3. The moments are mixed by ``self%mix`` and fed into the radial LMTO-ASA potential solver
   (``run_scf`` / ``atomsc``), updating the potential parameters and Hamiltonian for the next outer
   iteration until both the ASA potential and :math:`\Delta` converge jointly.

Upon convergence, ``bdg_delta.dat`` and ``bdg_dos.dat`` (plus optional ``bdg_triplet.dat``,
:math:`\Delta\Omega`, and :math:`T_c` for ``solver = 'kspace'``) are written on the final accepted
potential. Current scope guards: bulk (``calctype = 'B'``), collinear ``nsp = 1`` or ``nsp = 2``
(with SOC), Fermi-Dirac smearing (``dos_method = 'gaussian'``; ``'blochl'`` stops), no Hubbard U/V,
no GBT spiral, and ``k_offset = 0`` for ``solver = 'kspace'``.

