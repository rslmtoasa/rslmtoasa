.. _keywords/hamiltonian_parameters:

===================================================
Hamiltonian Parameters (&hamiltonian Namelist)
===================================================

Overview
========

The ``&hamiltonian`` namelist controls how the TB-LMTO Hamiltonian is
assembled: the operator form (two-centre vs. H-O-H), the combined-correction
(CCOR) terms, Hubbard :math:`+U`/:math:`+V` corrections, spin-spiral / local-axis
options, and Hamiltonian export. It is read by
``hamiltonian%build_from_file`` (``source/hamiltonian_build.f90``).

.. note::

   The Hubbard :math:`+U`/:math:`+V` keywords (``hubbard_u``, ``hubbard_j``,
   ``hubbard_v``, ``hubbard_u_potential_form``, and the impurity/general
   variants) are documented alongside the workflow that uses them — see
   :ref:`theory_lda_u_workflow`. This page covers the Hamiltonian *form* and
   correction switches. Hubbard inputs in this namelist are given in **eV**;
   internal storage is in Ry.

Hamiltonian form
================

hoh
---

**Type:** Logical

**Default:** ``.false.``

**Purpose:** Use the "H-O-H" (overlap-corrected, three-centre) form of the
Hamiltonian operator instead of the plain two-centre form.

**Notes:**

- Changes the operator applied in the recursion — the fast Chebyshev and
  block-Lanczos kernels implement a dedicated two-sweep (bond + onsite + hop)
  ``hoh`` path.
- The k-space Fourier assembly also branches on ``hoh``.

**Related code:** ``source/hamiltonian_build.f90``, ``source/chebyshev_fast.f90``

**See also:** :ref:`theory/recursion_method`

local_axis
----------

**Type:** Logical

**Default:** ``.false.``

**Purpose:** Build the Hamiltonian in a per-site local spin-quantization axis
(for non-collinear magnetism).

orb_pol
-------

**Type:** Logical

**Default:** ``.false.``

**Purpose:** Add orbital-polarization corrections to the Hamiltonian to enhance
orbital magnetism.

Combined correction (CCOR)
==========================

The combined correction restores accuracy lost by the ASA at higher energies
by adding second-order correction blocks to the Hamiltonian
(``source/hamiltonian_ccor.f90``). On the k-space route the Bloch-summed
``Hcc_2c(k)`` term is added when ``ccor_2c = .true.`` (see
:ref:`theory/kspace_modes`).

ccor_2c
-------

**Type:** Logical

**Default:** ``.false.``

**Purpose:** Enable the two-centre combined-correction term.

.. warning::

   CCOR is experimental with fewer than three physical periodic directions.
   The program warns at initialization and keeps the selected operator.
   This applies to standard and tapered sums. Check the retained range and
   screening radius separately before interpreting spectra. The Madelung
   backend is independent of this option.

**Example:**

.. code-block:: fortran

   &hamiltonian
      ccor_2c = .true.
   /

ccor_sum
--------

**Type** Character string. The default is ``'standard'``.

``'standard'`` keeps the unweighted two-centre blocks. The experimental
``'radial_cosine'`` prescription tapers the complete CCOR pair block over
the outer half of a physical sphere. It requires strict ``surface_scalar``
CCOR, two periodic directions, a B calculation with one class per site,
``periodic_nc`` in global axes and fitted or sigma ``strux_lib`` screening
with Sdot. This is a finite model. Check cutoff and solve-radius sensitivity
before interpreting observables.

ccor_radius
-----------

**Type** Real, in Å. The default is 0. Supply a positive value only with
``ccor_sum='radial_cosine'``. The value cannot exceed the bare hopping
radius ``sqrt(r2)``, which must match ``ct(1)``. Choose a hopping radius
between shells. A missing image requires a larger electronic replica.
Repeat both settings on restart. Neither one changes Madelung selection.

ccor_elin
---------

**Type:** Real (Ry)

**Default:** ``0.0``

**Purpose:** Linearization energy about which the combined correction is
expanded.

ccor_vmt_mode
-------------

**Type:** Character string

**Default:** ``'surface_scalar'``

**Allowed values:** ``'surface_scalar'``, ``'vmad_scalar'``, ``'pair_surface'``

**Purpose:** Selects how the muffin-tin zero / potential shift entering the
combined correction is evaluated. An invalid value is fatal at namelist read.

ccor_debug / ccor_strict
------------------------

**Type:** Logical

**Default:** ``.false.`` / ``.false.``

**Purpose:** ``ccor_debug`` emits additional CCOR diagnostics; ``ccor_strict``
enforces stricter consistency checks on the CCOR inputs.

Spin-spiral / non-collinear
===========================

- ``q_ss`` (real(3), default ``[0,0,0]``) — spin-spiral wavevector, in
  Cartesian units of :math:`2\pi/\text{alat}` (``q_ss=0.5`` along a cubic
  axis is the zone boundary at :math:`\pi/\text{alat}`).
- ``theta_ss`` (real, default ``0``) — spin-spiral cone angle, degrees in
  the namelist (converted to radians internally).
- ``magnetic_representation`` (character, default ``'periodic_nc'``) — selects
  ``'periodic_nc'``, ``'gbt_single_q'``, or ``'explicit_texture'`` independently
  of whether recursion or reciprocal space solves the resulting operator.

  .. warning::

     ``q_ss`` is only read by ``'gbt_single_q'`` (as the bond gauge phase) and
     ``'explicit_texture'`` (as the site-dependent moment direction). Under the
     **default** ``'periodic_nc'`` it is stored and never used, so a spiral
     sweep would return the same collinear answer at every ``q``. Setting a
     nonzero ``q_ss`` without selecting one of the two spiral representations
     is therefore **fatal** at ``build_bulkham``; the two live interpretations
     are different physics (the gauge trick versus the real-space texture it is
     compared with), so the code names all three exits rather than guessing.
     ``theta_ss`` alone does not trigger it: a cone angle at ``q = 0`` is a
     global spin rotation and is energy-invariant without SOC.
     ``post_processing='frozen_magnon'`` selects ``'gbt_single_q'`` itself and
     is unaffected.
- ``v_alpha`` / ``v_beta`` (real(3), default ``[1, 0, 0]``) — directions of the output / input
  velocity operators of the linear response (the bond vectors are projected on them).
- ``pol_alpha`` / ``pol_beta`` (character, default ``'z'``) — spin, orbital or
  multipole component of the linear-response output / input operator.

Both solvers consume the same linked real-space operator; reciprocal space
always uses the ordinary Fourier transform. The old ``gbt_kspace`` input
(a deprecated, no-op compatibility flag from before ``magnetic_representation``
existed) was removed in WP10 — select ``magnetic_representation='gbt_single_q'``
explicitly instead.

Hamiltonian export
==================

export
------

**Type:** Character string

**Default:** ``'none'``

**Allowed values:** ``'none'``, ``'python'``, ``'rs2pao'``

**Purpose:** After building the real-space Hamiltonian, optionally write it to
disk in a PAOFLOW-compatible format (the same "legacy7" record layout that
``post_processing = 'paoflow2rs'`` reads back).

**Notes:**

- ``'python'`` writes ``<base>_paoham.dat`` via ``export_rs_tb_all``.
- ``'rs2pao'`` writes via the ``rs2pao`` path.
- ``'none'`` disables export; any other value is silently ignored (no export).

**Related code:** ``source/hamiltonian_paoflow_io.f90``,
``source/calculation.f90::pre_processing_bravais()``

**See also:** :ref:`code_structure`

Provenance
==========

- **Definition:** ``source/hamiltonian.f90::type hamiltonian``
- **Namelist:** ``source/include_codes/namelists/hamiltonian.f90``
- **Reading:** ``source/hamiltonian_build.f90::build_from_file()``

Spectral bounds and velocity scaling
====================================

.. list-table::
   :header-rows: 1
   :widths: 34 10 18 38

   * - Key
     - Type
     - Default
     - Meaning
   * - ``bounds_algorithm``
     - character
     - ``'none'``
     - Spectral bounds of the Chebyshev scaling: ``'none'`` (use ``energy_min``/``energy_max``),
       ``'gershgorin'``, ``'hgamma'`` or ``'sturm'`` (H(Gamma) estimate with Gershgorin
       fallback), ``'both'`` (envelope of both), or ``'lanczos'`` (30 Lanczos steps of the
       applied Hamiltonian, real-space recursion). See :ref:`theory/recursion_method`.
   * - ``bounds_scaling``
     - real
     - 1.05
     - Symmetric widening factor applied to the selected interval; values ``<= 0`` use
       1.05.
   * - ``velocity_scale(itype)``
     - real (ntype)
     - 1.0
     - Scale factor of the velocity operators per atom type; a bond uses the larger of
       its two types.

Hamiltonian export and import
=============================

.. list-table::
   :header-rows: 1

   * - Key
     - Default
     - Meaning
   * - ``export``
     - ``'none'``
     - Enables output. In either real-space scope, ``'rs2pao'`` writes
       ``rs2paoham.dat`` and ``'python'`` writes ``rs_tb_paoham.dat``.
       Both also write ``rs_tb.tb`` and ``rs_tb.meta``. Both enabled values
       write ``rs_tb.kspace`` in reciprocal scope.
   * - ``export_scope``
     - ``'auto'``
     - ``'periodic'`` writes cell translations. A repeating sheet can be
       exported and imported in this form with a single cell along each open
       direction. ``'cluster'`` writes the exact
       finite graph and its periodic images. ``'kspace'`` writes native
       reciprocal matrices. Auto selects compact bulk for ordinary bulk
       operators, cluster for replicas with open directions, surfaces, interfaces, impurities and explicit
       textures, and reciprocal output for GBT single-q. Use explicit
       ``'cluster'`` to preserve an entirely open bulk cluster.
   * - ``effective_import``
     - ``'auto'``
     - Input format for ``conductivity_import``, ``dos_import`` and
       ``exchange_import``. ``'auto'`` uses ``rs_tb.tb`` when present
       and otherwise reads a seven-column payload. ``'canonical'`` reads
       ``rs_tb.tb``. ``'legacy'`` looks for ``paoham.dat``,
       ``rs2paoham.dat`` and ``rs_tb_paoham.dat`` in that order.
       Paired formats require the matching ``rs_tb.meta``. ``'external'`` uses
       a seven-column file for the explicit input cluster and writes its
       metadata if absent.

See the :download:`Hamiltonian export and import manual <../../HAMILTONIAN_EXPORT.md>`
for file conventions and worked examples.

See Also
========

- :ref:`theory/kspace_modes` - CCOR on the k-space route
- :ref:`theory_lda_u_workflow` - Hubbard :math:`+U`/:math:`+V` inputs
- :ref:`keywords/control_parameters` - recursion / GPU switches
