.. _theory/constraining_fields:

================================================
Constraining Fields for Non-Collinear Magnetism
================================================

Introduction
============

In non-collinear spin density functional theory, the local magnetization on each
atomic site is a three-dimensional vector :math:`\mathbf{m}_i` whose direction and
magnitude are both determined self-consistently.  For many applications — exchange
interaction calculations, spin-spiral total energies, or constrained spin-dynamics
simulations — it is necessary to **fix (or steer) the magnetization direction**
on one or more sites toward a prescribed reference direction
:math:`\hat{\mathbf{e}}_i^{\,\mathrm{ref}}`, while allowing the magnitude to
relax freely.

This is achieved by augmenting the Kohn-Sham Hamiltonian with a site-dependent
**constraining field** :math:`\mathbf{B}_i^{\,\mathrm{con}}`:

.. math::

   \hat{H} = \hat{H}_{\mathrm{KS}} + \sum_i \mathbf{B}_i^{\,\mathrm{con}} \cdot \hat{\boldsymbol{\sigma}}_i,

where :math:`\hat{\boldsymbol{\sigma}}_i` is the vector of Pauli matrices projected
onto site :math:`i`.  The field :math:`\mathbf{B}_i^{\,\mathrm{con}}` is updated
iteratively so that the self-consistent magnetization direction converges to
:math:`\hat{\mathbf{e}}_i^{\,\mathrm{ref}}`.

Frame and sign contract
=======================

``mom_in`` is the current Cartesian spin moment and ``mom_ref``
is the target direction. Methods 2 and 3 normalize the moment internally;
method 4 uses its transverse component and method 5 retains its magnitude.
Both are expressed in the spin frame used by the
onsite non-collinear Hamiltonian: the common Cartesian frame for ordinary
real-space and reciprocal calculations, and the corresponding local rotating
frame for GBT. The returned ``bfield`` is an energy coefficient in Ry, not a
Tesla-valued magnetic induction. The electronic block is assembled as

.. math::

   H_{\mathrm{spin}} = H_0\,\sigma_0 + \mathbf{B}^{\,\mathrm{xc}}\!\cdot\!\boldsymbol{\sigma}
                         + \mathbf{B}^{\,\mathrm{con}}\!\cdot\!\boldsymbol{\sigma}.

With this convention a positive :math:`B_z` raises the up block and favours a
negative electronic spin moment: the moment moves along :math:`-\mathbf{B}`.
All methods therefore use a restoring update, in which the field changes along
the transverse deviation of the output direction from the target; a moment
canted in +x produces a field coefficient in +x. The field is inserted once in the onsite ``m=1`` Hamiltonian block and is
then shared by RS recursion and reciprocal Fourier assembly. The value returned
as ``etcon`` by ``constrain`` is a controller merit value, not a variational
DFT contribution. It is reported as ``constraint_penalty_energy`` and kept
separate from the physical atomic DFT energy. The field expectation
:math:`\sum_i \mathbf{B}_i^{\mathrm{con}}\cdot\mathbf{m}_i` is exposed
independently as the band/eigenvalue bookkeeping diagnostic
``constraint_field_coupling_energy``.

For ``gbt_single_q``, the target and field are stored in the primitive
cell-independent rotating spin frame.  The onsite field has no translational
phase.  For an explicit commensurate supercell, a lab-frame site field is
reconstructed only for comparison or output as
:math:`\mathbf{B}_{na,\mathrm{lab}}^{\mathrm{con}}=\mathcal{R}[U_{na}]
\bar{\mathbf{B}}_a^{\mathrm{con}}`.

RS-LMTO-ASA implements four distinct algorithms for determining
:math:`\mathbf{B}_i^{\,\mathrm{con}}`, selected by the input parameter
``constraints_i_cons``.  They are described in detail in the sections below.

.. note::

   The constraining field enters the Hamiltonian in Rydberg units internally.
   A unit-conversion factor :math:`b_{2T} = 235298.924` converts the internal
   field to Tesla when needed for output.

----

Method 2 — Multiplier-style Penalty Controller (no orthogonalization)
=======================================================================

**Physical idea**

The simplest approach adds a controller merit value proportional to the squared deviation
of the unit magnetization vector from the reference direction:

.. math::

   E_{\mathrm{con}} = \frac{1}{2}\lambda_t \sum_i \left| \hat{\mathbf{m}}_i - \hat{\mathbf{e}}_i^{\,\mathrm{ref}} \right|^2,

where :math:`\hat{\mathbf{m}}_i = \mathbf{m}_i / |\mathbf{m}_i|` is the
normalised magnetization on site :math:`i`.

Because the moment moves along :math:`-\mathbf{B}` under :math:`+\mathbf{B}\cdot\boldsymbol{\sigma}`,
the constraining field is accumulated along the deviation (restoring update):

.. math::

   \mathbf{B}_i^{\,\mathrm{con}} \leftarrow \mathbf{B}_i^{\,\mathrm{con}} + \lambda_t\,\boldsymbol{\delta}_i.

**Implementation**

In each SCF iteration the error vector and penalty energy for site :math:`i` are:

.. math::

   \boldsymbol{\delta}_i &= \hat{\mathbf{m}}_i - \hat{\mathbf{e}}_i^{\,\mathrm{ref}}, \\[4pt]
   E_{\mathrm{con}} &\mathrel{+}= \frac{1}{2}\lambda_t \, |\boldsymbol{\delta}_i|^2.

Adaptive :math:`\lambda_t` update (end of iteration):

.. math::

   \lambda_t \leftarrow \min\!\left(1.2\,\lambda_t,\; 10^4\right)
   \quad \text{if } E_{\mathrm{con}} < 10^{-2},

ensuring the penalty strength grows whenever the constraint is well satisfied,
until it reaches a ceiling of :math:`10^4`.

.. note::

   For method 2 the constraining field is the restoring update
   in the Hamiltonian convention above; the ``bfield`` array carries the
   previous field into the next iteration.

**Code reference:** ``source/include_codes/abspinlib/constrain.f90``,
``i_cons == 2`` branch.

----

Method 3 — Multiplier-style Penalty Controller with Orthogonalization (:math:`\mathbf{B} \perp \mathbf{m}`)
===============================================================================================================

**Physical idea**

A known issue with the plain Lagrange approach is that the constraining field
may develop a component *parallel* to the local magnetization.  Such a
longitudinal component merely shifts the exchange splitting without changing the
moment direction, wasting iterations.

Method 3 projects the deviation of the output direction onto the plane
perpendicular to :math:`\hat{\mathbf{e}}_i`, updates the field along it, and
removes any longitudinal component of :math:`\mathbf{B}`, so that
:math:`\mathbf{B}_i^{\,\mathrm{con}} \perp \hat{\mathbf{e}}_i` at each step.

**Implementation**

.. math::

   \boldsymbol{\delta}_i &= \hat{\mathbf{m}}_i - \hat{\mathbf{e}}_i, \\[4pt]
   \boldsymbol{\delta}_i^{\perp} &= \boldsymbol{\delta}_i
     - \left(\boldsymbol{\delta}_i \cdot \hat{\mathbf{e}}_i\right)\hat{\mathbf{e}}_i, \\[4pt]
   \mathbf{B}_i &\leftarrow \mathbf{B}_i + \alpha\,\lambda_i\,\boldsymbol{\delta}_i^{\perp}, \qquad \alpha = 0.5, \\[4pt]
   \mathbf{B}_i &\leftarrow \mathbf{B}_i - \left(\mathbf{B}_i \cdot \hat{\mathbf{e}}_i\right)\hat{\mathbf{e}}_i, \\[4pt]
   E_{\mathrm{con}} &\mathrel{+}= \frac{1}{2}\lambda_i \, |\boldsymbol{\delta}_i^{\perp}|^2.

The update is restoring (see the sign contract above). :math:`E_{\mathrm{con}}`
is a controller merit value for diagnostics only, not part of the physical energy.

**Per-site gain** :math:`\lambda_i`. It starts at :math:`\min(\lambda_0, \lambda)` with
:math:`\lambda_0 = 0.02` Ry, where :math:`\lambda` is ``constraints_lambda``
(``&constraints``, default 5 Ry). After the first call, the secant estimate from
the last two calls is used:

.. math::

   \chi = -\frac{\Delta\boldsymbol{\delta}^{\perp}\!\cdot\Delta\mathbf{B}}
                {\Delta\mathbf{B}\cdot\Delta\mathbf{B}},
   \qquad
   \lambda_i = \min\!\left(\frac{1}{\chi},\; \lambda\right),

applied only if :math:`\chi > 0` and :math:`|\Delta\mathbf{B}|^2 > 10^{-24}`;
otherwise :math:`\lambda_i` is unchanged. Method 3 does not use :math:`\lambda_t`.

**Code reference:** ``source/include_codes/abspinlib/constrain.f90``,
``i_cons == 3`` branch.

----

Method 4 — PID Controller (AMN Non-Collinear Constraints)
==========================================================

**Physical idea**

The multiplier-style approaches update the field based only on the instantaneous
error (proportional control).  A **PID (Proportional-Integral-Derivative)** controller
uses three components to improve convergence speed and stability, especially for
slowly varying or oscillating moments:

- **P** (proportional): current error, provides restoring force.
- **I** (integral):   accumulated error history, eliminates steady-state offset.
- **D** (derivative): rate of change of error, provides damping.

**Implementation**

The error signal for site :math:`i` is the component of :math:`\mathbf{m}_i`
perpendicular to the reference direction :math:`\hat{\mathbf{e}}_i`:

.. math::

   \hat{\mathbf{e}}_i &= \frac{\hat{\mathbf{e}}_i^{\,\mathrm{ref}}}
                              {|\hat{\mathbf{e}}_i^{\,\mathrm{ref}}|}, \\[4pt]
   \mathbf{P}_i^{(n)} &= +\left[\mathbf{m}_i^{(n)}
     - \left(\mathbf{m}_i^{(n)} \cdot \hat{\mathbf{e}}_i\right)
       \hat{\mathbf{e}}_i\right].

The integral and derivative terms are accumulated/differenced across iterations:

.. math::

   \mathbf{I}_i^{(n)} &= \mathbf{I}_i^{(n-1)} + \mathbf{P}_i^{(n)}, \\[4pt]
   \mathbf{D}_i^{(n)} &= \mathbf{P}_i^{(n)} - \mathbf{P}_i^{(n-1)}.

The constraining field is then:

.. math::

   \mathbf{B}_i^{\,\mathrm{con}} = \lambda \left(
     1.30\, \mathbf{P}_i^{(n)}
     + 0.35\, \mathbf{I}_i^{(n)}
     - 0.10\, \mathbf{D}_i^{(n)}
   \right).

The PID gains :math:`(k_P, k_I, k_D) = (1.30, 0.35, -0.10)` were tuned
empirically for bcc Fe-type magnetic systems.

On the **first iteration** (when :math:`|\mathbf{P}_i^{(0)}| < 10^{-15}`) the
error is reduced by a factor of 10 to avoid an initial derivative overshoot.

The PID diagnostic energy is accumulated as the quadratic controller cost:

.. math::

   E_{\mathrm{con}} \mathrel{+}= \frac{1}{2}\lambda \, |\mathbf{m}_{\Delta,i}|^2.

**Code reference:** ``source/include_codes/abspinlib/constrain.f90``,
``i_cons == 4`` branch.

.. tip::

   Method 4's detailed legacy trace is opt-in through
   ``constraints_diagnostics``.  The same switch enables the machine-readable
   ``constraint_diagnostics.dat`` trace used for convergence audits.

----

Method 5 — Ma-Dudarev Approach
================================

**Physical idea**

The Ma-Dudarev scheme [#madudarev]_ provides a direct, physically motivated
update to the constraining field based on the instantaneous deviation of the
computed moments from the target, followed by Gram-Schmidt orthogonalization and
field mixing to control the step size.

**Implementation**

For each atom :math:`i` (skipped if :math:`|\mathbf{m}_i| < m_{\mathrm{thresh}} = 0.5`):

1. **Scale reference to match current magnitude:**

   .. math::

      \hat{\mathbf{e}}_i = \frac{\hat{\mathbf{e}}_i^{\,\mathrm{ref}}}
                                 {|\hat{\mathbf{e}}_i^{\,\mathrm{ref}}|}
                           \cdot |\mathbf{m}_i|.

2. **Compute raw constraining field:**

   .. math::

      \mathbf{B}_i^{\,\mathrm{new}} = \lambda_t \left(\mathbf{m}_i - \hat{\mathbf{e}}_i\right).

3. **Orthogonalize** (:math:`\mathbf{B} \perp \hat{\mathbf{e}}_i`):

   .. math::

      \mathbf{B}_i^{\,\mathrm{new}} \leftarrow \mathbf{B}_i^{\,\mathrm{new}}
        - \frac{\hat{\mathbf{e}}_i \cdot \mathbf{B}_i^{\,\mathrm{new}}}
               {|\mathbf{m}_i|^2}\, \hat{\mathbf{e}}_i.

4. **Mix with old field** (controls step size via :math:`\beta`):

   .. math::

      \mathbf{B}_i^{\,\mathrm{con}} = (1 - \beta)\,\mathbf{B}_i^{\,\mathrm{old}}
        + \beta\, \mathbf{B}_i^{\,\mathrm{new}},

   with default :math:`\beta = 1` (full replacement each step).

5. **Constraining energy** (Zeeman-like):

   .. math::

      E_{\mathrm{con}} \mathrel{+}= \lambda_t \left(
        |\mathbf{m}_i|
        - \frac{\mathbf{m}_i \cdot \hat{\mathbf{e}}_i}{|\mathbf{m}_i|}
      \right).

   This is a legacy linear merit value used by the controller; it is not a
   physical Zeeman or constrained-DFT energy contribution.

**Adaptive** :math:`\lambda_t` — two update rules are applied each iteration:

.. math::

   \lambda_t^{(n+1/2)} &= \min\!\left(
     \lambda_t^{(n)} + 1 - \frac{\lambda_t^{(n)}}{\lambda_{\max}},\;
     \lambda_{\max}
   \right), \\[4pt]
   \lambda_t^{(n+1)} &= \min\!\left(\lambda_t^{(n+1/2)} + 2,\; \lambda_{\max}\right).

Since :math:`\lambda_t` starts at :math:`\lambda_{\max}` = ``constraints_lambda``
(default 5 Ry, set in ``initialize_cfd``), both rules leave it there.

**Code reference:** ``source/include_codes/abspinlib/constrain.f90``,
``i_cons == 5`` branch.

.. [#madudarev] P.-W. Ma and S. L. Dudarev, *Phys. Rev. B* **91**, 054420 (2015).
   DOI: `10.1103/PhysRevB.91.054420 <https://doi.org/10.1103/PhysRevB.91.054420>`_

----

Energy and Functional Semantics
===============================

The implementation has three related but distinct quantities:

* ``constraint_penalty_energy`` (the historical ``etcon`` return value) is
  the current controller merit value. For methods 2 and 3 it is a quadratic
  residual, for method 4 it is a PID controller cost, and for method 5 it is
  the legacy linear merit value. It is useful for diagnostics and adaptive
  updates, but no method currently supplies an exact variational Lagrange
  functional.
* ``constraint_field_coupling_energy`` is the instantaneous field expectation
  :math:`\sum_i \mathbf{B}_i^{\mathrm{con}}\cdot\mathbf{m}_i`. It is a
  field/eigenvalue bookkeeping diagnostic, not an energy correction to add to
  the physical DFT total.
* ``physical_total_energy`` is the ordinary DFT energy evaluated from the
  self-consistent density. The historical ``constraint_energy`` output name
  remains as a compatibility alias for the controller merit value, while new
  output labels identify the semantics explicitly.

This separation follows the constrained-DFT distinction between the physical
energy evaluated at the constrained density and the auxiliary multiplier field.
It also leaves the bare-MFT and corrected-MFT bookkeeping choices for a later
workflow step: WP07 does not subtract the field coupling from a one-shot band
energy and does not implement corrected MFT.

----

Comparison of Methods
=====================

.. list-table::
   :widths: 8 22 22 22 10
   :header-rows: 1

   * - ``i_cons``
     - Method
     - :math:`\mathbf{B}` derivation
     - Orthogonalization
     - Best for
   * - 2
     - Multiplier-style controller (plain)
     - Gradient of :math:`\lambda_t|\boldsymbol{\delta}|^2`
     - None
     - Simple collinear-like cases
   * - 3
     - Multiplier-style controller (:math:`\mathbf{B}\perp\mathbf{m}`)
     - Same + Gram-Schmidt
     - Yes (:math:`\mathbf{B}\perp\hat{\mathbf{e}}^{\,\mathrm{ref}}`)
     - General non-collinear
   * - 4
     - PID controller
     - Proportional + integral + derivative
     - Explicit transverse projection
     - Oscillating or slowly converging moments
   * - 5
     - Ma-Dudarev
     - Direct moment deviation + orthogonalization
     - Yes (:math:`\mathbf{B}\perp\hat{\mathbf{e}}_i`)
     - Robust general-purpose non-collinear

----

Adaptive Lambda Schedule
=========================

Methods 2 and 5 share a common infrastructure for adaptively growing the
controller strength :math:`\lambda_t` across SCF iterations, starting
from :math:`\lambda_t^{(0)} = \lambda_{\max}` at initialisation.  The update
rules applied at the end of each call to ``constrain()`` are:

- **Method 2:** if :math:`E_{\mathrm{con}} < 10^{-2}`, multiply
  :math:`\lambda_t` by 1.2 (capped at :math:`10^4`).
- **Method 3:** does not use :math:`\lambda_t`; it uses the per-site gain
  :math:`\lambda_i` described in its section, capped at ``constraints_lambda``.
- **Method 4:** :math:`\lambda_t` is held at the fixed maximum :math:`\lambda`.
- **Method 5:** the rules above are capped at :math:`\lambda_{\max}` = ``constraints_lambda``, so
  :math:`\lambda_t` stays at that value (default 5 Ry).

----

Integration into the SCF and Exchange Loops
============================================

The constraining field is active whenever ``constraints_enable = .true.`` in the
input.  The call chain is:

.. code-block:: text

   constructor (self / exchange / conductivity)
       └─ initialize_cfd(nrec, 1, i_cons, code_prefac, diagnostics)
              Allocates PID arrays; sets lambda_t = lambda; lam_site = min(0.02, lambda)

   each SCF / exchange iteration
       └─ if (constraints_enable)
              mom_in  ← current computed moments
              mom_ref ← reference moments from input or initial guess
              bfield  ← stored field or constraints_bfield seed
              call constrain(..., etcon, diagnostics_out)
              bfield  -> stored on the symbolic atom and added once to the
                        onsite spin Hamiltonian block
              diagnostics_out -> angular/torque/field metrics; the SCF gate
                                 also requires RMS angle <= constraints_tolerance

The reciprocal SCF branch calls the same update at the same point in its loop;
its next k-space Hamiltonian rebuild therefore sees the identical field. The
exchange post-processing path consumes that already-built Hamiltonian and does
not advance the controller a second time. The validation scope is ordinary RS
and reciprocal/KS onsite constraining fields, plus the equivalent onsite GBT
insertion; no claim is made for SOC constrained dynamics or a converged
material constrained-SCF campaign.

----

Provenance
==========

- **Core implementation:** ``source/include_codes/abspinlib/constrain.f90``
  — module ``cfd``, subroutines ``initialize_cfd`` and ``constrain``
- **Namelist definition:** ``source/include_codes/namelists/constraints.f90``
- **Control integration:** ``source/control.f90``
- **SCF application:** ``source/self.f90``
- **Exchange application:** ``source/exchange.f90``
- **Transport application:** ``source/conductivity.f90``

See Also
========

- :ref:`keywords/constraints` — Input parameters for the ``&constraints`` namelist
- :ref:`theory/scf_cycle` — SCF loop in which the constraint is applied
- :ref:`theory/spin_dynamics` — Broader context of non-collinear magnetism
