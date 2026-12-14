# Two-Centre Combined Correction

This implementation adds an optional two-centre LMTO-ASA combined correction as
a separate additive Hamiltonian operator:

```text
H = h - h*o*h + E_nu + Hcc_2c + H_LS
```

`Hcc_2c` is stored in `hamiltonian%eecc` for bulk/host blocks and
`hamiltonian%hallcc` for local/impurity blocks. It is not accumulated into
`ee` or `hall`, so it does not enter the existing `h-o-h` sweep.

For workflows that apply a first-order/no-`hoh` Hamiltonian, the accelerated
drivers may use cached merged work arrays

```text
ee_ccor_work   = ee   + eecc
hall_ccor_work = hall + hallcc
```

These merged arrays are an implementation detail of the operator application.
They are not used as the bare `h` input to an `h-o-h` product.

## Scope and convergence

CCOR is off by default. For three-dimensional periodic calculations use
`ccor_sum='standard'` with `ccor_radius=0`. Check the physical hopping and
CCOR range at a fixed screening solve radius, then change the solve radius
at fixed retained range. Check the spectral interval before recursion.
A small SCF residual alone cannot establish convergence with distance.

With fewer than three periodic directions, enabling two-centre CCOR emits
an experimental-use warning at Hamiltonian initialization. This includes
both standard and tapered slab calculations. The global `pbc` switch and
the three physical flags determine periodicity, independently of the
replica counts and electrostatic backend. The warning leaves the requested
operator and all existing checks in effect. In monolayer tests the bands
near the Fermi level remained sensitive to both cutoffs even after electronic
convergence. For routine slabs leave `ccor_2c=.false.`. Generalized Madelung
and HOH can be used independently of CCOR.

## Formula

The implemented scalar kernel is

```text
Kcc_ij = Ddot_ij + ccd1_i*D_ij + D_ij*ccd1_j
Kcc_ii = Kcc_ii + ccd0_i*d_i^2
Hcc_ij = (VMT - E_lin) * Kcc_ij
```

with `d = sqrt(Delta)` from the screened potential parameters. The noncollinear
path uses the same `wx0/wx1` and local moment convention as `ham0m_nc`; no
CCOR-spin-orbit cross terms are generated.

## Code Mapping

```text
S              -> lattice%sbar
Sdot_raw       -> lattice%sdot
sdot_cc        -> -avw**2 * lattice%sdot
alpha          -> potential%screening_alpha, falling back to lattice%alpha
adot           -> lattice%alpha_dot
wsr            -> symbolic_atoms(:)%potential%ws_r
avw            -> lattice%wav converted to Bohr when possible
sqrt(Delta)    -> potential%wx0 / wx1 spin decomposition
E_lin          -> hamiltonian%ccor_elin
VMTZ           -> potential%vrmax through hamiltonian%ccor_vmt_mode strategy
```

`makdia` coefficients are stored internally after Questaal's scaling:

```text
ccd = avw**2 * makdia_raw
```

`ccd(:,2)` is computed only as a diagnostic. It is not included in `Hcc_2c`.

## VMT Convention

The default `ccor_vmt_mode='surface_scalar'` uses the Stuttgart `getmtz`
surface average. `potential%vrmax(1)` stores the spin average
`-2*Z/wsr + (V_up(r=wsr)+V_down(r=wsr))/2`; `potential%vrmax(2)` stores
`V_up(r=wsr)-V_down(r=wsr)`. The scalar used by the currently active CCOR
Hamiltonian is the spin average of

```text
VMTZ_sigma = sum_type(n_type * wsr_type**2 * V_surface_type_sigma)
           / sum_type(n_type * wsr_type**2)
```

The NCOL/Stuttgart pair endpoint rule is also isolated in the implementation:

```text
VMT_pair_ij_sigma =
  (wsr_i**2 * V_surface_i_sigma + wsr_j**2 * V_surface_j_sigma)
  / (wsr_i**2 + wsr_j**2)
```

`ccor_vmt_mode='pair_surface'` uses this endpoint value in the ordered
noncollinear expression

```text
Hcc_ij =
    0.5*(Lambda_L*Ddot_ij + Ddot_ij*Lambda_R)
  + Lambda_L*A1_i*D_ij
  + D_ij*A1_j*Lambda_R
```

and adds `Lambda_L*A0_i` on site. The legacy debug fallback
`ccor_vmt_mode='vmad_scalar'` uses

```text
VMT = sum_type(wsr_type**2 * vmad_type) / sum_type(wsr_type**2)
```

This is not a verified `VMTZ` and should not be used for production CCOR
validation.

Older `*_out.nml` potential files do not contain `vrmax`. In non-strict mode,
surface VMT modes fall back endpoint-by-endpoint to `potential%vmad` with a
warning so old post-processing workflows do not silently produce `Hcc=0`.
Set `ccor_strict=.true.` to require persisted `vrmax` and fail instead.

## Controls

Add to `&hamiltonian`:

```text
ccor_2c = .true.
ccor_elin = 0.0
ccor_vmt_mode = 'surface_scalar'
ccor_debug = .false.
ccor_strict = .false.
```

`ccor_2c` requires `strux_want_sdot=.true.` and screened `sigma` or `fitted`
structure constants for meaningful results.

For reciprocal workflows, `Hcc(k)` is Bloch-summed from `eecc` in both first-
and second-order paths. The deprecated `kspace_ham_order='proper'` input is
treated as `second`.

For `magnetic_representation='gbt_single_q'`, both primitive directed factors
are linked before any endpoint contraction:

```text
S_ij    -> S_ij G_ij
Sdot_ij -> Sdot_ij G_ij
```

The completed `D`, `Ddot`, and `Hcc` objects are not rotated. Onsite CCOR is
evaluated in the shared collinear rotating frame with zero bond phase. See
`docs/DECISIONS.md` for the archived derivation and oracle evidence.

## Backend Status

The legacy CPU recursion paths apply `Hcc_2c` exactly as a separate additive
operator. In `hoh` mode this preserves

```text
H = h - h*o*h + E_nu + Hcc_2c + H_LS
```

and does not feed `Hcc_2c` into either `h` factor.

For no-`hoh` runs, the fast CPU Chebyshev, batched/MKL Chebyshev,
block-Lanczos, stochastic, orbital, and CUDA plugin paths consume the merged
`ee_ccor_work/hall_ccor_work` blocks. The CUDA BSR export also builds the BSR
matrix from these merged blocks when `ccor_2c=.true.`, so the sparse GPU path
does not drop CCOR in no-`hoh` mode.

Transport (conductivity) moments with `ccor_2c` run the legacy CPU loops; `fast_sp` and the GPU route
refuse `ccor_2c`. The transport velocity includes the `Hcc_2c` hopping (v = i[H, x], also on the k-space
route), and with `hoh` it stays out of the `h*o` products (`UnitVelocityCommutator`).

For native CPU Chebyshev, `fast_dp` selects the double-precision legacy
loops. With HOH, `fast` supports separate CCOR addition in its two-sweep
kernel. The batched and MKL Chebyshev selectors fall back to legacy for
HOH. Folding CCOR into a bare HOH leg would generate spurious cross terms.

## Experimental finite slab window

For a free-standing sheet with the generalized monopole kernel, retain
the standard bravais B setup and set these entries in the existing groups.
The example gives a 5 Å hopping radius and an 8 Å screening solve. They
are regression settings and carry no convergence guarantee.

```fortran
&lattice
  pbc=.true., b1=.true., b2=.true., b3=.false.
  n1=10, n2=10, n3=1
  ct(:)=5.0, r2=25.0, strux_solve_scale=2.56
  strux_backend='strux_lib', screening='fitted', strux_want_sdot=.true.
/
&charge
  madelung_backend='generalized'
/
&hamiltonian
  ccor_2c=.true., ccor_strict=.true., ccor_vmt_mode='surface_scalar'
  ccor_sum='radial_cosine', ccor_radius=5.0, ccor_elin=0.0
/
```

For each directed image use the length \(r=|r_j+A n-r_i|\) in Å. Multiply
the assembled two-centre block once by 1 for \(r\le R/2\), by
\(\sin^2[\pi(1-r/R)]\) for \(R/2<r<R\), and by 0 for \(r\ge R\).
Here \(R\) is `ccor_radius`. No point group is assumed. Reversal, origin
shifts and equivalent image relabelings preserve this scalar. A freshly
truncated window based on the cell translation alone lacks that property.
Finite radii can still give appreciably different bands.

The implementation checks the complete directed image list against
the wrapped electronic graph. It accepts a positive radius up to the
hopping radius `sqrt(r2)=ct(1)`, which must lie between shells. Increase
the electronic replica if images alias. The solve radius is
`sqrt(r2*max(1,strux_solve_scale))`. Both the native two-step action
and the effective export retain products out to twice the hopping radius.
The window requires a periodic, undisplaced, two-dimensional B cell with
one class per basis site, global axes, `periodic_nc`, and strict surface
data. Keep the open replica count at one. Generate valid radial surface
data before using strict CCOR. A zero scalar prefactor with valid data
gives zero correction.

Omitting the selector retains `standard` with zero radius and no taper.
Weights are rebuilt from the input geometry on startup. Repeat the inputs
on restart. Old sidecars and cached matrices never select a prescription.
The default electrostatic backend remains `legacy`. The physical mask
now enters the primitive STRUX solve even with CCOR off. Standalone STRUX
calls with no mask retain TTT. Explicit clusters get no extra replicas.
The final physical neighbor now uses the ordinary expansion when Watson
is absent, so affected STRUX values can change in three dimensions too.

## Omissions

The implementation omits three-centre CCOR, active `ccd2` contributions
and mixed CCOR–spin-orbit terms. No unique infinite-range slab sum,
total-energy functional, forces or transport accuracy follows from the
finite-window operator checks.
