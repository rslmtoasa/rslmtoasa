# Spin-lattice coupling by finite displacement (impurity mode)

RS-LMTO-ASA computes the exchange tensor of an impurity cluster in which chosen sites are displaced from the
equilibrium positions of the host lattice. A driver (RS-utils) builds the spin-lattice coupling
Gamma_ijk^{ab,mu} = dJ_ij^{ab}/du_k^mu from independent runs, one per (spin axis, displaced site k, direction,
+-amplitude), each started from the same converged equilibrium reference (Miranda et al., Phys. Rev. Materials 9,
024409 (2025): embedded-cluster approach ECA and its simplified variant sECA). Displacements are never chained.

Code: `source/lattice_cluster.f90` (`apply_displacements`, `local_sphere_first`, `write_cluster_map`),
`source/lattice_strux.f90` (`site_sbar_legacy`, `check_local_region`, `report_site_sbar`),
`source/hamiltonian_build.f90` (`check_local_hermiticity`), `source/charge.f90` (`slc_madelung_shift`),
`source/exchange.f90` (`write_jtens_header`, `write_jtens_row`), `source/pair_list.f90` (`pairs_from_positions`).
Tests: `tests/slc/test_slc.py` (ctest `SlcImpurity_*`), study: `tests/validation/val_slc_fe.py` (`ValSlcFe`).

## 1. Keys

| key | group | type | default | units | meaning |
|---|---|---|---|---|---|
| `ndisp` | `&lattice` | integer | 0 | | number of displaced sites (at most 64); impurity mode only |
| `disp_site(n,:)` | `&lattice` | real(3) | | alat | equilibrium Cartesian position of displaced site n, matched to a cluster site to 1e-6 |
| `disp_vec(n,:)` | `&lattice` | real(3) | | alat | Cartesian displacement of site n |
| `local_strux` | `&lattice` | character | `'prototype'` | | `'site'`: structure constants of every local site 1..nmax from its own environment (legacy or strux_lib, impurity in a bulk host); set automatically when `ndisp > 0` |
| `local_radius` | `&lattice` | real | 0 | alat | radius of the local region around every `inclu` and `disp_site` position; 0 with `ndisp > 0` takes R_strux + R_hop |
| `herm_tol` | `&lattice` | real | 1e-10 | Ry | fatal threshold of the Hermiticity residual (with `local_strux = 'site'`) |
| `npair_pos` | `&lattice` | integer | 0 | | number of exchange pairs given by position (at most 100000); excludes `njij`, `ijpair`, `njijk`, `pair_radius` |
| `pair_ri(n,:)`, `pair_rj(n,:)` | `&lattice` | real(3) | | alat | equilibrium positions of the two sites of pair n, matched to 1e-6 |
| `slc_mode` | `&control` | character | `'none'` | | `'seca'` or `'eca'` (section 4); needs `calctype = 'I'` |
| `keep_input` | `&control` | logical | `.false.` | | never rewrite the input file; the Fermi energy goes to `fermi.out` |
| `strict_out_names` | `&control` | logical | `.false.` | | two types with the same element symbol (same `<symbol>_out.nml`) are fatal instead of a warning |

`disp_site`, `disp_vec`, `pair_ri`, `pair_rj` are pre-sized, so their position in `&lattice` does not matter. The
older size keys do matter: `nclu`, `njij` and `ntype` must precede `inclu`, `ijpair` and `ct` (`tests/KNOWN_ISSUES.md`).

Geometry: neighbour lists (`nncal`, `remd`, the neighbour check of `hmfind`, the shells kept by the structure-constant
solve) are built from the equilibrium positions `cr_eq`, so the neighbours, their number and their order are the same
for u = 0 and u /= 0. The structure constants and the Madelung matrix (`impmad`) are evaluated at the displaced
positions `cr`. The atomic-sphere radii `ws_r` keep their equilibrium values. A displacement that moves a neighbour
across the hopping radius sqrt(r2) is fatal (choose `r2` away from a neighbour shell). A displaced site need not be an
`inclu` site; with `slc_mode = 'eca'` such a site keeps its host-type parameters (warning).

## 2. Local and bulk partition

Sites 1..nmax get their own Hamiltonian blocks (`hall`), sites above nmax use one block per type (`ee`) built for a
perfect bulk environment. With `local_strux = 'site'` every local site gets its own screened structure constants,
computed with the same screening (legacy MICHA, screening cluster radius R_strux = sqrt(9 r2), or the strux_lib solve) from its own,
possibly displaced, environment; they are stored in `sbar(:,:,m,ntot+ia)` in the slot order of `nn(ia,:)`
(`lattice%strux_id`). Storage: norb^2 x nn x nmax complex numbers (logged at start; 0.3 MiB for nmax = 15, about 13 MiB
for nmax = 609 at spd). The bulk blocks `ee` always use the prototype structure constants (`chbar_nc` receives the block
index explicitly).

Bridging rule. A displaced site changes the structure constants of every site within R_strux. Those sites and every
hopping neighbour of theirs (range R_hop = max(sqrt(r2), ct)) must be local, so that every local-bulk boundary pair
has the prototype structure constants on both sides and H_ij = H_ji^+ holds across the boundary. Hence: every site
within R_strux + R_hop of a displaced site must have index <= nmax; otherwise the run stops and names the minimum
radius and nmax. With `ndisp > 0` and `local_radius = 0` the cluster is ordered so that 1..nmax is the full sphere of
radius R_strux + R_hop around the `inclu` and displaced sites (`inclu` first), and nmax and the radius are logged
(bcc Fe, r2 = 9 A^2: 4.194044 alat, nmax = 609; r2 = 7 A^2: 3.700284 alat, nmax = 411). A larger `local_radius` only
moves the boundary further out (section 7 gives the measured effect). The structure-constant cost is about 0.15 s per
local site (legacy, spd, one thread): about 100 s for nmax = 609.

Diagnostics in `report.out` (with `local_strux = 'site'`):
- `slc max |sbar_site - sbar_prototype| (dimensionless), sites without a displaced site within R_strux` (round-off,
  about 1e-14) and the same for the sites with one;
- `slc max |H_ij - H_ji^+| (Ry), local block: ..., local-bulk boundary: ...` over `hall` against `hall` or against `ee`
  of the neighbour's type, and over the `ccor_2c` blocks when they are on; fatal above `herm_tol`.

The recursion code (Haydock block and Lanczos, Chebyshev, the CUDA plugin) reads `hall` for sites 1..nmax and `ee`
otherwise, exactly as before; the site-resolved structure constants enter only through `hall`, so these routes need no
change. The hoh terms are products of `hall` and the per-type `obarm`, and the `ccor_2c` blocks use the block index of
the site.

Backends: legacy (`site_sbar_legacy`, one MICHA solve per local site, R_strux = sqrt(9 r2)) and strux_lib for an
impurity in a bulk host (`site_sbar_strux`: one finite solve per local site of radius sqrt(max(strux_solve_scale, 1) r2),
members in the order of the periodic prototype solve, species of the primitive basis site). With strux_lib the site
blocks match the prototype to 1.2e-12 (the periodic solve symmetrizes S_ij with S_ji^T, the single-centre solve does not)
and J to 1.5e-12 mRy (r2 = 9). With r2 = 7 the difference is 1.3e-8 and the Hermiticity residual 8e-10 Ry, so the run
stops at the default `herm_tol` (`tests/KNOWN_ISSUES.md`); legacy is round-off on both. strux_lib with a surface host
stops with a fatal.

## 3. Exchange in impurity mode on a bulk host

`calctype = 'I'` with `surftype = 'none'` (bulk host) runs the impurity cluster build without the surface step
(`calculation_reciprocal.f90`). Exchange works for nsp = 1, 2, 3, 4 and for pairs between any cluster sites. Give the
pairs by position (`npair_pos`, `pair_ri`, `pair_rj`, equilibrium positions) so the list does not depend on the
cluster order. Measured (bcc Fe, `tests/postproc/cases/exchange/bccFe` settings, legacy, block, lld 20): an Fe impurity
with the host potential reproduces the bulk J of the first two shells to 1.5e-14 mRy with either `local_strux`.

## 4. sECA and ECA (`&control slc_mode`)

- `'seca'`: post-processing only (`pre_processing = 'none'`, else fatal). The equilibrium parameters of all types are
  read from the type files and not changed (no SCF, no mixing, moment directions as in the files). The structure
  constants come from the displaced geometry. The Madelung potential of every `inclu` type is shifted by
  V(displaced) - V(equilibrium), both from `imppot` with the equilibrium charges of the type files, and the shift is
  added to `vmad` and to `center_band` before the Hamiltonian is built, so both the Hamiltonian and the exchange
  kernel (`d_matrix`, `predls`) use it. The Fermi energy is `&energy fermi` (the host value). At u = 0 the shift is
  exactly zero. With a cubic host and a uniform compensating charge on the neighbour shell the shift is of fourth order
  in u (Co in bcc Fe, u = 0.01 alat: 3.2e-10 Ry, even in u) and it is identically zero for an impurity identical to the
  host.
- `'eca'`: the impurity SCF (`pre_processing = 'newclubulk'`) of the `inclu` sites (the displaced site and its
  neighbours) with the displaced structure constants and Madelung matrix, then exchange (`post_processing =
  'exchange'`). The Fermi energy is fixed at `&energy fermi` (impurity mode). Start from the equilibrium impurity
  files.
- Both write to `report.out`: `slc_mode <mode> parameters_frozen <T|F> local_strux <..> nmax <..> local_radius <..> alat
  ndisp <..>`. Note that an SCF rewrites `report.out` at its end; the exchange stage appends its lines after that.
- Moment directions during an ECA SCF with nsp = 3, 4: `&control density_policy = 'constrained_spiral'` keeps every
  reference direction fixed (`self.f90` `mix_magnetic_state`): charge and moment magnitude are mixed, the transverse
  density is only reported. No separate key was added.
- `&self freeze` is still read and not used.

## 5. Output files

### jtens.out (exchange post-processing, every calctype)
Header lines start with `#`: provenance (`version`, `commit` = the source commit when CMake was configured),
`calctype nsp recur lld hoh ccor_2c soc sym_term`, `nmax`, `spin_axis` (three numbers, or `n/a`), units (mRy, alat,
global Cartesian frame), the Hamiltonian convention and the column legend. One row per pair, all reals `es24.16`:

| columns | content |
|---|---|
| 1 | pair number (row of the pair list) |
| 2, 3 | cluster indices i, j |
| 4, 5 | types iz(i), iz(j) |
| 6-8, 9-11 | actual positions r_i, r_j (alat) |
| 12-14, 15-17 | equilibrium positions r_i_eq, r_j_eq (alat) |
| 18-26 | T = J 1 + A + S(D), row-major: xx xy xz yx yy yz zx zy zz |
| 27 | J |
| 28-30 | D (x y z) |
| 31-39 | A row-major |

Convention: H = - sum_{i/=j} e_i . T_ij . e_j over ordered pairs (every bond counted twice, T_ji = T_ij^T), e unit
spin vectors, S(D)_ab = -eps_abc D_c, so the DM term is + sum_{i/=j} D_ij . (e_i x e_j). Energies in mRy
(10^3/(4 pi) times the Ry integral). The stdout tensor uses the same signs (until 2026-12 its skew part had the
opposite sign). The absolute sign of D and the factor of A were not checked against an independent calculation
(`tests/KNOWN_ISSUES.md`).

Spin-axis validity: with every moment along the axis s, LKAG fixes only the response to rotations transverse to s.
The kernels are evaluated in the global frame; a tensor component ab is valid when both Cartesian directions a and b
are perpendicular to s, and D_c when c is along s. The other components are written as NaN; J is always written. For
s along z: T_xx, T_xy, T_yx, T_yy, D_z and the same A block. For an axis that is not a Cartesian axis no Cartesian
component except J is written. With moments that are not collinear (nsp = 3, 4) every column except J is NaN. For
nsp = 1, 2 the axis is +z.

### cluster_map.out (impurity mode)
Header line, then one row per cluster site sorted by index: index, type iz, label, element symbol, cr_eq (3, alat),
cr (3, alat), is_inclu, is_local (index <= nmax), is_displaced, has_site_strux (T/F), bulk basis index num, integer
lattice translation n1 n2 n3 with cr_eq = crd(:,num) + n1 a1 + n2 a2 + n3 a3 (`n/a n/a n/a` if not integral).

### report.out, fermi.out, exit code
- Final line on normal completion, written when `slc_mode /= 'none'` or `keep_input`:
  `rslmto finished: status=ok slc_mode=<mode> converged=<T|F|n/a>` (`converged` from the last SCF of the run, `n/a`
  without an SCF). Without these keys `report.out` is unchanged.
- `fermi.out` (with `keep_input`): `# fermi (Ry)` and one value in `es24.16`, rewritten every SCF iteration.
- Every fatal error ends with `error stop` (exit code 1 with gfortran); the line `rslmto finished` is then absent.

## 6. Worked inputs

Common `&lattice` block of the bcc Fe examples (impurity at the origin, first and second neighbour pairs):
```
&lattice
strux_backend = 'legacy'
rc = 80
alat = 2.86120
crystal_sym = 'bcc'
wav = 1.40880
ntype = 2
nclu = 1
npair_pos = 2
ct(:) = 2*3.0d0
r2 = 9.0d0
inclu(1, :) = 0.0, 0.0, 0.0
pair_ri(1,:) = 0.0, 0.0, 0.0
pair_rj(1,:) = 0.5, 0.5, 0.5
pair_ri(2,:) = 0.0, 0.0, 0.0
pair_rj(2,:) = 0.0, 0.0, 1.0
/
&atoms
database = './'
label(1) = 'Fe'
label(2) = 'Fe-imp'
/
```
1. Bulk reference: `calctype = 'B'`, `pre_processing = 'bravais'`, converge; take its `Free Fermi energy` (log) as
   `&energy fermi` of every impurity run and its `Fe_out.nml` as the host file.
2. Files for an impurity run: copy the converged `Fe_out.nml` to `Fe.nml` (host) and to `Fe-imp.nml` for every
   impurity type. Rename: in each impurity copy set `symbol = '<label>'` (the label of `&atoms`); the files are read as
   `<label>.nml` or `<label>_out.nml` but written as `<symbol>_out.nml`, so two types with the same symbol overwrite
   each other (`strict_out_names = .true.` makes that fatal). A `<label>_dm.nml` (LDA+U) is renamed the same way.
3. Equilibrium impurity reference: `pre_processing = 'newclubulk'`, `post_processing = 'exchange'`,
   `&control calctype = 'I'`, `keep_input = .true.`, the host E_F in `&energy fermi`. Its `Fe-imp_out.nml` is the
   equilibrium impurity file of every displaced run (copy it to `Fe-imp.nml`).
4. sECA +u (and -u with the opposite sign): `post_processing = 'exchange'` only, and
   ```
   &lattice ... ndisp = 1  disp_site(1,:) = 0.0, 0.0, 0.0  disp_vec(1,:) = 0.01, 0.0, 0.0 ... /
   &control ... slc_mode = 'seca'  keep_input = .true. /
   ```
5. ECA +-u: as 4 with `pre_processing = 'newclubulk'` and `slc_mode = 'eca'`, and `inclu` holding the displaced site
   and its neighbours (one impurity type file per `inclu` site).
6. Spin axis: nsp = 1 or 2 always use +z. For nsp = 4 (spin-orbit) with axis x, y or z set `mom` in the `&par` group of
   every type file (`mom = 1.0, 0.0, 0.0` for x) and use a host converged with that axis (bulk SCF with nsp = 4 and
   the same `mom`); for the ECA SCF add `density_policy = 'constrained_spiral'` to `&control`.

## 7. Recursion route and measured behaviour (bcc Fe)

See the final task report and `tests/validation/val_slc_fe.py` for the measured Gamma, the local-region convergence,
sECA against ECA and the spin-axis checks. Summary of the smoothness checks (Fe in bcc Fe, sECA geometry, u along x of
the impurity, first-neighbour J):
- block recursion (lld 20): J jumps by about 3e-8 mRy between u = 0 and |u| >= 1e-7 alat (slope estimates at
  1e-7 and 1e-6 alat scatter by 30 %); harmless for u = 0.01 alat (relative 2e-6), visible for u <= 1e-5 alat;
  `sym_term = .true.` does not remove it.
- Chebyshev, one-shot, moment-space integration (`recur = 'chebyshev'`, `intersite_mode = 'one_shot'`,
  `exchange_integration = 'moments'`, lld 100): smooth to the 1e-13 mRy level (slopes 1.165629, 1.165658, 1.165947
  mRy/alat at 1e-7, 1e-6, 1e-5).
Spin-axis invariance (bulk bcc Fe, `tests/slc/test_slc.py --case rotation`):
- block recursion (lld 20): nsp = 3, first-neighbour J 0.735156 mRy for axis x or y against 0.724121 for z; nsp = 4,
  tensor at axis z rotated onto axis x misses the axis-x tensor by up to 9.3e-3 mRy. Tensors from different global
  axes, combined by symmetry, would carry this error directly.
- Chebyshev one-shot (moments, lld 100): nsp = 3, J(x) = J(y) = J(z) to 6.7e-16 mRy; nsp = 4, rotated tensors agree to
  7.5e-6 mRy, the size of the inequivalence of symmetry-equivalent second-neighbour bonds within one run (7.6e-6).

Spin axis from `&par mom` (measured 2026-12-10): a bulk nsp = 4 SCF started with `mom = 1, 0, 0` keeps it (deviation
2.4e-12 after 6 steps); an Fe impurity with host and impurity `mom` along x (nsp = 4, Chebyshev) reproduces the bulk
axis-x tensor to 2.1e-15 mRy and `jtens.out` reports `spin_axis 1 0 0`; an ECA SCF (nsp = 4, axis x, u = 0.01 alat) with
`density_policy = 'constrained_spiral'` ends with `mom` exactly (1, 0, 0) (1e-15 drift without it).

Prefer the Chebyshev one-shot route (`recur = 'chebyshev'`, `intersite_mode = 'one_shot'`,
`exchange_integration = 'moments'`) for production finite differences and for every run with nsp = 3, 4, with an lld
converged for the quantity (J of bcc Fe: 0.7517 mRy at lld 100 against 0.7181 with block lld 20; `tests/KNOWN_ISSUES.md`
has the depth dependence). The CUDA plugin runs the same Chebyshev recursion on `hall`/`ee` and needs no change for
this workflow; it was not run here (no GPU).

## 8. Measured bcc Fe numbers (2026-12-11, `tests/validation/val_slc_fe.py`)

Converged bulk hosts (nsp = 2, block, lld 20, legacy): E_F -0.069559 Ry (hoh F), -0.085291 Ry (hoh T). Fe at the
origin displaced along x by u = +-0.01 alat; bond (1,1,1)/2; Gamma^{xx,x}_{iji} = (T_xx(+u) - T_xx(-u))/(2 u alat).

| quantity | hoh F | hoh T |
|---|---|---|
| J1(u = 0), mRy | 0.704457 | 1.256180 |
| sECA Gamma^{xx,x}, mRy/A (block) | +0.511355 | +2.017201 |
| bond (-1,1,1)/2, mRy/A | -0.511354 | -2.020675 |
| \|dJ(+u) + dJ(-u)\| / \|dJ(+u)\| at u = 0.01 alat | 0.295 | 0.019 |
| ECA Gamma^{xx,x} (origin + 8 neighbours self-consistent, 40 steps), mRy/A | +0.689984 | +2.260730 |
| (ECA - sECA) / sECA | +34.9 % | +12.1 % |
| ECA u = 0 against sECA u = 0, J1, mRy | -1.2e-5 | |

- Miranda et al. report about 1.9 mRy/A for this Gamma (Fig. 2b) and 3-5 % between ECA and sECA. With these settings
  hoh T gives 2.02 mRy/A; the ECA-sECA difference measured here is larger and was not analysed (the ECA runs end with
  the strict SCF criterion unmet, with the moment of the displaced site changing by 1e-6 over the last steps).
- sECA hoh F on the Chebyshev one-shot route (lld 100): +0.383576 mRy/A (block lld 20: +0.511355); the recursion depth
  is not converged for this quantity in either run.
- Local region: Gamma (hoh F) is +0.511355 mRy/A at local_radius 4.194044 (minimum), 4.694044 and 5.194044 alat.
- Moriya (nsp = 4, axis z, sECA, Chebyshev): D^z of bond (1,1,1)/2 is +3.3e-8 mRy for u along z and -1.104e-3 mRy for u
  along x.

