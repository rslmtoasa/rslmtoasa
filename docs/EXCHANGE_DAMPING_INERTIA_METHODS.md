# Exchange, Gilbert damping and moment of inertia: methods and equations

This note describes what `post_processing = 'exchange'` computes with
`do_damping` and `do_inertia`, as implemented in `source/exchange.f90` and
`source/exchange_dynamics.f90`. Equations are written in the code's own
conventions; where these differ from the usual literature form, the
difference is stated next to the equation.

## 1. Common ingredients

### 1.1 Intersite Green functions

All three consumers read the same intersite Green functions
$G_{ij}(E)$, $G_{ji}(E)$ (18 x 18 spin-orbital blocks, orthogonal LMTO-ASA
representation). These come from `gf_route`:

- `recursion` route: block/Chebyshev recursion. For $i \ne j$ the pair
  function comes from four "on-site" recursions on the states
  $|i\rangle \pm |j\rangle$ and $|i\rangle \pm i|j\rangle$
  (`fill_intersite_gf_pair`, `green_block.f90`):
  $G_{ij} = \tfrac12[g_{+} - g_{-} - i(g_{+i} - g_{-i})]$.
- `lehmann` / `dyson` routes: k-space eigenpairs or $[zS-H-\Sigma]^{-1}$,
  with explicit broadening `green_eta`.
- `exchange_integration = 'moments'`: the Chebyshev moments of the pair are
  contracted directly (no energy mesh).

### 1.2 Pauli decomposition

`pauli_pair` (`green_block.f90`) writes each 9 x 9 orbital block as
$G_{ij} = G^0_{ij}\,\mathbb{1} + \mathbf{G}_{ij}\cdot\boldsymbol\sigma$:

$$
G^0 = \tfrac12(G^{\uparrow\uparrow}+G^{\downarrow\downarrow}),\quad
G^z = \tfrac12(G^{\uparrow\uparrow}-G^{\downarrow\downarrow}),\quad
G^x = \tfrac12(G^{\uparrow\downarrow}+G^{\downarrow\uparrow}),\quad
G^y = \tfrac{i}{2}(G^{\uparrow\downarrow}-G^{\downarrow\uparrow}).
$$

Code names: `Ginmag` = $G^0_{ij}$, `Gix/Giy/Giz` = $G^{x,y,z}_{ij}$,
`Gjnmag`, `Gjx/...` the same for $G_{ji}$.

### 1.3 Exchange splitting $\delta_i(E)$

The real-axis route uses the energy-dependent, orbital-diagonal matrix of
`symbolic_atom%d_matrix` (l <= 2):

$$
\delta_{i,L}(E) = \sqrt{\Delta^\uparrow_l\Delta^\downarrow_l}\,
\left[P^\uparrow_l(E) - P^\downarrow_l(E)\right],
\qquad P^\sigma_l(E) = \frac{E - C^\sigma_l}{\Delta^\sigma_l}.
$$

Here $C$ is the band centre (with the Madelung shift) and
$\Delta = (\texttt{dele})^2$ is the band width. This is the LKAG potential-function
difference moved from the auxiliary (KKR-like) Green function
$g = \sqrt\Delta\,G\,\sqrt\Delta$ onto the physical orthogonal $G$. $P(E)$
is the first-order (linear) potential function. With `hoh = T` the Green
function contains the second-order Hamiltonian, but $\delta$ is still the
first-order one.

Alternatives:
- `use_onsite_delta`: $\delta_i = \mathrm{Re}(H^{\uparrow\uparrow}_{ii} - H^{\downarrow\downarrow}_{ii})$
  of the on-site Hamiltonian block (including the L.S block), energy-independent.
- Contour route (`exchange_p2rs`): $\delta_i = \mathrm{Re}(H^{\uparrow\uparrow} - H^{\downarrow\downarrow})$
  of the type's `ee` on-site block.

### 1.4 Energy mesh and Fermi level

`energy.f90` makes a uniform mesh `ene(1:channels_ldos+10)` whose step is
adjusted so that $E_F$ lies exactly on node `enpt+1`. Integrals
$\int^{E_F}(\dots)\,dE$ use `simpson_f`, i.e. Simpson's rule with the Fermi
function $f(E;E_F,T)$ multiplied into the integrand (`&energy temperature`;
at $T = 0$, $f(E_F) = 1/2$ on the node).

## 2. Exchange: $J_{ij}$, $\mathbf D_{ij}$, $A_{ij}$

### 2.1 Spin model

$$
\mathcal H = -\sum_{i\ne j}\left[J_{ij}\,\mathbf e_i\cdot\mathbf e_j
+ \mathbf D_{ij}\cdot(\mathbf e_i\times\mathbf e_j)
+ \mathbf e_i\,A_{ij}\,\mathbf e_j\right],
$$

The sum runs over ordered pairs. `jtens.out`/stdout prints the 3 x 3 tensor
$\mathcal J_{ij} = J\,\mathbb 1 + [\mathbf D]_\times + A$ with
$\mathcal J^{xy}=D^z$, $\mathcal J^{xz}=-D^y$, $\mathcal J^{yz}=D^x$.

### 2.2 Kernels (`dGdG_Jnc`, `dGdG_Dnc`, `dGdG_Anc`, `exchange_pair`)

Below, $\mathrm{Tr}$ is the orbital trace (l <= 2), and $\int$ means
$\int_{-\infty}^{\infty} f(E)\,dE$ on the real mesh. The output factor is
$10^3/4\pi$, so values are in mRy. Code comments that say "meV" are wrong.

$$
J_{ij} = \frac{1}{4\pi}\,\mathrm{Im}\!\int \mathrm{Tr}\left[
\delta_i G^0_{ij}\delta_j G^0_{ji} - \textstyle\sum_\mu \delta_i G^\mu_{ij}\delta_j G^\mu_{ji}\right],
$$

$$
D^\mu_{ij} = \frac{1}{4\pi}\,\mathrm{Re}\!\int \mathrm{Tr}\left[
\delta_i G^0_{ij}\delta_j G^\mu_{ji} - \delta_i G^\mu_{ij}\delta_j G^0_{ji}\right],
$$

$$
A^{\mu\nu}_{ij} = \frac{1}{4\pi}\cdot\frac12\,\mathrm{Im}\!\int \mathrm{Tr}\left[
\delta_i G^\mu_{ij}\delta_j G^\nu_{ji} + \delta_i G^\nu_{ij}\delta_j G^\mu_{ji}\right].
$$

For a collinear magnet without SOC, $J_{ij}$ is the symmetrised LKAG
expression $\frac{1}{4\pi}\mathrm{Im}\int\mathrm{Tr}[\delta_i G^\uparrow_{ij}\delta_j G^\downarrow_{ji}]$
(Liechtenstein et al., JMMM 67, 65 (1987)). The general $J$, $\mathbf D$, $A$
are the Pauli-decomposed forms of Szilva et al., PRL 111, 127204 (2013) and
PRB 96, 144413 (2017) (with $\delta^{\mathrm{Szilva}} = \delta/2$).

Remark on $A$: the spin trace
$\mathrm{Tr}_\sigma[(\mathbf a\cdot\boldsymbol\sigma)G_{ij}(\mathbf b\cdot\boldsymbol\sigma)G_{ji}]$
gives the coefficient of $a^\mu b^\nu$ as
$2\{\delta_{\mu\nu}(G^0G^0-\mathbf G\cdot\mathbf G) + G^\mu_{ij}G^\nu_{ji} + G^\nu_{ij}G^\mu_{ji}\} + (\text{antisymmetric})$.
Relative to $J$, that gives $A$ without the factor $\tfrac12$ used in the code.
The factor $\tfrac12$ is also used in the moment-space route (section 2.4).

### 2.3 Two-index decomposition (`exchange_twoindex_pair`)

`fill_intersite_gf_twoindex_pair` splits each Pauli family into a "density"
(0) part and a "current" (1) part using the $m\to -m$ partner and the sign
$(-1)^{k+j}$:

$$
G^{\mu 0}_{ij} = \tfrac12\left(G^\mu_{ij} + s\,\tilde G^{\mu}_{ji}\right),\qquad
G^{\mu 1}_{ij} = \tfrac12\left(G^\mu_{ij} - s\,\tilde G^{\mu}_{ji}\right),
$$

with $\mu = 0,x,y,z$. Writing $K[X,Y] = \mathrm{Tr}[\delta_iX_{ij}\delta_jY_{ji}]$:

| part | integrand |
|---|---|
| $J_{cd}$, $J_{cc}$ | $\mathrm{Im}\,K[G^{00},G^{00}]$, $\mathrm{Im}\,K[G^{01},G^{01}]$ |
| $J_{sd}$, $J_{sc}$ | $\sum_\mu \mathrm{Im}\,K[G^{\mu0},G^{\mu0}]$, $\sum_\mu \mathrm{Im}\,K[G^{\mu1},G^{\mu1}]$ |
| $D^\mu_{sc}$, $D^\mu_{cc}$ | $\mathrm{Re}\,K[G^{00},G^{\mu1}]$, $\mathrm{Re}\,K[G^{01},G^{\mu0}]$ |
| $A^{\mu\nu}_{sd}$, $A^{\mu\nu}_{sc}$ | $\mathrm{Im}\,K[G^{\mu0},G^{\nu0}]$, $\mathrm{Im}\,K[G^{\mu1},G^{\nu1}]$ (not symmetrised) |

Combinations: second order $J = J_{cd}-J_{sd}+J_{cc}-J_{sc}$,
$D = 2(D_{sc}+D_{cc})$, $A = A_{sd}+A_{sc}$; first order
$J = J_{cd}+J_{sd}-J_{cc}-J_{sc}$, $D = 2(D_{sc}-D_{cc})$, $A = A_{sc}-A_{sd}$.
All carry the same $10^3/4\pi$ factor.

### 2.4 Moment space (`moment_exchange_pair`)

With $\delta_i(E) = \alpha_i + \beta_i E$ (from `d_matrix` at $E=0,1$), the
Fermi integral of a product of two Chebyshev expansions is evaluated exactly
in the expansion: $\int f\,\mathrm{Tr}[\delta_i X(E)\delta_j Y(E)]\,dE
= \sum_{p=0}^{2}\sum_m \mathrm{Tr}[\dots X_m\dots \tilde Y^{(p)}_m]$.
Here $\tilde Y^{(p)}$ is the bilinear transform of the $j$-side moments with
weight column $h(:,p)$ for the $E^p$ term. The family-pair traces $T(X,Y)$ are
combined into $J$, $\mathbf D$, $A$ exactly as in 2.2–2.3.

### 2.5 Contour route (`exchange_contour_pair`, `exchange_p2rs`)

64 Gauss–Legendre nodes $x\in(0,1)$ on $z = E_F + i(1-x)/x$. For $F$
analytic in the upper half-plane and decaying like $z^{-2}$,
$\int_{-\infty}^{E_F}F\,dE = -i\int_0^\infty F(E_F+iy)\,dy$. So
$\mathrm{Im}\int F = -\sum_n w_n x_n^{-2}\,\mathrm{Re}F(z_n)$ (used for $J$, $A$)
and $\mathrm{Re}\int F = +\sum_n w_n x_n^{-2}\,\mathrm{Im}F(z_n)$ (used for $D$).
These are the signs in the code.

## 3. Gilbert damping (`damping_pair`, `damping_point_pair`, `damping_finalize`)

### 3.1 Torque operator (`torque_operator_collinear`)

$$
T^\mu_i = [\sigma^\mu, H^{\mathrm{so}}_i],\qquad
H^{\mathrm{so}}_i = \tfrac12\,\xi_{il}\,\mathbf L\cdot\boldsymbol\sigma\ \ (l = p, d),
\qquad \xi_{il} = \mathrm{sign}(\xi^\uparrow)\sqrt{|\xi^\uparrow\xi^\downarrow|}.
$$

Explicitly, $T^x = i\xi(L_y\sigma_z - L_z\sigma_y)$,
$T^y = i\xi(L_z\sigma_x - L_x\sigma_z)$ and
$T^z = i\xi(L_x\sigma_y - L_y\sigma_x)$. Orbital-polarisation terms are not
included. $T^\mu$ is anti-Hermitian.

### 3.2 Torque-correlation formula

The torque–torque correlation model is due to Kamberský (Czech. J. Phys. B 26,
1366 (1976)). The nonlocal tensor form is in Thonig et al., PRM 2, 013801
(2018), and the source cites PRB 108, 014433 (2023), Eq. 15. In the $T\to0$ limit
($\eta(\varepsilon) = -\partial f/\partial\varepsilon \to \delta(\varepsilon-E_F)$):

$$
\alpha^{\mu\nu}_{ij} = \frac{g}{\pi m_t}\,
\mathrm{Tr}\left[T^\mu_i\,a_{ij}\,T^{\nu\dagger}_j\,a_{ji}\right]_{E_F},
\qquad a_{ij} = \frac{G_{ij}-G_{ji}^\dagger}{2i},
\qquad \frac{g}{m_t} = \frac{2}{m_{s,i}}.
$$

Here $g = 2(1+m_o/m_s)$, so $g/m_t = 2/m_s$. In the code,
$A_{ij} = G_{ij}-G^\dagger_{ji} = 2i\,a_{ij}$, and the prefactor
$-\tfrac14\cdot 2/(\pi m_{s,i})$ undoes the $(2i)^2$.
$m_{s,i} = \sum_l (q^\uparrow_l - q^\downarrow_l)$ is the spin moment of atom $i$ (from `ql`).

Properties that follow from $A_{ij}^\dagger = -A_{ji}$ and $T^\dagger = -T$:
$\mathrm{Tr}[T^\mu_iA_{ij}T^{\nu\dagger}_jA_{ji}]$ is real for every
$\mu,\nu$. So the imaginary tensor printed to stdout is rounding only. For
$i = j$ the diagonal elements are $\ge 0$ when $m_{s,i} > 0$.

Evaluation:
- Mesh route: the value at the node nearest `en%fermi`, which by construction
  of the mesh is $E_F$ itself. There is no energy integral, and the electronic
  temperature is not used.
- Moment route: $G$ is summed from the kernel-damped moments at exactly $E_F$
  (`chebyshev_point_pair`).

Outputs:
- `alldampings.out`: $\alpha^{\mu\nu}_{ij}$ in row-major order (xx xy xz yx ...),
  followed by the transverse scalar $\tfrac12(\mathrm{Tr}\,\alpha - \hat m\cdot\alpha\cdot\hat m)$,
  with $\hat m$ = `potential%mom` of atom $i$.
- `damping-energy.out`: $\sum_{ij}\alpha_{ij}(E)$ on the mesh, each pair with
  its own prefactor. This is a diagnostic of the $E$-dependence, not an integral.

## 4. Moment of inertia (`inertia_pair`, `inertia_point_pair`, `inertia_finalize`)

This is the expansion of the same torque–torque correlation to second order in
frequency (Thonig, Eriksson, Pereiro, Sci. Rep. 7, 931 (2017)). Its structure
there is
$I^{\mu\nu}_{ij}\propto\frac{g\hbar}{\pi m}\int\eta(\varepsilon)\,
\mathrm{Tr}[T^\mu\,\mathrm{Im}G\,T^\nu\,\partial^2_\varepsilon\mathrm{Re}G]$.
The code evaluates the raw, unnormalised kernel

$$
c^{\mu\nu}_{ij}(E) = \mathrm{Tr}\left[T^\mu_iA_{ij}T^{\nu\dagger}_j\,B''_{ji}\right]
+ \mathrm{Tr}\left[T^\mu_iB''_{ij}T^{\nu\dagger}_jA_{ji}\right],
\qquad B_{ij} = G_{ij}+G_{ji}^\dagger = 2\,r_{ij},
$$

with $B'' = d^2B/dE^2$:
- mesh route: central second difference on the uniform mesh;
- moment route: analytic second derivative of the Chebyshev sum at $E_F$.

No $g\hbar/\pi m$ prefactor and no $\eta$ weighting are applied.

From $A_{ij}^\dagger = -A_{ji}$, $B''^\dagger_{ij} = B''_{ji}$ and
$T^\dagger = -T$, the two terms are minus the complex conjugates of each other:
$c = 2i\,\mathrm{Im}(\text{first term})$. So $c$ is purely imaginary, and
$\mathrm{Im}\,c = 4\,\mathrm{Tr}[T a T^\dagger r''] + 4\,\mathrm{Tr}[T r'' T^\dagger a]$
is the physical combination. The code stores $\mathrm{Re}\,c$:
- stdout tensor;
- the first nine columns of `allinertias.out`;
- `inertia-energy.out`.

$\mathrm{Im}\,c$ goes to columns 10–18 of `allinertias.out`. Other outputs:
`example-real.out` and `example-imag.out` hold $B_{11}$ and $B''_{11}$ of
each pair on the mesh.

## 5. Where each quantity is computed

| quantity | mesh route | moment route | output |
|---|---|---|---|
| $J$, $\mathbf D$, $A$ | `exchange_pair` (`dGdG_*`) | `moment_exchange_pair` | `jij.out`, `dij.out`, `aij.out`, `jtens.out` (stdout), `exchange_stars.out` |
| two-index parts | `exchange_twoindex_pair` | `moment_exchange_pair` | `*so.out`, `*fo.out`, `*parts.out` |
| $\alpha_{ij}$ | `damping_pair` | `damping_point_pair` | `alldampings.out`, `damping-energy.out` |
| inertia kernel | `inertia_pair` | `inertia_point_pair` | `allinertias.out`, `inertia-energy.out` |
| pair loop | `calculate_pairwise` (`exchange_dynamics.f90`) | same | — |
