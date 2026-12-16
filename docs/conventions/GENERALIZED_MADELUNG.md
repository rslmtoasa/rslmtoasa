# Free-standing Madelung electrostatics

The default `&charge madelung_backend='legacy' /` preserves ordinary bulk,
surface, interface and impurity calculations. For a free-standing slab,
keep the usual bravais workflow. For example, insert these values into
the existing groups of a two-vector periodic calculation.

```fortran
&calculation
   pre_processing = 'bravais'
/
&control
   calctype = 'B'
/
&lattice
   pbc = .true.
   b1 = .true., b2 = .true., b3 = .false.
   n1 = 20, n2 = 20, n3 = 1
/
&charge
   madelung_backend = 'generalized'
/
```

Only the new keyword selects the backend. The other values illustrate
a geometry and an electronic cluster, and are not new defaults.
The effective mask is the logical AND of pbc with each axis flag.
All four flags default to false. With pbc false every mask reduces to FFF.

| Mask with pbc true | Physical translations | Bare kernel and gauge |
| --- | --- | --- |
| FFF | none | direct pairs, zero at infinity |
| TFF, FTF, FFT | a1, a2 or a3 | wire, logarithmic scale L |
| TTF, TFT, FTT | a1/a2, a1/a3 or a2/a3 | symmetric free slab, no imposed field |
| TTT | a1/a2/a3 | conducting 3D, zero cell mean |

The sources are the ntot sites in crd. The kernel applies RDISTN to
sites and primitive columns and scales both by alat/0.52917721 in bohr,
as in bulkmat. The recursion extents n1, n2, n3 do not define this motif.
Set each open extent to one with pbc true for a single unreplicated
electronic motif. An open numerical recursion cluster can represent
bulk in legacy mode. Opting into generalized with pbc false requests
isolated motif electrostatics even for that workflow. The existing
bravais checks, including the 3D cell and even cluster size assumptions,
remain. Altering an unused vector may still change sphere packing or
the Hamiltonian. Kernel invariance assumes fixed sites and radii.

## Scope and integration

Generalized mode rejects S, I, L, host regions, reference-region pinning,
dipole electrostatics and the general multipole route. No electrodes,
compensating background, extra slab correction or automatic change to
SCF settings is provided. Use a separate working directory per job on
a filesystem visible to all MPI ranks. Root rebuilds the matrix on each
bulkmat call, replaces mad.mat, and synchronizes before SCF. Do not
overwrite mad.mat during a run. Restart potentials retain their original
mixed vmad. Use identical starting potentials for comparisons.

The rs-lmto matrix format stores one sequential unformatted record
per site. Ewald setup runs outside SCF. Storage is O(ntot²), with one
8 ntot² byte matrix in double precision at setup and one at contraction
per reading process. Pair work depends on lattice conditioning. The
direct and reciprocal index boxes use the dual metric and an exponential
cutoff of 48. The automatic split is sqrt(pi) divided by the geometric
mean periodic length. The wire quadrature doubles order-eight Gauss
panels until successive estimates differ by at most 2e-15 times
max(1,abs(value)). Near-parallel translations can make this costly.
A Frobenius condition estimate above 1/sqrt(machine epsilon) is rejected.
This is an empirical numerical setting, without a uniform absolute
error bound over all scales.

The class mapping must agree with the primitive site order. Each class
must occur and repeated sites must have identical class-summed matrix
rows to 1e-10 inverse bohr. Split inequivalent sites before running.
The weighted charge is sum over sites of dq(iz(i)). Every periodic
update warns above 1e-11 e and stops above 2e-8 e in absolute value,
including intermediate iterations. The supplied Cu occupations alone
carry 1.40384e-8 e residual. With beta=0.2 the first Pt/Cu iteration
retains 1.12307e-8 e. At area 25.47 bohr² that gives an exterior slope
of 5.54e-9 Ry/bohr. Assess the actual residual for very small areas
or long distances. The code never changes dq to enforce this bound.
The direct kernel permits charged motifs. The electron-count solver
retains its usual behavior.

The quadratic energy below is a diagnostic. It does not establish
the full SCF total-energy functional. Use a common gauge for contrasts.
The legacy signed convention remains in CONVENTIONS_MADELUNG.md.
Run `ctest --test-dir build -R Generalized --output-on-failure` with
RUN_UNIT_TESTS enabled. See tests/validation/madelung/README.md for
the heavier archived-input campaign.


## Units and boundary conditions

Let $B$ have the active physical translation vectors as **columns**, in bohr.
Use $H=B^TB$, $D=B H^{-1}$, $P=DB^T$, $\Omega=\sqrt{\det H}$, and
$G=2\pi Dm$ for integer $m$. With $r=r_i-r_j$, set $s=|(I-P)r|$.
The measure is a length, area or volume. Reduce only by translations
$B\,\mathrm{nint}(D^Tr)$. Reject dependent active columns and distinct sites
coincident modulo this lattice. Only the active translations enter.

For signed excess electron counts $q_i$ at physical sites, the unmixed
electron potential energy in Ry is $V=2Kq$ where
$K=M+\mathrm{diag}(1/w_i)$. The bare matrix $M$ has units of inverse bohr.
For fixed radii the corresponding quadratic energy is $q^TKq$ Ry, with
neutral directional derivative $V^T\delta q$. This identity tests the isolated
kernel. The SCF energy may involve other terms and mixed potentials.
An additive constant in every matrix entry changes $V_i$ by $2C\sum q_i$.
A term proportional to $z_i-z_j$ changes a neutral potential by a common
offset proportional to the dipole. This explains why a one-sided reference
can give the same contrasts as a symmetric slab reference. It cannot justify
dropping an absolute-distance term. Count repeated sites when testing neutrality.

## Derivation

0D follows from $-\nabla^2(1/r)=4\pi\delta(r)$ with zero at infinity. Set
$M_{ii}=0$ and $M_{ij}=1/|r|$ otherwise. For periodic systems require a
neutral motif, no imposed macroscopic field, and divide the Gaussian identity
$1/r=\pi^{-1/2}\int_0^\infty t^{-1/2}e^{-tr^2}\,dt$ at $t=\alpha^2$.
The upper interval gives the real sum of
$\mathrm{erfc}(\alpha |r+Bn|)/|r+Bn|$ over integer $n$. Omit only the
singular own point. Subtract $2\alpha/\sqrt\pi$ on the diagonal for the
same point in the lower interval, keeping the regular images. This follows
by taking the zero-separation limit of $\mathrm{erf}(\alpha r)/r$.

Poisson summation on the periodic subspace replaces the lower-interval
Gaussian sum by a Fourier series. The coefficient of $\cos(G\cdot r)$,
summing **both** signs of each nonzero vector, is

$$
F_g(s)=\frac{\pi^{(d-1)/2}}{\Omega}
\int_0^{\alpha^2}t^{-(d+1)/2}\exp[-s^2 t-g^2/(4t)]\,dt,
\qquad g=|G|.
$$

The following finite parts specify the gauge separately.

* **1D**. Put $x=(\alpha s)^2$, $a=g^2/(4\alpha^2)$. The change
  $t=\alpha^2 e^{-u}$ gives $F_g=L^{-1}\int_0^\infty e^{-a e^u-xe^{-u}}du$.
  The omitted tail beyond $U$ is bounded by $e^{-a e^U}/(La e^U)$.
  At $s=0$ this is $E_1(a)/L$. Subtract the $s=0$ integrand for the zero
  mode, giving $F_0=-\mathrm{Ein}(x)/L$, where
  $\mathrm{Ein}(x)=\int_0^x(1-e^{-v})dv/v=\gamma+\log x+E_1(x)$.
  Use $\sum_{k\ge1}(-1)^{k+1}x^k/(k\,k!)$ near zero, exactly zero on axis.
  The large-distance behavior is $-2\log(s)/L$ plus a constant. This
  convention shifts bare entries by $-2\log(\alpha'/\alpha)/L$ when
  changing the split. Adding $2\log(\alpha L)/L$ fixes a split-independent
  gauge. Both agree for neutral sources. A residual $Q$ produces a spurious
  asymptotic Ry potential difference $-4Q\log(s_2/s_1)/L$.
* **2D**. With $u=g/(2\alpha)$, $v=\alpha s$, integration gives
  $F_g=\pi[e^{gs}\mathrm{erfc}(u+v)+e^{-gs}\mathrm{erfc}(u-v)]/(Ag)$.
  This can be verified by differentiating in $\alpha$ with zero lower
  endpoint. Evaluate the first product as $e^{-u^2-v^2}\mathrm{erfcx}(u+v)$.
  The second product is bounded by two. Removing the common divergent
  lower endpoint gives
  $F_0=-2\pi[s\,\mathrm{erf}(v)+e^{-v^2}/(\alpha\sqrt\pi)]/A$.
  As $\alpha\to\infty$ this recovers $-2\pi |z|/A$ for signed normal
  separation $z$, the Green function of the plane-averaged Poisson equation.
  A neutral slab therefore has zero exterior fields asymptotically and
  $V(+\infty)-V(-\infty)=8\pi\sum_jq_j z_j/A$ in Ry in the same signed
  convention. A residual $Q$ yields exterior slopes $\mp4\pi Q/A$.
  A padded 3D calculation approaches the isolated slab after adding
  $4\pi p_z^2/V_{cell}$ Ry to its energy, up to residual nonzero-mode
  image interactions. Do not apply this correction to the exact slab.
* **3D**. Integration gives $4\pi e^{-g^2/(4\alpha^2)}/(\Omega g^2)$.
  Omit the uniform Fourier mode of the **full** periodic Green function,
  with conducting macroscopic convention. The real-space sum has mean
  $\Omega^{-1}\int_{\mathbb R^3}\mathrm{erfc}(\alpha r)/r\,d^3r
  =\pi/(\Omega\alpha^2)$, so subtract that constant from each bare entry.

A useful cutoff check for a skew cell is
$|n_i+(D^Tr)_i|\le |D_i|R$ whenever $|r+Bn|\le R$, and
$|m_i|\le |B_i|G_{max}/(2\pi)$ whenever $g\le G_{max}$.
Both follow by taking scalar products with the dual vectors. Real terms
decay at least as fast as $e^{-\alpha^2R^2}/R$, and the reciprocal integral
at $s=0$ bounds its magnitude at all $s$. Bounds on individual terms alone
are insufficient for a total error guarantee in a very anisotropic cell.

## Independent quadrature

Run `python tests/validation/madelung/independent_theta.py` with mpmath for a calculation without
a split parameter, production routines or inherited test scripts. For
a cubic cell of side $L$ with $h$ periodic half offsets and transverse
separation $s$, the potential at the positive site of a unit pair in Ry
before the ASA term is

$$
\frac{4}{L\sqrt\pi}\int_0^\infty
[\theta_3^d-1-\theta_3^{d-h}\theta_2^h e^{-s^2 t^2/L^2}]dt,
\qquad \theta_j=\theta_j(0,e^{-t^2}).
$$

This uses the unsplit Gaussian representation and separability. The
subtracted one omits the own point. Near zero the modular transform gives
$\theta_{2,3}\simeq\sqrt\pi/t$ with exponentially small corrections.
The 3D result uses Gaussian ordering, consistent with the conducting
convention. Alternating simple cubic NaCl uses $\theta_4^3-1$ instead.
At 23 and 38 decimal digits of working precision the displayed results
agreed. For $L=6$, separation $(3,3,3)$ bohr, the 0D through 3D potentials
are respectively −0.384900179459751, −0.299322622684691,
−0.206607485878099 and −0.678453836484198 Ry. With only periodic half
offsets, the positive conventional constants in nearest-neighbor units
are 1.386294361119891, 1.615542626712825 and 1.762674773070988.
NaCl gives 1.747564594633182. These checks support the supplied cubic
results. The archived Python mock uses fixed integer boxes and fixed
160-point quadrature, aliases distances below 1e−12 to self and lacks
distinct-site identity. Its direct finite boxes need extrapolation.
Its wire zero mode uses the split-dependent gauge above. The mock is
unsuitable as a general error-controlled reference.

## Sources and limits of verification

* A.-K. Tornberg, [Adv. Comput. Math. 42, 227–248 (2016), preprint](https://arxiv.org/pdf/1404.3534).
  Equations (2), (5), (11)–(12), (21)–(24), (37)–(43) checked for
  the periodic sums, asymptotics, zero modes and self term. The Gram
  construction above extends the orthogonal coordinates used there.
* I.-C. Yeh and M. L. Berkowitz, [J. Chem. Phys. 111, 3155–3162 (1999)](https://doi.org/10.1063/1.479595),
  Eqs. (10)–(12) for the 3D slab correction in Coulomb units.
* D. E. Parry, [Surf. Sci. 49, 433–440 (1975)](https://doi.org/10.1016/0039-6028(75)90362-3).
  Publication verified. The full original equations were unavailable.
  The slab formula was checked against Tornberg. Yeh and Berkowitz
  reference 5 also cites the 1976 follow-up.
* H. L. Skriver and N. M. Rosengaard, [Phys. Rev. B 43, 9538–9549 (1991)](https://doi.org/10.1103/PhysRevB.43.9538).
  Bibliography and semi-infinite surface context verified. The full
  text was inaccessible for equation-level attribution of legacy terms.
