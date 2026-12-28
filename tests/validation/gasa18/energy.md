# G-ASA total energy and the original HoH path

The G-ASA result is an **internal energy estimate in Ry per primitive cell** for the spherical ASA density with monopole electrostatics. It uses the same filtered occupations as the calculation. The last electronic solve supplies the band sum. Its **input** radial state supplies all the double-counting integrals. Compare energies at fixed numerical resolution, radial closure and physical conventions. This test suite checks implementation consistency. It does not establish the accuracy of small energy differences against a full spatial calculation.

## Audit of the original code

The links point to the [pre-change revision](https://github.com/rslmtoasa/rslmtoasa/commit/e0696084887ab147f205d7679e71f99980699a27). The ordinary HoH route with no Hubbard correction is the reference here.

| Stage | Original calculation | Use in G-ASA |
|---|---|---|
| [SCF loop](https://github.com/rslmtoasa/rslmtoasa/blob/e0696084887ab147f205d7679e71f99980699a27/source/self.f90#L2192) | Recursion and DOS produce shell moments. The driver mixes the feedback, updates VMAD and rematches each sphere. | Use the generalized occupied moments directly. Retain the mixer, charge update, radial rematch and atom files. |
| [Radial valence sum](https://github.com/rslmtoasa/rslmtoasa/blob/e0696084887ab147f205d7679e71f99980699a27/source/self.f90#L4020) | NEWRHO forms $\sum_{\ell\sigma}(E_\nu Q_0+Q_1)$ in the local sphere gauge. RHOCOR supplies the core sum. | Keep both for inspection. T2 uses zero $Q_1$ in these fixtures. T4 carries the centroid offset times $Q_0$, or the summed first moments of the four windows. |
| [Coulomb potential](https://github.com/rslmtoasa/rslmtoasa/blob/e0696084887ab147f205d7679e71f99980699a27/source/self.f90#L5237) and [XC](https://github.com/rslmtoasa/rslmtoasa/blob/e0696084887ab147f205d7679e71f99980699a27/source/self.f90#L5466) | POISS0 sets the total electrostatic potential to zero at the sphere edge and retains its regular part at the nucleus. VXC0SP integrates the XC energy and spin-dependent potential. | Use the same quadratures, core partition and XC choice. Save the accepted integrals for an independent check of the final arithmetic. |
| [ATOMSC](https://github.com/rslmtoasa/rslmtoasa/blob/e0696084887ab147f205d7679e71f99980699a27/source/self.f90#L3697) and [cell sum](https://github.com/rslmtoasa/rslmtoasa/blob/e0696084887ab147f205d7679e71f99980699a27/source/self.f90#L2330) | The ordinary driver sums post-mix sphere ETOT, plus a fixed Hubbard term where enabled. I found no separate cell Madelung term at this summation. | Preserve the radial subtotal, replace its valence sum once, and add the monopole boundary and lattice energy once. G-ASA excludes U. The legacy calculation is unchanged. |

Write $S_v=$ SUMEV, $S_c=$ SUMEC, $I_C=$ RHOVH, $I_{xc}=$ RHOMU, $W=$ ZVNUCL and $E_{xc}=$ RHOEPS, summed over the cell. With zero applied field the definitions are

$$
\begin{aligned}
I_C &= \sum_i\int_i n_i(\mathbf r)\,v_{C,i}^{0}(\mathbf r)\,d^3r,
& W &= -\sum_i Z_i v^{0}_{C,i,\mathrm{reg}}(0),\\
I_{xc} &= \sum_{i\sigma}\int_i n_{i\sigma}(\mathbf r)\,v_{xc,i\sigma}(\mathbf r)\,d^3r,\\
T_{\mathrm{rad}} &= S_v + S_c - I_C - I_{xc},
& U_{\mathrm{rad}} &= \tfrac12(I_C+W),\\
E_{\mathrm{sph}} &= T_{\mathrm{rad}}+U_{\mathrm{rad}}+E_{xc}.
\end{aligned}
$$

The superscript $0$ denotes the boundary condition. The densities in the radial integrals include the core. The electron potential includes the nuclear attraction. The nucleus samples only the regular potential.

## Derivation for the generalized pencil

For positive definite overlap $O$ define $\widetilde H=O^{-1/2}HO^{-1/2}$ and $D=f(\widetilde H)$ in the symmetric Löwdin basis. Here $f$ includes the chosen finite-order filter for rs and matched. For k it is the ordinary Fermi–Dirac function. In the original basis $P=O^{-1/2}DO^{-1/2}$. With the normalized periodic trace including both spin channels,

$$
N=\operatorname{Tr}D=\operatorname{Tr}(PO),\qquad
B=\operatorname{Tr}(D\widetilde H)=\operatorname{Tr}(PH).
$$

The existing first occupied energy moments give $B$ directly. The orbital moment instead uses the full onsite block $D_{ii}$, including off-diagonal orbital elements. Neither energy nor angular momentum needs an energy-resolved Green function. SOC and the combined correction enter through the pencil. Adding a second SOC or CCOR energy to $B$ would count them twice.

For site $i$, let $N_i$ be the incoming mixed valence population, $q_i=N_i-Z_i^{\mathrm{val}}$ the **electron excess**, and $V_i$ the incoming VMAD. The [charge transfer](https://github.com/rslmtoasa/rslmtoasa/blob/e0696084887ab147f205d7679e71f99980699a27/source/mix.f90#L669) and [bulk potential](https://github.com/rslmtoasa/rslmtoasa/blob/e0696084887ab147f205d7679e71f99980699a27/source/charge.f90#L726) use Ry and include the factor of two. For a self-consistent neutral cell with unmixed VMAD,

$$
V_i=2\sum_j A_{ji}q_j+\frac{2q_i}{R_i},\qquad
E_M=\frac12\sum_i q_i V_i
=\sum_{ij}q_j A_{ji}q_i+\sum_i\frac{q_i^2}{R_i}.
$$

The last term restores the zero-boundary sphere contribution. Adding another $q_i^2/R_i$ would duplicate it. The generalized band energies already include the site potential. Convert the band sum to the local radial reference by subtracting $\sum_i N_i V_i$. The core eigenvalue sum is already local.

$$
\boxed{E_{\mathrm{G\!-\!ASA}}=E_{\mathrm{sph}}+E_M+
\underbrace{\left(B-\sum_i N_i V_i-S_v\right)}_{\Delta_{\mathrm{band}}}}
$$

Expanding the same expression makes the two potential subtractions explicit.

$$
E_{\mathrm{G\!-\!ASA}}=
B-\sum_i N_iV_i+S_c-\tfrac12 I_C+\tfrac12 W-I_{xc}+E_{xc}+E_M.
$$

This is an input-density band-sum estimate in the spirit of the [Harris–Foulkes bookkeeping, section 4.1.1](https://conquest.readthedocs.io/_/downloads/en/latest/pdf/#page=95). The boundary terms above follow from this code's own charge and Poisson routines. The equivalence between a full spatial density and this projected density has not been assumed. In particular, $\Delta_{\mathrm{band}}$ measures the mismatch of the electronic and radial first moments. It can survive convergence in T2. It is neither an SCF stopping criterion nor an error bar on the energy.

## Which iteration is being reported?

The G-ASA driver records the energy immediately after solving the electronic problem, before it projects and mixes the outgoing moments. The final DOS and onsite orbital moments use the same electronic state. The two atomic output sets carry the subsequent rematched radial parameters for continuation, including their usual local ETOT. Their sum alone cannot recover the reported cell energy. In a two-step run the first rematched atomic outputs supply the second row's radial terms.

The file `gasa_energy.dat` records one row per electronic step. Columns 2 through 12 and 14 through 16 are in Ry per cell.

| Columns | Meaning |
|---|---|
| 1 | Iteration |
| 2, 3 | Occupied band sum $B$ and $\sum_i N_iV_i$ |
| 4, 5 | Local radial valence and core sums |
| 6, 7, 8 | Radial kinetic, Coulomb and XC energies |
| 9, 10, 11 | Sphere subtotal, monopole correction and $\Delta_{\mathrm{band}}$ |
| 12 | Energy estimate |
| 13 | Net excess electrons per cell |
| 14, 15, 16 | RHOVH, RHOMU and signed ZVNUCL |
| 17 | Core partition and spin-channel principal quantum number check, 1 for pass |

Only a converged, neutral result with a consistent core partition and no common-moment field receives the `G-ASA total energy (Ry)` line in `report.out`. Other rows are diagnostic. The expression excludes entropy, orbital-polarization feedback, multipole electrostatics and a full spatial reconstruction of interstitial and overlap charge. It should not be interpreted as a variational free energy or a validated magnetocrystalline anisotropy energy.

## Energy-zero test

An overall shift $\delta$ requires $H'=H+\delta O$, $\mu'=\mu+\delta$ and $B'=B+\delta N$. The local reference subtraction cancels the shift and $E_M$ is invariant by neutrality. For CCOR, $O=O_0+K$ where $K=K_2+K_3$. The [scalar builder](https://github.com/rslmtoasa/rslmtoasa/blob/e0696084887ab147f205d7679e71f99980699a27/source/hamiltonian_ccor.f90#L646) uses the surface potential in the sphere reference. The single-site path previously omitted $V_i K$ when restoring the global reference. The multisite path already used the sphere-area-weighted shift.

A 0.125 Ry shift of the one-site bcc Fe CCOR fixture previously left a $7.50\times10^{-4}$ Ry residual in $B-\delta N$. The single-site scalar and spinor paths now restore the missing term. The finite bisection for the Jackson interval starts from the mean energy at $\Gamma$, including both spins, so translating the energy reference also translates its search interval. This choice can slightly change the old finite-order G-ASA results even at zero shift. It leaves the number of bisections and Jackson coefficients unchanged.

## Reproduction and acceptance checks

Run from the repository root with a new destination and the [build environment](README.md#reproduction). Supply `--baseline` with the original executable built using identical options for the optional HoH comparison. Omit both executable options to audit an existing run.

~~~sh
python3 tests/validation/gasa18/energy.py energy_runs --binary build-gasa/bin/rslmto.x --jobs 3
python3 tests/validation/gasa18/energy.py energy_runs
~~~

The tests use $4^3$ repetitions, `lld=200` and the existing Fe, CuPt and FeCo inputs. The matched eigensolver and real-space recursion share the occupation filter. Ordinary k-space Fermi–Dirac occupations enter a separate gauge check. For every iteration the driver reconstructs $B$ from site and shell centroids, replays the mixed charges, evaluates the B2 potential from an independent Ewald constant, and reconstructs the energy from the raw Coulomb, XC and nuclear terms. A one-step CuPt run also checks the next iteration's radial inputs against both atomic file sets.

| Converged control | Iterations | Absolute RS minus matched energy (Ry per cell) | RS $\Delta_{\mathrm{band}}$ (Ry per cell) |
|---|---:|---:|---:|
| Fe, scalar T2, CCOR off | 51 | $3.69\times10^{-10}$ | $-4.49\times10^{-6}$ |
| Fe, collinear SOC T4, one window, CCOR on | 47 | $1.36\times10^{-12}$ | $3.59\times10^{-9}$ |
| CuPt, collinear SOC T4, four windows, CCOR on | 87 | $1.46\times10^{-11}$ | $7.28\times10^{-11}$ |
| FeCo, noncollinear SOC T4, four windows, CCOR off | 110 | 0 at recorded precision | $-5.18\times10^{-10}$ |

These are regression values from the GNU Fortran, OpenBLAS and FFTW build. The fixtures vary several settings, so comparing the rows does not measure the effect of T4 alone.

The initial trial bound of $10^{-8}$ Ry on **every intermediate total** was exceeded at Fe T2 iteration 37. The independently evolving radial subtotals differed by $2.01\times10^{-8}$ Ry out of a total difference of $2.03\times10^{-8}$ Ry. The pre-change executable also gave a $1.94\times10^{-8}$ Ry radial difference at this point. Reusing the same step-36 atom as input for both electronic solvers gave equal totals and a maximum difference of $6.67\times10^{-16}$ Ry across the energy terms.

The regression prints the intermediate peak and checks identical-input agreement below $10^{-11}$ Ry, agreement of the Madelung and band corrections throughout below $10^{-9}$ Ry and converged cell energies below $5\times10^{-9}$ Ry. The independent energy replay and common-reference tests have a $2\times10^{-10}$ Ry tolerance. No native convergence threshold was changed.
