# Final G-ASA spectra and local orbital moments

All three G-ASA solvers write the following files once after the SCF loop. Their chemical potential, energy scale and orbital projections belong to the last electronic solve, before the next radial rematch. Check `Converged = T` in `report.out` before interpreting the result as self-consistent. An exhausted run also provides a diagnostic spectrum.

The first column is always \(E-E_F\) in Ry. All DOS values are states/Ry in the symmetric Löwdin basis. Files use whitespace-separated columns with extra precision for small components. Read them with a whitespace parser such as NumPy `loadtxt`.

| File | Columns after energy |
|---|---|
| `totaldos.out` | Total DOS per cell |
| `magneticdos.out` | Up, down, half the three Pauli components in x, y, z order, half the total DOS |
| `<site>_dos.out` | Site total, up, down |
| `<site>_orbital_dos.out` | Nine up orbitals followed by nine down orbitals |

The site stem is the atomic symbol from the input, including any numeric suffix. Missing symbols fall back to `atom<index>`. If stems coincide, every stem gains `_<index>`. Use distinct symbols for all independent sites so their atomic namelists also have unique names.

The usual `*_out.nml` and `*_scf.nml` files contain the final rematched radial state. With `keep_input=.true.`, `fermi.out` contains the last electronic chemical potential. Use the standard DOS files directly in plotting and analysis scripts. G-ASA generates them automatically with `post_processing='none'`. A separate legacy `dos_frozen`, band or transport calculation can build a different Hamiltonian and overwrite the DOS. Use a separate directory for such comparisons.

## Spin and orbital conventions

Up and down are positive populations along laboratory z for all four spin modes. They sum to the total. The magnetic columns follow the existing convention of `bands%calculate_fermi`. Multiply the three magnetic columns by two to recover the Pauli spin density. The spectra describe the electronic state before any forced equal-channel constraint on the radial feedback.

The orbital order follows `hcpx`, with spherical harmonics \((-1)^mY_{\ell m}\) and \(m=+\ell,\ldots,-\ell\) for s, p and d. In either spin block the nine magnetic quantum numbers are `0, 1, 0, −1, 2, 1, 0, −1, −2`. Weighting by these numbers and integrating both spin channels over occupied energies gives the onsite \(\langle L_z\rangle/\hbar\), up to plotting resolution and broadening.

In scalar collinear mode (`nsp=1`) both atomic outputs have zero `lmom` even if the seed came from an SOC run. For `nsp=2,3,4`, `gasa_orbital.dat` lists iteration, site and all three components of the local valence angular momentum in ℏ. Both atomic output namelists store the same vector in `lmom`. The reported value is \(+\operatorname{Tr}(L D)\) in the real cubic basis. The corresponding electron magnetic moment in μB has the opposite sign. This onsite projection excludes itinerant orbital magnetization. No orbital polarization enters the SCF loop.

The coupled solver collects the spherical projections during the final full-density pass. The orbital trace is independent of spin frame. The common frame of `nsp=2` is rotated to laboratory coordinates for spin checks and spectra. Noncollinear Hamiltonians are already in the laboratory frame. In scalar `nsp=1` the solver reuses its last diagonal moments or eigenstate weights. On the complete periodic grid the real scalar Hamiltonian gives a real symmetric onsite spectral block, so the cross terms between real harmonics in quadrature cancel in each spherical diagonal.

## Energy grid and broadening

`energy_min`, `energy_max` and `channels_ldos` in `&energy` control the plot. The uniform energy grid follows the standard mesh convention with `channels_ldos + 10` points and a spacing adjusted to include the final Fermi level when possible. A narrow range can omit states. To capture all broadened bands, cover the center ± half width from columns 14 and 15 of the final row of `gasa.dat`. All plotted values outside the open rescaled interval \((-1,1)\) are zero. The grid affects no SCF integrals.

All plots use the same Jackson expansion with \(2\,\mathrm{lld}+2\) coefficients. In `rs` and `matched`, occupations use this same filter. The `k` control still uses ordinary 300 K Fermi–Dirac occupations on the eigenvalues. Its broadened plot need not reproduce the directly occupied density at finite depth. The DOS reconstruction works in energy batches and requires no energy-resolved Green function.

## Regression

From the project root choose a fresh destination and run

```bash
ulimit -s unlimited
python3 tests/validation/gasa18/spectra.py spectra-checks --binary build-gasa/bin/rslmto.x
```

The one-step fixtures test identical incoming states. They cover real space and matched diagonalization at all four spin modes, tilted and nonparallel FeCo moments, the nonmagnetic Pt SOC limit and direct Fermi–Dirac controls. Checks include positive densities, zero tails, Pauli bounds, site and orbital sums, lab-frame consistency, and saved `lmom` values. A dense grid independently integrates the orbital norms, valence charge, spin and spherical \(L_z\) against the directly occupied matrix diagnostics. These are implementation checks on fixed inputs.
