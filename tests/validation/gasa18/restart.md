# Continuing a fourth-order G-ASA calculation

Run the first segment with `gasa_density_order = 4` in `&self` and `fresh_start = .true.` in `&control`. G-ASA writes `gasa_restart.bin` after each successful radial rematch. It closes a temporary file before replacing the previous checkpoint. A fresh run ignores existing checkpoints.

To continue, set `fresh_start = .false.` and give `nstep` the number of **additional** iterations available. For example, if the last completed iteration was 70 and you set `nstep = 30`, the next iteration is 71 and the last possible one is 100. The usual convergence checks can stop the run earlier. There is no new input keyword.

Continue in the same directory, or copy the original physical inputs and `gasa_restart.bin` to a clean directory. Use the same build and numerical settings. The stream uses native compiler representations. The ordinary atom reader still needs a valid set of atom files and can prefer local `*_out.nml` files on continuation. The checkpoint supplies the mixed state. Neither `*_scf.nml` nor `*_out.nml` alone contains the T4 moments.

## Restored state

- Each site retains mixed PL and QL, VMAD, charge transfer, the signed radial marker, measured moment and magnitude. Collinear calculations retain their full common spin frame.
- T4 retains the mixed centroid offset, C₃ and C₄. Four-window runs also retain all 120 mixed powers per site and the three cuts relative to the Fermi level. The initial two-point seed and cut selection are skipped.
- The native radial solver replays the last rematch to regenerate the radial state, potential parameters, and projected SOC. The replay leaves the cumulative iteration and radial-pass counters unchanged. The linear mixer reads its previous state from PL and QL as usual. The next electronic solve refits the chemical potential.
- Iteration histories append using the original numbering. After an interruption, the code removes unfinished electronic rows beyond the last checkpoint before continuing. If a log is absent, the new file starts at the first resumed iteration. The final DOS and orbital outputs describe the new endpoint.

A missing checkpoint, a truncated or damaged stream, extra bytes, a version mismatch, or incompatible solver, lattice, site or mixing settings stop the continuation before SCF. Keep the files of different runs separate. Geometry, site ordering, spin mode, CCOR, solver, recursion depth, windows, mixing parameters and convergence threshold must match. Use a fresh calculation to change these settings. The checkpoint does not change the legacy second-order or HoH restart path.

## Validation

Run from the repository root with a new output directory.

```sh
python3 tests/validation/gasa18/restart.py restart_results --binary build/bin/rslmto.x
```

The driver compares four uninterrupted steps with two plus two across `nsp = 1…4`, both T4 window counts, real-space recursion, matched diagonalization and direct Fermi–Dirac occupations, CCOR off and on, antiparallel collinear seeds, tilted spin axes, partial direction mixing and a forced nonmagnetic site. It also checks a copied checkpoint without prior outputs, an interrupted history, rejection of invalid continuations and a run split before convergence. Histories include all energy terms and the core check. Final comparisons cover the checkpoint, report, Fermi energy, atomic files, spectra and applicable orbital moments.
