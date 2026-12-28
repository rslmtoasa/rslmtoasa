!------------------------------------------------------------------------------
! RS-LMTO-ASA
!------------------------------------------------------------------------------
!
! MODULE: Self
!
!> @author
!> Angela Klautau
!> Ramon Cardias
!> Lucas f. Campagna
!> S. Frota-Pessôa
!> Pascoal R. Peduto
!> Anders Bergman
!> S. B. Legoas
!> H. M. Petrilli
!> Ivan P. Miranda
!
! DESCRIPTION:
!> Module to handle self-consistent process
!------------------------------------------------------------------------------

module self_mod

   use mpi_mod
   use symbolic_atom_mod, only: symbolic_atom, save_state_scf
   use potential_mod, only: potential, average_spin_channels
   use logger_mod, only: g_logger
#ifdef USE_SAFE_ALLOC
   use safe_alloc_mod, only: g_safe_alloc
#endif
   use string_mod, only: real2str, int2str, fmt, sl, log2str
   use control_mod
   use lattice_mod
   use charge_mod
   use xc_mod
   use xc_radial_mod, only: radgra
   use radial_ground_state_mod, only: radial_ground_state
   use recursion_mod
   use density_of_states_mod
   use green_mod
   use bands_mod
   use energy_mod
   use hamiltonian_mod
   use magnetic_representation_mod, only: gbt_single_q
   use spin_density_mod, only: sd_constrained_spiral, sd_relaxed_reference
   use gasa_solver_mod, only: gasa_scalar_spectrum
   use mix_mod
   use reciprocal_mod
   use bdg_mod, only: bdg, bdg_reciprocal_source
   use electrostatics_multipole_mod, only: compute_dipole_moments, compute_multipoles
   use math_mod
   use precision_mod, only: rp
   use hubbard_spinor_mod, only: hubbard_d_tensor, hubbard_spinor_functional
   use timer_mod, only: g_timer
   use scf_guard_mod, only: guard_q0_capacity
   use namelist_generator_mod, only: namelist_generator
      use cfd
      use Parameters
#ifdef USE_MPI
   use mpi
#endif
   use basis_mod, only: nb, norb, spin_off, lmax_basis
   implicit none

   private

   ! Historical ATOMSC control predicates are kept as small pure procedures
   ! so the iteration policy can be tested independently of the physical
   ! residual observables. Production defaults remain historical unless the
   ! explicitly named test-only ATOMSC controls are supplied.
   public :: atomsc_solver_tolerance, atomsc_mixing_beta, atomsc_should_stop
   public :: fixed_u_r05_targets
   public :: vxc0sp_pbe_origin_derivatives
   public :: vxc0sp
   public :: poiss0
   !> Public audit seam for the unchanged scalar-relativistic GINTSR metric.
   public :: legacy_gintsr
   ! The atomic/XC radial representation has two local spin eigenchannels.
   ! This is independent of control%nsp, which selects the global Hamiltonian
   ! mode (and is not a channel-count field).
   integer, parameter, public :: RADIAL_XC_SPIN_CHANNELS = 2
   integer, parameter :: fixed_u_m0_a11_nshift = 8
   real(rp), parameter :: fixed_u_m0_a11_v(fixed_u_m0_a11_nshift) = &
      [-2.0e-2_rp, -1.0e-2_rp, -5.0e-3_rp, -2.5e-3_rp, &
        2.5e-3_rp,  5.0e-3_rp,  1.0e-2_rp,  2.0e-2_rp]

   ! Energies per cell in Ry. Every term belongs to the *input* of the
   ! last electronic solve, before QL, PL and the site potentials change.
   type :: gasa_energy
      real(rp) :: spheres = 0, madelung = 0, shift = 0, closure = 0, total = 0
      real(rp) :: net_charge = 0
      logical :: core_ok = .true.
   end type

   !> Module´s main structure
   type, public :: self
      !> Lattice
      class(lattice), pointer :: lattice
      !> Charge
      class(charge), pointer :: charge
      !> Control
      class(control), pointer :: control
      !> Symbolic atom
      class(symbolic_atom), dimension(:), pointer :: symbolic_atom
      !> Recursion
      class(recursion), pointer :: recursion
      !> Density of states
      class(dos), pointer :: dos
      !> Bands
      class(bands), pointer :: bands
      !> Energy
      class(energy), pointer :: en
      !> Mix
      class(mix), pointer :: mix
      !> Hamiltonian
      class(hamiltonian), pointer :: hamiltonian
      !> Green
      class(green), pointer :: green

      !> Fixed reference directions used by the constraining-field update.
      real(rp), dimension(:, :), allocatable :: constraint_reference
      !> Physical DFT total energy of the current density, excluding the
      !> auxiliary constraining-field operator (Ry).
      real(rp) :: physical_total_energy
      !> Numerical penalty/controller merit value returned by the most recent
      !> constraint update (Ry).  This is not part of physical_total_energy.
      real(rp) :: constraint_penalty_energy
      !> Expectation value <V_constraint> = sum_i B_i^con dot m_i (Ry).  This
      !> is a field/eigenvalue bookkeeping diagnostic, not a DFT energy term.
      real(rp) :: constraint_field_coupling_energy
      !> Deprecated compatibility alias for constraint_penalty_energy.
      real(rp) :: constraint_energy
      !> RMS angular constraint metric from the most recent update (radians).
      real(rp) :: constraint_metric
      !> Declared convergence tolerance for the angular constraint metric.
      real(rp) :: constraint_tolerance
      !> Whether the most recent constraint update satisfies its tolerance.
      logical :: constraint_converged
      !> Controller-update number represented by the stored diagnostics.
      integer :: constraint_iteration
      !> True after the optional machine-readable file has received its header.
      logical :: constraint_diagnostics_header_written
      !> True after the optional WP12 SCF trace has received its header.
      logical :: gbt_scf_diagnostics_header_written
      !> User-controlled temporary symmetry-breaking field state.  This is
      !> deliberately separate from the persistent constraint machinery.
      logical :: magnetic_seed_active
      integer :: magnetic_seed_steps
      real(rp) :: magnetic_seed_field
      logical :: magnetic_seed_enable
      !> Measured moment entering the current SCF iteration.  `mix%mag_old`
      !> intentionally stores the frame marker, not this physical vector.
      real(rp), dimension(:, :), allocatable :: gbt_scf_in_moment
      !> L1 checksum of the ordinary potential used by a fixed-potential pass.
      real(rp) :: fixed_potential_checksum = 0.0_rp
      !> Maximum ordinary-potential drift after restoration in the most recent
      !> fixed-potential constraint step; this is the frozen-potential audit value.
      real(rp) :: fixed_potential_max_drift = 0.0_rp
      !> Diagnostic magnitude of the temporary DOS-side update before the fixed
      !> potential snapshot is restored.
      real(rp) :: fixed_potential_transient_drift = 0.0_rp

      !TODO: check description
      !> If true treats all atoms as inequivalents. Default: true.
      !>
      !> If true treats all atoms as inequivalents.
      !>
      !> Default: true for all kind of calculations. If false, the user may provide the final lines of old format self file in a different file.
      logical :: all_inequivalent
      !> One charge-preserving nonmagnetic constraint per SCF atom.
      logical, allocatable :: force_nonmagnetic(:)

      ! Calculation type dependents
      !TODO: lack description
      !> Default: 8
      !>
      !> Default: 8
      integer :: init

      !> Use same value of @ref ws for all atoms. Default: true.
      !>
      !> Use same value of @ref ws for all atoms. If true, @ref ws´s size is one slot of memory, else it is @ref lattice.nrec
      !>
      !> Default: true.
      logical :: ws_all

      !> Wigner Seitz Radius
      !>
      !> Wigner Seitz Radius. If @ref ws_all is true, @ref ws´s size is one slot of memory, else it is @ref lattice.nrec
      real(rp), dimension(:), allocatable :: ws

      ! Mixing parameters

      !> Use same value of @ref mix for all atoms. Default: true.
      !>
      !> Use same value of @ref mix for all atoms. If true, @ref mix´s size is one slot of memory, else it is @ref lattice.nrec
      !>
      !> Default: true.
      logical :: mix_all

      ! Magnetic mixing parameters

      !> If true enable spin-(up/down) mixing. Default: false.
      !>
      !> If true enable spin-(up/down) mixing, else disable.
      !>
      !> Default: false.
      logical :: magnetic_mixing

      !> Use same value of @ref mixmag for all atoms. Default: true.
      !>
      !> Use same value of @ref mixmag for all atoms. If true, @ref mixmag´s size is one slot of memory, else it is @ref lattice.nrec
      !>
      !> Default: true.
      logical :: mixmag_all

      !> Spin-(up/down) occupation in self-consistent calculation. Default: 0.05.
      !>
      !> Spin-(up/down) occupation in self-consistent calculation.
      !>
      !> Default: 0.05.
      real(rp), dimension(:), allocatable :: mixmag

      ! Convergence parameters

      !> Number of steps in calculation. Default: 1.
      !>
      !> Number of steps in self-consistent calculation.
      !>
      !> Default: 1.
      integer :: nstep

      !> Convergency precision threshold. Default: 0.5d-10.
      !>
      !> Specify the precision required in charge density to stop the self-consistent process.
      !>
      !> Default: 0.5d-10.
      real(rp) :: conv_thr

      ! Optional R05 fixed-U tolerances. Nonpositive values select backend defaults.
      real(rp) :: r05_p_tolerance
      real(rp) :: r05_v_tolerance

      ! Constrains variables

      !> Freezes magnetic moment direction during nonlinear calculation. Default: false.
      !>
      !> Freezes magnetic moment direction during nonlinear calculation. Do not set true in collinear calculation.
      !>
      !> Default: false.
      logical :: freeze

      !> Freezes the strength of the spin-orbit coupling interaction to the assigned value in the potential file
      !>
      !> Freezes the strength of the spin-orbit coupling interaction to the assigned value in the potential file  
      !>
      !> Default: false.
      logical :: fix_soc


      !> Freezes the strength of the spin-orbit coupling interaction to the assigned value in the potential file
      !>
      !> Freezes the strength of the spin-orbit coupling interaction to the assigned value in the potential file  
      !>
      !> Default: false.
      real(rp) :: soc_scale
       

      !> If true rigid band calculations will performed for each atom. Default: false.
      !>
      !> If true rigid band calculations will performed for each atom. Using this option you should specify the variable @ref rb.
      !>
      !> Default: false.
      logical :: rigid_band

      !> Specify the number of rigid band calculation used for each atom.
      !>
      !> Specify the number of rigid band calculation used for each atom. The number of values provided should be the same as @ref lattice.nrec.
      integer, dimension(:), allocatable :: rb

      !> If true, performs a calculation with moment orbital polarization. Default: false.
      !>
      !> If true, performs a calculation with moment orbital polarization.
      !>
      !> Default: false.
      logical :: orbital_polarization

      !> Sum of eigen
      real(rp) :: totsumev
      !> Band energy
      real(rp) :: ebsum
      !> Total energy
      real(rp) :: esumn, esum
      !> Total energy w.o Madelung
      real(rp) :: esumc

      !> TODO: from commons.commons_caro
      integer, dimension(:), allocatable :: ifc
      integer :: ifcc

      ! TODO
      real(rp), dimension(:, :), allocatable :: vtn, vzt
      real(rp), dimension(:, :, :), allocatable :: fun2
      !> Radial functions of the last NEWRHO call per local atom for multipole_route = 'general' and for 'q10' with
      !> dipole_electrostatics, (mesh, l+1, spin, 1:7, local atom): phi, phidot, phiddot (large component), the same three
      !> (small component, JR = IR + NR), GFAC. Allocated by alloc_rad_fun (run_scf; for 'q10' also run_dos).
      real(rp), dimension(:, :, :, :, :), allocatable :: rad_fun
      !> Expansion energy EVAL of rad_fun, (l+1, spin, local atom).
      real(rp), dimension(:, :, :), allocatable :: rad_enu
      !> Local atom whose radial functions NEWRHO exports to rad_fun (0: none).
      integer :: rad_slot = 0

      ! TODO
      real(rp), dimension(:), allocatable :: bxc

      ! TODO max ws
      ! User in lmtst: MAKE POTENTIAL PARAMETERS TO SAME DNU VALUES
      real(rp) :: ws_max
      !> Logical variable to check if the calculation is converged.
      logical :: converged
      !> Last SCF iteration reached by the accepted state.
      integer :: converged_iteration

      !> Logical variable to control if initial
      ! potential parameters are calculated from moments
      logical :: cold
      character(len=16) :: gasa_solver = 'off'
      type(gasa_energy) :: gasa_e
      real(rp) :: gasa_radial_integrals(3) = 0
      integer :: gasa_density_order = 2
      integer :: gasa_density_windows = 1
      real(rp) :: gasa_cuts(3) = 0.0_rp, gasa_window_residual = 0.0_rp
      ! Mixed powers about the moving local E_nu, by window, shell, spin and site.
      real(rp), allocatable :: gasa_windows(:,:,:,:,:)
      ! Centroid offset and central moments C3, C4 per shell, spin and independent site.
      real(rp), allocatable :: gasa_extra(:,:,:,:)
      ! B.5 radial Gram matrices, 4x4 for magnetic SOC, 2x2 for equal channels.
      real(rp), allocatable :: gasa_xi(:,:,:,:)
      ! The radial problem uses one fixed quantization axis. The transverse
      ! electronic spin is a diagnostic only, outside the collinear mixer.
      real(rp) :: gasa_frame(3,3)
      real(rp), allocatable :: gasa_spin(:,:)
      ! nsp=3,4 use independent local channel axes in a periodic cell.
      real(rp), allocatable :: gasa_axes(:,:,:)
      complex(rp), allocatable :: gasa_rot(:,:,:)
      ! Last coupled pencil, retained only until the final orbital trace.
      complex(rp), allocatable :: gasa_h(:,:,:,:),gasa_o(:,:,:,:)
      type(gasa_scalar_spectrum) :: gasa_scalar
      real(rp) :: gasa_scale(3)
      real(rp) :: gasa_transverse = 0.0_rp
      real(rp) :: gasa_site_residual = 0.0_rp
      real(rp) :: gasa_residual = 0.0_rp
      logical :: gasa_ready = .false.
      integer :: gasa_passes = 0
      !> Experimental opt-in k-space reciprocal diagnostics path for SCF loop.
      logical :: use_kspace
      !> Coupled Kohn-Sham-BdG self-consistency inside self%run.
      logical :: use_bdg
      logical :: bdg_outer_converged = .false.
      !> Cached reciprocal helper for k-space SCF branch (reused across iterations).
      type(reciprocal), allocatable :: reciprocal_scf_cache
      !> Persistent BdG-SCF input, Hamiltonian source, and gap/anomalous-density arrays.
      type(bdg), allocatable :: bdg_scf_input
      type(bdg_reciprocal_source), allocatable :: bdg_scf_src
      complex(rp), allocatable :: bdg_delta(:, :), bdg_chi(:, :)
      !> Opt-in source-connected fixed-Liechtenstein trace. Empty unless the
      !> RSLMTO_FIXED_U_TRACE environment variable names an output CSV file.
      character(len=1024), private :: fixed_u_trace_filename = ''
      character(len=128), private :: fixed_u_trace_run_id = 'run'
      real(rp), private :: fixed_u_trace_lambda = 1.0_rp
      logical, private :: fixed_u_trace_enabled = .false.
      logical, private :: fixed_u_trace_capture_only = .false.
      logical, private :: fixed_u_trace_moments_only = .false.
      logical, private :: fixed_u_trace_ql_only = .false.
      integer, private :: fixed_u_trace_iteration = 0
      integer, private :: fixed_u_trace_selected_iteration = 0
      integer, private :: fixed_u_trace_current_site = -1
      logical, private :: fixed_u_trace_capture_radial_state = .false.
      ! M0-only immutable snapshots from one selected outer iteration. These
      ! are diagnostic inputs for the later frozen radial replay and are never
      ! copied back into the live SCF atom or Hamiltonian.
      logical, private :: fixed_u_m0_snapshot_valid = .false.
      logical, private :: fixed_u_m0_p_available = .false.
      integer, private :: fixed_u_m0_snapshot_iteration = -1
      real(rp), allocatable, private :: fixed_u_m0_q0(:, :), fixed_u_m0_center(:, :), fixed_u_m0_q2(:, :)
      real(rp), allocatable, private :: fixed_u_m0_local_center(:, :), fixed_u_m0_local_q2(:, :), fixed_u_m0_trvp(:, :)
      real(rp), allocatable, private :: fixed_u_m0_vout_center(:, :), fixed_u_m0_vout_q2(:, :)
      real(rp), allocatable, private :: fixed_u_m0_pt_center(:, :), fixed_u_m0_pt_q2(:, :)
      real(rp), allocatable, private :: fixed_u_m0_t_vout(:, :), fixed_u_m0_t_pt(:, :)
      real(rp), allocatable, private :: fixed_u_m0_ql(:, :, :, :), fixed_u_m0_pl_diag(:, :, :, :)
      complex(rp), allocatable, private :: fixed_u_m0_vin(:, :, :)
      ! Full complex fixed-U convergence state.  These gates are inactive for
      ! no-U, SC-U, +V, and non-Liechtenstein workflows.
      logical, private :: fixed_u_residual_active = .false.
      logical, private :: fixed_u_residual_converged = .false.
      logical, private :: fixed_u_residual_physical = .false.
      real(rp), private :: fixed_u_rp_abs = huge(1.0_rp)
      real(rp), private :: fixed_u_rp_rel = huge(1.0_rp)
      real(rp), private :: fixed_u_rv_abs = huge(1.0_rp)
      real(rp), private :: fixed_u_rv_rel = huge(1.0_rp)
      real(rp), private :: fixed_u_antiherm_p = huge(1.0_rp)
      real(rp), private :: fixed_u_antiherm_v = huge(1.0_rp)
      integer, private :: fixed_u_worst_site = 0
      integer, private :: fixed_u_worst_l = -1

   contains
      procedure :: build_from_file
      procedure :: restore_to_default
      procedure :: print_state_formatted
      procedure :: print_state
      procedure :: print_state_full
      procedure :: run
      procedure :: run_fixed_potential_constraint_step
      procedure :: reset_constraint_for_fixed_potential
      procedure :: potential_checksum
      procedure :: finalize_kspace_scf_state
      procedure :: finalize_bdg_scf
      procedure, private :: run_bdg_dos
      procedure :: report
      procedure :: lmtst
      procedure :: is_converged
      procedure, private :: initialize_constraint_state
      procedure, private :: initialize_gbt_scf_diagnostics
      procedure, private :: set_magnetic_seed_state
      procedure, private :: apply_constraints
      procedure, private :: mix_magnetic_state
      procedure, private :: write_gbt_scf_diagnostics
      procedure, private :: run_scf
      procedure, private :: initialize_fixed_u_trace
      procedure, private :: reset_fixed_u_trace
      procedure, private :: write_fixed_u_trace
      procedure, private :: write_fixed_u_radial_trace
      procedure, private :: write_fixed_u_kspace_trace
      procedure, private :: write_fixed_u_rs_bonds
      procedure, private :: write_fixed_u_csv_row
      procedure, private :: write_fixed_u_total_energy
      procedure, private :: write_hubbard_moment_energy_diagnostics
      procedure, private :: validate_hubbard_mode_provenance
      procedure, private :: is_frozen_hubbard_host
      procedure, private :: mark_frozen_hosts
      procedure, private :: all_frozen_hubbard_hosts_local
      procedure, private :: is_eligible_local_hubbard
      procedure, private :: fixed_hubbard_energy_pout
      procedure, private :: write_fixed_u_radial_replay_input
      procedure, private :: write_fixed_u_radial_replay_output
      procedure, private :: verify_fixed_u_radial_replay
      procedure, private :: snapshot_fixed_u_m0_moments
      procedure, private :: replay_fixed_u_m0_moments
      procedure, private :: update_fixed_u_residuals
      procedure, private :: write_fixed_u_rs_green
      procedure, private :: write_hubbard_run_summary
      procedure, private :: atomsc
      procedure, private :: ftype
      procedure, private :: newrho
      procedure, private :: rhocor
      procedure, private :: vxc0sp
      procedure, private :: racsi
      !> @note B7.2: visibility widened from `private` to public. This is
      !> an ACCESS SPECIFIER CHANGE ONLY -- not one character of POTPAR’s
      !> body, nor of the radial solver it drives (RSEQSR/PHDFSR/RSQSR1/
      !> RSQSR2/FCTP/FCTP0/GINTSR), has been touched, so behaviour is
      !> bit-identical.
      !>
      !> Reason: B7 §1.6 requires the vacuum-lead parameter generator
      !> (source/vacuum_lead.f90) to produce empty-lattice parameters with
      !> *the code’s own radial solver driven at V(r) = const*, explicitly
      !> NOT by hand-coded spherical-Bessel expressions -- so that the
      !> representation, the gamma/o convention, the E_nu convention and
      !> the normalization come out automatically consistent with every
      !> other parameter set in the code. POTPAR is the only entry point
      !> that produces that set, and the entire solver beneath it is
      !> module-private, so the alternative was duplicating ~600 lines of
      !> physics-dense legacy code into a parallel copy that could silently
      !> drift out of convention. That is precisely the failure mode §1.6
      !> is written to prevent.
      !>
      !> POTPAR references no component of `self` whatsoever -- it reads
      !> only its `atom`, `V` and `ROFI` arguments -- so exposing it
      !> implies no SCF context and grants no access to `self`’s state.
      !> @endnote
      procedure :: potpar
      procedure, private :: update_gbt_constraint_field
      procedure, private :: write_kspace_scf_final_dos
      !> Occupied-state site moments used by the optional k-space SCF branch.
      procedure :: compute_kspace_spin_moments_spinor
      final :: destructor
   end type self

   interface
      module subroutine initialize_gasa_axis(this)
         class(self), intent(inout) :: this
      end subroutine initialize_gasa_axis
      module subroutine read_gasa_restart(this, iteration)
         class(self), intent(inout) :: this
         integer, intent(out) :: iteration
      end subroutine read_gasa_restart
      module subroutine write_gasa_restart(this, iteration)
         class(self), intent(inout) :: this
         integer, intent(in) :: iteration
      end subroutine write_gasa_restart
      module subroutine gasa_moments(this,iteration)
         class(self), intent(inout) :: this
         integer, intent(in) :: iteration
      end subroutine gasa_moments
      module subroutine gasa_orbitals(this)
         class(self), intent(inout) :: this
      end subroutine gasa_orbitals

      module subroutine update_gbt_constraint_field(this)
         class(self), intent(inout) :: this
      end subroutine update_gbt_constraint_field

      module subroutine write_kspace_scf_final_dos(this)
         class(self), intent(inout) :: this
      end subroutine write_kspace_scf_final_dos

      module subroutine compute_kspace_spin_moments_spinor(this, reciprocal_obj, site_mom)
         class(self), intent(in) :: this
         type(reciprocal), intent(in) :: reciprocal_obj
         real(rp), intent(out) :: site_mom(3, this%lattice%nrec)
      end subroutine compute_kspace_spin_moments_spinor

      module subroutine finalize_kspace_scf_state(this)
         class(self), intent(inout) :: this
      end subroutine finalize_kspace_scf_state

      module subroutine run_bdg_dos(this, iteration)
         class(self), intent(inout) :: this
         integer, intent(in) :: iteration
      end subroutine run_bdg_dos

      module subroutine finalize_bdg_scf(this)
         class(self), intent(inout) :: this
      end subroutine finalize_bdg_scf

      module subroutine initialize_fixed_u_trace(this)
         class(self), intent(inout) :: this
      end subroutine initialize_fixed_u_trace

      module subroutine reset_fixed_u_trace(this)
         class(self), intent(in) :: this
      end subroutine reset_fixed_u_trace

      module subroutine write_fixed_u_csv_row(this, unit, kind, iteration, stage, site, type_id, ell, spin, k, band, &
                                              row, col, order, weight, energy_value, scalar, re, im)
         class(self), intent(in) :: this
         integer, intent(in) :: unit, iteration, site, type_id, ell, spin, k, band, row, col, order
         character(len=*), intent(in) :: kind, stage
         real(rp), intent(in) :: weight, energy_value, scalar, re, im
      end subroutine write_fixed_u_csv_row

      module subroutine write_fixed_u_trace(this, stage, m1_out, pl_diag_out)
         class(self), intent(inout) :: this
         character(len=*), intent(in) :: stage
         complex(rp), intent(in), optional :: m1_out(:, :, :, :, :)
         real(rp), intent(in), optional :: pl_diag_out(:, :, :, :)
      end subroutine write_fixed_u_trace

      module subroutine write_fixed_u_rs_bonds(this, unit)
         class(self), intent(in) :: this
         integer, intent(in) :: unit
      end subroutine write_fixed_u_rs_bonds

      module subroutine write_fixed_u_radial_trace(this, atom, isite, v, rofi, rho_in, rho_out)
         class(self), intent(in) :: this
         class(symbolic_atom), intent(in) :: atom
         integer, intent(in) :: isite
         real(rp), intent(in) :: v(:, :), rofi(:)
         real(rp), intent(in) :: rho_in(:, :), rho_out(:, :)
      end subroutine write_fixed_u_radial_trace

      module subroutine write_fixed_u_radial_replay_input(this, atom, rofi, v, rho_in, pl, ql, ec_seed, ncore, tol, vhrmax, b_fsm, txc, hyperfine)
         class(self), intent(in) :: this
         class(symbolic_atom), intent(in) :: atom
         real(rp), intent(in) :: rofi(:), v(:, :), rho_in(:, :), pl(:, :), ql(:, :, :), ec_seed(:), tol
         integer, intent(in) :: ncore
         real(rp), intent(in) :: vhrmax, b_fsm
         integer, intent(in) :: txc
         logical, intent(in) :: hyperfine
      end subroutine write_fixed_u_radial_replay_input

      module subroutine write_fixed_u_radial_replay_output(this, rho, sumec, sumev)
         class(self), intent(in) :: this
         real(rp), intent(in) :: rho(:, :), sumec(:), sumev(:)
      end subroutine write_fixed_u_radial_replay_output

      module subroutine verify_fixed_u_radial_replay(this, atom, z, lmax, a, b, nr, rofi_base, v_base, rofi, v, rho_in, rho_actual, vhrmax, b_fsm, rvh_actual, reps_actual, rmu_actual, vnucl_actual, pl, ql, sumec_actual, sumev_actual, ec_seed, ev_seed, ec_actual, ev_actual, ncore, nval, tol)
         class(self), intent(inout) :: this
         class(symbolic_atom), intent(in) :: atom
         integer, intent(in) :: lmax, nr, ncore, nval
         real(rp), intent(in) :: z, a, b, rofi_base(nr), v_base(nr, 2), rofi(nr), v(nr, 2)
         real(rp), intent(in) :: rho_in(nr, 2), rho_actual(nr, 2), vhrmax, b_fsm
         real(rp), intent(in) :: rvh_actual(2), reps_actual(2), rmu_actual(2), vnucl_actual
         real(rp), intent(in) :: pl(lmax + 1, 2), ql(3, lmax + 1, 2), sumec_actual(2), sumev_actual(2)
         real(rp), intent(in) :: ec_seed(:), ev_seed(:), ec_actual(:), ev_actual(:), tol
      end subroutine verify_fixed_u_radial_replay

      module subroutine snapshot_fixed_u_m0_moments(this, m1, pl_diag, vin)
         class(self), intent(inout) :: this
         complex(rp), intent(in) :: m1(:, :, :, :, :), vin(:, :, :)
         real(rp), intent(in) :: pl_diag(:, :, :, :)
      end subroutine snapshot_fixed_u_m0_moments

      module subroutine replay_fixed_u_m0_moments(this, atom, z, lmax, a, b, nr, rofi, v, rho_in, rho_actual, pl_actual, ql_actual, ec_seed, ev_seed, ncore, nval, tol, rofi_base, v_base, vhrmax, b_fsm, rvh_actual, reps_actual, rmu_actual, vnucl_actual, sumec_actual, sumev_actual)
         class(self), intent(inout) :: this
         class(symbolic_atom), intent(in) :: atom
         integer, intent(in) :: lmax, nr, ncore, nval
         real(rp), intent(in) :: z, a, b, rofi(nr), v(nr, 2), rho_in(nr, 2), rho_actual(nr, 2)
         real(rp), intent(in) :: rofi_base(nr), v_base(nr, 2), vhrmax, b_fsm
         real(rp), intent(in) :: rvh_actual(2), reps_actual(2), rmu_actual(2), vnucl_actual
         real(rp), intent(in) :: sumec_actual(2), sumev_actual(2)
         real(rp), intent(in) :: pl_actual(lmax + 1, 2), ql_actual(3, lmax + 1, 2)
         real(rp), intent(in) :: ec_seed(:), ev_seed(:), tol
      end subroutine replay_fixed_u_m0_moments

      module subroutine update_fixed_u_residuals(this)
         class(self), intent(inout) :: this
      end subroutine update_fixed_u_residuals

      module subroutine write_fixed_u_total_energy(this)
         class(self), intent(in) :: this
      end subroutine write_fixed_u_total_energy

      module subroutine write_fixed_u_kspace_trace(this, capture_spectrum)
         class(self), intent(inout) :: this
         logical, intent(in) :: capture_spectrum
      end subroutine write_fixed_u_kspace_trace

      module subroutine write_fixed_u_rs_green(this, unit)
         class(self), intent(in) :: this
         integer, intent(in) :: unit
      end subroutine write_fixed_u_rs_green

      module subroutine write_hubbard_run_summary(this, radial_mode_source, radial_mode_reason)
         class(self), intent(in) :: this
         character(len=*), intent(in) :: radial_mode_source, radial_mode_reason
      end subroutine write_hubbard_run_summary

   end interface

   interface self
      procedure :: constructor
   end interface self

contains
   ! Capture M0 replay operands from one immutable outer-SCF iteration.  This
   ! routine is diagnostic-only: it reads P, M1, the Hamiltonian V_in, ql and
   ! the exact calculate_pl call inputs, then stores only replay scalars and
   ! snapshots.  It never writes to a live potential or Hamiltonian field.
   ! Replay the same accepted radial state twice with production PL inversion
   ! and NEWRHO: legacy spectral moments and the proposed local-potential
   ! moments.  All edits are made on independent atom/bands copies.  This is
   ! an opt-in M0 diagnostic and cannot feed any live SCF quantity.
   !> Report provisional fixed-U energy diagnostics without modifying the
   !> physical total-energy field.  P_out is the unmixed density from this
   !> iteration; V_in is the operator actually held by the Hamiltonian.
   subroutine write_hubbard_moment_energy_diagnostics(this)
      class(self), intent(inout) :: this
      complex(rp), allocatable :: density(:, :, :, :, :), potential(:, :, :, :, :)
      complex(rp) :: p_d(5, 5), v_d(5, 5)
      real(rp), allocatable :: e_int(:, :), e_dc(:, :), e_hub(:, :), tr_vp(:, :)
      real(rp) :: site_int, site_dc, site_hub, site_t, direct_t, etot_site
      real(rp) :: nup_site, ndn_site
      real(rp) :: total_int, total_dc, total_hub, total_t, total_t_actual, value_a, value_b, value_c
      real(rp) :: entropy, ts, value_a_f, value_b_f, value_c_f
      real(rp) :: production_hub, base_physical_energy
      real(rp), allocatable :: local_weights(:)
      integer :: ik_global
      logical :: entropy_available
      integer :: ia, plusbulk, itype, spin, i, j, flat, status, orbital_i, orbital_j
      character(len=40) :: p_residual_text, v_residual_text
      character(len=64) :: candidate_a, candidate_b, candidate_c
      character(len=64) :: entropy_text, ts_text, candidate_a_f_text, candidate_b_f_text, candidate_c_f_text

      if (.not. (this%hamiltonian%hubbard_u_general_check .or. this%hamiltonian%hubbard_u_impurity_check)) return
      entropy = 0.0_rp
      ts = 0.0_rp
      entropy_available = .false.
      if (this%use_kspace .and. allocated(this%reciprocal_scf_cache)) then
         if (allocated(this%reciprocal_scf_cache%eigenvalues) .and. &
             allocated(this%reciprocal_scf_cache%k_weights)) then
            allocate(local_weights(size(this%reciprocal_scf_cache%eigenvalues, 2)))
            do i = 1, size(local_weights)
               ik_global = i
               if (allocated(this%reciprocal_scf_cache%k_l2g_map)) then
                  if (i <= size(this%reciprocal_scf_cache%k_l2g_map)) &
                     ik_global = this%reciprocal_scf_cache%k_l2g_map(i)
               end if
               if (ik_global < 1 .or. ik_global > size(this%reciprocal_scf_cache%k_weights)) &
                  call g_logger%fatal('Mermin entropy: invalid local/global k-point map.', __FILE__, __LINE__)
               local_weights(i) = this%reciprocal_scf_cache%k_weights(ik_global)
            end do
            entropy = fermi_dirac_entropy(this%reciprocal_scf_cache%eigenvalues, local_weights, &
               this%reciprocal_scf_cache%fermi_level, &
               max(this%reciprocal_scf_cache%temperature*kB_Ry_per_K, 1.0e-10_rp))
#ifdef USE_MPI
            if (this%reciprocal_scf_cache%k_mesh_distributed_active) &
               call MPI_ALLREDUCE(MPI_IN_PLACE, entropy, 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
#endif
            ts = this%reciprocal_scf_cache%temperature*kB_Ry_per_K*entropy
            entropy_available = .true.
            deallocate(local_weights)
         end if
      end if
      if (rank /= 0) return
      production_hub = this%fixed_hubbard_energy_pout()
      base_physical_energy = this%physical_total_energy - production_hub
      allocate(density(this%lattice%ntype, 4, 2, 7, 7), potential(this%lattice%ntype, 4, 2, 7, 7))
      allocate(e_int(this%lattice%ntype, 4), e_dc(this%lattice%ntype, 4), &
               e_hub(this%lattice%ntype, 4), tr_vp(this%lattice%ntype, 4))
      density = cmplx(0.0_rp, 0.0_rp, rp)
      potential = cmplx(0.0_rp, 0.0_rp, rp)
      total_int = 0.0_rp
      total_dc = 0.0_rp
      total_hub = 0.0_rp
      total_t = 0.0_rp
      total_t_actual = 0.0_rp

      do ia = 1, this%lattice%nrec
         plusbulk = this%lattice%nbulk + ia
         ! Recursive indices address cluster sites, while the energy
         ! evaluator arrays are keyed by symbolic-atom type. In an impurity
         ! cluster ib(ia) is a geometric representative index, not that type.
         itype = plusbulk
         if (.not. allocated(this%symbolic_atom(plusbulk)%potential%hubbard_u) .or. &
             .not. allocated(this%symbolic_atom(plusbulk)%potential%hubbard_j)) cycle
         if (size(this%symbolic_atom(plusbulk)%potential%hubbard_u) < 3 .or. &
             size(this%symbolic_atom(plusbulk)%potential%hubbard_j) < 3) cycle
         if (abs(this%symbolic_atom(plusbulk)%potential%hubbard_u(3)) <= 1.0e-10_rp .and. &
             abs(this%symbolic_atom(plusbulk)%potential%hubbard_j(3)) <= 1.0e-10_rp) cycle
         density = cmplx(0.0_rp, 0.0_rp, rp)
         potential = cmplx(0.0_rp, 0.0_rp, rp)
         p_d = cmplx(0.0_rp, 0.0_rp, rp)
         v_d = cmplx(0.0_rp, 0.0_rp, rp)
         direct_t = 0.0_rp
         nup_site = 0.0_rp
         ndn_site = 0.0_rp
         do spin = 1, 2
            do i = 1, 5
               orbital_i = 4 + i + spin_off*(spin - 1)
               do j = 1, 5
                  orbital_j = 4 + j + spin_off*(spin - 1)
                  flat = (i - 1)*5 + j
                  p_d(i, j) = this%mix%ldm_new(ia, 3, spin, flat)
                  v_d(i, j) = this%hamiltonian%hubbard_u_pot(orbital_i, orbital_j, itype)
                  density(itype, 3, spin, i, j) = p_d(i, j)
                  potential(itype, 3, spin, i, j) = v_d(i, j)
               end do
            end do
            do i = 1, 5
               do j = 1, 5
                  direct_t = direct_t + real(v_d(i, j)*p_d(j, i), rp)
               end do
            end do
            if (spin == 1) then
               nup_site = sum([(real(p_d(i, i), rp), i=1,5)])
            else
               ndn_site = sum([(real(p_d(i, i), rp), i=1,5)])
            end if
         end do
         call this%hamiltonian%evaluate_hubbard_energy(density, potential, e_int, e_dc, e_hub, tr_vp)
         site_int = sum(e_int(itype, :))
         site_dc = sum(e_dc(itype, :))
         site_hub = sum(e_hub(itype, :))
         site_t = sum(tr_vp(itype, :))
         if (this%hamiltonian%hubbard_soc_experimental .and. this%control%nsp == 2) &
            call spinor_site_hubbard_energy(this%symbolic_atom(plusbulk)%potential, site_int, site_dc, site_hub)
         etot_site = this%symbolic_atom(plusbulk)%potential%etot
         p_residual_text = 'NA'
         v_residual_text = 'NA'
         if (this%fixed_u_residual_active) then
            p_residual_text = trim(fmt('e12.4', this%fixed_u_rp_abs))
            v_residual_text = trim(fmt('e12.4', this%fixed_u_rv_abs))
         end if
         value_a = 0.0_rp
         value_b = 0.0_rp
         value_c = 0.0_rp
         candidate_a = 'UNAVAILABLE'
         candidate_b = 'UNAVAILABLE'
         candidate_c = 'UNAVAILABLE'
         if (trim(this%hamiltonian%hubbard_radial_moments) == 'spectral') then
            value_a = etot_site - site_t + site_hub
            value_c = etot_site + site_hub
            candidate_a = trim(fmt('e24.16', value_a))
            candidate_c = trim(fmt('e24.16', value_c))
         else
            value_b = etot_site + site_hub
            candidate_b = trim(fmt('e24.16', value_b))
         end if
         if (this%hamiltonian%hubbard_log_level == 'summary') then
            call g_logger%info('HUBBARD_MOMENT_ENERGY_SITE site='//fmt('i0', ia)//' type='//fmt('i0', itype)// &
               ' n_up='//fmt('f10.6', nup_site)//' n_dn='//fmt('f10.6', ndn_site)// &
               ' moment='//fmt('f10.6', this%symbolic_atom(plusbulk)%potential%mtot)// &
               ' E_Hub='//fmt('e12.4', site_hub)//' P_res='//trim(p_residual_text)//' V_res='//trim(v_residual_text), &
               __FILE__, __LINE__)
         else
         call g_logger%info('HUBBARD_MOMENT_ENERGY_SITE site='//fmt('i0', ia)//' type='//fmt('i0', itype)// &
            ' n_up='//fmt('f10.6', nup_site)//' n_dn='//fmt('f10.6', ndn_site)// &
            ' moment='//fmt('f10.6', this%symbolic_atom(plusbulk)%potential%mtot)// &
            ' P_res='//trim(p_residual_text)//' V_res='//trim(v_residual_text)// &
            ' E_int='//fmt('e24.16', site_int)//' E_DC='//fmt('e24.16', site_dc)// &
            ' E_Hub='//fmt('e24.16', site_hub)//' t_in_out='//fmt('e24.16', site_t)// &
            ' t_U='//fmt('e24.16', site_t)// &
            ' t_total_actual_Vin='//fmt('e24.16', direct_t)// &
            ' direct_trace_check='//fmt('e24.16', direct_t-site_t)// &
            ' ETOT_selected='//fmt('e24.16', etot_site)//' candidate_a='//trim(candidate_a)// &
            ' candidate_b='//trim(candidate_b)//' candidate_c='//trim(candidate_c)// &
            ' candidate_F=UNAVAILABLE_GLOBAL_TS_NOT_SITE_DECOMPOSABLE'// &
            ' candidate_status=PROVISIONAL_ONLY', __FILE__, __LINE__)
         end if
         total_int = total_int + site_int
         total_dc = total_dc + site_dc
         total_hub = total_hub + site_hub
         total_t = total_t + site_t
         total_t_actual = total_t_actual + direct_t
      end do

      candidate_a = 'UNAVAILABLE'
      candidate_b = 'UNAVAILABLE'
      candidate_c = 'UNAVAILABLE'
      value_a_f = 0.0_rp
      value_b_f = 0.0_rp
      value_c_f = 0.0_rp
      if (trim(this%hamiltonian%hubbard_radial_moments) == 'spectral') then
         value_a = this%physical_total_energy - total_t + total_hub
         value_c = this%physical_total_energy + total_hub
         candidate_a = trim(fmt('e24.16', value_a))
         candidate_c = trim(fmt('e24.16', value_c))
         value_a_f = value_a - ts
         value_c_f = value_c - ts
      else
         if (this%is_eligible_local_hubbard() .and. &
             trim(this%hamiltonian%hubbard_radial_moments) == 'local') then
            value_b = this%physical_total_energy
         else
            value_b = this%physical_total_energy + total_hub
         end if
         candidate_b = trim(fmt('e24.16', value_b))
         value_b_f = value_b - ts
      end if
      entropy_text = 'UNAVAILABLE_KS_ONLY'
      ts_text = 'UNAVAILABLE_KS_ONLY'
      candidate_a_f_text = 'UNAVAILABLE'
      candidate_b_f_text = 'UNAVAILABLE'
      candidate_c_f_text = 'UNAVAILABLE'
      if (entropy_available) then
         entropy_text = trim(fmt('e24.16', entropy))
         ts_text = trim(fmt('e24.16', ts))
         if (candidate_a /= 'UNAVAILABLE') candidate_a_f_text = trim(fmt('e24.16', value_a_f))
         if (candidate_b /= 'UNAVAILABLE') candidate_b_f_text = trim(fmt('e24.16', value_b_f))
         if (candidate_c /= 'UNAVAILABLE') candidate_c_f_text = trim(fmt('e24.16', value_c_f))
      end if
      call g_logger%info('HUBBARD_MOMENT_ENERGY_TOTAL E_int='//fmt('e24.16', total_int)// &
         ' E_DC='//fmt('e24.16', total_dc)//' E_Hub='//fmt('e24.16', total_hub)// &
         ' E_Hub_P_OUT='//fmt('e24.16', production_hub)// &
         ' t_in_out='//fmt('e24.16', total_t)//' t_U='//fmt('e24.16', total_t)// &
         ' t_total_actual_Vin='//fmt('e24.16', total_t_actual)// &
         ' base_physical_total_energy='//fmt('e24.16', base_physical_energy)// &
         ' physical_total_energy='// &
         fmt('e24.16', this%physical_total_energy)//' candidate_a='//trim(candidate_a)// &
         ' candidate_b='//trim(candidate_b)//' candidate_c='//trim(candidate_c)// &
         ' entropy='//trim(entropy_text)//' TS='//trim(ts_text)// &
         ' candidate_a_F='//trim(candidate_a_f_text)//' candidate_b_F='//trim(candidate_b_f_text)// &
         ' candidate_c_F='//trim(candidate_c_f_text)// &
         ' candidate_status=PROVISIONAL_ONLY; unavailable candidates require the other radial representation', &
         __FILE__, __LINE__)
      deallocate(density, potential, e_int, e_dc, e_hub, tr_vp)
   end subroutine write_hubbard_moment_energy_diagnostics

   !> Clean bulk with fixed Liechtenstein U/J on the bulk types: the local radial-moment route applies.
   logical function is_eligible_local_hubbard(this) result(eligible)
      class(self), intent(in) :: this

      eligible = .false.
      ! U/J: explicit input for the types; the impurity-only form only on an impurity or surface cluster
      if (this%hamiltonian%hubbard_u_impurity_check) then
         if (this%control%calctype /= 'I' .and. this%control%calctype /= 'S') return
      else if (.not. this%hamiltonian%hubbard_u_general_check) then
         return
      end if
      ! Hamiltonian: Liechtenstein, lmax=2, collinear, first order, no constraints / SC-U / V
      if (.not. this%hamiltonian%fixed_u_local_scope(allow_hoh=.true., allow_noncollinear=.true.)) return
      ! spin: scalar nsp=1 without SOC, or bulk spinor U at nsp=2
      if (.not. ((this%control%nsp == 1 .and. .not. this%control%has_soc()) .or. &
                 (this%control%nsp >= 2 .and. this%hamiltonian%hubbard_soc_experimental))) return
      ! where: bulk without an embedded cluster, or an impurity or surface cluster
      ! (its recursion sites are the nrec types after the nbulk host types)
      if (this%control%calctype == 'B') then
         if (this%lattice%nbulk /= 0 .or. this%lattice%nrec /= this%lattice%ntype) return
      else if (this%control%calctype /= 'I' .and. this%control%calctype /= 'S') then
         return
      end if
      eligible = .true.
   end function is_eligible_local_hubbard

   logical function is_frozen_hubbard_host(this, atom_type) result(frozen)
      class(self), intent(in) :: this
      integer, intent(in) :: atom_type
      integer :: isite, cluster_site, mapped_type

      frozen = .false.
      if (this%control%calctype /= 'I' .and. this%control%calctype /= 'S') return
      if (.not. allocated(this%lattice%irec) .or. .not. allocated(this%lattice%ib) .or. &
          .not. allocated(this%lattice%iz)) then
         call g_logger%fatal('Cannot classify fixed-U provenance without the SCF host/recursion ownership maps.', &
            __FILE__, __LINE__)
         return
      end if
      if (this%lattice%nrec > size(this%lattice%irec) .or. this%lattice%nbulk > size(this%lattice%ib)) then
         call g_logger%fatal('Fixed-U SCF ownership map is shorter than lattice%nrec/nbulk.', __FILE__, __LINE__)
         return
      end if
      ! The recursion ownership map is the same map consumed by the SCF
      ! update: recursion index -> cluster site -> symbolic atom type.
      do isite = 1, min(this%lattice%nrec, size(this%lattice%irec))
         cluster_site = this%lattice%irec(isite)
         if (cluster_site < 1 .or. cluster_site > size(this%lattice%iz)) then
            call g_logger%fatal('Fixed-U recursion ownership map has an invalid cluster-site index.', __FILE__, __LINE__)
            return
         end if
         mapped_type = this%lattice%iz(cluster_site)
         if (mapped_type < 1 .or. mapped_type > size(this%symbolic_atom)) then
            call g_logger%fatal('Fixed-U recursion ownership map has an invalid symbolic atom type.', __FILE__, __LINE__)
            return
         end if
         if (mapped_type == atom_type) return
      end do
      ! A type is a frozen host only if the lattice host ownership table
      ! contains it. Unreferenced symbolic types are not inferred as hosts.
      do isite = 1, min(this%lattice%nbulk, size(this%lattice%ib))
         cluster_site = this%lattice%ib(isite)
         if (cluster_site < 1 .or. cluster_site > size(this%lattice%iz)) then
            call g_logger%fatal('Fixed-U frozen-host ownership map has an invalid cluster-site index.', __FILE__, __LINE__)
            return
         end if
         mapped_type = this%lattice%iz(cluster_site)
         if (mapped_type < 1 .or. mapped_type > size(this%symbolic_atom)) then
            call g_logger%fatal('Fixed-U frozen-host ownership map has an invalid symbolic atom type.', __FILE__, __LINE__)
            return
         end if
         if (mapped_type == atom_type) then
            frozen = .true.
            return
         end if
      end do
   end function is_frozen_hubbard_host

   subroutine mark_frozen_hosts(this)
      class(self), intent(inout) :: this
      integer :: ia

      do ia = 1, size(this%symbolic_atom)
         this%symbolic_atom(ia)%potential%frozen_host = this%is_frozen_hubbard_host(ia)
      end do
   end subroutine mark_frozen_hosts

   logical function all_frozen_hubbard_hosts_local(this) result(all_local)
      class(self), intent(in) :: this
      integer :: ia
      logical :: active, found

      all_local = .false.
      found = .false.
      do ia = 1, size(this%symbolic_atom)
         if (.not. this%is_frozen_hubbard_host(ia)) cycle
         if (.not. allocated(this%symbolic_atom(ia)%potential%hubbard_u) .or. &
             .not. allocated(this%symbolic_atom(ia)%potential%hubbard_j)) cycle
         active = any(abs(this%symbolic_atom(ia)%potential%hubbard_u) > 1.0e-10_rp) .or. &
                  any(abs(this%symbolic_atom(ia)%potential%hubbard_j) > 1.0e-10_rp)
         if (.not. active) cycle
         found = .true.
         if (.not. this%symbolic_atom(ia)%potential%hubbard_file_has_uj .or. &
             trim(this%symbolic_atom(ia)%potential%hubbard_radial_moments) /= 'local') return
      end do
      all_local = found
   end function all_frozen_hubbard_hosts_local

   subroutine validate_hubbard_mode_provenance(this)
      class(self), intent(inout) :: this
      integer :: ia, stored_nsp
      logical :: active
      logical :: frozen
      character(len=16) :: stored_mode, backend
      real(rp) :: run_axis(3), host_axis(3)

      backend = 'rs'
      if (this%use_kspace) backend = 'ks'
      ! nsp=2 run axis: reference of the first U-carrying site that is not a frozen host (constraint_target, else mom).
      run_axis = [0.0_rp, 0.0_rp, 1.0_rp]
      do ia = 1, size(this%symbolic_atom)
         if (.not. allocated(this%symbolic_atom(ia)%potential%hubbard_u) .or. &
             .not. allocated(this%symbolic_atom(ia)%potential%hubbard_j)) cycle
         if (.not. (any(abs(this%symbolic_atom(ia)%potential%hubbard_u) > 1.0e-10_rp) .or. &
                    any(abs(this%symbolic_atom(ia)%potential%hubbard_j) > 1.0e-10_rp))) cycle
         if (this%is_frozen_hubbard_host(ia)) cycle
         if (norm2(this%symbolic_atom(ia)%constraint_target) > 1.0e-12_rp) then
            run_axis = this%symbolic_atom(ia)%constraint_target/norm2(this%symbolic_atom(ia)%constraint_target)
         else if (norm2(this%symbolic_atom(ia)%potential%mom) > 1.0e-12_rp) then
            run_axis = this%symbolic_atom(ia)%potential%mom/norm2(this%symbolic_atom(ia)%potential%mom)
         end if
         exit
      end do
      do ia = 1, size(this%symbolic_atom)
         if (.not. allocated(this%symbolic_atom(ia)%potential%hubbard_u) .or. &
             .not. allocated(this%symbolic_atom(ia)%potential%hubbard_j)) cycle
         active = any(abs(this%symbolic_atom(ia)%potential%hubbard_u) > 1.0e-10_rp) .or. &
                  any(abs(this%symbolic_atom(ia)%potential%hubbard_j) > 1.0e-10_rp)
         if (.not. active) cycle

         frozen = this%is_frozen_hubbard_host(ia)

         if (frozen) then
            if (.not. this%symbolic_atom(ia)%potential%hubbard_file_has_uj) then
               call g_logger%fatal('host '//trim(this%symbolic_atom(ia)%element%symbol)//' was converged without U; '// &
                  'use a host converged at the same U, or remove U from that type', __FILE__, __LINE__)
            end if
            stored_nsp = this%symbolic_atom(ia)%potential%hubbard_nsp
            if (stored_nsp == 0) then
               stored_nsp = merge(2, 1, allocated(this%symbolic_atom(ia)%potential%ldm_spinor))
               if (rank == 0) call g_logger%info('Potential for symbolic atom '//fmt('i0', ia)// &
                  ' has no hubbard_nsp field; inferred nsp='//fmt('i0', stored_nsp)//' from its density-matrix file.', &
                  __FILE__, __LINE__)
            end if
            if (stored_nsp /= this%control%nsp .or. &
                (this%control%nsp == 2 .and. .not. allocated(this%symbolic_atom(ia)%potential%ldm_spinor))) then
               call g_logger%fatal('Frozen U-carrying host (symbolic atom '//fmt('i0', ia)//') was written at nsp='// &
                  fmt('i0', stored_nsp)//', run nsp='//fmt('i0', this%control%nsp)//'. Regenerate the host at nsp='// &
                  fmt('i0', this%control%nsp)//'.', __FILE__, __LINE__)
            end if
            if (this%control%nsp == 2) then
               host_axis = this%symbolic_atom(ia)%potential%hubbard_axis
               if (norm2(host_axis) <= 1.0e-12_rp) then
                  host_axis = [0.0_rp, 0.0_rp, 1.0_rp]
                  if (rank == 0) call g_logger%info('Potential for symbolic atom '//fmt('i0', ia)// &
                     ' has no hubbard_axis field; treating its axis as z.', __FILE__, __LINE__)
               end if
               if (norm2(cross_product(host_axis, run_axis)) > 1.0e-8_rp) then
                  call g_logger%fatal('Frozen U-carrying host (symbolic atom '//fmt('i0', ia)//') was written along axis ('// &
                     fmt('f8.5', host_axis(1))//','//fmt('f8.5', host_axis(2))//','//fmt('f8.5', host_axis(3))// &
                     '), run axis ('//fmt('f8.5', run_axis(1))//','//fmt('f8.5', run_axis(2))//','// &
                     fmt('f8.5', run_axis(3))//'). Regenerate the host along the run axis.', __FILE__, __LINE__)
               end if
            end if
            stored_mode = trim(this%symbolic_atom(ia)%potential%hubbard_radial_moments)
            if (len_trim(stored_mode) == 0) then
               if (rank == 0) call g_logger%warning('Legacy U-carrying potential for symbolic atom '//fmt('i0', ia)// &
                  ' has no hubbard_radial_moments field; its mode is unknown, accepting it as is; '// &
                  'restart the host once with the current version to record its mode.', __FILE__, __LINE__)
            else if (this%symbolic_atom(ia)%potential%hubbard_file_has_uj .and. &
                     trim(stored_mode) /= trim(this%hamiltonian%hubbard_radial_moments)) then
               call reset_hubbard_density_matrix(this%symbolic_atom(ia)%potential)
               if (rank == 0) call g_logger%warning('Frozen U-carrying host (symbolic atom '//fmt('i0', ia)// &
                  ') was written with hubbard_radial_moments='//trim(stored_mode)//', run uses '// &
                  trim(this%hamiltonian%hubbard_radial_moments)//': its density matrix is reset and the run continues; '// &
                  'the host is not self-consistent in the run mode, regenerate it for quantitative results.', __FILE__, __LINE__)
            end if
         end if

         if (.not. frozen) then
            stored_mode = trim(this%symbolic_atom(ia)%potential%hubbard_radial_moments)
            if (len_trim(stored_mode) == 0) then
               stored_mode = 'spectral'
               if (rank == 0) call g_logger%info('restart seed in '//trim(stored_mode)//', run uses '// &
                  trim(this%hamiltonian%hubbard_radial_moments)//'; seed will be rewritten', __FILE__, __LINE__)
            else if (trim(stored_mode) /= trim(this%hamiltonian%hubbard_radial_moments)) then
               call reset_hubbard_density_matrix(this%symbolic_atom(ia)%potential)
               if (rank == 0) call g_logger%warning('restart seed of symbolic atom '//fmt('i0', ia)//' was written with '// &
                  'hubbard_radial_moments='//trim(stored_mode)//', run uses '//trim(this%hamiltonian%hubbard_radial_moments)// &
                  ': its density matrix is reset and the run continues; the seed will be rewritten.', __FILE__, __LINE__)
            end if
         end if

         if (.not. frozen) then
            this%symbolic_atom(ia)%potential%hubbard_radial_moments = &
               trim(this%hamiltonian%hubbard_radial_moments)
            this%symbolic_atom(ia)%potential%hubbard_backend = trim(backend)
            this%symbolic_atom(ia)%potential%hubbard_nsp = this%control%nsp
         end if
      end do
      ! The RS block-recursion terminator is built in the global-z spin basis (KNOWN_ISSUES, S6b).
      if (this%control%nsp == 2 .and. .not. this%use_kspace .and. trim(this%control%recur) /= 'chebyshev' .and. &
          norm2(cross_product(run_axis, [0.0_rp, 0.0_rp, 1.0_rp])) > 1.0e-8_rp) then
         call g_logger%fatal("tilted spin axis requires recur='chebyshev' in RS (block recursion is not spin-rotation "// &
            "invariant, see KNOWN_ISSUES)", __FILE__, __LINE__)
      end if
   end subroutine validate_hubbard_mode_provenance

   real(rp) function fixed_hubbard_energy_pout(this) result(total_hub)
      class(self), intent(in) :: this
      complex(rp), allocatable :: density(:, :, :, :, :), potential(:, :, :, :, :)
      real(rp), allocatable :: e_int(:, :), e_dc(:, :), e_hub(:, :), tr_vp(:, :)
      complex(rp) :: p_d, v_d
      real(rp) :: e_int_s, e_dc_s, e_hub_s
      integer :: isite, itype, spin, i, j, flat, orbital_i, orbital_j

      total_hub = 0.0_rp
      if (.not. this%is_eligible_local_hubbard()) return
      if (trim(this%hamiltonian%hubbard_radial_moments) /= 'local') return

      if (this%control%nsp >= 2) then
         ! Spinor d shell: the full 10x10 P_out of every site.
         do isite = 1, this%lattice%nrec
            call spinor_site_hubbard_energy(this%symbolic_atom(this%lattice%nbulk + isite)%potential, e_int_s, e_dc_s, e_hub_s)
            total_hub = total_hub + e_hub_s
         end do
         return
      end if
      allocate(density(this%lattice%ntype, 4, 2, 7, 7), potential(this%lattice%ntype, 4, 2, 7, 7))
      allocate(e_int(this%lattice%ntype, 4), e_dc(this%lattice%ntype, 4), &
               e_hub(this%lattice%ntype, 4), tr_vp(this%lattice%ntype, 4))
      do isite = 1, this%lattice%nrec
         ! ib(isite) is a cluster-site index, not the type, in impurity and surface runs
         itype = this%lattice%nbulk + isite
         density = cmplx(0.0_rp, 0.0_rp, rp)
         potential = cmplx(0.0_rp, 0.0_rp, rp)
         do spin = 1, 2
            do i = 1, 5
               orbital_i = 4 + i + spin_off*(spin - 1)
               do j = 1, 5
                  orbital_j = 4 + j + spin_off*(spin - 1)
                  flat = (i - 1)*5 + j ! P_out is the just-computed unmixed LDM in ldm_new.
                  p_d = this%mix%ldm_new(isite, 3, spin, flat)
                  v_d = this%hamiltonian%hubbard_u_pot(orbital_i, orbital_j, itype)
                  density(itype, 3, spin, i, j) = p_d
                  potential(itype, 3, spin, i, j) = v_d
               end do
            end do
         end do
         call this%hamiltonian%evaluate_hubbard_energy(density, potential, e_int, e_dc, e_hub, tr_vp)
         total_hub = total_hub + sum(e_hub(itype, :))
      end do
      deallocate(density, potential, e_int, e_dc, e_hub, tr_vp)
   end function fixed_hubbard_energy_pout

   !> Reset the density matrix a potential file carried (written in the other radial-moment mode): P starts from zero and the
   !> first Green function provides it, as for a potential without a density-matrix file.
   subroutine reset_hubbard_density_matrix(site)
      type(potential), intent(inout) :: site

      if (allocated(site%ldm)) site%ldm = (0.0_rp, 0.0_rp)
      if (allocated(site%ldm_flatten)) site%ldm_flatten = 0.0_rp
      if (allocated(site%ldm_flatten_imag)) site%ldm_flatten_imag = 0.0_rp
      if (allocated(site%ldm_spinor)) site%ldm_spinor = (0.0_rp, 0.0_rp)
      if (allocated(site%ldm_spinor_prev)) site%ldm_spinor_prev = (0.0_rp, 0.0_rp)
      if (allocated(site%ldm_spinor_mix)) site%ldm_spinor_mix = (0.0_rp, 0.0_rp)
   end subroutine reset_hubbard_density_matrix

   !> Spinor d-shell E_int, E_DC and E_Hub (Ry) of one site from the full 10x10 P_out held in ldm_spinor.
   subroutine spinor_site_hubbard_energy(site, e_int, e_dc, e_hub)
      type(potential), intent(in) :: site
      real(rp), intent(out) :: e_int, e_dc, e_hub
      complex(rp) :: t(5, 5, 5, 5), v10(10, 10)

      if (.not. allocated(site%ldm_spinor)) error stop 'spinor Hubbard energy: the spinor density was not extracted'
      call hubbard_d_tensor(site%hubbard_u(3), site%hubbard_j(3), t)
      call hubbard_spinor_functional(t, site%hubbard_u(3), site%hubbard_j(3), site%ldm_spinor, e_int, e_dc, e_hub, v10)
   end subroutine spinor_site_hubbard_energy
   pure subroutine fixed_u_r05_targets(use_kspace, p_override, v_override, p_target, v_target)
      logical, intent(in) :: use_kspace
      real(rp), intent(in) :: p_override, v_override
      real(rp), intent(out) :: p_target, v_target

      ! KS keeps its frozen 1e-7 defaults; RS uses the approved density
      ! tolerance while retaining the same potential tolerance.
      p_target = fixed_u_density_tolerance
      v_target = fixed_u_potential_tolerance
      if (.not. use_kspace) p_target = 5.0e-7_rp
      if (p_override > 0.0_rp) p_target = p_override
      if (v_override > 0.0_rp) v_target = v_override
   end subroutine fixed_u_r05_targets

   pure function atomsc_solver_tolerance(iteration, drho_control, tolrsq) result(tolerance)
      integer, intent(in) :: iteration
      real(rp), intent(in) :: drho_control, tolrsq
      real(rp) :: tolerance

      tolerance = tolrsq
      if (iteration >= 2 .and. drho_control > 2.0_rp) tolerance = 1.0e-3_rp
   end function atomsc_solver_tolerance

   pure function atomsc_mixing_beta(iteration, drho_control, beta) result(beta1)
      integer, intent(in) :: iteration
      real(rp), intent(in) :: drho_control, beta
      real(rp) :: beta1

      beta1 = beta
      if (mod(iteration, 3) == 2 .and. drho_control < 1.0_rp) beta1 = 0.5_rp
   end function atomsc_mixing_beta

   pure function atomsc_should_stop(iteration, niter, drho_control, tolerance) result(should_stop)
      integer, intent(in) :: iteration, niter
      real(rp), intent(in) :: drho_control, tolerance
      logical :: should_stop

      should_stop = drho_control < tolerance .or. iteration == niter - 1
   end function atomsc_should_stop

   pure subroutine vxc0sp_pbe_origin_derivatives(n_radial_spin_channels, rhopp, rhod, rhodd)
      integer, intent(in) :: n_radial_spin_channels
      real(rp), dimension(2), intent(in) :: rhopp
      real(rp), dimension(2), intent(out) :: rhod, rhodd

      ! RHOPP contains raw physical second radial derivatives.  PBEGGA owns
      ! the regular spherical factor of three; only one local radial channel’s
      ! total-to-per-spin
      ! conversion belongs at this VXC0SP boundary.
      rhod = 0.0_rp
      if (n_radial_spin_channels == 1) then
         rhodd = 0.5_rp*rhopp(1)
      else
         ! XCPOT/PBEGGA receives the historical down/up ordering.
         rhodd(1) = rhopp(2)
         rhodd(2) = rhopp(1)
      end if
   end subroutine vxc0sp_pbe_origin_derivatives

   !---------------------------------------------------------------------------
   ! DESCRIPTION:
   !> @brief
   !> Constructor
   !
   !> @param[in] fname Namelist file
   !> @param[in] lattice_obj Pointer to system´s lattice
   !> @return type(self)
   !---------------------------------------------------------------------------
   function constructor(bands_obj, mix_obj) result(obj)
      type(self) :: obj
      type(bands), target, intent(in) :: bands_obj
      type(mix), target, intent(in) :: mix_obj

      obj%lattice => bands_obj%lattice
      obj%charge => bands_obj%recursion%hamiltonian%charge
      obj%control => bands_obj%lattice%control
      obj%symbolic_atom => bands_obj%symbolic_atom
      obj%recursion => bands_obj%recursion
      obj%dos => bands_obj%dos
      obj%bands => bands_obj
      obj%en => bands_obj%en
      obj%mix => mix_obj
      obj%hamiltonian => bands_obj%recursion%hamiltonian
      obj%green => bands_obj%green

      call obj%restore_to_default()
      call obj%build_from_file()
   end function constructor

   !---------------------------------------------------------------------------
   ! DESCRIPTION:
   !> @brief
   !> Destructor
   !---------------------------------------------------------------------------
   subroutine destructor(this)
      type(self) :: this
      if (allocated(this%force_nonmagnetic)) deallocate(this%force_nonmagnetic)
#ifdef USE_SAFE_ALLOC
      if (allocated(this%ws)) call g_safe_alloc%deallocate('self.ws', this%ws)
      if (allocated(this%mixmag)) call g_safe_alloc%deallocate('self.mixmag', this%mixmag)
      if (allocated(this%rb)) call g_safe_alloc%deallocate('self.rb', this%rb)
      if (allocated(this%bxc)) call g_safe_alloc%deallocate('self.bxc', this%bxc)
      if (allocated(this%vtn)) call g_safe_alloc%deallocate('self.vtn', this%vtn)
      if (allocated(this%vzt)) call g_safe_alloc%deallocate('self.vzt', this%vzt)
      if (allocated(this%fun2)) call g_safe_alloc%deallocate('self.fun2', this%fun2)
#else
      if (allocated(this%ws)) deallocate (this%ws)
      if (allocated(this%mixmag)) deallocate (this%mixmag)
      if (allocated(this%rb)) deallocate (this%rb)
#endif
      if (allocated(this%rad_fun)) deallocate (this%rad_fun, this%rad_enu)
      if (allocated(this%constraint_reference)) deallocate(this%constraint_reference)
      if (allocated(this%gbt_scf_in_moment)) deallocate(this%gbt_scf_in_moment)
      if (allocated(this%reciprocal_scf_cache)) deallocate(this%reciprocal_scf_cache)
   end subroutine destructor

   ! Member functions

   !---------------------------------------------------------------------------
   ! DESCRIPTION:
   !> @brief
   !> Read parameters from input file
   !---------------------------------------------------------------------------
   subroutine build_from_file(this)
      class(self), intent(inout) :: this

      ! variables associated with the reading processes
      integer :: iostatus, funit, i
      character(len=128) :: radial_mode_reason
      character(len=8) :: radial_mode_source

      include 'include_codes/namelists/self.f90'

      ! Save previous values
      all_inequivalent = this%all_inequivalent
      ws_all = this%ws_all
      mix_all = this%mix_all
      magnetic_mixing = this%magnetic_mixing
      mixmag_all = this%mixmag_all
      freeze = this%freeze
      rigid_band = this%rigid_band
      orbital_polarization = this%orbital_polarization
      init = this%init
      nstep = this%nstep
      conv_thr = this%conv_thr
      r05_p_tolerance = this%r05_p_tolerance
      r05_v_tolerance = this%r05_v_tolerance
      fix_soc = this%fix_soc
      soc_scale = this%soc_scale
      cold = this%cold
      gasa_solver = this%gasa_solver
      gasa_density_order = this%gasa_density_order
      gasa_density_windows = this%gasa_density_windows
      use_kspace = this%use_kspace
      use_bdg = this%use_bdg
      magnetic_seed_enable = this%magnetic_seed_enable
      magnetic_seed_steps = this%magnetic_seed_steps
      magnetic_seed_field = this%magnetic_seed_field
      force_nonmagnetic = this%force_nonmagnetic

      call move_alloc(this%ws, ws)
      call move_alloc(this%mixmag, mixmag)
      call move_alloc(this%rb, rb)

      ! Check if size is right
      if (size(mixmag) .ne. this%lattice%nrec) then
         call g_logger%error('resizing array "mixmag"', __FILE__, __LINE__)
         call g_logger%error('from '//int2str(size(mixmag))//' to '//int2str(this%lattice%nrec), __FILE__, __LINE__)
         call g_logger%error('If this variable is not in the namelist, it may cause errors', __FILE__, __LINE__)
         deallocate (mixmag)
         allocate (mixmag(this%lattice%nrec))
      end if
      if (size(ws) .ne. this%lattice%nrec) then
         call g_logger%error('resizing array "ws"', __FILE__, __LINE__)
         call g_logger%error('from '//int2str(size(ws))//' to '//int2str(this%lattice%nrec), __FILE__, __LINE__)
         call g_logger%error('If this variable is not in the namelist, it may cause errors', __FILE__, __LINE__)
         deallocate (ws)
         allocate (ws(this%lattice%nrec))
      end if
      if (size(rb) .ne. this%lattice%nrec) then
         call g_logger%error('resizing array "rb"', __FILE__, __LINE__)
         call g_logger%error('from '//int2str(size(rb))//' to '//int2str(this%lattice%nrec), __FILE__, __LINE__)
         call g_logger%error('If this variable is not in the namelist, it may cause errors', __FILE__, __LINE__)
         deallocate (rb)
         allocate (rb(this%lattice%nrec))
      end if

      ! Reading
      open (newunit=funit, file=this%lattice%control%fname, action='read', iostat=iostatus, status='old')
      if (iostatus /= 0) then
         call g_logger%fatal('file '//trim(this%lattice%control%fname)//' not found', __FILE__, __LINE__)
      end if

      read (funit, nml=self, iostat=iostatus)
      if (iostatus /= 0 .and. .not. IS_IOSTAT_END(iostatus)) then
         call g_logger%fatal('Invalid &self namelist; iostatus = '//int2str(iostatus), __FILE__, __LINE__)
      end if
      close (funit)

      ! Every rank reads the same flags; potential MPI buffers stay numeric.
      call move_alloc(force_nonmagnetic, this%force_nonmagnetic)
      do i = 1, this%lattice%nrec
         this%symbolic_atom(this%lattice%nbulk + i)%force_nonmagnetic = this%force_nonmagnetic(i)
         call this%symbolic_atom(this%lattice%nbulk + i)%enforce_nonmagnetic()
         if (rank == 0 .and. this%force_nonmagnetic(i)) then
            call g_logger%info('Forced nonmagnetic SCF atom '//int2str(i)//' ('// &
               trim(this%symbolic_atom(this%lattice%nbulk + i)%element%symbol)//')', __FILE__, __LINE__)
         end if
      end do

      ! Setting user values

      ! Control variables
      this%all_inequivalent = all_inequivalent

      ! Wigner Seitz Radius
      this%ws_all = ws_all
      if (ws_all) then
#ifdef USE_SAFE_ALLOC
         call g_safe_alloc%allocate('self.ws', this%ws, 1)
#else
         allocate (this%ws(1))
#endif
         this%ws(1) = ws(1)
      else
         call move_alloc(ws, this%ws)
      end if

      ! Mixing parameters
      this%mix_all = mix_all

      ! Magnetic mixing parameters
      this%magnetic_mixing = magnetic_mixing
      this%mixmag_all = mixmag_all
      if (magnetic_mixing) then
         if (mixmag_all) then
#ifdef USE_SAFE_ALLOC
            call g_safe_alloc%allocate('self.mixmag', this%mixmag, 1)
#else
            allocate (this%mixmag(1))
#endif
            this%mixmag(1) = mixmag(1)
         else
            call move_alloc(mixmag, this%mixmag)
         end if
      else
#ifdef USE_SAFE_ALLOC
         call g_safe_alloc%allocate('self.mixmag', this%mixmag, 0)
#else
         allocate (this%mixmag(0))
#endif
      end if

      ! Convergence parameters
      this%conv_thr = conv_thr
      this%nstep = nstep
      this%r05_p_tolerance = r05_p_tolerance
      this%r05_v_tolerance = r05_v_tolerance
      if (this%r05_p_tolerance > 0.0_rp .and. this%r05_p_tolerance > 1.0_rp) &
         call g_logger%fatal('self%r05_p_tolerance must be in (0,1].', __FILE__, __LINE__)
      if (this%r05_v_tolerance > 0.0_rp .and. this%r05_v_tolerance > 1.0_rp) &
         call g_logger%fatal('self%r05_v_tolerance must be in (0,1] Ry.', __FILE__, __LINE__)

      ! Constrains variables
      ! static magnetic momentum (non-linar calculation)
      this%freeze = freeze
      this%rigid_band = rigid_band
      this%fix_soc = fix_soc
      this%soc_scale = soc_scale

      ! Scaling SOC if soc_scale is defined. SOC scale default = 1.0d0
      
      do i = 1, this%lattice%ntype
         this%symbolic_atom(i)%potential%xi_p(:) = this%soc_scale*this%symbolic_atom(i)%potential%xi_p(:) 
         this%symbolic_atom(i)%potential%xi_d(:) = this%soc_scale*this%symbolic_atom(i)%potential%xi_d(:)
      end do
      ! number of loops to use rigid bands per atom
      call move_alloc(rb, this%rb)

      ! other variables
      this%orbital_polarization = orbital_polarization
      this%init = init
      this%cold = cold
      this%gasa_solver = trim(gasa_solver)
      this%gasa_density_order = gasa_density_order
      this%gasa_density_windows = gasa_density_windows
      if (gasa_density_windows /= 1 .and. gasa_density_windows /= 4) &
         call g_logger%fatal('gasa_density_windows must be 1 or 4.', __FILE__, __LINE__)
      if (gasa_density_windows == 4 .and. (gasa_density_order /= 4 .or. &
          (gasa_solver /= 'rs' .and. gasa_solver /= 'matched'))) &
         call g_logger%fatal('Four windows require GASA order 4 with rs or matched.', __FILE__, __LINE__)
      if (gasa_density_order /= 2 .and. gasa_density_order /= 4) &
         call g_logger%fatal('gasa_density_order must be 2 or 4.', __FILE__, __LINE__)
      if (gasa_density_order == 4 .and. this%gasa_solver == 'off') &
         call g_logger%fatal('Fourth-order density requires a GASA solver.', __FILE__, __LINE__)
      select case (this%gasa_solver)
      case ('off','rs','k','matched')
      case default
         call g_logger%fatal('gasa_solver must be off, rs, k or matched.', __FILE__, __LINE__)
      end select
      this%use_kspace = use_kspace
      this%use_bdg = use_bdg
      ! auto is resolved in hamiltonian when a nonzero fixed U/J is given (local if implemented, else spectral); without
      ! U it is spectral, a no-op (see hamiltonian%hubbard_radial_moments).
      radial_mode_reason = 'n/a'
      radial_mode_source = 'explicit'
      if (trim(this%hamiltonian%hubbard_radial_moments) == 'auto') then
         this%hamiltonian%hubbard_radial_moments = 'spectral'
         radial_mode_source = 'default'
         radial_mode_reason = 'auto resolves to spectral without a nonzero fixed U/J'
      else if (trim(this%hamiltonian%hubbard_radial_auto_reason) == 'local') then
         radial_mode_source = 'default'
         radial_mode_reason = "auto resolves to local with a nonzero fixed U/J; 'spectral' must be requested explicitly"
      else if (len_trim(this%hamiltonian%hubbard_radial_auto_reason) > 0) then
         radial_mode_source = 'default'
         radial_mode_reason = 'auto resolves to spectral, local is not implemented here: '// &
            trim(this%hamiltonian%hubbard_radial_auto_reason)
      end if
      call this%mark_frozen_hosts()
      call this%validate_hubbard_mode_provenance()
      call this%write_hubbard_run_summary(radial_mode_source, radial_mode_reason)
      this%magnetic_seed_enable = magnetic_seed_enable
      this%magnetic_seed_steps = magnetic_seed_steps
      this%magnetic_seed_field = magnetic_seed_field
      this%magnetic_seed_active = .false.
      if (this%magnetic_seed_enable) then
         if (associated(this%control) .and. this%control%constraints_enable) then
            call g_logger%fatal('magnetic_seed_enable cannot be combined with persistent magnetic constraints.', __FILE__, __LINE__)
         end if
         if (this%magnetic_seed_steps < 1) then
            call g_logger%fatal('magnetic_seed_steps must be positive when magnetic_seed_enable is true.', __FILE__, __LINE__)
         end if
         if (abs(this%magnetic_seed_field) <= tiny(1.0_rp)) then
            call g_logger%fatal('magnetic_seed_field must be nonzero when magnetic_seed_enable is true.', __FILE__, __LINE__)
         end if
         if (this%nstep > 0 .and. this%magnetic_seed_steps >= this%nstep) then
            call g_logger%fatal('magnetic_seed_steps must leave at least one fully unconstrained SCF iteration.', __FILE__, __LINE__)
         end if
      end if
      ! Initialize constraining facility if requested in control namelist
      if (associated(this%control)) then
         if (this%control%constraints_enable) then
            call initialize_cfd(this%lattice%nrec, 1, this%control%constraints_i_cons, this%control%constraints_code_prefac, &
                                this%control%constraints_diagnostics)
            call this%initialize_constraint_state()
         end if
         if (this%control%gbt_scf_diagnostics) call this%initialize_gbt_scf_diagnostics()
      end if
      if (associated(this%hamiltonian) .and. associated(this%control)) then
         if (trim(this%hamiltonian%magnetic_representation) == gbt_single_q .and. &
             trim(this%control%density_policy) == sd_relaxed_reference) then
            call g_logger%fatal('gbt_single_q with density_policy="relaxed_reference" is unsupported: '// &
                                'the GBT Hamiltonian requires a fixed rotating-frame reference axis.', &
                                __FILE__, __LINE__)
         end if
      end if
   end subroutine build_from_file

   !> Initialize the opt-in WP12 end-to-end SCF trace.
   !> The trace is one row per site and iteration, assembled after the radial
   !> update so old density, newly accumulated density, mixer state, next
   !> radial channels, Hamiltonian exchange, and separated energies are visible
   !> in a single record.
   subroutine initialize_gbt_scf_diagnostics(this)
      class(self), intent(inout) :: this
      integer :: unit, io_status

      this%gbt_scf_diagnostics_header_written = .false.
      if (rank /= 0) return
      open(newunit=unit, file='gbt_scf_diagnostics.dat', status='replace', action='write', iostat=io_status)
      if (io_status /= 0) then
         call g_logger%warning('Could not open gbt_scf_diagnostics.dat; WP12 trace disabled for this run.', &
                               __FILE__, __LINE__)
         return
      end if
      write(unit, '(a)') '# frame=GBT rotating primitive frame for gbt_single_q; ordinary active frame otherwise; energies=Ry'
      write(unit, '(a)') '# one row per site and SCF iteration; radial columns are summed l-channel ql(1,:,spin) values'
      write(unit, '(a)') '# iteration site policy representation in_frame_x in_frame_y in_frame_z in_moment_x in_moment_y in_moment_z incoming_magnitude in_ql_up in_ql_dn output_moment_x output_moment_y output_moment_z output_magnitude output_charge rho_uu rho_dd rho_ud_re rho_ud_im output_ql_up output_ql_dn projection_axis_x projection_axis_y projection_axis_z longitudinal_moment transverse_magnitude mixer_old_x mixer_old_y mixer_old_z mixer_new_x mixer_new_y mixer_new_z mixer_mix_x mixer_mix_y mixer_mix_z next_ql_up next_ql_dn next_potential_mom_x next_potential_mom_y next_potential_mom_z exchange_c0 exchange_w0 target_x target_y target_z field_x field_y field_z physical_total_energy constraint_penalty_energy constraint_field_coupling_energy constraint_metric'
      close(unit)
      this%gbt_scf_diagnostics_header_written = .true.
   end subroutine initialize_gbt_scf_diagnostics

   !> Set or release the explicitly requested temporary B_fsm seed.
   !> No constraint target, mixer state, or magnetic moment is modified here.
   subroutine set_magnetic_seed_state(this, iteration)
      class(self), intent(inout) :: this
      integer, intent(in) :: iteration
      logical :: active_now

      active_now = this%magnetic_seed_enable .and. iteration <= this%magnetic_seed_steps
      if (active_now .and. .not. this%magnetic_seed_active) then
         if (rank == 0) call g_logger%info('MAGNETIC_SEED temporary symmetry-breaking seed active: outer iteration '// &
                                           int2str(iteration)//', B_fsm='//real2str(this%magnetic_seed_field), __FILE__, __LINE__)
      else if (.not. active_now .and. this%magnetic_seed_active) then
         if (rank == 0) call g_logger%info('MAGNETIC_SEED released; subsequent SCF iterations are fully unconstrained.', &
                                           __FILE__, __LINE__)
      end if
      this%magnetic_seed_active = active_now
   end subroutine set_magnetic_seed_state

   !> Capture the fixed reference directions and the optional initial field.
   !> The state is stored on the same symbolic atoms consumed by the RS and
   !> reciprocal Hamiltonian builders, so a field is neither lost at the call
   !> boundary nor applied twice through separate potential paths.
   subroutine initialize_constraint_state(this)
      class(self), intent(inout) :: this
      integer :: ia, plusbulk

      integer :: unit, io_status

      if (allocated(this%constraint_reference)) deallocate(this%constraint_reference)
      allocate(this%constraint_reference(3, this%lattice%nrec))
      this%constraint_reference = 0.0_rp
      if (allocated(this%gbt_scf_in_moment)) deallocate(this%gbt_scf_in_moment)
      allocate(this%gbt_scf_in_moment(3, this%lattice%nrec))
      this%gbt_scf_in_moment = 0.0_rp
      do ia = 1, this%lattice%nrec
         plusbulk = this%lattice%nbulk + ia
         if (allocated(this%control%constraints_mom_ref) .and. &
             .not. (size(this%control%constraints_mom_ref, 1) == 1 .and. &
                    size(this%control%constraints_mom_ref, 2) == 1 .and. &
                    abs(this%control%constraints_mom_ref(1, 1)) <= tiny(1.0_rp))) then
            if (size(this%control%constraints_mom_ref, 1) /= 3 .or. &
                size(this%control%constraints_mom_ref, 2) /= this%lattice%nrec) then
               call g_logger%fatal('constraints_mom_ref must have shape (3,nrec); got ('// &
                                   fmt('i0', size(this%control%constraints_mom_ref, 1))//','// &
                                   fmt('i0', size(this%control%constraints_mom_ref, 2))//').', __FILE__, __LINE__)
            end if
            this%constraint_reference(:, ia) = this%control%constraints_mom_ref(:, ia)
         else
            this%constraint_reference(:, ia) = this%symbolic_atom(plusbulk)%potential%mom0(:)
         end if
         if (norm2(this%constraint_reference(:, ia)) <= tiny(1.0_rp)) then
            call g_logger%fatal('Constraint target for site '//fmt('i0', ia)//' has zero length.', __FILE__, __LINE__)
         end if
         this%symbolic_atom(plusbulk)%constraint_target = this%constraint_reference(:, ia)

         this%symbolic_atom(plusbulk)%mag_cfield = 0.0_rp
         if (allocated(this%control%constraints_bfield) .and. &
             .not. (size(this%control%constraints_bfield, 1) == 1 .and. &
                    size(this%control%constraints_bfield, 2) == 1 .and. &
                    abs(this%control%constraints_bfield(1, 1)) <= tiny(1.0_rp))) then
            if (size(this%control%constraints_bfield, 1) /= 3 .or. &
                size(this%control%constraints_bfield, 2) /= this%lattice%nrec) then
               call g_logger%fatal('constraints_bfield must have shape (3,nrec); got ('// &
                                   fmt('i0', size(this%control%constraints_bfield, 1))//','// &
                                   fmt('i0', size(this%control%constraints_bfield, 2))//').', __FILE__, __LINE__)
            end if
            this%symbolic_atom(plusbulk)%mag_cfield = this%control%constraints_bfield(:, ia)
         end if
      end do
      this%constraint_tolerance = this%control%constraints_tolerance
      this%constraint_metric = huge(1.0_rp)
      this%constraint_converged = .false.
      this%constraint_iteration = 0
      this%constraint_diagnostics_header_written = .false.
      this%gbt_scf_diagnostics_header_written = .false.
      if (this%control%constraints_diagnostics .and. rank == 0) then
         open(newunit=unit, file='constraint_diagnostics.dat', status='replace', action='write', iostat=io_status)
         if (io_status == 0) then
            write(unit, '(a)') '# frame=active_spin_frame; field_units=Ry; angle_units=rad'
            write(unit, '(a)') '# iteration site target_x target_y target_z actual_x actual_y actual_z moment_magnitude angular_error transverse_x transverse_y transverse_z Bx By Bz B_magnitude B_dot_target torque_x torque_y torque_z rms_angle'
            close(unit)
            this%constraint_diagnostics_header_written = .true.
         end if
      end if
   end subroutine initialize_constraint_state

   !> Write one complete WP12 SCF record per self-consistent site.
   !> `mix%qia_old` and `mix%qia_new` retain the radial channels entering and
   !> leaving the density step, while the current potential contains the
   !> channels that will enter the next Hamiltonian after `run_scf`.
   subroutine write_gbt_scf_diagnostics(this, iteration)
      class(self), intent(in) :: this
      integer, intent(in) :: iteration

      integer :: ia, plusbulk, lcount, unit, io_status
      real(rp) :: in_ql_up, in_ql_dn, out_ql_up, out_ql_dn
      real(rp) :: next_ql_up, next_ql_dn, in_moment(3), out_moment(3)
      real(rp) :: in_frame(3), target(3), axis(3), field(3), next_mom(3)
      real(rp) :: longitudinal, transverse, exchange_c0, exchange_w0, axis_norm
      real(rp) :: output_magnitude, incoming_magnitude, output_charge
      complex(rp) :: rho_uu, rho_dd, rho_ud

      if (.not. this%control%gbt_scf_diagnostics .or. rank /= 0) return
      if (.not. this%gbt_scf_diagnostics_header_written) return

      open(newunit=unit, file='gbt_scf_diagnostics.dat', status='unknown', action='write', &
           position='append', iostat=io_status)
      if (io_status /= 0) return

      do ia = 1, this%lattice%nrec
         plusbulk = this%lattice%nbulk + ia
         lcount = min(this%symbolic_atom(plusbulk)%potential%lmax, lmax_basis) + 1
         in_frame(:) = this%mix%mag_old(ia, :)
         if (sqrt(sum(in_frame(:)**2)) <= tiny(1.0_rp)) in_frame(:) = [0.0_rp, 0.0_rp, 1.0_rp]
         in_moment(:) = this%gbt_scf_in_moment(:, ia)
         incoming_magnitude = sqrt(sum(in_moment(:)**2))
         out_moment(:) = this%symbolic_atom(plusbulk)%potential%mom0(:)
         output_magnitude = this%symbolic_atom(plusbulk)%potential%mtot

         target(:) = this%symbolic_atom(plusbulk)%constraint_target(:)
         if (sqrt(sum(target(:)**2)) <= tiny(1.0_rp)) target(:) = in_frame(:)
         axis_norm = sqrt(sum(target(:)**2))
         if (axis_norm <= tiny(1.0_rp)) then
            axis(:) = [0.0_rp, 0.0_rp, 1.0_rp]
         else
            axis(:) = target(:)/axis_norm
         end if
         longitudinal = sum(out_moment(:)*axis(:))
         transverse = sqrt(max(sum(out_moment(:)**2) - longitudinal*longitudinal, 0.0_rp))
         field(:) = this%symbolic_atom(plusbulk)%mag_cfield(:)
         next_mom(:) = this%symbolic_atom(plusbulk)%potential%mom(:)

         in_ql_up = sum(this%mix%qia_old(ia, 1:lcount))
         in_ql_dn = sum(this%mix%qia_old(ia, lcount + 1:2*lcount))
         out_ql_up = sum(this%mix%qia_new(ia, 1:lcount))
         out_ql_dn = sum(this%mix%qia_new(ia, lcount + 1:2*lcount))
         output_charge = out_ql_up + out_ql_dn
         next_ql_up = sum(this%symbolic_atom(plusbulk)%potential%ql(1, 0:this%symbolic_atom(plusbulk)%potential%lmax, 1))
         next_ql_dn = sum(this%symbolic_atom(plusbulk)%potential%ql(1, 0:this%symbolic_atom(plusbulk)%potential%lmax, 2))

         exchange_c0 = 0.0_rp
         exchange_w0 = 0.0_rp
         if (allocated(this%symbolic_atom(plusbulk)%potential%cx1)) exchange_c0 = real(this%symbolic_atom(plusbulk)%potential%cx1(1), rp)
         if (allocated(this%symbolic_atom(plusbulk)%potential%wx1)) exchange_w0 = real(this%symbolic_atom(plusbulk)%potential%wx1(1), rp)

         rho_uu = (0.0_rp, 0.0_rp)
         rho_dd = (0.0_rp, 0.0_rp)
         rho_ud = (0.0_rp, 0.0_rp)
         if (this%use_kspace) then
            if (allocated(this%reciprocal_scf_cache)) then
               if (allocated(this%reciprocal_scf_cache%rf_density%rho)) then
                  rho_uu = sum(this%reciprocal_scf_cache%rf_density%rho(1, 1, :, ia, 1))
                  rho_dd = sum(this%reciprocal_scf_cache%rf_density%rho(2, 2, :, ia, 1))
                  rho_ud = sum(this%reciprocal_scf_cache%rf_density%rho(1, 2, :, ia, 1))
               end if
            end if
         else if (allocated(this%bands%rf_density%rho)) then
            rho_uu = sum(this%bands%rf_density%rho(1, 1, :, ia, 1))
            rho_dd = sum(this%bands%rf_density%rho(2, 2, :, ia, 1))
            rho_ud = sum(this%bands%rf_density%rho(1, 2, :, ia, 1))
         end if

         write(unit, '(2i8,1x,a,1x,a,51(1x,es20.12))') iteration, ia, &
            trim(this%control%density_policy), trim(this%hamiltonian%magnetic_representation), &
            in_frame(:), in_moment(:), incoming_magnitude, in_ql_up, in_ql_dn, out_moment(:), output_magnitude, &
            output_charge, real(rho_uu, rp), real(rho_dd, rp), real(rho_ud, rp), aimag(rho_ud), &
            out_ql_up, out_ql_dn, axis(:), longitudinal, transverse, this%mix%mag_old(ia, :), &
            this%mix%mag_new(ia, :), this%mix%mag_mix(ia, :), next_ql_up, next_ql_dn, next_mom(:), &
            exchange_c0, exchange_w0, target(:), field(:), this%physical_total_energy, &
            this%constraint_penalty_energy, this%constraint_field_coupling_energy, this%constraint_metric
      end do
      close(unit)
   end subroutine write_gbt_scf_diagnostics

   !> Apply the SCF magnetic-state contract at the mixer boundary.
   !> Under `constrained_spiral`, `mag_mix` is only a frame marker.  The
   !> longitudinal magnitude is carried by the mixed radial ql channels; the
   !> transverse output remains the measured residual and never rotates the
   !> reference used by the next Hamiltonian/density projection.  The legacy
   !> Cartesian mixer remains the explicit `relaxed_reference` behavior.
   subroutine mix_magnetic_state(this)
      class(self), intent(inout) :: this
      integer :: ia, plusbulk
      real(rp) :: axis(3), axis_norm

      if (trim(this%control%density_policy) == sd_constrained_spiral) then
         do ia = 1, this%lattice%nrec
            plusbulk = this%lattice%nbulk + ia
            axis(:) = this%mix%mag_old(ia, :)
            if (allocated(this%constraint_reference)) then
               if (sqrt(sum(this%constraint_reference(:, ia)**2)) > tiny(1.0_rp)) then
                  axis(:) = this%constraint_reference(:, ia)
               end if
            end if
            axis_norm = sqrt(sum(axis(:)**2))
            if (axis_norm <= tiny(1.0_rp)) axis(:) = [0.0_rp, 0.0_rp, 1.0_rp]
            if (axis_norm > tiny(1.0_rp)) axis(:) = axis(:)/axis_norm
            this%mix%mag_mix(ia, :) = axis(:)
            ! Keep this assignment explicit: `potential%mom` is the marker
            ! consumed by the Hamiltonian, not the transverse measured moment.
            this%symbolic_atom(plusbulk)%potential%mom(:) = axis(:)
         end do
      else if (trim(this%control%density_policy) == sd_relaxed_reference) then
         call this%mix%mix_magnetic_moments(this%mix%mag_old, this%mix%mag_new, &
                                            this%mix%mag_mix, this%symbolic_atom(:)%potential%mtot)
         do ia = 1, this%lattice%nrec
            plusbulk = this%lattice%nbulk + ia
            this%symbolic_atom(plusbulk)%potential%mom(:) = this%mix%mag_mix(ia, :)
         end do
      else
         call g_logger%fatal('Unknown density policy at SCF magnetic mixing boundary: '// &
                             trim(this%control%density_policy), __FILE__, __LINE__)
      end if
   end subroutine mix_magnetic_state

   !> Compute the next constraining field from the mixed moments and retain it
   !> on the symbolic atoms for the next Hamiltonian rebuild.
   subroutine apply_constraints(this)
      class(self), intent(inout) :: this
      real(rp), allocatable :: mom_in(:, :), mom_ref(:, :), bfield(:, :)
      real(rp) :: etcon
      type(constraint_diagnostics) :: diagnostics
      integer :: ia, plusbulk, unit, io_status
      real(rp) :: marker_sign

      if (.not. this%control%constraints_enable) then
         this%constraint_penalty_energy = 0.0_rp
         this%constraint_field_coupling_energy = 0.0_rp
         this%constraint_energy = 0.0_rp
         return
      end if

      allocate(mom_in(3, this%lattice%nrec), mom_ref(3, this%lattice%nrec), bfield(3, this%lattice%nrec))
      do ia = 1, this%lattice%nrec
         plusbulk = this%lattice%nbulk + ia
         ! The Hamiltonian keeps a collinear reference marker in GBT so the
         ! operator boundary cannot mistake a lab-frame transverse moment for
         ! the rotating-frame reference.  The actual measured vector remains
         ! the controller input through this separate state slot.
         if (trim(this%hamiltonian%magnetic_representation) == gbt_single_q .and. &
             norm2(this%symbolic_atom(plusbulk)%constraint_actual) > tiny(1.0_rp)) then
            mom_in(:, ia) = this%symbolic_atom(plusbulk)%constraint_actual(:)
         else
            ! Pass the measured moment, not its normalized direction.  The
            ! controller normalizes where required; the un-normalized vector
            ! is needed for the field-coupling diagnostic.
            mom_in(:, ia) = [this%symbolic_atom(plusbulk)%potential%mx, &
                             this%symbolic_atom(plusbulk)%potential%my, &
                             this%symbolic_atom(plusbulk)%potential%mz]
            if (norm2(mom_in(:, ia)) <= tiny(1.0_rp)) then
               mom_in(:, ia) = this%symbolic_atom(plusbulk)%potential%mom(:)
            end if
         end if
         mom_ref(:, ia) = this%constraint_reference(:, ia)
         bfield(:, ia) = this%symbolic_atom(plusbulk)%mag_cfield
      end do

      call constrain(mom_in, mom_ref, bfield, this%lattice%nrec, etcon, diagnostics_out=diagnostics)
      do ia = 1, this%lattice%nrec
         plusbulk = this%lattice%nbulk + ia
         this%symbolic_atom(plusbulk)%mag_cfield = bfield(:, ia)
         this%symbolic_atom(plusbulk)%constraint_actual = mom_in(:, ia)
         if (trim(this%hamiltonian%magnetic_representation) == gbt_single_q) then
            marker_sign = 1.0_rp
            ! In the fixed-axis policy the GBT marker follows the target
            ! reference, never the measured transverse/longitudinal output.
            if (trim(this%control%density_policy) == sd_constrained_spiral) then
               if (this%constraint_reference(3, ia) < 0.0_rp) marker_sign = -1.0_rp
            else if (mom_in(3, ia) < 0.0_rp) then
               marker_sign = -1.0_rp
            end if
            this%symbolic_atom(plusbulk)%potential%mom(:) = [0.0_rp, 0.0_rp, marker_sign]
         end if
      end do
      this%constraint_penalty_energy = diagnostics%controller_penalty_energy
      this%constraint_field_coupling_energy = diagnostics%field_coupling_energy
      ! Keep the old member as a source-compatible alias.  It is explicitly
      ! the controller penalty, never a contribution to physical_total_energy.
      this%constraint_energy = etcon
      this%constraint_metric = diagnostics%convergence_metric
      this%constraint_converged = this%constraint_metric <= this%constraint_tolerance
      this%constraint_iteration = diagnostics%iteration
      if (rank == 0) then
         call g_logger%info('CONSTRAINT penalty/controller energy (Ry) = '//fmt('f16.10', this%constraint_penalty_energy)// &
                            ' field coupling <Vcon> (Ry) = '//fmt('f16.10', this%constraint_field_coupling_energy)// &
                            ' RMS-angle = '//fmt('es12.4', this%constraint_metric), __FILE__, __LINE__)
      end if

      if (this%control%constraints_diagnostics .and. rank == 0) then
         open(newunit=unit, file='constraint_diagnostics.dat', status='unknown', action='write', &
              position='append', iostat=io_status)
         if (io_status == 0) then
            if (.not. this%constraint_diagnostics_header_written) then
               write(unit, '(a)') '# frame=active_spin_frame; field_units=Ry; angle_units=rad'
               write(unit, '(a)') '# iteration site target_x target_y target_z actual_x actual_y actual_z moment_magnitude angular_error transverse_x transverse_y transverse_z Bx By Bz B_magnitude B_dot_target torque_x torque_y torque_z rms_angle'
               this%constraint_diagnostics_header_written = .true.
            end if
            do ia = 1, this%lattice%nrec
               write(unit, '(2i8,20(1x,es20.12))') diagnostics%iteration, ia, &
                  diagnostics%target(:, ia), diagnostics%actual(:, ia), diagnostics%moment_magnitude(ia), &
                  diagnostics%angular_error(ia), diagnostics%transverse_residual(:, ia), diagnostics%bfield(:, ia), &
                  diagnostics%bfield_magnitude(ia), diagnostics%bfield_longitudinal(ia), diagnostics%torque(:, ia), &
                  diagnostics%convergence_metric
            end do
            close(unit)
         end if
      end if

      deallocate(mom_in, mom_ref, bfield)
   end subroutine apply_constraints

   !---------------------------------------------------------------------------
   ! DESCRIPTION:
   !> @brief
   !> Reset all members to default
   !---------------------------------------------------------------------------
   subroutine restore_to_default(this, full)
      class(self), intent(inout):: this
      logical, intent(in), optional :: full
      integer :: lmax, nfun_l

      ! Control variables
      ! if false force to read the original self file
      this%all_inequivalent = .true.
      if (allocated(this%force_nonmagnetic)) deallocate(this%force_nonmagnetic)
      allocate(this%force_nonmagnetic(this%lattice%nrec))
      this%force_nonmagnetic = .false.

      ! Wigner Seitz Radius
      this%ws_all = .true.
#ifdef USE_SAFE_ALLOC
      call g_safe_alloc%allocate('self.ws', this%ws, this%lattice%nrec)
#else
      allocate (this%ws(this%lattice%nrec))
#endif
      this%ws(:) = this%lattice%wav*ang2au

      ! Mixing parameters
      this%mix_all = .true.

      ! Magnetic mixing parameters
      this%magnetic_mixing = .false.
      this%mixmag_all = .true.
#ifdef USE_SAFE_ALLOC
      call g_safe_alloc%allocate('self.mixmag', this%mixmag, this%lattice%nrec)
#else
      allocate (this%mixmag(this%lattice%nrec))
#endif
      this%mixmag(:) = 0.05

      ! Convergence parameters
      this%conv_thr = 0.5d-8
      this%nstep = 1
      this%r05_p_tolerance = -1.0_rp
      this%r05_v_tolerance = -1.0_rp

      ! Constrains variables
      ! static magnetic momentum (non-linar calculation)
      this%freeze = .false.
      this%rigid_band = .false.
      this%fix_soc = .false. 
      this%soc_scale = 1.0d0
      ! number of loops to use rigid bands per atom
#ifdef USE_SAFE_ALLOC
      call g_safe_alloc%allocate('self.rb', this%rb, this%lattice%nrec)
#else
      allocate (this%rb(this%lattice%nrec))
#endif
      this%rb(:) = 2

      this%orbital_polarization = .false.

      this%ws_max = 9.99d0

      this%cold = .false.
      this%gasa_solver = 'off'
      this%gasa_density_order = 2
      this%gasa_density_windows = 1
      this%gasa_ready = .false.
      this%converged = .false.
      this%converged_iteration = 0
      this%use_kspace = .false.
      this%use_bdg = .false.
      this%bdg_outer_converged = .false.
      this%magnetic_seed_enable = .false.
      this%magnetic_seed_steps = 0
      this%magnetic_seed_field = 0.0_rp
      this%magnetic_seed_active = .false.
      if (allocated(this%constraint_reference)) deallocate(this%constraint_reference)
      allocate(this%constraint_reference(3, this%lattice%nrec))
      this%constraint_reference = 0.0_rp
      if (allocated(this%gbt_scf_in_moment)) deallocate(this%gbt_scf_in_moment)
      allocate(this%gbt_scf_in_moment(3, this%lattice%nrec))
      this%gbt_scf_in_moment = 0.0_rp
      this%physical_total_energy = 0.0_rp
      this%constraint_penalty_energy = 0.0_rp
      this%constraint_field_coupling_energy = 0.0_rp
      this%constraint_energy = 0.0_rp
      this%constraint_metric = 0.0_rp
      this%constraint_tolerance = 1.0e-6_rp
      this%constraint_converged = .false.
      this%constraint_iteration = 0
      this%constraint_diagnostics_header_written = .false.
      this%gbt_scf_diagnostics_header_written = .false.

      if (associated(this%lattice)) then
         if (present(full)) then
            if (full) then
               call this%lattice%restore_to_default(full)
            end if
         end if
      end if

#ifdef USE_SAFE_ALLOC
      nfun_l = max(3, this%control%lmax + 1)
      call g_safe_alloc%allocate('self.bxc', this%bxc, this%lattice%nrec)
      call g_safe_alloc%allocate('self.vtn', this%vtn, (/8001, 2/))
      call g_safe_alloc%allocate('self.vzt', this%vzt, (/8001, 2/))
      call g_safe_alloc%allocate('self.fun2', this%fun2, (/8001, nfun_l, 2/))
#else
      nfun_l = max(3, this%control%lmax + 1)
      allocate (this%bxc(this%lattice%nrec))
      allocate (this%vtn(8001, 2), this%vzt(8001, 2), this%fun2(8001, nfun_l, 2))
#endif
      this%fun2(:, :, :) = 0.0_rp

   end subroutine restore_to_default

   !---------------------------------------------------------------------------
   ! DESCRIPTION:
   !> @brief
   !> Print class members values formatted
   !>
   !> Print class members values formatted
   !---------------------------------------------------------------------------
   subroutine print_state_formatted(this)
      class(self), intent(in) :: this

      print *, 'Printing SELF object'
      print *, ''
      print *, '[Control Variables]'
      print *, 'all_inequivalent ', this%all_inequivalent
      print *, ''
      print *, '[Wigner Seitz Radius]'
      print *, 'ws_all ', this%ws_all
      print *, 'ws     ', this%ws
      print *, ''
      print *, '[Mixing Parameters]'
      print *, 'mix_all ', this%mix_all
      print *, ''
      print *, '[Magnetic Mixing Parameters]'
      print *, 'magnetic_mixing ', this%magnetic_mixing
      print *, 'mixmag_all      ', this%mixmag_all
      print *, 'mixmag          ', this%mixmag
      print *, ''
      print *, '[Convergence Parameters]'
      print *, 'conv_thr ', this%conv_thr
      print *, 'nstep    ', this%nstep
      print *, ''
      print *, '[Constrain Variables]'
      print *, 'freeze     ', this%freeze
      print *, 'rigid_band ', this%rigid_band
      print *, 'rb         ', this%rb
      print *, ''
      print *, '[Other Variables]'
      print *, 'orbital_polarization ', this%orbital_polarization
      print *, 'init                 ', this%init
      print *, 'cold                 ', this%cold

   end subroutine print_state_formatted

   !---------------------------------------------------------------------------
   ! DESCRIPTION:
   !> @brief
   !> Print class members values in namelist format
   !>
   !> Print class members values in namelist format
   !---------------------------------------------------------------------------
   subroutine print_state_full(this)
      class(self), intent(in) :: this

      include 'include_codes/namelists/self.f90'

      ! scalar

      conv_thr = this%conv_thr
      ws_all = this%ws_all
      rigid_band = this%rigid_band
      orbital_polarization = this%orbital_polarization
      mixmag_all = this%mixmag_all
      mix_all = this%mix_all
      magnetic_mixing = this%magnetic_mixing
      freeze = this%freeze
      all_inequivalent = this%all_inequivalent
      nstep = this%nstep
      init = this%init
      cold = this%cold
      gasa_solver = this%gasa_solver
      gasa_density_order = this%gasa_density_order
      gasa_density_windows = this%gasa_density_windows
      magnetic_seed_enable = this%magnetic_seed_enable
      magnetic_seed_steps = this%magnetic_seed_steps
      magnetic_seed_field = this%magnetic_seed_field
      force_nonmagnetic = this%force_nonmagnetic

      ! 1d allocatable

      if (allocated(this%ws)) then
         allocate (ws, mold=this%ws)
         ws = this%ws
      else
         allocate (ws(0))
      end if
      if (allocated(this%mixmag)) then
         allocate (mixmag, mold=this%mixmag)
         mixmag = this%mixmag
      else
         allocate (mixmag(0))
      end if
      if (allocated(this%rb)) then
         allocate (rb, mold=this%rb)
         rb = this%rb
      else
         allocate (rb(0))
      end if

      write (*, nml=self)

   end subroutine print_state_full

   !---------------------------------------------------------------------------
   ! DESCRIPTION:
   !> @brief
   !> Print input class members values in namelist format
   !>
   !> Print input class members values in namelist format
   !---------------------------------------------------------------------------
   subroutine print_state(this)
      class(self), intent(in) :: this

      include 'include_codes/namelists/self.f90'

      ! scalar

      conv_thr = this%conv_thr
      ws_all = this%ws_all
      rigid_band = this%rigid_band
      orbital_polarization = this%orbital_polarization
      mixmag_all = this%mixmag_all
      mix_all = this%mix_all
      magnetic_mixing = this%magnetic_mixing
      freeze = this%freeze
      all_inequivalent = this%all_inequivalent
      nstep = this%nstep
      init = this%init
      cold = this%cold
      gasa_solver = this%gasa_solver
      gasa_density_order = this%gasa_density_order
      gasa_density_windows = this%gasa_density_windows
      magnetic_seed_enable = this%magnetic_seed_enable
      magnetic_seed_steps = this%magnetic_seed_steps
      magnetic_seed_field = this%magnetic_seed_field
      force_nonmagnetic = this%force_nonmagnetic
      ! 1d allocatable

      if (allocated(this%ws)) then
         allocate (ws, mold=this%ws)
         ws = this%ws
      else
         allocate (ws(0))
      end if
      if (allocated(this%mixmag)) then
         allocate (mixmag, mold=this%mixmag)
         mixmag = this%mixmag
      else
         allocate (mixmag(0))
      end if
      if (allocated(this%rb)) then
         allocate (rb, mold=this%rb)
         rb = this%rb
      else
         allocate (rb(0))
      end if

      write (*, nml=self)

   end subroutine print_state

   !---------------------------------------------------------------------------
   ! DESCRIPTION:
   !> @brief
   !> Performs the self-consistent calculation.
   !>
   !> Performs the self-consistent calculation.
   !---------------------------------------------------------------------------
   subroutine run(this)
      class(self), intent(inout) :: this
      integer :: i, ia, plusbulk, niter, k
      integer :: completed, previous_passes
      real(rp), dimension(6) :: QSL
      real(rp), dimension(:), allocatable :: pot_arr
         complex(rp), allocatable :: fixed_u_m1(:, :, :, :, :)
         real(rp), allocatable :: fixed_u_pl_diag(:, :, :, :)
      integer :: na_glob, pot_size
      real(rp), dimension(:, :), allocatable :: T_comm
      complex(rp), allocatable :: fixed_u_vin(:, :, :)

      if (this%gasa_solver /= 'off') then
         if (this%nstep<1) error stop 'GASA requires at least one SCF step'
         if (numprocs /= 1 .or. this%use_kspace .or. this%use_bdg .or. this%control%constraints_enable .or. &
             this%hamiltonian%hubbard_u_general_check .or. this%hamiltonian%hubbard_u_sc_check .or. &
             this%hamiltonian%hubbard_v_check .or. this%hamiltonian%hoh .or. this%magnetic_seed_enable) &
            call g_logger%fatal('GASA needs a serial, unconstrained bulk calculation without HOH, BdG or U.', __FILE__, __LINE__)
      end if
      call this%initialize_fixed_u_trace()
      this%gasa_ready = .false.
      this%gasa_passes = 0
      this%gasa_site_residual = 0
      this%gasa_residual = 0
      if (allocated(this%gasa_extra)) deallocate(this%gasa_extra)
      if (allocated(this%gasa_windows)) deallocate(this%gasa_windows)
      if (allocated(this%gasa_xi)) deallocate(this%gasa_xi)
      if (this%gasa_solver /= 'off' .and. this%control%has_soc()) then
         if (this%hamiltonian%orb_pol) error stop 'GASA SOC does not include orbital polarization'
         if (all(this%force_nonmagnetic).and..not.this%control%is_noncollinear()) then
            allocate(this%gasa_xi(2,2,2,this%lattice%nrec))
         else
            allocate(this%gasa_xi(4,4,2,this%lattice%nrec))
         end if
      end if
      this%gasa_cuts = 0
      this%gasa_window_residual = 0
      if (this%gasa_solver /= 'off' .and. this%lattice%nbas > 1) then
         if (this%control%nsp < 1 .or. this%control%nsp > 4 .or. this%control%calctype /= 'B' .or. &
             this%lattice%nbas /= this%lattice%nrec .or. this%lattice%ntype /= this%lattice%nbas .or. &
             this%lattice%nbulk /= 0 .or. this%lattice%ntot /= this%lattice%nbas) &
            error stop 'Multisite GASA needs one independent periodic type per site'
         if (this%mix%mixtype /= 'linear' .or. .not.(this%mix%beta > 0 .and. this%mix%beta <= 1)) &
            error stop 'Multisite GASA requires linear mixing with 0 < beta <= 1'
         if (this%charge%vmix /= 1.0_rp) error stop 'Multisite GASA updates VMAD from mixed charges, use vmix=1'
      end if
      if (this%gasa_density_order == 4) then
         if (this%mix%mixtype /= 'linear' .or. .not. (this%mix%beta > 0 .and. this%mix%beta <= 1)) &
            error stop 'GASA4 needs linear mixing with 0 < beta <= 1'
         if (this%control%nsp < 1 .or. this%control%nsp > 4 .or. this%control%hyperfine .or. this%control%lmax /= 2) &
            error stop 'GASA4 requires spd without hyperfine'
         allocate(this%gasa_extra(3,2,3,this%lattice%nrec),source=0.0_rp)
         if (this%gasa_density_windows == 4) &
            allocate(this%gasa_windows(0:4,4,3,2,this%lattice%nrec),source=0.0_rp)
      end if
      if (this%gasa_solver /= 'off' .and. this%fixed_u_trace_enabled) &
         call g_logger%fatal('Fixed U tracing is unavailable for GASA.', __FILE__, __LINE__)

      completed = 0
      if (this%gasa_solver /= 'off') call initialize_gasa_axis(this)
      if (this%gasa_density_order == 4 .and. .not. this%control%fresh_start) call read_gasa_restart(this, completed)

      !===========================================================================
      !                              BEGIN SCF LOOP
      !===========================================================================
      niter = 0
      do i = completed+1, completed+this%nstep
         call this%set_magnetic_seed_state(i)
         ! On continuation replay the last rematch with the restored T4 moments.
         ! This rebuilds the radial state and SOC without another mixer update.
         if ((this%cold .or. this%gasa_solver /= 'off') .and. i==completed+1) then
            previous_passes = this%gasa_passes
            call run_scf(this)
            if (completed > 0) this%gasa_passes = previous_passes
         end if
         !=========================================================================
         !                        PERFORM THE RECURSION
         !=========================================================================
         ! The generalized driver assembles H and O in the DOS slot.
         if (this%gasa_solver == 'off') call run_recursion(this, i)
         this%fixed_u_trace_iteration = i
         this%fixed_u_m0_snapshot_valid = .false.
         if (this%fixed_u_trace_selected_iteration == 0) call this%reset_fixed_u_trace()
         call this%write_fixed_u_trace('Pin_H')
   
         !=========================================================================
         !               SAVE THE TOTAL ENERGY FROM PREVIOUS ITERATION
         !=========================================================================
         ! Constraint penalty is a controller diagnostic, not part of the
         ! ordinary DFT total-energy convergence signal.
         this%esumn = sum(this%symbolic_atom(:)%potential%etot)
         this%esum = this%esumn

         !=========================================================================
         !            SAVE THE PARAMETERS QL AND PL TO BE MIXED LATER
         !=========================================================================
         call this%mix%save_to('old') ! Save to qia_old to mix with qia_new.
         if (this%hamiltonian%hubbard_u_general_check .or. this%hamiltonian%hubbard_u_sc_check .or. this%hamiltonian%hubbard_v_check) then
            call this%mix%save_ldm_to('old') ! Save LDA+U density matrices before DOS step.
         end if

         !=========================================================================
         !                      SAVE THE MAGNETIC MOMENTS
         !=========================================================================
         do ia = 1, this%lattice%nrec
            plusbulk = this%lattice%nbulk + ia
            if (trim(this%control%density_policy) == sd_constrained_spiral) then
               if (allocated(this%constraint_reference) .and. &
                   sqrt(sum(this%constraint_reference(:, ia)**2)) > tiny(1.0_rp)) then
                  this%mix%mag_old(ia, :) = this%constraint_reference(:, ia) / &
                                            sqrt(sum(this%constraint_reference(:, ia)**2))
               else
                  this%mix%mag_old(ia, :) = this%symbolic_atom(plusbulk)%potential%mom(:)
               end if
            else
               if (trim(this%hamiltonian%magnetic_representation) == gbt_single_q .and. &
                   norm2(this%symbolic_atom(plusbulk)%constraint_actual) > tiny(1.0_rp)) then
                  this%mix%mag_old(ia, :) = this%symbolic_atom(plusbulk)%constraint_actual(:) / &
                                            norm2(this%symbolic_atom(plusbulk)%constraint_actual)
               else
                  this%mix%mag_old(ia, :) = this%symbolic_atom(plusbulk)%potential%mom(:)
               end if
            end if
            this%gbt_scf_in_moment(:, ia) = this%symbolic_atom(plusbulk)%potential%mom0(:)
         end do
   
         !=========================================================================
         !                  CALCULATE THE DENSITY OF STATES
         !=========================================================================
         if (this%fixed_u_trace_enabled .and. &
             (this%fixed_u_trace_selected_iteration == 0 .or. this%fixed_u_trace_selected_iteration == i)) then
            allocate(fixed_u_m1(this%lattice%nrec, lmax_basis + 1, 2, 2*lmax_basis + 1, 2*lmax_basis + 1))
            allocate(fixed_u_pl_diag(this%lattice%nrec, lmax_basis + 1, 2, 6))
            if (allocated(this%hamiltonian%hubbard_u_pot)) then
               allocate(fixed_u_vin, mold=this%hamiltonian%hubbard_u_pot)
               fixed_u_vin = this%hamiltonian%hubbard_u_pot
            else
               allocate(fixed_u_vin(nb, nb, this%lattice%ntype))
               fixed_u_vin = (0.0_rp, 0.0_rp)
            end if
            call run_dos(this, fixed_u_m1, fixed_u_pl_diag, i)
            call this%write_fixed_u_trace('P_OUT', fixed_u_m1, fixed_u_pl_diag)
            if (.not. this%fixed_u_trace_ql_only) &
               call this%snapshot_fixed_u_m0_moments(fixed_u_m1, fixed_u_pl_diag, fixed_u_vin)
            deallocate(fixed_u_vin)
            deallocate(fixed_u_m1, fixed_u_pl_diag)
         else
            if (this%gasa_solver /= 'off') then
               call gasa_moments(this,i)
            else
               call run_dos(this, iteration=i)
            end if
            call this%write_fixed_u_trace('P_OUT')
         end if
   
         !=========================================================================
         !                   MIX OLD AND NEW CALCULATED PL AND QL
         !=========================================================================
         if (rank == 0) call g_logger%info('Mixtype is '//trim(this%mix%mixtype), __FILE__, __LINE__)
         call this%mix%mixpq(this%mix%qia_old, this%mix%qia_new, iteration=i, &
                             guard_collinear=this%control%nsp == 1 .or. this%gasa_solver /= 'off') ! Mix qia_new with qia_old
         if (this%hamiltonian%hubbard_u_general_check .or. this%hamiltonian%hubbard_u_sc_check .or. this%hamiltonian%hubbard_v_check) then
            call this%mix%save_ldm_to('new') ! Save freshly computed LDA+U density matrices.
            call this%update_fixed_u_residuals()
            call this%mix%mix_ldm_linear() ! Optional linear mixing controlled by mix%ldm_beta.
            call this%mix%mix_ldm_spinor_linear() ! Same mixing for the spinor P that builds V at nsp>=2.
         end if
   
         !=========================================================================
         !         CALCULATE THE MADELUNG POTENTIAL (BULK ONLY IMPLEMENTED)
         !=========================================================================
         select case (this%control%calctype)
         case ('B')
            call this%charge%bulkpot()
         case ('S')
            call this%charge%surfpot()
         case ('I')
            call this%charge%imppot()
         case ('L')
            call this%charge%interfacepot()
         end select
   
         !=========================================================================
         !                        SAVE MIXED PARAMETERS
         !=========================================================================
         call this%mix%save_to('current') ! Save mixed parameters into potential%pl and potential%ql
         if (this%hamiltonian%hubbard_u_general_check .or. this%hamiltonian%hubbard_u_sc_check .or. this%hamiltonian%hubbard_v_check) then
            call this%mix%save_ldm_to('current') ! Save mixed density matrices into potential%ldm.
         end if
         call this%write_fixed_u_trace('P_MIX')
   
         !=========================================================================
         !                       MAKE SFC ATOMIC SPHERE
         !=========================================================================
         call run_scf(this)
         if (this%gasa_density_order == 4) call write_gasa_restart(this, i)
   
         !=========================================================================
         !             UPDATE FILES AND INFORMATION IN THE DIRECTORY
         !=========================================================================
         if (rank == 0) then
            if (this%control%keep_input) then
               call write_fermi_out(this%en%fermi)
            else
               call update_fermi_in_input(this%en%fermi, this%control%fname)
            end if
         end if
         if (rank == 0) then
            do k = 1, size(this%lattice%symbolic_atoms)
               this%lattice%symbolic_atoms(k)%potential%dm_iteration = i
               if (len_trim(this%fixed_u_trace_run_id) > 0) then
                  this%lattice%symbolic_atoms(k)%potential%dm_run_id = this%fixed_u_trace_run_id
               else
                  this%lattice%symbolic_atoms(k)%potential%dm_run_id = 'run'
               end if
            end do
         end if
         if (rank == 0) call save_state_scf(this%lattice%symbolic_atoms(:))

         if (this%gasa_solver /= 'off') then
            this%physical_total_energy = this%gasa_e%total
         else
            this%physical_total_energy = sum(this%symbolic_atom(:)%potential%etot)
            this%physical_total_energy = this%physical_total_energy + this%fixed_hubbard_energy_pout()
         end if
         call this%write_fixed_u_total_energy()
         call this%write_hubbard_moment_energy_diagnostics()
         call this%write_gbt_scf_diagnostics(i)

         !=========================================================================
         !                TEST IF THE CALCULATION IS CONVERGED
         !=========================================================================
         this%converged_iteration = i
         this%converged = this%is_converged(this%mix%delta)
         if (this%converged) then
            if (rank == 0) call g_logger%info('Converged!'//fmt('f12.10', this%mix%delta), __FILE__, __LINE__)
            if (this%hamiltonian%hubbard_u_sc_check .and. .not. this%bands%hubbard_u_converged) then
               if (rank == 0) call g_logger%info('SCF converged but hubbard_u_sc not converged; continuing.', __FILE__, __LINE__)
               niter = niter + 1
            else if (this%use_bdg .and. .not. this%bdg_outer_converged) then
               if (rank == 0) call g_logger%info('SCF potential converged but outer BdG gap not yet converged; continuing.', &
                                                 __FILE__, __LINE__)
               niter = niter + 1
            else
               exit
            end if
         else
            if (rank == 0) call g_logger%info('Not converged! Diff= '//fmt('f12.10', this%mix%delta), __FILE__, __LINE__)
            niter = niter + 1
         end if
      end do
      if (allocated(this%gasa_h).or.allocated(this%gasa_scalar%mom).or.allocated(this%gasa_scalar%eig)) &
         call gasa_orbitals(this)
      if (this%use_bdg) then
         call this%finalize_bdg_scf()
      else
         call this%write_kspace_scf_final_dos()
      end if
   end subroutine run

   !> @brief Perform one constraint-controller update without an SCF potential update.
   !> @details This is the inner loop of the corrected frozen-magnon MFT mode.
   !>          The ordinary LMTO potential is copied before the Hamiltonian/DOS
   !>          pass and restored afterwards.  Thus the density may respond to
   !>          the current constraining field, while QL/PL, radial potentials,
   !>          energies, and all other ordinary potential state remain fixed.
   subroutine run_fixed_potential_constraint_step(this, iteration)
      class(self), intent(inout) :: this
      integer, intent(in) :: iteration
      type(potential), allocatable :: frozen_potential(:)
      real(rp), allocatable :: reference_flat(:), current_flat(:)
      integer :: ia, pot_size
      real(rp) :: max_drift

      if (.not. this%control%constraints_enable) then
         call g_logger%fatal('run_fixed_potential_constraint_step requires constraints_enable = .true.', &
                            __FILE__, __LINE__)
      end if
      if (this%lattice%ntype <= 0) then
         call g_logger%fatal('run_fixed_potential_constraint_step requires at least one atom type.', &
                            __FILE__, __LINE__)
      end if

      allocate(frozen_potential(this%lattice%ntype))
      do ia = 1, this%lattice%ntype
         frozen_potential(ia) = this%symbolic_atom(ia)%potential
      end do
      pot_size = frozen_potential(1)%sizeof_potential_full()
      allocate(reference_flat(pot_size), current_flat(pot_size))
      reference_flat = 0.0_rp
      do ia = 1, this%lattice%ntype
         call frozen_potential(ia)%flatten_potential_full(current_flat)
         reference_flat = reference_flat + abs(current_flat)
      end do
      this%fixed_potential_checksum = sum(reference_flat)

      ! Deliberately bypass self%run(): it would mix the density and call
      ! run_scf(), which is precisely the q-dependent ordinary-potential drift
      ! that corrected MFT must exclude.
      call run_recursion(this, iteration)
      call run_dos(this, iteration=iteration)

      max_drift = 0.0_rp
      do ia = 1, this%lattice%ntype
         call this%symbolic_atom(ia)%potential%flatten_potential_full(current_flat)
         call frozen_potential(ia)%flatten_potential_full(reference_flat)
         max_drift = max(max_drift, maxval(abs(current_flat - reference_flat)))
      end do
      this%fixed_potential_transient_drift = max_drift

      ! Restore after the diagnostic comparison.  The controller state and the
      ! measured constraint_actual vectors intentionally survive this restore.
      do ia = 1, this%lattice%ntype
         this%symbolic_atom(ia)%potential = frozen_potential(ia)
      end do
      max_drift = 0.0_rp
      do ia = 1, this%lattice%ntype
         call this%symbolic_atom(ia)%potential%flatten_potential_full(current_flat)
         call frozen_potential(ia)%flatten_potential_full(reference_flat)
         max_drift = max(max_drift, maxval(abs(current_flat - reference_flat)))
      end do
      this%fixed_potential_max_drift = max_drift
      this%physical_total_energy = sum(frozen_potential(:)%etot)
      this%esumn = this%physical_total_energy
      this%esum = this%physical_total_energy

      deallocate(reference_flat, current_flat, frozen_potential)
   end subroutine run_fixed_potential_constraint_step

   !> @brief Reset the controller state between independent fixed-potential q passes.
   !> @param[in] zero_field When true (the default), start this q point with no
   !>        carried constraining field or controller history.  False preserves
   !>        the field and controller history for an explicit continuation run.
   subroutine reset_constraint_for_fixed_potential(this, zero_field)
      class(self), intent(inout) :: this
      logical, intent(in), optional :: zero_field
      logical :: zero_field_
      integer :: ia, plusbulk

      if (.not. this%control%constraints_enable) return
      zero_field_ = .true.
      if (present(zero_field)) zero_field_ = zero_field
      if (zero_field_) then
         do ia = 1, this%lattice%nrec
            plusbulk = this%lattice%nbulk + ia
            this%symbolic_atom(plusbulk)%mag_cfield = 0.0_rp
            this%symbolic_atom(plusbulk)%constraint_actual = 0.0_rp
         end do
         call initialize_cfd(this%lattice%nrec, 0)
         call initialize_cfd(this%lattice%nrec, 1, this%control%constraints_i_cons, &
                             this%control%constraints_code_prefac, this%control%constraints_diagnostics)
      end if
      this%constraint_metric = huge(1.0_rp)
      this%constraint_converged = .false.
      this%constraint_iteration = 0
      this%constraint_penalty_energy = 0.0_rp
      this%constraint_field_coupling_energy = 0.0_rp
      this%constraint_energy = 0.0_rp
   end subroutine reset_constraint_for_fixed_potential

   !> @brief Return a deterministic L1 checksum of all ordinary potential fields.
   !> @details The full flattening intentionally excludes the separate
   !>          constraining field, which lives on symbolic_atom%mag_cfield.
   function potential_checksum(this) result(checksum)
      class(self), intent(in) :: this
      real(rp) :: checksum
      real(rp), allocatable :: flat(:)
      integer :: ia, pot_size

      checksum = 0.0_rp
      if (this%lattice%ntype <= 0) return
      pot_size = this%symbolic_atom(1)%potential%sizeof_potential_full()
      allocate(flat(pot_size))
      do ia = 1, this%lattice%ntype
         call this%symbolic_atom(ia)%potential%flatten_potential_full(flat)
         checksum = checksum + sum(abs(flat))
      end do
      deallocate(flat)
   end function potential_checksum
   
   !=========================================================================
   !                   RUN RECURSION STEP
   !=========================================================================
   subroutine run_recursion(this, iter)
      class(self), intent(inout) :: this
      integer, intent(in) :: iter
      integer :: ia
   
      if (rank == 0) call g_logger%info('Perform recursion at step '//int2str(iter), __FILE__, __LINE__)
      call g_timer%start('recursion')

      if (this%control%calctype == 'I' .or. this%control%calctype == 'S') then
         call this%hamiltonian%begin_rd1_vin_capture(iter, enable_rs_capture=.not. this%use_kspace)
      end if
   
      select case (this%control%calctype)
      case ('B')
         do ia = 1, this%lattice%nrec
            call this%symbolic_atom(ia)%build_pot()
         end do
         if (this%control%has_soc()) call this%hamiltonian%build_lsham()
         call this%hamiltonian%build_bulkham()
      case ('S')
         do ia = 1, this%lattice%ntype
            call this%symbolic_atom(ia)%build_pot()
         end do
         if (this%control%has_soc()) call this%hamiltonian%build_lsham()
         call this%hamiltonian%build_bulkham()
      case ('I')
         do ia = 1, this%lattice%ntype
            call this%symbolic_atom(ia)%build_pot()
         end do
         if (this%control%has_soc()) call this%hamiltonian%build_lsham()
         call this%hamiltonian%build_bulkham()
         call this%hamiltonian%build_locham()
      case ('L')
         ! B7.5: identical to ’S’. The loop runs to ntype, not nrec, because the
         ! frozen reference types need built potentials too -- for ’L’ those are
         ! both regions’ types (ntype = 2*nbulk_bulk + nlay, lattice_cluster.f90).
         ! No build_locham: nmax = 0 for ’L’ (lattice_lifecycle.f90), so the
         ! solver consumes ee, not hall.
         do ia = 1, this%lattice%ntype
            call this%symbolic_atom(ia)%build_pot()
         end do
         if (this%control%has_soc()) call this%hamiltonian%build_lsham()
         call this%hamiltonian%build_bulkham()
      end select
   
      if (this%use_kspace .or. this%use_bdg) then
         if (rank == 0) call g_logger%info('run_recursion: k-space/BdG SCF active, skipping recursion solver stage (Hamiltonian build kept).', __FILE__, __LINE__)
      else
         select case (this%control%recur)
         case ('lanczos')
            call this%recursion%recur()
         case ('chebyshev')
            call this%recursion%chebyshev_recur()
         case ('block')
            call this%recursion%recur_b()
         end select
      end if
   
      call g_timer%stop('recursion')
   end subroutine run_recursion
   
   !=========================================================================
   !                   RUN DENSITY OF STATES CALCULATION
   !=========================================================================
   subroutine run_dos(this, m1_out, pl_diag_out, iteration)
      class(self), intent(inout) :: this
      complex(rp), intent(out), optional :: m1_out(:, :, :, :, :)
      real(rp), intent(out), optional :: pl_diag_out(:, :, :, :)
      integer, intent(in), optional :: iteration
      integer :: ia, l, lmax_site, li, iorb, plusbulk
      integer :: iteration_value, spin_check, l_check
      real(rp) :: q_up, q_dn, mz, mtot
      real(rp), allocatable :: kspace_spin_mom(:,:)
      complex(rp), allocatable :: local_m1(:, :, :, :, :)
      complex(rp) :: p_d(5, 5), m1_d(5, 5), v_d(5, 5)
      complex(rp) :: v_spinor(10, 10)
      real(rp) :: q0_spin(2), c_spin(2), q2_spin(2), c_local_spin(2), q2_local_spin(2), t_local_spin(2)
      real(rp) :: q0_d, center_d, q2_d, center_local, q2_local, t_local
      integer :: moment_status, site_type
      ! Moments below this (in mu_B) carry no direction: the sign of their numerical noise must not flip mom.
      real(rp), parameter :: moment_direction_floor = 1.0e-6_rp
      logical :: use_shifted_kmesh

      iteration_value = 0
      if (present(iteration)) iteration_value = iteration
   
      if (rank == 0) call g_logger%info('Calculating the density of states and the new moment bands', __FILE__, __LINE__)
      call g_timer%start('calculation-of-DOS')
   
      call this%en%e_mesh()

      if (this%use_bdg) then
         call this%run_bdg_dos(iteration_value)
         call g_timer%stop('calculation-of-DOS')
         return
      end if

      if (this%use_kspace) then
         if (rank == 0) call g_logger%info('run_dos: use_kspace=.true. reciprocal SCF branch enabled (optional path).', __FILE__, __LINE__)
         if (.not. allocated(this%reciprocal_scf_cache)) then
            allocate(this%reciprocal_scf_cache)
            this%reciprocal_scf_cache = reciprocal(this%hamiltonian)
            this%reciprocal_scf_cache%distribute_k_mesh = .true.
         end if
         if (rank == 0) then
            call g_logger%info('k-space SCF mesh: ' // &
                               int2str(this%reciprocal_scf_cache%nk_mesh(1)) // ' x ' // &
                               int2str(this%reciprocal_scf_cache%nk_mesh(2)) // ' x ' // &
                               int2str(this%reciprocal_scf_cache%nk_mesh(3)), __FILE__, __LINE__)
         end if
         if (.not. allocated(this%reciprocal_scf_cache%k_points)) then
            use_shifted_kmesh = (sum(abs(this%reciprocal_scf_cache%k_offset)) > 1.0e-12_rp)
            if (this%reciprocal_scf_cache%use_symmetry_reduction) then
               call this%reciprocal_scf_cache%generate_reduced_kpoint_mesh( &
                  this%reciprocal_scf_cache%nk_mesh, use_shifted_kmesh)
            else
               call this%reciprocal_scf_cache%generate_mp_mesh()
            end if
         end if
         call this%reciprocal_scf_cache%build_kspace_hamiltonian()
         call this%write_fixed_u_kspace_trace(.false.)
         call g_timer%stop('calculation-of-DOS')
         call g_timer%start('diagonalization')
         call this%reciprocal_scf_cache%diagonalize_hamiltonian()
         call g_timer%stop('diagonalization')
         call g_timer%start('calculation-of-DOS')
         call this%reciprocal_scf_cache%prepare_density_of_states( &
            this%hamiltonian, &
            n_energy_points=this%en%channels_ldos + 10, &
            energy_range=[this%en%energy_min, this%en%energy_max], &
            fermi_level=this%en%fermi, &
            auto_find_fermi=.true.)
         call this%reciprocal_scf_cache%calculate_band_moments()
         ! Capture the same eigenpairs after the canonical Fermi level has
         ! been updated for this spectrum; Hamiltonian capture remains above.
         call this%write_fixed_u_kspace_trace(.true.)
         if (this%control%nsp == 1) then
            do ia = 1, this%lattice%nrec
               lmax_site = this%symbolic_atom(this%lattice%nbulk + ia)%potential%lmax
               do l_check = 0, lmax_site
                  do spin_check = 1, 2
                     q0_d = 0.0_rp
                     if (l_check < this%reciprocal_scf_cache%n_orb_types) then
                        q0_d = this%reciprocal_scf_cache%band_moments(ia, l_check + 1, spin_check, 1)
                     end if
                     call guard_q0_capacity(this%symbolic_atom(this%lattice%nbulk + ia)%element%symbol, &
                        ia, l_check, spin_check, iteration_value, q0_d)
                  end do
               end do
            end do
         end if
         if (this%control%uses_spinor_representation()) then
            allocate(kspace_spin_mom(3, this%lattice%nrec))
            call this%compute_kspace_spin_moments_spinor(this%reciprocal_scf_cache, kspace_spin_mom)
         end if

         ! The opt-in local-moment route needs same-eigensystem P and M1
         ! before the band center/second moment are mapped to radial state.
         ! Keep the historical spectral ordering exactly as before.
         if (trim(this%hamiltonian%hubbard_radial_moments) == 'local' .and. &
             this%hamiltonian%hubbard_u_general_check) then
            allocate(local_m1(this%lattice%nrec, lmax_basis + 1, 2, 2*lmax_basis + 1, 2*lmax_basis + 1))
            call this%reciprocal_scf_cache%calculate_ldm_from_projected_dos(this%lattice, &
               fixed_liechtenstein=.true., m1_out=local_m1)
            if (this%control%nsp >= 2) &
               call this%reciprocal_scf_cache%calculate_spinor_dm(this%lattice)
            if (present(m1_out)) then
               m1_out(:, 1:size(local_m1, 2), 1:size(local_m1, 3), &
                  1:size(local_m1, 4), 1:size(local_m1, 5)) = local_m1
            end if
         end if

         ! Map reciprocal projected-DOS moments onto SCF quantities expected by mix/save_to.
         do ia = 1, this%lattice%nrec
            lmax_site = this%symbolic_atom(this%lattice%nbulk + ia)%potential%lmax
            do l = 0, lmax_site
               this%symbolic_atom(this%lattice%nbulk + ia)%potential%ql(:, l, :) = 0.0_rp
            end do

            do l = 0, min(lmax_site, this%reciprocal_scf_cache%n_orb_types - 1)
               this%symbolic_atom(this%lattice%nbulk + ia)%potential%ql(1, l, 1) = this%reciprocal_scf_cache%band_moments(ia, l + 1, 1, 1)
               this%symbolic_atom(this%lattice%nbulk + ia)%potential%ql(1, l, 2) = this%reciprocal_scf_cache%band_moments(ia, l + 1, 2, 1)
               this%symbolic_atom(this%lattice%nbulk + ia)%potential%gravity_center(l + 1, 1) = &
                  this%reciprocal_scf_cache%band_moments(ia, l + 1, 1, 2) - this%symbolic_atom(this%lattice%nbulk + ia)%potential%vmad
               this%symbolic_atom(this%lattice%nbulk + ia)%potential%gravity_center(l + 1, 2) = &
                  this%reciprocal_scf_cache%band_moments(ia, l + 1, 2, 2) - this%symbolic_atom(this%lattice%nbulk + ia)%potential%vmad
               this%symbolic_atom(this%lattice%nbulk + ia)%potential%ql(3, l, 1) = &
                  this%reciprocal_scf_cache%band_moments(ia, l + 1, 1, 3)**2 * this%reciprocal_scf_cache%band_moments(ia, l + 1, 1, 1)
               this%symbolic_atom(this%lattice%nbulk + ia)%potential%ql(3, l, 2) = &
                  this%reciprocal_scf_cache%band_moments(ia, l + 1, 2, 3)**2 * this%reciprocal_scf_cache%band_moments(ia, l + 1, 2, 1)
               if (l == 2 .and. allocated(local_m1)) then
                  site_type = this%lattice%ib(ia)
                  if (this%control%nsp >= 2) then
                     ! spinor operator (nsp=2, or nsp=3 with collinear axes): both radial spin channels from the full 10x10 P, M1 and V_in.
                     call extract_hubbard_d_spinor_potential(this%hamiltonian%hubbard_u_pot, site_type, spin_off, &
                        v_spinor, moment_status)
                     if (moment_status /= 0) call g_logger%fatal( &
                        'Unable to map local d-shell spinor Hubbard potential in reciprocal path.', __FILE__, __LINE__)
                     if (maxval(abs(v_spinor)) == 0.0_rp) cycle
                     do li = 1, 2
                        q0_spin(li) = this%symbolic_atom(this%lattice%nbulk + ia)%potential%ql(1, 2, li)
                        c_spin(li) = this%reciprocal_scf_cache%band_moments(ia, 3, li, 2)
                        q2_spin(li) = this%symbolic_atom(this%lattice%nbulk + ia)%potential%ql(3, 2, li)
                     end do
                     call correct_d_shell_moments_spinor(this%symbolic_atom(this%lattice%nbulk + ia)%potential%ldm_spinor, &
                        this%symbolic_atom(this%lattice%nbulk + ia)%potential%m1_spinor, v_spinor, &
                        this%symbolic_atom(this%lattice%nbulk + ia)%potential%hubbard_axis, q0_spin, c_spin, &
                        q2_spin, c_local_spin, q2_local_spin, t_local_spin, moment_status)
                     if (moment_status /= 0) call g_logger%fatal( &
                        'Invalid local d-shell spinor Hubbard moment correction in reciprocal path; status='// &
                        fmt('i0', moment_status), __FILE__, __LINE__)
                     do li = 1, 2
                        this%symbolic_atom(this%lattice%nbulk + ia)%potential%gravity_center(3, li) = &
                           c_local_spin(li) - this%symbolic_atom(this%lattice%nbulk + ia)%potential%vmad
                        this%symbolic_atom(this%lattice%nbulk + ia)%potential%ql(3, 2, li) = q2_local_spin(li)
                     end do
                     cycle
                  end if
                  do li = 1, 2
                     q0_d = this%symbolic_atom(this%lattice%nbulk + ia)%potential%ql(1, 2, li)
                     center_d = this%reciprocal_scf_cache%band_moments(ia, 3, li, 2)
                     q2_d = this%symbolic_atom(this%lattice%nbulk + ia)%potential%ql(3, 2, li)
                     p_d = this%symbolic_atom(this%lattice%nbulk + ia)%potential%ldm(3, li, 1:5, 1:5)
                     m1_d = local_m1(ia, 3, li, 1:5, 1:5)
                     call extract_hubbard_d_shell_potential(this%hamiltonian%hubbard_u_pot, &
                        site_type, li, spin_off, v_d, moment_status)
                     if (moment_status /= 0) call g_logger%fatal( &
                        'Unable to map local d-shell Hubbard potential in reciprocal path.', __FILE__, __LINE__)
                     if (maxval(abs(v_d)) == 0.0_rp) cycle
                     call correct_d_shell_moments(p_d, m1_d, v_d, q0_d, center_d, q2_d, &
                        center_local, q2_local, t_local, moment_status)
                     if (moment_status /= 0) call g_logger%fatal( &
                        'Invalid local d-shell Hubbard moment correction in reciprocal path; status='// &
                        fmt('i0', moment_status), __FILE__, __LINE__)
                     this%symbolic_atom(this%lattice%nbulk + ia)%potential%gravity_center(3, li) = &
                        center_local - this%symbolic_atom(this%lattice%nbulk + ia)%potential%vmad
                     this%symbolic_atom(this%lattice%nbulk + ia)%potential%ql(3, 2, li) = q2_local
                  end do
               end if
            end do

            if (this%control%uses_spinor_representation()) then
               this%symbolic_atom(this%lattice%nbulk + ia)%potential%mx = kspace_spin_mom(1, ia)
               this%symbolic_atom(this%lattice%nbulk + ia)%potential%my = kspace_spin_mom(2, ia)
               this%symbolic_atom(this%lattice%nbulk + ia)%potential%mz = kspace_spin_mom(3, ia)
               this%symbolic_atom(this%lattice%nbulk + ia)%potential%mom0(:) = kspace_spin_mom(:, ia)
               mtot = sqrt(sum(kspace_spin_mom(:, ia)**2)) + 1.0e-15_rp
            else
               ! Scalar-relativistic collinear proxy from spin occupations;
               ! this is a global-mode branch, not an XC channel count.
               q_up = sum(this%symbolic_atom(this%lattice%nbulk + ia)%potential%ql(1, 0:lmax_site, 1))
               q_dn = sum(this%symbolic_atom(this%lattice%nbulk + ia)%potential%ql(1, 0:lmax_site, 2))
               mz = q_up - q_dn
               this%symbolic_atom(this%lattice%nbulk + ia)%potential%mx = 0.0_rp
               this%symbolic_atom(this%lattice%nbulk + ia)%potential%my = 0.0_rp
               this%symbolic_atom(this%lattice%nbulk + ia)%potential%mz = mz
               this%symbolic_atom(this%lattice%nbulk + ia)%potential%mom0(:) = [0.0_rp, 0.0_rp, mz]
               mtot = abs(mz)
            end if
            this%symbolic_atom(this%lattice%nbulk + ia)%potential%mtot = mtot
            ! Update the reference direction only from a moment large enough to define one. Below moment_direction_floor
            ! (a non-magnetic site such as Si, whose spin-polarized run ends at zero moment) the sign of mz is numerical
            ! noise; following it flips mom between +z and -z, which under density_policy = relaxed_reference swaps the
            ! up and down channels from one iteration to the next and stalls the SCF (VAL-03). The site then keeps the
            ! direction it had, so a small seeded moment is not relabelled, while a moment that grows in either sign
            ! passes the floor within one iteration and sets mom as before.
            ! Only at nsp >= 3. At nsp < 3 (scalar collinear spin) the spin lives in the up/down channels of the site file
            ! and potential%mom is just that file's sign convention (+z), which the real-space route also keeps
            ! (bands.f90, calculate_magnetic_moments). A site stored with swapped channels (an antiferromagnet at nsp=1)
            ! has mz < 0 here; following it would set mom = -z, and the next Hamiltonian build (obarm, enim, hmag) would swap
            ! the channels of that site again. The density axis is held on mom as well (reciprocal_spin_density.f90).
            if (mtot > moment_direction_floor .and. this%control%nsp >= 3) then
               this%symbolic_atom(this%lattice%nbulk + ia)%potential%mom(:) = &
                  [this%symbolic_atom(this%lattice%nbulk + ia)%potential%mx, &
                   this%symbolic_atom(this%lattice%nbulk + ia)%potential%my, &
                   this%symbolic_atom(this%lattice%nbulk + ia)%potential%mz]/mtot
            end if
            if (this%control%constraints_enable) then
               this%symbolic_atom(this%lattice%nbulk + ia)%constraint_actual(:) = &
                  [this%symbolic_atom(this%lattice%nbulk + ia)%potential%mx, &
                   this%symbolic_atom(this%lattice%nbulk + ia)%potential%my, &
                   this%symbolic_atom(this%lattice%nbulk + ia)%potential%mz]
            end if
            call this%symbolic_atom(this%lattice%nbulk + ia)%potential%copy_mom_to_scal()
            if (rank == 0) then
               call g_logger%info('Spin moment of atom'//fmt('i4', ia)//' is '// &
                                  fmt('f10.6', this%symbolic_atom(this%lattice%nbulk + ia)%potential%mtot), __FILE__, __LINE__)
               call g_logger%info('Spin moment projections of atom'//fmt('i4', ia)//' is '// &
                                  fmt('f10.6', this%symbolic_atom(this%lattice%nbulk + ia)%potential%mx)//' '// &
                                  fmt('f10.6', this%symbolic_atom(this%lattice%nbulk + ia)%potential%my)//' '// &
                                  fmt('f10.6', this%symbolic_atom(this%lattice%nbulk + ia)%potential%mz), __FILE__, __LINE__)
            end if
         end do
         if (allocated(kspace_spin_mom)) deallocate(kspace_spin_mom)

                        do ia = 1, this%lattice%nrec
                           this%mix%mag_new(ia, :) = this%symbolic_atom(this%lattice%nbulk + ia)%potential%mom(:)
                        end do

                        call this%mix_magnetic_state()

                        do ia = 1, this%lattice%nrec
                           this%symbolic_atom(this%lattice%nbulk + ia)%potential%mom(:) = this%mix%mag_mix(ia, :)
                        end do

         call this%apply_constraints()
         if (present(pl_diag_out)) then
            call this%bands%calculate_pl(pl_diag_out, iteration_value)
         else
            call this%bands%calculate_pl(iteration=iteration_value)
         end if
         this%en%fermi = this%reciprocal_scf_cache%fermi_level

         if ((this%hamiltonian%hubbard_u_general_check .or. this%hamiltonian%hubbard_u_sc_check .or. &
              this%hamiltonian%hubbard_v_check) &
             .and. .not. allocated(local_m1)) then
            call this%reciprocal_scf_cache%calculate_ldm_from_projected_dos(this%lattice, &
               fixed_liechtenstein=this%hamiltonian%hubbard_u_general_check .and. &
                  trim(this%hamiltonian%hubbard_u_potential_form) == 'liechtenstein', m1_out=m1_out)
            if (rank == 0) then
               do ia = 1, this%lattice%nrec
                  plusbulk = this%lattice%nbulk + ia
                  do li = 0, min(3, lmax_basis)
                     call g_logger%info('HUBBARD_BANDCMP atom='//fmt('i4', ia)//' l='//fmt('i2', li)// &
                                        ' ql_up='//fmt('f10.6', this%symbolic_atom(plusbulk)%potential%ql(1, li, 1))// &
                                        ' ql_dn='//fmt('f10.6', this%symbolic_atom(plusbulk)%potential%ql(1, li, 2))// &
                                        ' ldm_up='//fmt('f10.6', sum([(real(this%symbolic_atom(plusbulk)%potential%ldm(li + 1, 1, iorb, iorb), rp), iorb=1,2*li+1)]))// &
                                        ' ldm_dn='//fmt('f10.6', sum([(real(this%symbolic_atom(plusbulk)%potential%ldm(li + 1, 2, iorb, iorb), rp), iorb=1,2*li+1)])), __FILE__, __LINE__)
                  end do
               end do
            end if
         else if (present(m1_out)) then
            ! The no-U M0 reference still needs M1 from the canonical current
            ! eigenpairs, but must not populate/serialize stale LDM state.
            call this%reciprocal_scf_cache%calculate_ldm_from_projected_dos( &
               this%lattice, m1_out=m1_out, m1_only=.true.)
         end if
         if (this%control%nsp >= 2 .and. (this%hamiltonian%hubbard_spinor_dm_diagnostic .or. &
             this%hamiltonian%hubbard_u_general_check)) call this%reciprocal_scf_cache%calculate_spinor_dm(this%lattice)
         call this%update_gbt_constraint_field()

         ! Canonical k-space EBAND is the projection-free occupied-eigenvalue
         ! sum computed with the same occupations that set EF/electron count.
         ! Projected m0*m1 remains a DOS diagnostic inside reciprocal_dos.
         this%bands%eband = this%reciprocal_scf_cache%canonical_band_energy

         call this%mix%save_to('new', iteration=iteration_value, guard_collinear=this%control%nsp == 1)
         call g_timer%stop('calculation-of-DOS')
         return
      end if
   
      select case (this%control%recur)
      case ('lanczos')
         call this%green%sgreen()
      case ('chebyshev')
         call this%green%chebyshev_dos_dispatch()  ! Dispatches to GPU/C++/legacy based on control flags
      case ('block')
         call this%recursion%zsqr()
         call this%green%block_green()
      end select
   
      call this%bands%calculate_fermi() ! Calculate the Fermi energy
      if (this%hamiltonian%hubbard_u_sc_check) then
         call this%bands%calculate_hubbard_u_sc()
      end if
      !=========================================================================
      !  MIX THE MAGNETIC MOMENTS BEFORE CALCULATING THE NEW BAND MOMENTS QL
      !=========================================================================
      call this%bands%calculate_magnetic_moments()
   
      do ia = 1, this%lattice%nrec
         this%mix%mag_new(ia, :) = this%symbolic_atom(this%lattice%nbulk + ia)%potential%mom(:)
      end do
   
      call this%mix_magnetic_state()
   
      do ia = 1, this%lattice%nrec
         this%symbolic_atom(this%lattice%nbulk + ia)%potential%mom(:) = this%mix%mag_mix(ia, :)
      end do

      call this%apply_constraints()
   
      !=========================================================================
      !                  CALCULATE THE NEW BAND MOMENTS QL
      !=========================================================================
      if (present(m1_out) .or. present(pl_diag_out)) then
         call this%bands%calculate_moments(m1_out=m1_out, pl_diag_out=pl_diag_out, iteration=iteration_value)
      else
         call this%bands%calculate_moments(iteration=iteration_value)
      end if
      call this%mix%save_to('new', iteration=iteration_value, guard_collinear=this%control%nsp == 1)

      !=========================================================================
      !        CALCULATE l=1 DIPOLE CHARGE MOMENTS (B6, surface only)
      !=========================================================================
      ! Uses the just-computed on-site density matrix (g0) and the radial
      ! partial waves exported by NEWRHO in the previous SCF iteration
      ! (standard SCF lag; identical at convergence). Result -> potential%q10,
      ! consumed by charge%surfpot below. Bulk-limit / disabled => q10 = 0.
      if (this%control%dipole_electrostatics .and. this%control%multipole_route == 'q10') then
         call alloc_rad_fun(this)
         call compute_dipole_moments(this%bands, this%rad_fun(:, :, :, 1, :), this%control%dipole_mix)
      end if
      if (this%control%multipole_route == 'general' .and. allocated(this%rad_fun)) then
         call compute_multipoles(this%bands, this%rad_fun, this%rad_enu, this%control%dipole_electrostatics, &
                                 this%control%dipole_mix)
      end if

      call g_timer%stop('calculation-of-DOS')
   end subroutine run_dos

   !> Allocate (zeroed) the per-local-atom radial functions that NEWRHO exports to rad_fun: for the 'general' multipole route
   !> on ranks with atoms, and for the 'q10' route with dipole_electrostatics on every rank (the dipole reduction is collective).
   subroutine alloc_rad_fun(this)
      class(self), intent(inout) :: this
      integer :: nloc

      if (allocated(this%rad_fun)) return
      nloc = end_atom - start_atom + 1
      if (.not. (this%control%multipole_route == 'general' .and. nloc > 0) .and. &
          .not. (this%control%multipole_route == 'q10' .and. this%control%dipole_electrostatics)) return
      nloc = max(nloc, 0)
      allocate (this%rad_fun(8001, max(3, this%control%lmax + 1), 2, 7, nloc), this%rad_enu(max(3, this%control%lmax + 1), 2, nloc))
      this%rad_fun(:, :, :, :, :) = 0.0_rp
      this%rad_enu(:, :, :) = 0.0_rp
   end subroutine alloc_rad_fun

   !=========================================================================
   !                   RUN SELF-CONSISTENT FIELD UPDATE
   !=========================================================================
   subroutine run_scf(this)
      class(self), intent(inout) :: this
      real(rp), dimension(6) :: QSL
      real(rp), dimension(:, :), allocatable :: T_comm
      integer :: ia, na_glob, pot_size
   
      call g_timer%start('atomic-scf')
   
      !=========================================================================
      !                       MAKE SFC ATOMIC SPHERE
      !=========================================================================
      call alloc_rad_fun(this)
      if (this%gasa_solver /= 'off') this%gasa_radial_integrals = 0
      do ia = start_atom, end_atom
         this%fixed_u_trace_current_site = ia
         if (allocated(this%rad_fun)) this%rad_slot = g2l_map(ia)
         qsl = this%lmtst(this%symbolic_atom(this%lattice%nbulk + ia), ia) ! Makes the atomic sphere self-consistent and caltulate the orthogonal pottential parameters
      end do
      this%rad_slot = 0
      if (rank == 0) call g_logger%info('Atomic SFC done for all atoms', __FILE__, __LINE__)

      !=========================================================================
      !      TRANSFER ATOMIC POTENTIAL DATA ACROSS MPI RANKS
      !=========================================================================
#ifdef USE_MPI
      ! Use a rank-independent reference atom for buffer sizing so idle MPI
      ! ranks (numprocs > nrec) never dereference an invalid start_atom.
      pot_size = this%symbolic_atom(this%lattice%nbulk + 1)%potential%sizeof_potential_full()
      allocate (T_comm(pot_size, this%lattice%nrec))
      T_comm = 0.0_rp
      do na_glob = start_atom, end_atom
         call this%symbolic_atom(this%lattice%nbulk + na_glob)%potential%flatten_potential_full(T_comm(:, na_glob))
      end do
      call MPI_ALLREDUCE(MPI_IN_PLACE, T_comm, product(shape(T_comm)), MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
      do na_glob = 1, this%lattice%nrec
         call this%symbolic_atom(this%lattice%nbulk + na_glob)%potential%expand_potential_full(T_comm(:, na_glob))
      end do
      deallocate (T_comm)
#endif

      !=========================================================================
      !      TRANSFORM POTENTIAL BASIS FROM ORTHOGONAL TO TIGHT-BINDING
      !=========================================================================
      do ia = 1, this%lattice%nrec
         if (rank == 0) call g_logger%info('From orthogonal to TB basis for atom '//this%symbolic_atom(this%lattice%nbulk + ia)%element%symbol, __FILE__, __LINE__)
         call this%symbolic_atom(this%lattice%nbulk + ia)%predls(this%lattice%wav*ang2au)
         if (this%force_nonmagnetic(ia)) call this%symbolic_atom(this%lattice%nbulk + ia)%build_pot()
      end do
   
      call g_timer%stop('atomic-scf')
   end subroutine run_scf

   !---------------------------------------------------------------------------
   ! DESCRIPTION:
   !> @brief
   !> Gathers measurables post-scf
   !>
   !> Gathers measurables post-scf
   !---------------------------------------------------------------------------
   subroutine report(this)
      class(self), intent(inout) :: this
      integer :: newunit, iostatus
      integer :: ia, ia_loc
      integer :: nb_slice, ncols
      real(rp) :: denom
      logical :: reciprocal_scf_active
      real(rp), dimension(this%lattice%nrec, 3) :: magmom, lmom
      real(rp), dimension(3, this%lattice%nrec) :: mag_for
      ! The reciprocal SCF branch has no real-space Green function.  Its
      ! legacy projected-DOS refresh is therefore both unnecessary and, under
      ! MPI, can dereference rank-local recursion storage that was never
      ! populated.  The reciprocal branch already supplies the band energy and
      ! site moments; retain the report’s zero-field convention instead.  The
      ! cache is the authoritative post-run marker too: it remains allocated
      ! through reporting even if a copied/stale self%use_kspace flag is not.
      if (this%gasa_solver/='off') then
         open(newunit=newunit,file='report.out',status='replace',action='write')
         write(newunit,'(a,a)') 'Generalized ASA 18, solver = ',trim(this%gasa_solver)
         if (allocated(this%gasa_xi)) then
            write(newunit,'(a,es24.15)') 'Projected SOC scale = ',this%soc_scale
            write(newunit,'(a,i0)') 'Radial SOC block size = ',size(this%gasa_xi,1)
         end if
         write(newunit,'(a,l1)') 'CCOR23 enabled = ',this%hamiltonian%ccor_2c
         write(newunit,'(a,l1)') 'Converged = ',this%converged
         write(newunit,'(a,i0)') 'Iteration = ',this%converged_iteration
         write(newunit,'(a,es24.15)') 'Native mixer residual = ',this%mix%delta
         if (this%gasa_density_order == 4) then
            write(newunit,'(a)') 'GASA density order = 4'
            if (this%gasa_density_windows == 4) then
               write(newunit,'(a)') 'GASA density windows = 4'
               write(newunit,'(a,es24.15)') 'Window mixer residual = ',this%gasa_window_residual
               write(newunit,'(a,3es24.15)') 'Window cuts relative to EF (Ry) = ',this%gasa_cuts
            end if
            write(newunit,'(a,es24.15)') 'Extra mixer residual = ',this%gasa_residual
            write(newunit,'(a,i0)') 'Fourth-order radial passes = ',this%gasa_passes
         end if
         write(newunit,'(a,es24.15)') 'Fermi energy (Ry) = ',this%en%fermi
         write(newunit,'(a,es24.15)') 'Occupied band sum (Ry) = ',this%bands%eband
         associate(e=>this%gasa_e)
            write(newunit,'(a)') 'G-ASA energy per cell at the last electronic input (see gasa_energy.dat)'
            write(newunit,'(a,es25.16e3)') 'Radial sphere sum (Ry) = ',e%spheres
            write(newunit,'(a,es25.16e3)') 'Valence potential shift (Ry) = ',e%shift
            write(newunit,'(a,es25.16e3)') 'Madelung contribution (Ry) = ',e%madelung
            write(newunit,'(a,es25.16e3)') 'Local band sum minus radial SUMEV (Ry) = ',e%closure
            if (.not.this%converged) then
               write(newunit,'(a)') 'Energy diagnostic only. SCF has not converged.'
            else if (.not.e%core_ok.or.abs(e%net_charge)>2.e-8_rp.or.this%control%do_comom) then
               write(newunit,'(a)') 'Energy diagnostic only. Check core partition, neutrality and applied field.'
            else
               write(newunit,'(a,es25.16e3)') 'G-ASA total energy (Ry) = ',e%total
               write(newunit,'(a)') 'Spherical ASA internal energy with monopole electrostatics. No entropy term.'
            end if
         end associate
         if (this%control%is_noncollinear()) then
            write(newunit,'(a,es24.15)') 'Free-site transverse residual (muB) = ',this%gasa_transverse
            write(newunit,'(a)') 'See gasa_axes.dat for local input and mixed spin axes.'
         else
            write(newunit,'(a,3es24.15)') 'Common spin axis = ',this%gasa_frame(:,3)
         end if
         if (this%control%nsp>=2) then
            do ia=1,this%lattice%nrec
               lmom(ia,:)=this%symbolic_atom(ia)%potential%lmom
            end do
            write(newunit,'(a,3es24.15)') 'Lowdin orbital xyz (hbar) = ', &
               sum(lmom,dim=1)
            write(newunit,'(a)') 'See gasa_orbital.dat for final site orbital projections in laboratory axes.'
         end if
         write(newunit,'(a,i0)') 'Final Lowdin DOS (E-EF in Ry), Jackson coefficients = ',2*this%control%lld+2
         write(newunit,'(a)') 'totaldos.out, magneticdos.out, *_dos.out, *_orbital_dos.out (spherical, lab spin).'
         write(newunit,'(a,3es24.15)') 'Projected valence spin xyz (muB) = ',sum(this%gasa_spin,dim=2)
         if (this%control%is_noncollinear()) then
            write(newunit,'(a,es24.15)') 'Net spin norm (muB) = ',norm2(sum(this%gasa_spin,dim=2))
         else if (this%gasa_frame(3,3)==1.0_rp) then
            write(newunit,'(a,es24.15)') 'Spin moment z (muB) = ',sum([(this%symbolic_atom(ia)%potential%mom0(3),ia=1,this%lattice%nrec)])
         else
            write(newunit,'(a,es24.15)') 'Longitudinal spin (muB) = ', &
               sum([(dot_product(this%gasa_frame(:,3),this%symbolic_atom(ia)%potential%mom0),ia=1,this%lattice%nrec)])
         end if
         write(newunit,'(a)') 'See gasa_spin.dat for site spin projections in laboratory axes before constraints.'
         if (this%lattice%nrec>1) then
            write(newunit,'(a,es24.15)') 'Largest site residual = ',this%gasa_site_residual
            write(newunit,'(a)') 'Site, mixed electron excess (e), VMAD (Ry), spin (muB)'
            do ia=1,this%lattice%nrec
               write(newunit,'(i6,3(1x,es25.16e3))') ia,this%charge%dq(ia),this%symbolic_atom(ia)%potential%vmad, &
                  dot_product(this%gasa_axes(:,3,ia),this%symbolic_atom(ia)%potential%mom0)
            end do
         end if
         write(newunit,'(a)') 'See gasa.dat for all unmixed electronic moments and numerical checks.'
         close(newunit)
         return
      end if
      reciprocal_scf_active = this%use_kspace .or. allocated(this%reciprocal_scf_cache)
      if (reciprocal_scf_active) then
         this%bands%mag_for(:, :) = 0.0_rp
      else
         call this%bands%calculate_magnetic_torques()
      end if

      ! Transfer values across ranks
      magmom = 0.0d0
      mag_for = 0.0d0
      lmom = 0.0d0
      do ia = start_atom, end_atom
         ia_loc = g2l_map(ia)
         ! `potential%mom0` is the integrated moment in the solver’s active
         ! spin basis.  For gbt_single_q that basis is the primitive rotating
         ! frame; lab-cell phases are reconstructed only by an explicit GBT
         ! frame transformation for output/comparison.
         magmom(ia, :) = this%symbolic_atom(this%lattice%nbulk + ia)%potential%mom0(:)
         lmom(ia, :) = this%symbolic_atom(this%lattice%nbulk + ia)%potential%lmom(:)
         mag_for(:, ia) = this%bands%mag_for(:, ia_loc)        
      end do

#ifdef USE_MPI
      call MPI_ALLREDUCE(MPI_IN_PLACE, magmom, product(shape(magmom)), MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
      call MPI_ALLREDUCE(MPI_IN_PLACE, mag_for, product(shape(mag_for)), MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
      call MPI_ALLREDUCE(MPI_IN_PLACE, lmom, product(shape(lmom)), MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
#endif

      if (rank == 0) then
         ! These are shared files. Root owns their complete open/write/close
         ! lifetime; reductions above deliberately remain collective.
         open (newunit=newunit, file='report.out', action='write', iostat=iostatus, status='replace')
         open (unit=10, file='minfo.out', action='write', iostat=iostatus, status='replace')
         open (unit=20, file='linfo.out', action='write', iostat=iostatus, status='replace')
         call g_logger%info('Writing calculation report to report.out', __FILE__, __LINE__)
         !===========================================================================
         !                      Total Energy
         !===========================================================================
         write (newunit, '(A)') '==========================================================================='
         write (newunit, '(A)') '|                       Total Energy                                      |'
         write (newunit, '(A)') '==========================================================================='
!         write (newunit, ’(a,f20.10)’) ’Total energy of system: ’, sum(this%symbolic_atom(this%lattice%nbulk+1:this%lattice%ntype)%potential%etot)
         this%physical_total_energy = sum(this%symbolic_atom(:)%potential%etot)
         this%physical_total_energy = this%physical_total_energy + this%fixed_hubbard_energy_pout()
         write (newunit, '(a,f20.10)') 'Physical DFT total energy of system: ', this%physical_total_energy
         ! Keep the historical key for downstream parsers, but make the
         ! physical meaning explicit through the dedicated line above.
         write (newunit, '(a,f20.10)') 'Total energy of system: ', this%physical_total_energy
         write (newunit, '(a,f20.10)') 'Constraint penalty/controller energy (diagnostic only): ', this%constraint_penalty_energy
         write (newunit, '(a,f20.10)') 'Constraint-field coupling <V_con> (band diagnostic only): ', this%constraint_field_coupling_energy
         write (newunit, '(a,f20.10)') 'Constraint energy:      ', this%constraint_energy
         !===========================================================================
         !                       Band Energy
         !===========================================================================
         write (newunit, '(A)') '==========================================================================='
         write (newunit, '(A)') '|                       Band Energy                                       |'
         write (newunit, '(A)') '==========================================================================='
         if (associated(this%bands)) then
            if (.not. reciprocal_scf_active) call this%bands%calculate_band_energy()
            write (newunit, '(a,f16.10)') 'Band energy of system: ', this%bands%eband
         else
            write (newunit, '(a)') 'Band energy of system: unavailable (bands object not associated)'
         end if
         !===========================================================================
         !                       Magnetization
         !===========================================================================
         write (newunit, '(A)') '==========================================================================='
         write (newunit, '(A)') '|                     Spin moment                                         |'
         write (newunit, '(A)') '==========================================================================='
         if (trim(this%hamiltonian%magnetic_representation) == gbt_single_q) then
            write (newunit, '(A)') 'Spin-moment frame: rotating primitive frame (GBT; lab phases not applied)'
         else
            write (newunit, '(A)') 'Spin-moment frame: active calculation frame'
         end if
         write (newunit, '(a,3f16.10)') 'Total spin moment: ', sum(magmom(1:this%lattice%nrec, 1:3), dim=1)
         do ia = 1, this%lattice%nrec
            write (newunit, '(a,i4,a,f10.6)') 'Spin moment of atom', ia, ':', norm2(magmom(ia, :))
            write (newunit, '(a,i4,a,3f10.6)') 'Spin moment projections of atom', ia, ':', magmom(ia, :)
            write (newunit, '(a,i4,a,3f16.6)') 'Effective magnetic field (mRy/mu_B) on atom', ia, ':', mag_for(:, ia)
         end do
         write (newunit, '(A)') '==========================================================================='
         write (newunit, '(A)') '|                     Orbital moment                                      |'
         write (newunit, '(A)') '==========================================================================='
         write (newunit, '(a,3f16.10)') 'Total orbital moment: ', sum(lmom(1:this%lattice%nrec, 1:3), dim=1)
         do ia = 1, this%lattice%nrec
            write (newunit, '(a,i4,a,f10.6)') 'Orbital moment of atom', ia, ':', norm2(lmom(ia, :))
            write (newunit, '(a,i4,a,3f10.6)') 'Orbital moment projections of atom', ia, ':', lmom(ia, :)
         end do
         !===========================================================================
         !                           Charge
         !===========================================================================
         write (newunit, '(A)') '==========================================================================='
         write (newunit, '(A)') '|                       Charge Transfer                                   |'
         write (newunit, '(A)') '==========================================================================='
         do ia = 1, this%lattice%nrec
            nb_slice = min(this%symbolic_atom(this%lattice%nbulk + ia)%potential%lmax, lmax_basis) + 1
            write (newunit, '(a,i4,a,f10.6)') 'Occupation at atom', ia, ':', sum(this%mix%qia(ia, 1:2*nb_slice))
            write (newunit, '(a,i4,a,*(f10.6,1x))') 'Up orbital occupation at atom', ia, ':', this%mix%qia(ia, 1:nb_slice)
            write (newunit, '(a,i4,a,*(f10.6,1x))') 'Down orbital occupation at atom', ia, ':', this%mix%qia(ia, nb_slice+1:2*nb_slice)
            write (newunit, '(a,i4,a,f10.6)') 'Charge transfer at atom', ia, ':', this%charge%dq(ia)
            if (this%force_nonmagnetic(ia)) then
               associate(p => this%symbolic_atom(this%lattice%nbulk + ia)%potential)
                  write(newunit, '(a,i4,a,6es24.15)') 'Nonmagnetic check atom', ia, ':', &
                     sum(p%ql(1, :, 1) - p%ql(1, :, 2)), maxval(abs(p%cx1)), maxval(abs(p%wx1)), &
                     maxval(abs(p%cex1)), maxval(abs(p%obx1)), norm2(p%mom0)
               end associate
            end if
         end do
         !===========================================================================
         !                           Fermi Energy
         !===========================================================================
         write (newunit, '(A)') '==========================================================================='
         write (newunit, '(A)') '|                       Fermi Energy                                      |'
         write (newunit, '(A)') '==========================================================================='
         write (newunit, '(a,f10.6)') 'Fermi energy: ', this%en%fermi
         
         do ia = 1, this%lattice%nrec
            write (10, '(a,i4,a,3f10.6)') 'Spin moment direction of atom', ia, ':', (magmom(ia, :))/MAX(norm2(magmom(ia, :)), TINY(1.0_rp))
            write (20, '(a,i4,a,3f10.6)') 'Orbital moment direction of atom', ia, ':', (lmom(ia, :))/MAX(norm2(lmom(ia, :)), TINY(1.0_rp))
         end do
         !===========================================================================
         !                           Log info     
         !===========================================================================
         write (newunit, '(A)') '==========================================================================='
         write (newunit, '(A)') '|                             Log info                                     |'
         write (newunit, '(A)') '==========================================================================='
         ncols = size(this%mix%qia, 2)
         nb_slice = min(6*(lmax_basis + 1), ncols)
         denom = max(1.0_rp, real(nb_slice)/2.0_rp)
         write (newunit, '(a,f10.6)') 'Total RMS Diff: ', this%mix%delta
         do ia = 1, this%lattice%nrec
            write (newunit, '(a,i4,a,f10.6)') 'RMS Diff of atom', ia, ':', sqrt(sum((this%mix%qia_old(ia, 1:nb_slice) - this%mix%qia_new(ia, 1:nb_slice))**2))/denom
         end do
         close(newunit)
         close(10)
         close(20)
      end if

      ! Print angle betweens magnetic and orbital moments
      if (rank == 0) call this%bands%calculate_angles(magmom, lmom)

      ! Print hyperfine structure
      if (this%control%hyperfine) then
         do ia = 1, this%lattice%nrec
            call this%symbolic_atom(ia)%potential%print_hyperfine(ia)
         end do
      end if

      if (rank == 0) call g_logger%info('Calculation finished. Report printed in report.out', __FILE__, __LINE__)
      
   end subroutine report

   function is_converged(this, delta_en) result(l)
      class(self), intent(inout) :: this
      real(rp), intent(in) :: delta_en
      logical :: l

      l = delta_en < this%conv_thr
      if (this%gasa_solver /= 'off' .and. this%control%is_noncollinear()) l = l .and. this%gasa_transverse < this%conv_thr
      if (this%gasa_solver /= 'off' .and. this%lattice%nbas>1) l = l .and. this%gasa_site_residual < this%conv_thr
      if (this%gasa_density_order == 4) l = l .and. this%gasa_ready .and. this%gasa_residual < this%conv_thr
      if (this%gasa_density_windows == 4) l = l .and. this%gasa_window_residual < this%conv_thr
      if (this%fixed_u_residual_active) l = l .and. this%fixed_u_residual_converged
      if (this%control%constraints_enable) then
         l = l .and. this%constraint_converged
         if (rank == 0 .and. .not. this%constraint_converged) then
            call g_logger%info('Constraint convergence pending: RMS-angle='// &
                               fmt('es12.4', this%constraint_metric)//' tolerance='// &
                               fmt('es12.4', this%constraint_tolerance), __FILE__, __LINE__)
         end if
      end if
   end function is_converged

   !> Write the Fermi energy to fermi.out (control%keep_input: the input file is left untouched).
   subroutine write_fermi_out(fermi_value)
      real(rp), intent(in) :: fermi_value
      integer :: u
      open (newunit=u, file='fermi.out', status='replace', action='write')
      write (u, '(a)') '# fermi (Ry)'
      write (u, '(es24.16)') fermi_value
      close (u)
   end subroutine write_fermi_out

   subroutine update_fermi_in_input(fermi_value, filename)
       use iso_fortran_env, only: stderr => error_unit
       real(rp), intent(in) :: fermi_value
       character(len=*), intent(in) :: filename
       character(len=256), allocatable :: lines(:)
       integer :: i, nlines, iunit, ounit, stat, eq_pos, com_pos
       logical :: in_energy, fermi_found
       character(len=256) :: temp_filename, key_part, rest, comment_part, new_rest
   
       ! Read the entire input file into memory
       open(newunit=iunit, file=filename, status='old', action='read', iostat=stat)
       if (stat /= 0) then
           write(stderr, '(a)') "Error: Failed to open input file."
           return
       end if
   
       ! Count lines
       nlines = 0
       do
           read(iunit, '(a)', iostat=stat) 
           if (stat /= 0) exit
           nlines = nlines + 1
       end do
       rewind(iunit)
   
       ! Read lines into buffer
       allocate(lines(nlines))
       do i = 1, nlines
           read(iunit, '(a)') lines(i)
       end do
       close(iunit)
   
       ! Find and update the fermi line in the &energy section
       in_energy = .false.
       fermi_found = .false.
       do i = 1, nlines
           lines(i) = adjustl(lines(i))
           if (lines(i) == '&energy') then
               in_energy = .true.
           else if (lines(i) == '/') then
               in_energy = .false.
           else if (in_energy .and. .not. fermi_found) then
               if (index(lines(i), 'fermi') == 1) then
                   ! Split line into key, value, and comment
                   eq_pos = index(lines(i), '=')
                   if (eq_pos == 0) cycle
                   key_part = lines(i)(1:eq_pos)
                   rest = adjustl(lines(i)(eq_pos+1:))
                   com_pos = index(rest, '!')
                   if (com_pos > 0) then
                       comment_part = rest(com_pos:)
                       rest = rest(:com_pos-1)
                   else
                       comment_part = ''
                   end if
   
                   ! Replace the value with the new Fermi energy
                   write(new_rest, '(f12.6)') fermi_value  ! Format to 6 decimal places
                   lines(i) = trim(key_part) // ' ' // trim(adjustl(new_rest)) // ' ' // trim(comment_part)
                   fermi_found = .true.
               end if
           end if
       end do
   
       ! Write the updated content to a temporary file
       temp_filename = trim(filename) // '.tmp'
       open(newunit=ounit, file=temp_filename, status='replace', action='write', iostat=stat)
       if (stat /= 0) then
           write(stderr, '(a)') "Error: Failed to create temporary file."
           return
       end if
   
       do i = 1, nlines
           write(ounit, '(a)') trim(lines(i))
       end do
       close(ounit)
   
       ! Replace the original file with the temporary file
       call rename(temp_filename, filename)
   
       deallocate(lines)
   end subroutine update_fermi_in_input
   !==============================================================================
   !----- FROM HERE WE HAVE SUBROUTINES AND FUCTIONS RAW COPIED FROM OLD CODE ----
   !==============================================================================
   !---------------------------------------------------------------------------
   ! DESCRIPTION:
   !> @brief
   !> LMTO sefconsitency in the atomic part
   !>
   !> LMTO sefconsitency in the atomic part
   !> by Michael Methfessel
   !---------------------------------------------------------------------------
   function lmtst(this, atom, isite) result(QSL)
      use gasa_soc_mod, only: gasa_soc_radial
      implicit none
      class(self), intent(inout) :: this
      class(symbolic_atom), intent(inout) :: atom
      integer, intent(in), optional :: isite
      real(rp), dimension(6) :: QSL

      real(rp), dimension(:, :), allocatable :: v
      real(rp), dimension(:), allocatable :: rofi

      ! Iterative variables
      integer :: LMAX, NSP
      integer :: ISP, LP1, I, M, L

      if (rank == 0) call g_logger%info(atom%element%symbol, __FILE__, __LINE__)

      call this%atomsc(atom, v, rofi, "RHO", isite)

      this%VZT(1, 1) = this%VZT(2, 1)
      this%VZT(1, 2) = this%VZT(2, 2)
      LMAX = atom%potential%lmax
      ! Local radial/XC channel count; independent of control%nsp.
      NSP = RADIAL_XC_SPIN_CHANNELS

      QSL(:) = 0.0_rp
      call this%RACSI(atom, ROFI, QSL)

      ! ---- MAKE POTENTIAL PARAMETERS TO SAME DNU VALUES ------
      if (atom%potential%ws_r > this%ws_max) then
         if (allocated(this%gasa_xi)) error stop 'GASA SOC requires a radial basis for every site'
         do ISP = 1, NSP
            do LP1 = 0, LMAX
               atom%potential%C(LP1, ISP) = 0.d0
               atom%potential%SRDEL(LP1, ISP) = 0.d0
               atom%potential%QPAR(LP1, ISP) = 0.d0
               atom%potential%PPAR(LP1, ISP) = 0.d0
               atom%potential%ENU(LP1, ISP) = 0.d0
               atom%potential%VL(LP1, ISP) = 0.d0
            end do
         end do
      else
         do I = 1, NSP
            do L = 0, LMAX
               atom%potential%PNU(L, I) = atom%potential%PL(L, I)
            end do
         end do
         call this%POTPAR(atom, V, ROFI)
         ! V is regular at the origin. Pair it with the waves from this POTPAR
         ! before the next site reuses the common radial workspace.
         if (allocated(this%gasa_xi)) then
            if (.not.present(isite)) error stop 'Missing GASA SOC site'
            do I=1,2
               V(2:,I) = V(2:,I) - 2*atom%element%atomic_number/ROFI(2:)
            end do
            call gasa_soc_radial(atom%radial_ground_state,V,real(atom%element%atomic_number,rp),this%gasa_xi(:,:,:,isite))
         end if
         do I = 1, NSP
            do L = 0, LMAX
               atom%potential%QPAR(L, I) = 1.0d0/atom%potential%QPAR(L, I)
            end do
         end do
      end if
   end function lmtst

   subroutine atomsc(this, atom, v, rofi, job, isite)
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      integer, optional, intent(in) :: isite
      class(self), intent(inout) :: this
      class(symbolic_atom), intent(inout) :: atom
      type(xc) :: xc_obj
      real(rp), dimension(:, :), allocatable, intent(out) :: v
      real(rp), dimension(:), allocatable, intent(out) :: rofi
      character(LEN=3), intent(in) :: JOB

      integer, parameter :: NCMX = 50
      integer, parameter :: NVMX = 20

      real(rp), dimension(2) :: RVH, RHO0, REPS, RMU, SEV, SEC
      real(rp) :: B_fsm, B, deg, DFCORE, AMGM, EA, RPB, DL, DRHO_CONTROL, DRHO_INTEGRATED, TOL, TOLRSQ, BETA, VHRMAX, VSUM, TL, BETA1, VNUCL, SUM, RHO0T, WGT, DRDI, RHOMU, RHOVH, ZVNUCL, OB4PI
      integer :: ISP, ncore, nval, l, n_radial_spin_channels, lmax, konf, qn_default, IFCORE, LCORE, KONFIG, IPR, NR, IR, ITER, NITER, IPR1, II
      integer :: energy_trace_unit, energy_trace_ios
      logical :: LAST

      real(rp), dimension(NCMX) :: EC
      real(rp), dimension(NCMX) :: EC_SEED
      real(rp), dimension(NVMX) :: EV
      real(rp), dimension(NVMX) :: EV_SEED
      real(rp), dimension(2) :: VRMAX
      real(rp), dimension(:, :), allocatable :: rho_in, rho
      real(rp), dimension(:, :), allocatable :: v_trace_base
      real(rp), dimension(:), allocatable :: rofi_trace_base
      real(rp), dimension(2) :: qval

      ipr = 0
      ! This is a local radial/XC channel count.  It intentionally remains
      ! two for a scalar-relativistic collinear global mode (control%nsp=1).
      n_radial_spin_channels = RADIAL_XC_SPIN_CHANNELS
      lmax = atom%potential%lmax
      call atom%enforce_nonmagnetic()
      rho_in = atom%rho0(n_radial_spin_channels)
      if (atom%force_nonmagnetic) call average_spin_channels(rho_in)

      allocate (v, mold=rho_in)
      allocate (rho, mold=rho_in)
      allocate (rofi(size(rho_in(:, 1))))
      if (allocated(this%fun2)) this%fun2(:, :, :) = 0.0_rp

      nr = size(rofi)
      B_fsm = 0.0_rp
      if (this%lattice%control%do_comom .and. .not. atom%force_nonmagnetic) B_fsm = -atom%mag_cfield(3)
      if (this%magnetic_seed_active) B_fsm = B_fsm + this%magnetic_seed_field
      xc_obj = xc(this%lattice%control)
      b = atom%B()

      call g_logger%info('XC functional: '//trim(xc_obj%TXCH)//' txc='//int2str(xc_obj%txc)//' mesh_b='//real2str(B), __FILE__, __LINE__)

      lmax = atom%potential%lmax
      qval(:) = 0
      atom%qc = 0
      ncore = 0
      nval = 0
      vhrmax = 0.d0
      tol = 1.d-6
      tolrsq = 1.d-8
      beta = 0.3d0
      niter = 80

      ! Backward-compatible guard: legacy spd potential files promoted to lmax=3
      ! may not provide valid f-channel PL. Seed invalid channels from element
      ! quantum numbers, otherwise enforce the minimum admissible n=l+1.
      do isp = 1, n_radial_spin_channels
         do l = 0, lmax
            if (atom%potential%pl(l, isp) < real(l + 1, rp)) then
               select case (l)
               case (0)
                  qn_default = atom%element%num_quant_s
               case (1)
                  qn_default = atom%element%num_quant_p
               case (2)
                  qn_default = atom%element%num_quant_d
               case (3)
                  qn_default = atom%element%num_quant_f
               case default
                  qn_default = l + 1
               end select
               if (qn_default < l + 1) qn_default = l + 1
               atom%potential%pl(l, isp) = real(qn_default, rp)
            end if
            ! For promoted high-l channels (e.g. f), enforce a minimal non-zero
            ! Q0 to avoid singular atomic initialization from legacy inputs.
            if (l >= 3) then
               if (abs(atom%potential%ql(1, l, isp)) <= tiny(1.0_rp)) then
                  atom%potential%ql(1, l, isp) = 1.0e-3_rp
               end if
            end if
         end do
      end do

      do l = 0, lmax
         deg = (2*(2*l + 1))/n_radial_spin_channels
         do isp = 1, n_radial_spin_channels
            if (atom%potential%pl(l, isp) /= atom%potential%pl(l, isp)) then
               call g_logger%fatal('Invalid PL before atomic core/valence setup: atom='//trim(atom%element%symbol)// &
                                   ' lmax='//int2str(lmax)//' l='//int2str(l)//' spin='//int2str(isp)// &
                                   ' PL=NaN', __FILE__, __LINE__)
            end if
            konfig = int(atom%potential%pl(l, isp))
            if (konfig < l + 1) then
               call g_logger%fatal('Invalid PL before atomic core/valence setup: atom='//trim(atom%element%symbol)// &
                                   ' lmax='//int2str(lmax)//' l='//int2str(l)//' spin='//int2str(isp)// &
                                   ' PL='//real2str(atom%potential%pl(l, isp))//' KONFIG='//int2str(konfig), __FILE__, __LINE__)
            end if
            do konf = l + 1, konfig - 1
               ncore = ncore + 1
               ec(ncore) = -5.d0
               atom%qc = atom%qc + deg
            end do
            nval = nval + 1
            ev(nval) = -0.5d0
            qval(isp) = qval(isp) + atom%potential%ql(1, l, isp)
         end do
         ! Debug output for orbital initialization
         !if (lmax >= 3) then
         !   write (6, ’(A, I1, A, F8.4, F8.4, A, I2, A, 2(F10.6,2X))’) &
         !      ″  L=″, l, ″  PL=″, atom%potential%pl(l, 1), atom%potential%pl(l, 2), &
         !      ″  KONFIG=″, int(atom%potential%pl(l, 1)), &
         !      ″  Q0(spin1,2)=″, atom%potential%ql(1, l, 1), atom%potential%ql(1, l, 2)
         !end if
      end do
      !----MODIFICATIONS TO INCLUDE FRACTIONARY F OCCUPATION IN THE CORE------
      IFCORE = atom%element%f_core
      DFCORE = REAL(IFCORE)
      call g_logger%info('F core check:'//int2str(ifcore), __FILE__, __LINE__)
      !write (9, *) ´F-core check:´, IFCORE, DFCORE
      ! Only apply f-core treatment when lmax < 3 (f is not in valence basis)
      if (IFCORE /= 0 .and. lmax < 3) then
         LCORE = 3
         DEG = (2*(2*LCORE + 1))/n_radial_spin_channels
         do ISP = 1, n_radial_spin_channels
            !------DEFINES DEGENERACY OF UP AND DW F-CORE--------------
            !------MAKES DEG=2*DEG se NAO MAGNETICO!!!-----------------
            if (n_radial_spin_channels == 1) then
               DEG = DFCORE
            elseif (IFCORE <= 7) then
               if (ISP == 1) then
                  DEG = DFCORE
               end if
               if (ISP == 2) then
                  DEG = 0.0d0
               end if
            else
               if (ISP == 1) then
                  DEG = 7.0d0
               end if
               if (ISP == 2) then
                  DEG = DFCORE - 7.0d0
               end if
            end if
            !-----END OF DEG DEFINITION-------------------------------
            KONFIG = 5
            do KONF = LCORE + 1, KONFIG - 1
               NCORE = NCORE + 1
               EC(NCORE) = -5.d0
               atom%QC = atom%QC + DEG
            end do
         end do
      end if
      !-----------------------END OF MODIFICATIONS----------------------------
      atom%qv = atom%element%atomic_number - atom%qc + .001
      if (NCORE > NCMX) stop "*** CHANGE NCMX IN ATOMSC"
      if (NVAL > NVMX) stop "*** CHANGE NVMX IN ATOMSC"
      atom%dq = atom%qc + qval(1) + qval(2) - atom%element%atomic_number
      amgm = 0.d0
      if (n_radial_spin_channels == 2) then
         amgm = qval(1) - qval(2)
      end if
      ! Print statement, if ipr different than 0. Obsolete, therefore commented.
!    if (IPR >= 1) then
!       write (6, 10001) atom%element%atomic_number, atom%potential%ws_r, atom%a, NR, JOB, NCORE, atom%QC, QVAL, atom%DQ, AMGM
!       do ISP = 1, NSP
!          write (6, *) ″ ″
!          if (NSP == 2) then
!             write (6, *) ″SPIN″, ISP
!          end if
!          write (6, 10002)
!          do l = 1, LMAX
!             DL = TAN(PI*(.5d0-atom%potential%PL(l, ISP)))
!             write (6, 10003) l, atom%potential%PL(l, ISP), DL, (atom%potential%QL(II, l, ISP), II = 1, 3)
!          end do
!       end do
!    end if
      ea = exp(atom%a)
      rpb = b
      do IR = 1, NR
         rofi(IR) = rpb - b
         rpb = rpb*ea
      end do
      if (IPR >= 1) then
         write (6, 10005)
      end if
      if (JOB == "POT") then
         call this%newrho(atom, atom%element%atomic_number, lmax, atom%a, b, nr, rofi, v, rho_in, atom%potential%pl, atom%potential%ql, SEC, SEV, EC, EV, TOLRSQ, n_radial_spin_channels, 0, isite=isite)
      elseif (JOB /= "RHO") then
         stop "*** ATOMSC EXPECTS JOB=RHO OR JOB=POT"
      end if
      ! -------- START SELF-CONSISTENCY LOOP ------
      ! DRHO_CONTROL is the historical mesh-coordinate L1 metric.  Keep it
      ! on the old nonlinear-control path; DRHO_INTEGRATED is an observable
      ! physical electron-number residual and must not change that path.
      DRHO_CONTROL = 100.d0
      LAST = .false.
      do ITER = 1, NITER
         TL = atomsc_solver_tolerance(ITER, DRHO_CONTROL, TOLRSQ)
         BETA1 = atomsc_mixing_beta(ITER, DRHO_CONTROL, BETA)
       !!    IF(MOD(ITER, 3).EQ.2.AND.DRHO_CONTROL.LT.0.1D0) BETA1=1.0D0
         IPR1 = 0
         if (LAST) then
            IPR1 = IPR
         end if
         if (LAST .and. this%fixed_u_trace_enabled .and. rank == 0 .and. &
             (this%fixed_u_trace_selected_iteration <= 0 .or. &
              this%fixed_u_trace_iteration == this%fixed_u_trace_selected_iteration)) then
            if (allocated(v_trace_base)) deallocate(v_trace_base)
            if (allocated(rofi_trace_base)) deallocate(rofi_trace_base)
            allocate(v_trace_base, mold=v)
            allocate(rofi_trace_base, mold=rofi)
            v_trace_base = v
            rofi_trace_base = rofi
         end if
         if (atom%force_nonmagnetic) call average_spin_channels(rho_in)
         call POISS0(atom%element%atomic_number, atom%a, b, rofi, rho_in, NR, VHRMAX, V, RVH, VSUM, n_radial_spin_channels)
         VNUCL = V(1, 1)
         !call VXC0SP_old(atom%element%atomic_number, atom%a, B, rofi, rho_in, NR, V, RHO0, REPS, RMU, NSP)
         if (LAST) then
            ! LAST is entered only after the preceding density was mixed and
            ! the final accepted radial residual has been tested.  Capture
            ! this VXC evaluation, not an initial or pre-mixing state.
            call this%VXC0SP(xc_obj, atom%element%atomic_number, atom%a, b, rofi, rho_in, NR, V, RHO0, REPS, RMU, &
                             n_radial_spin_channels, B_fsm, atom%radial_ground_state)
         else
            call this%VXC0SP(xc_obj, atom%element%atomic_number, atom%a, b, rofi, rho_in, NR, V, RHO0, REPS, RMU, &
                             n_radial_spin_channels, B_fsm)
         end if
         this%fixed_u_trace_capture_radial_state = LAST .and. this%fixed_u_trace_enabled .and. &
            rank == 0 .and. .not. this%fixed_u_trace_moments_only .and. &
            .not. this%fixed_u_trace_ql_only .and. &
            (this%fixed_u_trace_selected_iteration <= 0 .or. &
                             this%fixed_u_trace_iteration == this%fixed_u_trace_selected_iteration)
         if (this%fixed_u_trace_capture_radial_state) then
            if (ncore > 0) EC_SEED(1:ncore) = EC(1:ncore)
            if (nval > 0) EV_SEED(1:nval) = EV(1:nval)
            call this%write_fixed_u_radial_replay_input(atom, rofi, v, rho_in, atom%potential%pl, &
                                                        atom%potential%ql, EC_SEED, ncore, TL, VHRMAX, B_fsm, &
                                                        xc_obj%txc, this%lattice%control%hyperfine)
         end if
         call this%NEWRHO(atom, atom%element%atomic_number, lmax, atom%a, b, nr, rofi, v, rho, atom%potential%PL, atom%potential%QL, SEC, SEV, EC, EV, TL, n_radial_spin_channels, IPR1, isite=isite)
         if (atom%force_nonmagnetic) call average_spin_channels(rho)
         if (this%fixed_u_trace_capture_radial_state) then
            call this%write_fixed_u_radial_replay_output(rho, SEC, SEV)
            if (.not. this%fixed_u_trace_capture_only) then
               call this%verify_fixed_u_radial_replay(atom, atom%element%atomic_number, lmax, atom%a, b, nr, &
                  rofi_trace_base, v_trace_base, rofi, v, rho_in, rho, VHRMAX, B_fsm, RVH, REPS, RMU, VNUCL, &
                  atom%potential%pl, atom%potential%ql, SEC, SEV, EC_SEED, EV_SEED, EC, EV, ncore, nval, TL)
            end if
            this%fixed_u_trace_capture_radial_state = .false.
            if (allocated(v_trace_base)) deallocate(v_trace_base)
            if (allocated(rofi_trace_base)) deallocate(rofi_trace_base)
         end if
         DRHO_CONTROL = 0.d0
         DRHO_INTEGRATED = 0.d0
         SUM = 0.d0
         RHO0T = 0.d0
         do ISP = 1, n_radial_spin_channels
            RHO0T = RHO0T + RHO0(ISP)
            do IR = 1, NR
               WGT = 2*(MOD(IR + 1, 2) + 1)/3.d0
               if (IR == 1 .or. IR == NR) then
                  WGT = 1.d0/3.d0
               end if
               DRDI = atom%a*(rofi(IR) + B)
               DRHO_CONTROL = DRHO_CONTROL + WGT*ABS(RHO(IR, ISP) - rho_in(IR, ISP))
               DRHO_INTEGRATED = DRHO_INTEGRATED + WGT*DRDI*ABS(RHO(IR, ISP) - rho_in(IR, ISP))
               rho_in(IR, ISP) = BETA1*RHO(IR, ISP) + (1.d0 - BETA1)*rho_in(IR, ISP)
               SUM = SUM + WGT*DRDI*RHO(IR, ISP)
            end do
         end do
         if (atom%force_nonmagnetic) call average_spin_channels(rho_in)
         if (LAST) then
            ! The final evaluation can rebound above tolerance after a
            ! successful penultimate step. Keep the original iteration cap.
            if (this%gasa_solver=='off'.or.DRHO_CONTROL<TOL.or.ITER==NITER) exit
            LAST=.false.
         end if
         if (IPR >= 3 .or. (IPR >= 2 .and. (DRHO_CONTROL < TOL .or. ITER == 1 .or. ITER == NITER - 1))) then
            write (6, 10004) ITER, SUM, DRHO_CONTROL, VNUCL, RHO0T, VSUM, BETA1
         end if
         if (atomsc_should_stop(ITER, NITER, DRHO_CONTROL, TOL)) then
            LAST = .true.
         end if
      end do
      if (this%gasa_solver/='off') then
         if (.not.ieee_is_finite(drho_control).or.drho_control>=tol) then
            write(*,'(a,1x,a,1x,i0,3es17.8)') 'GASA atomic density failure (site, calls, residual, tolerance, L1)', &
               trim(atom%element%symbol),iter,drho_control,tol,drho_integrated
            error stop 'GASA atomic density did not converge'
         end if
      end if
      ! -----------------------------
      atom%potential%RHOEPS = 0.d0
      RHOMU = 0.d0
      atom%potential%SUMEV = 0.d0
      atom%potential%SUMEC = 0.d0
      RHOVH = 0.d0
      do ISP = 1, n_radial_spin_channels
         if (n_radial_spin_channels == 2 .and. IPR >= 1) then
            write (6, 10006) &
               ISP, V(NR, ISP) - 2*atom%element%atomic_number/atom%potential%ws_r, SEV(ISP), SEC(ISP), RVH(ISP), REPS(ISP), &
               RMU(ISP)
         end if
         atom%potential%RHOEPS = atom%potential%RHOEPS + REPS(ISP)
         RHOMU = RHOMU + RMU(ISP)
         atom%potential%SUMEV = atom%potential%SUMEV + SEV(ISP)
         atom%potential%SUMEC = atom%potential%SUMEC + SEC(ISP)
         RHOVH = RHOVH + RVH(ISP)
      end do
      ZVNUCL = -atom%element%atomic_number*VNUCL
      atom%potential%UTOT = .5d0*(RHOVH + ZVNUCL)
      atom%potential%EKIN = atom%potential%SUMEV + atom%potential%SUMEC - RHOVH - RHOMU
      atom%potential%ETOT = atom%potential%EKIN + atom%potential%UTOT + atom%potential%RHOEPS
      ! G-ASA is serial. Preserve the accepted sphere integrals for a
      ! separate check of double counting at the next electronic solve.
      if (this%gasa_solver /= 'off') &
         this%gasa_radial_integrals = this%gasa_radial_integrals + [RHOVH, RHOMU, ZVNUCL]
      if (this%fixed_u_trace_enabled .and. rank == 0 .and. this%fixed_u_trace_current_site >= 1 .and. &
          this%fixed_u_trace_iteration > 0 .and. &
          (this%fixed_u_trace_selected_iteration <= 0 .or. &
           this%fixed_u_trace_iteration == this%fixed_u_trace_selected_iteration)) then
         open(newunit=energy_trace_unit, file=trim(this%fixed_u_trace_filename), status='old', &
              position='append', action='write', iostat=energy_trace_ios)
         if (energy_trace_ios == 0) then
            call this%write_fixed_u_csv_row(energy_trace_unit, 'energy_component_sumev', &
               this%fixed_u_trace_iteration, 'ATOMSC_ETOT', this%fixed_u_trace_current_site - 1, &
               this%lattice%ib(this%fixed_u_trace_current_site) - 1, -1, -1, -1, -1, -1, -1, &
               0, 0.0_rp, 0.0_rp, atom%potential%SUMEV, 0.0_rp, 0.0_rp)
            call this%write_fixed_u_csv_row(energy_trace_unit, 'energy_component_sumec', &
               this%fixed_u_trace_iteration, 'ATOMSC_ETOT', this%fixed_u_trace_current_site - 1, &
               this%lattice%ib(this%fixed_u_trace_current_site) - 1, -1, -1, -1, -1, -1, -1, &
               1, 0.0_rp, 0.0_rp, atom%potential%SUMEC, 0.0_rp, 0.0_rp)
            call this%write_fixed_u_csv_row(energy_trace_unit, 'energy_component_rhovh', &
               this%fixed_u_trace_iteration, 'ATOMSC_ETOT', this%fixed_u_trace_current_site - 1, &
               this%lattice%ib(this%fixed_u_trace_current_site) - 1, -1, -1, -1, -1, -1, -1, &
               2, 0.0_rp, 0.0_rp, RHOVH, 0.0_rp, 0.0_rp)
            call this%write_fixed_u_csv_row(energy_trace_unit, 'energy_component_rhomu', &
               this%fixed_u_trace_iteration, 'ATOMSC_ETOT', this%fixed_u_trace_current_site - 1, &
               this%lattice%ib(this%fixed_u_trace_current_site) - 1, -1, -1, -1, -1, -1, -1, &
               3, 0.0_rp, 0.0_rp, RHOMU, 0.0_rp, 0.0_rp)
            call this%write_fixed_u_csv_row(energy_trace_unit, 'energy_component_vnucl', &
               this%fixed_u_trace_iteration, 'ATOMSC_ETOT', this%fixed_u_trace_current_site - 1, &
               this%lattice%ib(this%fixed_u_trace_current_site) - 1, -1, -1, -1, -1, -1, -1, &
               4, 0.0_rp, 0.0_rp, VNUCL, 0.0_rp, 0.0_rp)
            call this%write_fixed_u_csv_row(energy_trace_unit, 'energy_component_zvnucl', &
               this%fixed_u_trace_iteration, 'ATOMSC_ETOT', this%fixed_u_trace_current_site - 1, &
               this%lattice%ib(this%fixed_u_trace_current_site) - 1, -1, -1, -1, -1, -1, -1, &
               5, 0.0_rp, 0.0_rp, ZVNUCL, 0.0_rp, 0.0_rp)
            call this%write_fixed_u_csv_row(energy_trace_unit, 'energy_component_ekin', &
               this%fixed_u_trace_iteration, 'ATOMSC_ETOT', this%fixed_u_trace_current_site - 1, &
               this%lattice%ib(this%fixed_u_trace_current_site) - 1, -1, -1, -1, -1, -1, -1, &
               6, 0.0_rp, 0.0_rp, atom%potential%EKIN, 0.0_rp, 0.0_rp)
            call this%write_fixed_u_csv_row(energy_trace_unit, 'energy_component_utot', &
               this%fixed_u_trace_iteration, 'ATOMSC_ETOT', this%fixed_u_trace_current_site - 1, &
               this%lattice%ib(this%fixed_u_trace_current_site) - 1, -1, -1, -1, -1, -1, -1, &
               7, 0.0_rp, 0.0_rp, atom%potential%UTOT, 0.0_rp, 0.0_rp)
            call this%write_fixed_u_csv_row(energy_trace_unit, 'energy_component_rhoeps', &
               this%fixed_u_trace_iteration, 'ATOMSC_ETOT', this%fixed_u_trace_current_site - 1, &
               this%lattice%ib(this%fixed_u_trace_current_site) - 1, -1, -1, -1, -1, -1, -1, &
               8, 0.0_rp, 0.0_rp, atom%potential%RHOEPS, 0.0_rp, 0.0_rp)
            call this%write_fixed_u_csv_row(energy_trace_unit, 'energy_component_etot', &
               this%fixed_u_trace_iteration, 'ATOMSC_ETOT', this%fixed_u_trace_current_site - 1, &
               this%lattice%ib(this%fixed_u_trace_current_site) - 1, -1, -1, -1, -1, -1, -1, &
               9, 0.0_rp, 0.0_rp, atom%potential%ETOT, 0.0_rp, 0.0_rp)
            close(energy_trace_unit)
         end if
      end if
      if (this%fixed_u_trace_current_site >= 1) then
         call this%write_fixed_u_radial_trace(atom, this%fixed_u_trace_current_site, v, rofi, rho_in, rho)
      end if

      if (IPR >= 1) then
         write (6, 10007) &
            atom%potential%SUMEV, atom%potential%SUMEC, VNUCL, RHOVH, ZVNUCL, atom%potential%UTOT, &
            RHOMU, atom%potential%RHOEPS, atom%potential%EKIN, atom%potential%ETOT
      end if
      VRMAX(1) = -2.d0*atom%element%atomic_number/atom%potential%ws_r
      do ISP = 1, n_radial_spin_channels
         VRMAX(1) = VRMAX(1) + V(NR, ISP)/n_radial_spin_channels
      end do
	      VRMAX(2) = 0.d0
	      if (n_radial_spin_channels == 2) then
	         VRMAX(2) = V(NR, 1) - V(NR, 2)
	      end if
	      atom%potential%vrmax(:) = VRMAX(:)
	      this%TOTSUMEV = this%TOTSUMEV + atom%potential%SUMEV
      OB4PI = 1.d0/(4.d0*PI)
      return

10000 format(i5, f12.5)
10001 format( &
         /" ATOMSC:  Z=", f4.1, "   RMAX=", f9.5, "   A=", f6.3, "   NR=", i4, "  JOB=" &
         , a3/" NCORE=", i3, "   QCORE=", f7.2, "   QVAL=", 2f10.6/ &
         " CHARGE TRANSFER=", f10.6, /" MAGNETIC MOMENT=", f10.6)
10002 format("   l", 8x, "PL", 11x, "DL", 11x, "Q0", 11x, "Q1", 11x, "Q2")
10003 format(i4, 5f13.6)
10004 format(i5, f12.6, 1p, d12.3, 0p, f14.4, d14.4, f14.4, f7.2)
10005 format( &
         /"  ITER     QINT", 9x, "DRHO_CONTROL", 10x, "VH0", 10x, "RHO0", 10x, "VSUM", 5x, "BETA" &
         )
10006 format( &
         " SPIN", i2, ":", /" VRM=", f12.5, "    SEV=", f12.5, "    SEC=", f12.5, / &
         " RVH=", f12.5, "    REP=", f12.5, "    RMU=", f12.5)
10007 format( &
         /" SUMEV=", f12.5, "    SUMEC =", f12.5, "    VNUCL=", f12.5/" RHOVH=" &
         , f12.5, "    ZVNUCL=", f12.5, "    UTOT =", f12.5/" RHOMU=", f12.5, &
         "    RHOEPS=", f12.5, "    EKIN =", f12.5/" ETOT =", f12.5)
   end subroutine atomsc

   ! ----------------------INDICE PARA F DO CORE ----------------------
   function FTYPE(this) result(IFCORE)
      class(self), intent(in) :: this
      integer :: IFCORE

      if (this%IFC(this%IFCC) == 1) then
         IFCORE = 14
      else if (this%IFC(this%IFCC) == 2) then
         IFCORE = 7
      else if (this%IFC(this%IFCC) == 0) then
         IFCORE = 0
      else if ((this%IFC(this%IFCC) .gt. 2) .and. (this%IFC(this%IFCC) .le. 14)) then
         IFCORE = this%IFC(this%IFCC)
      else if (this%IFC(this%IFCC) == 15) then
         IFCORE = 1
      else if (this%IFC(this%IFCC) == 16) then
         IFCORE = 2
      else
         IFCORE = 0
      end if
   end function FTYPE

   subroutine NEWRHO(this, atom, Z, LMAX, A, B, NR, rofi, V, RHO, PL, QL, SUMEC, SUMEV, EC, EV, TOL, NSP, IPR, &
                    RHO_D_SHELL, isite)
      !  MAKES SPHERICAL CHARGE DENSITY FOR A GIVEN POTENTIAL.
      use gasa_density_mod, only: gasa_density4, gasa_window_density
      !  RHO IS DETERMINED BY BOUNDARY CONDITIONS PL AND MOMENTS QL.
      !  FOR RMAX GE 10 SETS PHIDOT PHIDOTDOT TO ZERO
      !  SCALAR-RELATIVISTIC VERSION
      !  +++++++  PHDTSR WAS REPLACED BY PHDFSR   9.12.87
      !  +++++++  TOLVAL INTRODUCED FOR NUM DIFFERENTIATION  24.3.88
      !====MODIFICADO PARA F FRACIONARIO NO CAROCO = 7 ELE. =GD ===4/3/94===
      !use common_pri ! REMOVIDO POR LUCAS
      !
      !.. Implicit Declarations ..
      implicit none
      !
      !.. Parameters ..
      integer, parameter :: NRMX = 5001
      !integer, parameter :: NRMX = 501
      !
      !.. Formal Arguments ..
      ! NSP is the number of local radial density channels, not control%nsp’s
      ! global electronic-structure mode.
      class(self), intent(inout) :: this
      class(symbolic_atom), intent(inout) :: atom
      integer, intent(in) :: IPR, LMAX, NR, NSP
      integer, optional, intent(in) :: isite
      real(rp), intent(in) :: A, B, TOL, Z
      real(rp), dimension(*), intent(inout) :: EC, EV
      real(rp), dimension(NR), intent(in) :: rofi
      real(rp), dimension(NSP), intent(inout) :: SUMEC, SUMEV
      real(rp), dimension(LMAX + 1, NSP), intent(in) :: PL
      real(rp), dimension(NR, NSP), intent(in) :: V
      real(rp), dimension(NR, NSP), intent(inout) :: RHO
      real(rp), dimension(3, LMAX + 1, NSP), intent(in) :: QL
      real(rp), dimension(:, :), intent(out), optional :: RHO_D_SHELL
      !
      !.. Local Scalars ..
      logical :: FREE
      logical :: radial_ok
      integer :: match
      integer :: IFCORE, IIR, IR, ISI, ISP, IVAL, JR, KONFIG, L, LP1, NN, NRE
      real(rp) :: C, DL, DPHI, DPHIP, E, EB1, EB2, EVAL, FLLP1, GFAC, P, &
                  PHI, PHIP, PI, Q0, Q1, Q2, R, RMAX, RO, ROCRIT, SLO, &
                  SUM, TMC, TOLVAL, VAL, RHO_BEFORE_D
      ! HF additions
      real(rp) :: SHUP, SHDW, SUT, ALFAM1, AL2, HYP, OBPI, RT, WGTA, DRDI
      real(rp) :: wave_value
      real(rp), dimension(2) :: SH
      real(rp), dimension(NR) :: HG, DETH
      integer :: IJ
      integer :: trace_unit, trace_ios, radial_index, component
      logical :: trace_radial
      !
      !.. Local Arrays ..
      real(rp) :: enu4(3,2), mom4(0:4,3,2), dc, c3, c4
      logical :: fourth
      integer, dimension(10) :: KONF
      real(rp), dimension(2*NRMX) :: G, GP, GPP
      !
      !.. External Calls ..
      ! external PHDFSR, RHOCOR, RSEQSR
      !
      !.. Intrinsic Functions ..
      intrinsic ATAN, SQRT, TAN
      !
      ! ... Executable Statements ...
      !
      if (present(RHO_D_SHELL)) then
         if (size(RHO_D_SHELL, 1) /= NR .or. size(RHO_D_SHELL, 2) /= NSP) &
            error stop 'NEWRHO: d-shell observation shape mismatch'
         RHO_D_SHELL = 0.0_rp
      end if
      trace_radial = this%fixed_u_trace_capture_radial_state .and. this%fixed_u_trace_enabled .and. rank == 0
      fourth = this%gasa_density_order == 4 .and. this%gasa_ready
      if (fourth) then
         if (.not.present(isite)) error stop 'GASA4 requires a radial site index'
         if (isite<1 .or. isite>size(this%gasa_extra,4)) error stop 'GASA4 invalid radial site'
         if (lmax /= 2 .or. nsp /= 2 .or. any(ql(1,:,:) < 1.e-5_rp)) &
            error stop 'GASA4 needs six occupied radial channels'
         if (this%rad_slot > 0) error stop 'GASA4 does not supply multipole wave derivatives'
      end if
      trace_unit = -1
      if (trace_radial) then
         open(newunit=trace_unit, file=trim(this%fixed_u_trace_filename), status='old', position='append', &
              action='write', iostat=trace_ios)
         if (trace_ios /= 0) trace_radial = .false.
      end if
      !--------DEFINES POTENTIAL and TRANSFERS it via COMMON---------
      do ISI = 1, NSP
         do IIR = 2, NR
            this%VTN(IIR, ISI) = -2.0d0*Z/rofi(IIR)
            this%VZT(IIR, ISI) = V(IIR, ISI) + this%VTN(IIR, ISI)
         end do
      end do
      !---------------------------------------------------------------
      ROCRIT = 0.002d0
      PI = 4.d0*ATAN(1.d0)
      OBPI = 4.0D0*PI
      EB1 = -50.d0
      EB2 = 50.d0
      TOLVAL = 1.d-12
      ! In multisite second-order feedback the PHDFSR second derivative
      ! amplifies errors of the displaced radial solves into charge transfer.
      ! Preserve the common atomic seed and the existing one-site path.
      if (this%gasa_ready .and. .not.fourth) then
         if (this%lattice%nrec > 1) TOLVAL = 1.d-13
      end if
      C = 274.074d0
      RMAX = rofi(NR)
      FREE = (RMAX > 9.99d0)
      do L = 0, LMAX
         KONF(L + 1) = PL(L + 1, 1)
      end do
      !======MODIFICADO PARA INCLUIR F NO CAROCO================
      IFCORE = atom%element%f_core
      ! Only apply f-core treatment when lmax < 3 (f is not in valence basis)
      if (IFCORE /= 0 .and. LMAX < 3) then
         KONF(LMAX + 2) = 5
      end if
      !========FIM  DAS MODIFICACOES NESTE TRECHO================
      do ISP = 1, NSP
         do IR = 1, NR
            RHO(IR, ISP) = 0.d0
         end do
      end do
      call this%RHOCOR(atom, Z, LMAX, KONF, A, B, NR, rofi, V, RHO, G, SUMEC, EC, TOL, NSP, IPR)
      if (trace_radial) then
         do ISP = 1, NSP
            do IR = 1, NR
               call this%write_fixed_u_csv_row(trace_unit, 'radial_replay_rho_core', &
                  this%fixed_u_trace_iteration, 'RADIAL_REPLAY', this%fixed_u_trace_current_site - 1, &
                  -1, -1, ISP - 1, -1, -1, IR - 1, ISP - 1, 0, 0.0_rp, rofi(IR), RHO(IR, ISP), 0.0_rp, 0.0_rp)
            end do
         end do
      end if
      ! ------ LOOP OVER VALENCE STATES -------
      IVAL = 0
      if (this%rad_slot > 0) then
         this%rad_fun(:, :, :, :, this%rad_slot) = 0.0_rp
         this%rad_enu(:, :, this%rad_slot) = 0.0_rp
      end if
      do ISP = 1, NSP
         SUMEV(ISP) = 0.d0
         do LP1 = 1, LMAX + 1
            L = LP1 - 1
            Q0 = QL(1, LP1, ISP)
            Q1 = QL(2, LP1, ISP)
            Q2 = QL(3, LP1, ISP)
            if (Q0 >= 1.d-5) then
               if (PL(LP1, ISP) /= PL(LP1, ISP)) then
                  call g_logger%fatal('Invalid PL before NEWRHO RSEQSR: atom='//trim(atom%element%symbol)// &
                                      ' lmax='//int2str(LMAX)//' l='//int2str(L)//' spin='//int2str(ISP)// &
                                      ' PL=NaN Q0='//real2str(Q0), __FILE__, __LINE__)
               end if
               KONFIG = PL(LP1, ISP)
               if (KONFIG < LP1) then
                  call g_logger%fatal('Invalid PL before NEWRHO RSEQSR: atom='//trim(atom%element%symbol)// &
                                      ' lmax='//int2str(LMAX)//' l='//int2str(L)//' spin='//int2str(ISP)// &
                                      ' PL='//real2str(PL(LP1, ISP))//' KONFIG='//int2str(KONFIG)// &
                                      ' NN='//int2str(KONFIG - LP1)//' Q0='//real2str(Q0), __FILE__, __LINE__)
               end if
               DL = TAN(PI*(0.5d0 - PL(LP1, ISP)))
               NN = KONFIG - LP1
               IVAL = IVAL + 1
               EVAL = EV(IVAL)
               VAL = RMAX
               SLO = DL + 1.d0
               if (FREE) then
                  VAL = 1.d-30
               end if
               if (FREE) then
                  SLO = -VAL
               end if
               if (trace_radial) then
                  call this%write_fixed_u_csv_row(trace_unit, 'radial_replay_eigen_seed', &
                     this%fixed_u_trace_iteration, 'RADIAL_REPLAY', this%fixed_u_trace_current_site - 1, &
                     -1, L, ISP - 1, -1, IVAL - 1, -1, -1, 0, 0.0_rp, 0.0_rp, EVAL, 0.0_rp, 0.0_rp)
               end if
               ! Debug output for orbital radial equation
               ! if (L >= 2) then
               !    write (6, ’(A, I1, A, I1, A, F8.4, A, I2, A, F10.6, A, F10.6)’) &
               !       ″NEWRHO: L=″, L, ″ ISP=″, ISP, ″ PL=″, PL(LP1, ISP), &
               !       ″ NN=″, NN, ″ EVAL=″, EVAL, ″ Q0=″, Q0
               ! end if
               call RSEQSR(EB1, EB2, EVAL, TOLVAL, Z, L, NN, VAL, SLO, V(1, ISP), G, SUM, A, B, &
                           rofi, NR, NRE, 0, radial_ok, match)
               if (.not. radial_ok) call g_logger%fatal('RSEQSR failed in NEWRHO', __FILE__, __LINE__)
               EV(IVAL) = EVAL
               if (fourth) then
                  ! The band moments refer to the input linearization energy.
                  ! Hold their offsets fixed while rematching the radial basis.
                  enu4(lp1,isp) = eval
                  dc = this%gasa_extra(lp1,isp,1,isite)
                  c3 = this%gasa_extra(lp1,isp,2,isite)
                  c4 = this%gasa_extra(lp1,isp,3,isite)
                  q1 = dc*q0
                  if (this%gasa_density_windows == 4) then
                     block
                        intrinsic sum
                        q1 = sum(this%gasa_windows(1,:,lp1,isp,isite))
                     end block
                  end if
                  mom4(:,lp1,isp) = [q0, q1, q2 + dc*q1, c3 + dc*(3*q2 + dc*q1), &
                                     c4 + dc*(4*c3 + dc*(6*q2 + dc*q1))]
               end if
               SUMEV(ISP) = SUMEV(ISP) + EVAL*Q0 + Q1
               if (trace_radial) then
                  call this%write_fixed_u_csv_row(trace_unit, 'radial_replay_nre', &
                     this%fixed_u_trace_iteration, 'RADIAL_REPLAY', this%fixed_u_trace_current_site - 1, &
                     -1, L, ISP - 1, -1, IVAL - 1, -1, -1, 0, 0.0_rp, 0.0_rp, real(NRE, rp), 0.0_rp, 0.0_rp)
               end if
               !write(*, *) ´atorb: EVAL, Q0, Q1´, EVAL, Q0, Q1
               RO = G(NR)**2
               if (.not. FREE .and. RO < ROCRIT) then
                  !         write (6, 10000) L, NN, NRE, E, RO
                  write (6, 10000) L, NN, NRE, EVAL, RO
               end if
               if (fourth) then
                  ! Retain the normalized wave for FUN2 and RACSI. POTPAR
                  ! still obtains its own derivatives after the atomic solve.
                  if (free .or. nre /= nr .or. ro < rocrit) error stop 'GASA4 needs full valence waves'
               else if (FREE .or. RO < ROCRIT) then
                  do IR = 1, NR
                     GP(IR) = 0.d0
                     GPP(IR) = 0.d0
                  end do
               else
                  VAL = VAL/SQRT(SUM)
                  SLO = SLO/SQRT(SUM)
                  call PHDFSR(Z, L, V(1, ISP), EVAL, A, B, rofi, NR, G, VAL, SLO, GP, GPP, PHI, DPHI, &
                              PHIP, DPHIP, P, TOLVAL, NN, match)
               end if
               if (trace_radial) then
                  call this%write_fixed_u_csv_row(trace_unit, 'radial_replay_eigenvalue', &
                     this%fixed_u_trace_iteration, 'RADIAL_REPLAY', this%fixed_u_trace_current_site - 1, &
                     -1, L, ISP - 1, -1, IVAL - 1, -1, -1, 0, 0.0_rp, 0.0_rp, EVAL, 0.0_rp, 0.0_rp)
                  do radial_index = 1, NR
                     do component = 0, 5
                        select case (component)
                        case (0)
                           wave_value = G(radial_index)
                        case (1)
                           wave_value = GP(radial_index)
                        case (2)
                           wave_value = GPP(radial_index)
                        case (3)
                           wave_value = G(radial_index + NR)
                        case (4)
                           wave_value = GP(radial_index + NR)
                        case (5)
                           wave_value = GPP(radial_index + NR)
                        end select
                        call this%write_fixed_u_csv_row(trace_unit, 'radial_replay_wave', &
                           this%fixed_u_trace_iteration, 'RADIAL_REPLAY', this%fixed_u_trace_current_site - 1, &
                           -1, L, ISP - 1, -1, IVAL - 1, radial_index - 1, component, 0, &
                           0.0_rp, rofi(radial_index), wave_value, 0.0_rp, 0.0_rp)
                     end do
                  end do
               end if
               FLLP1 = L*(L + 1)
               if (this%rad_slot > 0) this%rad_enu(LP1, ISP, this%rad_slot) = EVAL
               do IR = 2, NRE
                  JR = IR + NR
                  R = rofi(IR)
                  TMC = C - (V(IR, ISP) - 2.d0*Z/R - EVAL)/C
                  GFAC = 1.d0 + FLLP1/(TMC*R)**2
                  if (.not. fourth) then
                     if (present(RHO_D_SHELL) .and. L == 2) RHO_BEFORE_D = RHO(IR, ISP)
                     RHO(IR, ISP) = &
                        RHO(IR, ISP) + Q0*(GFAC*G(IR)**2 + G(JR)**2) + &
                        2.d0*Q1*(GFAC*G(IR)*GP(IR) + G(JR)*GP(JR)) + &
                        Q2*(GFAC*(GP(IR)**2 + G(IR)*GPP(IR)) + GP(JR)**2 + G(JR)*GPP(JR))
                     if (present(RHO_D_SHELL) .and. L == 2) &
                        RHO_D_SHELL(IR, ISP) = RHO(IR, ISP) - RHO_BEFORE_D
                  end if
                  !-------- FUN2 GIVES the probability density and NOT the charge density---
                  !----of valence orbital LP1(s, p or d) with spin ISP at point r=IR----
                  this%FUN2(IR, LP1, ISP) = (GFAC*G(IR)**2 + G(JR)**2)
                  if (this%rad_slot > 0) then
                     this%rad_fun(IR, LP1, ISP, 1:3, this%rad_slot) = [G(IR), GP(IR), GPP(IR)]
                     this%rad_fun(IR, LP1, ISP, 4:6, this%rad_slot) = [G(JR), GP(JR), GPP(JR)]
                     this%rad_fun(IR, LP1, ISP, 7, this%rad_slot) = GFAC
                  end if
               end do
            end if
            !------------BEGIN-ORBITAL CONT. TO HYPERFINE FIELD------------
            if (this%control%hyperfine) then
               if (L == 0) then
                  SHUP = 0.0D0
                  SHDW = 0.0D0
                  SUT = 0.0D0
                  !ALFAM1 = 1.0D0 / 137.036D0
                  ALFAM1 = 2.0D0/C
                  AL2 = ALFAM1**2
                  RT = Z*AL2
                  do IJ = 2, NR
                     WGTA = 2.0D0*(mod(IJ + 1, 2) + 1)/3.0D0
                     if (IJ == 1 .or. IJ == NR) WGTA = 1.0D0/3.0D0
                     DRDI = A*(ROFI(IJ) + B)
                     HG(IJ) = Q0*(GFAC*G(IJ)**2 + 2.0D0*Q1* &
                                  (GFAC*G(IJ)*GP(IJ)) + Q2*(GFAC*(GP(IJ)**2 + G(IJ)*GPP(IJ))))
                     HG(IJ) = HG(IJ)/(OBPI*ROFI(IJ)**2)
                     DETH(IJ) = (ROFI(IJ) + (RT/2.0D0))**2
                     DETH(IJ) = (RT/2.0D0)/DETH(IJ)
                     SUT = SUT + WGTA*DRDI*DETH(IJ)
                     HG(IJ) = WGTA*DRDI*DETH(IJ)*HG(IJ)
                     if (ISP == 1) then
                        SHUP = SHUP + HG(IJ)
                        SH(1) = SHUP
                     else
                        SHDW = SHDW + HG(IJ)
                        SH(2) = SHDW
                     end if
                  end do
                  HYP = 52.42_rp*(SH(1) - SH(2))
                  if (ISP == 2) then
                     !write(8, *) SH(1), SH(2), HYP
                     !write(8, ´(a7, f10.6)´) ″Hval:″, HYP
                     atom%potential%hyper_field(2) = hyp
                  end if
               end if
            end if
            !--------------END-ORBITAL CONT. TO HYPERFINE FIELD------------
         end do
      end do
      if (fourth) then
         block
            intrinsic sum
            real(rp) :: valence(nr,3,2)
            if (this%gasa_density_windows == 4) then
               call gasa_window_density(z,a,b,rofi,v,enu4,this%gasa_windows(:,:,:,:,isite),mom4(0,:,:),valence)
            else
               call gasa_density4(z,a,b,rofi,v,enu4,mom4,valence)
            end if
            if (minval(sum(valence,dim=2)) < -1.e-10_rp) error stop 'Negative GASA4 valence density'
            rho = rho + sum(valence,dim=2)
            if (present(rho_d_shell)) rho_d_shell = valence(:,3,:)
            this%gasa_passes = this%gasa_passes + 1
         end block
      end if
      if (trace_radial) close(trace_unit)
      return
      !
      ! ... Format Declarations ...
      !
10000 format(" ** PHP, PHPP SET TO ZERO,  L, NN, NRE, E, RHO=", 3i5, 2f8.4)
   end subroutine NEWRHO

   subroutine RHOCOR(this, atom, Z, LMAX, KONFIG, A, B, NR, rofi, V, RHO, G, SUMEC, EC, TOL, NSP, IPR)
      !  ADDS THE (SPHERICAL) CHARGE DENSITY OF THE CORE STATES
      !  SCALAR RELATIVISTIC VERSION
      !
      !.. Implicit Declarations ..
      implicit none
      !
      !.. Formal Arguments ..
      ! NSP is the number of local radial density channels, not control%nsp’s
      ! global electronic-structure mode.
      class(self), intent(inout) :: this
      class(symbolic_atom), intent(inout) :: atom
      integer, intent(in) :: IPR, LMAX, NR, NSP
      real(rp), intent(in) :: A, B, TOL, Z
      integer, dimension(*), intent(in) :: KONFIG
      real(rp), dimension(*), intent(inout) :: EC
      real(rp), dimension(NR), intent(in) :: rofi
      real(rp), dimension(NSP), intent(inout) :: SUMEC
      real(rp), dimension(NR, 2), intent(inout) :: G
      real(rp), dimension(NR, NSP), intent(in) :: V
      real(rp), dimension(NR, NSP), intent(inout) :: RHO
      !
      !.. Local Scalars ..
      integer :: ICORE, IFCORE, IR, ISP, KONF, L, LL, LP1, NODES, NRE
      logical :: radial_ok
      real(rp) :: C, DEG, DFCORE, DLML, E1, E2, ECOR0, ECORE, FLLP1, &
                  GFAC, QCORE, R, RHORIM, RMAX, RORIM, SLO, SUM, TMC, &
                  VAL, YYY
      ! HF additions
      real(rp) :: SHUP, SHDW, SUT, ALFAM1, AL2, HYP, OBPI, RT, WGTA, DRDI, HCORE, PI
      real(rp), dimension(10, 2) :: SH
      real(rp), dimension(10) :: HFC
      real(rp), dimension(NR) :: HG, DETH
      integer :: ij, ii
      !
      !.. External Calls ..
      ! external RSEQSR
      !
      !.. Intrinsic Functions ..
      ! intrinsic REAL, SQRT
      !
      ! ... Executable Statements ...
      !
      !    .   PHI(0:5), PSI(0:5), SUMEC(NSP), EC(1)
      RMAX = rofi(NR)
      E1 = -2.5*Z*Z - 5.d0
      E2 = 20.d0
      C = 274.074d0
      PI = 4.d0*ATAN(1.d0)
      OBPI = 4.0D0*PI
      !C = 274.071979d00
      ! ----------------------------
      ICORE = 0
      do ISP = 1, NSP
         SUMEC(ISP) = 0.d0
         QCORE = 0.d0
         RHORIM = 0.d0
         if (IPR > 0) then
            write (6, 10000) ISP
         end if
         do LP1 = 1, LMAX + 1
            L = LP1 - 1
            DEG = (2*(2*L + 1))/NSP
            do KONF = LP1, KONFIG(LP1) - 1
               ICORE = ICORE + 1
               NODES = KONF - LP1
               ECOR0 = EC(ICORE)
               VAL = 1.d-30
               SLO = -VAL
               call RSEQSR(E1, E2, ECOR0, TOL, Z, L, NODES, VAL, SLO, V(1, ISP), G, SUM, A, B, rofi, NR, NRE, 0, radial_ok)
               if (.not. radial_ok) call g_logger%fatal('RSEQSR failed in RHOCOR', __FILE__, __LINE__)
               ECORE = ECOR0
               YYY = ECOR0 - V(NR, ISP) + 2*Z/RMAX
               if (NRE == NR .and. YYY < 0.d0) then
                  DLML = -1.d0 - SQRT(-YYY)*RMAX
                  do LL = 1, L
                     DLML = -YYY*RMAX*RMAX/DLML - (2*LL + 1)
                  end do
                  SLO = VAL*(DLML + L + 1)/RMAX
                  call RSEQSR(E1, E2, ECORE, TOL, Z, L, NODES, VAL, SLO, V(1, ISP), G, SUM, A, B, &
                              rofi, NR, NRE, 0, radial_ok)
                  if (.not. radial_ok) call g_logger%fatal('RSEQSR failed in RHOCOR', __FILE__, __LINE__)
               end if
               EC(ICORE) = ECORE
               FLLP1 = L*(L + 1)
               do IR = 2, NRE
                  R = rofi(IR)
                  TMC = C - (V(IR, ISP) - 2.d0*Z/R - ECORE)/C
                  GFAC = 1.d0 + FLLP1/(TMC*R)**2
                  RHO(IR, ISP) = RHO(IR, ISP) + DEG*(GFAC*G(IR, 1)**2 + G(IR, 2)**2)
               end do
               RORIM = 0.d0
               if (NRE == NR) then
                  RORIM = DEG*(GFAC*G(NR, 1)**2 + G(NR, 2)**2)/RMAX**2
               end if
               RHORIM = RHORIM + RORIM
               QCORE = QCORE + DEG
               SUMEC(ISP) = SUMEC(ISP) + DEG*ECORE
               if (IPR > 0) then
                  write (6, 10001) KONF, L, NODES, ECOR0, ECORE, NRE, RORIM
               end if
               if (this%control%hyperfine) then
                  !------------BEGIN-CORE CONT. TO HYPERFINE FIELD------------
                  IF (L == 0) THEN
                     SHUP = 0.0D0
                     SHDW = 0.0D0
                     SUT = 0.0D0
                     ALFAM1 = 2.0/C
                     AL2 = ALFAM1**2
                     RT = Z*AL2
                     DO 22 IJ = 2, NRE
                        !      IF(IJ.EQ.NRE)WRITE(8,758) KONF,L,NODES,ECOR0,ECORE,NRE,RORIM
                        WGTA = 2*(MOD(IJ + 1, 2) + 1)/3.0D0
                        IF (IJ == 1 .OR. IJ == NRE) WGTA = 1.0D0/3.0D0
                        DRDI = A*(ROFI(IJ) + B)
                        HG(IJ) = (GFAC*G(IJ, 1)**2)
                        HG(IJ) = HG(IJ)/(OBPI*ROFI(IJ)**2)
                        DETH(IJ) = (ROFI(IJ) + (RT/2.0D0))**2
                        DETH(IJ) = (RT/2.0D0)/DETH(IJ)
                        SUT = SUT + WGTA*DRDI*DETH(IJ)
                        HG(IJ) = WGTA*DRDI*DETH(IJ)*HG(IJ)
                        IF (ISP == 1) THEN
                           !      SHUP=SHUP+WGTA*DRDI*DETH(IJ)*HG(IJ)
                           SHUP = SHUP + HG(IJ)
                           IF (IJ == NRE) SH(KONF, ISP) = SHUP
                        ELSE
                           !      SHDW=SHDW+WGTA*DRDI*DETH(IJ)*HG(IJ)
                           SHDW = SHDW + HG(IJ)
                           IF (IJ == NRE) SH(KONF, ISP) = SHDW
                        END IF
                        ! WRITE(8,777)ROFI(IJ),HG(IJ),SUT,DETH(IJ)
22                   END DO
                  END IF
                  !--------------END-CORE CONT. TO HYPERFINE FIELD------------
               end if

            end do
         end do

         if (this%control%hyperfine) then
            IF (ISP == 2) THEN
               HCORE = 0.0D0
               DO II = 1, KONFIG(1) - 1
                  HFC(II) = SH(II, 1) - SH(II, 2)
                  WRITE (8, *) II, HFC(II)
                  HCORE = HCORE + HFC(II)
               END DO
               HCORE = 52.42_rp*HCORE
               atom%potential%hyper_field(1) = HCORE
               !WRITE(8,´(a7,3f12.6)´)″Hcore: ″,HCORE,(SH(1,1)-SH(1,2)) &
               !,(SH(1,1)-SH(1,2))*914.7744
            END IF
         end if

         !====MODIFICADO PARA INCLUIR F FRACIONARIO NO CAROCO==========
         IFCORE = atom%element%f_core
         DFCORE = REAL(IFCORE)
         ! Only apply f-core treatment when lmax < 3 (f is not in valence basis)
         if (IFCORE /= 0 .and. LMAX < 3) then
            LP1 = LMAX + 2
            L = LP1 - 1
            !     DEG=(2*(2*L+1))/NSP
            !=======DEFINE DEGENERESCENCIA DEG PARA SPINS UP E DW DO F-CORE=====
            !------------MAKES DEG=2*DEG se nao magnetico!!!----------------
            if (NSP == 1) then
               DEG = DFCORE
            elseif (IFCORE <= 7) then
               if (ISP == 1) DEG = DFCORE
               if (ISP == 2) DEG = 0.0d0
            else
               if (ISP == 1) DEG = 7.0d0
               if (ISP == 2) DEG = DFCORE - 7.0d0
            end if
            !==============FIM DA DEFINICAO DE DEG ===================
            do KONF = LP1, KONFIG(LP1) - 1
               ICORE = ICORE + 1
               NODES = KONF - LP1
               ECOR0 = EC(ICORE)
               VAL = 1.d-30
               SLO = -VAL
               call RSEQSR(E1, E2, ECOR0, TOL, Z, L, NODES, VAL, SLO, V(1, ISP), G, SUM, A, B, rofi, NR, NRE, 0, radial_ok)
               if (.not. radial_ok) call g_logger%fatal('RSEQSR failed in RHOCOR', __FILE__, __LINE__)
               ECORE = ECOR0
               YYY = ECOR0 - V(NR, ISP) + 2*Z/RMAX
               if (NRE == NR .and. YYY < 0.d0) then
                  DLML = -1.d0 - SQRT(-YYY)*RMAX
                  do LL = 1, L
                     DLML = -YYY*RMAX*RMAX/DLML - (2*LL + 1)
                  end do
                  SLO = VAL*(DLML + L + 1)/RMAX
                  call RSEQSR(E1, E2, ECORE, TOL, Z, L, NODES, VAL, SLO, V(1, ISP), G, SUM, A, B, &
                              rofi, NR, NRE, 0, radial_ok)
                  if (.not. radial_ok) call g_logger%fatal('RSEQSR failed in RHOCOR', __FILE__, __LINE__)
               end if
               EC(ICORE) = ECORE
               FLLP1 = L*(L + 1)
               do IR = 2, NRE
                  R = rofi(IR)
                  TMC = C - (V(IR, ISP) - 2.d0*Z/R - ECORE)/C
                  GFAC = 1.d0 + FLLP1/(TMC*R)**2
                  RHO(IR, ISP) = RHO(IR, ISP) + DEG*(GFAC*G(IR, 1)**2 + G(IR, 2)**2)
               end do
               RORIM = 0.d0
               if (NRE == NR) then
                  RORIM = DEG*(GFAC*G(NR, 1)**2 + G(NR, 2)**2)/RMAX**2
               end if
               RHORIM = RHORIM + RORIM
               QCORE = QCORE + DEG
               SUMEC(ISP) = SUMEC(ISP) + DEG*ECORE
               if (IPR > 0) then
                  write (6, 10001) KONF, L, NODES, ECOR0, ECORE, NRE, RORIM
               end if
            end do
         end if
         !====== FIM DAS MODIFICACOES NESTE TRECHO ============================
         if (IPR > 0) then
            write (6, 10002) QCORE, RHORIM, SUMEC(ISP)
         end if
      end do
      return
      !
      ! ... Format Declarations ...
      !
10000 format( &
         /" ROCORE:  SPIN", i2/" KONF  L  NN       ECOR0", 9x, "ECORE", 9x, "NRE" &
         , 7x, "RHONR")
10001 format(3i4, 2f14.5, i10, 1pe14.2)
10002 format( &
         " CORE CHARGE=", f9.3, "    DENSITY AT RMAX=", 1pe11.3, "    SUMEC=" &
         , 0pf12.5)
   end subroutine RHOCOR

   subroutine RSEQSR(EB1, EB2, E, TOL, Z, L, NOD, VAL, SLO, V, G, Q, A, B, rofi, NR, NRE, IPR, radial_ok, match, anchor)
      !  SOLVES RADIAL SCALAR RELATIVISTIC EQ. TO GIVEN BCS AND NODES.
      !  VAL, SLO ARE BC´S FOR LARGE COMPONENT U(R) WITH PSI=(U/R)*YLM.
      !  OUTPUT WAVEFCT IS NORMALIZED TO 1.    (M.METHFESSEL 2/87)
      !  E, G, Q, NRE and optional matching index MATCH are usable
      !  only on success. ANCHOR is the central PHDFSR matching index.
      !
      !.. Implicit Declarations ..
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      use, intrinsic :: iso_fortran_env, only: error_unit
      implicit none
      !
      !.. Formal Arguments ..
      integer, intent(in) :: IPR, L, NOD, NR
      logical, intent(out) :: radial_ok
      integer, intent(out), optional :: match
      integer, intent(in), optional :: anchor
      integer, intent(inout) :: NRE
      real(rp), intent(in) :: A, B, EB1, EB2, SLO, TOL, VAL, Z
      real(rp), intent(inout) :: E, Q
      real(rp), dimension(*), intent(in) :: rofi, V
      real(rp), dimension(NR, 2), intent(inout) :: G
      !
      !.. Local Scalars ..
      integer :: K, K2, KC, NCTP, NCTP0, NIT, NITMAX, NOD1, NOD2, NODE, NSAVE
      integer :: kc_low, kc_high, nre_low, nre_high, kfixed, nre_fixed
      real(rp) :: C, DE, E1, E2, FAC, FLLP1, R, RATIO, RE, RHOK, SLO1, &
                  SLO2, SLOP, TMCR, VAL1, VAL2, VALU, WGT, XMIN, XRIM
      !
      !.. External Calls ..
      ! external FCTP, FCTP0, RSQSR1, RSQSR2
      !
      !.. Intrinsic Functions ..
      intrinsic ABS, LOG, MAX, MIN, MOD, SQRT
      !
      ! ... Executable Statements ...
      !
      NITMAX = 400
      radial_ok = .false.
      kfixed = 0
      nre_fixed = 0
      kc_low = 0
      kc_high = 0
      nre_low = 0
      nre_high = 0
      C = 274.074d0
      if (IPR >= 1) then
         write (6, 10000) Z, L, NOD, VAL, SLO, EB1, EB2
      end if
      NIT = 0
      E1 = EB1
      E2 = EB2
      call FCTP0(L, rofi, V, Z, NR, A, B, NCTP0, XRIM, XMIN, NSAVE)
      do
         ! ----- START ITERATIONS TO FIND ENERGY ------
         if (NIT >= NITMAX) then
            call failed('iteration limit')
            return
         end if
         NIT = NIT + 1
         if (.not. ieee_is_finite(E)) then
            call failed('nonfinite trial energy')
            return
         end if
         if (E <= E1 .or. E >= E2) then
            E = .5d0*(E1 + E2)
         end if
         call FCTP(E, NCTP, NCTP0, XRIM, XMIN, NSAVE, L, rofi, V, Z, NR, A, B)
         RE = 15.d0*rofi(NCTP)
         NRE = LOG(RE/B + 1.d0)/A + 1.d0
         NRE = (NRE/2)*2 + 1
         NRE = MAX(35, MIN(NRE, NR))
         VALU = VAL
         SLOP = SLO
         if (NRE < NR) then
            VALU = 1.d-5
         end if
         if (NRE < NR) then
            SLOP = -1.d-5
         end if
         K2 = 30
         if (NOD == 0) then
            K2 = NRE/3
         end if
         if (VALU*SLOP > 0.d0 .and. NOD == 0) then
            K2 = NRE - 10
         end if
         if (kfixed > 0) then
            ! Keep the physical boundary and the original inner cutoff.
            if (NRE /= nre_fixed .or. kfixed < K2 - MOD(K2 + 1, 2)) then
               call failed('fixed match outside current radial domain')
               return
            end if
         end if
         call RSQSR2(E, L, Z, V, NRE, K2, VALU, SLOP, G, VAL2, SLO2, NOD2, KC, A, B, rofi, NR, kfixed)
         if (kfixed > 0 .and. KC /= kfixed) then
            call failed('fixed match no longer adjacent on the same lobe')
            return
         end if
         call RSQSR1(E, L, Z, V, KC, G, VAL1, SLO1, NOD1, A, B, rofi, NR)
         NODE = NOD1 + NOD2
         if (NODE /= NOD) then
            if (IPR >= 2 .or. NIT >= NITMAX - 5) then
               write (6, 10002) NIT, L, NODE, NRE, KC, E1, E, E2
            end if
            if (NODE > NOD) then
               E2 = E
               kc_high = 0
            end if
            if (NODE < NOD) then
               E1 = E
               kc_low = 0
            end if
            E = .5d0*(E1 + E2)
         else
            ! ---- CORRECTION TO EIGENVALUE ----
            if (VAL1 == 0.d0 .or. VAL2 == 0.d0) then
               call failed('zero amplitude at matching point')
               return
            end if
            RATIO = VAL2/VAL1
            Q = 0.d0
            do K = 2, KC
               Q = Q + (rofi(K) + B)*G(K, 1)**2
            end do
            Q = Q*RATIO*RATIO
            do K = KC + 1, NRE
               Q = Q + (rofi(K) + B)*G(K, 1)**2
            end do
            Q = A*(Q - .5d0*(rofi(NRE) + B)*G(NRE, 1)**2)
            if (.not. ieee_is_finite(Q) .or. Q <= 0.d0) then
               call failed('invalid radial integral')
               return
            end if
            DE = -VAL2*(SLO2 - RATIO*SLO1)/Q
            if (.not. ieee_is_finite(DE)) then
               call failed('nonfinite energy correction')
               return
            end if
            if (IPR >= 2 .or. NIT >= NITMAX - 5) then
               write (6, 10002) NIT, L, NODE, NRE, KC, E1, E, E2, DE
            end if
            if (DE > 0d0) then
               E1 = E
               kc_low = KC
               nre_low = NRE
            end if
            if (DE < 0d0) then
               E2 = E
               kc_high = KC
               nre_high = NRE
            end if
            ! A one-sample switch in either displaced solve adds the
            ! difference of two mesh errors to the PHDFSR numerator.
            ! For this case solve again at the central match, from the
            ! same trial, without carrying over the previous sign bounds.
            if (ABS(DE) <= TOL .and. present(anchor)) then
               if (NRE /= NR) then
                  call failed('displaced solution does not reach the physical boundary')
                  return
               end if
               if (kfixed == 0 .and. ABS(KC - anchor) == 2) then
                  kfixed = anchor
                  nre_fixed = NRE
                  E1 = EB1
                  E2 = EB2
                  cycle
               end if
            end if
            E = E + DE
            if (ABS(DE) <= TOL) exit
            ! At a discrete switch, the two sign bounds can belong to
            ! different discretizations of the Wronskian. If no interior
            ! energy remains, the outer odd point is the sample whose
            ! inward G*dG changed sign. Match there on both sides. Discard
            ! the mixed bounds, keep the original energy limits and count
            ! every new trial against NITMAX. Only ABS(DE) can accept it.
            if (kfixed == 0 .and. E1 < E2 .and. nearest(E1, 1.0_rp) >= E2 .and. &
                kc_low > 0 .and. kc_high == kc_low + 2 .and. nre_low == nre_high) then
               kfixed = kc_high
               nre_fixed = nre_high
               if (present(anchor)) then
                  if (anchor == kc_low) kfixed = anchor
               end if
               E = E2
               E1 = EB1
               E2 = EB2
            end if
         end if
      end do
      ! -----  NORMALIZE G -------
      FLLP1 = L*(L + 1)
      E = E - DE
      do K = 1, KC
         G(K, 1) = G(K, 1)*RATIO
         G(K, 2) = G(K, 2)*RATIO
      end do
      Q = 0.d0
      do K = 2, NRE
         R = rofi(K)
         WGT = (MOD(K + 1, 2) + 1)*(R + B)
         TMCR = (C - (V(K) - 2.d0*Z/R - E)/C)*R
         RHOK = G(K, 1)**2*(1.d0 + FLLP1/TMCR**2) + G(K, 2)**2
         Q = Q + WGT*RHOK
      end do
      Q = (Q - 0.5d0*WGT*RHOK)*A*2.d0/3.d0
      if (.not. ieee_is_finite(Q) .or. Q <= 0.d0) then
         call failed('invalid radial integral')
         return
      end if
      FAC = 1.d0/SQRT(Q)
      do K = 1, NRE
         G(K, 1) = G(K, 1)*FAC
         G(K, 2) = G(K, 2)*FAC
      end do
      do K = NRE + 1, NR
         G(K, 1) = 0.d0
         G(K, 2) = 0.d0
      end do
      if (IPR >= 1 .or. NIT >= NITMAX) then
         write (123, 10003) E, Q, NR, NRE, KC, DE, NIT
      end if
      if (present(match)) match = KC
      radial_ok = .true.
      return
      !
      ! ... Format Declarations ...
      !
10000 format( &
         " RSEQSR:  Z=", f5.1, "  L=", i1, "  NOD=", i1, "  BC=", 2f7.3, "  E1, E2=" &
         , 2f8.2)
10002 format(3i3, 2i4, 3f16.8, 1p, d13.4)
10003 format( &
         " E=", f13.5, "  Q=", f10.5, "   NR/NRE/KC=", 3i4, "   DE=", 1p, d10.2, &
         "  NIT=", i3)

   contains

      subroutine failed(reason)
         character(len=*), intent(in) :: reason
         write (error_unit, *) 'RSEQSR unresolved: ', reason, ' Z=', Z, ' L=', L, ' NOD=', NOD, &
            ' trial=', NIT, ' E=', E, ' TOL=', TOL, ' fixed KC=', kfixed
      end subroutine failed
   end subroutine RSEQSR

   subroutine PHDFSR(Z, L, V, E, A, B, rofi, NR, G, VAL, SLO, GP, GPP, PHI, DPHI, PHIP, DPHIP, P, TOL, NN, match)
      !  MAKE PHIDOT, PHIDOTDOT TO GIVEN E (SCALAR RELATIVISTIC)
      !  BY NUMERICAL DIFFERENTIATION
      !
      !.. Implicit Declarations ..
      implicit none
      !
      !.. Formal Arguments ..
      integer, intent(in) :: L, NN, NR, match
      real(rp), intent(in) :: A, B, E, SLO, TOL, VAL, Z
      real(rp), intent(out) :: DPHI, DPHIP, P, PHI, PHIP
      real(rp), dimension(*), intent(in) :: G, rofi, V
      real(rp), dimension(*), intent(inout) :: GP, GPP
      !
      !.. Local Scalars ..
      integer :: IR, NRE
      logical :: radial_ok
      real(rp) :: DDDE, DDL, DELE, DEN, E1, E2, EB1, EB2, GPIR, RMAX, &
                  SLO1, SLO2, SLP, SRDRDI, SUM1, SUM2, VAL1, VAL2, &
                  VLP, WP0, WP1, WP2, WPP0, WPP1, WPP2, X1, X2
      !
      !.. External Calls ..
      ! external GINTSR, RSEQSR
      !
      !.. Intrinsic Functions ..
      intrinsic SQRT
      !
      ! ... Executable Statements ...
      !
      RMAX = rofi(NR)
      EB1 = -50.d0
      EB2 = 15.d0
      DELE = 0.003
      DDDE = -RMAX/G(NR)**2
      DDL = DELE*DDDE
      SLO1 = SLO - DDL*VAL/RMAX
      SLO2 = SLO + DDL*VAL/RMAX
      E1 = E
      E2 = E
      call RSEQSR(EB1, EB2, E1, TOL, Z, L, NN, VAL, SLO1, V, GP, SUM1, A, B, rofi, NR, NRE, 0, radial_ok, anchor=match)
      if (.not. radial_ok) call g_logger%fatal('RSEQSR failed in PHDFSR (first displacement)', __FILE__, __LINE__)
      VAL1 = VAL/SQRT(SUM1)
      SLO1 = SLO1/SQRT(SUM1)
      call RSEQSR(EB1, EB2, E2, TOL, Z, L, NN, VAL, SLO2, V, GPP, SUM2, A, B, rofi, NR, NRE, 0, radial_ok, anchor=match)
      if (.not. radial_ok) call g_logger%fatal('RSEQSR failed in PHDFSR (second displacement)', __FILE__, __LINE__)
      VAL2 = VAL/SQRT(SUM2)
      SLO2 = SLO2/SQRT(SUM2)
      X1 = E1 - E
      X2 = E2 - E
      DEN = X1*X2*(X1 - X2)
      WP0 = (X2**2 - X1**2)/DEN
      WP1 = -X2**2/DEN
      WP2 = X1**2/DEN
      WPP0 = 2.d0*(X1 - X2)/DEN
      WPP1 = 2.d0*X2/DEN
      WPP2 = -2.d0*X1/DEN
      do IR = 1, NR*2
         GPIR = WP0*G(IR) + WP1*GP(IR) + WP2*GPP(IR)
         GPP(IR) = WPP0*G(IR) + WPP1*GP(IR) + WPP2*GPP(IR)
         GP(IR) = GPIR
      end do
      VLP = WP0*VAL + WP1*VAL1 + WP2*VAL2
      SLP = WP0*SLO + WP1*SLO1 + WP2*SLO2
      call GINTSR(GP, GP, A, B, NR, Z, E, L, V, rofi, P)
      SRDRDI = SQRT(A*(RMAX + B))
      PHI = VAL/RMAX
      DPHI = SLO/RMAX - VAL/RMAX/RMAX
      PHIP = VLP/RMAX
      DPHIP = (SLP - VLP/RMAX)/RMAX
   end subroutine PHDFSR

   subroutine GINTSR(G1, G2, A, B, NR, Z, E, L, V, rofi, SUM)
      !  EVALUATES SR-SP OF G1, G2
      !
      !.. Implicit Declarations ..
      implicit none
      !
      !.. Formal Arguments ..
      integer, intent(in) :: L, NR
      real(rp), intent(in) :: A, B, E, Z
      real(rp), intent(out) :: SUM
      real(rp), dimension(NR), intent(in) :: rofi, V
      real(rp), dimension(NR, 2), intent(in) :: G1, G2
      !
      !.. Local Scalars ..
      integer :: IR
      real(rp) :: C, FLLP1, GFAC, R, TMC
      !
      ! ... Executable Statements ...
      !
      FLLP1 = L*(L + 1)
      C = 274.074d0
      SUM = 0.d0
      do IR = 2, NR - 1, 2
         R = rofi(IR)
         TMC = C - (V(IR) - 2.d0*Z/R - E)/C
         GFAC = 1.d0 + FLLP1/(TMC*R)**2
         SUM = SUM + (R + B)*(G1(IR, 1)*G2(IR, 1)*GFAC + G1(IR, 2)*G2(IR, 2))
      end do
      SUM = SUM + SUM
      do IR = 3, NR - 2, 2
         R = rofi(IR)
         TMC = C - (V(IR) - 2.d0*Z/R - E)/C
         GFAC = 1.d0 + FLLP1/(TMC*R)**2
         SUM = SUM + (R + B)*(G1(IR, 1)*G2(IR, 1)*GFAC + G1(IR, 2)*G2(IR, 2))
      end do
      SUM = SUM + SUM
      R = rofi(NR)
      TMC = C - (V(NR) - 2.d0*Z/R - E)/C
      GFAC = 1.d0 + FLLP1/(TMC*R)**2
      SUM = SUM + (R + B)*(G1(NR, 1)*G2(NR, 1)*GFAC + G1(NR, 2)*G2(NR, 2))
      SUM = SUM*A/3.d0
   end subroutine GINTSR

   subroutine legacy_gintsr(G1, G2, A, B, NR, Z, E, L, V, rofi, SUM)
      !> Test-facing wrapper; the production implementation remains GINTSR.
      integer, intent(in) :: L, NR
      real(rp), intent(in) :: A, B, E, Z
      real(rp), intent(out) :: SUM
      real(rp), dimension(NR), intent(in) :: rofi, V
      real(rp), dimension(NR, 2), intent(in) :: G1, G2

      call GINTSR(G1, G2, A, B, NR, Z, E, L, V, rofi, SUM)
   end subroutine legacy_gintsr

   subroutine FCTP0(L, rofi, V, Z, NR, A, B, NCTP0, XRIM, XMIN, NSAVE)
      !  INITIALIZE THINGS FOR FCTP, WHICH FINDS CLASSICAL TURNING POINT
      !
      !.. Implicit Declarations ..
      implicit none
      !
      !.. Formal Arguments ..
      integer, intent(in) :: L, NR
      integer, intent(out) :: NCTP0, NSAVE
      real(rp), intent(in) :: Z
      real(rp), intent(out) :: XMIN, XRIM
      real(rp) :: A, B
      real(rp), dimension(NR), intent(in) :: rofi, V
      !
      !.. Local Scalars ..
      integer :: IR
      real(rp) :: FLLP1, R, X, XLAST
      !
      ! ... Executable Statements ...
      !
      FLLP1 = L*(L + 1)
      R = rofi(10)
      X = FLLP1/R/R - 2.d0*Z/R + V(10)
      IR = 10
      do
         IR = IR + 1
         XLAST = X
         R = rofi(IR)
         X = FLLP1/R/R - 2.d0*Z/R + V(IR)
         if (X > XLAST .or. IR >= NR) exit
      end do
      NCTP0 = IR - 1
      XMIN = XLAST
      R = rofi(NR)
      XRIM = FLLP1/R/R - 2.d0*Z/R + V(NR)
      if (XMIN >= XRIM - 3.d0) then
         NCTP0 = NR
      end if
      if (XMIN >= XRIM - 3.d0) then
         XMIN = XRIM
      end if
      NSAVE = (NCTP0 + NR)/2
   end subroutine FCTP0

   subroutine FCTP(E, NCTP, NCTP0, XRIM, XMIN, NSAVE, L, rofi, V, Z, NR, A, B)
      !
      !.. Implicit Declarations ..
      implicit none
      !
      !.. Formal Arguments ..
      integer, intent(in) :: L, NCTP0, NR
      integer, intent(inout) :: NSAVE
      integer, intent(out) :: NCTP
      real(rp), intent(in) :: A, B, E, XMIN, XRIM, Z
      real(rp), dimension(*), intent(in) :: rofi, V
      ! real(rp), dimension(NR), intent(in) :: rofi, V
      !
      !.. Local Scalars ..
      integer :: IREP, N1, N2, NLAST, NTRY
      real(rp) :: DFDR, DVDR, FLLP1, FNTRY, FOFR, R, RTRY, VME
      !
      !.. Intrinsic Functions ..
      intrinsic LOG, MAX
      !
      ! ... Executable Statements ...
      !
      FLLP1 = L*(L + 1)
      if (NCTP0 == NR) then
         NCTP = NR
         return
      end if
      if (E > XRIM) then
         NCTP = NR
         return
      end if
      if (E < XMIN) then
         NCTP = 2
         return
      end if
      N1 = NCTP0
      N2 = NR
      NCTP = NSAVE
      NLAST = -10
      do IREP = 1, 20
         if (NCTP > N2 .or. NCTP < N1) then
            NCTP = (N1 + N2 + 1)/2
         end if
         ! ++++++++ NCTP CAN BE BIGGER THAN NR !!!!!
         R = rofi(NCTP)
         VME = (V(NCTP) - E)
         DVDR = (V(NCTP + 1) - V(NCTP - 1))/(2.d0*A*(R + B))
         FOFR = FLLP1/R/R - 2.d0*Z/R + VME
         DFDR = -2.d0*FLLP1/R/R/R + 2.d0*Z/R/R + DVDR
         RTRY = R - FOFR/DFDR
         RTRY = MAX(RTRY, rofi(2))
         FNTRY = LOG(RTRY/B + 1.d0)/A + 1.d0
         NTRY = FNTRY + .5d0
         !|    WRITE(6, 810) IREP, N1, NCTP, N2, FNTRY, NTRY
         !|810 FORMAT(I6, ´   N1, NCTP, N2=´, 3I5, ´   NTRY=´, F8.3, I6)
         if (NLAST == NCTP) exit
         if (FOFR > 0.d0) then
            N2 = NCTP
         end if
         if (FOFR < 0.d0) then
            N1 = NCTP
         end if
         NLAST = NCTP
         NCTP = NTRY
      end do
      if (NCTP == NCTP0 + 1) then
         NCTP = 2
      end if
      NSAVE = NCTP
   end subroutine FCTP

   subroutine RSQSR1(E, L, Z, V, KR, G, VAL, SLO, NN, A, B, rofi, NR)
      !
      !.. Implicit Declarations ..
      implicit none
      !
      !.. Formal Arguments ..
      integer, intent(in) :: KR, L, NR
      integer, intent(out) :: NN
      real(rp), intent(in) :: A, B, E, Z
      real(rp), intent(out) :: SLO, VAL
      real(rp), dimension(*), intent(in) :: rofi, V
      real(rp), dimension(NR, 2), intent(inout) :: G
      !
      !.. Local Scalars ..
      integer :: K
      real(rp) :: AA, B1, B2, C, DET, DF1, DF2, DF3, DG1, DG2, DG3, DRDI, &
                  F0, FLLP1, G0, H83, PHI, R, R1, R2, R3, R83SQ, S, SF, U, &
                  X, Y, ZZ
      !
      !.. Local Arrays ..
      real(rp), dimension(2, 3) :: D
      !
      !.. Intrinsic Functions ..
      intrinsic SQRT
      !
      ! ... Executable Statements ...
      !
      NN = 0
      ZZ = Z + Z
      C = 274.074d0
      FLLP1 = L*(L + 1.d0)
      R83SQ = 64.d0/9.d0
      R1 = 1.d0/9.d0
      R2 = -5.d0*R1
      R3 = 19.d0*R1
      H83 = 8.d0/3.d0
      ! ------ APPROXIMATE G, F BY LEADING TERM NEAR ZERO ----
      if (Z < 0.9d0) then
         S = L + 1
         SF = L
         G0 = 1.d0
         F0 = L/C
      else
         AA = ZZ/C
         S = SQRT(FLLP1 + 1.d0 - AA*AA)
         SF = S
         G0 = 1.d0
         F0 = G0*(S - 1.d0)/AA
      end if
      G(1, 1) = 0.d0
      G(1, 2) = 0.d0
      do K = 2, 4
         R = rofi(K)
         DRDI = A*(R + B)
         G(K, 1) = (R**S)*G0
         G(K, 2) = (R**SF)*F0
         D(1, K - 1) = DRDI*G(K, 1)*S/R
         D(2, K - 1) = DRDI*G(K, 2)*SF/R
      end do
      ! ----- INTEGRATE OVER REST OF POINTS ------
      DG1 = D(1, 1)
      DG2 = D(1, 2)
      DG3 = D(1, 3)
      DF1 = D(2, 1)
      DF2 = D(2, 2)
      DF3 = D(2, 3)
      do K = 5, KR
         R = rofi(K)
         DRDI = A*(R + B)
         PHI = (E + ZZ/R - V(K))*DRDI/C
         U = DRDI*C + PHI
         X = -DRDI/R
         Y = -FLLP1*X*X/U + PHI
         DET = R83SQ - X*X + U*Y
         B1 = G(K - 1, 1)*H83 + R1*DG1 + R2*DG2 + R3*DG3
         B2 = G(K - 1, 2)*H83 + R1*DF1 + R2*DF2 + R3*DF3
         G(K, 1) = (B1*(H83 - X) + B2*U)/DET
         G(K, 2) = (B2*(H83 + X) - B1*Y)/DET
         if (G(K, 1)*G(K - 1, 1) < 0d0) then
            NN = NN + 1
         end if
         DG1 = DG2
         DG2 = DG3
         DG3 = U*G(K, 2) - X*G(K, 1)
         DF1 = DF2
         DF2 = DF3
         DF3 = X*G(K, 2) - Y*G(K, 1)
      end do
      VAL = G(KR, 1)
      SLO = DG3/(A*(rofi(KR) + B))
   end subroutine RSQSR1

   subroutine RSQSR2(E, L, Z, V, K1, K2, VAL1, SLO1, G, VAL, SLO, NN, KC, A, B, rofi, NR, kfixed)
      !  INTEGRATE THE SCALAR RELATIVISTIC EQUATION INWARD FROM K1.
      !  Use the first maximum or the odd cutoff unless a neighboring
      !  fixed point has been requested. KC=0 rejects an inadmissible match.
      !
      !.. Implicit Declarations ..
      implicit none
      !
      !.. Formal Arguments ..
      integer, intent(in) :: K1, K2, L, NR, kfixed
      integer, intent(out) :: KC, NN
      real(rp), intent(in) :: A, B, E, SLO1, VAL1, Z
      real(rp), intent(out) :: SLO, VAL
      real(rp), dimension(*), intent(in) :: rofi, V
      real(rp), dimension(NR, 2), intent(inout) :: G
      !
      !.. Local Scalars ..
      integer :: I, K, KP1, natural_k, inner
      real(rp) :: AF1, AF2, AF3, AG1, AG2, AG3, B1, B2, C, DET, DF1, DF2, &
                  DF3, DG1, DG2, DG3, DR, EA, FF, FLLP1, GG, H83, PHI, Q, &
                  R, R1, R2, R3, R83SQ, RPB, U, VB, X, Y, ZZ
      !
      !.. Local Arrays ..
      real(rp), dimension(2, 3) :: D
      !
      !.. Intrinsic Functions ..
      intrinsic EXP, MOD, SQRT
      !
      ! ... Executable Statements ...
      !
      NN = 0
      natural_k = 0
      ZZ = Z + Z
      C = 274.074d0
      FLLP1 = L*(L + 1.)
      R83SQ = 64.d0/9.d0
      R1 = 1.d0/9.d0
      R2 = -5.d0*R1
      R3 = 19.d0*R1
      H83 = -8.d0/3.d0
      EA = EXP(A)
      ! ---- FIRST POINT ------
      RPB = B*EXP(A*K1 - A)
      R = RPB - B
      DR = A*RPB
      PHI = (E + ZZ/R - V(K1))*DR/C
      U = DR*C + PHI
      X = -DR/R
      Y = -FLLP1*X*X/U + PHI
      G(K1, 1) = VAL1
      G(K1, 2) = (SLO1*DR + X*VAL1)/U
      Q = 1.d0/SQRT(EA)
      AG1 = SLO1*DR
      AF1 = X*G(K1, 2) - Y*G(K1, 1)
      K = K1
      DG3 = AG1
      if (K2 /= K1) then
         ! ----- RUNGE-KUTTA FOR NEXT THREE POINTS -----
         do I = 1, 3
            KP1 = K
            K = K - 1
            RPB = RPB*Q
            DR = RPB*A
            R = RPB - B
            GG = G(KP1, 1) - .5d0*AG1
            FF = G(KP1, 2) - .5d0*AF1
            VB = (3.d0*V(KP1) + 6.d0*V(K) - V(K - 1))*.125d0
            PHI = (E + ZZ/R - VB)*DR/C
            U = DR*C + PHI
            X = -DR/R
            Y = -FLLP1*X*X/U + PHI
            AG2 = U*FF - X*GG
            AF2 = X*FF - Y*GG
            GG = G(KP1, 1) - .5d0*AG2
            FF = G(KP1, 2) - .5d0*AF2
            AG3 = U*FF - X*GG
            AF3 = X*FF - Y*GG
            RPB = RPB*Q
            DR = A*RPB
            R = RPB - B
            PHI = (E + ZZ/R - V(K))*DR/C
            U = DR*C + PHI
            X = -DR/R
            Y = -FLLP1*X*X/U + PHI
            GG = G(KP1, 1) - AG3
            FF = G(KP1, 2) - AF3
            G(K, 1) = G(KP1, 1) - (AG1 + 2.d0*(AG2 + AG3) + U*FF - X*GG)/6.d0
            G(K, 2) = G(KP1, 2) - (AF1 + 2.d0*(AF2 + AF3) + X*FF - Y*GG)/6.d0
            if (G(K, 1)*G(KP1, 1) < 0d0) then
               NN = NN + 1
            end if
            AG1 = U*G(K, 2) - X*G(K, 1)
            AF1 = X*G(K, 2) - Y*G(K, 1)
            if (K == K2) goto 1000
            D(1, I) = AG1
            D(2, I) = AF1
         end do
         ! ------ ALL REMAINING POINTS -----
         Q = 1.d0/EA
         DG1 = D(1, 1)
         DG2 = D(1, 2)
         DG3 = D(1, 3)
         DF1 = D(2, 1)
         DF2 = D(2, 2)
         DF3 = D(2, 3)
         do
            KP1 = K
            K = K - 1
            RPB = RPB*Q
            DR = A*RPB
            R = RPB - B
            PHI = (E + ZZ/R - V(K))*DR/C
            U = DR*C + PHI
            X = -DR/R
            Y = -FLLP1*X*X/U + PHI
            DET = R83SQ - X*X + U*Y
            B1 = G(KP1, 1)*H83 + R1*DG1 + R2*DG2 + R3*DG3
            B2 = G(KP1, 2)*H83 + R1*DF1 + R2*DF2 + R3*DF3
            G(K, 1) = (B1*(H83 - X) + B2*U)/DET
            G(K, 2) = (B2*(H83 + X) - B1*Y)/DET
            if (G(K, 1)*G(KP1, 1) < 0.d0) then
               NN = NN + 1
            end if
            DG1 = DG2
            DF1 = DF2
            DG2 = DG3
            DF2 = DF3
            DG3 = U*G(K, 2) - X*G(K, 1)
            DF3 = X*G(K, 2) - Y*G(K, 1)
            if (MOD(K, 2) /= 0) then
               if (natural_k == 0 .and. (K <= K2 .or. G(K, 1)*DG3 >= 0.d0)) natural_k = K
               if (natural_k > 0) then
                  ! Continue exactly one odd interval if the prescribed
                  ! point lies immediately inside the natural maximum.
                  if (natural_k == kfixed + 2 .and. K > kfixed .and. K > K2) cycle
                  exit
               end if
            end if
         end do
      end if
      ! -----------------------
1000  if (kfixed > 0 .and. natural_k /= kfixed) then
         ! Match only at the adjacent odd sample on the same lobe.
         ! The three-step history retains dG/di at K+2 in DG1.
         KC = 0
         if (ABS(natural_k - kfixed) /= 2 .or. K > kfixed) return
         inner = MIN(natural_k, kfixed)
         if (any(G(inner:inner + 1, 1)*G(inner + 1:inner + 2, 1) <= 0.d0)) return
         if (K < kfixed) DG3 = DG1
         K = kfixed
      end if
      KC = K
      VAL = G(KC, 1)
      SLO = DG3/(A*(rofi(KC) + B))
   end subroutine RSQSR2

   subroutine POISS0(Z, A, B, rofi, RHO, NR, VHRMAX, V, RHOVH, VSUM, NSP)
      !  HARTREE POTENTIAL FOR SPHERICAL RHO. VHRMAX=VALUE AT RMAX.
      !  RETURNS VSUM = INTEGRAL OVER THAT POT WHICH IS ZERO AT RMAX.
      !  RHO = ´SPHERICAL CHDEN´ = 4PI*R*R*RHOTRUE. V=VTRUE.
      !
      !.. Implicit Declarations ..
      implicit none
      !
      !.. Formal Arguments ..
      ! NSP is the local radial/XC channel count supplied by ATOMSC.
      integer, intent(in) :: NR, NSP
      real(rp), intent(in) :: A, B, VHRMAX, Z
      real(rp), intent(out) :: VSUM
      real(rp), dimension(NR), intent(inout) :: rofi
      real(rp), dimension(NSP), intent(inout) :: RHOVH
      real(rp), dimension(NR, NSP), intent(in) :: RHO
      real(rp), dimension(NR, NSP), intent(inout) :: V
      !
      !.. Local Scalars ..
      integer :: IR, ISP
      real(rp) :: A2B4, BB, CC, DD, DF, DRDI, EA, F, F2, F3, F4, G, PI, R, &
                  R2, R3, R4, RMAX, RO, RPB, SRDRDI, VHAT0, VNOW, WGT, &
                  X23, X34, Y2, Y3, Y4
      !
      !.. Intrinsic Functions ..
      intrinsic ATAN, EXP, MOD, SQRT
      !
      ! ... Executable Statements ...
      !
      PI = 4.d0*ATAN(1.d0)
      EA = EXP(A)
      RPB = B
      do IR = 1, NR
         rofi(IR) = RPB - B
         RPB = RPB*EA
      end do
      RMAX = rofi(NR)
      ! ----- APPROXIMATE RHO/R**2 BY CC+BB*R+DD*R*R NEAR ZERO ---
      R2 = rofi(2)
      R3 = rofi(3)
      R4 = rofi(4)
      F2 = 0.d0
      F3 = 0.d0
      F4 = 0.d0
      do ISP = 1, NSP
         F2 = F2 + RHO(2, ISP)/R2**2
         F3 = F3 + RHO(3, ISP)/R3**2
         F4 = F4 + RHO(4, ISP)/R4**2
      end do
      X23 = (R3*R3*F2 - R2*R2*F3)/(R3 - R2)
      X34 = (R4*R4*F3 - R3*R3*F4)/(R4 - R3)
      CC = (R2*X34 - R4*X23)/(R3*(R2 - R4))
      BB = ((R2 + R3)*X34 - (R3 + R4)*X23)/(R3*R3*(R4 - R2))
      DD = (F2 - BB*R2 - CC)/R2**2
      ! ------ NUMEROV FOR INHOM SOLUTION --------
      A2B4 = A*A/4.d0
      V(1, 1) = 1.d0
      DF = 0.d0
      do IR = 2, 3
         R = rofi(IR)
         DRDI = A*(R + B)
         SRDRDI = SQRT(DRDI)
         V(IR, 1) = V(1, 1) - R*R*(CC/3.d0 + R*BB/6.d0 + R*R*DD/10.d0)
         G = V(IR, 1)*R/SRDRDI
         F = G*(1.d0 - A2B4/12.d0)
         if (IR == 2) then
            Y2 = -2.d0*F2*R2*DRDI*SRDRDI
         end if
         if (IR == 3) then
            Y3 = -2.d0*F3*R3*DRDI*SRDRDI
         end if
         DF = F - DF
      end do
      IR = 3
      do
         IR = IR + 1
         R = rofi(IR)
         DRDI = A*(R + B)
         SRDRDI = SQRT(DRDI)
         RO = 0.d0
         do ISP = 1, NSP
            RO = RO + RHO(IR, ISP)
         end do
         Y4 = -2.d0*DRDI*SRDRDI*RO/R
         DF = DF + G*A2B4 + (Y4 + 10.d0*Y3 + Y2)/12.d0
         F = F + DF
         G = F/(1.d0 - A2B4/12.d0)
         V(IR, 1) = G*SRDRDI/R
         Y2 = Y3
         Y3 = Y4
         if (IR >= NR) exit
      end do
      ! ------ ADD CONSTANT TO GET V(NR)=VHRMAX -------
      VNOW = V(NR, 1) - 2.d0*Z/RMAX
      do IR = 1, NR
         V(IR, 1) = V(IR, 1) + (VHRMAX - VNOW)
      end do
      do ISP = 1, NSP
         RHOVH(ISP) = 0.d0
      end do
      VSUM = 0.d0
      VHAT0 = 0.d0
      do IR = 2, NR
         R = rofi(IR)
         DRDI = A*(R + B)
         WGT = 2*(MOD(IR + 1, 2) + 1)/3.d0
         if (IR == NR) then
            WGT = 1.d0/3.d0
         end if
         RO = 0.d0
         do ISP = 1, NSP
            RHOVH(ISP) = RHOVH(ISP) + WGT*DRDI*RHO(IR, ISP)*(V(IR, 1) - 2.d0*Z/R)
            RO = RO + RHO(IR, ISP)
         end do
         VHAT0 = VHAT0 + WGT*DRDI*RO*(1.d0/R - 1.d0/RMAX)
         VSUM = VSUM + WGT*DRDI*R*R*(V(IR, 1) - VHRMAX)
      end do
      VSUM = 4.d0*PI*(VSUM - Z*RMAX*RMAX)
      VHAT0 = 2.d0*VHAT0 + 2.d0*Z/RMAX + VHRMAX
      V(1, 1) = VHAT0
      if (NSP /= 1) then
         do IR = 1, NR
            V(IR, 2) = V(IR, 1)
         end do
      end if
   end subroutine POISS0

   subroutine VXC0SP(this, xc_obj, Z, A, B, rofi, RHO, NR, V, RHO0, RHOEPS, RHOMU, n_radial_spin_channels, B_fsm, snapshot)
      !  ADDS XC PART TO SPHERICAL POTENTIAL, MAKES INTEGRALS RHOMU AND RHOEP
      !
      ! use xcdata
      ! use common_asd, only : asd_atom, bxc
      ! use control_mod, only : control_obj
      !.. Implicit Declarations ..
      implicit none
      !
      !.. Formal Arguments ..
      class(self), intent(inout) :: this
      type(xc), intent(in) :: xc_obj
      ! This argument is the number of local radial/XC spin channels, not
      ! control%nsp’s global collinear/noncollinear/SOC mode.
      integer, intent(in) :: NR, n_radial_spin_channels
      real(rp), intent(in) :: A, B
      real(rp) :: Z
      real(rp), dimension(2), intent(inout) :: RHO0
      real(rp), dimension(NR), intent(in) :: rofi
      real(rp), dimension(n_radial_spin_channels), intent(inout) :: RHOEPS, RHOMU
      real(rp), dimension(NR, n_radial_spin_channels), intent(in) :: RHO
      real(rp), dimension(NR, n_radial_spin_channels), intent(inout) :: V
      real(rp), intent(in)  :: B_fsm
      type(radial_ground_state), intent(inout), optional :: snapshot
      !
      !.. Local Scalars ..
      integer :: IR, ISP, IXC
      real(rp) :: DRDI, EXC, EXC1, EXC2, OB4PI, PI, RHO2, RHO3, RHOT1, &
                  RHOT2, RHOTRU, VXC, VXC1, VXC2, WGT, &
                  RHO1, R, RCE
      real(rp), dimension(NR, n_radial_spin_channels) :: RHOP, RHOPP, tRHO
      real(rp), dimension(2) :: RHOD, RHODD
      real(rp), allocatable :: vxc_up_radial(:), vxc_down_radial(:), exc_radial(:)
      logical :: use_libxc_gga, use_legacy_gga
      !.. External Calls ..
      ! external EVXC
      !
      !.. Intrinsic Functions ..
      intrinsic ATAN, MOD
      !
      ! ... Executable Statements ...
      !
      PI = 4.d0*ATAN(1.d0)
      OB4PI = 1.d0/(4.d0*PI)
      IXC = xc_obj%txc
      ! libxc_family is the aggregate route family: any active GGA component
      ! requires the complete radial evaluator, even when an LDA component is
      ! present in the same explicit combination.
      use_libxc_gga = xc_obj%use_libxc .and. xc_obj%libxc_has_gga
      ! Only these historical selectors own the legacy radial GGA machinery.
      ! In particular, a direct/predefined libXC LDA selector must not enter a
      ! legacy IXC>=8 branch merely because its TXC integer is large.
      use_legacy_gga = IXC == 5 .or. IXC == 8 .or. IXC == 9
      !
      ! Constraining field related hacks below
      !
      ! Extrapolate density to core point
      do ISP = 1, n_radial_spin_channels
         RHOEPS(ISP) = 0.d0
         RHOMU(ISP) = 0.d0
         RHO2 = RHO(2, ISP)/rofi(2)**2
         RHO3 = RHO(3, ISP)/rofi(3)**2
         RHO0(ISP) = OB4PI*(RHO2*rofi(3) - RHO3*rofi(2))/(rofi(3) - rofi(2))
      end do
      ! Calculate gradients in case of GGA
      do ISP = 1, n_radial_spin_channels
         tRHO(1, ISP) = RHO0(ISP)
         do IR = 2, NR
            tRHO(IR, 1) = RHO(IR, 1)*OB4PI/rofi(IR)**2
            tRHO(IR, ISP) = RHO(IR, ISP)*OB4PI/rofi(IR)**2
         end do
         if (use_libxc_gga .or. use_legacy_gga) then
            ! radgra returns d(tRHO)/dr; a second call returns d2(tRHO)/dr2.
            ! These are physical radial derivatives, not derivatives with
            ! respect to the logarithmic mesh coordinate.
            call radgra(a, b, NR, rofi, tRHO(1, ISP), RHOP(1, ISP))
            ! Enforce the regular spherical boundary condition before taking
            ! the second derivative, so RHOPP(1) is based on zero slope too.
            RHOP(1, ISP) = 0.d0
            call radgra(a, b, NR, rofi, RHOP(1, ISP), RHOPP(1, ISP))
         else
            RHOP = 0.0d0
            RHOPP = 0.0d0
         end if
      end do

      ! Keep the multiplicative XC arrays until the radial ground state is
      ! captured at the end of this routine.
      allocate (vxc_up_radial(NR), vxc_down_radial(NR))
      if (use_libxc_gga) then
         allocate (exc_radial(NR))
         if (n_radial_spin_channels == 1) then
            call xc_obj%xcpot_libxc_gga_radial(A, B, rofi, 0.5d0*tRHO(:, 1), 0.5d0*tRHO(:, 1), &
                                               0.5d0*RHOP(:, 1), 0.5d0*RHOP(:, 1), &
                                               vxc_up_radial, vxc_down_radial, exc_radial)
         else
            ! The radial helper uses explicit libXC order (up, down); the
            ! historical VXC0SP outputs remain V1=up and V2=down.
            call xc_obj%xcpot_libxc_gga_radial(A, B, rofi, tRHO(:, 1), tRHO(:, 2), &
                                               RHOP(:, 1), RHOP(:, 2), &
                                               vxc_up_radial, vxc_down_radial, exc_radial)
         end if
      end if
      if (n_radial_spin_channels == 1) then
         RHO1 = 0.5d0*tRHO(1, 1)
         RHO2 = RHO1
         if (use_libxc_gga) then
            VXC1 = vxc_up_radial(1)
            VXC2 = vxc_down_radial(1)
            EXC = exc_radial(1)
         else if (use_legacy_gga) then
            ! The VXC0SP RHO1/RHO2 contract is down/up.  radgra already
            ! returned d n/dr and d2 n/dr2; do not transform them again.
            ! At r=0 use zero slope and the regular limit laplacian=3*d2n/dr2.
            call vxc0sp_pbe_origin_derivatives(n_radial_spin_channels, [RHOPP(1, 1), 0.0_rp], RHOD, RHODD)
            if (IXC == 8) then
               R = 0.d0
            else
               ! LAG enhancement is defined by its s->0 limit; use the
               ! first physical radius only as its non-singular coordinate.
               R = rofi(2)
            end if
            call xc_obj%XCPOT_hybrid(RHO2, RHO1, tRHO(1, 1), RHOD, RHODD, R, VXC2, VXC1, EXC)
         else
            ! Preserve the established pointwise LDA path byte-for-byte in
            ! its inputs; the radial derivative machinery is GGA-only.
            R = (rofi(3) - rofi(2))
            call xc_obj%XCPOT_hybrid(RHO2, RHO1, tRHO(1, 1), RHOD, RHODD, R, VXC2, VXC1, EXC)
         end if
         V(1, 1) = V(1, 1) + VXC1
         vxc_up_radial(1) = VXC1
         vxc_down_radial(1) = VXC2
         do IR = 2, NR
            if (use_libxc_gga) then
               VXC1 = vxc_up_radial(IR)
               VXC2 = vxc_down_radial(IR)
               EXC1 = exc_radial(IR)
            else if (use_legacy_gga) then
               RHO1 = 0.5d0*tRHO(IR, 1)
               RHO2 = RHO1
               R = rofi(IR)
               RHOD(1) = 0.5d0*RHOP(IR, 1)
               RHOD(2) = RHOD(1)
               RHODD(1) = 0.5d0*RHOPP(IR, 1)
               RHODD(2) = RHODD(1)
               call xc_obj%XCPOT_hybrid(RHO2, RHO1, tRHO(IR, 1), RHOD, RHODD, R, VXC2, VXC1, EXC1)
            else
               RHO1 = 0.5d0*tRHO(1, 1)
               RHO2 = RHO1
               R = (rofi(3) - rofi(2))
               call xc_obj%XCPOT_hybrid(RHO2, RHO1, RHO(1, 1), RHOD, RHODD, R, VXC2, VXC1, EXC1)
            end if
            V(IR, 1) = V(IR, 1) + VXC1
            vxc_up_radial(IR) = VXC1
            vxc_down_radial(IR) = VXC2
            WGT = 2*(MOD(IR + 1, 2) + 1)/3.d0
            if (IR == 1 .or. IR == NR) then
               WGT = 1.d0/3.d0
            end if
            DRDI = A*(rofi(IR) + B)
            RHOEPS(1) = RHOEPS(1) + WGT*DRDI*RHO(IR, 1)*EXC1
            RHOMU(1) = RHOMU(1) + WGT*DRDI*RHO(IR, 1)*VXC1
         end do
      else
         ! call EVXC(RHO0(1)+RHO0(2), RHO0(1), EXC1, VXC1)
         ! call EVXC(RHO0(1)+RHO0(2), RHO0(2), EXC2, VXC2)
         RHO1 = tRHO(1, 1)
         RHO2 = tRHO(1, 2)
         if (use_libxc_gga) then
            VXC1 = vxc_up_radial(1)
            VXC2 = vxc_down_radial(1)
            EXC1 = exc_radial(1)
         else if (use_legacy_gga) then
            ! The radial derivative producer supplies raw dn/dr and d2n/dr2.
            ! PBEGGA applies laplacian(n)=3*d2n/dr2 at the origin.
            call vxc0sp_pbe_origin_derivatives(n_radial_spin_channels, [RHOPP(1, 1), RHOPP(1, 2)], RHOD, RHODD)
            if (IXC == 8) then
               R = 0.d0
            else
               R = rofi(2)
            end if
            call xc_obj%XCPOT_hybrid(RHO2, RHO1, RHO1 + RHO2, RHOD, RHODD, R, VXC2, VXC1, EXC1)
         else
            ! Preserve the established pointwise LDA path and its origin
            ! endpoint; no radial GGA operation is entered for LDA.
            R = (rofi(3) - rofi(2))
            call xc_obj%XCPOT_hybrid(RHO2, RHO1, RHO(1, 1), RHOD, RHODD, R, VXC2, VXC1, EXC1)
         end if
         !V(1, 1) = V(1, 1) + VXC1
         !V(1, 2) = V(1, 2) + VXC2
         V(1, 1) = V(1, 1) + VXC1 + B_fsm
         V(1, 2) = V(1, 2) + VXC2 - B_fsm
         vxc_up_radial(1) = VXC1
         vxc_down_radial(1) = VXC2
         do IR = 2, NR
            R = rofi(IR)
            RCE = R*R
            RHO3 = tRHO(IR, 1) + tRHO(IR, 2)
            RHO1 = tRHO(IR, 1)
            RHO2 = tRHO(IR, 2)
            if (use_libxc_gga) then
               VXC1 = vxc_up_radial(IR)
               VXC2 = vxc_down_radial(IR)
               EXC1 = exc_radial(IR)
            else if (use_legacy_gga) then
               ! RHOP/RHOPP are already dn/dr and d2n/dr2.  Passing a
               ! further 1/r or 1/r2 transform would differentiate in the
               ! logarithmic coordinate a second time.
               RHOD(2) = RHOP(IR, 1)
               RHOD(1) = RHOP(IR, 2)
               RHODD(2) = RHOPP(IR, 1)
               RHODD(1) = RHOPP(IR, 2)
               call xc_obj%XCPOT_hybrid(RHO2, RHO1, RHO3, RHOD, RHODD, R, VXC2, VXC1, EXC1)
            else
               call xc_obj%XCPOT_hybrid(RHO2, RHO1, RHO3, RHOD, RHODD, R, VXC2, VXC1, EXC1)
            end if
            !
            !RHOT1 = RHO(IR, 1) * (OB4PI/rofi(IR)**2)
            !RHOT2 = RHO(IR, 2) * (OB4PI/rofi(IR)**2)
            !call EVXC(RHOT1+RHOT2, RHOT1, EXC1, VXC1)
            !call EVXC(RHOT1+RHOT2, RHOT2, EXC2, VXC2)
            !V(IR, 1) = V(IR, 1) + VXC1
            !V(IR, 2) = V(IR, 2) + VXC2
            ! Insertion of constraining field for FSM
            V(IR, 1) = V(IR, 1) + VXC1 + B_fsm
            V(IR, 2) = V(IR, 2) + VXC2 - B_fsm
            vxc_up_radial(IR) = VXC1
            vxc_down_radial(IR) = VXC2
            WGT = 2*(MOD(IR + 1, 2) + 1)/3.d0
            if (IR == 1 .or. IR == NR) then
               WGT = 1.d0/3.d0
            end if
            DRDI = A*(rofi(IR) + B)
            RHOEPS(1) = RHOEPS(1) + WGT*DRDI*RHO(IR, 1)*EXC1
            RHOMU(1) = RHOMU(1) + WGT*DRDI*RHO(IR, 1)*(VXC1 + B_fsm)
            !RHOMU(1) = RHOMU(1) + WGT*DRDI*RHO(IR, 1)*VXC1
            RHOEPS(2) = RHOEPS(2) + WGT*DRDI*RHO(IR, 2)*EXC1
            RHOMU(2) = RHOMU(2) + WGT*DRDI*RHO(IR, 2)*(VXC2 - B_fsm)
            !RHOMU(2) = RHOMU(2) + WGT*DRDI*RHO(IR, 2)*VXC2
         end do
      end if
      if (present(snapshot)) then
         if (n_radial_spin_channels /= 2) then
            error stop 'VXC0SP snapshot requires two local radial spin channels'
         end if
         call snapshot%capture(A, B, rofi, RHO, RHO0, vxc_up_radial, vxc_down_radial)
      end if
   end subroutine VXC0SP

   subroutine RACSI(this, atom, ROFI, QSL)
      ! use common_pri
      !
      !.. Implicit Declarations ..
      implicit none
      !
      !.. Formal Arguments ..
      class(self), intent(inout) :: this
      type(symbolic_atom), intent(inout) :: atom
      real(rp), dimension(6), intent(inout) :: QSL
      real(rp), dimension(:), intent(in) :: ROFI
      !real(rp), dimension(500), intent(in) :: ROFI
      !
      !.. Local Scalars ..
      integer :: IDW, II, INUM, INUM1, IR, IR1, ISI, IUP, JM, JP, LMAX, NSP
      real(rp) :: C2, DRDI, FAK2, FAK4, S12, SUM, SUM1, SUM2, WGT
      !
      !.. Local Arrays ..
      real(rp), dimension(:, :), allocatable :: DVDR, DVM, DVP
      real(rp) :: B
      integer :: NR
      !
      !.. Intrinsic Functions ..
      intrinsic MOD
      !
      ! ... Executable Statements ...
      !
      ! open (15, FILE = ″dracsi″)
      NR = size(ROFI)
      B = atom%B()
      LMAX = atom%potential%lmax
      ! RACSI consumes two local spin eigenchannels even when control%nsp=1.
      NSP = RADIAL_XC_SPIN_CHANNELS
      QSL(:) = 0.0_rp
      C2 = 274.074d0**2
      allocate (DVDR(NR, 2), DVM(NR, 2), DVP(NR, 2))
      !     interpolate the derivatives
      do ISI = 1, 2
         do II = 3, NR - 1
            JP = II + 1
            JM = II - 1
            DVP(II, ISI) = ((this%VZT(JP, ISI) - this%VZT(II, ISI))/(ROFI(JP) - ROFI(II)))
            DVM(II, ISI) = ((this%VZT(JM, ISI) - this%VZT(II, ISI))/(ROFI(JM) - ROFI(II)))
            DVDR(II, ISI) = (DVP(II, ISI) + DVM(II, ISI))/2.0d0
         end do
         DVDR(2, ISI) = DVDR(3, ISI)
         DVDR(NR, ISI) = DVDR(NR - 1, ISI)
      end do
      !-- calculates QSRD(IT, 1) and QSRD(IT, 2), prefactors qssi for L.S (SPIN UP)
      !-- calculates QSRD(IT, 4) and QSRD(IT, 5), prefactors qssi for L.S (SPIN DW)
      !---QSRD(IT, 1or4) for p-band and QSRD(IT, 2or5) for d-band-------------------
      do INUM = 2, min(3, LMAX + 1)
         do ISI = 1, NSP
            SUM = 0.0d0
            do IR = 2, NR
               WGT = 2*(MOD(IR + 1, 2) + 1)/3.0d0
               if (IR == 1 .or. IR == NR) then
                  WGT = 1.0d0/3.0d0
               end if
               DRDI = atom%A*(ROFI(IR) + B)
               SUM = SUM + &
                     WGT*DRDI*this%FUN2(IR, INUM, ISI)*2.0d0*DVDR(IR, ISI)/(ROFI(IR)*C2)
               IUP = INUM - 1
               IDW = INUM + 2
            end do
            if (ISI == 1) then
               QSL(IUP) = SUM
            else
               QSL(IDW) = SUM
            end if
         end do
      end do
      !----CALCULATES RACAH COEF QSR(IT, 3)-(spin up) and QSRD(IT, 4)-(spin-down)
      if (LMAX >= 2) then
         do ISI = 1, NSP
            FAK2 = 0.0d0
            FAK4 = 0.0d0
            do INUM = 2, 4, 2
               INUM1 = INUM + 1
               SUM = 0.0d0
               do IR = 2, NR
                  SUM1 = 0.0d0
                  !---------first part of integral
                  do IR1 = 2, IR
                     WGT = 2*(MOD(IR1 + 1, 2) + 1)/3.0d0
                     if (IR1 == 1 .or. IR1 == IR) then
                        WGT = 1.0d0/3.0d0
                     end if
                     DRDI = atom%A*(ROFI(IR1) + B)
                     SUM1 = SUM1 + WGT*DRDI*this%FUN2(IR1, 3, ISI)*(ROFI(IR1)**INUM)/(ROFI(IR)**INUM1)
                  end do
                  !-----------second part of integral
                  SUM2 = 0.0d0
                  do IR1 = IR, NR
                     WGT = 2*(MOD(IR1 + 1, 2) + 1)/3.0d0
                     if (IR1 == IR .or. IR1 == NR) then
                        WGT = 1.0d0/3.0d0
                     end if
                     DRDI = atom%A*(ROFI(IR1) + B)
                     SUM2 = SUM2 + WGT*DRDI*this%FUN2(IR1, 3, ISI)*(ROFI(IR)**INUM)/(ROFI(IR1)**INUM1)
                  end do
                  !-----------------------------------------
                  S12 = SUM1 + SUM2
                  WGT = 2*(MOD(IR + 1, 2) + 1)/3.0d0
                  if (IR == 1 .or. IR == NR) then
                     WGT = 1.0d0/3.0d0
                  end if
                  DRDI = atom%A*(ROFI(IR) + B)
                  SUM = SUM + WGT*DRDI*S12*this%FUN2(IR, 3, ISI)
               end do
               if (INUM == 2) then
                  FAK2 = SUM/49.d0
               else
                  FAK4 = SUM/441.d0
               end if
            end do
            if (ISI == 1) then
               QSL(3) = 2.d0*(FAK2 - 5*FAK4)
            else
               QSL(6) = 2.d0*(FAK2 - 5*FAK4)
            end if
         end do
      end if
      if (.not. this%fix_soc) then
         atom%potential%xi_p(:) = [qsl(1), qsl(4)]
         if (LMAX >= 2) then
            atom%potential%xi_d(:) = [qsl(2), qsl(5)]
            atom%potential%rac(:) = [qsl(3), qsl(6)]
         else
            atom%potential%xi_d(:) = 0.0_rp
            atom%potential%rac(:) = 0.0_rp
         end if
      end if
      ! WRITE(17, 56)FAK2, FAK4
      ! WRITE(17, *)RCH
      !write (15, 10000) QSL(1), QSL(2), QSL(3)
      !write (15, 10000) QSL(4), QSL(5), QSL(6)
      return
      !
      ! ... Format Declarations ...
      !
10000 format(3f13.5)
      !     DO IR=2, 322, 5
      !     WRITE(1, 55)IR, DIF(IR), DIF(IR+1), DIF(IR+2), DIF(IR+3), DIF(IR+4)
      !     END DO
10001 format(i5, 5e13.5)
10002 format(i5, 1pe15.6, 1pe15.6, 1pe15.6, 1pe15.6, 1pe15.6)
10003 format( &
         8x, "  ROFI  ", "       V(R)        ", "     FUN2(S)     ", &
         "    FUN2(P)    ", "    FUN2(D)    ")
10004 format(i5, 2f15.6)
   end subroutine RACSI

   subroutine POTPAR(this, atom, V, ROFI)
      !  MAKES POTENTIAL PARAMETERS FOR POTENTIAL V. BOUNDARY CONDITION
      !  FOR PHI IS PNU=.5-ATAN(DNU)/PI+(PRINC.QUANT.NUMBER).
      !  C=CENTER OF BAND=ENU+OMEGA-, QPAR=1/Q, PPAR=1/SQRT(P),
      !  SRDEL=SQRT(DELTA) BUT WITH PROPER SIGN (THAT OF PHI-).
      !  THIS IS THE SCALAR-RELATIVISTIC VERSION
      !  ++++++ PHDTSR REPLACED BY PHDFSR  9.12.87
      !  ++++++ TOL SET SMALLER BECAUSE OF NUM DIFFERENTIATION 24.3.88
      !
      !.. Implicit Declarations ..
      implicit none
      !
      !.. Formal Arguments ..
      class(self) :: this
      type(symbolic_atom) :: atom
      real(rp), dimension(:), intent(in) :: ROFI
      real(rp), dimension(:, :), intent(in) :: V
      !
      !.. Local Scalars ..
      integer :: I, L, LP1, NN, NRE, LMAX, IR
      logical :: radial_ok
      integer :: match
      real(rp) :: B, DLPHI, DLPHIP, DPHI, DPHIP, E, EB1, EB2, OMEGAM, OMEGAP, P, PHI, PHIP, PHMINS, PHPLUS, PI, Q, SLO, SUMM, TOL, TMC, VAL, RMAX
      !
      !.. Local Arrays ..
      integer, dimension(0:9) :: KONFIG
      real(rp), dimension(0:10) :: DNU
      !
      !.. External Calls ..
      ! external PHDFSR, RSEQSR
      !
      !.. Intrinsic Functions ..
      intrinsic ATAN, EXP, SQRT, TAN
      !
      real(rp), dimension(:, :), allocatable :: G, GP, GPP
      real(rp), dimension(:), allocatable :: sr_gfac
      integer :: NSP, NR
      ! ... Executable Statements ...
      !
      TOL = 1.d-12
      EB1 = -10.d0
      EB2 = 10.d0
      PI = 4.d0*ATAN(1.d0)
      B = atom%B()
      ! Potential parameters are built for the two local radial spin channels;
      ! this is not a query of the global control%nsp mode.
      nsp = RADIAL_XC_SPIN_CHANNELS
      rmax = atom%potential%ws_r
      nr = size(ROFI)
      lmax = atom%potential%lmax
      allocate (G(NR, NSP), GP(NR, NSP), GPP(NR, NSP))
      allocate (sr_gfac(NR))
      if (atom%radial_ground_state%valid) call atom%radial_ground_state%begin_pauli_basis(lmax)
      do I = 1, nsp
         do L = 0, lmax
            if (atom%potential%PNU(L, I) /= atom%potential%PNU(L, I)) then
               call g_logger%fatal('Invalid PNU before POTPAR RSEQSR: atom='//trim(atom%element%symbol)// &
                                   ' lmax='//int2str(LMAX)//' l='//int2str(L)//' spin='//int2str(I)// &
                                   ' PNU=NaN', __FILE__, __LINE__)
            end if
            KONFIG(L) = int(atom%potential%PNU(L, I))
            if (KONFIG(L) < L + 1) then
               call g_logger%fatal('Invalid PNU before POTPAR RSEQSR: atom='//trim(atom%element%symbol)// &
                                   ' lmax='//int2str(LMAX)//' l='//int2str(L)//' spin='//int2str(I)// &
                                   ' PNU='//real2str(atom%potential%PNU(L, I))//' KONFIG='//int2str(KONFIG(L))// &
                                   ' NN='//int2str(KONFIG(L) - L - 1), __FILE__, __LINE__)
            end if
            DNU(L) = TAN(PI*(0.5d0 - atom%potential%PNU(L, I)))
         end do
         !   write (6, 10000) (PNU(L, I), L = 0, LMAX)
         !   write (6, 10001) (DNU(L), L = 0, LMAX)
         !   write (6, 10003)
         do L = 0, LMAX
            LP1 = L + 1
            NN = KONFIG(L) - L - 1
            E = -0.5d0
            VAL = RMAX
            SLO = DNU(L) + 1.d0
            call RSEQSR(EB1, EB2, E, TOL, atom%element%atomic_number, L, NN, VAL, SLO, V(:, I), G, SUMM, atom%A, B, ROFI, NR, NRE, 0, radial_ok, match)
            if (.not. radial_ok) call g_logger%fatal('RSEQSR failed in POTPAR', __FILE__, __LINE__)
            VAL = VAL/SQRT(SUMM)
            SLO = SLO/SQRT(SUMM)
            call PHDFSR(atom%element%atomic_number, L, V(:, I), E, atom%A, B, ROFI, NR, G, VAL, SLO, GP, GPP, PHI, DPHI, PHIP, DPHIP, P, TOL, NN, match)
            sr_gfac = 1.0_rp
            do IR = 2, NR
               if (abs(ROFI(IR)) > tiny(1.0_rp)) then
                  TMC = 274.074_rp - (V(IR, I) - 2.0_rp*atom%element%atomic_number/ROFI(IR) - E)/274.074_rp
                  sr_gfac(IR) = 1.0_rp + real(L*(L + 1), rp)/(TMC*ROFI(IR))**2
               end if
            end do
            if (atom%radial_ground_state%valid) then
               call atom%radial_ground_state%set_basis_channel(L, I, E, G(:, 1), G(:, 2), GP(:, 1), GP(:, 2), sr_gfac)
            end if
        !!write(876, ´(f18.8)´) G(1:NR*2)
            !print ´(a, 6f12.6)´, ´PHI´, PHI, DPHI, PHIP, DPHIP, val
            !print ´(1x, a, 2i5, 3f12.6)´, ´ENU old, new´, L, I, ENU(L, I), E, RMAX
            atom%potential%ENU(L, I) = E
            DLPHI = RMAX*DPHI/PHI
            DLPHIP = RMAX*DPHIP/PHIP
            OMEGAM = -(PHI/PHIP)*(-L - 1 - DLPHI)/(-L - 1 - DLPHIP)
            OMEGAP = -(PHI/PHIP)*(L - DLPHI)/(L - DLPHIP)
            PHPLUS = PHI + OMEGAP*PHIP
            PHMINS = PHI + OMEGAM*PHIP
            atom%potential%C(L, I) = E + OMEGAM
            ! C = C for canonical scaling
            ! omegam= -wk/wkdot
            atom%potential%VL(L, I) = E + OMEGAP
            ! Vl =V for canonical scaling
            atom%potential%SRDEL(L, I) = PHMINS*SQRT(0.5d0*RMAX)
            !if(L==0) SRDEL(L, I)=-1.0d0*SRDEL(L, I)
            !print ´(2x, a, 8f12.6)´, ´potpars:´, E, omegam, rmax*phi*phi, phmins/phplus, 1.0d0/abs(phip), E+OMEGAM, E+omegap
            !print *, ´rmax´, rmax
            !print *, ´1/phmi´, 1.0d0/phmins
            !print *, ´srdel´, SRDEL(L, I)
        !! phmins= phi + omegam*phip = phi - (phi/phip)*(-L-1-DLPHI)/(-L-1-DLPHIP)
        !! phmins= phi + omegam*phip = phi - (phi/phip)*(-L-1-DLPHI)/-L-1-DLPHIP)
        !! wkdot= ((dphidt-l)*gi(l) +    (l+l+1)*gi(l+1))*phidt
            Q = PHMINS/(2*(2*L + 1)*PHPLUS)
            !Q=gamma
            atom%potential%QPAR(L, I) = 1.d0/Q
            atom%potential%PPAR(L, I) = 1.d0/SQRT(P)
            !      write (660, 10002) L, E, VL(L, I), C(L, I), SRDEL(L, I), QPAR(L, I), PPAR(L, I)
         end do
      end do
      deallocate (sr_gfac)
      return
      !
      ! ... Format Declarations ...
      !
      ! 10000 format (/″ POTPAR:  INPUT LOG DERIVATIVES ARE″/″ PNU=″, 6f12.6)
      ! 10001 format (″ DNU=″, 6f12.6)
      ! 10002 format (i3, 4f12.5, 2f12.4)
      ! 10003 format (/″  L″, 7x, ″ENU″, 9x, ″V″, 11x, ″C″, 10x, ″SRDEL″, 8x, ″1/Q″, 9x, ″1/SRP″)
   end subroutine POTPAR

end module self_mod
