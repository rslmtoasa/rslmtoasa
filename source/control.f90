!------------------------------------------------------------------------------
! RS-LMTO-ASA
!------------------------------------------------------------------------------
!
! MODULE: Control
!
!> @author
!> Angela Klautau
!> Ramon Cardias
!> Lucas P. Campagna
!> S. Frota-Pessôa
!> Pascoal R. Peduto
!> Anders Bergman
!> S. B. Legoas
!> H. M. Petrilli
!> Ivan P. Miranda
!
! DESCRIPTION:
!> Module to handle data relative to basic control operations
!------------------------------------------------------------------------------

module control_mod
   use precision_mod, only: rp
   use string_mod, only: sl, fmt, lower
   use namelist_generator_mod, only: namelist_generator
   use logger_mod, only: g_logger
   use basis_mod, only: basis_init, norb
   use math_mod, only: init_math_operators
   use spin_density_mod, only: sd_constrained_spiral, sd_relaxed_reference
   implicit none

   private

   !> Module´s main structure
   type, public :: control
      !> Recursion cutoff LL for d electrons
      !>
      !> Recursion cutoff LL for d electrons
      integer :: lld

      !> Recursion cutoff LL for s-p electrons
      !>
      !> Recursion cutoff LL for s-p electrons
      integer :: llsp

      !> Number of atoms in clust.
      !>
      !> Number of atoms in clust, where all first neighbors of the atoms under consideration will bee included.
      !>
      !> Use \ref nlim \f$= 0\f$ (zero) forbulk and surface.
      integer :: nlim
      integer :: npold
      !> Number of random vectors to be used in the stochastic evaluation of traces for the Chebyshev momennts
      integer :: random_vec_num
      !> Set calculation collinearity and relativistic type.
      !>
      !> This is a global electronic-structure mode, not the number of
      !> spin-density channels passed to an XC kernel.  In particular,
      !> `nsp=1` can still carry two local collinear spin densities in the
      !> atomic/XC path.
      !>
      !> Set calculation collinearity and relativistic type
      !>
      !> Values:
      !>
      !> - \ref nsp \f$= 1\f$: Collinear scalar relativistic
      !> - \ref nsp \f$= 2\f$: Collinear fully relativistic (l.s) OP and noOP
      !> - \ref nsp \f$= 3\f$: Non-collinear scalar relativistic
      !> - \ref nsp \f$= 4\f$: Non-collinear fully relativistic (l.s)-only no OP
      integer :: nsp

      !> Maximum angular momentum quantum number for the orbital basis.
      !>
      !> Determines the block size used throughout the code:
      !>   norb = (lmax+1)**2   (orbitals per spin channel)
      !>   nb   = 2*norb        (full spinor block)
      !>
      !> Values:
      !>
      !> - \ref lmax \f$= 1\f$: sp  basis (norb= 4, nb= 8)
      !> - \ref lmax \f$= 2\f$: spd basis (norb= 9, nb=18)  [default]
      !> - \ref lmax \f$= 3\f$: spdf basis (norb=16, nb=32)
      integer :: lmax

      !> Type of LDOS s, p, d output
      !>
      !> Type of LDOS s, p, d output
      !>
      !> Values:
      !>
      !> - \ref idos \f$= 0\f$: no LDOS output
      !> - \ref idos \f$= 1\f$: LDOS s, p, d only for the first type
      !> - \ref idos \f$= 2\f$: LDOS s, p, d for each type of atom
      integer :: idos

      !integer, dimension(:), allocatable :: ifc ! common_caro

      !> Set spin rotation
      !>
      !> If true, rotates in spin and real space so that local spin axis is along z-axis (beta version, use always false).
      !>
      !> **WARNIG:** Set true only for non-collinear calculations.
      logical :: lrot

      !> Includes orbital moment when calculating local spin axis
      !>
      !> Includes orbital moment when calculating local spin axis.
      !>
      !> **WARNIG:** Set true only for non-collinear calculations
      logical :: incorb

      !> Acceleration of rotation of spins
      !>
      !> Performs acceleration of rotation of spins
      !>
      !> Values:
      !>
      !> - \ref mext \f$= 0\f$: no
      !> - \ref mext \f$= 1\f$: linear extrapolation
      !> - \ref mext \f$= 2\f$: Broyden
      integer :: mext

      ! TODO
      logical :: do_asd

      ! TODO
      integer :: asd_atom

      logical :: do_comom ! common_cnstr

      !> Shift d-band levels.
      !>
      !> Shift d-band levels far up in energy for empty spheres (ES) (Emulates only sp-basis for ES) hoh
      !>
      !> Values:
      !>
      !> - \ref svac \f$= false\f$: Hamiltonian without hoh term
      !> - \ref svac \f$= true\f$: Hamiltonian with hoh term
      logical :: svac ! common_blb6

      !> Set type of calculation.
      !>
      !> Set type of calculation.
      !>
      !> Values:
      !>
      !> - \ref calctype \f$= B\f$: bulk
      !> - \ref calctype \f$= I\f$: impurity
      !> - \ref calctype \f$= S\f$: surface
      !> - \ref calctype \f$= L\f$: layered (two-sided interface/lead geometry, B7.5)
      character :: calctype

      !> Calculate hyperfine field
      !>
      !> Calculate hyperfine field
      !>
      !> Values:
      !>
      !> - \ref hyperfine \f$= F\f$: .false.
      !> - \ref hyperfine \f$= T\f$: .true.
      logical :: hyperfine

      !> Make recursion terminator orbital independent
      !>
      !> Make recursion terminator orbital independent for better symmetry properties
      !> REF: J Inoue and Y Ohta 1987 J. Phys. C: Solid State Phys. 20 1947
      !>
      !> Values:
      !>
      !> - \ref sym_term \f$= false\f$: Orbital-dependent terminator
      !> - \ref sym_term \f$= true\f$: Orbital-independent terminator
      logical :: sym_term

      !> Description.
      !>
      !> Description.
      !>
      !> Allowed values: ´block´, ´chebyshev´
      character(len=9) :: recur
      logical :: cpp_plugin
      logical :: gpu_plugin
      !> Enable l=1 dipole surface electrostatics (B6). Default .false. -> the
      !> Madelung problem stays monopole-only and results are bit-identical.
      logical :: dipole_electrostatics
      !> Linear mixing factor for the B6 dipole moment across SCF steps. The
      !> dipole feeds back into the potential, so it needs damping; default 0.1.
      real(rp) :: dipole_mix
      character(len=16) :: gpu_backend
      !> CUDA stochastic Chebyshev arithmetic precision: 'fp32' or 'fp64'.
      !> The Fortran transport arrays and reconstructed output remain FP64.
      !> BdG (post_processing = 'bdg') always runs its GPU Chebyshev path in fp64.
      character(len=16) :: gpu_precision
      !> Retain the full CUDA stochastic moment download for diagnostics. The
      !> optimized transport route keeps only packed diagonal moments on device.
      logical :: gpu_moment_download
      !> Number of independent random-vector transport traces processed by one
      !> CUDA request. 1 preserves scalar behavior; larger values enable the
      !> KPM-G2 block path. This control is ignored for per_type transport.
      integer :: gpu_stochastic_block
      character(len=16) :: cheb_backend
      !> Inter-site moment route: 'pairs' (four recursions per pair) or 'one_shot' (one recursion per seed site).
      character(len=16) :: intersite_mode
      !> Energy integration of the exchange observables: 'dos' (real-mesh Simpson) or 'moments' (Chebyshev moment space, recur = 'chebyshev').
      character(len=16) :: exchange_integration
      !> Energy integration of the SCF on-site integrals: 'dos' (real-mesh Simpson) or 'moments' (Chebyshev moment space, recur = 'chebyshev').
      character(len=16) :: scf_integration
      !> Onsite multipole route: 'q10' (l=1 dipole from g0, B6) or 'general' (all Q_LM, L <= 2*lmax, from the energy moments; scf_integration = 'moments').
      character(len=16) :: multipole_route
      !> Do the SCF Chebyshev recursion with the one-shot inter-site recursion and keep the neighbour moments (recur = 'chebyshev', scf_integration = 'moments').
      logical :: nonlocal_dm
      !> Highest raw energy moment E^p (p = 0..order) of the non-local density matrix that is computed and written (nonlocal_dm).
      integer :: nonlocal_dm_order
      !> Chebyshev engine for the transport moments: 'legacy' (matrix-free loops), 'fast_sp' or 'gpu'.
      character(len=16) :: transport_backend
      !> CPU transport reconstruction precision. The default preserves the
      !> historical FP32-moment/FP64-reconstruction mixed route.
      character(len=16) :: cpu_reconstruction_precision

      !> Number of recursion levels for the conductivity tensor calculation
      !>
      !> Number of recursion levels for the conductivity tensor calculation
      !>
      !> Default: 200
      integer :: cond_ll

      !> Linear-response input (linear_in) and output (linear_out) operators
      !>
      !> Allowed values: 'charge', 'spin' and 'orbital' (plus accumulation and torque variants for linear_out). Default: 'charge'
      character(len=30) :: linear_in, linear_out
      real(rp) :: projection_bond_tol = 0.0_rp
      character(len=16) :: response_projection = 'seed'

      !> Calculation type of the conductivity tensor
      !> 
      !> Calculation type of the conductivity tensor
      !> 
      !> Allowed values: 'random_vec', 'per_type'
      character(len=13) :: cond_calctype

      !> SCF density policy for the shared rotating-frame density contract
      !> (GBT blueprint WP7). Governs which variables the SCF may mix and what
      !> the radial projection axis means:
      !>
      !>   'constrained_spiral' -- reference directions fixed; charge and the
      !>     longitudinal moment magnitude are mixed; the transverse density is
      !>     reported as a constraint residual/torque.
      !>   'relaxed_reference'  -- the full rotating-frame Cartesian moment is
      !>     mixed and the per-sublattice reference axis follows it, keeping the
      !>     single-q ansatz.
      !>
      !> Default when &control does not set it: 'constrained_spiral' if
      !> &constraints constraints_enable = .true., otherwise 'relaxed_reference'.
      !> An explicit value in &control always wins.
      character(len=30) :: density_policy
      !> Emit one machine-readable per-site record for every SCF iteration.
      !> The trace is intended for the WP12 frame/closure audit and is off by
      !> default because it performs additional file I/O.
      logical :: gbt_scf_diagnostics
      !> If true, load the named elemental starting files even when a local
      !> <element>_out.nml restart is present.  The default preserves the
      !> historical restart preference.
      logical :: fresh_start
      !> If true, the SCF never rewrites the input file; the Fermi energy of each iteration goes to fermi.out.
      logical :: keep_input
      !> If true, two types with the same element symbol (same <symbol>_out.nml) are fatal; otherwise a warning.
      logical :: strict_out_names
      !> Spin-lattice coupling finite-displacement mode: 'none', 'seca' (frozen equilibrium parameters, displaced
      !> structure constants and Madelung shift, no SCF) or 'eca' (impurity SCF of the inclu sites with the displaced
      !> geometry). Reported in report.out with the final status line.
      character(len=8) :: slc_mode
      !> Extend the Chebyshev moments by linear prediction before reconstruction.
      logical :: cheb_lp
      !> Extension factor of the linear prediction: N_ext = cheb_lp_factor*(2*lld+2).
      integer :: cheb_lp_factor
      !> Damping kernel of the Chebyshev reconstruction: 'jackson' (default), 'lorentz' or 'none'.
      character(len=16) :: cheb_kernel
      !> Lorentz kernel parameter lambda: g_n = sinh(lambda*(1-n/N))/sinh(lambda).
      real(rp) :: cheb_kernel_lambda

      integer :: txc ! xcdata
      logical :: blockrec ! common_defs
      ! 0=over orbitals, 1=over atoms
      integer :: partype ! mpi_global_data
      logical :: do_cochg ! common_cnstr
      logical :: asd_jij ! common_asd
      integer :: terminator ! common_asd
      real(rp) :: conca, concb, ruban ! common_asr
      !real(rp), dimension(:, :), allocatable :: mom ! common_cnc
      integer :: nmdir
      character(len=sl) :: fname
      ! Constraints configuration (filled from namelist)
      logical :: constraints_enable
      integer :: constraints_i_cons
      integer :: constraints_code_prefac
      !> Emit the detailed constraint trace and constraint_diagnostics.dat.
      logical :: constraints_diagnostics
      !> RMS angular tolerance used by the SCF convergence gate.
      real(rp) :: constraints_tolerance
      real(rp) :: constraints_lambda
      real(rp), dimension(:, :), allocatable :: constraints_mom_ref
      real(rp), dimension(:, :), allocatable :: constraints_bfield
   contains
      procedure :: build_from_file
      procedure :: restore_to_default
      procedure :: print_state
      procedure :: print_state_formatted
      procedure :: is_noncollinear
      procedure :: has_soc
      procedure :: uses_spinor_representation
      procedure, private :: check_all
      final :: destructor
   end type control

   interface control
      procedure :: constructor
   end interface control

contains

   !> True for the two global non-collinear calculation modes.
   pure logical function is_noncollinear(this)
      class(control), intent(in) :: this
      is_noncollinear = this%nsp == 3 .or. this%nsp == 4
   end function is_noncollinear

   !> True when the global mode includes spin-orbit coupling.
   pure logical function has_soc(this)
      class(control), intent(in) :: this
      has_soc = this%nsp == 2 .or. this%nsp == 4
   end function has_soc

   !> True when the global Hamiltonian uses the spinor representation.
   pure logical function uses_spinor_representation(this)
      class(control), intent(in) :: this
      uses_spinor_representation = this%nsp >= 2 .and. this%nsp <= 4
   end function uses_spinor_representation

   !---------------------------------------------------------------------------
   ! DESCRIPTION:
   !> @brief
   !> Constructor
   !
   !> @param[in] fname Input file with ´control´ namelist
   !> @return type(control)
   !---------------------------------------------------------------------------
   function constructor(fname) result(obj)
      type(control) :: obj
      character(len=*), intent(in) :: fname

      call obj%restore_to_default()
      call obj%build_from_file(fname)
   end function constructor

   !---------------------------------------------------------------------------
   ! DESCRIPTION:
   !> @brief
   !> Destructor
   !---------------------------------------------------------------------------
   subroutine destructor(this)
      type(control) :: this
   end subroutine destructor

   ! Member functions

   !---------------------------------------------------------------------------
   ! DESCRIPTION:
   !> @brief
   !> Read parameters from input file
   !
   !> @param[in] fname Namelist file
   !---------------------------------------------------------------------------
   subroutine build_from_file(this, fname)
      class(control), intent(inout) :: this
      character(len=*), intent(in), optional :: fname

      ! variables associated with the reading processes
      integer :: iostatus, funit
      integer :: iostatus2, funit2
      logical :: density_policy_set
      character(len=sl) :: fname_
      character(len=256) :: iomsg_

      include 'include_codes/namelists/control.f90'
      include 'include_codes/namelists/constraints.f90'

      if (present(fname)) then
         fname_ = fname
         this%fname = fname
      else
         fname_ = this%fname
      end if

      ! Save previous values
      nlim = this%nlim
      npold = this%npold
      nsp = this%nsp
      lmax = this%lmax
      calctype = this%calctype
      hyperfine = this%hyperfine
      dipole_electrostatics = this%dipole_electrostatics
      dipole_mix = this%dipole_mix
      sym_term = this%sym_term
      llsp = this%llsp
      projection_bond_tol = this%projection_bond_tol
      response_projection = this%response_projection
      lld = this%lld
      idos = this%idos
      lrot = this%lrot
      incorb = this%incorb
      mext = this%mext
      svac = this%svac
      txc = this%txc
      blockrec = this%blockrec
      partype = this%partype
      do_asd = this%do_asd
      do_cochg = this%do_cochg
      asd_jij = this%asd_jij
      terminator = this%terminator
      conca = this%conca
      concb = this%concb
      ruban = this%ruban
      do_comom = this%do_comom
      recur = this%recur
      cpp_plugin = this%cpp_plugin
      gpu_plugin = this%gpu_plugin
      gpu_backend = this%gpu_backend
      gpu_precision = this%gpu_precision
      gpu_moment_download = this%gpu_moment_download
      gpu_stochastic_block = this%gpu_stochastic_block
      cheb_backend = this%cheb_backend
      intersite_mode = this%intersite_mode
      exchange_integration = this%exchange_integration
      scf_integration = this%scf_integration
      multipole_route = this%multipole_route
      nonlocal_dm = this%nonlocal_dm
      nonlocal_dm_order = this%nonlocal_dm_order
      transport_backend = this%transport_backend
      cpu_reconstruction_precision = this%cpu_reconstruction_precision
      random_vec_num = this%random_vec_num
      cond_ll = this%cond_ll
      linear_in = this%linear_in
      linear_out = this%linear_out
      cond_calctype = this%cond_calctype
      density_policy = ''   ! blank sentinel: detects whether the input sets it
      gbt_scf_diagnostics = this%gbt_scf_diagnostics
      fresh_start = this%fresh_start
      keep_input = this%keep_input
      strict_out_names = this%strict_out_names
      slc_mode = this%slc_mode
      cheb_lp = this%cheb_lp
      cheb_lp_factor = this%cheb_lp_factor
      cheb_kernel = this%cheb_kernel
      cheb_kernel_lambda = this%cheb_kernel_lambda
      ! Save previous constraints values
      constraints_enable = this%constraints_enable
      constraints_i_cons = this%constraints_i_cons
      constraints_code_prefac = this%constraints_code_prefac
      constraints_diagnostics = this%constraints_diagnostics
      constraints_tolerance = this%constraints_tolerance
      constraints_lambda = this%constraints_lambda
      constraints_mom_ref = huge(1.0_rp)
      constraints_bfield = huge(1.0_rp)

      open (newunit=funit, file=fname_, action='read', iostat=iostatus, status='old')
      if (iostatus /= 0) then
         call g_logger%fatal('file '//fmt('A', fname_)//' not found', __FILE__, __LINE__)
      end if

      read (funit, nml=control, iostat=iostatus)
      if (iostatus /= 0 .and. .not. IS_IOSTAT_END(iostatus)) then
         call g_logger%fatal('Invalid &control namelist; iostatus = '//fmt('I0', iostatus), __FILE__, __LINE__)
      end if
      close (funit)

      ! Setting user values
      this%lmax = lmax
      this%npold = npold
      this%llsp = llsp
      this%lld = lld
      this%idos = idos
      this%lrot = lrot
      this%incorb = incorb
      this%mext = mext
      this%svac = svac
      this%txc = txc
      this%blockrec = blockrec
      this%partype = partype
      this%do_asd = do_asd
      this%do_cochg = do_cochg
      this%asd_jij = asd_jij
      this%terminator = terminator
      this%conca = conca
      this%concb = concb
      this%ruban = ruban
      this%do_comom = do_comom
      this%recur = recur(:len(this%recur))
      this%cpp_plugin = cpp_plugin
      this%gpu_plugin = gpu_plugin
      this%gpu_backend = gpu_backend(:len(this%gpu_backend))
      this%gpu_precision = gpu_precision(:len(this%gpu_precision))
      this%gpu_moment_download = gpu_moment_download
      this%gpu_stochastic_block = gpu_stochastic_block
      this%cheb_backend = cheb_backend(:len(this%cheb_backend))
      this%intersite_mode = intersite_mode(:len(this%intersite_mode))
      this%exchange_integration = exchange_integration(:len(this%exchange_integration))
      this%scf_integration = scf_integration(:len(this%scf_integration))
      this%multipole_route = multipole_route(:len(this%multipole_route))
      this%nonlocal_dm = nonlocal_dm
      this%nonlocal_dm_order = nonlocal_dm_order
      this%transport_backend = transport_backend(:len(this%transport_backend))
      this%cpu_reconstruction_precision = cpu_reconstruction_precision(:len(this%cpu_reconstruction_precision))
      this%random_vec_num = random_vec_num
      this%cond_ll = cond_ll
      this%linear_in = linear_in(:len(this%linear_in))
      if (response_projection /= 'seed' .and. response_projection /= 'local') &
         call g_logger%fatal('response_projection must be seed or local', __FILE__, __LINE__)
      if (.not. (projection_bond_tol >= 0.0_rp .and. projection_bond_tol <= huge(1.0_rp))) &
         call g_logger%fatal('projection_bond_tol must be finite and nonnegative', __FILE__, __LINE__)
      this%projection_bond_tol = projection_bond_tol
      this%response_projection = response_projection
      this%linear_out = linear_out(:len(this%linear_out))
      this%cond_calctype = cond_calctype(:len(this%cond_calctype))
      density_policy_set = len_trim(density_policy) > 0
      if (density_policy_set) this%density_policy = trim(adjustl(density_policy))
      this%gbt_scf_diagnostics = gbt_scf_diagnostics
      this%fresh_start = fresh_start
      this%keep_input = keep_input
      this%strict_out_names = strict_out_names
      this%slc_mode = lower(trim(adjustl(slc_mode)))
      if (this%slc_mode /= 'none' .and. this%slc_mode /= 'seca' .and. this%slc_mode /= 'eca') &
         call g_logger%fatal('&control slc_mode must be ''none'', ''seca'' or ''eca''', __FILE__, __LINE__)
      if (this%slc_mode /= 'none' .and. trim(adjustl(calctype)) /= 'I') &
         call g_logger%fatal('&control slc_mode needs calctype = ''I''', __FILE__, __LINE__)
      this%cheb_lp = cheb_lp
      this%cheb_lp_factor = cheb_lp_factor
      this%cheb_kernel = cheb_kernel(:len(this%cheb_kernel))
      this%cheb_kernel_lambda = cheb_kernel_lambda

      ! Read optional constraints namelist and move values into the control object
      open (newunit=funit2, file=fname_, action='read', iostat=iostatus2, status='old')
      if (iostatus2 == 0) then
         read (funit2, nml=constraints, iostat=iostatus2, iomsg=iomsg_)
         if (iostatus2 /= 0 .and. .not. IS_IOSTAT_END(iostatus2)) then
            call g_logger%fatal('Error while reading constraints namelist: iostat = '//fmt('I0', iostatus2)// &
                                ', iomsg = '//trim(iomsg_), __FILE__, __LINE__)
         else
            this%constraints_enable = constraints_enable
            this%constraints_i_cons = constraints_i_cons
            this%constraints_code_prefac = constraints_code_prefac
            this%constraints_diagnostics = constraints_diagnostics
            this%constraints_tolerance = constraints_tolerance
            this%constraints_lambda = constraints_lambda
            call copy_set_columns(constraints_mom_ref, this%constraints_mom_ref)
            call copy_set_columns(constraints_bfield, this%constraints_bfield)
         end if
         close (funit2)
      end if

      if (.not. density_policy_set .and. this%constraints_enable) then
         this%density_policy = sd_constrained_spiral
         call g_logger%info('density_policy not set and constraints are enabled: using '''// &
                            trim(sd_constrained_spiral)//'''', __FILE__, __LINE__)
      end if

      ! end default

      ! Mandatory statements
      this%hyperfine = hyperfine
      this%dipole_electrostatics = dipole_electrostatics
      this%dipole_mix = dipole_mix
      this%sym_term = sym_term
      this%calctype = calctype(:len(this%calctype))
      this%nsp = nsp
      this%nlim = nlim
      if (this%nsp <= 2) then
         this%nmdir = 1
      else
         this%nmdir = 3
      end if
      ! end reading the control file

      ! Initialise basis dimensions (norb, nb, spin_off) from lmax
      call basis_init(this%lmax)
      ! Initialise spin and orbital angular momentum operator matrices
      call init_math_operators()

      ! check input
      call this%check_all()
   end subroutine build_from_file

   !---------------------------------------------------------------------------
   ! DESCRIPTION:
   !> @brief
   !> Copy the columns of a (3, n) namelist buffer that were set (not left at
   !> huge) into dst, shaped (3, last set column). Unset entries become zero.
   !> When nothing was set, dst keeps its value, or becomes a (1, 1) zero
   !> array, which the self constructor reads as "not provided".
   !---------------------------------------------------------------------------
   subroutine copy_set_columns(buffer, dst)
      real(rp), dimension(:, :), intent(in) :: buffer
      real(rp), dimension(:, :), allocatable, intent(inout) :: dst

      integer :: i, ncols

      ncols = 0
      do i = 1, size(buffer, 2)
         if (any(buffer(:, i) /= huge(1.0_rp))) ncols = i
      end do
      if (ncols == 0) then
         if (.not. allocated(dst)) then
            allocate (dst(1, 1))
            dst = 0.0_rp
         end if
         return
      end if
      if (allocated(dst)) deallocate (dst)
      allocate (dst(3, ncols))
      dst = merge(0.0_rp, buffer(:, :ncols), buffer(:, :ncols) == huge(1.0_rp))
   end subroutine copy_set_columns

   !---------------------------------------------------------------------------
   ! DESCRIPTION:
   !> @brief
   !> Reset all members to default
   !---------------------------------------------------------------------------
   subroutine restore_to_default(this)
      implicit none
      class(control), intent(out) :: this

      this%calctype = ''
      this%lmax = 2
      this%npold = norb
      this%llsp = 16
      this%lld = 16
      this%idos = 0
      this%lrot = .false.
      this%incorb = .false.
      this%mext = 0
      this%svac = .false.
      this%txc = 1
      this%blockrec = .false.
      this%partype = 1
      this%do_asd = .false.
      this%do_cochg = .false.
      this%asd_jij = .false.
      this%terminator = 5
      this%conca = 0.0d0
      this%concb = 0.0d0
      this%ruban = 0.0d0
      this%do_comom = .false.
      this%recur = 'block'
      this%cpp_plugin = .false.
      this%gpu_plugin = .false.
      this%dipole_electrostatics = .false.
      this%dipole_mix = 0.5d0
      this%gpu_backend = 'csr'
      ! Unset: fp32 for the Chebyshev and Lanczos kernels, fp64 for the transport moments.
      this%gpu_precision = ''
      this%gpu_moment_download = .false.
      this%gpu_stochastic_block = 1
      this%cheb_backend = 'fast_dp'
      this%intersite_mode = 'pairs'
      this%exchange_integration = 'dos'
      this%scf_integration = 'dos'
      this%multipole_route = 'q10'
      this%nonlocal_dm = .false.
      this%nonlocal_dm_order = 0
      this%transport_backend = 'legacy'
      this%cpu_reconstruction_precision = 'fp64'
      this%fname = ''
      this%hyperfine = .false.
      this%sym_term = .false.
      this%random_vec_num = 1
      this%cond_ll = 200
      this%linear_in = 'charge'
      this%projection_bond_tol = 0.0_rp
      this%response_projection = 'seed'
      this%linear_out = 'charge'
      this%cond_calctype = 'per_type'
      this%density_policy = 'relaxed_reference'
      this%gbt_scf_diagnostics = .false.
      this%fresh_start = .false.
      this%keep_input = .false.
      this%strict_out_names = .false.
      this%slc_mode = 'none'
      this%cheb_lp = .false.
      this%cheb_lp_factor = 2
      this%cheb_kernel = 'jackson'
      this%cheb_kernel_lambda = 3.0_rp
      ! default constraints settings
      this%constraints_enable = .false.
      this%constraints_i_cons = 0
      this%constraints_code_prefac = 1
      this%constraints_diagnostics = .false.
      this%constraints_tolerance = 1.0e-6_rp
      this%constraints_lambda = 5.0_rp
   end subroutine restore_to_default

   !---------------------------------------------------------------------------
   ! DESCRIPTION:
   !> @brief
   !> Print class members values in namelist format
   !>
   !> Print class members values in namelist format. Either unit or file should be provided. If none of them are provided, then the program will write to standart output.
   !> @param[in] unit File unit used to write namelist
   !> @param[in] file File name used to write namelist
   !---------------------------------------------------------------------------
   subroutine print_state(this, unit, file)
      implicit none
      class(control), intent(in) :: this

      integer, intent(in), optional :: unit
      character(len=*), intent(in), optional :: file
      integer :: newunit

      include 'include_codes/namelists/control.f90'

      projection_bond_tol = this%projection_bond_tol
      response_projection = this%response_projection
      lld = this%lld
      llsp = this%llsp
      nlim = this%nlim
      npold = this%npold
      nsp = this%nsp
      idos = this%idos
      lrot = this%lrot
      incorb = this%incorb
      do_asd = this%do_asd
      mext = this%mext
      svac = this%svac
      calctype = this%calctype
      hyperfine = this%hyperfine
      dipole_electrostatics = this%dipole_electrostatics
      dipole_mix = this%dipole_mix
      sym_term = this%sym_term
      density_policy = this%density_policy
      gbt_scf_diagnostics = this%gbt_scf_diagnostics
      fresh_start = this%fresh_start
      cheb_lp = this%cheb_lp
      cheb_lp_factor = this%cheb_lp_factor
      cheb_kernel = this%cheb_kernel
      cheb_kernel_lambda = this%cheb_kernel_lambda
      txc = this%txc
      blockrec = this%blockrec
      partype = this%partype
      do_cochg = this%do_cochg
      asd_jij = this%asd_jij
      terminator = this%terminator
      conca = this%conca
      concb = this%concb
      ruban = this%ruban
      do_comom = this%do_comom
      cpp_plugin = this%cpp_plugin
      gpu_plugin = this%gpu_plugin
      gpu_backend = this%gpu_backend
      gpu_precision = this%gpu_precision
      gpu_moment_download = this%gpu_moment_download
      gpu_stochastic_block = this%gpu_stochastic_block
      cheb_backend = this%cheb_backend
      intersite_mode = this%intersite_mode
      exchange_integration = this%exchange_integration
      scf_integration = this%scf_integration
      multipole_route = this%multipole_route
      nonlocal_dm = this%nonlocal_dm
      nonlocal_dm_order = this%nonlocal_dm_order
      transport_backend = this%transport_backend
      cpu_reconstruction_precision = this%cpu_reconstruction_precision

      if (present(unit) .and. present(file)) then
         call g_logger%fatal('Argument error: both unit and file are present', __FILE__, __LINE__)
      else if (present(unit)) then
         write (unit, nml=control)
      else if (present(file)) then
         open (newunit=newunit, file=file)
         write (newunit, nml=control)
         close (newunit)
      else
         write (*, nml=control)
      end if
      close (newunit)
   end subroutine print_state

   !---------------------------------------------------------------------------
   ! DESCRIPTION:
   !> @brief
   !> Print class members values in namelist format
   !>
   !> Print class members values in namelist format. Either unit or file should be provided. If none of them are provided, then the program will write to standart output.
   !> @param[in] unit File unit used to write namelist
   !> @param[in] file File name used to write namelist
   !---------------------------------------------------------------------------
   subroutine print_state_formatted(this, unit, file)
      implicit none
      class(control), intent(in) :: this

      integer, intent(in), optional :: unit
      character(len=*), intent(in), optional :: file

      type(namelist_generator) :: nml

      nml = namelist_generator('control')

      call nml%add('lld', this%lld)
      call nml%add('llsp', this%llsp)
      call nml%add('nlim', this%nlim)
      call nml%add('npold', this%npold)
      call nml%add('nsp', this%nsp)
      call nml%add('idos', this%idos)
      call nml%add('lrot', this%lrot)
      call nml%add('incorb', this%incorb)
      call nml%add('do_asd', this%do_asd)
      call nml%add('mext', this%mext)
      call nml%add('svac', this%svac)
      call nml%add('calctype', this%calctype)
      call nml%add('txc', this%txc)
      call nml%add('blockrec', this%blockrec)
      call nml%add('partype', this%partype)
      call nml%add('do_cochg', this%do_cochg)
      call nml%add('asd_jij', this%asd_jij)
      call nml%add('terminator', this%terminator)
      call nml%add('conca', this%conca)
      call nml%add('concb', this%concb)
      call nml%add('hyperfine', this%hyperfine)
      call nml%add('dipole_electrostatics', this%dipole_electrostatics)
      call nml%add('dipole_mix', this%dipole_mix)
      call nml%add('sym_term', this%sym_term)
      call nml%add('cpp_plugin', this%cpp_plugin)
      call nml%add('gpu_plugin', this%gpu_plugin)
      call nml%add('projection_bond_tol', this%projection_bond_tol)
      call nml%add('response_projection', this%response_projection)
      call nml%add('gpu_backend', this%gpu_backend)
      call nml%add('gpu_precision', this%gpu_precision)
      call nml%add('gpu_moment_download', this%gpu_moment_download)
      call nml%add('gpu_stochastic_block', this%gpu_stochastic_block)
      call nml%add('cheb_backend', this%cheb_backend)
      call nml%add('intersite_mode', this%intersite_mode)
      call nml%add('exchange_integration', this%exchange_integration)
      call nml%add('scf_integration', this%scf_integration)
      call nml%add('multipole_route', this%multipole_route)
      call nml%add('nonlocal_dm', this%nonlocal_dm)
      call nml%add('nonlocal_dm_order', this%nonlocal_dm_order)
      call nml%add('transport_backend', this%transport_backend)
      call nml%add('cpu_reconstruction_precision', this%cpu_reconstruction_precision)
      call nml%add('ruban', this%ruban)
      call nml%add('do_comom', this%do_comom)
      call nml%add('density_policy', this%density_policy)
      call nml%add('gbt_scf_diagnostics', this%gbt_scf_diagnostics)
      call nml%add('fresh_start', this%fresh_start)
      call nml%add('cheb_lp', this%cheb_lp)
      call nml%add('cheb_lp_factor', this%cheb_lp_factor)
      call nml%add('cheb_kernel', this%cheb_kernel)
      call nml%add('cheb_kernel_lambda', this%cheb_kernel_lambda)

      if (present(unit) .and. present(file)) then
         call g_logger%fatal('Argument error: both unit and file are present', __FILE__, __LINE__)
      else if (present(unit)) then
         call nml%generate_namelist(unit=unit)
      else if (present(file)) then
         call nml%generate_namelist(file=file)
      else
         call nml%generate_namelist()
      end if
   end subroutine print_state_formatted

   !---------------------------------------------------------------------------
   ! DESCRIPTION:
   !> @brief
   !> Check if object is well fulfilled
   !
   !> @param[in] fname
   !> @return type(calculation)
   !---------------------------------------------------------------------------
   subroutine check_all(this)
      implicit none
      class(control) :: this
      if (this%linear_in == 'spin_torque_onsite') &
         call g_logger%fatal('spin_torque_onsite is an output operator', __FILE__, __LINE__)
      if (this%response_projection == 'local' .or. this%linear_out == 'spin_torque_onsite') then
         if (this%recur /= 'chebyshev') &
            call g_logger%fatal('Stage 1 requires Chebyshev recursion', __FILE__, __LINE__)
         if (this%lmax > 2) &
            call g_logger%fatal('Stage 1 orbital output supports sp and spd bases', __FILE__, __LINE__)
         if (this%nsp < 1 .or. this%nsp > 4) &
            call g_logger%fatal('Stage 1 requires nsp in 1:4', __FILE__, __LINE__)
         if (this%cond_calctype /= 'per_type' .or. this%linear_in /= 'charge') &
            call g_logger%fatal('Stage 1 requires per_type and charge input', __FILE__, __LINE__)
         select case (this%linear_out)
         case ('spin_torque_onsite', 'spin_accumulation', 'orbital_accumulation', &
               'quadrupole_accumulation', 'oap_accumulation', 'octupole_accumulation')
            continue
         case default
            call g_logger%fatal('Local projection requires an onsite observable', __FILE__, __LINE__)
         end select
      end if
      if (this%calctype /= 'B' &
          .and. this%calctype /= 'S' &
          .and. this%calctype /= 'I' &
          .and. this%calctype /= 'L') then
         call g_logger%fatal('lattice%calctype must be one of: ''B'', ''S'', ''I'', ''L''")', __FILE__, __LINE__)
      end if
      if (this%recur /= 'lanczos' &
          .and. this%recur /= 'chebyshev' &
          .and. this%recur /= 'block') then
         call g_logger%fatal('lattice%recur must be one of: ''lanczos'', ''chebyshev'' or ''block''")', __FILE__, __LINE__)
      end if
      if (this%gpu_backend /= 'csr' &
          .and. this%gpu_backend /= 'bsr' &
          .and. this%gpu_backend /= 'fft' &
          .and. this%gpu_backend /= 'conv') then
         call g_logger%fatal('control%gpu_backend must be one of: ''csr'', ''bsr'', ''fft'' or ''conv''.', __FILE__, __LINE__)
      end if
      if (len_trim(this%gpu_precision) > 0 .and. this%gpu_precision /= 'fp32' .and. this%gpu_precision /= 'fp64') then
         call g_logger%fatal('control%gpu_precision must be ''fp32'' or ''fp64''.', __FILE__, __LINE__)
      end if
      if (this%gpu_stochastic_block < 1) then
         call g_logger%fatal('control%gpu_stochastic_block must be >= 1.', __FILE__, __LINE__)
      end if
      if (this%cpu_reconstruction_precision /= 'fp32' .and. &
          this%cpu_reconstruction_precision /= 'fp64') then
         call g_logger%fatal('control%cpu_reconstruction_precision must be ''fp32'' or ''fp64''.', __FILE__, __LINE__)
      end if
      if (this%cheb_backend /= 'fast' &
          .and. this%cheb_backend /= 'fast_dp' &
          .and. this%cheb_backend /= 'batched' &
          .and. this%cheb_backend /= 'mkl_batch' &
          .and. this%cheb_backend /= 'mkl_sparse' &
          .and. this%cheb_backend /= 'legacy') then
         call g_logger%fatal('control%cheb_backend must be one of: ''fast'', ''fast_dp'', ''batched'', ''mkl_batch'', ''mkl_sparse'' or ''legacy''.', __FILE__, __LINE__)
      end if
      if (this%intersite_mode /= 'pairs' .and. this%intersite_mode /= 'one_shot') then
         call g_logger%fatal('control%intersite_mode must be ''pairs'' or ''one_shot''.', __FILE__, __LINE__)
      end if
      if (this%exchange_integration /= 'dos' .and. this%exchange_integration /= 'moments') then
         call g_logger%fatal('control%exchange_integration must be ''dos'' or ''moments''.', __FILE__, __LINE__)
      end if
      if (this%exchange_integration == 'moments' .and. this%recur /= 'chebyshev') then
         call g_logger%fatal('control%exchange_integration = ''moments'' requires recur = ''chebyshev''.', __FILE__, __LINE__)
      end if
      if (this%scf_integration /= 'dos' .and. this%scf_integration /= 'moments') then
         call g_logger%fatal('control%scf_integration must be ''dos'' or ''moments''.', __FILE__, __LINE__)
      end if
      if (this%scf_integration == 'moments' .and. this%recur /= 'chebyshev') then
         call g_logger%fatal('control%scf_integration = ''moments'' requires recur = ''chebyshev''.', __FILE__, __LINE__)
      end if
      if (this%multipole_route /= 'q10' .and. this%multipole_route /= 'general') then
         call g_logger%fatal('control%multipole_route must be ''q10'' or ''general''.', __FILE__, __LINE__)
      end if
      if (this%multipole_route == 'general' .and. this%scf_integration /= 'moments') then
         call g_logger%fatal('control%multipole_route = ''general'' requires scf_integration = ''moments''.', __FILE__, __LINE__)
      end if
      if (this%nonlocal_dm .and. (this%recur /= 'chebyshev' .or. this%scf_integration /= 'moments')) then
         call g_logger%fatal('control%nonlocal_dm requires recur = ''chebyshev'' and scf_integration = ''moments''.', __FILE__, __LINE__)
      end if
      if (this%nonlocal_dm_order < 0 .or. this%nonlocal_dm_order > 2) then
         call g_logger%fatal('control%nonlocal_dm_order must be 0, 1 or 2.', __FILE__, __LINE__)
      end if
      if (this%nonlocal_dm_order > 0 .and. .not. this%nonlocal_dm) then
         call g_logger%fatal('control%nonlocal_dm_order > 0 requires nonlocal_dm = .true.', __FILE__, __LINE__)
      end if
      if (this%cheb_lp .and. this%recur /= 'chebyshev') then
         call g_logger%fatal('control%cheb_lp requires recur = ''chebyshev''.', __FILE__, __LINE__)
      end if
      if (this%cheb_lp_factor < 2) then
         call g_logger%fatal('control%cheb_lp_factor must be >= 2.', __FILE__, __LINE__)
      end if
      if (this%cheb_kernel /= 'jackson' .and. this%cheb_kernel /= 'lorentz' .and. this%cheb_kernel /= 'none') then
         call g_logger%fatal('control%cheb_kernel must be one of: ''jackson'', ''lorentz'' or ''none''.', __FILE__, __LINE__)
      end if
      if (this%cheb_kernel /= 'jackson' .and. this%recur /= 'chebyshev') then
         call g_logger%fatal('control%cheb_kernel /= ''jackson'' requires recur = ''chebyshev''.', __FILE__, __LINE__)
      end if
      if (this%cheb_kernel == 'none' .and. .not. this%cheb_lp) then
         call g_logger%fatal('control%cheb_kernel = ''none'' requires cheb_lp = .true. (a hard cutoff of computed moments rings).', __FILE__, __LINE__)
      end if
      if (this%cheb_kernel == 'lorentz' .and. this%cheb_kernel_lambda <= 0.0_rp) then
         call g_logger%fatal('control%cheb_kernel_lambda must be > 0 for the Lorentz kernel.', __FILE__, __LINE__)
      end if
      if (this%transport_backend /= 'legacy' &
          .and. this%transport_backend /= 'fast_sp' &
          .and. this%transport_backend /= 'gpu') then
         call g_logger%fatal('control%transport_backend must be one of: ''legacy'', ''fast_sp'' or ''gpu''.', __FILE__, __LINE__)
      end if
      if (this%density_policy /= sd_constrained_spiral &
          .and. this%density_policy /= sd_relaxed_reference) then
         call g_logger%fatal('control%density_policy must be one of: '''//trim(sd_constrained_spiral)// &
                             ''' or '''//trim(sd_relaxed_reference)//'''.', __FILE__, __LINE__)
      end if
      if (this%constraints_enable) then
         if (this%constraints_i_cons < 2 .or. this%constraints_i_cons > 5) then
            call g_logger%fatal('control%constraints_i_cons must be 2, 3, 4, or 5 when constraints are enabled.', &
                                __FILE__, __LINE__)
         end if
         if (this%constraints_tolerance <= 0.0_rp) then
            call g_logger%fatal('control%constraints_tolerance must be positive.', __FILE__, __LINE__)
         end if
         if (this%constraints_lambda <= 0.0_rp) then
            call g_logger%fatal('control%constraints_lambda must be positive.', __FILE__, __LINE__)
         end if
      end if
   end subroutine check_all

end module control_mod
