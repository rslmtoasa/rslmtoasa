!------------------------------------------------------------------------------
! RS-LMTO-ASA
!------------------------------------------------------------------------------
!
! MODULE: Charge
!
!> @author
!> Angela Klautau
!> Ramon Cardias
!> Lucas P. Campagna
!> Ivan P. Miranda
!> S. Frota-Pessôa
!> Pascoal R. Peduto
!> Anders Bergman
!> S. B. Legoas
!> H. M. Petrilli
!
! DESCRIPTION:
!> Module to handle system´s potential charge and energy
!------------------------------------------------------------------------------

module charge_mod
   use mpi_mod
   use lattice_mod
   use symbolic_atom_mod, only: symbolic_atom
   use math_mod, only: pi, sqrt_pi, cross_product, ang2au, distance, angle, pos, erodrigues, normalize
   use precision_mod, only: rp
   use namelist_generator_mod, only: namelist_generator
   use logger_mod, only: g_logger
   use string_mod
#ifdef USE_SAFE_ALLOC
   use safe_alloc_mod, only: g_safe_alloc
#endif
   use basis_mod, only: nb, norb, spin_off, lmax_basis
   use region_registry_mod, only: region_registry, region_kind_vacuum, &
                                  region_kind_lead_b
   implicit none

   private

   !> B7.6: signature of the per-iteration hook `interfacepot` invokes after
   !> updating the alignment shifts. Argument-free by design -- the one
   !> implementation closes over everything it needs at installation time, and
   !> keeping the signature empty means `charge` never grows a compile-time
   !> dependency on what the hook actually does.
   abstract interface
      subroutine charge_iteration_hook()
      end subroutine charge_iteration_hook
   end interface

   !> Module´s main structure
   type, public :: charge
      !> Lattice
      class(lattice), pointer :: lattice
      !> Symbolic atom
      class(symbolic_atom), dimension(:), pointer :: symbolic_atom

      !> Bulkmat variables
      real(rp), dimension(:), allocatable :: w
      !> Lattice distortion paramaters for bulkmat. Default is 1 for no distortion
      real(rp) :: gx, gy, gz, gt

      !> Surfmat variables
      !> Wigner Seitz radius per layer considered to receive charge. It has a
      !dimension of nbas=17 as default, but if the layer is big with different
      !elements etc, a higher number has to be considered
      real(rp), dimension(:), allocatable :: wssurf
      !> Monopole contribution to the eletrostatic potential.
      real(rp), dimension(:, :), allocatable :: dss
      !> Dipole contribution to the eletrostatic potential.
      real(rp), dimension(:, :), allocatable :: dsz
      !> High order contributions to the eletrostatic potential.
      real(rp), dimension(:, :), allocatable :: ds3z2, dsx2y2, dsxy, dzz, dz3z2, am, bm, pm
      !> Translational 2d vectors on real space
      real(rp), dimension(:), allocatable :: bsx, bsy, bsz
      !> Translational 2d vectors on reciprocal space
      real(rp), dimension(:), allocatable :: bkx, bky, bkz
      !> Position of atoms in the 3D cell
      real(rp), dimension(:), allocatable :: bssx, bssy, bssz
      !> Translational 2d vectors in reciprocal space
      real(rp), dimension(:), allocatable :: new_x, new_y, new_z
      !> New rotated coordinate system in the reciprocal space (z is perpendicular to plane)
      real(rp), dimension(:), allocatable :: new_kx, new_ky, new_kz
      !> Position of atoms in the 3D cell
      real(rp), dimension(:), allocatable :: qx3, qy3, qz3
      !> NQ basis vectors of the 2D cell
      real(rp), dimension(:), allocatable :: qx, qy, qz
      !> Auxiliar vectors real and reciprocal space
      real(rp), dimension(:), allocatable :: asx, asy, asz, akx, aky, akz, dr, dg
      !> Lattice parameter a, b and c
      real(rp) :: a, b, c
      !> Setup parameters
      real(rp) :: amax, bmax, alamda, rmax, gmax, ar2d
      !> Atomic Wigner-Seitz radius
      real(rp) :: sws
      !> Volume (a.b)
      real(rp) :: vol
      !> Number of atoms in the 3D cell
      integer :: nq3
      !> Numbers for surfmat
      integer :: nr0, numr, numg, numvr, numvg
      !> Charge neutrality
      real(rp), dimension(:), allocatable :: dq
      !> Charge transfer
      real(rp) :: cht, trq
      !> Charge transfer for impurity calculation
      real(rp), dimension(:), allocatable :: bulk_charge
      !> Mix pot
      real(rp) :: vmix
      character(len=32) :: madelung_backend = 'legacy'

      !> Impmat variables
      !> Impurity eletrostatic potential
      real(rp), dimension(:, :), allocatable :: amad
      !> Wigner Seitz radius per atom shell considered to receive charge
      real(rp), dimension(:), allocatable :: wsimp

      !> B7.1: explicit per-site region registry (region id, active/frozen
      !> mask, layer index, z, w, reference type), replacing the `init`/
      !> `iq = init + ibas` offset arithmetic in surfpot as auditable data.
      !> Built from the same buildsurf cluster data surfpot itself reads
      !> (qz, wssurf, nbas, nlay); see build_region_registry.
      type(region_registry) :: regions

      !> B7.3/B7.4: per-region alignment shift V_r (B7 §1.3), a single scalar
      !> per region applied identically to frozen and active sites of that
      !> region. Region A is the gauge anchor (V_A == 0) and only differences
      !> are physical: V_B - V_A is the contact potential. This is a change of
      !> REFERENCE LEVEL, not a relaxation -- frozen sites remain frozen, at a
      !> shifted value. B7.4 owns solving for it; until then it is zero and
      !> interfacepot reduces to the deviation-variable form of surfpot.
      real(rp), dimension(:), allocatable :: region_shift

      !> B7.6: optional per-iteration hook, invoked at the end of
      !> `interfacepot` once `region_shift` has been updated. Its one production
      !> use is regenerating the vacuum region’s frozen parameters at the newly
      !> solved vacuum level (A | vacuum), which is what makes that level
      !> self-consistent instead of a hand-set knob.
      !>
      !> **Why a callback and not a direct call.** The generator needs
      !> `self%potpar`, so `vacuum_lead_mod` depends on `self_mod`, which
      !> depends on `charge_mod`. A direct call from here would close that
      !> cycle; driving it from `self.f90` is impossible for the same reason
      !> (and is fenced besides). An opaque callback set by `calculation.f90`,
      !> which sits above all three, inverts the dependency: `charge` calls
      !> back without knowing what it is calling.
      !>
      !> Null on every path except `buildinterface` with region_b_kind =
      !> ’vacuum’, where `pre_processing_buildinterface` installs it.
      procedure(charge_iteration_hook), pointer, nopass :: on_alignment_updated => null()

      !> B7.4: .true. once the alignment solver has seeded region_shift from
      !> the analytic guess. Subsequent iterations continue the mixed fixed
      !> point rather than re-seeding, which would discard convergence.
      logical :: alignment_started = .false.
      !> B7.4: residual below which the alignment fixed point is considered
      !> converged, and the analytic consistency check (G-B7-2) is performed.
      real(rp) :: alignment_tol = 1.0d-6
      !> B7.4: how far the converged fixed point may disagree with the analytic
      !> contact potential E_F(anchor) - E_F(region) before the run warns that
      !> the absolute-zero bookkeeping is broken (B7 §1.3, G-B7-2). Generous
      !> by design: this is a ″something is structurally wrong″ alarm, not a
      !> precision test.
      real(rp) :: alignment_check_tol = 5.0d-3
      !> B7.4: deviation charge at a frozen anchor-region site above which the
      !> active zone is reported as too thin (B7 §1.3).
      real(rp) :: deep_drift_tol = 1.0d-3
      !> B7.4: which region the Fermi level is pinned to, or empty for the
      !> default free E_F from cluster neutrality (B7 §1.3). Setting it to a
      !> region name reduces the interface path exactly to today’s surface
      !> behaviour, and is the correct setting when reproducing `buildsurf`
      !> results.
      character(len=32) :: fix_fermi_to_region = ''

      !> B7.5: layered/interface (calctype=’L’) region widths, in active
      !> layers, on the A side and the B side of the active zone.
      integer :: nlay_a = 0
      integer :: nlay_b = 0
      !> B7.5: optional per-region source E_F (Ry), feeding
      !> region_descriptor%fermi/%fermi_known for the alignment initial guess
      !> and consistency check (B7 §1.3). Sentinel: not supplied.
      real(rp) :: fermi_a = huge(1.0_rp)
      real(rp) :: fermi_b = huge(1.0_rp)
   contains
      procedure :: build_from_file
      procedure :: restore_to_default
      procedure :: bulkpot
      procedure :: surfpot
      procedure :: bulkmat
      procedure :: surfmat
      procedure :: build_alelay
      procedure :: get_charge_transf
      procedure :: impmad
      procedure :: slc_madelung_shift
      procedure :: imppot
      procedure :: build_region_registry
      procedure :: build_interface_registry
      procedure :: interfacepot
      procedure :: align_regions
      procedure :: deep_drift_diagnostic
      procedure :: fermi_pinned_region
      procedure :: compensation_sites
      procedure :: boundary_nef
      procedure :: overlap_diagnostic
      procedure :: print_state
      procedure :: print_state_full
      procedure :: print_state_formatted
      final :: destructor
   end type charge

   interface charge
      procedure :: constructor
   end interface charge

   interface

      module subroutine set2d(this)
         class(charge) :: this
      end subroutine set2d

      module subroutine latt2d(this)
         class(charge), intent(inout) :: this
      end subroutine latt2d

      module subroutine madl2r(this)
         class(charge), intent(inout) :: this
      end subroutine madl2r

      module subroutine madl2d(this)
         class(charge), intent(inout) :: this
      end subroutine madl2d

      module subroutine build_region_registry(this)
         class(charge), intent(inout) :: this
      end subroutine build_region_registry

      module subroutine build_interface_registry(this)
         class(charge), intent(inout) :: this
      end subroutine build_interface_registry

      module subroutine interfacepot(this)
         class(charge), intent(inout) :: this
      end subroutine interfacepot

      module subroutine align_regions(this, vm, nsite)
         class(charge), intent(inout) :: this
         integer, intent(in) :: nsite
         real(rp), dimension(:), intent(in) :: vm
      end subroutine align_regions

      module subroutine deep_drift_diagnostic(this, tdq, nsite)
         class(charge), intent(inout) :: this
         integer, intent(in) :: nsite
         real(rp), dimension(:), intent(in) :: tdq
      end subroutine deep_drift_diagnostic

      module function fermi_pinned_region(this) result(ireg)
         class(charge), intent(inout) :: this
         integer :: ireg
      end function fermi_pinned_region

      module subroutine compensation_sites(this, ideep_lo, ideep_hi, nef_lo, nef_hi)
         class(charge), intent(inout) :: this
         integer, intent(out) :: ideep_lo, ideep_hi
         real(rp), intent(out) :: nef_lo, nef_hi
      end subroutine compensation_sites

      module function boundary_nef(this, isite) result(nef)
         class(charge), intent(inout) :: this
         integer, intent(in) :: isite
         real(rp) :: nef
      end function boundary_nef

      module subroutine overlap_diagnostic(this, zsite, wsite, nsite)
         class(charge), intent(inout) :: this
         integer, intent(in) :: nsite
         real(rp), dimension(:), intent(in) :: zsite, wsite
      end subroutine overlap_diagnostic

      module subroutine qsort(m, inx, nl)
         integer, intent(in) :: nl
         real(rp), dimension(nl), intent(inout) :: m
         integer, dimension(nl), intent(inout) :: inx
      end subroutine qsort

   end interface

contains

   !---------------------------------------------------------------------------
   ! DESCRIPTION:
   !> @brief
   !> Constructor
   !
   !> @param[in] lattice_obj Pointer to system´s lattice
   !> @return type(calculation)
   !---------------------------------------------------------------------------
   function constructor(lattice_obj) result(obj)
      type(charge) :: obj
      type(lattice), target, intent(in) :: lattice_obj

      obj%lattice => lattice_obj
      obj%symbolic_atom => lattice_obj%symbolic_atoms

      call obj%restore_to_default()
      call obj%build_from_file()
      if (rank == 0) call g_logger%info('madelung_backend = '//trim(obj%madelung_backend), __FILE__, __LINE__)
   end function constructor

   !---------------------------------------------------------------------------
   ! DESCRIPTION:
   !> @brief
   !> Destructor
   !---------------------------------------------------------------------------
   subroutine destructor(this)
      type(charge) :: this
#ifdef USE_SAFE_ALLOC
      if (allocated(this%wsimp)) call g_safe_alloc%deallocate('charge.wsimp', this%wsimp)
      if (allocated(this%wssurf)) call g_safe_alloc%deallocate('charge.wssurf', this%wssurf)
      if (allocated(this%dss)) call g_safe_alloc%deallocate('charge.dss', this%dss)
      if (allocated(this%dsz)) call g_safe_alloc%deallocate('charge.dsz', this%dsz)
      if (allocated(this%ds3z2)) call g_safe_alloc%deallocate('charge.ds3z2', this%ds3z2)
      if (allocated(this%dsx2y2)) call g_safe_alloc%deallocate('charge.dsx2y2', this%dsx2y2)
      if (allocated(this%dsxy)) call g_safe_alloc%deallocate('charge.dsxy', this%dsxy)
      if (allocated(this%dzz)) call g_safe_alloc%deallocate('charge.dzz', this%dzz)
      if (allocated(this%dz3z2)) call g_safe_alloc%deallocate('charge.dz3z2', this%dz3z2)
      if (allocated(this%am)) call g_safe_alloc%deallocate('charge.am', this%am)
      if (allocated(this%bm)) call g_safe_alloc%deallocate('charge.bm', this%bm)
      if (allocated(this%pm)) call g_safe_alloc%deallocate('charge.pm', this%pm)
      if (allocated(this%bsx)) call g_safe_alloc%deallocate('charge.bsx', this%bsx)
      if (allocated(this%bsy)) call g_safe_alloc%deallocate('charge.bsy', this%bsy)
      if (allocated(this%bsz)) call g_safe_alloc%deallocate('charge.bsz', this%bsz)
      if (allocated(this%bkx)) call g_safe_alloc%deallocate('charge.bkx', this%bkx)
      if (allocated(this%bky)) call g_safe_alloc%deallocate('charge.bky', this%bky)
      if (allocated(this%bkz)) call g_safe_alloc%deallocate('charge.bkz', this%bkz)
      if (allocated(this%bssx)) call g_safe_alloc%deallocate('charge.bssx', this%bssx)
      if (allocated(this%bssy)) call g_safe_alloc%deallocate('charge.bssy', this%bssy)
      if (allocated(this%bssz)) call g_safe_alloc%deallocate('charge.bssz', this%bssz)
      if (allocated(this%new_x)) call g_safe_alloc%deallocate('charge.new_x', this%new_x)
      if (allocated(this%new_y)) call g_safe_alloc%deallocate('charge.new_y', this%new_y)
      if (allocated(this%new_z)) call g_safe_alloc%deallocate('charge.new_z', this%new_z)
      if (allocated(this%new_kx)) call g_safe_alloc%deallocate('charge.new_kx', this%new_kx)
      if (allocated(this%new_ky)) call g_safe_alloc%deallocate('charge.new_ky', this%new_ky)
      if (allocated(this%new_kz)) call g_safe_alloc%deallocate('charge.new_kz', this%new_kz)
      if (allocated(this%qx3)) call g_safe_alloc%deallocate('charge.qx3', this%qx3)
      if (allocated(this%qy3)) call g_safe_alloc%deallocate('charge.qy3', this%qy3)
      if (allocated(this%qz3)) call g_safe_alloc%deallocate('charge.qz3', this%qz3)
      if (allocated(this%qx)) call g_safe_alloc%deallocate('charge.qx', this%qx)
      if (allocated(this%qy)) call g_safe_alloc%deallocate('charge.qy', this%qy)
      if (allocated(this%qz)) call g_safe_alloc%deallocate('charge.qz', this%qz)
      if (allocated(this%asx)) call g_safe_alloc%deallocate('charge.asx', this%asx)
      if (allocated(this%asy)) call g_safe_alloc%deallocate('charge.asy', this%asy)
      if (allocated(this%asz)) call g_safe_alloc%deallocate('charge.asz', this%asz)
      if (allocated(this%akx)) call g_safe_alloc%deallocate('charge.akx', this%akx)
      if (allocated(this%aky)) call g_safe_alloc%deallocate('charge.aky', this%aky)
      if (allocated(this%akz)) call g_safe_alloc%deallocate('charge.akz', this%akz)
      if (allocated(this%dr)) call g_safe_alloc%deallocate('charge.dr', this%dr)
      if (allocated(this%dg)) call g_safe_alloc%deallocate('charge.dg', this%dg)
      if (allocated(this%dq)) call g_safe_alloc%deallocate('charge.dq', this%dq)
#else
      if (allocated(this%wsimp)) deallocate (this%wsimp)
      if (allocated(this%wssurf)) deallocate (this%wssurf)
      if (allocated(this%dss)) deallocate (this%dss)
      if (allocated(this%dsz)) deallocate (this%dsz)
      if (allocated(this%ds3z2)) deallocate (this%ds3z2)
      if (allocated(this%dsx2y2)) deallocate (this%dsx2y2)
      if (allocated(this%dsxy)) deallocate (this%dsxy)
      if (allocated(this%dzz)) deallocate (this%dzz)
      if (allocated(this%dz3z2)) deallocate (this%dz3z2)
      if (allocated(this%am)) deallocate (this%am)
      if (allocated(this%bm)) deallocate (this%bm)
      if (allocated(this%pm)) deallocate (this%pm)
      if (allocated(this%bsx)) deallocate (this%bsx)
      if (allocated(this%bsy)) deallocate (this%bsy)
      if (allocated(this%bsz)) deallocate (this%bsz)
      if (allocated(this%bkx)) deallocate (this%bkx)
      if (allocated(this%bky)) deallocate (this%bky)
      if (allocated(this%bkz)) deallocate (this%bkz)
      if (allocated(this%bssx)) deallocate (this%bssx)
      if (allocated(this%bssy)) deallocate (this%bssy)
      if (allocated(this%bssz)) deallocate (this%bssz)
      if (allocated(this%new_x)) deallocate (this%new_x)
      if (allocated(this%new_y)) deallocate (this%new_y)
      if (allocated(this%new_z)) deallocate (this%new_z)
      if (allocated(this%new_kx)) deallocate (this%new_kx)
      if (allocated(this%new_ky)) deallocate (this%new_ky)
      if (allocated(this%new_kz)) deallocate (this%new_kz)
      if (allocated(this%qx3)) deallocate (this%qx3)
      if (allocated(this%qy3)) deallocate (this%qy3)
      if (allocated(this%qz3)) deallocate (this%qz3)
      if (allocated(this%qx)) deallocate (this%qx)
      if (allocated(this%qy)) deallocate (this%qy)
      if (allocated(this%qz)) deallocate (this%qz)
      if (allocated(this%asx)) deallocate (this%asx)
      if (allocated(this%asy)) deallocate (this%asy)
      if (allocated(this%asz)) deallocate (this%asz)
      if (allocated(this%akx)) deallocate (this%akx)
      if (allocated(this%aky)) deallocate (this%aky)
      if (allocated(this%akz)) deallocate (this%akz)
      if (allocated(this%dr)) deallocate (this%dr)
      if (allocated(this%dg)) deallocate (this%dg)
      if (allocated(this%dq)) deallocate (this%dq)
#endif
   end subroutine destructor

   !---------------------------------------------------------------------------
   ! DESCRIPTION:
   !> @brief
   !> Read parameters from input file
   !
   !> @param[in] fname Namelist file
   !---------------------------------------------------------------------------
   subroutine build_from_file(this, fname)
      class(charge), intent(inout) :: this
      character(len=*), intent(in), optional :: fname
      character(len=sl) :: fname_
      ! Local variables
      integer :: iostatus, funit

      include 'include_codes/namelists/charge.f90'
      ! Extend only the reader, preserving legacy full output.
      namelist /charge/ madelung_backend

      if (present(fname)) then
         fname_ = fname
         this%lattice%control%fname = fname
      else
         fname_ = this%lattice%control%fname
      end if

      ! Save previous values
      madelung_backend = this%madelung_backend
      gx = this%gx
      gy = this%gy
      gz = this%gz
      gt = this%gt
      vmix = this%vmix
      fix_fermi_to_region = this%fix_fermi_to_region
      nlay_a = this%nlay_a
      nlay_b = this%nlay_b
      fermi_a = this%fermi_a
      fermi_b = this%fermi_b

      if (.not. allocated(this%wssurf) .or. size(this%wssurf) .ne. this%lattice%nbas) then
#ifdef USE_SAFE_ALLOC
         if (allocated(this%wssurf)) call g_safe_alloc%deallocate('charge.wssurf', this%wssurf)
         call g_safe_alloc%allocate('charge.wssurf', this%wssurf, (/this%lattice%nbas/))
#else
         if (allocated(this%wssurf)) deallocate (this%wssurf)
         allocate (this%wssurf(this%lattice%nbas))
#endif
      end if

      call move_alloc(this%wssurf, wssurf)
      if (.not. allocated(w)) then
         allocate(w(1))
         w = 0.0_rp
      end if
      if (.not. allocated(dss)) then
         allocate(dss(1, 1))
         dss = 0.0_rp
      end if
      if (.not. allocated(dsz)) then
         allocate(dsz(1, 1))
         dsz = 0.0_rp
      end if
      if (.not. allocated(ds3z2)) then
         allocate(ds3z2(1, 1))
         ds3z2 = 0.0_rp
      end if
      if (.not. allocated(dsx2y2)) then
         allocate(dsx2y2(1, 1))
         dsx2y2 = 0.0_rp
      end if
      if (.not. allocated(dsxy)) then
         allocate(dsxy(1, 1))
         dsxy = 0.0_rp
      end if
      if (.not. allocated(dzz)) then
         allocate(dzz(1, 1))
         dzz = 0.0_rp
      end if
      if (.not. allocated(dz3z2)) then
         allocate(dz3z2(1, 1))
         dz3z2 = 0.0_rp
      end if
      if (.not. allocated(am)) then
         allocate(am(1, 1))
         am = 0.0_rp
      end if
      if (.not. allocated(bm)) then
         allocate(bm(1, 1))
         bm = 0.0_rp
      end if
      if (.not. allocated(pm)) then
         allocate(pm(1, 1))
         pm = 0.0_rp
      end if
      if (.not. allocated(bsx)) then
         allocate(bsx(1))
         bsx = 0.0_rp
      end if
      if (.not. allocated(bsy)) then
         allocate(bsy(1))
         bsy = 0.0_rp
      end if
      if (.not. allocated(bsz)) then
         allocate(bsz(1))
         bsz = 0.0_rp
      end if
      if (.not. allocated(bkx)) then
         allocate(bkx(1))
         bkx = 0.0_rp
      end if
      if (.not. allocated(bky)) then
         allocate(bky(1))
         bky = 0.0_rp
      end if
      if (.not. allocated(bkz)) then
         allocate(bkz(1))
         bkz = 0.0_rp
      end if
      if (.not. allocated(qx3)) then
         allocate(qx3(1))
         qx3 = 0.0_rp
      end if
      if (.not. allocated(qy3)) then
         allocate(qy3(1))
         qy3 = 0.0_rp
      end if
      if (.not. allocated(qz3)) then
         allocate(qz3(1))
         qz3 = 0.0_rp
      end if
      if (.not. allocated(qx)) then
         allocate(qx(1))
         qx = 0.0_rp
      end if
      if (.not. allocated(qy)) then
         allocate(qy(1))
         qy = 0.0_rp
      end if
      if (.not. allocated(qz)) then
         allocate(qz(1))
         qz = 0.0_rp
      end if
      if (.not. allocated(asx)) then
         allocate(asx(1))
         asx = 0.0_rp
      end if
      if (.not. allocated(asy)) then
         allocate(asy(1))
         asy = 0.0_rp
      end if
      if (.not. allocated(asz)) then
         allocate(asz(1))
         asz = 0.0_rp
      end if
      if (.not. allocated(akx)) then
         allocate(akx(1))
         akx = 0.0_rp
      end if
      if (.not. allocated(aky)) then
         allocate(aky(1))
         aky = 0.0_rp
      end if
      if (.not. allocated(akz)) then
         allocate(akz(1))
         akz = 0.0_rp
      end if
      if (.not. allocated(dr)) then
         allocate(dr(1))
         dr = 0.0_rp
      end if
      if (.not. allocated(dg)) then
         allocate(dg(1))
         dg = 0.0_rp
      end if
      if (.not. allocated(amad)) then
         allocate(amad(1, 1))
         amad = 0.0_rp
      end if
      if (.not. allocated(wsimp)) then
         allocate(wsimp(1))
         wsimp = 0.0_rp
      end if

      open (newunit=funit, file=fname_, action='read', iostat=iostatus, status='old')
      if (iostatus /= 0) then
         call g_logger%fatal('file '//fmt('A', fname_)//' not found', __FILE__, __LINE__)
      end if

      read (funit, nml=charge, iostat=iostatus)
      if (iostatus /= 0 .and. .not. IS_IOSTAT_END(iostatus)) then
         call g_logger%fatal('Invalid &charge namelist; iostatus = '//fmt('I0', iostatus), __FILE__, __LINE__)
      end if
      close (funit)

      if (size(wssurf) .ne. this%lattice%nbas) then
         deallocate (wssurf)
         allocate (wssurf(this%lattice%nbas))
      end if

      this%gx = gx
      this%gy = gy
      this%gz = gz
      this%gt = gt
      select case (madelung_backend)
      case ('legacy')
      case ('generalized')
         if (this%lattice%control%calctype /= 'B' .or. this%lattice%control%dipole_electrostatics .or. &
             this%lattice%nbulk /= 0 .or. this%lattice%control%multipole_route == 'general' .or. &
             len_trim(fix_fermi_to_region) /= 0) &
            call g_logger%fatal('Generalized Madelung requires free-standing B monopoles without region pinning', __FILE__, __LINE__)
      case default
         call g_logger%fatal('Unknown madelung_backend: '//trim(madelung_backend), __FILE__, __LINE__)
      end select
      this%madelung_backend = madelung_backend
      this%vmix = vmix
      this%fix_fermi_to_region = fix_fermi_to_region
      this%nlay_a = nlay_a
      this%nlay_b = nlay_b
      this%fermi_a = fermi_a
      this%fermi_b = fermi_b
      call move_alloc(wssurf, this%wssurf)
   end subroutine build_from_file

   !---------------------------------------------------------------------------
   ! DESCRIPTION:
   !> @brief
   !> Reset all members to default
   !---------------------------------------------------------------------------
   subroutine restore_to_default(this)
      class(charge), intent(inout) :: this

#ifdef USE_SAFE_ALLOC
      call g_safe_alloc%allocate('charge.wssurf', this%wssurf, this%lattice%nbas)
      call g_safe_alloc%allocate('charge.dq', this%dq, this%lattice%nrec)
      call g_safe_alloc%allocate('charge.bulk_charge', this%bulk_charge, this%lattice%nbulk)
#else
      allocate (this%wssurf(this%lattice%nbas), this%dq(this%lattice%nrec))
      allocate (this%bulk_charge(this%lattice%nbulk))
#endif

      this%dq(:) = 0.0d0
      this%madelung_backend = 'legacy'
      this%vmix = 1.0d0
      ! B7.4: free Fermi level is the default (B7 §1.3).
      this%fix_fermi_to_region = ''
      this%alignment_started = .false.
      ! B7.5: layered/interface defaults; nlay_a/nlay_b must be set by the
      ! &charge namelist for calctype=’L’ -- there is no geometry-derived
      ! fallback the way surfmat’s nlay is (B7 §4 B7.5).
      this%nlay_a = 0
      this%nlay_b = 0
      this%fermi_a = huge(1.0_rp)
      this%fermi_b = huge(1.0_rp)
      ! For surfmat
      this%wssurf(:) = this%lattice%wav*ang2au

      ! For bulkmat
      this%gx = 1.0d0
      this%gy = 1.0d0
      this%gz = 1.0d0
      this%gt = 1.0d0
   end subroutine

   subroutine bulkpot(this)
      class(charge), intent(inout) :: this
      ! Local variables
      integer :: I, IBAS, ICLAS, IM, JBAS, j, i_all, i_stat
      integer :: nmad
      real(rp) :: DIF, VADD, VERR, VMADI
      real(rp), dimension(this%lattice%nrec) :: TDQ, RMAX
      real(rp), dimension(:, :), allocatable :: AMAD
      real(rp), dimension(this%lattice%nrec) :: VMAD0
      integer, parameter :: npot = 5000

      do i = 1, this%lattice%nrec
         rmax(i) = this%symbolic_atom(this%lattice%nbulk + i)%potential%ws_r
      end do
      !write (*, *) ″ NBAS=″, NBAS, ″ NCLAS=″, NCLAS
      !print *, ´ Sum of electrons from recursion: ´, sum(DQ)
      do im = 1, this%lattice%nrec
         VMAD0(IM) = this%symbolic_atom(this%lattice%nbulk + im)%potential%vmad
      end do
      nmad = this%lattice%ntot
      if (this%madelung_backend == 'legacy' .and. nmad > npot) then
         write (*, *) "# DE ATOMOS NA CELA FERE AS DIMENSOES ATRIBUIDAS"
         write (*, *) "             JOB ABORTADO                       "
         write (*, *) "NTOT=", nmad, "DIFF NDIM=", NPOT, "IN MAD"
         !IFAIL = 1
         return
      end if
      DIF = 0.d0
      tdq(:) = 0.0d0
      tdq(:) = this%dq(:)
      if (this%madelung_backend == 'generalized') then
         associate (lat => this%lattice)
            dif = sum(tdq(lat%iz(:nmad)))
            if (lat%pbc .and. any([lat%b1, lat%b2, lat%b3])) then
               if (.not.(abs(dif) <= 2.e-8_rp)) &
                  call g_logger%fatal('Non-neutral periodic Madelung cell, Q='//fmt('es16.8', dif), __FILE__, __LINE__)
               if (rank == 0 .and. abs(dif) > 1.e-11_rp) &
                  call g_logger%warning('Periodic Madelung residual Q='//fmt('es16.8', dif), __FILE__, __LINE__)
            end if
         end associate
      else
         dif = sum(tdq(:))
      end if
      !write (*, *) ″DIF IN MAD PROGRAM = ″, DIF

      if (abs(dif) > 0.5) then
         if (rank == 0) call g_logger%warning('too much charge in the external atom! Careful', __FILE__, __LINE__)
      end if

      ! MADMAT in bulkmat writes an ntot x ntot matrix to mad.mat.
      ! Use the same dimension here; nbas can differ from ntot in reduced cells.
      allocate (AMAD(nmad, nmad), stat=i_stat)
      if (i_stat /= 0) call g_logger%fatal('Cannot allocate bulk Madelung matrix', __FILE__, __LINE__)
      open (15, file="mad.mat", form="unformatted", STATUS="OLD")
      do i = 1, nmad
         read (15) (AMAD(i, j), j=1, nmad)
      end do
      close (15)
      do IBAS = 1, nmad
         VMADI = 0.d0
         do JBAS = 1, nmad
            VMADI = VMADI + 2.d0*AMAD(JBAS, IBAS)*TDQ(this%lattice%iz(JBAS))
         end do
         this%symbolic_atom(this%lattice%nbulk + this%lattice%iz(IBAS))%potential%VMAD = VMADI
      end do
      !write (9, 10001)
      if (rank == 0) call g_logger%info('Excess charge '//fmt('f10.6', dif), __FILE__, __LINE__)
      do ICLAS = 1, this%lattice%nrec
         VADD = 2.d0*TDQ(ICLAS)/RMAX(ICLAS)
         !write (9, 10000) ICLAS, TDQ(ICLAS), VMAD(ICLAS), VMAD(ICLAS)+VADD
         this%symbolic_atom(this%lattice%nbulk + iclas)%potential%VMAD = &
            this%symbolic_atom(this%lattice%nbulk + iclas)%potential%VMAD + VADD
         !   write (42, *) VMAD(ICLAS), VMAD0(ICLAS)
         this%symbolic_atom(this%lattice%nbulk + iclas)%potential%VMAD = &
            this%symbolic_atom(this%lattice%nbulk + iclas)%potential%VMAD*this%VMIX + VMAD0(ICLAS)*(1.0 - this%VMIX)
         VERR = this%symbolic_atom(this%lattice%nbulk + iclas)%potential%VMAD - VMAD0(ICLAS)
         if (rank == 0) call g_logger%info('Class '//fmt('i4', iclas)//' Chg. Transfer= '//fmt('f10.6', this%dq(iclas))//' VMAD= '&
                             &//fmt('f10.6', this%symbolic_atom(this%lattice%nbulk + iclas)%potential%vmad), __FILE__, __LINE__)
      end do
   end subroutine bulkpot

   !---------------------------------------------------------------------------
   ! DESCRIPTION:
   !> @brief
   !> Gets the charge transfer from the bulk calculation
   !---------------------------------------------------------------------------
   subroutine get_charge_transf(this)
      class(charge), intent(inout) :: this
      ! Local variables
      integer :: ia ! Atomic types

      do ia = 1, this%lattice%nbulk
         this%bulk_charge(ia) = sum(this%symbolic_atom(ia)%potential%ql(1, :, 1)) + sum(this%symbolic_atom(ia)%potential%ql(1, :, 2)) - this%symbolic_atom(ia)%element%valence ! occupation - valence
      end do
   end subroutine get_charge_transf

   !---------------------------------------------------------------------------
   ! DESCRIPTION:
   !> @brief
   !> Calculates the local madelung potential for the impurity mode
   !---------------------------------------------------------------------------
   subroutine imppot(this)
      implicit none
      class(charge), intent(inout) :: this
      ! Local variables
      integer :: I, IBAS, ICLAS, IEX, II, INEQ, J, JBAS, JJ, KK, LB, LC, N, NBULK, NRX, NSUM
      real(rp) :: DIF, SS, VERR
      integer, dimension(this%lattice%nbas + 1) :: IBU
      real(rp), dimension(this%lattice%nbas + 1) :: BUC, BUV, CTB, TDQ, VEB
      real(rp), dimension(this%lattice%nbas + 1) :: TOTQ
      real(rp), dimension(this%lattice%nrec + 1) :: VMAD0

      ! Initialization
      ineq = this%lattice%nbas + 1
      iex = this%lattice%nrec + 1
      j = 0
      do ii = 1, this%lattice%nbas
         j = j + 1
      end do
      nrx = j

      ! Initializing charge variables
      do j = iex, ineq
         tdq(j) = 0.0
         ctb(j) = 0.0
      end do
      dif = 0.d0

      ! Calculating charge transfer
      do iclas = 1, this%lattice%nrec
         tdq(iclas) = 0.d0
         tdq(iclas) = this%dq(iclas)
         tdq(iclas) = tdq(iclas) - this%bulk_charge(this%lattice%chargetrf_type(iclas))
         dif = dif + tdq(iclas)
      end do
      nsum = 0
      do j = iex, this%lattice%nbas
         nsum = nsum + 1 ! each atom correspond to only one atom type (replacing the NTIPO of the old code)
      end do
      if (rank == 0) call g_logger%info('nsum is '//fmt('i5', nsum)//' dif is '//fmt('f10.6', dif), __FILE__, __LINE__)
      do j = iex, this%lattice%nbas
         tdq(j) = -dif/nsum
      end do

      if (rank == 0) call g_logger%info('tdq. external atom= '//fmt('f10.6', tdq(iex))//' '//fmt('f10.6', dif), __FILE__, __LINE__)

      if (abs(tdq(iex)) > 0.5) then
         if (rank == 0) call g_logger%warning('too much charge in the external atom! Careful', __FILE__, __LINE__)
      end if

      jj = 0
      do i = 1, this%lattice%nbas
         jj = jj + 1
         totq(jj) = tdq(i)
      end do

      ! Capture the previous iteration’s vmad BEFORE the loop below overwrites
      ! it, mirroring bulkpot (which captures VMAD0 in its own separate loop).
      ! Reading it afterwards made the mixing below a no-op -- it reduced to
      ! x*vmix + x*(1-vmix) == x, with verr identically zero -- so impurity
      ! runs converged unmixed. B7.4’s alignment solver leans on this hook to
      ! damp the capacitor-like soft mode, so it must be live.
      ! This changes neither a matrix element nor a charge-scaling convention:
      ! at the default vmix = 1.0 the result is bit-identical.
      do iclas = 1, this%lattice%nrec
         vmad0(iclas) = this%symbolic_atom(this%lattice%nbulk + iclas)%potential%vmad
      end do

      do jbas = 1, this%lattice%nrec
         ss = 0.0d0
         do n = 1, nrx
            ss = ss + totq(n)*this%amad(jbas, n)
         end do
         this%symbolic_atom(this%lattice%nbulk + jbas)%potential%vmad = ss
         this%symbolic_atom(this%lattice%nbulk + jbas)%potential%vmad = ss + this%symbolic_atom(this%lattice%chargetrf_type(jbas))%potential%vmad
      end do

      do iclas = 1, this%lattice%nrec
         this%symbolic_atom(this%lattice%nbulk + iclas)%potential%vmad = &
         & this%symbolic_atom(this%lattice%nbulk + iclas)%potential%vmad*this%vmix + vmad0(iclas)*(1 - this%vmix)
         verr = this%symbolic_atom(this%lattice%nbulk + iclas)%potential%vmad - vmad0(iclas)
         if (rank == 0) call g_logger%info('Class '//fmt('i4', iclas)//' Chg. Transfer= '//fmt('f10.6', tdq(iclas))//' VMAD= '&
         &//fmt('f10.6', this%symbolic_atom(this%lattice%nbulk + iclas)%potential%vmad), __FILE__, __LINE__)
      end do
   end subroutine imppot

   !---------------------------------------------------------------------------
   ! DESCRIPTION:
   !> @brief
   !> Self-consistent surface Madelung potential from the layer charge
   !> distribution (Skriver-Rosengaard, Phys. Rev. B 43, 9538).
   !>
   !> @details
   !> The electrostatic potential shift felt by layer i is a lattice sum over
   !> the multipole moments of all layers j, coupled through the generalized
   !> 2D Madelung matrices built in madl2d:
   !>
   !>   dV_i = (1/S) * sum_j [ M_ss(i,j) Q0(j)  +  M_sz(i,j) Q10(j) + ... ]
   !>
   !> where
   !>   * MONOPOLE term  M_ss = this%dss, driven by the layer charge transfer
   !>     Q0(j) = tdq(j) = sum over the layer’s atoms of dq (occupation-valence).
   !>     This is the standard ASA surface electrostatics and the only term
   !>     active in the monopole-only (default) mode.
   !>   * DIPOLE term (B6, optional) M_sz = this%dsz, driven by the layer l=1
   !>     (z) dipole moment Q10(j) = tq10(j), aggregated from potential%q10
   !>     (computed in electrostatics_multipole%compute_dipole_moments). It
   !>     corrects the work function / surface dipole of broken-symmetry
   !>     systems and is added ADDITIVELY next to the monopole term, gated on
   !>     control%dipole_electrostatics. In the bulk limit Q10 -> 0 so the
   !>     dipole term vanishes and the result reduces to the monopole potential.
   !>
   !> The potential is referenced to the deep-bulk layer (vbulk) so that the
   !> converged shift dV_i -> 0 in the interior. Higher (l=2) multipole
   !> matrices (ds3z2, dsx2y2, dsxy, dzz, dz3z2) are already built by madl2d
   !> but not consumed here.
   !---------------------------------------------------------------------------
   subroutine surfpot(this)
      class(charge), intent(inout) :: this
      ! Local variables
      integer :: I, IB, IBAS, ICLAS, IEX, INEQ, IQ, J, JQ, NQ, NRLX, i_all, i_stat
      real(rp) :: DIF, SUM1, SUMM, SUMN, VBULK, VM1, VMAD1, VMARD, VMN, wsm, twooverwsm, wsms
      real(rp), dimension(this%lattice%nrec + this%lattice%nbas) :: TDQ, VM, qst
      real(rp), dimension(this%lattice%nrec + this%lattice%nbas) :: TQ10 ! B6: per-layer l=1 dipole moments
      real(rp), dimension(:, :), allocatable :: DSS
      integer, parameter :: npot = 5000
      integer :: init, atomrec, k
      logical :: dipole_on ! B6: dipole electrostatics enabled?

      !this%vmix = 0.6d0
      wsm = this%lattice%wav*ang2au
      wsms = this%sws*this%lattice%alat*ang2au
      init = 6
      ineq = this%lattice%nbas - init
      nrlx = this%lattice%nbas - init
      iex = this%lattice%nlay + 1
      twooverwsm = 2.0d0/wsm

      do j = iex, ineq
         tdq(j) = 0.0d0
      end do

      qst(:) = 0.0d0
      dif = 0.0d0
      atomrec = 0.0d0
      tq10(:) = 0.0d0
      dipole_on = this%lattice%control%dipole_electrostatics
      do iclas = 1, this%lattice%nlay
         tdq(iclas) = 0.0d0
         do k = 1, this%lattice%natoms_layer(iclas)
            atomrec = atomrec + 1
            tdq(iclas) = tdq(iclas) + this%dq(atomrec)
            ! B6: per-layer aggregated l=1 dipole moment, parallel to tdq.
            if (dipole_on) tq10(iclas) = tq10(iclas) + this%symbolic_atom(this%lattice%nbulk + atomrec)%potential%q10
         end do
         qst(iclas) = tdq(iclas)/this%lattice%natoms_layer(iclas)
         dif = tdq(iclas) + dif
      end do
      ! Transfer excess charge to next layer
      tdq(iex) = -dif
      !qst(iex) = -dif/2
      if (rank == 0) call g_logger%info('Excess charge to the next layer is '//fmt('f10.6', tdq(iex)), __FILE__, __LINE__)
      if (abs(tdq(iex)) > 0.5d0) then
         if (rank == 0) call g_logger%warning('Too much charge in the external layer!', __FILE__, __LINE__)
      end if
      ! Calculate the Madelung potential of each layer from the layer charge
      ! distribution: summ = sum_j [ monopole M_ss(i,j) Q0(j) + dipole M_sz(i,j) Q10(j) ].
      do ibas = 1, this%lattice%nlay
         summ = 0.0d0
         do j = 1, nrlx
            iq = init + ibas
            jq = init + j
            ! Monopole contribution (always): dss = M_ss, tdq = layer charge Q0.
            summ = summ + this%dss(iq, jq)*tdq(j) !- twooverwsm*tdq(j) + twooverwsm*qst(j)
            ! Dipole contribution (B6, optional): dsz = M_sz, tq10 = layer l=1
            ! moment Q10. Additive; identically zero when disabled or in bulk.
            if (dipole_on) summ = summ + this%dsz(iq, jq)*tq10(j)
         end do
         vm(ibas) = (summ/wsms) !+ twooverwsm*qst(t)
      end do
      ! Print charge and potentials
      sum1 = 0.0d0
      sumn = 0.0d0
      do j = 1, nrlx
         jq = init + j
         sum1 = sum1 + this%dss(1, jq)*tdq(j)! - twooverwsm*tdq(j) + twooverwsm*qst(j)
         sumn = sumn + this%dss(this%lattice%nbas, jq)*tdq(j) !- twooverwsm*tdq(j) + twooverwsm*qst(j)
         ! B6: dipole contribution to the reference (surface / bulk) potentials.
         if (dipole_on) then
            sum1 = sum1 + this%dsz(1, jq)*tq10(j)
            sumn = sumn + this%dsz(this%lattice%nbas, jq)*tq10(j)
         end if
      end do
      if (rank == 0) call g_logger%info('sum1= '//real2str(sum1)//' sumn= '//real2str(sumn), __FILE__, __LINE__)
      vm1 = (sum1/wsms)
      vmn = (sumn/wsms) !vm(this%lattice%nlay) + twooverwsm*tdq(this%lattice%nlay)!(sumn/wsms)
      vbulk = vmn !+ twooverwsm*qst(this%lattice%nlay)
      vmad1 = vm1 - vbulk
      if (rank == 0) call g_logger%info('vm1= '//real2str(vm1)//' vmn= '//real2str(vmn), __FILE__, __LINE__)

      atomrec = 0
      do ib = 1, this%lattice%nlay
         do k = 1, this%lattice%natoms_layer(ib)
            vmard = 0.0d0
            atomrec = atomrec + 1
            vmard = vm(ib) - vbulk !+ twooverwsm*this%dq(atomrec) !- twooverwsm*tdq(ib)
            this%symbolic_atom(this%lattice%nbulk + atomrec)%potential%vmad = &
            & vmard*this%vmix + this%symbolic_atom(this%lattice%nbulk + atomrec)%potential%vmad*(1 - this%vmix)
         end do
      end do
      ! Report per-class monopole charge transfer, l=1 dipole moment (B6), and
      ! the resulting mixed Madelung shift VMAD (which now carries both the
      ! monopole and, when enabled, the dipole contribution).
      do iclas = 1, this%lattice%nrec
         if (rank == 0) then
            if (dipole_on) then
               call g_logger%info('Class '//fmt('i4', iclas)// &
                  ' Chg. Transfer= '//fmt('f10.6', this%dq(iclas))// &
                  ' Q10= '//fmt('f10.6', this%symbolic_atom(this%lattice%nbulk + iclas)%potential%q10)// &
                  ' VMAD= '//fmt('f10.6', this%symbolic_atom(this%lattice%nbulk + iclas)%potential%vmad), __FILE__, __LINE__)
            else
               call g_logger%info('Class '//fmt('i4', iclas)// &
                  ' Chg. Transfer= '//fmt('f10.6', this%dq(iclas))// &
                  ' VMAD= '//fmt('f10.6', this%symbolic_atom(this%lattice%nbulk + iclas)%potential%vmad), __FILE__, __LINE__)
            end if
         end if
      end do
   end subroutine surfpot


   !---------------------------------------------------------------------------
   ! DESCRIPTION:
   !> @brief
   !> Calculates the matrix elements for the electrostatic potential from
   !> information in ´clust´ and ´self´.
   !---------------------------------------------------------------------------
   subroutine bulkmat(this)
      class(charge), intent(inout) :: this
      real(rp) :: alatbulkmat, tol, alat0, vol, awald0, awald
      real(rp), dimension(3, this%lattice%ndim) :: tau
      real(rp), dimension(3, 3) :: rb, qb
      integer :: nsize, nbmx, nkrmx, nkdmx, j7rlat, j7dlat, j7work, j7amad, lmxst, nkr, nkd
      logical :: isopen
      integer :: i, j
      if (this%madelung_backend == 'generalized') then
         if (rank == 0) call generalized_bulkmat(this)
         call g_parallel_context%barrier()
         return
      end if
      inquire (unit=10, opened=isopen)
      if (isopen) then
         call g_logger%fatal('charge%bulkmat, file ves.out: Unit 10 is already open', __FILE__, __LINE__)
         error stop
      else
         open (unit=10, file='ves.out')
      end if

      inquire (unit=11, opened=isopen)
      if (isopen) then
         call g_logger%fatal('charge%bulkmat, file mad.mat: Unit 11 is already open', __FILE__, __LINE__)
      else
         open (unit=11, file='mad.mat', form='unformatted')
      end if

      ! Defining some parameters. Need to find a way to set them automatically in
      ! the future
      nsize = 4000000
      nbmx = 5500
#ifdef USE_SAFE_ALLOC
      call g_safe_alloc%allocate('charge.w', this%w, nsize)
#else
      allocate (this%w(nsize))
#endif
      call wkinit(this)

      nkrmx = 3000
      nkdmx = 3000
      awald0 = 3
      tol = 1.0d-06
      alat0 = 0.0

      alatbulkmat = this%lattice%alat/0.52917721d0
      call RDISTN(this%lattice%crd, tau, this%lattice%ntot, this%gx, this%gy, this%gz, this%gt)
      call DEFRR(this, J7RLAT, 3*NKRMX)
      call DEFRR(this, J7DLAT, 3*NKDMX)
      call DEFRR(this, J7WORK, MAX0(NKDMX, NKRMX))
      LMXST = 5
      call LATTC(AWALD0, TOL, alatbulkmat, ALAT0, this%lattice%a, this%GX, this%GY, this%GZ, this%GT, RB, QB, LMXST,     &
   &  VOL, AWALD, this%W(J7DLAT), NKD, this%W(J7RLAT), NKR, NKDMX, NKRMX, this%W(J7WORK))
      call RLSE(this, J7WORK)
      call DEFRR(this, J7AMAD, this%lattice%ntot*this%lattice%ntot)
      call MADMAT(this%lattice%ntot, TAU, AWALD, alatbulkmat, VOL,                              &
   &   this%W(J7RLAT), NKR, this%W(J7DLAT), NKD, this%W(J7AMAD))
      close (10)
      close (11)
   end subroutine bulkmat

   !> The electronic cluster may be larger than the physical charge motif.
   !> Preserve the mad.mat record layout and leave the Ry and sphere terms to bulkpot.
   subroutine generalized_bulkmat(this)
      use generalized_madelung_mod, only: generalized_matrix
      class(charge), intent(in) :: this
      real(rp), allocatable :: matrix(:, :), sites(:, :), row(:), reference(:)
      real(rp) :: vectors(3, 3), scale
      integer :: n, nc, i, j, k, first, unit, stat
      logical :: mask(3)
      character(len=100) :: description
      character(len=24), parameter :: gauge(0:3) = [character(len=24) :: &
         'zero at infinity', 'wire log scale L', 'slab symmetric zero mode', 'tin foil, cell mean zero']

      associate (lat => this%lattice)
         n = lat%ntot
         nc = lat%nrec
         mask = lat%pbc .and. [lat%b1, lat%b2, lat%b3]
         if (n < 1 .or. nc < 1 .or. n > lat%kk .or. lat%nbulk /= 0) &
            call g_logger%fatal('Generalized Madelung requires a complete free-standing motif', __FILE__, __LINE__)
         if (any(lat%iz(:n) /= lat%izp(:n)) .or. any(lat%iz(:n) < 1) .or. any(lat%iz(:n) > nc)) &
            call g_logger%fatal('Generalized Madelung requires consistent primitive-site class ordering', __FILE__, __LINE__)
         allocate (matrix(n, n), sites(3, n), row(nc), reference(nc), stat=stat)
         if (stat /= 0) call g_logger%fatal('Cannot allocate generalized Madelung matrix', __FILE__, __LINE__)
         scale = lat%alat/0.52917721_rp
         call rdistn(lat%crd, sites, n, this%gx, this%gy, this%gz, this%gt)
         call rdistn(lat%a, vectors, 3, this%gx, this%gy, this%gz, this%gt)
         write (description, '(a,3l1,a,i1,a,i0)') 'Generalized Madelung mask=', mask, ' d=', count(mask), ' sites=', n
         call g_logger%info(trim(description)//' gauge='//trim(gauge(count(mask)))// &
                            ' exp cutoff=48, periodic |Q| <= 2e-8 e', __FILE__, __LINE__)
         call generalized_matrix(sites*scale, vectors*scale, mask, matrix, stat)
         select case (stat)
         case (2)
            call g_logger%fatal('Invalid or ill-conditioned periodic lattice', __FILE__, __LINE__)
         case (3)
            call g_logger%fatal('Coincident sites in generalized Madelung cell', __FILE__, __LINE__)
         case (4)
            call g_logger%fatal('Wire Ewald quadrature did not converge', __FILE__, __LINE__)
         case (0)
            ! The potential of a repeated class must be unique for every class charge vector.
         case default
            call g_logger%fatal('Invalid generalized Madelung geometry or matrix', __FILE__, __LINE__)
         end select
         do k = 1, nc
            first = findloc(lat%iz(:n), k, dim=1)
            if (first == 0) call g_logger%fatal('Missing class in Madelung motif', __FILE__, __LINE__)
            if (count(lat%iz(:n) == k) == 1) cycle
            do i = first, n
               if (lat%iz(i) /= k) cycle
               row = 0
               do j = 1, n
                  row(lat%iz(j)) = row(lat%iz(j)) + matrix(j, i)
               end do
               if (i == first) reference = row
               if (maxval(abs(reference - row)) > 1.e-10_rp) &
                  call g_logger%fatal('Split electrostatically inequivalent sites into separate classes', __FILE__, __LINE__)
            end do
         end do
      end associate

      open (newunit=unit, file='mad.mat', form='unformatted', status='replace', action='write')
      do i = 1, n
         write (unit) matrix(:, i)
      end do
      close (unit)
   end subroutine generalized_bulkmat


   !---------------------------------------------------------------------------
   ! DESCRIPTION:
   !> @brief
   !> Calculates the matrix elements for the electrostatic potential from
   !> information in ´alelay.dat´ and ´sizelay´
   !---------------------------------------------------------------------------
   subroutine surfmat(this)
      class(charge), intent(inout) :: this
      real(rp), dimension(3, 3) :: bs, bk
      real(rp), dimension(3) :: temp_bsx, temp_bsy, temp_bsz
      integer :: i, j

      if (this%madelung_backend == 'generalized') &
         call g_logger%fatal('Generalized Madelung does not support embedded surfaces', __FILE__, __LINE__)
      ! locally defining translational vectors
      bs(1, 1) = this%bsx(1); bs(2, 1) = this%bsy(1); bs(3, 1) = this%bsz(1)
      bs(1, 2) = this%bsx(2); bs(2, 2) = this%bsy(2); bs(3, 2) = this%bsz(2)
      bs(1, 3) = this%bsx(3); bs(2, 3) = this%bsy(3); bs(3, 3) = this%bsz(3)

      ! find primitive translational vectors
      temp_bsx(:) = bs(1, :)
      temp_bsy(:) = bs(2, :)
      temp_bsz(:) = bs(3, :)
      bk(1, :) = cross_product(temp_bsy, temp_bsz)
      bk(2, :) = cross_product(temp_bsz, temp_bsx)
      bk(3, :) = cross_product(temp_bsx, temp_bsy)

      this%vol = abs(this%bsx(1)*bk(1, 1) + this%bsy(1)*bk(2, 1) + this%bsz(1)*bk(3, 1))

      bk(:, :) = (bk(:, :)/this%vol)*2*pi

#ifdef USE_SAFE_ALLOC
      call g_safe_alloc%allocate('charge.bkx', this%bkx, 3)
      call g_safe_alloc%allocate('charge.bky', this%bky, 3)
      call g_safe_alloc%allocate('charge.bkz', this%bkz, 3)
#else
      allocate (this%bkx(3), this%bky(3), this%bkz(3))
#endif
      this%bkx(1) = bk(1, 1); this%bky(1) = bk(2, 1); this%bkz(1) = bk(3, 1)
      this%bkx(2) = bk(1, 2); this%bky(2) = bk(2, 2); this%bkz(2) = bk(3, 2)
      this%bkx(3) = bk(1, 3); this%bky(3) = bk(2, 3); this%bkz(3) = bk(3, 3)

      ! Atomic Wigner-Seitz radius in units of the lattice spacing
      ! this%lattice%alat
      this%sws = (3.0d0*this%vol/4.0d0/pi/this%nq3)**(1.d0/3.d0)

      ! set up a few parameters
      this%rmax = this%amax/this%alamda
      this%gmax = 2.0d0*this%alamda*this%bmax

      call set2d(this)
      call latt2d(this)
      call madl2r(this)
      call madl2d(this)

      ! Include the on-site term to the dss matrix
      do i = 1, this%lattice%nbas
         this%dss(i, i) = this%dss(i, i) + 2.0d0*(this%sws*this%lattice%alat*ang2au/this%wssurf(i))
      end do

      do i = 1, this%lattice%nbas
         write (120, '(51f10.4)') (this%dss(i, j), j=1, this%lattice%nbas)
      end do
      close (120)

      ! B7.1: build the explicit region registry from the same cluster data
      ! (qz, wssurf, nbas, nlay) surfpot itself consumes, reproducing its
      ! init=6 index map as an auditable instance. surfpot is left untouched
      ! -- it remains the permanent regression oracle -- this is a parallel,
      ! non-invasive artifact validated against it (see dump/build_from_buildsurf
      ! in region_registry_mod).
      call this%build_region_registry()
   end subroutine surfmat


   !---------------------------------------------------------------------------
   ! DESCRIPTION:
   !> @brief
   !> Biulds the primitive vectors which define the surface direction.
   !---------------------------------------------------------------------------
   subroutine build_alelay(this)
      class(charge), intent(inout) :: this
      real(rp), dimension(3) :: v1, v2, x, y, z, atom_rot
      real(rp), dimension(3) :: new_bsx, new_bsy, new_bsz
      real(rp) :: d1, dmin0, dmin2, dmin3, plane_constant
      real(rp) :: amin, amin2
      real(rp) :: zst, zn
      real(rp) :: phi
      real(rp), parameter :: diff = 1.d-4
      real(rp), parameter :: minidiff = 1.d-8
      real(rp), parameter :: minpi = 4*atan(1.0d0) - diff
      integer, dimension(1000) :: bsyat, bsyat2 ! arrays of nearest neighbors
      integer :: i, j, k, at, idx, idx2, unique_atom_count, atom_count, newunit, iostatus
      integer, allocatable :: atoms_in_volume(:), unique_nums(:), unique_atoms(:)

#ifdef USE_SAFE_ALLOC
      call g_safe_alloc%allocate('charge.bsx', this%bsx, 3)
      call g_safe_alloc%allocate('charge.bsy', this%bsy, 3)
      call g_safe_alloc%allocate('charge.bsz', this%bsz, 3)
      call g_safe_alloc%allocate('charge.bssx', this%bssx, 3)
      call g_safe_alloc%allocate('charge.bssy', this%bssy, 3)
      call g_safe_alloc%allocate('charge.bssz', this%bssz, 3)
      call g_safe_alloc%allocate('charge.new_x', this%new_x, 3)
      call g_safe_alloc%allocate('charge.new_y', this%new_y, 3)
      call g_safe_alloc%allocate('charge.new_z', this%new_z, 3)
      call g_safe_alloc%allocate('charge.new_kx', this%new_kx, 3)
      call g_safe_alloc%allocate('charge.new_ky', this%new_ky, 3)
      call g_safe_alloc%allocate('charge.new_kz', this%new_kz, 3)
#else
      allocate (this%bsx(3), this%bsy(3), this%bsz(3))
      allocate (this%bssx(3), this%bssy(3), this%bssz(3))
      allocate (this%new_x(3), this%new_y(3), this%new_z(3))
      allocate (this%new_kx(3), this%new_ky(3), this%new_kz(3))
#endif

      ! Save alelay information in alelay.out
      open (newunit=newunit, file='alelay.out', action='write', iostat=iostatus, status='replace')

      this%a = 1.0d0
      this%b = 1.0d0
      this%c = 1.0d0

      this%amax = 4.0d0
      this%bmax = 4.0d0
      this%alamda = 4.0d0

!   ...... Finds bsx, bsy and bsz for all surfaces ..........

      ! Initial values
      d1 = 1000.d0; dmin0 = d1; dmin2 = d1; dmin3 = d1
      amin = minpi; amin2 = minpi

      ! Finds the central atom
      at = 0
      do i = 1, this%lattice%kk
         do j = 1, 3
            v1(j) = this%lattice%cr(j, i)
            v2(j) = 0.0d0
         end do
         if (distance(v1, v2) .lt. d1) then
            d1 = distance(v1, v2); at = i
         end if
      end do

      ! Finds bsx(:) and bsz(:)
      do i = 1, this%lattice%kk
      if (this%lattice%num(i) == this%lattice%num(at)) then
         do j = 1, 3
            v1(j) = this%lattice%cr(j, i)
            v2(j) = this%lattice%cr(j, at)
         end do
         zn = this%lattice%dx*v1(1) + this%lattice%dy*v1(2) + this%lattice%dz*v1(3)
         zst = this%lattice%dx*v2(1) + this%lattice%dy*v2(2) + this%lattice%dz*v2(3)
         if ((distance(v1, v2) .le. dmin0) .and. (zn .eq. zst) .and. (distance(v1, v2) .gt. diff)) then
            do j = 1, 3
               this%bsx(j) = this%lattice%cr(j, i) - this%lattice%cr(j, at)
            end do
            dmin0 = distance(v1, v2)
         end if
         if ((distance(v1, v2) .gt. dmin0) .and. (zn .eq. zst) .and. (distance(v1, v2) .lt. dmin3) .and. &
   &        (angle(pos(v1, v2), this%bsx) .gt. diff) .and. (angle(pos(v1, v2), this%bsx) .lt. minpi)) then
            dmin3 = distance(v1, v2)
         end if
         if ((distance(v1, v2) .lt. dmin2) .and. (zn .ne. zst) .and. (distance(v1, v2) .gt. diff)) then
            do j = 1, 3
               this%bsz(j) = this%lattice%cr(j, i) - this%lattice%cr(j, at)
            end do
            dmin2 = distance(v1, v2)
         end if
      end if
      end do
      ! Finds bsy(:)

      idx = 1; idx2 = 1
      bsyat(:) = -1; bsyat2(:) = -1

      ! First, try to find if there are nearest neighbors with the same
      ! minimum distance (as bsx), which is ´dmin0´ in the code

      do i = 1, this%lattice%kk
      if (this%lattice%num(i) == this%lattice%num(at)) then
         do j = 1, 3
            v1(j) = this%lattice%cr(j, i)
            v2(j) = this%lattice%cr(j, at)
         end do
         zn = this%lattice%dx*v1(1) + this%lattice%dy*v1(2) + this%lattice%dz*v1(3)
         zst = this%lattice%dx*v2(1) + this%lattice%dy*v2(2) + this%lattice%dz*v2(3)
         if ((zn .eq. zst) .and. (distance(v1, v2) .eq. dmin0) .and. &
   &     (abs(angle(pos(v1, v2), this%bsx)) .gt. diff) .and. (abs(angle(pos(v1, v2), this%bsx)) .lt. minpi)) then
            bsyat(idx) = i
            idx = idx + 1
         else if ((zn .eq. zst) .and. (distance(v1, v2) .eq. dmin3) .and. &
   &     (abs(angle(pos(v1, v2), this%bsx)) .gt. diff) .and. (abs(angle(pos(v1, v2), this%bsx)) .lt. minpi)) then
            bsyat2(idx) = i
            idx2 = idx2 + 1
         end if
      end if
      end do

      ! If atoms with those conditions are found, then find the one with
      ! the lowest angle

      if (bsyat(1) .gt. 0) then
         do j = 1, idx
            if (bsyat(j) .gt. 0) then
               do k = 1, 3
                  v1(k) = this%lattice%cr(k, bsyat(j))
                  v2(k) = this%lattice%cr(k, at)
               end do
               if (abs(angle(pos(v1, v2), this%bsx)) .lt. amin) then
                  do k = 1, 3
                     this%bsy(k) = this%lattice%cr(k, bsyat(j)) - this%lattice%cr(k, at)
                  end do
                  amin = abs(angle(pos(v1, v2), this%bsx))
               end if
            end if
         end do

         ! If not, then the atoms should be in the second minor distance,
         ! which is ´dmin3´ in the code

      else if ((bsyat2(1) .gt. 0) .and. (bsyat(1) .lt. 0)) then
         do j = 1, idx2
            if (bsyat2(j) .gt. 0) then
               do k = 1, 3
                  v1(k) = this%lattice%cr(k, bsyat2(j))
                  v2(k) = this%lattice%cr(k, at)
               end do
               if (abs(angle(pos(v1, v2), this%bsx)) .lt. amin2) then
                  do k = 1, 3
                     this%bsy(k) = this%lattice%cr(k, bsyat2(j)) - this%lattice%cr(k, at)
                  end do
                  amin2 = abs(angle(pos(v1, v2), this%bsx))
               end if
            end if
         end do
      end if

      plane_constant = this%lattice%dx*this%lattice%cr(1, at) + this%lattice%dy*this%lattice%cr(2, at) + this%lattice%dz*this%lattice%cr(3, at)

      write(newunit, '(a)') 'Primitive vectors found in global coordinates'
      write(newunit,'(a,3f10.6)') 'a1:',this%bsx
      write(newunit,'(a,3f10.6)') 'a2:',this%bsy
      write(newunit,'(a,3f10.6)') 'a3:',this%bsz
      write(newunit,*) 
      ! Calculates the 2D primitive unit cell
      ! Check the final atoms within the primitive cell volume
      call this%lattice%check_atoms_in_volume(this%lattice%cr, this%lattice%num, this%lattice%kk, at, this%bsx, this%bsy, this%bsz, plane_constant, atoms_in_volume, atom_count)
          
      ! Ensure the primitive cell volume contains all unique structure types
      call this%lattice%find_unique_struct(this%lattice%num, this%lattice%kk, unique_nums)
          
      ! Identify unique atomic positions within the primitive cell volume
      call this%lattice%identify_unique_atoms(this%lattice%cr, this%lattice%kk, atoms_in_volume, atom_count, this%bsx, this%bsy, this%bsz, unique_atoms, unique_atom_count)

      write(newunit,'(a,i3)') 'Number of atoms in the primitive cell:', unique_atom_count
      write(newunit,*) 
      ! Output the unique atoms within the primitive cell volume
      write(newunit,'(a)') 'Atoms within the primitive cell volume in global coordinates:'
      do i = 1, unique_atom_count
         write(newunit,'(a,i6,a,3f10.6,a,i6)') 'Atom index: ', unique_atoms(i), ' Coordinates: ', &
                  this%lattice%cr(1, unique_atoms(i)) - this%lattice%cr(1, unique_atoms(1)), &
                  this%lattice%cr(2, unique_atoms(i)) - this%lattice%cr(2, unique_atoms(1)), &
                  this%lattice%cr(3, unique_atoms(i)) - this%lattice%cr(3, unique_atoms(1)), &
                  ' Structure: ', this%lattice%num(unique_atoms(i))
      end do
      write(newunit,*)

      ! Properly allocate the primitive cell dimensions
      this%nq3 = unique_atom_count
#ifdef USE_SAFE_ALLOC
      call g_safe_alloc%allocate('charge.qx3', this%qx3, this%nq3)
      call g_safe_alloc%allocate('charge.qy3', this%qy3, this%nq3)
      call g_safe_alloc%allocate('charge.qz3', this%qz3, this%nq3)
#else
      allocate (this%qx3(this%nq3), this%qy3(this%nq3), this%qz3(this%nq3))
#endif

      this%qx3 = 0.0d0; this%qy3 = 0.0d0; this%qz3 = 0.0d0

      ! Setting up the primitive cell atoms before rotation
      do i = 1, this%nq3
           this%qx3(i) = this%lattice%cr(1, unique_atoms(i)) - this%lattice%cr(1, unique_atoms(1))
           this%qy3(i) = this%lattice%cr(2, unique_atoms(i)) - this%lattice%cr(2, unique_atoms(1))
           this%qz3(i) = this%lattice%cr(3, unique_atoms(i)) - this%lattice%cr(3, unique_atoms(1))
      end do

      ! Rotates bsx and bsy to the xy plane if perp axis is diff from [001]
      if ((this%lattice%dx .ne. 0) .or. (this%lattice%dy .ne. 0)) then

         x = [1.0d0, 0.0d0, 0.0d0]
         y = [0.0d0, 1.0d0, 0.0d0]
         z = [0.0d0, 0.0d0, 1.0d0]

         this%new_z(1) = this%lattice%dx; this%new_z(2) = this%lattice%dy; this%new_z(3) = this%lattice%dz
         phi = angle(z, this%new_z)
         this%new_x = normalize(erodrigues(x, cross_product(z, this%new_z), phi))
         this%new_y = normalize(erodrigues(y, cross_product(z, this%new_z), phi))
         this%new_z = normalize(this%new_z)

         new_bsx(1) = dot_product(this%bsx, this%new_x)
         new_bsx(2) = dot_product(this%bsx, this%new_y)
         new_bsx(3) = dot_product(this%bsx, this%new_z)

         this%bsx(1) = dot_product(new_bsx, x)
         this%bsx(2) = dot_product(new_bsx, y)
         this%bsx(3) = dot_product(new_bsx, z)

         new_bsy(1) = dot_product(this%bsy, this%new_x)
         new_bsy(2) = dot_product(this%bsy, this%new_y)
         new_bsy(3) = dot_product(this%bsy, this%new_z)

         this%bsy(1) = dot_product(new_bsy, x)
         this%bsy(2) = dot_product(new_bsy, y)
         this%bsy(3) = dot_product(new_bsy, z)

         new_bsz(1) = dot_product(this%bsz, this%new_x)
         new_bsz(2) = dot_product(this%bsz, this%new_y)
         new_bsz(3) = dot_product(this%bsz, this%new_z)

         this%bsz(1) = dot_product(new_bsz, x)
         this%bsz(2) = dot_product(new_bsz, y)
         this%bsz(3) = dot_product(new_bsz, z)

         do i = 1, this%nq3
           ! Rotate the atom’s coordinates
           atom_rot(1) = dot_product(this%lattice%cr(:, unique_atoms(i)), this%new_x)
           atom_rot(2) = dot_product(this%lattice%cr(:, unique_atoms(i)), this%new_y)
           atom_rot(3) = dot_product(this%lattice%cr(:, unique_atoms(i)), this%new_z)

           ! Set the rotated coordinates back into cr
           this%qx3(i) = dot_product(atom_rot, x)
           this%qy3(i) = dot_product(atom_rot, y)
           this%qz3(i) = dot_product(atom_rot, z)
         end do
         
         ! Shifting the atoms so the 1st atom is the reference atom
         this%qx3(:) = this%qx3(:) - this%qx3(1)
         this%qy3(:) = this%qy3(:) - this%qy3(1)
         this%qz3(:) = this%qz3(:) - this%qz3(1)
      end if

      ! Change to old definitions

      this%bssx(:) = this%bsx(:); this%bssy(:) = this%bsy(:); this%bssz(:) = this%bsz(:)
      this%bsx(1) = this%bssx(1); this%bsx(2) = this%bssy(1); this%bsx(3) = this%bssz(1)
      this%bsy(1) = this%bssx(2); this%bsy(2) = this%bssy(2); this%bsy(3) = this%bssz(2)
      this%bsz(1) = this%bssx(3); this%bsz(2) = this%bssy(3); this%bsz(3) = this%bssz(3)

      ! Printing output after the rotation is done
      write(newunit, '(a)') 'Primitive vectors found in rotated coordinates:'
      write(newunit,'(a,3f10.6)') 'a1:',this%bssx(:)
      write(newunit,'(a,3f10.6)') 'a2:',this%bssy(:)
      write(newunit,'(a,3f10.6)') 'a3:',this%bssz(:)
      write(newunit,*)

      write(newunit,'(a)') 'Atoms within the primitive cell volume in rotated coordinates:'
      do i = 1, this%nq3
         write(newunit,'(a,i6,a,3f10.6,a,i6)') 'Atom index: ', unique_atoms(i), & 
                                               ' Coordinates: ', this%qx3(i), this%qy3(i), this%qz3(i), &
                                               ' Structure: ', this%lattice%num(unique_atoms(i))
      end do

      close(newunit) 
   end subroutine build_alelay

   !---------------------------------------------------------------------------
   ! DESCRIPTION:
   !> @brief
   !> Calculates the matrix elements for the electrostatic potential from
   !> information in ´clust´, ´size´ and ´self´.
   !>
   !> @warning DO NOT USE THIS ROUTINE AS THE TEMPLATE FOR `interfacemat`.
   !>          USE `surfmat` INSTEAD. (B7.0 / G-B7-1 finding.)
   !>
   !> `impmad` and `surfmat` build their matrices in two DIFFERENT unit
   !> conventions. Each is self-consistent with its own contraction, so
   !> neither is wrong in place -- but they are off from each other by
   !> exactly one factor of S, and mixing them silently produces a plausible
   !> wrong answer:
   !>
   !>   impmad  (here)   : absolute units. Off-diagonal `2*dd` = 2/r, on-site
   !>                      `2/wsimp(ii)` = 2/w, both in 1/bohr. `imppot`
   !>                      contracts this%amad BARE -- there is no /wsms at
   !>                      the call site -- landing directly in Rydberg.
   !>   surfmat          : the kernel’s 1/S convention. On-site term is
   !>                      `2*(sws*alat*ang2au/wssurf(i))` = 2*(S/w_i), which
   !>                      is DIMENSIONLESS and equals exactly 2 for uniform w.
   !>                      `surfpot` restores Rydberg by dividing by wsms.
   !>
   !> For fccCu001 (S = 2.6690 bohr, uniform w): impmad gives 2/w = 0.749346,
   !> surfmat gives 2*(S/w) = 2.000000 -- a ratio of exactly S.
   !>
   !> Two further reasons to prefer `surfmat` for interface work:
   !>   * `impmad` sets `wsimp(:) = lattice%wav`, a single system-wide average
   !>     (″Set as if all the atoms have the same WS radius. Can be improved
   !>     later.″), whereas `surfmat`’s `wssurf` is genuinely PER-SITE. B7
   !>     needs per-site w across two regions.
   !>   * `impmad` builds a real-space 3D cluster sum; the interface geometry
   !>     needs the 2D layer kernel that `surfmat`/`madl2d` provide.
   !>
   !> See docs/conventions/CONVENTIONS_MADELUNG.md (C0, C1, C2).
   !---------------------------------------------------------------------------
   subroutine impmad(this, positions)
      implicit none
      class(charge) :: this
      !> Cluster positions (alat) to use instead of lattice%cr
      real(rp), dimension(:, :), intent(in), optional, target :: positions
      !> Local variables
      real(rp), dimension(3) :: ddum
      real(rp) :: r2, dd
      integer :: i, j, jj, ii, l, kk
      real(rp), dimension(:, :), pointer :: cr
      if (this%madelung_backend == 'generalized') &
         call g_logger%fatal('Generalized Madelung does not support embedded impurities', __FILE__, __LINE__)
#ifdef USE_SAFE_ALLOC
      if (allocated(this%wsimp)) call g_safe_alloc%deallocate('charge.wsimp', this%wsimp)
      if (allocated(this%amad)) call g_safe_alloc%deallocate('charge.amad', this%amad)
      call g_safe_alloc%allocate('charge.wsimp', this%wsimp, this%lattice%nbas)
      call g_safe_alloc%allocate('charge.amad', this%amad, (/this%lattice%nbas, this%lattice%nbas/))
#else
      if (allocated(this%wsimp)) deallocate (this%wsimp)
      if (allocated(this%amad)) deallocate (this%amad)
      allocate (this%wsimp(this%lattice%nbas), this%amad(this%lattice%nbas, this%lattice%nbas))
#endif
      if (present(positions)) then
         cr => positions
      else
         cr => this%lattice%cr
      end if
      !Set as if all the atoms have the same WS radius. Can be improved later
      this%wsimp(:) = this%lattice%wav*ang2au
      r2 = 0
      j = 0
!---determining number of atoms
!    do ii = 1, self_obj%nbas
!      DO JJ = 1, TIPO(II)
!        J=J+1
!      END DO
!    END DO
!    NRX=J
!    if (self_obj%nbas>this%lattice%nrec) then
!      write(*, *) ″Too many shells in ´self´″
!      STOP
!    end if
!    if (NRX>NRLX) then
!      write(*, *) ″To many atoms in shells, increase NRLX″
!      STOP
!    end if
      !
!----1st site
      j = 1
      ii = 1
      this%amad(ii, j) = (2_rp/this%wsimp(ii))
      do i = 1, this%lattice%nbas
         if (i .ne. j) then
            r2 = 0.0d0
            do l = 1, 3
               ddum(l) = (cr(l, j) - cr(l, i))*this%lattice%alat
               r2 = ddum(l)*ddum(l) + r2
            end do
            r2 = r2*(ang2au**2)
            dd = 1_rp/(dsqrt(r2))
            this%amad(ii, i) = 2_rp*dd
         end if
      end do
!---end 1st site
      do ii = 1, this%lattice%nbas - 1
!        DO JJ = 1, TIPO(II)
         j = j + 1   !looping to find first atom in 'shell'
!        END DO
         this%amad(ii + 1, j) = (2_rp/this%wsimp(ii + 1))
         do i = 1, this%lattice%nbas
            if (i .ne. j) then
               r2 = 0.0d0
               do l = 1, 3
                  ddum(l) = (cr(l, j) - cr(l, i))*this%lattice%alat
                  r2 = ddum(l)*ddum(l) + r2
               end do
               r2 = r2*(ang2au**2)
!         print ´(a, 2i4, f10.3, 3f10.6, 2x, 3f10.6)´, ´II, I´, J, I, R2,
!    .        this%lattice%crd(:, J)/ALAT, this%lattice%crd(:, I)/ALAT
               dd = 1_rp/(dsqrt(r2))
               this%amad(ii + 1, i) = 2_rp*dd
            end if
         end do
      end do
!    do kk=1, this%lattice%nbas
!      write(7, 10) (this%amad(i, kk), I=1, this%lattice%nbas)
!    end do
!  10 FORMAT(2X, 3E16.6)
   end subroutine impmad

   !> @brief sECA Madelung shift: V(displaced) - V(equilibrium) of every recursion (inclu) type, both from imppot with
   !>        the equilibrium charges of the type files, added to potential%vmad and to center_band (all l, both spins).
   !> @details At zero displacement the shift is exactly zero. Host-type sites (also a displaced one that is not an
   !>          inclu site) keep their parameters: their vmad is per type.
   subroutine slc_madelung_shift(this)
      class(charge), intent(inout) :: this
      real(rp) :: vfile(this%lattice%nrec), v0(this%lattice%nrec), dv, vmix
      integer :: ia, t, lc

      call this%get_charge_transf()
      do ia = 1, this%lattice%nrec
         t = this%lattice%nbulk + ia
         lc = min(this%symbolic_atom(t)%potential%lmax, lmax_basis)
         this%dq(ia) = sum(this%symbolic_atom(t)%potential%ql(1, 0:lc, :)) - this%symbolic_atom(t)%element%valence
         vfile(ia) = this%symbolic_atom(t)%potential%vmad
      end do
      vmix = this%vmix
      this%vmix = 1.0_rp
      call this%impmad(this%lattice%cr_eq)
      call this%imppot()
      do ia = 1, this%lattice%nrec
         v0(ia) = this%symbolic_atom(this%lattice%nbulk + ia)%potential%vmad
      end do
      call this%impmad()
      call this%imppot()
      this%vmix = vmix
      do ia = 1, this%lattice%nrec
         t = this%lattice%nbulk + ia
         dv = this%symbolic_atom(t)%potential%vmad - v0(ia)
         this%symbolic_atom(t)%potential%vmad = vfile(ia) + dv
         this%symbolic_atom(t)%potential%center_band(:, :) = this%symbolic_atom(t)%potential%center_band(:, :) + dv
         call report_line('slc seca Madelung shift of type '//int2str(t)//' (Ry): '//fmt('es24.16', dv))
      end do
   end subroutine slc_madelung_shift


   !---------------------------------------------------------------------------
   ! DESCRIPTION:
   !> @brief
   !> Subroutines from bulkmat library
   !
   !> @param[in] A
   !> @param[in] B
   !> @param[in] C
   !> @return double
   !---------------------------------------------------------------------------
   DOUBLE PRECISION function tripl(A, B, C)
      real(rp), dimension(3) :: A(3), B(3), C(3)
      TRIPL = A(1)*B(2)*C(3) + A(2)*B(3)*C(1) + A(3)*B(1)*C(2) &
     &     - A(3)*B(2)*C(1) - A(2)*B(1)*C(3) - A(1)*B(3)*C(2)
      RETURN
   end function tripl

   !---------------------------------------------------------------------------
   ! DESCRIPTION:
   !> @brief
   !> TODO
   !
   !> @param[in] X
   !> @return double
   !---------------------------------------------------------------------------
   DOUBLE PRECISION function DERFC(X)
      real(rp) :: t, x

      T = 1.D0/(1.D0 + 0.3275911D0*DABS(X))
      DERFC = DEXP(-X*X)*T*(0.254829592D0 + T*(-.284496736D0 + T* &
   &   (1.421413741D0 + T*(-1.453152027D0 + T*1.061405429D0))))
      IF (X .LT. 0.D0) DERFC = 2.D0 - DERFC
      RETURN
   end function derfc

   !---------------------------------------------------------------------------
   ! DESCRIPTION:
   !> @brief
   !> TODO
   !
   !> @param[inout] NBAS
   !> @param[inout] TAU
   !> @param[inout] A
   !> @param[inout] ALAT
   !> @param[inout] VOL
   !> @param[inout] RLAT
   !> @param[inout] NKR
   !> @param[inout] DLAT
   !> @param[inout] NKD
   !> @param[inout] AMAD
   !---------------------------------------------------------------------------
   subroutine madmat(NBAS, TAU, A, ALAT, VOL, RLAT, NKR, DLAT, NKD, AMAD)
! ....MAKES MADELUNG MATRIX
      ! Input and output
      integer, parameter :: nbmx = 2000
      integer, intent(inout) :: nkr, nkd, nbas
      real(rp), dimension(3, nbmx), intent(inout) :: tau, dlat, rlat
      real(rp), dimension(nbas, nbas), intent(inout) :: amad
      real(rp), intent(inout) :: a, alat, vol
      ! Local variables
      real(rp), dimension(3) :: dtau
      real(rp) :: dl
      integer :: ibas, jbas, m, i, j
      DO IBAS = 1, NBAS
         DO JBAS = 1, NBAS
         DO M = 1, 3
            DTAU(M) = TAU(M, IBAS) - TAU(M, JBAS)
         END DO
         CALL SHORTN(DTAU, DTAU, DLAT, NKD)
         CALL STRX00(DTAU, A, ALAT, VOL, RLAT, NKR, DLAT, NKD, DL)
         WRITE (10, 995) IBAS, JBAS, DL
         AMAD(JBAS, IBAS) = DL
         END DO
      END DO
      DO I = 1, NBAS
         WRITE (11) (AMAD(I, J), J=1, NBAS)
      END DO
      CLOSE (11)
      RETURN
995   FORMAT(' IBAS, JBAS= ', 2I5, '  AMAD=', F12.6)
   end subroutine madmat

   !---------------------------------------------------------------------------
   ! DESCRIPTION:
   !> @brief
   !> Sets up the real and reciprocal space lattice vectors
   !
   !> @param[inout] AS
   !> @param[inout] TOL
   !> @param[inout] ALAT
   !> @param[inout] ALAT0
   !> @param[inout] RB0
   !> @param[inout] G1
   !> @param[inout] G2
   !> @param[inout] G3
   !> @param[inout] GT
   !> @param[inout] RB
   !> @param[inout] QB
   !> @param[inout] LMAX
   !> @param[inout] VOL
   !> @param[inout] AWALD
   !> @param[inout] DLAT
   !> @param[inout] NKD
   !> @param[inout] RLAT
   !> @param[inout] NKR
   !> @param[inout] NKDMX
   !> @param[inout] NKRMX
   !> @param[inout] WORK
   !> @return type(calculation)
   !---------------------------------------------------------------------------
   subroutine lattc(AS, TOL, ALAT, ALAT0, RB0, G1, G2, G3, GT, RB, QB, &
                    LMAX, VOL, AWALD, DLAT, NKD, RLAT, NKR, NKDMX, NKRMX, WORK)
      ! Input and output
      integer, intent(inout) :: lmax, nkd, nkr, nkdmx, nkrmx
      real(rp), dimension(3, nkrmx), intent(inout) :: rlat, dlat
      real(rp), dimension(3, 3), intent(inout) :: rb0, rb, qb
      real(rp), dimension(1), intent(inout) :: work
      real(rp) :: tol, alat, alat0, g1, g2, g3, gt, vol, as, awald
	      ! Local variables
	      real(rp), dimension(3, 3) :: qb0
	      real(rp) :: tpiba, vol0, dstx, rdist0, qdist0, radd, qadd, alat1, a0, tol1, q0, r0
	      integer :: nkdest, nkrest, iv, k, m
	      character(len=*), parameter :: lattc_summary_fmt = &
	         "(/' LATTC:  AS=', F6.3, '   TOL=', 1P, E10.2, '   LMAX=', I1, " // &
	         "'   AWALD=', 0P, F7.4, '   V0=', F8.5/' ALAT1=', F9.5, " // &
	         "'   ESTIMATES:   NKD', I6, '   NKD', I6)"
	      TPIBA = 8.D0*DATAN(1.D0)/ALAT

      qb0(1, :) = cross_product(rb0(2, :), rb0(3, :))
      qb0(2, :) = cross_product(rb0(3, :), rb0(1, :))
      qb0(3, :) = cross_product(rb0(1, :), rb0(2, :))

      VOL0 = DABS(TRIPL(RB0(:, 1), RB0(:, 2), RB0(:, 3)))
      DO M = 1, 3
         DO K = 1, 3
            QB0(M, K) = QB0(M, K)*(1.D0/VOL0)
         END DO
      END DO
      DO K = 1, 3
         CALL RDIST(RB0(:, K), RB(:, K), G1, G2, G3, GT)
         CALL QDIST(QB0(:, K), QB(:, K), G1, G2, G3, GT)
      END DO
      VOL = TRIPL(RB(:, 1), RB(:, 2), RB(:, 3))
      VOL = DABS(VOL)*(ALAT**3)
      WRITE (10, 351)
351   FORMAT(/15X, 'RB0', 30X, 'QB0')
      WRITE (10, 350) ((RB0(M, K), M=1, 3), (QB0(M, K), M=1, 3), K=1, 3)
350   FORMAT(3F10.5, 5X, 3F10.5)
      DSTX = DMAX1(DABS(G1 - 1D0), DABS(G2 - 1D0), DABS(G3 - 1D0), DABS(GT - 1D0))
      IF (DSTX .GT. 1D-5) THEN
         WRITE (10, 451) G1, G2, G3, GT
451      FORMAT(' DISTORTED WITH ', 4F12.7, ':')
         WRITE (10, 350) ((RB(M, K), M=1, 3), (QB(M, K), M=1, 3), K=1, 3)
         CALL STRAIN(G1, G2, G3, GT)
      END IF
      WRITE (10, 998) VOL, VOL0*(ALAT**3)
998   FORMAT(' CELL VOLUME=', F12.6, '     VOL0=', F12.6)
! ------ SET UP REAL AND RECIP VECTORS ----
      RDIST0 = VOL0**(1.D0/3.D0)
      QDIST0 = 1.D0/RDIST0
      RADD = .7*RDIST0
      QADD = .7*QDIST0
      A0 = AS/RDIST0
      AWALD = A0/ALAT
      ALAT1 = ALAT0
      IF (ALAT1 .LE. 0.5D0) ALAT1 = ALAT
      IF (DABS(ALAT1/ALAT - 1.D0) .GT. 0.04D0) WRITE (10, 560)
560   FORMAT(/' *** WARNING: ALAT AND ALAT0 DEVIATE BY MORE THAN 4 %'/)
      TOL1 = TOL*ALAT1**(LMAX + 1)
      CALL LCTOFF(A0, VOL0, LMAX, TOL1, R0, Q0)
      NKDEST = 4.18879*(R0 + RADD)**3/VOL0 + .5
      NKREST = 4.18879*(Q0 + QADD)**3*VOL0 + .5
      !write(*, *)radd, r0
	      WRITE (10, lattc_summary_fmt) AS, TOL, LMAX, AWALD, VOL0, ALAT1, NKDEST, NKREST
	      CALL LGEN(RB0, R0 + RADD, NKD, NKDMX, DLAT, WORK)
      WRITE (10, 342) R0, R0*ALAT, RADD, NKD
342   FORMAT('  R0=', F9.4, '   RC=', F9.4, '   RADD=', F9.4, '   NKD=', I7)
      CALL LGEN(QB0, Q0 + QADD, NKR, NKRMX, RLAT, WORK)
      WRITE (10, 341) Q0, Q0*TPIBA, QADD, NKR
      DO IV = 1, NKD
         CALL RDIST(DLAT(1, IV), DLAT(1, IV), G1, G2, G3, GT)
      END DO
      DO IV = 1, NKR
         CALL QDIST(RLAT(1, IV), RLAT(1, IV), G1, G2, G3, GT)
      END DO
      RETURN
341   FORMAT('  Q0=', F9.4, '   QC=', F9.4, '   QADD=', F9.4, '   NKD=', I7)
   end subroutine lattc

   !---------------------------------------------------------------------------
   ! DESCRIPTION:
   !> @brief
   !> Widget to make structure constant dl for L=0, E=0, K=0.
   !
   !> @param[inout] TAU
   !> @param[inout] A
   !> @param[inout] ALAT
   !> @param[inout] VOL
   !> @param[inout] RLAT
   !> @param[inout] NKR
   !> @param[inout] DLAT
   !> @param[inout] NKD
   !> @param[inout] DL
   !---------------------------------------------------------------------------
   subroutine strx00(TAU, A, ALAT, VOL, RLAT, NKR, DLAT, NKD, DL)
      ! Input and output
      integer, intent(inout) :: nkr, nkd
      real(rp), dimension(3), intent(inout) :: tau
      real(rp), intent(inout) :: a, alat, vol, dl
      real(rp), dimension(3, nkr), intent(inout) :: rlat
      real(rp), dimension(3, nkd), intent(inout) :: dlat
      ! Local variables
      real(rp) :: tpi, tpiba, gamma, r2, scalp, r1
      integer :: ir, ir1

      TPI = 2.D0*PI
      GAMMA = 0.25D0/(A*A)
      TPIBA = TPI/ALAT
      DL = -GAMMA
      DO IR = 2, NKR
         R2 = TPIBA*TPIBA*(RLAT(1, IR)**2 + RLAT(2, IR)**2 + RLAT(3, IR)**2)
         SCALP = TPI*(RLAT(1, IR)*TAU(1) + RLAT(2, IR)*TAU(2) + RLAT(3, IR)*TAU(3))
         DL = DL + DCOS(SCALP)*DEXP(-GAMMA*R2)/R2
      END DO
      DL = DL*4.D0*PI/VOL
      IR1 = 2
      IF (TAU(1)**2 + TAU(2)**2 + TAU(3)**2 .GT. 1D-6) IR1 = 1
      DO IR = IR1, NKD
         R1 = ALAT*DSQRT((TAU(1) - DLAT(1, IR))**2 + (TAU(2) - DLAT(2, IR))**2      &
         &   + (TAU(3) - DLAT(3, IR))**2)
         DL = DL + DERFC(A*R1)/R1
      END DO
      IF (IR1 .EQ. 2) DL = DL - 2.D0*A/DSQRT(PI)
      RETURN
   end subroutine strx00

   !---------------------------------------------------------------------------
   ! DESCRIPTION:
   !> @brief
   !> Returns P1 = shortest vector such that P1-P is a lattice vector.
   !> a slightly skewed norm is used to make result unique.
   !> the first vector in the list must be the zero vector.
   !
   !> @param[inout] P
   !> @param[inout] P1
   !> @param[inout] DLAT
   !> @param[inout] NKD
   !---------------------------------------------------------------------------
   subroutine shortn(P, P1, DLAT, NKD)
      ! Input and output
      integer, intent(inout) :: nkd
      real(rp), dimension(3), intent(inout) :: p, p1
      real(rp), dimension(3, nkd), intent(inout) :: dlat
      ! Local variables
      real(rp) :: x, y, z, p2, critk0, dd, crit, anrm2
      integer :: irep, k0, k
      ANRM2(X, Y, Z) = X*X*1.00001D0 + Y*Y*1.00002D0 + Z*Z*1.00003D0            &
     &  - X*0.000004D0 - Y*0.000003D0 - Z*0.000002D0
      P1(1) = P(1)
      P1(2) = P(2)
      P1(3) = P(3)
      do irep = 1, 20
         p2 = anrm2(p1(1), p1(2), p1(3))
         k0 = 1
         critk0 = 1.d20
         do k = 1, nkd
            dd = dlat(1, k)**2 + dlat(2, k)**2 + dlat(3, k)**2
            if (dd > p2*4.d0) exit
            crit = anrm2(p1(1) + dlat(1, k), p1(2) + dlat(2, k), p1(3) + dlat(3, k))
            if (crit < critk0) then
               k0 = k
               critk0 = crit
            end if
         end do
         if (k0 == 1) exit
         p1(1) = p1(1) + dlat(1, k0)
         p1(2) = p1(2) + dlat(2, k0)
         p1(3) = p1(3) + dlat(3, k0)
      end do
      WRITE (10, *) '*** SHORTN: SHORTEST VECTOR NOT FOUND'
      RETURN
   end subroutine shortn

   !---------------------------------------------------------------------------
   ! DESCRIPTION:
   !> @brief
   !> Makes limits R0, Q0 for sums in real and recip space for a lattice
   !> with lattice constant 1.
   !
   !> @param[inout] A0
   !> @param[inout] V0
   !> @param[inout] LMAX
   !> @param[inout] TOL
   !> @param[inout] R0
   !> @param[inout] Q0
   !---------------------------------------------------------------------------
   subroutine lctoff(A0, V0, LMAX, TOL, R0, Q0)
      ! Input and output
      real(rp), intent(inout) :: a0, v0, tol, r0, q0
      integer, intent(inout) :: lmax
      ! Local variables
      real(rp), dimension(0:10) :: f, g
      real(rp) :: pi, q1, q2, gq0, gq1, r1, r2, try
      integer :: i
      PI = 4.D0*DATAN(1.D0)
      Q1 = 0.001D0
      IF (LMAX .GT. 2) Q1 = DSQRT(.5D0*(LMAX - 2))*A0/PI
      GQ1 = (2D0*PI*Q1)**(LMAX - 2)*DEXP(-(PI*Q1/A0)**2)*4D0*PI/V0
      IF (TOL .GT. GQ1) WRITE (10, *) '**** LCTOFF: TOL GT GQ1'
      Q2 = 50.D0
      Q0 = 5.D0
      DO I = 1, 25
         GQ0 = (2D0*PI*Q0)**(LMAX - 2)*DEXP(-(PI*Q0/A0)**2)*4D0*PI/V0
         IF (GQ0 .GT. TOL) THEN
            Q1 = Q0
         ELSE
            Q2 = Q0
         END IF
         Q0 = .5D0*(Q1 + Q2)
      END DO
! ---------------------------------------
      R1 = 0.1D0
      R2 = 50.D0
      R0 = 5.D0
      DO I = 1, 25
         CALL DLMTOR(R0, A0, LMAX, F, G)
         IF (F(LMAX) > TOL) R1 = R0
         IF (F(LMAX) <= TOL) R2 = R0
         R0 = 0.5D0*(R1 + R2)
      END DO
      TRY = (2D0*PI*Q0)**(LMAX - 2)*DEXP(-(PI*Q0/A0)**2)*4D0*PI/V0
      WRITE (10, 957) Q0, TRY, R0, F(LMAX)
957   FORMAT(' LCUT: Q0=', F12.6, '   TRY=', F12.6, '   R0=', F12.6,         &
                                                                                                                  &  '   F=', F12.6)
   end subroutine lctoff

   !---------------------------------------------------------------------------
   ! DESCRIPTION:
   !> @brief
   !> Radial part of damped lmtos F and FBAR, L=0 TO LMAX
   !
   !> @param[inout] R
   !> @param[inout] A
   !> @param[inout] LMAX
   !> @param[inout] F
   !> @param[inout] FBAR
   !---------------------------------------------------------------------------
   subroutine dlmtor(R, A, LMAX, F, FBAR)
      ! Input and output
      real(rp), intent(inout) :: r, a
      integer, intent(inout) :: lmax
      real(rp), dimension(0:lmax), intent(inout) :: f, fbar
      ! Local variables
      real(rp) :: obsrpi, obsqpi, z, emz2, erfc0, erfc1, erfc2, g, flm2, ta2r
      integer :: l

      OBSRPI = 0.564189835D0
      OBSQPI = 1.D0/DSQRT(PI)
      Z = A*R
      EMZ2 = DEXP(-Z*Z)
      ERFC0 = DERFC(Z)
      ERFC1 = -Z*ERFC0 + OBSRPI*EMZ2
      ERFC2 = -0.5D0*Z*ERFC1 + 0.25D0*ERFC0
      F(0) = ERFC0/R
      FBAR(0) = -ERFC2/(A*A*R)
      TA2R = 2.D0*A*A*R
      G = 2.D0*A*EMZ2*OBSRPI/R
      FLM2 = OBSRPI*EMZ2/Z - ERFC0
      DO L = 1, LMAX
         F(L) = ((L + L - 1)/R)*F(L - 1) + G
         FBAR(L) = ((L + L - 1)/R)*FBAR(L - 1) - FLM2
         FLM2 = F(L - 1)
         G = G*TA2R
      END DO
      RETURN
   end subroutine dlmtor

   !---------------------------------------------------------------------------
   ! DESCRIPTION:
   !> @brief
   !>  Printout of strains E1...E6
   !
   !> @param[inout] GX
   !> @param[inout] GY
   !> @param[inout] GZ
   !> @param[inout] GT
   !---------------------------------------------------------------------------
   subroutine strain(GX, GY, GZ, GT)
      ! Input and output
      real(rp), intent(inout) :: gx, gy, gz, gt
      ! Local variables
      real(rp), dimension(3, 3) :: e, eps
      integer :: ixyz, m
      DATA E/1D0, 0D0, 0D0, 0D0, 1D0, 0D0, 0D0, 0D0, 1D0/

      DO IXYZ = 1, 3
         CALL RDIST(E(1, IXYZ), EPS(1, IXYZ), GX, GY, GZ, GT)
         DO M = 1, 3
            EPS(M, IXYZ) = EPS(M, IXYZ) - E(M, IXYZ)
         END DO
      END DO
      WRITE (10, 230) EPS(1, 1), EPS(2, 2), EPS(3, 3), EPS(2, 3) + EPS(3, 2),        &
         &  EPS(1, 3) + EPS(3, 1), EPS(1, 2) + EPS(2, 1)
230   FORMAT(/' STRAINS E1..E6:', 6F10.6)
      RETURN
   end subroutine strain

   !---------------------------------------------------------------------------
   ! DESCRIPTION:
   !> @brief
   !>  Generates lattice vectors.
   !
   !> @param[inout] BAS
   !> @param[in] BMAX
   !> @param[inout] NV
   !> @param[inout] NVMAX
   !> @param[inout] VECS
   !> @param[inout] WORK
   !> @return type(calculation)
   !---------------------------------------------------------------------------
   subroutine lgen(BAS, BMAX, NV, NVMAX, VECS, WORK)
      ! Input and output
      integer, intent(inout) :: nv, nvmax
      real(rp), dimension(3, 3), intent(inout) :: bas
      real(rp), dimension(3, nvmax), intent(inout) :: vecs
      real(rp), dimension(nvmax), intent(inout) :: work
      real(rp), intent(in) :: bmax
      ! Local variables
      real(rp), dimension(3) :: v
      real(rp) :: bmax2, v2, vsm, alow, xx, ddd
      integer :: i, j, k, m, iv, ilow, jv, imax, jmax, kmax
      !write(*, *)nvmax
      CALL LATLIM(BAS, BMAX, IMAX, JMAX, KMAX)
      BMAX2 = BMAX*BMAX
      !write(*, *)nvmax
      NV = 0
      DO I = -IMAX, IMAX
         DO J = -JMAX, JMAX
            DO K = -KMAX, KMAX
               DO M = 1, 3
                  V(M) = I*BAS(M, 1) + J*BAS(M, 2) + K*BAS(M, 3)
               END DO
               V2 = V(1)*V(1) + V(2)*V(2) + V(3)*V(3)
               IF (V2 .GT. BMAX2) CYCLE
               NV = NV + 1
               IF (NV .GT. NVMAX) THEN
                  WRITE (10, 633) NVMAX, I, IMAX
                  STOP '*** ERROR IN LGEN ***'
               END IF
               DO M = 1, 3
                  VECS(M, NV) = V(M)
               END DO
               VSM = DABS(V(1)) + DABS(V(2)) + DABS(V(3))
               WORK(NV) = V2 + VSM/1000.
            END DO
         END DO
      END DO
! --- SORT BY LENGTH -----------
      DO IV = 1, NV
         ILOW = IV
         ALOW = WORK(IV)
         DO JV = IV, NV
            IF (WORK(JV) < ALOW) THEN
               ALOW = WORK(JV)
               ILOW = JV
            END IF
         END DO
         IF (ILOW == IV) CYCLE
         DO M = 1, 3
            XX = VECS(M, IV)
            VECS(M, IV) = VECS(M, ILOW)
            VECS(M, ILOW) = XX
         END DO
         WORK(ILOW) = WORK(IV)
         XX = WORK(ILOW)
         !|      WRITE(6, 300) IV, (VECS(M, IV), M=1, 3), XX
         !|300   FORMAT(I6, 3X, 3F9.4, F12.4)
      END DO
! ---- PRINT A WARNING IF A BASIS VEC IS NOT IN VECTOR LIST ----
      DO 40 K = 1, 3
      DO 41 IV = 1, NV
         DDD = (BAS(1, K) - VECS(1, IV))**2 + (BAS(2, K) - VECS(2, IV))**2             &
                                                      &   + (BAS(3, K) - VECS(3, IV))**2
!     write(*, *)vecs(1, IV), vecs(2, IV), vecs(3, IV)
         IF (DDD .LT. 1.D-8) GOTO 42
41    END DO
      WRITE (10, 650) K
650   FORMAT(//' **** WARNING FROM LGEN **** BASIS VECTOR', I3,          &
                                                                         & '  NOT IN LIST'/' **** SUBROUTINE SHORTN MIGHT NOT WORK')
42    CONTINUE
40    END DO
      RETURN
633   FORMAT(/' NV=', I6, '  EXCEEDED,   I=', I3, '  IMAX=', I3)
   end subroutine lgen

   !---------------------------------------------------------------------------
   ! DESCRIPTION:
   !> @brief
   !> Limits in x y z direction, also initialize matrix
   !
   !> @param[in] BAS
   !> @param[in] VMAX
   !> @param[out] I1
   !> @param[out] I2
   !> @param[out] I3
   !---------------------------------------------------------------------------
   subroutine latlim(BAS, VMAX, I1, I2, I3)
      ! Input
      real(rp), dimension(3, 3), intent(in) :: bas
      real(rp), intent(in) :: vmax
      ! Output
      integer, intent(out) :: i1, i2, i3
      ! Local variables
      real(rp), dimension(3, 3) :: a
      real(rp) :: det, A11, A22, A33, A12, A13, A23
      integer :: i, j
      DO I = 1, 3
         DO J = I, 3
            A(I, J) = BAS(1, I)*BAS(1, J) + BAS(2, I)*BAS(2, J) + BAS(3, I)*BAS(3, J)
         END DO
      END DO
      A11 = A(1, 1)
      A12 = A(1, 2)
      A13 = A(1, 3)
      A22 = A(2, 2)
      A23 = A(2, 3)
      A33 = A(3, 3)
      DET = A11*A22*A33 + A12*A23*A13                                       &
      &   + A12*A23*A13 - A13*A22*A13                                       &
                                      &   - A23*A23*A11 - A12*A12*A33
      I1 = VMAX*DSQRT((A22*A33 - A23**2)/DET)
      I2 = VMAX*DSQRT((A11*A33 - A13**2)/DET)
      I3 = VMAX*DSQRT((A11*A22 - A12**2)/DET)
      RETURN
   end subroutine latlim
!# QDIST FORTRAN *

   !---------------------------------------------------------------------------
   ! DESCRIPTION:
   !> @brief
   !> Distorts a vector in recip space
   !
   !> @param[in] Q
   !> @param[inout] QOUT
   !> @param[in] GAMX
   !> @param[in] GAMY
   !> @param[in] GAMZ
   !> @param[in] GAMT
   !> @return type(calculation)
   !---------------------------------------------------------------------------
   subroutine qdist(Q, QOUT, GAMX, GAMY, GAMZ, GAMT)
      ! Input
      real(rp), intent(in) :: gamx, gamy, gamz, gamt
      real(rp), dimension(3), intent(in) :: q
      ! Output
      real(rp), dimension(3), intent(inout) :: qout
      ! Local variables
      real(rp) :: add

      ADD = -(Q(1) + Q(2) + Q(3))*(GAMT - 1.D0)/GAMT/3.D0
      QOUT(1) = (Q(1) + ADD)/GAMX
      QOUT(2) = (Q(2) + ADD)/GAMY
      QOUT(3) = (Q(3) + ADD)/GAMZ
      RETURN
   end subroutine qdist
!# RDIST FORTRAN *

   !---------------------------------------------------------------------------
   ! DESCRIPTION:
   !> @brief
   !> Distorts a vector in real space
   !
   !> @param[in] R
   !> @param[inout] ROUT
   !> @param[in] GAMX
   !> @param[in] GAMY
   !> @param[in] GAMZ
   !> @param[in] GAMT
   !> @return type(calculation)
   !---------------------------------------------------------------------------
   subroutine rdist(R, ROUT, GAMX, GAMY, GAMZ, GAMT)
      ! Input
      real(rp), intent(in) :: gamx, gamy, gamz, gamt
      real(rp), dimension(3), intent(in) :: r
      ! Output
      real(rp), dimension(3), intent(inout) :: rout
      ! Local variables
      real(rp) :: add, rx, ry, rz

      RX = R(1)*GAMX
      RY = R(2)*GAMY
      RZ = R(3)*GAMZ
      ADD = (RX + RY + RZ)*(GAMT - 1.D0)/3.D0
      ROUT(1) = RX + ADD
      ROUT(2) = RY + ADD
      ROUT(3) = RZ + ADD
      RETURN
   end subroutine rdist

   !---------------------------------------------------------------------------
   ! DESCRIPTION:
   !> @brief
   !> Distort NA real-space vectors in array A1 into array A2
   !
   !> @param[in] A1
   !> @param[out] A2
   !> @param[in] NA
   !> @param[in] GX
   !> @param[in] GY
   !> @param[in] GZ
   !> @param[in] GT
   !---------------------------------------------------------------------------
   subroutine rdistn(A1, A2, NA, GX, GY, GZ, GT)
      ! Input
      integer, intent(in) :: na
      real(rp), intent(in) :: gx, gy, gz, gt
      real(rp), dimension(3, na), intent(in) :: a1
      ! Output
      real(rp), dimension(3, na), intent(out) :: a2
      ! Local variables
      integer :: ia

      DO IA = 1, NA
         CALL RDIST(A1(:, IA), A2(:, IA), GX, GY, GZ, GT)
      END DO

      RETURN
   end subroutine rdistn

   !---------------------------------------------------------------------------
   ! DESCRIPTION:
   !> @brief
   !> TODO
   !---------------------------------------------------------------------------
   subroutine wkinit(this)
      class(charge), intent(inout) :: this
      character(len=1), dimension(60) :: string, str
      integer :: j70, ndefmx, j7max, ndfdmx, dfdsum, ipr, j7free, itot, limit, nsize, &
                 iprint, length, leng, j7name, imod, ndefd, lrest, idfd, iumx, iunw, &
                 j7x, j7y, i, j7ploc, nstr
      save
! ----- DEFINE STORAGE SIZE ------
!  START OF FIRST ARRAY AND MAX NUMBER TO BE DEFINED:
      nsize = 4000000
      J70 = 5
      NDEFMX = 100
      LIMIT = NSIZE
      J7MAX = 0
      NDFDMX = 0
      DFDSUM = 0.
      IPR = 0
      J7FREE = 5
      this%W(J7FREE - 1) = J7FREE
      ITOT = LIMIT*0.001 + 0.5
      WRITE (10, 399) ITOT
399   FORMAT(/' WKINIT:   size=', I8, ' K')
      RETURN
! ------ SUB TO SWITCH OUTPUT OF ARRAY DEF INFO ----
      ENTRY WKPRNT(IPRINT)
      IPR = IPRINT
      RETURN
! ------ SUBROUTINES TO DEFINE ARRAYS OF VARIOUS TYPES -----
      ENTRY DEFI(J7NAME, LENG)
      LENGTH = LENG
      GOTO 10
      ENTRY DEFR(J7NAME, LENG)
      LENGTH = LENG
      GOTO 10
      ENTRY DEFC(J7NAME, LENG)
      LENGTH = LENG*2
      GOTO 10
      ENTRY DEFRR(this, J7NAME, LENG)
      LENGTH = LENG*2
      GOTO 10
      ENTRY DEFCC(J7NAME, LENG)
      LENGTH = LENG*4
10    IF (LENGTH .LT. 0) STOP '**** LENGTH OF ARRAY NEGATIVE'
      IF (LENGTH .EQ. 0) LENGTH = 1
      IMOD = 1
      GOTO 83
84    J7NAME = J7FREE
      J7FREE = J7FREE + LENGTH + 1
      J7FREE = 4*((J7FREE + 2)/4) + 1
      J7MAX = MAX0(J7MAX, J7FREE)
      this%W(J7NAME - 1) = J7FREE
      NDEFD = NDEFD + 1
      NDFDMX = MAX0(NDFDMX, NDEFD)
      DFDSUM = DFDSUM + LENGTH*0.001
      IF (IPR .GT. 0) WRITE (10, 100) NDEFD, LENG, LENGTH, J7NAME, J7FREE - 1
100   FORMAT(' define array', I4, ':   els=', I8, '   length=', I8, ', ',      &
                                                                                                                 &   I8, '  to', I8)
      IF (J7FREE .LE. LIMIT) RETURN
      WRITE (10, 101) J7FREE
101   FORMAT(' **** WORKSPACE OVERFLOW,  NEED AT LEAST', I8)
      STOP
! ------- RETURN NUMBER OF WORDS LEFT ------
      ENTRY DEFASK(LREST)
      LREST = LIMIT - J7FREE - 2
      IF (IPR .GT. 0) WRITE (10, *) 'SPACE LEFT=', LREST, '  SINGLE WORDS'
      RETURN
! ------ RELEASE ---------------
      ENTRY RLSE(this, J7NAME)
      IF (J7NAME .GT. LIMIT) STOP '**** RESET POINTER GT LIMIT'
      IF (J7NAME .LT. 3) STOP '**** RESET POINTER LT 3'
      J7FREE = J7NAME
      IF (IPR .GT. 0) WRITE (10, *) 'J7FREE reset to', J7FREE
      RETURN
! ----- OUTPUT WORKSPACE INFO -----
      ENTRY WKINFO
      IMOD = 2
      GOTO 83
81    ITOT = LIMIT*0.001 + 0.5
      IDFD = DFDSUM + 0.5
      IUMX = (J7MAX - 1)*0.001 + 0.5
      IUNW = (J7FREE - 1)*0.001 + 0.5
      WRITE (10, 601) ITOT, IDFD, IUMX, IUNW, NDFDMX, NDEFD
601   FORMAT(/'  total workspace size=', I6, ' K'                         &
                                                              &  /'  total space defined =', I6, ' K'                              &
                                                            &  /'  workspace used:   max', I6, ' K   now', I6, ' K'                &
                                                                                    &  /'  arrays defined:   max', I8, '   now', I8)
      IF (J7FREE .EQ. J70) RETURN
      WRITE (10, 602)
602   FORMAT(/'  array', 6X, 'begin', 10X, 'end', 7X, 'length')
      J7X = J70
      DO I = 1, NDEFMX
         J7Y = this%W(J7X - 1)
         IF (J7X .EQ. J7FREE) RETURN
         WRITE (10, 540) I, J7X, J7Y - 1, J7Y - J7X
540      FORMAT(I5, 3I13)
         IF (J7Y .LT. J70 .OR. J7Y .GT. LIMIT) WRITE (10, *) '   . . . . . '
         IF (J7Y .LT. J70 .OR. J7Y .GT. LIMIT) RETURN
         J7X = J7Y
      END DO
      RETURN
      ENTRY WKCHK(STRING)
      IMOD = 0
      DO I = 1, 60
         STR(I) = STRING(I)
         NSTR = I
         IF (STRING(I) == 'J7') THEN
            EXIT
         END IF
      END DO
89    STR(NSTR) = '>'
      WRITE (10, 891) (STR(I), I=1, NSTR)
891   FORMAT('     WKCHK   <', 60A1)
83    NDEFD = 0
      J7X = J70
      J7PLOC = -999
      DO I = 1, NDEFMX
         IF (J7X < J70 .OR. J7X > LIMIT) THEN
            WRITE (10, 888) NDEFD, J7X, J7PLOC
888         FORMAT(' *** LINK DESTROYED AT START OF ARRAY', I3,             &
                                                                                                   &     ',  PTR=', I8, ' AT', I8)
            STOP
         END IF
         IF (J7X == J7FREE) GOTO 86
         NDEFD = NDEFD + 1
         J7PLOC = J7X - 1
         J7X = this%W(J7PLOC)
86    END DO
      IF (IMOD .EQ. 1) GOTO 84
      IF (IMOD .EQ. 2) GOTO 81
      WRITE (10, 360) NDEFD, J7FREE - 1
360   FORMAT('     LINKS OK   NDEFD=', I3, '   SPACE USED=', I7)
      RETURN
   end subroutine wkinit

   !> Serialize only the generalized inputs. Surface workspace is undefined for bulk.
   subroutine print_generalized(this, unit, file)
      use iso_fortran_env, only: output_unit
      class(charge), intent(in) :: this
      integer, intent(in), optional :: unit
      character(len=*), intent(in), optional :: file
      integer :: dest
      character(len=32) :: madelung_backend
      real(rp) :: gx, gy, gz, gt, vmix
      namelist /charge/ madelung_backend, gx, gy, gz, gt, vmix

      madelung_backend = this%madelung_backend
      gx = this%gx
      gy = this%gy
      gz = this%gz
      gt = this%gt
      vmix = this%vmix
      if (present(unit) .and. present(file)) &
         call g_logger%fatal('Argument error: both unit and file are present', __FILE__, __LINE__)
      dest = output_unit
      if (present(unit)) dest = unit
      if (present(file)) open (newunit=dest, file=file, delim='apostrophe')
      write (dest, nml=charge)
      if (present(file)) close (dest)
   end subroutine print_generalized

   !---------------------------------------------------------------------------
   ! DESCRIPTION:
   !> @brief
   !> Print class members values in namelist format
   !>
   !> Print class members values in namelist format. Either unit or file should be provided. If none of them are provided, then the program will write to standart output.
   !> @param[in] unit File unit used to write namelist
   !> @param[in] file File name used to write namelist
   !---------------------------------------------------------------------------
   subroutine print_state_full(this, unit, file)
      implicit none

      class(charge), intent(in) :: this

      integer, intent(in), optional :: unit
      character(len=*), intent(in), optional :: file
      integer :: newunit

      include 'include_codes/namelists/charge.f90'

      ! scalar

      if (this%madelung_backend == 'generalized') then
         call print_generalized(this, unit, file)
         return
      end if
      gx = this%gx
      gy = this%gy
      gz = this%gz
      gt = this%gt
      a = this%a
      b = this%b
      c = this%c
      amax = this%amax
      bmax = this%bmax
      alamda = this%alamda
      rmax = this%rmax
      gmax = this%gmax
      ar2d = this%ar2d
      sws = this%sws
      vol = this%vol
      nq3 = this%nq3
      nr0 = this%nr0
      numr = this%numr
      numg = this%numg
      numvr = this%numvr
      numvg = this%numvg

      ! 1d allocatable

      if (allocated(this%w)) then
         allocate (w, mold=this%w)
         w = this%w
      else
         allocate (w(0))
      end if
      if (allocated(this%wssurf)) then
         allocate (wssurf, mold=this%wssurf)
         wssurf = this%wssurf
      else
         allocate (wssurf(0))
      end if
      if (allocated(this%bsx)) then
         allocate (bsx, mold=this%bsx)
         bsx = this%bsx
      else
         allocate (bsx(0))
      end if
      if (allocated(this%bsy)) then
         allocate (bsy, mold=this%bsy)
         bsy = this%bsy
      else
         allocate (bsy(0))
      end if
      if (allocated(this%bsz)) then
         allocate (bsz, mold=this%bsz)
         bsz = this%bsz
      else
         allocate (bsz(0))
      end if
      if (allocated(this%bkx)) then
         allocate (bkx, mold=this%bkx)
         bkx = this%bkx
      else
         allocate (bkx(0))
      end if
      if (allocated(this%bky)) then
         allocate (bky, mold=this%bky)
         bky = this%bky
      else
         allocate (bky(0))
      end if
      if (allocated(this%bkz)) then
         allocate (bkz, mold=this%bkz)
         bkz = this%bkz
      else
         allocate (bkz(0))
      end if
      if (allocated(this%qx3)) then
         allocate (qx3, mold=this%qx3)
         qx3 = this%qx3
      else
         allocate (qx3(0))
      end if
      if (allocated(this%qy3)) then
         allocate (qy3, mold=this%qy3)
         qy3 = this%qy3
      else
         allocate (qy3(0))
      end if
      if (allocated(this%qz3)) then
         allocate (qz3, mold=this%qz3)
         qz3 = this%qz3
      else
         allocate (qz3(0))
      end if
      if (allocated(this%qx)) then
         allocate (qx, mold=this%qx)
         qx = this%qx
      else
         allocate (qx(0))
      end if
      if (allocated(this%qy)) then
         allocate (qy, mold=this%qy)
         qy = this%qy
      else
         allocate (qy(0))
      end if
      if (allocated(this%qz)) then
         allocate (qz, mold=this%qz)
         qz = this%qz
      else
         allocate (qz(0))
      end if
      if (allocated(this%asx)) then
         allocate (asx, mold=this%asx)
         asx = this%asx
      else
         allocate (asx(0))
      end if
      if (allocated(this%asy)) then
         allocate (asy, mold=this%asy)
         asy = this%asy
      else
         allocate (asy(0))
      end if
      if (allocated(this%asz)) then
         allocate (asz, mold=this%asz)
         asz = this%asz
      else
         allocate (asz(0))
      end if
      if (allocated(this%akx)) then
         allocate (akx, mold=this%akx)
         akx = this%akx
      else
         allocate (akx(0))
      end if
      if (allocated(this%aky)) then
         allocate (aky, mold=this%aky)
         aky = this%aky
      else
         allocate (aky(0))
      end if
      if (allocated(this%akz)) then
         allocate (akz, mold=this%akz)
         akz = this%akz
      else
         allocate (akz(0))
      end if
      if (allocated(this%dr)) then
         allocate (dr, mold=this%dr)
         dr = this%dr
      else
         allocate (dr(0))
      end if
      if (allocated(this%dg)) then
         allocate (dg, mold=this%dg)
         dg = this%dg
      else
         allocate (dg(0))
      end if
      if (allocated(this%wsimp)) then
         allocate (wsimp, mold=this%wsimp)
         wsimp = this%wsimp
      else
         allocate (wsimp(0))
      end if

      if (allocated(this%dss)) then
         allocate (dss, mold=this%dss)
         dss = this%dss
      else
         allocate (dss(0, 0))
      end if
      if (allocated(this%dsz)) then
         allocate (dsz, mold=this%dsz)
         dsz = this%dsz
      else
         allocate (dsz(0, 0))
      end if
      if (allocated(this%ds3z2)) then
         allocate (ds3z2, mold=this%ds3z2)
         ds3z2 = this%ds3z2
      else
         allocate (ds3z2(0, 0))
      end if
      if (allocated(this%dsx2y2)) then
         allocate (dsx2y2, mold=this%dsx2y2)
         dsx2y2 = this%dsx2y2
      else
         allocate (dsx2y2(0, 0))
      end if
      if (allocated(this%dsxy)) then
         allocate (dsxy, mold=this%dsxy)
         dsxy = this%dsxy
      else
         allocate (dsxy(0, 0))
      end if
      if (allocated(this%dzz)) then
         allocate (dzz, mold=this%dzz)
         dzz = this%dzz
      else
         allocate (dzz(0, 0))
      end if
      if (allocated(this%dz3z2)) then
         allocate (dz3z2, mold=this%dz3z2)
         dz3z2 = this%dz3z2
      else
         allocate (dz3z2(0, 0))
      end if
      if (allocated(this%am)) then
         allocate (am, mold=this%am)
         am = this%am
      else
         allocate (am(0, 0))
      end if
      if (allocated(this%bm)) then
         allocate (bm, mold=this%bm)
         bm = this%bm
      else
         allocate (bm(0, 0))
      end if
      if (allocated(this%pm)) then
         allocate (pm, mold=this%pm)
         pm = this%pm
      else
         allocate (pm(0, 0))
      end if
      if (allocated(this%amad)) then
         allocate (amad, mold=this%amad)
         amad = this%amad
      else
         allocate (amad(0, 0))
      end if

      if (present(unit) .and. present(file)) then
         call g_logger%fatal('Argument error: both unit and file are present', __FILE__, __LINE__)
      else if (present(unit)) then
         write (unit, nml=charge)
      else if (present(file)) then
         open (newunit=newunit, file=file)
         write (newunit, nml=charge)
         close (newunit)
      else
         write (*, nml=charge)
      end if

   end subroutine print_state_full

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

      class(charge), intent(in) :: this

      integer, intent(in), optional :: unit
      character(len=*), intent(in), optional :: file

      if (present(unit) .and. present(file)) then
         call g_logger%fatal('Argument error: both unit and file are present', __FILE__, __LINE__)
      else if (present(unit)) then
         call this%print_state_formatted(unit=unit)
      else if (present(file)) then
         call this%print_state_formatted(file=file)
      else
         call this%print_state_formatted()
      end if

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

      class(charge), intent(in) :: this

      integer, intent(in), optional :: unit
      character(len=*), intent(in), optional :: file
      integer :: newunit

      type(namelist_generator) :: nml

      include 'include_codes/namelists/charge.f90'

      ! scalar

      if (this%madelung_backend == 'generalized') then
         call print_generalized(this, unit, file)
         return
      end if
      nml = namelist_generator('charge')

      call nml%add('gx', this%gx)
      call nml%add('gy', this%gy)
      call nml%add('gz', this%gz)
      call nml%add('gt', this%gt)
      call nml%add('a', this%a)
      call nml%add('b', this%b)
      call nml%add('c', this%c)
      call nml%add('amax', this%amax)
      call nml%add('bmax', this%bmax)
      call nml%add('alamda', this%alamda)
      call nml%add('rmax', this%rmax)
      call nml%add('gmax', this%gmax)
      call nml%add('ar2d', this%ar2d)
      call nml%add('sws', this%sws)
      call nml%add('vol', this%vol)
      call nml%add('nq3', this%nq3)
      call nml%add('nr0', this%nr0)
      call nml%add('numr', this%numr)
      call nml%add('numg', this%numg)
      call nml%add('numvr', this%numvr)
      call nml%add('numvg', this%numvg)

      ! 1d allocatable
      ! TODO: implement test inside namelist_generator
      if (allocated(this%w)) call nml%add('w', this%w)
      if (allocated(this%wssurf)) call nml%add('wssurf', this%wssurf)
      if (allocated(this%bsx)) call nml%add('bsx', this%bsx)
      if (allocated(this%bsy)) call nml%add('bsy', this%bsy)
      if (allocated(this%bsz)) call nml%add('bsz', this%bsz)
      if (allocated(this%bkx)) call nml%add('bkx', this%bkx)
      if (allocated(this%bky)) call nml%add('bky', this%bky)
      if (allocated(this%bkz)) call nml%add('bkz', this%bkz)
      if (allocated(this%qx3)) call nml%add('qx3', this%qx3)
      if (allocated(this%qy3)) call nml%add('qy3', this%qy3)
      if (allocated(this%qz3)) call nml%add('qz3', this%qz3)
      if (allocated(this%qx)) call nml%add('qx', this%qx)
      if (allocated(this%qy)) call nml%add('qy', this%qy)
      if (allocated(this%qz)) call nml%add('qz', this%qz)
      if (allocated(this%asx)) call nml%add('asx', this%asx)
      if (allocated(this%asy)) call nml%add('asy', this%asy)
      if (allocated(this%asz)) call nml%add('asz', this%asz)
      if (allocated(this%akx)) call nml%add('akx', this%akx)
      if (allocated(this%aky)) call nml%add('aky', this%aky)
      if (allocated(this%akz)) call nml%add('akz', this%akz)
      if (allocated(this%dr)) call nml%add('dr', this%dr)
      if (allocated(this%dg)) call nml%add('dg', this%dg)
      if (allocated(this%wsimp)) call nml%add('wsimp', this%wsimp)

      ! 2d allocatable
      ! TODO: implement test inside namelist_generator
      if (allocated(this%dss)) call nml%add('dss', this%dss)
      if (allocated(this%dsz)) call nml%add('dsz', this%dsz)
      if (allocated(this%ds3z2)) call nml%add('ds3z2', this%ds3z2)
      if (allocated(this%dsx2y2)) call nml%add('dsx2y2', this%dsx2y2)
      if (allocated(this%dsxy)) call nml%add('dsxy', this%dsxy)
      if (allocated(this%dzz)) call nml%add('dzz', this%dzz)
      if (allocated(this%dz3z2)) call nml%add('dz3z2', this%dz3z2)
      if (allocated(this%am)) call nml%add('am', this%am)
      if (allocated(this%bm)) call nml%add('bm', this%bm)
      if (allocated(this%pm)) call nml%add('pm', this%pm)
      if (allocated(this%amad)) call nml%add('amad', this%amad)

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

end module charge_mod
