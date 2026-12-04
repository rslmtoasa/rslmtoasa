!------------------------------------------------------------------------------
! RS-LMTO-ASA
!------------------------------------------------------------------------------
!
! MODULE: bdg
!
!> DESCRIPTION:
!> Bogoliubov-de Gennes kernels on plain arrays (k-space, on-site singlet pairing).
!> Conventions (oracles: tests/bdg/oracles/README.md):
!>
!>   H_BdG(k) = [[H(k) - mu, D], [D^dag, -H(-k)^* + mu]],  D(iL up, iL dn) = +Delta_iL, D(iL dn, iL up) = -Delta_iL
!>   chi_iL   = sum_k w_k sum_n u_{iL up,n} conj(v_{iL dn,n}) (1 - f(E_n)),  Delta_iL = sum_Lp K_L,Lp chi_iLp
!>
!> Matrix index a runs over nmat states; site_of, orb_of and spin_of (1 = up, 2 = dn) map it to (i, L, sigma).
!> bdg_reciprocal_source passes H(k) in the real cubic orbital order (s | x y z | xy yz zx x2-y2 3z2-r2 | f), where
!> D diagonal in L is the on-site singlet; the k-space Hamiltonian itself is in complex harmonics.
!------------------------------------------------------------------------------
module bdg_mod
   use iso_fortran_env, only: int64
   use precision_mod, only: rp
   use math_mod, only: ry2ev, hcpx, pi
   use basis_mod, only: lmax_basis, nb, norb, spin_off
   use mpi_mod, only: rank, numprocs, ierr, g_parallel_context
   use lattice_mod, only: lattice
   use reciprocal_mod, only: reciprocal, fermi_dirac_occupation, kB_Ry_per_K
   use bdg_gpu_mod, only: bdg_gpu_context, bdg_gpu_init, bdg_gpu_solve_batch, bdg_gpu_destroy
   use logger_mod, only: g_logger
   use string_mod, only: int2str, real2str
#ifdef USE_MPI
   use mpi
#endif
   implicit none
   private

   public :: bdg, bdg_kmat_from_lambda
   public :: bdg_reciprocal_source, bdg_hamiltonian_source, bdg_assemble, bdg_accumulate, bdg_gap, bdg_iterate
   public :: bdg_dos_accumulate, bdg_triplet_accumulate, anderson_step
   public :: bdg_grand_pot_term, bdg_grand_potential, bdg_solve_mu, bdg_find_tc, bdg_converged, bdg_report_convergence
   public :: bdg_to_cubic, bdg_write_state_header, bdg_write_state_row, bdg_compute_scf_moments

   !> @brief Supplies the normal-state Hamiltonian at k and -k for one k index.
   !> @details reduce (sum chi and nel over ranks, after each k sweep) and report (once per iteration after
   !>          mixing) and eigenpairs (after the eigensolve of each k point) do nothing unless overridden.
   type, abstract :: bdg_hamiltonian_source
   contains
      procedure(hk_interface), deferred :: hk
      procedure :: reduce => reduce_none
      procedure :: reduce_scalar => reduce_scalar_none
      procedure :: report => report_none
      procedure :: eigenpairs => eigenpairs_none
   end type bdg_hamiltonian_source

   !> @brief Production source: H(k) and H(-k) from the reciprocal object on the share of this rank of its k mesh.
   type, extends(bdg_hamiltonian_source) :: bdg_reciprocal_source
      class(reciprocal), pointer :: reciprocal => null()
      !> Fractional k points, single-k weights, and (k, -k) pairing flag owned by this rank.
      real(rp), allocatable :: k_local(:, :), wk_local(:)
      logical, allocatable :: paired_local(:)
      integer, allocatable :: type_of(:), site_of(:), orb_of(:), spin_of(:), site_of_up(:)
      !> Optional cached H(+-k) in real cubic orbitals.
      logical :: cache_hk = .false.
      complex(rp), allocatable :: hk_cache(:, :, :), hmk_cache(:, :, :)
      real(rp) :: n_normal = 0.0_rp
      !> DOS pass: when dos_on, eigenpairs adds to dos(n_e, ntype) on the grid dos_energies (Ry, from mu) with width dos_sigma.
      logical :: dos_on = .false.
      logical :: triplet_on = .false.
      real(rp) :: dos_sigma = 0.0_rp
      real(rp), allocatable :: dos_energies(:), dos(:, :)
      !> Anomalous spectral functions (n_e, 4): 1=singlet F_0, 2=triplet F_z, 3=triplet F_uu, 4=triplet F_dd.
      complex(rp), allocatable :: triplet_spec(:, :)
   contains
      procedure :: init => source_init
      procedure :: refine_fermi_surface => source_refine_fermi_surface
      procedure :: enable_hk_cache => source_enable_hk_cache
      procedure :: normal_electrons => source_normal_electrons
      procedure :: hk => source_hk
      procedure :: reduce => source_reduce
      procedure :: reduce_scalar => source_reduce_scalar
      procedure :: report => source_report
      procedure :: write_state_header => source_write_state_header
      procedure :: eigenpairs => source_eigenpairs
      procedure :: dos_reduce => source_dos_reduce
   end type bdg_reciprocal_source

   !> @brief &bdg input: pairing kernel K (Ry) and iteration, DOS and seed settings.
   type :: bdg
      class(reciprocal), pointer :: reciprocal => null()
      class(lattice), pointer :: lattice => null()
      !> K(L, Lp, type) in Ry.
      real(rp), allocatable :: kmat(:, :, :)
      !> Ry
      real(rp) :: delta_seed, tol, dos_window, dos_sigma, fs_window, cheb_scale
      real(rp) :: tc_min, tc_max, tc_tol
      character(len=256) :: delta_file
      character(len=16) :: solver, cheb_kernel
      real(rp) :: mix, tol_rel
      integer :: max_iter, n_dos, anderson_m, fs_refine, cheb_moments
      logical :: adjust_mu, write_triplet, find_tc
   contains
      procedure :: build_from_file
      procedure :: restore_to_default
   end type bdg

   interface bdg
      procedure :: constructor
   end interface bdg

   abstract interface
      subroutine hk_interface(this, ik, hk, hmk)
         import :: bdg_hamiltonian_source, rp
         class(bdg_hamiltonian_source), intent(in) :: this
         integer, intent(in) :: ik
         complex(rp), intent(out) :: hk(:, :), hmk(:, :)
      end subroutine hk_interface
   end interface

contains

   subroutine reduce_none(this, chi, nel)
      class(bdg_hamiltonian_source), intent(in) :: this
      complex(rp), intent(inout) :: chi(:, :)
      real(rp), intent(inout) :: nel(2)
   end subroutine reduce_none

   subroutine reduce_scalar_none(this, val)
      class(bdg_hamiltonian_source), intent(in) :: this
      real(rp), intent(inout) :: val
   end subroutine reduce_scalar_none

   subroutine report_none(this, iter, dmax, delta, chi, nel)
      class(bdg_hamiltonian_source), intent(in) :: this
      integer, intent(in) :: iter
      real(rp), intent(in) :: dmax, nel(2)
      complex(rp), intent(in) :: delta(:, :), chi(:, :)
   end subroutine report_none

   subroutine eigenpairs_none(this, ik, evals, evecs, ph_pair)
      class(bdg_hamiltonian_source), intent(inout) :: this
      integer, intent(in) :: ik
      real(rp), intent(in) :: evals(:)
      complex(rp), intent(in) :: evecs(:, :)
      logical, intent(in), optional :: ph_pair
   end subroutine eigenpairs_none

   subroutine source_eigenpairs(this, ik, evals, evecs, ph_pair)
      class(bdg_reciprocal_source), intent(inout) :: this
      integer, intent(in) :: ik
      real(rp), intent(in) :: evals(:)
      complex(rp), intent(in) :: evecs(:, :)
      logical, intent(in), optional :: ph_pair
      logical :: pair

      if (.not. this%dos_on .and. .not. this%triplet_on) return
      pair = .false.
      if (present(ph_pair)) pair = ph_pair
      if (size(evals) == size(this%site_of)) then
         ! Collinear n x n reduced Nambu block: u = spin-up (k), v = spin-down (-k).
         if (this%dos_on) call bdg_dos_accumulate(evals, evecs, this%wk_local(ik), this%dos_energies, this%dos_sigma, &
                                                  this%site_of_up, this%type_of, this%dos, ph_pair=.true.)
         if (this%triplet_on) call bdg_triplet_accumulate_collinear(evals, evecs, this%wk_local(ik), this%dos_energies, &
                                                                    this%dos_sigma, this%triplet_spec)
      else
         if (this%dos_on) call bdg_dos_accumulate(evals, evecs, this%wk_local(ik), this%dos_energies, this%dos_sigma, &
                                                  this%site_of, this%type_of, this%dos, ph_pair=pair)
         if (this%triplet_on) call bdg_triplet_accumulate(evals, evecs, this%wk_local(ik), this%dos_energies, &
                                                          this%dos_sigma, this%site_of, this%orb_of, this%spin_of, &
                                                          this%triplet_spec, ph_pair=pair)
      end if
   end subroutine source_eigenpairs

   !> @brief Sums the DOS (and optional triplet spectral function) over ranks.
   subroutine source_dos_reduce(this)
      class(bdg_reciprocal_source), intent(inout) :: this
#ifdef USE_MPI
      if (numprocs > 1) then
         if (allocated(this%dos)) call MPI_ALLREDUCE(MPI_IN_PLACE, this%dos, size(this%dos), MPI_DOUBLE_PRECISION, &
                                                     MPI_SUM, MPI_COMM_WORLD, ierr)
         if (allocated(this%triplet_spec)) call MPI_ALLREDUCE(MPI_IN_PLACE, this%triplet_spec, size(this%triplet_spec), &
                                                              MPI_DOUBLE_COMPLEX, MPI_SUM, MPI_COMM_WORLD, ierr)
      end if
#endif
   end subroutine source_dos_reduce

   !> @brief Index maps a = (i-1)*nb + L + (sigma-1)*spin_off and the (k, -k)-paired slice of this rank.
   subroutine source_init(this, recip)
      class(bdg_reciprocal_source), intent(inout) :: this
      class(reciprocal), target, intent(inout) :: recip
      integer :: i, L, a, first, last, count, ik, nk_full, nk_uniq, j, idx_up
      real(rp) :: kf(3), wsum
      real(rp), allocatable :: k_uniq(:, :), wk_uniq(:)
      logical, allocatable :: pair_uniq(:)
      logical :: is_trim, keep

      this%reciprocal => recip
      allocate (this%site_of(nb*recip%lattice%nrec), this%orb_of(nb*recip%lattice%nrec), this%spin_of(nb*recip%lattice%nrec))
      allocate (this%site_of_up(norb*recip%lattice%nrec))
      allocate (this%type_of(recip%lattice%nrec))
      idx_up = 0
      do i = 1, recip%lattice%nrec
         this%type_of(i) = recip%lattice%ib(i)
         do L = 1, norb
            a = (i - 1)*nb + L
            this%site_of(a) = i
            this%orb_of(a) = L
            this%spin_of(a) = 1
            idx_up = idx_up + 1
            this%site_of_up(idx_up) = i
            this%site_of(a + spin_off) = i
            this%orb_of(a + spin_off) = L
            this%spin_of(a + spin_off) = 2
         end do
      end do

      ! Pair (k, -k) on the inversion-closed full BZ mesh (TRIM points stay unpaired).
      nk_full = recip%k_workset%nk_global
      allocate (k_uniq(3, nk_full), wk_uniq(nk_full), pair_uniq(nk_full))
      nk_uniq = 0
      wsum = 0.0_rp
      do ik = 1, nk_full
         kf = recip%k_workset%points(:, ik) - floor(recip%k_workset%points(:, ik) + 0.5_rp)
         is_trim = .true.
         keep = .true.
         do j = 1, 3
            if (abs(2.0_rp*kf(j) - nint(2.0_rp*kf(j))) > 1.0e-8_rp) then
               is_trim = .false.
               keep = (kf(j) > 0.0_rp)
               exit
            end if
         end do
         if (keep) then
            nk_uniq = nk_uniq + 1
            k_uniq(:, nk_uniq) = recip%k_workset%points(:, ik)
            wk_uniq(nk_uniq) = recip%k_workset%weights(ik)
            pair_uniq(nk_uniq) = .not. is_trim
            wsum = wsum + merge(2.0_rp, 1.0_rp, pair_uniq(nk_uniq))*wk_uniq(nk_uniq)
         end if
      end do
      if (abs(wsum - 1.0_rp) > 1.0e-10_rp) then
         ! Mesh not cleanly paired (fallback to full list).
         call g_parallel_context%split_range(nk_full, first, last, count)
         this%k_local = recip%k_workset%points(:, first:last)
         this%wk_local = recip%k_workset%weights(first:last)
         allocate (this%paired_local(count))
         this%paired_local = .false.
      else
         call g_parallel_context%split_range(nk_uniq, first, last, count)
         this%k_local = k_uniq(:, first:last)
         this%wk_local = wk_uniq(first:last)
         this%paired_local = pair_uniq(first:last)
      end if
      this%cache_hk = .false.
   end subroutine source_init

   !> @brief Subdivide coarse (k,-k)-paired cells whose normal-state bands cross within +-fs_window of mu into r^3 sub-points.
   !> @details Preserves exact (k,-k) closure and sum(weights) = 1; redistributes the refined mesh evenly across MPI ranks.
   subroutine source_refine_fermi_surface(this, mu, r, fs_window)
      class(bdg_reciprocal_source), intent(inout) :: this
      real(rp), intent(in) :: mu, fs_window
      integer, intent(in) :: r
      integer :: n, nk_loc, ik, ix, iy, iz, idx, nhalf, n_sub, n_ref_cells, n_total, first, last, count
      integer :: nk_mesh(3), lwork, info, ipos
      integer, allocatable :: ref_local(:), recv_counts(:), displs(:), ref_global(:)
      real(rp), allocatable :: k_all(:, :), wk_all(:), k_ref(:, :), wk_ref(:), evals(:), rwork(:)
      logical, allocatable :: pair_all(:), pair_ref(:)
      complex(rp), allocatable :: hk(:, :), work(:)
      complex(rp) :: wquery(1)
      real(rp) :: dmin, shift(3), k0(3), w0, wsub
      logical :: p0
      external :: zheev

      if (r <= 1) return
      n = size(this%site_of)
      nk_loc = size(this%wk_local)
      nk_mesh = this%reciprocal%nk_mesh

      ! Screen local coarse cells with n x n eigenvalues only.
      allocate (hk(n, n), evals(n), rwork(max(1, 3*n - 2)), ref_local(nk_loc))
      call zheev('N', 'U', n, hk, n, evals, wquery, -1, rwork, info)
      lwork = max(1, int(real(wquery(1), rp)))
      allocate (work(lwork))
      ref_local = 0
      do ik = 1, nk_loc
         call this%reciprocal%build_hamiltonian_at_kpoint(this%k_local(:, ik), hk)
         call zheev('N', 'U', n, hk, n, evals, work, lwork, rwork, info)
         if (info /= 0) call g_logger%fatal('[bdg.source_refine_fermi_surface]: zheev failed with info='//int2str(info), &
                                            __FILE__, __LINE__)
         dmin = minval(abs(evals - mu))
         if (dmin > fs_window .and. this%paired_local(ik)) then
            call this%reciprocal%build_hamiltonian_at_kpoint(-this%k_local(:, ik), hk)
            call zheev('N', 'U', n, hk, n, evals, work, lwork, rwork, info)
            if (info /= 0) call g_logger%fatal('[bdg.source_refine_fermi_surface]: zheev failed with info='//int2str(info), &
                                               __FILE__, __LINE__)
            dmin = min(dmin, minval(abs(evals - mu)))
         end if
         if (dmin <= fs_window) ref_local(ik) = 1
      end do

      ! Gather coarse mesh + refinement flags across ranks so the refined list is re-balanced cleanly.
      allocate (recv_counts(numprocs), displs(numprocs))
      recv_counts = 0
      recv_counts(rank + 1) = nk_loc
#ifdef USE_MPI
      if (numprocs > 1) call MPI_ALLREDUCE(MPI_IN_PLACE, recv_counts, numprocs, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, ierr)
#endif
      displs(1) = 0
      do ik = 2, numprocs
         displs(ik) = displs(ik - 1) + recv_counts(ik - 1)
      end do
      n_total = sum(recv_counts)
      allocate (k_all(3, n_total), wk_all(n_total), pair_all(n_total), ref_global(n_total))
      if (numprocs == 1) then
         k_all = this%k_local
         wk_all = this%wk_local
         pair_all = this%paired_local
         ref_global = ref_local
      else
#ifdef USE_MPI
         call MPI_ALLGATHERV(this%k_local, 3*nk_loc, MPI_DOUBLE_PRECISION, k_all, 3*recv_counts, 3*displs, &
                             MPI_DOUBLE_PRECISION, MPI_COMM_WORLD, ierr)
         call MPI_ALLGATHERV(this%wk_local, nk_loc, MPI_DOUBLE_PRECISION, wk_all, recv_counts, displs, &
                             MPI_DOUBLE_PRECISION, MPI_COMM_WORLD, ierr)
         call MPI_ALLGATHERV(this%paired_local, nk_loc, MPI_LOGICAL, pair_all, recv_counts, displs, &
                             MPI_LOGICAL, MPI_COMM_WORLD, ierr)
         call MPI_ALLGATHERV(ref_local, nk_loc, MPI_INTEGER, ref_global, recv_counts, displs, &
                             MPI_INTEGER, MPI_COMM_WORLD, ierr)
#endif
      end if

      ! Count refined paired k-points: paired cell -> r^3 pairs; TRIM cell -> (r^3 + 1)/2 (center unpaired if r odd).
      nhalf = (r**3 + 1)/2
      n_sub = 0
      n_ref_cells = 0
      do ik = 1, n_total
         if (ref_global(ik) == 1) then
            n_ref_cells = n_ref_cells + 1
            n_sub = n_sub + merge(r**3, nhalf, pair_all(ik))
         else
            n_sub = n_sub + 1
         end if
      end do

      allocate (k_ref(3, n_sub), wk_ref(n_sub), pair_ref(n_sub))
      ipos = 0
      do ik = 1, n_total
         k0 = k_all(:, ik)
         w0 = wk_all(ik)
         p0 = pair_all(ik)
         if (ref_global(ik) == 0) then
            ipos = ipos + 1
            k_ref(:, ipos) = k0
            wk_ref(ipos) = w0
            pair_ref(ipos) = p0
         else
            wsub = w0/real(r**3, rp)
            idx = 0
            do iz = 1, r
               shift(3) = real(2*iz - r - 1, rp)/real(2*r*nk_mesh(3), rp)
               do iy = 1, r
                  shift(2) = real(2*iy - r - 1, rp)/real(2*r*nk_mesh(2), rp)
                  do ix = 1, r
                     shift(1) = real(2*ix - r - 1, rp)/real(2*r*nk_mesh(1), rp)
                     idx = idx + 1
                     if (.not. p0 .and. idx > nhalf) cycle
                     ipos = ipos + 1
                     k_ref(:, ipos) = k0 + shift
                     wk_ref(ipos) = wsub
                     if (p0) then
                        pair_ref(ipos) = .true.
                     else
                        ! For odd r, the exact center sub-point (idx == nhalf) is the TRIM point itself (unpaired).
                        pair_ref(ipos) = .not. (mod(r, 2) == 1 .and. idx == nhalf)
                     end if
                  end do
               end do
            end do
         end if
      end do

      call g_parallel_context%split_range(n_sub, first, last, count)
      this%k_local = k_ref(:, first:last)
      this%wk_local = wk_ref(first:last)
      this%paired_local = pair_ref(first:last)
      this%cache_hk = .false.
      if (allocated(this%hk_cache)) deallocate (this%hk_cache)
      if (allocated(this%hmk_cache)) deallocate (this%hmk_cache)
      if (rank == 0) call g_logger%info('bdg: fs_refine='//int2str(r)//' refined '//int2str(n_ref_cells)//'/'// &
                                        int2str(n_total)//' coarse cells -> '//int2str(n_sub)//' paired k-points', &
                                        __FILE__, __LINE__)
   end subroutine source_refine_fermi_surface

   !> @brief Cache H(k) and H(-k) in cubic orbitals on this rank if memory stays within 512 MB/rank.
   subroutine source_enable_hk_cache(this)
      class(bdg_reciprocal_source), intent(inout) :: this
      integer :: n, nk, ik
      integer(int64) :: bytes_needed
      integer(int64), parameter :: max_cache_bytes = 512_int64*1024_int64*1024_int64

      if (this%cache_hk) return
      n = size(this%site_of)
      nk = size(this%wk_local)
      bytes_needed = 2_int64*int(nk, int64)*int(n, int64)*int(n, int64)*16_int64
      if (bytes_needed > max_cache_bytes) return
      allocate (this%hk_cache(n, n, nk), this%hmk_cache(n, n, nk))
      do ik = 1, nk
         call this%reciprocal%build_hamiltonian_at_kpoint(this%k_local(:, ik), this%hk_cache(:, :, ik))
         call this%reciprocal%build_hamiltonian_at_kpoint(-this%k_local(:, ik), this%hmk_cache(:, :, ik))
         call bdg_to_cubic(this%hk_cache(:, :, ik))
         call bdg_to_cubic(this%hmk_cache(:, :, ik))
      end do
      this%cache_hk = .true.
   end subroutine source_enable_hk_cache

   !> @brief Normal-state electron count N_normal from n x n H(k) eigenvalues (eigenvalues only, MPI-summed).
   real(rp) function source_normal_electrons(this, mu, kT) result(ntot)
      class(bdg_reciprocal_source), intent(in) :: this
      real(rp), intent(in) :: mu, kT
      complex(rp), allocatable :: hk(:, :), work(:)
      real(rp), allocatable :: evals(:), rwork(:)
      complex(rp) :: wquery(1)
      integer :: n, nk, ik, m, lwork, info
      external :: zheev

      n = size(this%site_of)
      nk = size(this%wk_local)
      allocate (hk(n, n), evals(n), rwork(max(1, 3*n - 2)))
      call zheev('N', 'U', n, hk, n, evals, wquery, -1, rwork, info)
      lwork = max(1, int(real(wquery(1), rp)))
      allocate (work(lwork))
      ntot = 0.0_rp
      do ik = 1, nk
         if (this%cache_hk) then
            hk = this%hk_cache(:, :, ik)
         else
            call this%reciprocal%build_hamiltonian_at_kpoint(this%k_local(:, ik), hk)
         end if
         call zheev('N', 'U', n, hk, n, evals, work, lwork, rwork, info)
         if (info /= 0) call g_logger%fatal('[bdg.source_normal_electrons]: zheev failed with info='//int2str(info), &
                                            __FILE__, __LINE__)
         do m = 1, n
            ntot = ntot + this%wk_local(ik)*fermi_dirac_occupation(evals(m), mu, kT)
         end do
         if (this%paired_local(ik)) then
            if (this%cache_hk) then
               hk = this%hmk_cache(:, :, ik)
            else
               call this%reciprocal%build_hamiltonian_at_kpoint(-this%k_local(:, ik), hk)
            end if
            call zheev('N', 'U', n, hk, n, evals, work, lwork, rwork, info)
            if (info /= 0) call g_logger%fatal('[bdg.source_normal_electrons]: zheev failed with info='//int2str(info), &
                                               __FILE__, __LINE__)
            do m = 1, n
               ntot = ntot + this%wk_local(ik)*fermi_dirac_occupation(evals(m), mu, kT)
            end do
         end if
      end do
#ifdef USE_MPI
      if (numprocs > 1) call MPI_ALLREDUCE(MPI_IN_PLACE, ntot, 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
#endif
   end function source_normal_electrons

   subroutine source_hk(this, ik, hk, hmk)
      class(bdg_reciprocal_source), intent(in) :: this
      integer, intent(in) :: ik
      complex(rp), intent(out) :: hk(:, :), hmk(:, :)

      if (this%cache_hk) then
         hk = this%hk_cache(:, :, ik)
         hmk = this%hmk_cache(:, :, ik)
      else
         call this%reciprocal%build_hamiltonian_at_kpoint(this%k_local(:, ik), hk)
         call this%reciprocal%build_hamiltonian_at_kpoint(-this%k_local(:, ik), hmk)
         call bdg_to_cubic(hk)
         call bdg_to_cubic(hmk)
      end if
   end subroutine source_hk

   !> @brief Converts H from complex harmonics to real cubic orbitals, one norb x norb block at a time.
   subroutine bdg_to_cubic(h)
      complex(rp), intent(inout) :: h(:, :)
      integer :: p, q

      do q = 0, size(h, 2) - norb, norb
         do p = 0, size(h, 1) - norb, norb
            call hcpx(h(p + 1:p + norb, q + 1:q + norb), 'sph2cart')
         end do
      end do
   end subroutine bdg_to_cubic

   subroutine source_reduce(this, chi, nel)
      class(bdg_reciprocal_source), intent(in) :: this
      complex(rp), intent(inout) :: chi(:, :)
      real(rp), intent(inout) :: nel(2)

#ifdef USE_MPI
      if (numprocs > 1) then
         call MPI_ALLREDUCE(MPI_IN_PLACE, chi, size(chi), MPI_DOUBLE_COMPLEX, MPI_SUM, MPI_COMM_WORLD, ierr)
         call MPI_ALLREDUCE(MPI_IN_PLACE, nel, 2, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
      end if
#endif
   end subroutine source_reduce

   subroutine source_reduce_scalar(this, val)
      class(bdg_reciprocal_source), intent(in) :: this
      real(rp), intent(inout) :: val

#ifdef USE_MPI
      if (numprocs > 1) call MPI_ALLREDUCE(MPI_IN_PLACE, val, 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
#endif
   end subroutine source_reduce_scalar

   subroutine source_write_state_header(this)
      class(bdg_reciprocal_source), intent(in) :: this

      call bdg_write_state_header(this%reciprocal%lattice%ntype)
   end subroutine source_write_state_header

   subroutine source_report(this, iter, dmax, delta, chi, nel)
      class(bdg_reciprocal_source), intent(in) :: this
      integer, intent(in) :: iter
      real(rp), intent(in) :: dmax, nel(2)
      complex(rp), intent(in) :: delta(:, :), chi(:, :)

      call bdg_write_state_row(iter, dmax, sum(nel) - this%n_normal, delta, chi, this%type_of, &
                               this%reciprocal%lattice%ntype)
   end subroutine source_report

   !> @brief Rank 0 creates/replaces bdg_state.dat with its column header.
   subroutine bdg_write_state_header(ntype)
      integer, intent(in) :: ntype
      integer :: funit, t, l, nl
      character(len=32) :: tag
      character(len=:), allocatable :: header

      if (rank /= 0) return
      nl = lmax_basis + 1
      header = '# iter max_dDelta[Ry] N-N_normal[e]'
      do t = 1, ntype
         do l = 0, nl - 1
            write (tag, '(a,i0,a,i0)') ' |Delta|[Ry]_t', t, '_l', l
            header = header//trim(tag)
            write (tag, '(a,i0,a,i0)') ' |chi|_t', t, '_l', l
            header = header//trim(tag)
         end do
      end do
      open (newunit=funit, file='bdg_state.dat', action='write', status='replace')
      write (funit, '(a)') header
      close (funit)
   end subroutine bdg_write_state_header

   !> @brief Rank 0 appends: iteration, max|dDelta|, N - N_normal, then |Delta_l| and |chi_l| per type and l
   !>        (orbital and site average; n/a for a type without sites). Iteration 1 rewrites the header.
   subroutine bdg_write_state_row(iter, dmax, dn, delta, chi, type_of, ntype)
      integer, intent(in) :: iter, type_of(:), ntype
      real(rp), intent(in) :: dmax, dn
      complex(rp), intent(in) :: delta(:, :), chi(:, :)
      integer :: funit, t, l, i, L1, nl, count
      real(rp) :: dsum, csum

      if (rank /= 0) return
      nl = lmax_basis + 1
      if (iter == 1) call bdg_write_state_header(ntype)
      open (newunit=funit, file='bdg_state.dat', action='write', status='old', position='append')
      write (funit, '(i6,2es24.16)', advance='no') iter, dmax, dn
      do t = 1, ntype
         do l = 0, nl - 1
            dsum = 0.0_rp
            csum = 0.0_rp
            count = 0
            do i = 1, size(type_of)
               if (type_of(i) /= t) cycle
               do L1 = l*l + 1, (l + 1)**2
                  dsum = dsum + abs(delta(L1, i))
                  csum = csum + abs(chi(L1, i))
                  count = count + 1
               end do
            end do
            if (count > 0) then
               write (funit, '(2es24.16)', advance='no') dsum/count, csum/count
            else
               write (funit, '(2a24)', advance='no') 'n/a', 'n/a'
            end if
         end do
      end do
      write (funit, '(a)') ''
      close (funit)
   end subroutine bdg_write_state_row

   !> @brief K(L, Lp, t) = lambda(l(L)+1, l(Lp)+1, t)/ry2ev, with L in the order s, p (3), d (5), f (7).
   subroutine bdg_kmat_from_lambda(lambda, kmat)
      real(rp), intent(in) :: lambda(:, :, :)
      real(rp), intent(out) :: kmat(:, :, :)
      integer :: i, j, l, l_of(size(kmat, 1))

      do l = 0, size(lambda, 1) - 1
         l_of(l*l + 1:min((l + 1)**2, size(kmat, 1))) = l
      end do
      do j = 1, size(kmat, 2)
         do i = 1, size(kmat, 1)
            kmat(i, j, :) = lambda(l_of(i) + 1, l_of(j) + 1, :)/ry2ev
         end do
      end do
   end subroutine bdg_kmat_from_lambda

   function constructor(reciprocal_obj) result(obj)
      type(bdg) :: obj
      type(reciprocal), target, intent(inout) :: reciprocal_obj

      obj%reciprocal => reciprocal_obj
      obj%lattice => reciprocal_obj%lattice
      call obj%restore_to_default()
      call obj%build_from_file()
   end function constructor

   subroutine restore_to_default(this)
      class(bdg), intent(inout) :: this

      this%delta_seed = 1.0e-3_rp/ry2ev
      this%delta_file = ''
      this%mix = 0.3_rp
      this%tol = 1.0e-6_rp/ry2ev
      this%tol_rel = 1.0e-5_rp
      this%anderson_m = 0
      this%max_iter = 50
      this%dos_window = 0.01_rp/ry2ev
      this%n_dos = 401
      this%dos_sigma = 1.0e-4_rp/ry2ev
      this%fs_refine = 1
      this%fs_window = 0.1_rp/ry2ev
      this%solver = 'kspace'
      this%cheb_moments = 0
      this%cheb_kernel = 'jackson'
      this%cheb_scale = 0.0_rp
      this%adjust_mu = .false.
      this%write_triplet = .false.
      this%find_tc = .false.
      this%tc_min = 0.1_rp
      this%tc_max = 100.0_rp
      this%tc_tol = 1.0e-3_rp
   end subroutine restore_to_default

   subroutine build_from_file(this)
      class(bdg), intent(inout) :: this

      integer :: iostatus, funit, l1, l2, itype, n_orb_blk

      include 'include_codes/namelists/bdg.f90'

      n_orb_blk = (lmax_basis + 1)**2
      allocate (lambda(lmax_basis + 1, lmax_basis + 1, this%lattice%ntype))
      allocate (k_orb_scale(n_orb_blk, this%lattice%ntype))
      lambda = 0.0_rp
      k_orb_scale = 1.0_rp
      delta_seed = this%delta_seed*ry2ev
      delta_file = this%delta_file
      mix = this%mix
      tol = this%tol*ry2ev
      tol_rel = this%tol_rel
      anderson_m = this%anderson_m
      max_iter = this%max_iter
      dos_window = this%dos_window*ry2ev
      n_dos = this%n_dos
      dos_sigma = this%dos_sigma*ry2ev
      fs_refine = this%fs_refine
      fs_window = this%fs_window*ry2ev
      solver = this%solver
      cheb_moments = this%cheb_moments
      cheb_kernel = this%cheb_kernel
      cheb_scale = this%cheb_scale
      adjust_mu = this%adjust_mu
      write_triplet = this%write_triplet
      find_tc = this%find_tc
      tc_min = this%tc_min
      tc_max = this%tc_max
      tc_tol = this%tc_tol

      open (newunit=funit, file=this%lattice%control%fname, action='read', iostat=iostatus, status='old')
      if (iostatus /= 0) then
         call g_logger%fatal('file '//trim(this%lattice%control%fname)//' not found', __FILE__, __LINE__)
      end if
      read (funit, nml=bdg, iostat=iostatus)
      if (iostatus /= 0 .and. .not. is_iostat_end(iostatus)) then
         call g_logger%fatal('error while reading namelist bdg, iostat = '//int2str(iostatus), __FILE__, __LINE__)
      end if
      close (funit)

      if (mix <= 0.0_rp .or. tol <= 0.0_rp .or. tol_rel < 0.0_rp .or. anderson_m < 0 .or. max_iter < 0 .or. &
          n_dos < 1 .or. dos_window <= 0.0_rp .or. dos_sigma <= 0.0_rp .or. fs_refine < 1 .or. fs_window <= 0.0_rp .or. &
          cheb_moments < 0 .or. cheb_scale < 0.0_rp .or. tc_min <= 0.0_rp .or. tc_max <= tc_min .or. tc_tol <= 0.0_rp .or. &
          any(k_orb_scale < 0.0_rp)) then
         call g_logger%fatal( &
            'bdg: invalid numeric parameter in &bdg namelist', __FILE__, __LINE__)
      end if
      if (trim(adjustl(solver)) /= 'kspace' .and. trim(adjustl(solver)) /= 'chebyshev') then
         call g_logger%fatal('bdg: solver must be "kspace" or "chebyshev", got "'//trim(solver)//'"', __FILE__, __LINE__)
      end if
      if (cheb_moments > 0 .and. (cheb_moments < 4 .or. mod(cheb_moments, 2) /= 0)) then
         call g_logger%fatal('bdg: cheb_moments must be 0 (auto) or an even integer >= 4', __FILE__, __LINE__)
      end if
      if (trim(adjustl(cheb_kernel)) /= 'jackson' .and. trim(adjustl(cheb_kernel)) /= 'lorentz' .and. &
          trim(adjustl(cheb_kernel)) /= 'none') then
         call g_logger%fatal('bdg: cheb_kernel must be "jackson", "lorentz", or "none"', __FILE__, __LINE__)
      end if
      do itype = 1, size(lambda, 3)
         do l2 = 1, size(lambda, 2)
            do l1 = l2 + 1, size(lambda, 1)
               if (abs(lambda(l1, l2, itype) - lambda(l2, l1, itype)) > 1.0e-12_rp) then
                  call g_logger%fatal('bdg: lambda(l, lp, t) must be symmetric in (l, lp)', __FILE__, __LINE__)
               end if
            end do
         end do
      end do
      if (delta_seed == 0.0_rp .and. len_trim(delta_file) == 0 .and. max_iter > 0 .and. any(lambda /= 0.0_rp)) then
         if (rank == 0) call g_logger%warning('bdg: delta_seed = 0 with no delta_file; Delta will remain identically zero', &
                                              __FILE__, __LINE__)
      end if
      this%delta_seed = delta_seed/ry2ev
      this%delta_file = delta_file
      this%mix = mix
      this%tol = tol/ry2ev
      this%tol_rel = tol_rel
      this%anderson_m = anderson_m
      this%max_iter = max_iter
      this%dos_window = dos_window/ry2ev
      this%n_dos = n_dos
      this%dos_sigma = dos_sigma/ry2ev
      this%fs_refine = fs_refine
      this%fs_window = fs_window/ry2ev
      this%solver = trim(adjustl(solver))
      this%cheb_moments = cheb_moments
      this%cheb_kernel = trim(adjustl(cheb_kernel))
      this%cheb_scale = cheb_scale
      this%adjust_mu = adjust_mu
      this%write_triplet = write_triplet
      this%find_tc = find_tc
      this%tc_min = tc_min
      this%tc_max = tc_max
      this%tc_tol = tc_tol
      allocate (this%kmat(n_orb_blk, n_orb_blk, size(lambda, 3)))
      call bdg_kmat_from_lambda(lambda, this%kmat)
      ! Apply optional per-orbital scaling s(L,t) * K(L,Lp,t) * s(Lp,t) (preserves symmetry)
      do itype = 1, size(lambda, 3)
         do l2 = 1, n_orb_blk
            do l1 = 1, n_orb_blk
               this%kmat(l1, l2, itype) = k_orb_scale(l1, itype)*this%kmat(l1, l2, itype)*k_orb_scale(l2, itype)
            end do
         end do
      end do
   end subroutine build_from_file

   !> @brief Maps each spin-up state a to its spin-down partner (same site and orbital); 0 for spin-down states.
   subroutine build_partner_map(site_of, orb_of, spin_of, partner_of)
      integer, intent(in) :: site_of(:), orb_of(:), spin_of(:)
      integer, intent(out) :: partner_of(:)
      integer :: n, a, b

      n = size(site_of)
      partner_of = 0
      do a = 1, n
         if (spin_of(a) /= 1) cycle
         do b = 1, n
            if (spin_of(b) == 2 .and. site_of(b) == site_of(a) .and. orb_of(b) == orb_of(a)) then
               partner_of(a) = b
               exit
            end if
         end do
         if (partner_of(a) == 0) call g_logger%fatal( &
            'bdg: spin-up state '//int2str(a)//' has no spin-down partner', __FILE__, __LINE__)
      end do
   end subroutine build_partner_map

   !> @brief Builds H_BdG(k) (2 nmat x 2 nmat) from H(k), H(-k), mu and Delta(norb, nsite).
   subroutine bdg_assemble(hk, hmk, mu, delta, site_of, orb_of, spin_of, hbdg)
      complex(rp), intent(in) :: hk(:, :), hmk(:, :), delta(:, :)
      real(rp), intent(in) :: mu
      integer, intent(in) :: site_of(:), orb_of(:), spin_of(:)
      complex(rp), intent(out) :: hbdg(:, :)
      integer :: n, a, b, partner_of(size(site_of))

      n = size(hk, 1)
      call build_partner_map(site_of, orb_of, spin_of, partner_of)
      hbdg = (0.0_rp, 0.0_rp)
      hbdg(1:n, 1:n) = hk
      hbdg(n + 1:2*n, n + 1:2*n) = -conjg(hmk)
      do a = 1, n
         hbdg(a, a) = hbdg(a, a) - mu
         hbdg(n + a, n + a) = hbdg(n + a, n + a) + mu
         b = partner_of(a)
         if (b == 0) cycle
         hbdg(a, n + b) = delta(orb_of(a), site_of(a))
         hbdg(b, n + a) = -delta(orb_of(a), site_of(a))
         hbdg(n + b, a) = conjg(delta(orb_of(a), site_of(a)))
         hbdg(n + a, b) = -conjg(delta(orb_of(a), site_of(a)))
      end do
   end subroutine bdg_assemble

   !> @brief Adds one k point (weight wk) to chi(norb, nsite) and to the electron counts nel(2) = (up, dn).
   !> @details When ph_pair is .true., also adds the particle-hole conjugate -k contribution (same weight wk).
   subroutine bdg_accumulate(evals, evecs, wk, kT, site_of, orb_of, spin_of, chi, nel, ph_pair)
      real(rp), intent(in) :: evals(:), wk, kT
      complex(rp), intent(in) :: evecs(:, :)
      integer, intent(in) :: site_of(:), orb_of(:), spin_of(:)
      complex(rp), intent(inout) :: chi(:, :)
      real(rp), intent(inout) :: nel(2)
      logical, intent(in), optional :: ph_pair
      integer :: n, a, b, m, partner_of(size(site_of))
      real(rp) :: f
      logical :: pair

      pair = .false.
      if (present(ph_pair)) pair = ph_pair
      n = size(site_of)
      call build_partner_map(site_of, orb_of, spin_of, partner_of)
      do m = 1, size(evals)
         f = fermi_dirac_occupation(evals(m), 0.0_rp, kT)
         do a = 1, n
            nel(spin_of(a)) = nel(spin_of(a)) + wk*f*abs(evecs(a, m))**2
            if (pair) nel(spin_of(a)) = nel(spin_of(a)) + wk*(1.0_rp - f)*abs(evecs(n + a, m))**2
            b = partner_of(a)
            if (b == 0) cycle
            if (pair) then
               chi(orb_of(a), site_of(a)) = chi(orb_of(a), site_of(a)) &
                                            + wk*(evecs(a, m)*conjg(evecs(n + b, m)) &
                                                  - evecs(b, m)*conjg(evecs(n + a, m)))*(1.0_rp - f)
            else
               chi(orb_of(a), site_of(a)) = chi(orb_of(a), site_of(a)) &
                                            + wk*evecs(a, m)*conjg(evecs(n + b, m))*(1.0_rp - f)
            end if
         end do
      end do
   end subroutine bdg_accumulate

   !> @brief Adds one k point (weight wk) to the DOS per type: dos(ie, t) += wk sum_n sum_{a in t} |u_{a,n}|^2 g(energies(ie) - E_n).
   !> @details u = evecs(1:nmat, :) is the electron part, g the normalized Gaussian of width sigma. evals and energies
   !>          are measured from mu, in the same units as sigma. When ph_pair is .true., also adds the hole-conjugate
   !>          contribution |v_{a,n}|^2 g(energies(ie) + E_n).
   subroutine bdg_dos_accumulate(evals, evecs, wk, energies, sigma, site_of, type_of, dos, ph_pair)
      real(rp), intent(in) :: evals(:), wk, energies(:), sigma
      complex(rp), intent(in) :: evecs(:, :)
      integer, intent(in) :: site_of(:), type_of(:)
      real(rp), intent(inout) :: dos(:, :)
      logical, intent(in), optional :: ph_pair
      integer :: m, a, t, ne_blk
      real(rp) :: wt(size(dos, 2)), g(size(energies)), inv_norm, e_lo, e_hi
      logical :: pair

      pair = .false.
      if (present(ph_pair)) pair = ph_pair
      ne_blk = size(site_of)
      inv_norm = 1.0_rp/(sigma*sqrt(2.0_rp*pi))
      e_lo = minval(energies) - 10.0_rp*sigma
      e_hi = maxval(energies) + 10.0_rp*sigma
      do m = 1, size(evals)
         if (evals(m) >= e_lo .and. evals(m) <= e_hi) then
            wt = 0.0_rp
            do a = 1, ne_blk
               t = type_of(site_of(a))
               wt(t) = wt(t) + abs(evecs(a, m))**2
            end do
            g = exp(-0.5_rp*((energies - evals(m))/sigma)**2)*inv_norm
            do t = 1, size(dos, 2)
               dos(:, t) = dos(:, t) + wk*wt(t)*g
            end do
         end if
         if (pair .and. -evals(m) >= e_lo .and. -evals(m) <= e_hi) then
            wt = 0.0_rp
            do a = 1, ne_blk
               t = type_of(site_of(a))
               wt(t) = wt(t) + abs(evecs(ne_blk + a, m))**2
            end do
            g = exp(-0.5_rp*((energies + evals(m))/sigma)**2)*inv_norm
            do t = 1, size(dos, 2)
               dos(:, t) = dos(:, t) + wk*wt(t)*g
            end do
         end if
      end do
   end subroutine bdg_dos_accumulate

   !> @brief Gap equation: delta(:, i) = K(type_of(i)) chi(:, i), with kmat(norb, norb, ntype) in Ry.
   subroutine bdg_gap(kmat, type_of, chi, delta)
      real(rp), intent(in) :: kmat(:, :, :)
      integer, intent(in) :: type_of(:)
      complex(rp), intent(in) :: chi(:, :)
      complex(rp), intent(out) :: delta(:, :)
      integer :: i

      do i = 1, size(type_of)
         delta(:, i) = matmul(kmat(:, :, type_of(i)), chi(:, i))
      end do
   end subroutine bdg_gap

   !> @brief One Anderson-acceleration step on packed real vector x with residual f = g(x) - x.
   !> @details Solves min ||f - dF*gamma||_2 via SVD (dgelss, rcond = 1e-12) so rank-deficient histories
   !>          (e.g. degenerate shells or small residuals) do not amplify round-off; falls back to linear mixing on error.
   subroutine anderson_step(x, f, hist_x, hist_f, n_hist, m_max, beta, x_next)
      real(rp), intent(in) :: x(:), f(:), beta
      real(rp), intent(inout) :: hist_x(:, :), hist_f(:, :)
      integer, intent(inout) :: n_hist
      integer, intent(in) :: m_max
      real(rp), intent(out) :: x_next(:)
      real(rp), allocatable :: dx(:, :), df(:, :), df_svd(:, :), bvec(:), sval(:), work(:)
      real(rp) :: wquery(1)
      integer :: nv, mk, ldb, j, lwork, rank_svd, info
      external :: dgelss

      nv = size(x)
      if (m_max <= 0) then
         x_next = x + beta*f
         return
      end if

      mk = min(n_hist, m_max)
      if (mk == 0) then
         x_next = x + beta*f
      else
         ldb = max(nv, mk)
         allocate (dx(nv, mk), df(nv, mk), df_svd(nv, mk), bvec(ldb), sval(min(nv, mk)))
         do j = 1, mk
            dx(:, j) = x - hist_x(:, j)
            df(:, j) = f - hist_f(:, j)
         end do
         df_svd = df
         bvec = 0.0_rp
         bvec(1:nv) = f
         call dgelss(nv, mk, 1, df_svd, nv, bvec, ldb, sval, 1.0e-12_rp, rank_svd, wquery, -1, info)
         lwork = max(1, int(wquery(1)))
         allocate (work(lwork))
         call dgelss(nv, mk, 1, df_svd, nv, bvec, ldb, sval, 1.0e-12_rp, rank_svd, work, lwork, info)
         if (info == 0 .and. rank_svd > 0) then
            x_next = (x - matmul(dx, bvec(1:mk))) + beta*(f - matmul(df, bvec(1:mk)))
         else
            x_next = x + beta*f
         end if
      end if

      ! Push (x, f) into history ring (newest at column 1).
      if (n_hist < m_max) n_hist = n_hist + 1
      do j = n_hist, 2, -1
         hist_x(:, j) = hist_x(:, j - 1)
         hist_f(:, j) = hist_f(:, j - 1)
      end do
      hist_x(:, 1) = x
      hist_f(:, 1) = f
   end subroutine anderson_step

   !> @brief Solves the reduced n x n collinear Nambu block (c_{k,up}, c^dag_{-k,dn}) and accumulates chi, nel, and eigenpairs.
   subroutine solve_collinear_block(src, ik, hk, hmk, mu, kT, wk, delta, site_of, orb_of, up_idx, dn_idx, &
                                    hred, evals_n, work_n, lwork_n, rwork_n, chi, nel)
      class(bdg_hamiltonian_source), intent(inout) :: src
      integer, intent(in) :: ik, site_of(:), orb_of(:), up_idx(:), dn_idx(:), lwork_n
      complex(rp), intent(in) :: hk(:, :), hmk(:, :), delta(:, :)
      real(rp), intent(in) :: mu, kT, wk
      complex(rp), intent(inout) :: hred(:, :), work_n(:), chi(:, :)
      real(rp), intent(inout) :: evals_n(:), rwork_n(:), nel(2)
      integer :: nh, n, j, l, m, a, info
      real(rp) :: f
      external :: zheev

      nh = size(up_idx)
      n = 2*nh
      hred = (0.0_rp, 0.0_rp)
      do l = 1, nh
         do j = 1, nh
            hred(j, l) = hk(up_idx(j), up_idx(l))
            hred(nh + j, nh + l) = -conjg(hmk(dn_idx(j), dn_idx(l)))
         end do
      end do
      do j = 1, nh
         a = up_idx(j)
         hred(j, j) = hred(j, j) - mu
         hred(nh + j, nh + j) = hred(nh + j, nh + j) + mu
         hred(j, nh + j) = delta(orb_of(a), site_of(a))
         hred(nh + j, j) = conjg(delta(orb_of(a), site_of(a)))
      end do
      call zheev('V', 'U', n, hred, n, evals_n, work_n, lwork_n, rwork_n, info)
      if (info /= 0) call g_logger%fatal('[bdg.solve_collinear_block]: zheev failed with info='//int2str(info), &
                                         __FILE__, __LINE__)
      call src%eigenpairs(ik, evals_n, hred, ph_pair=.true.)
      do m = 1, n
         f = fermi_dirac_occupation(evals_n(m), 0.0_rp, kT)
         do j = 1, nh
            a = up_idx(j)
            nel(1) = nel(1) + wk*f*abs(hred(j, m))**2
            nel(2) = nel(2) + wk*(1.0_rp - f)*abs(hred(nh + j, m))**2
            chi(orb_of(a), site_of(a)) = chi(orb_of(a), site_of(a)) &
                                         + wk*hred(j, m)*conjg(hred(nh + j, m))*(1.0_rp - f)
         end do
      end do
   end subroutine solve_collinear_block

   !> @brief Self-consistent loop in Delta: pass over all k, gap equation, linear or Anderson mixing.
   !> @details max_iter = 0 does one pass at the given delta and leaves delta unchanged. chi and nel are those of
   !>          the last pass; dmax is max|delta_new - delta_old| of the last iteration.
   !>          Optional anderson_m > 0 enables Anderson acceleration (default 0 = linear).
   !>          Stopping rule: bdg_converged; optional converged returns it for the last iteration.
   !>          Optional paired(ik) = .true. indicates k_ik represents both k and -k (each with weight wk(ik)).
   subroutine bdg_iterate(src, wk, mu, kT, kmat, type_of, site_of, orb_of, spin_of, mix, tol, max_iter, &
                          delta, chi, nel, niter, dmax, anderson_m, tol_rel, paired, use_gpu, adjust_mu, n_target, mu_out, &
                          converged)
      class(bdg_hamiltonian_source), intent(inout) :: src
      real(rp), intent(in) :: wk(:), mu, kT, kmat(:, :, :), mix, tol
      integer, intent(in) :: type_of(:), site_of(:), orb_of(:), spin_of(:), max_iter
      complex(rp), intent(inout) :: delta(:, :)
      complex(rp), intent(out) :: chi(:, :)
      real(rp), intent(out) :: nel(2), dmax
      integer, intent(out) :: niter
      integer, intent(in), optional :: anderson_m
      real(rp), intent(in), optional :: tol_rel
      logical, intent(in), optional :: paired(:)
      logical, intent(in), optional :: use_gpu
      logical, intent(in), optional :: adjust_mu
      real(rp), intent(in), optional :: n_target
      real(rp), intent(out), optional :: mu_out
      logical, intent(out), optional :: converged
      integer, parameter :: gpu_chunk_max = 256
      complex(rp), allocatable :: hk(:, :), hmk(:, :), hbdg(:, :), hred(:, :), delta_new(:, :), work(:), work_n(:)
      complex(rp), allocatable :: h_batch(:, :, :), evecs_batch(:, :, :)
      real(rp), allocatable :: evals(:), evals_n(:), evals_batch(:, :), rwork(:), rwork_n(:)
      real(rp), allocatable :: xvec(:), fvec(:), xnext(:), hist_x(:, :), hist_f(:, :)
      integer, allocatable :: partner_of(:), up_idx(:), dn_idx(:)
      type(bdg_gpu_context) :: gpu_ctx
      complex(rp) :: wquery(1)
      real(rp) :: trel, dnorm, spin_offdiag, mu_curr, n_tgt, nel_tmp(2)
      integer :: n, n2, nh, nd, ik, ik0, ib, chunk, a, j, l, lwork, lwork_n, info, m_and, n_hist
      logical :: conv, is_pair, is_collinear, batch_mode, do_mu
      external :: zheev

      n = size(site_of)
      n2 = 2*n
      nd = size(delta)
      m_and = 0
      if (present(anderson_m)) m_and = max(0, anderson_m)
      trel = 0.0_rp
      if (present(tol_rel)) trel = max(0.0_rp, tol_rel)
      batch_mode = .false.
      if (present(use_gpu)) batch_mode = use_gpu
      if (batch_mode) then
         call bdg_gpu_init(gpu_ctx, .true.)
         batch_mode = gpu_ctx%active
      end if
      mu_curr = mu
      conv = .false.
      do_mu = .false.
      if (present(adjust_mu) .and. present(n_target)) then
         do_mu = adjust_mu
         n_tgt = n_target
      end if

      allocate (partner_of(n))
      call build_partner_map(site_of, orb_of, spin_of, partner_of)
      nh = count(partner_of > 0)
      allocate (up_idx(nh), dn_idx(nh))
      j = 0
      do a = 1, n
         if (partner_of(a) > 0) then
            j = j + 1
            up_idx(j) = a
            dn_idx(j) = partner_of(a)
         end if
      end do

      allocate (hk(n, n), hmk(n, n), hbdg(n2, n2), evals(n2), delta_new(size(delta, 1), size(delta, 2)))
      allocate (rwork(max(1, 3*n2 - 2)))
      call zheev('V', 'U', n2, hbdg, n2, evals, wquery, -1, rwork, info)
      lwork = max(1, int(real(wquery(1), rp)))
      allocate (work(lwork))

      if (batch_mode) then
         chunk = min(gpu_chunk_max, max(1, size(wk)))
         allocate (h_batch(n2, n2, chunk), evals_batch(n2, chunk), evecs_batch(n2, n2, chunk))
      else if (2*nh == n) then
         allocate (hred(n, n), evals_n(n), rwork_n(max(1, 3*n - 2)))
         call zheev('V', 'U', n, hred, n, evals_n, wquery, -1, rwork_n, info)
         lwork_n = max(1, int(real(wquery(1), rp)))
         allocate (work_n(lwork_n))
      end if

      if (m_and > 0) allocate (xvec(2*nd), fvec(2*nd), xnext(2*nd), hist_x(2*nd, m_and), hist_f(2*nd, m_and))
      niter = 0
      n_hist = 0
      dmax = 0.0_rp
      do
         chi = (0.0_rp, 0.0_rp)
         nel = 0.0_rp
         if (batch_mode) then
            do ik0 = 1, size(wk), gpu_chunk_max
               chunk = min(gpu_chunk_max, size(wk) - ik0 + 1)
               do ib = 1, chunk
                  ik = ik0 + ib - 1
                  call src%hk(ik, hk, hmk)
                  call bdg_assemble(hk, hmk, mu_curr, delta, site_of, orb_of, spin_of, h_batch(:, :, ib))
               end do
               call bdg_gpu_solve_batch(gpu_ctx, n2, chunk, h_batch(:, :, 1:chunk), &
                                        evals_batch(:, 1:chunk), evecs_batch(:, :, 1:chunk))
               do ib = 1, chunk
                  ik = ik0 + ib - 1
                  is_pair = .false.
                  if (present(paired)) is_pair = paired(ik)
                  call src%eigenpairs(ik, evals_batch(:, ib), evecs_batch(:, :, ib), ph_pair=is_pair)
                  call bdg_accumulate(evals_batch(:, ib), evecs_batch(:, :, ib), wk(ik), kT, &
                                      site_of, orb_of, spin_of, chi, nel, ph_pair=is_pair)
               end do
            end do
         else
            do ik = 1, size(wk)
               is_pair = .false.
               if (present(paired)) is_pair = paired(ik)
               call src%hk(ik, hk, hmk)
               is_collinear = .false.
               if (2*nh == n) then
                  spin_offdiag = 0.0_rp
                  do l = 1, nh
                     do j = 1, nh
                        spin_offdiag = max(spin_offdiag, abs(hk(up_idx(j), dn_idx(l))), abs(hmk(up_idx(j), dn_idx(l))))
                     end do
                  end do
                  is_collinear = (spin_offdiag <= 1.0e-15_rp)
               end if
               if (is_collinear) then
                  call solve_collinear_block(src, ik, hk, hmk, mu_curr, kT, wk(ik), delta, site_of, orb_of, up_idx, dn_idx, &
                                             hred, evals_n, work_n, lwork_n, rwork_n, chi, nel)
                  if (is_pair) then
                     call solve_collinear_block(src, ik, hmk, hk, mu_curr, kT, wk(ik), delta, site_of, orb_of, up_idx, dn_idx, &
                                                hred, evals_n, work_n, lwork_n, rwork_n, chi, nel)
                  end if
               else
                  call bdg_assemble(hk, hmk, mu_curr, delta, site_of, orb_of, spin_of, hbdg)
                  call zheev('V', 'U', n2, hbdg, n2, evals, work, lwork, rwork, info)
                  if (info /= 0) call g_logger%fatal('[bdg.bdg_iterate]: zheev failed with info='//int2str(info), &
                                                     __FILE__, __LINE__)
                  call src%eigenpairs(ik, evals, hbdg, ph_pair=is_pair)
                  call bdg_accumulate(evals, hbdg, wk(ik), kT, site_of, orb_of, spin_of, chi, nel, ph_pair=is_pair)
               end if
            end do
         end if
         call src%reduce(chi, nel)
         if (max_iter == 0) exit
         call bdg_gap(kmat, type_of, chi, delta_new)
         dmax = maxval(abs(delta_new - delta))
         dnorm = maxval(abs(delta_new))
         if (m_and > 0) then
            xvec(1:nd) = reshape(real(delta, rp), [nd])
            xvec(nd + 1:2*nd) = reshape(aimag(delta), [nd])
            fvec(1:nd) = reshape(real(delta_new - delta, rp), [nd])
            fvec(nd + 1:2*nd) = reshape(aimag(delta_new - delta), [nd])
            call anderson_step(xvec, fvec, hist_x, hist_f, n_hist, m_and, mix, xnext)
            delta = reshape(cmplx(xnext(1:nd), xnext(nd + 1:2*nd), rp), shape(delta))
         else
            delta = delta + mix*(delta_new - delta)
         end if
         if (do_mu) then
            if (present(paired)) then
               call bdg_solve_mu(src, wk, kT, site_of, orb_of, spin_of, delta, n_tgt, mu_curr, nel_tmp, paired=paired)
            else
               call bdg_solve_mu(src, wk, kT, site_of, orb_of, spin_of, delta, n_tgt, mu_curr, nel_tmp)
            end if
            nel = nel_tmp
         end if
         niter = niter + 1
         call src%report(niter, dmax, delta, chi, nel)
         conv = bdg_converged(dmax, dnorm, tol, trel)
         if (conv .or. niter >= max_iter) exit
      end do
      if (present(mu_out)) mu_out = mu_curr
      if (present(converged)) converged = conv
      if (batch_mode) call bdg_gpu_destroy(gpu_ctx)
   end subroutine bdg_iterate

   !> @brief SCF stopping rule shared by the k-space and Chebyshev solvers.
   !> @details dmax = max|Delta_new - Delta_old|, dnorm = max|Delta_new| (before mixing). Requires dmax < tol and,
   !>          when tol_rel > 0 and dnorm >= tol, also dmax < tol_rel*dnorm.
   pure logical function bdg_converged(dmax, dnorm, tol, tol_rel)
      real(rp), intent(in) :: dmax, dnorm, tol, tol_rel

      bdg_converged = dmax < tol
      if (tol_rel > 0.0_rp .and. dnorm >= tol) bdg_converged = bdg_converged .and. dmax < tol_rel*dnorm
   end function bdg_converged

   !> @brief Warns when the SCF loop stopped unconverged, or converged with Delta decayed below tol (normal state).
   subroutine bdg_report_convergence(converged, niter, dmax, delta, tol)
      logical, intent(in) :: converged
      integer, intent(in) :: niter
      real(rp), intent(in) :: dmax, tol
      complex(rp), intent(in) :: delta(:, :)

      if (rank /= 0) return
      if (.not. converged) then
         call g_logger%warning('bdg: not converged after '//int2str(niter)//' iterations, max|dDelta| = '// &
                               real2str(dmax, '(ES12.4)')//' Ry', __FILE__, __LINE__)
      else if (maxval(abs(delta)) < tol) then
         call g_logger%warning('bdg: Delta decayed to max|Delta| = '//real2str(maxval(abs(delta)), '(ES12.4)')// &
                               ' Ry < tol; the converged state is normal', __FILE__, __LINE__)
      end if
   end subroutine bdg_report_convergence

   !> @brief Overflow-safe grand potential kernel g(E, kT) = -kT * ln(1 + exp(-E/kT)).
   pure function bdg_grand_pot_term(e, kT) result(g)
      real(rp), intent(in) :: e, kT
      real(rp) :: g, x

      if (kT <= 0.0_rp) then
         g = min(0.0_rp, e)
      else
         x = e/kT
         if (x > 50.0_rp) then
            g = 0.0_rp
         else if (x < -50.0_rp) then
            g = e
         else
            g = -kT*log(1.0_rp + exp(-x))
         end if
      end if
   end function bdg_grand_pot_term

   !> @brief BdG grand potential Omega = 1/2 Tr_e(H - mu) + 1/2 sum g(E_nu, kT) + sum_i Delta_i^H K_{t_i}^+ Delta_i.
   subroutine bdg_grand_potential(src, wk, mu, kT, kmat, type_of, site_of, orb_of, spin_of, delta, omega, paired)
      class(bdg_hamiltonian_source), intent(inout) :: src
      real(rp), intent(in) :: wk(:), mu, kT, kmat(:, :, :)
      integer, intent(in) :: type_of(:), site_of(:), orb_of(:), spin_of(:)
      complex(rp), intent(in) :: delta(:, :)
      real(rp), intent(out) :: omega
      logical, intent(in), optional :: paired(:)
      complex(rp), allocatable :: hk(:, :), hmk(:, :), hbdg(:, :), work(:)
      real(rp), allocatable :: evals(:), rwork(:), k_eig(:, :, :), k_val(:, :), dwork(:)
      complex(rp) :: wquery(1), proj
      real(rp) :: tr_e, qp_sum, om_dc, smax
      integer :: n, n2, norb, nsite, ntype, ik, a, m, s, t, p, lwork, info
      logical :: is_pair
      external :: zheev, dsyev

      n = size(site_of)
      n2 = 2*n
      norb = size(delta, 1)
      nsite = size(delta, 2)
      ntype = size(kmat, 3)
      allocate (hk(n, n), hmk(n, n), hbdg(n2, n2), evals(n2), rwork(max(1, 3*n2 - 2)))
      call zheev('N', 'U', n2, hbdg, n2, evals, wquery, -1, rwork, info)
      lwork = max(1, int(real(wquery(1), rp)))
      allocate (work(lwork))

      qp_sum = 0.0_rp
      do ik = 1, size(wk)
         is_pair = .false.
         if (present(paired)) is_pair = paired(ik)
         call src%hk(ik, hk, hmk)
         tr_e = 0.0_rp
         do a = 1, n
            tr_e = tr_e + real(hk(a, a), rp) - mu
            if (is_pair) tr_e = tr_e + real(hmk(a, a), rp) - mu
         end do
         call bdg_assemble(hk, hmk, mu, delta, site_of, orb_of, spin_of, hbdg)
         call zheev('N', 'U', n2, hbdg, n2, evals, work, lwork, rwork, info)
         if (info /= 0) call g_logger%fatal('[bdg.bdg_grand_potential]: zheev failed with info='//int2str(info), &
                                            __FILE__, __LINE__)
         qp_sum = qp_sum + 0.5_rp*wk(ik)*tr_e
         do m = 1, n2
            qp_sum = qp_sum + 0.5_rp*wk(ik)*bdg_grand_pot_term(evals(m), kT)
            if (is_pair) qp_sum = qp_sum + 0.5_rp*wk(ik)*bdg_grand_pot_term(-evals(m), kT)
         end do
      end do
      call src%reduce_scalar(qp_sum)

      om_dc = 0.0_rp
      if (maxval(abs(delta)) > 0.0_rp) then
         allocate (k_eig(norb, norb, ntype), k_val(norb, ntype), dwork(max(1, 3*norb)))
         do t = 1, ntype
            k_eig(:, :, t) = kmat(:, :, t)
            call dsyev('V', 'U', norb, k_eig(:, :, t), norb, k_val(:, t), dwork, size(dwork), info)
            if (info /= 0) call g_logger%fatal('[bdg.bdg_grand_potential]: dsyev failed with info='//int2str(info), &
                                               __FILE__, __LINE__)
         end do
         do s = 1, nsite
            t = type_of(s)
            smax = maxval(abs(k_val(:, t)))
            if (smax <= 0.0_rp) cycle
            do p = 1, norb
               if (abs(k_val(p, t)) > 1.0e-12_rp*smax) then
                  proj = sum(k_eig(:, p, t)*delta(:, s))
                  om_dc = om_dc + (real(proj, rp)**2 + aimag(proj)**2)/k_val(p, t)
               end if
            end do
         end do
      end if
      omega = qp_sum + om_dc
   end subroutine bdg_grand_potential

   !> @brief Adjust chemical potential mu at fixed Delta so N(mu, Delta) = n_target via safeguarded secant/bisection.
   subroutine bdg_solve_mu(src, wk, kT, site_of, orb_of, spin_of, delta, n_target, mu, nel, paired)
      class(bdg_hamiltonian_source), intent(inout) :: src
      real(rp), intent(in) :: wk(:), kT, n_target
      integer, intent(in) :: site_of(:), orb_of(:), spin_of(:)
      complex(rp), intent(in) :: delta(:, :)
      real(rp), intent(inout) :: mu
      real(rp), intent(out) :: nel(2)
      logical, intent(in), optional :: paired(:)
      complex(rp), allocatable :: hk(:, :), hmk(:, :), hbdg(:, :), hred(:, :), work(:), work_r(:), chi_tmp(:, :)
      real(rp), allocatable :: evals(:), evals_r(:), rwork(:), rwork_r(:)
      integer, allocatable :: up_idx(:), dn_idx(:), partner(:)
      complex(rp) :: wquery(1)
      real(rp) :: mu_lo, mu_hi, mu_mid, n_lo, n_hi, n_mid, step, spin_offdiag
      integer :: n, n2, nh, lwork, lwork_r, info, it, a, j, l
      logical :: can_split
      external :: zheev

      n = size(site_of)
      n2 = 2*n
      allocate (hk(n, n), hmk(n, n), hbdg(n2, n2), evals(n2), rwork(max(1, 3*n2 - 2)))
      allocate (chi_tmp(size(delta, 1), size(delta, 2)), partner(n))
      call build_partner_map(site_of, orb_of, spin_of, partner)
      nh = count(spin_of == 1)
      can_split = (2*nh == n)
      if (can_split) then
         allocate (up_idx(nh), dn_idx(nh), hred(n, n), evals_r(n), rwork_r(max(1, 3*n - 2)))
         j = 0
         do a = 1, n
            if (spin_of(a) == 1) then
               j = j + 1
               up_idx(j) = a
               dn_idx(j) = partner(a)
            end if
         end do
         call zheev('V', 'U', n, hred, n, evals_r, wquery, -1, rwork_r, info)
         lwork_r = max(1, int(real(wquery(1), rp)))
         allocate (work_r(lwork_r))
      end if
      call zheev('V', 'U', n2, hbdg, n2, evals, wquery, -1, rwork, info)
      lwork = max(1, int(real(wquery(1), rp)))
      allocate (work(lwork))

      n_mid = eval_n_at_mu(mu, nel)
      if (abs(n_mid - n_target) <= 1.0e-10_rp) return

      step = 1.0e-4_rp
      if (n_mid < n_target) then
         mu_lo = mu; n_lo = n_mid
         mu_hi = mu + step; n_hi = eval_n_at_mu(mu_hi, nel)
         do it = 1, 20
            if (n_hi >= n_target) exit
            step = 2.0_rp*step
            mu_lo = mu_hi; n_lo = n_hi
            mu_hi = mu_hi + step; n_hi = eval_n_at_mu(mu_hi, nel)
         end do
      else
         mu_hi = mu; n_hi = n_mid
         mu_lo = mu - step; n_lo = eval_n_at_mu(mu_lo, nel)
         do it = 1, 20
            if (n_lo <= n_target) exit
            step = 2.0_rp*step
            mu_hi = mu_lo; n_hi = n_lo
            mu_lo = mu_lo - step; n_lo = eval_n_at_mu(mu_lo, nel)
         end do
      end if

      if ((n_lo - n_target)*(n_hi - n_target) > 0.0_rp) then
         if (rank == 0) call g_logger%warning( &
            'bdg: adjust_mu could not bracket N_target; keeping current mu', __FILE__, __LINE__)
         n_mid = eval_n_at_mu(mu, nel)
         return
      end if

      do it = 1, 60
         if (n_hi > n_lo + 1.0e-15_rp) then
            mu_mid = mu_lo + (mu_hi - mu_lo)*(n_target - n_lo)/(n_hi - n_lo)
            if (mu_mid <= mu_lo + 0.05_rp*(mu_hi - mu_lo) .or. mu_mid >= mu_hi - 0.05_rp*(mu_hi - mu_lo)) then
               mu_mid = 0.5_rp*(mu_lo + mu_hi)
            end if
         else
            mu_mid = 0.5_rp*(mu_lo + mu_hi)
         end if
         n_mid = eval_n_at_mu(mu_mid, nel)
         if (abs(n_mid - n_target) <= 1.0e-10_rp .or. abs(mu_hi - mu_lo) <= 1.0e-13_rp) then
            mu = mu_mid
            return
         end if
         if (n_mid < n_target) then
            mu_lo = mu_mid; n_lo = n_mid
         else
            mu_hi = mu_mid; n_hi = n_mid
         end if
      end do
      mu = 0.5_rp*(mu_lo + mu_hi)
      n_mid = eval_n_at_mu(mu, nel)

   contains

      real(rp) function eval_n_at_mu(mu_val, nel_out) result(ntot)
         real(rp), intent(in) :: mu_val
         real(rp), intent(out) :: nel_out(2)
         integer :: ik
         logical :: is_pair, split_k

         chi_tmp = (0.0_rp, 0.0_rp)
         nel_out = 0.0_rp
         do ik = 1, size(wk)
            is_pair = .false.
            if (present(paired)) is_pair = paired(ik)
            call src%hk(ik, hk, hmk)
            split_k = .false.
            if (can_split) then
               spin_offdiag = 0.0_rp
               do l = 1, nh
                  do j = 1, nh
                     spin_offdiag = max(spin_offdiag, abs(hk(up_idx(j), dn_idx(l))), abs(hmk(up_idx(j), dn_idx(l))))
                  end do
               end do
               split_k = (spin_offdiag <= 1.0e-15_rp)
            end if
            if (split_k) then
               call solve_collinear_block(src, ik, hk, hmk, mu_val, kT, wk(ik), delta, site_of, orb_of, up_idx, dn_idx, &
                                          hred, evals_r, work_r, lwork_r, rwork_r, chi_tmp, nel_out)
               if (is_pair) then
                  call solve_collinear_block(src, ik, hmk, hk, mu_val, kT, wk(ik), delta, site_of, orb_of, up_idx, dn_idx, &
                                             hred, evals_r, work_r, lwork_r, rwork_r, chi_tmp, nel_out)
               end if
            else
               call bdg_assemble(hk, hmk, mu_val, delta, site_of, orb_of, spin_of, hbdg)
               call zheev('V', 'U', n2, hbdg, n2, evals, work, lwork, rwork, info)
               if (info /= 0) call g_logger%fatal('[bdg.bdg_solve_mu]: zheev failed with info='//int2str(info), &
                                                  __FILE__, __LINE__)
               call bdg_accumulate(evals, hbdg, wk(ik), kT, site_of, orb_of, spin_of, chi_tmp, nel_out, ph_pair=is_pair)
            end if
         end do
         call src%reduce(chi_tmp, nel_out)
         ntot = sum(nel_out)
      end function eval_n_at_mu
   end subroutine bdg_solve_mu

   !> @brief Find critical temperature Tc in [t_min_k, t_max_k] (Kelvin) by bisection on the largest real eigenvalue of the linearized gap map.
   !> @details Assumes a single crossing of 1 in [t_min_k, t_max_k].
   subroutine bdg_find_tc(src, wk, mu, kmat, type_of, site_of, orb_of, spin_of, t_min_k, t_max_k, t_tol_k, tc_k, found, paired)
      class(bdg_hamiltonian_source), intent(inout) :: src
      real(rp), intent(in) :: wk(:), mu, kmat(:, :, :), t_min_k, t_max_k, t_tol_k
      integer, intent(in) :: type_of(:), site_of(:), orb_of(:), spin_of(:)
      real(rp), intent(out) :: tc_k
      logical, intent(out) :: found
      logical, intent(in), optional :: paired(:)
      real(rp) :: t_lo, t_hi, t_mid, rho_lo, rho_hi, rho_mid
      integer :: it

      t_lo = t_min_k
      t_hi = t_max_k
      rho_lo = linearized_max_eig(t_lo)
      rho_hi = linearized_max_eig(t_hi)
      if (rho_lo <= 1.0_rp) then
         tc_k = 0.0_rp
         found = .false.
         return
      end if
      if (rho_hi >= 1.0_rp) then
         tc_k = t_hi
         found = .false.
         return
      end if

      found = .true.
      do it = 1, 50
         t_mid = 0.5_rp*(t_lo + t_hi)
         if (t_hi - t_lo <= t_tol_k) exit
         rho_mid = linearized_max_eig(t_mid)
         if (rho_mid > 1.0_rp) then
            t_lo = t_mid
         else
            t_hi = t_mid
         end if
      end do
      tc_k = 0.5_rp*(t_lo + t_hi)

   contains

      !> Largest real eigenvalue of the linearized gap map M (Delta -> K chi[Delta]), built column by column
      !> on the paired channels; Tc is where it crosses 1. Repulsive modes (negative eigenvalues) never win.
      real(rp) function linearized_max_eig(temp_k) result(rho)
         real(rp), intent(in) :: temp_k
         real(rp), parameter :: eps_lin = 1.0e-8_rp
         complex(rp), allocatable :: d_cur(:, :), d_nxt(:, :), chi_lin(:, :), m_lin(:, :), w(:), work(:)
         complex(rp) :: vdum(1, 1)
         real(rp), allocatable :: rwork(:)
         real(rp) :: nel_lin(2), dmax_lin, kt_val
         integer, allocatable :: act_l(:), act_i(:)
         integer :: niter_lin, n_orb_d, n_site_d, n_act, i, L, j, info
         external :: zgeev

         kt_val = temp_k*kB_Ry_per_K
         n_orb_d = size(kmat, 1)
         n_site_d = size(type_of)
         n_act = 0
         do i = 1, n_site_d
            do L = 1, n_orb_d
               if (any(kmat(L, :, type_of(i)) /= 0.0_rp)) n_act = n_act + 1
            end do
         end do
         rho = 0.0_rp
         if (n_act == 0) return
         allocate (act_l(n_act), act_i(n_act))
         n_act = 0
         do i = 1, n_site_d
            do L = 1, n_orb_d
               if (any(kmat(L, :, type_of(i)) /= 0.0_rp)) then
                  n_act = n_act + 1
                  act_l(n_act) = L
                  act_i(n_act) = i
               end if
            end do
         end do

         allocate (d_cur(n_orb_d, n_site_d), d_nxt(n_orb_d, n_site_d), chi_lin(n_orb_d, n_site_d), m_lin(n_act, n_act))
         do j = 1, n_act
            d_cur = (0.0_rp, 0.0_rp)
            d_cur(act_l(j), act_i(j)) = cmplx(eps_lin, 0.0_rp, rp)
            if (present(paired)) then
               call bdg_iterate(src, wk, mu, kt_val, kmat, type_of, site_of, orb_of, spin_of, &
                                1.0_rp, 1.0e-12_rp, 0, d_cur, chi_lin, nel_lin, niter_lin, dmax_lin, paired=paired)
            else
               call bdg_iterate(src, wk, mu, kt_val, kmat, type_of, site_of, orb_of, spin_of, &
                                1.0_rp, 1.0e-12_rp, 0, d_cur, chi_lin, nel_lin, niter_lin, dmax_lin)
            end if
            call bdg_gap(kmat, type_of, chi_lin, d_nxt)
            do i = 1, n_act
               m_lin(i, j) = d_nxt(act_l(i), act_i(i))/eps_lin
            end do
         end do

         allocate (w(n_act), work(max(1, 4*n_act)), rwork(2*n_act))
         call zgeev('N', 'N', n_act, m_lin, n_act, w, vdum, 1, vdum, 1, work, size(work), rwork, info)
         if (info /= 0) call g_logger%fatal('[bdg.bdg_find_tc]: zgeev failed with info='//int2str(info), __FILE__, __LINE__)
         rho = maxval(real(w, rp))
      end function linearized_max_eig
   end subroutine bdg_find_tc

   !> @brief Accumulates energy-resolved anomalous spectral functions (singlet F_0, odd-frequency triplets F_z, F_uu, F_dd).
   !> @details spec(:, 1) = F_0 (odd in E), spec(:, 2) = F_z (even in E), spec(:, 3) = F_uu (even in E), spec(:, 4) = F_dd (even in E).
   subroutine bdg_triplet_accumulate(evals, evecs, wk, energies, sigma, site_of, orb_of, spin_of, spec, ph_pair)
      real(rp), intent(in) :: evals(:), wk, energies(:), sigma
      complex(rp), intent(in) :: evecs(:, :)
      integer, intent(in) :: site_of(:), orb_of(:), spin_of(:)
      complex(rp), intent(inout) :: spec(:, :)
      logical, intent(in), optional :: ph_pair
      integer, allocatable :: partner_of(:)
      integer :: n, m, a, b
      real(rp) :: inv_norm, e_lo, e_hi, g_p(size(energies)), g_m(size(energies))
      complex(rp) :: c_ud, c_du, c_uu, c_dd, f0, fz, fuu, fdd
      logical :: pair, has_p, has_m

      pair = .false.
      if (present(ph_pair)) pair = ph_pair
      n = size(site_of)
      allocate (partner_of(n))
      call build_partner_map(site_of, orb_of, spin_of, partner_of)

      inv_norm = 1.0_rp/(sigma*sqrt(2.0_rp*pi))
      e_lo = minval(energies) - 10.0_rp*sigma
      e_hi = maxval(energies) + 10.0_rp*sigma

      do m = 1, size(evals)
         has_p = (evals(m) >= e_lo .and. evals(m) <= e_hi)
         has_m = (pair .and. -evals(m) >= e_lo .and. -evals(m) <= e_hi)
         if (.not. has_p .and. .not. has_m) cycle

         f0 = (0.0_rp, 0.0_rp); fz = (0.0_rp, 0.0_rp)
         fuu = (0.0_rp, 0.0_rp); fdd = (0.0_rp, 0.0_rp)
         do a = 1, n
            b = partner_of(a)
            if (b == 0) cycle
            c_ud = evecs(a, m)*conjg(evecs(n + b, m))
            c_du = evecs(b, m)*conjg(evecs(n + a, m))
            c_uu = evecs(a, m)*conjg(evecs(n + a, m))
            c_dd = evecs(b, m)*conjg(evecs(n + b, m))
            f0 = f0 + 0.5_rp*(c_ud - c_du)
            fz = fz + 0.5_rp*(c_ud + c_du)
            fuu = fuu + c_uu
            fdd = fdd + c_dd
         end do

         if (has_p) then
            g_p = exp(-0.5_rp*((energies - evals(m))/sigma)**2)*inv_norm
            spec(:, 1) = spec(:, 1) + wk*f0*g_p
            spec(:, 2) = spec(:, 2) + wk*fz*g_p
            spec(:, 3) = spec(:, 3) + wk*fuu*g_p
            spec(:, 4) = spec(:, 4) + wk*fdd*g_p
         end if
         if (has_m) then
            ! Partner eigenstate at -k has (u', v') = (v^*, u^*) at energy -E_m:
            ! u'_a v'^*_b = v^*_a u_b = c_du, u'_b v'^*_a = c_ud, u'_a v'^*_a = c_uu, u'_b v'^*_b = c_dd
            g_m = exp(-0.5_rp*((energies + evals(m))/sigma)**2)*inv_norm
            spec(:, 1) = spec(:, 1) - wk*f0*g_m
            spec(:, 2) = spec(:, 2) + wk*fz*g_m
            spec(:, 3) = spec(:, 3) + wk*fuu*g_m
            spec(:, 4) = spec(:, 4) + wk*fdd*g_m
         end if
      end do
   end subroutine bdg_triplet_accumulate

   !> @brief Accumulates singlet F_0 and S_z=0 triplet F_z from a collinear n x n reduced Nambu block.
   subroutine bdg_triplet_accumulate_collinear(evals, evecs, wk, energies, sigma, spec)
      real(rp), intent(in) :: evals(:), wk, energies(:), sigma
      complex(rp), intent(in) :: evecs(:, :)
      complex(rp), intent(inout) :: spec(:, :)
      integer :: nh, m, j
      real(rp) :: inv_norm, e_lo, e_hi, g_p(size(energies)), g_m(size(energies))
      complex(rp) :: c_sum
      logical :: has_p, has_m

      nh = size(evals)/2
      inv_norm = 1.0_rp/(sigma*sqrt(2.0_rp*pi))
      e_lo = minval(energies) - 10.0_rp*sigma
      e_hi = maxval(energies) + 10.0_rp*sigma

      do m = 1, size(evals)
         has_p = (evals(m) >= e_lo .and. evals(m) <= e_hi)
         has_m = (-evals(m) >= e_lo .and. -evals(m) <= e_hi)
         if (.not. has_p .and. .not. has_m) cycle
         c_sum = (0.0_rp, 0.0_rp)
         do j = 1, nh
            c_sum = c_sum + evecs(j, m)*conjg(evecs(nh + j, m))
         end do
         if (has_p) then
            g_p = exp(-0.5_rp*((energies - evals(m))/sigma)**2)*inv_norm
            spec(:, 1) = spec(:, 1) + 0.5_rp*wk*c_sum*g_p
            spec(:, 2) = spec(:, 2) + 0.5_rp*wk*c_sum*g_p
         end if
         if (has_m) then
            g_m = exp(-0.5_rp*((energies + evals(m))/sigma)**2)*inv_norm
            spec(:, 1) = spec(:, 1) - 0.5_rp*wk*c_sum*g_m
            spec(:, 2) = spec(:, 2) + 0.5_rp*wk*c_sum*g_m
         end if
      end do
   end subroutine bdg_triplet_accumulate_collinear

   !> @brief Compute normal-channel ASA band moments (q0, cg, q2), spinor moments, and band energy from a BdG state.
   !> @details At Delta = 0 this matches reciprocal%calculate_band_moments() and compute_kspace_spin_moments_spinor()
   !>          on the same full-BZ k-mesh (including (k, -k) halving via the particle-hole mirror).
   subroutine bdg_compute_scf_moments(src, wk, mu, kT, site_of, orb_of, spin_of, delta, &
                                      q0, cg, q2, spin_mom, eband, paired, use_gpu)
      class(bdg_hamiltonian_source), intent(inout) :: src
      real(rp), intent(in) :: wk(:), mu, kT
      integer, intent(in) :: site_of(:), orb_of(:), spin_of(:)
      complex(rp), intent(in) :: delta(:, :)
      real(rp), intent(out) :: q0(:, :, :), cg(:, :, :), q2(:, :, :), spin_mom(:, :), eband
      logical, intent(in), optional :: paired(:), use_gpu
      integer, parameter :: gpu_chunk_max = 256
      complex(rp), allocatable :: hk(:, :), hmk(:, :), hbdg(:, :), work(:)
      complex(rp), allocatable :: h_chunk(:, :, :), v_chunk(:, :, :)
      real(rp), allocatable :: evals(:), rwork(:), w_chunk(:, :), q1(:, :, :), m2(:, :, :)
      integer, allocatable :: shell_of(:), partner(:)
      complex(rp) :: wquery(1), u, d, ud
      real(rp) :: f, wt_e, wt_h, ep, em
      integer :: n, n2, nk, ik, k0, k1, nb_chunk, ib, m, a, b, s, ll, sp, lwork, info, nl, nsite
      logical :: is_pair, batch_mode
      type(bdg_gpu_context) :: gpu_ctx
      external :: zheev

      n = size(site_of)
      n2 = 2*n
      nk = size(wk)
      nsite = size(q0, 1)
      nl = size(q0, 2)
      allocate (hk(n, n), hmk(n, n), hbdg(n2, n2), evals(n2), rwork(max(1, 3*n2 - 2)))
      allocate (q1(nsite, nl, 2), m2(nsite, nl, 2), shell_of(n), partner(n))
      do a = 1, n
         shell_of(a) = int(sqrt(real(orb_of(a) - 1, rp))) + 1
      end do
      call build_partner_map(site_of, orb_of, spin_of, partner)

      batch_mode = .false.
      if (present(use_gpu)) batch_mode = use_gpu
      if (batch_mode) then
         call bdg_gpu_init(gpu_ctx, .true.)
         batch_mode = gpu_ctx%active
      end if

      if (.not. batch_mode) then
         call zheev('V', 'U', n2, hbdg, n2, evals, wquery, -1, rwork, info)
         lwork = max(1, int(real(wquery(1), rp)))
         allocate (work(lwork))
      end if

      q0 = 0.0_rp
      q1 = 0.0_rp
      m2 = 0.0_rp
      spin_mom = 0.0_rp

      if (batch_mode .and. nk > 0) then
         nb_chunk = min(gpu_chunk_max, nk)
         allocate (h_chunk(n2, n2, nb_chunk), v_chunk(n2, n2, nb_chunk), w_chunk(n2, nb_chunk))
         do k0 = 1, nk, nb_chunk
            k1 = min(nk, k0 + nb_chunk - 1)
            do ik = k0, k1
               ib = ik - k0 + 1
               call src%hk(ik, hk, hmk)
               call bdg_assemble(hk, hmk, mu, delta, site_of, orb_of, spin_of, h_chunk(:, :, ib))
            end do
            call bdg_gpu_solve_batch(gpu_ctx, n2, k1 - k0 + 1, h_chunk(:, :, 1:k1 - k0 + 1), &
                                     w_chunk(:, 1:k1 - k0 + 1), v_chunk(:, :, 1:k1 - k0 + 1))
            do ik = k0, k1
               ib = ik - k0 + 1
               is_pair = .false.
               if (present(paired)) is_pair = paired(ik)
               call accum_k_moments(wk(ik), w_chunk(:, ib), v_chunk(:, :, ib), is_pair)
            end do
         end do
         deallocate (h_chunk, v_chunk, w_chunk)
      else
         do ik = 1, nk
            is_pair = .false.
            if (present(paired)) is_pair = paired(ik)
            call src%hk(ik, hk, hmk)
            call bdg_assemble(hk, hmk, mu, delta, site_of, orb_of, spin_of, hbdg)
            call zheev('V', 'U', n2, hbdg, n2, evals, work, lwork, rwork, info)
            if (info /= 0) call g_logger%fatal('[bdg.bdg_compute_scf_moments]: zheev failed with info='//int2str(info), &
                                               __FILE__, __LINE__)
            call accum_k_moments(wk(ik), evals, hbdg, is_pair)
         end do
      end if
      if (batch_mode) call bdg_gpu_destroy(gpu_ctx)

#ifdef USE_MPI
      if (numprocs > 1) then
         call MPI_ALLREDUCE(MPI_IN_PLACE, q0, size(q0), MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
         call MPI_ALLREDUCE(MPI_IN_PLACE, q1, size(q1), MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
         call MPI_ALLREDUCE(MPI_IN_PLACE, m2, size(m2), MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
         call MPI_ALLREDUCE(MPI_IN_PLACE, spin_mom, size(spin_mom), MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
      end if
#endif
      eband = sum(q1)
      cg = mu
      q2 = 0.0_rp
      do sp = 1, 2
         do ll = 1, nl
            do s = 1, nsite
               if (q0(s, ll, sp) > 1.0e-12_rp) then
                  cg(s, ll, sp) = q1(s, ll, sp)/q0(s, ll, sp)
                  q2(s, ll, sp) = max(0.0_rp, m2(s, ll, sp) - q0(s, ll, sp)*cg(s, ll, sp)**2)
               end if
            end do
         end do
      end do

   contains

      subroutine accum_k_moments(wk_i, ev, vec, ph_pair)
         real(rp), intent(in) :: wk_i, ev(:)
         complex(rp), intent(in) :: vec(:, :)
         logical, intent(in) :: ph_pair

         do m = 1, n2
            f = fermi_dirac_occupation(ev(m), 0.0_rp, kT)
            ep = ev(m) + mu
            em = -ev(m) + mu
            if (f > 1.0e-15_rp) then
               do a = 1, n
                  s = site_of(a)
                  ll = shell_of(a)
                  sp = spin_of(a)
                  wt_e = wk_i*f*abs(vec(a, m))**2
                  q0(s, ll, sp) = q0(s, ll, sp) + wt_e
                  q1(s, ll, sp) = q1(s, ll, sp) + wt_e*ep
                  m2(s, ll, sp) = m2(s, ll, sp) + wt_e*ep*ep
                  if (sp == 1) then
                     b = partner(a)
                     u = vec(a, m)
                     d = vec(b, m)
                     ud = conjg(u)*d
                     spin_mom(1, s) = spin_mom(1, s) + wk_i*f*2.0_rp*real(ud, rp)
                     spin_mom(2, s) = spin_mom(2, s) + wk_i*f*2.0_rp*aimag(ud)
                     spin_mom(3, s) = spin_mom(3, s) + wk_i*f*(real(conjg(u)*u, rp) - real(conjg(d)*d, rp))
                  end if
               end do
            end if
            if (ph_pair .and. (1.0_rp - f) > 1.0e-15_rp) then
               do a = 1, n
                  s = site_of(a)
                  ll = shell_of(a)
                  sp = spin_of(a)
                  wt_h = wk_i*(1.0_rp - f)*abs(vec(n + a, m))**2
                  q0(s, ll, sp) = q0(s, ll, sp) + wt_h
                  q1(s, ll, sp) = q1(s, ll, sp) + wt_h*em
                  m2(s, ll, sp) = m2(s, ll, sp) + wt_h*em*em
                  if (sp == 1) then
                     b = partner(a)
                     u = vec(n + a, m)
                     d = vec(n + b, m)
                     ud = conjg(u)*d
                     ! Particle-hole mirror at -k has u_{-k} = v_k^*, which conjugates (u^* d) and flips m_y.
                     spin_mom(1, s) = spin_mom(1, s) + wk_i*(1.0_rp - f)*2.0_rp*real(ud, rp)
                     spin_mom(2, s) = spin_mom(2, s) - wk_i*(1.0_rp - f)*2.0_rp*aimag(ud)
                     spin_mom(3, s) = spin_mom(3, s) + wk_i*(1.0_rp - f)*(real(conjg(u)*u, rp) - real(conjg(d)*d, rp))
                  end if
               end do
            end if
         end do
      end subroutine accum_k_moments
   end subroutine bdg_compute_scf_moments

end module bdg_mod
