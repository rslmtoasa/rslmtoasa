!------------------------------------------------------------------------------
! RS-LMTO-ASA
!------------------------------------------------------------------------------
!
! MODULE: Spectrum Bounds
!
! DESCRIPTION:
!> Module to compute tight spectrum bounds for Tight-Binding Hamiltonians
!> Useful for KPM/Chebyshev polynomial expansion
!> Implements Gershgorin circle theorem and Sturm/exact diagonalization
!> Configuration is read by the parent object (hamiltonian reads
!> bounds_algorithm and bounds_scaling from the &hamiltonian namelist).
!------------------------------------------------------------------------------

module spectrum_bounds_mod

   use precision_mod, only: rp
   use logger_mod, only: g_logger
   use string_mod, only: lower
   use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
   implicit none

   real(rp), parameter :: default_scaling = 1.05_rp
   private

   !> Allowed excess of a Chebyshev moment over its bound; covers single-precision kernels.
   real(rp), parameter, public :: cheb_moment_tol = 1.0e-4_rp

   public :: compute_spectrum_bounds
   public :: normalize_bounds_algorithm, select_bounds_interval, apply_bounds_scaling
   public :: cheb_moment_ratio, check_cheb_moments
   public :: lanczos_extremes

   !> Lanczos steps of the 'lanczos' bounds algorithm.
   integer, parameter, public :: lanczos_bound_steps = 30

   abstract interface
      !> y = H x for the operator whose extreme eigenvalues are wanted.
      subroutine operator_apply(x, y)
         import :: rp
         complex(rp), intent(in) :: x(:)
         complex(rp), intent(out) :: y(:)
      end subroutine operator_apply
   end interface

   !> Single type to store spectrum bounds and user options
   type, public :: bounds
      ! Numerical results (from Gershgorin/Sturm/exact)
      real(rp) :: e_min_sturm = 0.0_rp
      real(rp) :: e_max_sturm = 0.0_rp
      real(rp) :: e_min_gershgorin = 0.0_rp
      real(rp) :: e_max_gershgorin = 0.0_rp
      real(rp) :: e_min = 0.0_rp
      real(rp) :: e_max = 0.0_rp
      logical :: sturm_available = .false.
      !> Operator generation the 'lanczos' interval was computed for (-1: none).
      integer :: generation = -1

      ! User-configurable options (set via parent object’s namelist)
      character(len=16) :: algorithm = 'none'
      real(rp) :: scaling = default_scaling

   contains
      procedure :: restore_to_default
   end type bounds

contains

   !---------------------------------------------------------------------------
   ! Normalize bounds algorithm keyword.
   subroutine normalize_bounds_algorithm(algo_in, algo_out)
      character(len=*), intent(in) :: algo_in
      character(len=*), intent(out) :: algo_out
      character(len=32) :: tmp

      tmp = adjustl(trim(algo_in))
      if (len_trim(tmp) == 0) tmp = 'none'
      tmp = lower(tmp)
      if (tmp == 'hybrid') tmp = 'both'
      if (tmp /= 'none' .and. tmp /= 'gershgorin' .and. tmp /= 'hgamma' .and. tmp /= 'sturm' .and. tmp /= 'both' .and. &
          tmp /= 'lanczos') then
         tmp = 'none'
      end if
      algo_out = tmp
   end subroutine normalize_bounds_algorithm

   !---------------------------------------------------------------------------
   ! Select active interval based on algorithm and available estimators.
   subroutine select_bounds_interval(algo, gmin, gmax, have_hgamma, hmin, hmax, e_min, e_max)
      character(len=*), intent(in) :: algo
      real(rp), intent(in) :: gmin, gmax, hmin, hmax
      logical, intent(in) :: have_hgamma
      real(rp), intent(out) :: e_min, e_max

      select case (trim(adjustl(algo)))
      case ('gershgorin')
         e_min = gmin
         e_max = gmax
      case ('hgamma', 'sturm')
         if (have_hgamma) then
            e_min = hmin
            e_max = hmax
         else
            e_min = gmin
            e_max = gmax
         end if
      case default
         if (have_hgamma) then
            e_min = min(gmin, hmin)
            e_max = max(gmax, hmax)
         else
            e_min = gmin
            e_max = gmax
         end if
      end select
   end subroutine select_bounds_interval

   !---------------------------------------------------------------------------
   ! Symmetric scaling around interval midpoint.
   subroutine apply_bounds_scaling(e_min, e_max, scaling)
      real(rp), intent(inout) :: e_min, e_max
      real(rp), intent(in) :: scaling
      real(rp) :: width, emid, scale_use

      width = e_max - e_min
      if (width <= 0.0_rp) return
      scale_use = scaling
      if (scale_use <= 0.0_rp) scale_use = default_scaling
      emid = 0.5_rp*(e_min + e_max)
      e_min = emid - 0.5_rp*scale_use*width
      e_max = emid + 0.5_rp*scale_use*width
   end subroutine apply_bounds_scaling

   !---------------------------------------------------------------------------
   ! Compute spectrum bounds (Gershgorin + optional Sturm/Exact)
   subroutine compute_spectrum_bounds(H, res, method)
      complex(rp), dimension(:, :), intent(in) :: H
   type(bounds), intent(out) :: res
      character(len=*), intent(in), optional :: method

      character(len=32) :: method_to_use
      logical :: try_sturm
      integer :: n

      n = size(H, 1)
      if (size(H, 2) /= n) then
         call g_logger%error('spectrum_bounds: Hamiltonian must be square', __FILE__, __LINE__)
         return
      end if

      method_to_use = 'both'
      if (present(method)) method_to_use = trim(adjustl(method))

   res%sturm_available = .false.

      ! Always compute Gershgorin (fast, O(n^2))
   call compute_gershgorin_bounds(H, res%e_min_gershgorin, res%e_max_gershgorin)

      ! Try Sturm if requested (diagonalization-based fallback)
      try_sturm = (method_to_use == 'sturm' .or. method_to_use == 'both')
      if (try_sturm) then
         call compute_sturm_bounds(H, res%e_min_sturm, res%e_max_sturm, res%sturm_available)
      end if

      ! Select best bounds
      if (res%sturm_available) then
         res%e_min = res%e_min_sturm
         res%e_max = res%e_max_sturm
      else
         res%e_min = res%e_min_gershgorin
         res%e_max = res%e_max_gershgorin
      end if

   end subroutine compute_spectrum_bounds


   !---------------------------------------------------------------------------
   ! Compute Gershgorin bounds
   subroutine compute_gershgorin_bounds(H, e_min, e_max)
      complex(rp), dimension(:, :), intent(in) :: H
      real(rp), intent(out) :: e_min, e_max

      integer :: i, j, n
      real(rp) :: diag, radius
      real(rp), parameter :: eps = 1.0d-15

      n = size(H, 1)
      e_max = -huge(1.0_rp)
      e_min = huge(1.0_rp)

      do i = 1, n
         diag = real(H(i, i))
         radius = 0.0_rp
         do j = 1, n
            if (i /= j) then
               radius = radius + abs(H(i, j))
            end if
         end do
         e_max = max(e_max, diag + radius)
         e_min = min(e_min, diag - radius)
      end do

      ! Small floating-point safety
      e_max = e_max * (1.0_rp + eps)
      e_min = e_min * (1.0_rp - eps)

   end subroutine compute_gershgorin_bounds


   !---------------------------------------------------------------------------
   ! Compute bounds via diagonalization (using LAPACK zheev)
   subroutine compute_sturm_bounds(H, e_min, e_max, success)
      complex(rp), dimension(:, :), intent(in) :: H
      real(rp), intent(out) :: e_min, e_max
      logical, intent(out) :: success

      integer :: n, info, lwork, alloc_stat
      complex(rp), allocatable :: work(:)
      real(rp), allocatable :: rwork(:)
      real(rp), allocatable :: evals(:)
      complex(rp), allocatable :: H_work(:,:)

      n = size(H, 1)
      success = .false.

      allocate(H_work(n, n), stat=alloc_stat)
      if (alloc_stat /= 0) then
         call g_logger%warning('compute_sturm_bounds: failed to allocate H_work', __FILE__, __LINE__)
         return
      end if
      H_work = H

      allocate(evals(n), rwork(3*n - 2), stat=alloc_stat)
      if (alloc_stat /= 0) then
         if (allocated(H_work)) deallocate(H_work)
         call g_logger%warning('compute_sturm_bounds: failed to allocate eval arrays', __FILE__, __LINE__)
         return
      end if

      ! Query optimal complex workspace
      allocate(work(1), stat=alloc_stat)
      if (alloc_stat /= 0) then
         deallocate(H_work, evals, rwork)
         return
      end if
      call zheev('N', 'U', n, H_work, n, evals, work, -1, rwork, info)
      if (info /= 0) then
         if (allocated(work)) deallocate(work)
         if (allocated(rwork)) deallocate(rwork)
         if (allocated(evals)) deallocate(evals)
         if (allocated(H_work)) deallocate(H_work)
         return
      end if

      lwork = max(1, int(real(work(1))))
      deallocate(work)
      allocate(work(lwork))

      call zheev('N', 'U', n, H_work, n, evals, work, lwork, rwork, info)
      if (info == 0) then
         e_min = minval(evals)
         e_max = maxval(evals)
         success = .true.
      end if

      if (allocated(work)) deallocate(work)
      if (allocated(rwork)) deallocate(rwork)
      if (allocated(evals)) deallocate(evals)
      if (allocated(H_work)) deallocate(H_work)

   end subroutine compute_sturm_bounds



   !---------------------------------------------------------------------------
   !> Largest |mu(l,m,n)| / (nrm_bra(l) nrm_ket(m)) over all n. A moment is
   !> <u_l|T_n(H~)|v_m> and |T_n(H~)| <= 1 when the spectrum of H~ lies in
   !> [-1, 1], so the ratio is at most 1. Norms default to sqrt(Re mu(l,l,1)),
   !> for moments whose bra and ket start from the same block. Pairs with a
   !> zero norm are skipped; a NaN moment gives a NaN ratio.
   pure function cheb_moment_ratio(mu, nrm_bra, nrm_ket) result(ratio)
      complex(rp), intent(in) :: mu(:, :, :)
      real(rp), intent(in), optional :: nrm_bra(:), nrm_ket(:)
      real(rp) :: ratio
      real(rp) :: nb_(size(mu, 1)), nk_(size(mu, 2)), den, r
      integer :: l, m, n

      do l = 1, size(mu, 1)
         if (present(nrm_bra)) then
            nb_(l) = nrm_bra(l)
         else
            nb_(l) = sqrt(max(real(mu(l, l, 1), rp), 0.0_rp))
         end if
      end do
      do m = 1, size(mu, 2)
         if (present(nrm_ket)) then
            nk_(m) = nrm_ket(m)
         else
            nk_(m) = sqrt(max(real(mu(m, m, 1), rp), 0.0_rp))
         end if
      end do
      ratio = 0.0_rp
      do n = 1, size(mu, 3)
         do m = 1, size(mu, 2)
            do l = 1, size(mu, 1)
               den = nb_(l)*nk_(m)
               if (den <= tiny(1.0_rp)) cycle
               r = abs(mu(l, m, n))/den
               if (ieee_is_nan(r)) then
                  ratio = r
                  return
               end if
               ratio = max(ratio, r)
            end do
         end do
      end do
   end function cheb_moment_ratio

   !---------------------------------------------------------------------------
   !> Stop when a moment exceeds its bound (see cheb_moment_ratio): the
   !> spectrum is then outside the Chebyshev scaling window.
   subroutine check_cheb_moments(mu, what, nrm_bra, nrm_ket)
      complex(rp), intent(in) :: mu(:, :, :)
      character(len=*), intent(in) :: what
      real(rp), intent(in), optional :: nrm_bra(:), nrm_ket(:)
      real(rp) :: ratio

      ratio = cheb_moment_ratio(mu, nrm_bra, nrm_ket)
      if (.not. (ratio <= 1.0_rp + cheb_moment_tol)) then
         call g_logger%fatal('Chebyshev moment overflow in '//trim(what)//': max|mu_n|/bound = '// &
                             trim(ratio_text(ratio))//'; the spectrum lies outside the Chebyshev scaling '// &
                             'window. Widen energy_min/energy_max or set &hamiltonian bounds_algorithm.', &
                             __FILE__, __LINE__)
      end if
   contains
      function ratio_text(r) result(s)
         real(rp), intent(in) :: r
         character(len=16) :: s
         write (s, '(ES11.3E3)') r
         s = adjustl(s)
      end function ratio_text
   end subroutine check_cheb_moments

   !---------------------------------------------------------------------------
   !> Extreme Ritz values of plain Lanczos (no reorthogonalisation) from v0.
   !> Ritz values lie inside the spectrum and approach its edges from inside.
   !> Stops early when the Krylov space is invariant (beta below 1e-12 of the
   !> largest |alpha|); steps_done is the number of Lanczos steps taken.
   subroutine lanczos_extremes(apply, v0, nsteps, theta_min, theta_max, steps_done)
      procedure(operator_apply) :: apply
      complex(rp), intent(in) :: v0(:)
      integer, intent(in) :: nsteps
      real(rp), intent(out) :: theta_min, theta_max
      integer, intent(out) :: steps_done
      complex(rp), allocatable :: v(:), v_prev(:), w(:)
      real(rp) :: alpha(nsteps), beta(nsteps), work(max(1, 2*nsteps - 2)), z_dummy(1, 1), beta_prev
      integer :: k, info
      external :: dstev

      allocate (v(size(v0)), v_prev(size(v0)), w(size(v0)))
      v = v0/sqrt(sum(abs(v0)**2))
      v_prev = (0.0_rp, 0.0_rp)
      beta_prev = 0.0_rp
      steps_done = 0
      do k = 1, nsteps
         call apply(v, w)
         w = w - beta_prev*v_prev
         alpha(k) = real(dot_product(v, w), rp)
         w = w - alpha(k)*v
         beta(k) = sqrt(sum(abs(w)**2))
         steps_done = k
         if (beta(k) <= 1.0e-12_rp*maxval(abs(alpha(1:k)))) exit
         v_prev = v
         v = w/beta(k)
         beta_prev = beta(k)
      end do
      call dstev('N', steps_done, alpha, beta, z_dummy, 1, work, info)
      if (info /= 0) call g_logger%fatal('lanczos_extremes: dstev failed', __FILE__, __LINE__)
      theta_min = alpha(1)
      theta_max = alpha(steps_done)
   end subroutine lanczos_extremes

   subroutine restore_to_default(this)
      class(bounds), intent(inout) :: this
      this%algorithm = 'none'
      this%scaling = default_scaling
      this%e_min = huge(1.0_rp)
      this%e_max = -huge(1.0_rp)
      this%e_min_gershgorin = huge(1.0_rp)
      this%e_max_gershgorin = -huge(1.0_rp)
      this%e_min_sturm = huge(1.0_rp)
      this%e_max_sturm = -huge(1.0_rp)
      this%sturm_available = .false.
      this%generation = -1
   end subroutine restore_to_default

end module spectrum_bounds_mod
