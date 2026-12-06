!------------------------------------------------------------------------------
! RS-LMTO-ASA -- unit test
!------------------------------------------------------------------------------
!
!> @brief lanczos_extremes against closed-form spectra.
!> @details The open chain H = tridiag(1, 0, 1) of length N has eigenvalues
!>          2 cos(pi j/(N+1)), written here.
!>          L1: N = 40, 40 steps from a start with weight on every site: extremes
!>              +-2 cos(pi/41) to 1e-8 (catches a wrong alpha/beta recurrence).
!>          L2: the same chain scaled by 0.5 and shifted by +3: 3 +- cos(pi/41)
!>              (catches an implicit centre or scale).
!>          L3: N = 200, 30 steps: Ritz values inside [-2 cos(pi/201), 2 cos(pi/201)]
!>              up to 1e-12, and within 0.05 of the edges (catches values outside the spectrum).
!>          L4: start on the eigenvector sin(pi j/(N+1)): one step, theta = 2 cos(pi/(N+1))
!>              (catches division by a zero beta at breakdown).
!------------------------------------------------------------------------------
program test_lanczos_extremes
   use precision_mod, only: rp
   use spectrum_bounds_mod, only: lanczos_extremes
   implicit none

   real(rp), parameter :: pi = 3.14159265358979323846_rp
   integer :: n_chain, steps, j
   real(rp) :: scale, shift, tmin, tmax, edge
   complex(rp), allocatable :: v0(:)
   logical :: failed

   failed = .false.

   ! L1
   n_chain = 40; scale = 1.0_rp; shift = 0.0_rp
   call start_vector(n_chain, v0)
   call lanczos_extremes(chain, v0, 40, tmin, tmax, steps)
   edge = 2.0_rp*cos(pi/41.0_rp)
   call report('L1 chain N=40, 40 steps', abs(tmax - edge) <= 1.0e-8_rp .and. abs(tmin + edge) <= 1.0e-8_rp, tmin, tmax, edge)

   ! L2
   scale = 0.5_rp; shift = 3.0_rp
   call lanczos_extremes(chain, v0, 40, tmin, tmax, steps)
   edge = cos(pi/41.0_rp)
   call report('L2 scaled and shifted', abs(tmax - (3.0_rp + edge)) <= 1.0e-8_rp .and. &
               abs(tmin - (3.0_rp - edge)) <= 1.0e-8_rp, tmin, tmax, edge)

   ! L3
   n_chain = 200; scale = 1.0_rp; shift = 0.0_rp
   call start_vector(n_chain, v0)
   call lanczos_extremes(chain, v0, 30, tmin, tmax, steps)
   edge = 2.0_rp*cos(pi/201.0_rp)
   call report('L3 chain N=200, 30 steps', tmax <= edge + 1.0e-12_rp .and. tmin >= -edge - 1.0e-12_rp .and. &
               edge - tmax <= 0.05_rp .and. tmin + edge <= 0.05_rp .and. steps == 30, tmin, tmax, edge)

   ! L4
   n_chain = 50
   deallocate (v0); allocate (v0(n_chain))
   do j = 1, n_chain
      v0(j) = cmplx(sin(pi*j/51.0_rp), 0.0_rp, rp)
   end do
   call lanczos_extremes(chain, v0, 30, tmin, tmax, steps)
   edge = 2.0_rp*cos(pi/51.0_rp)
   call report('L4 eigenvector start', steps == 1 .and. abs(tmax - edge) <= 1.0e-12_rp .and. &
               abs(tmin - edge) <= 1.0e-12_rp, tmin, tmax, edge)

   if (failed) error stop 1
   print '(a)', 'ALL PASS'

contains

   !> y = (scale*tridiag(1, 0, 1) + shift) x on the open chain of length n_chain.
   subroutine chain(x, y)
      complex(rp), intent(in) :: x(:)
      complex(rp), intent(out) :: y(:)
      integer :: i
      do i = 1, n_chain
         y(i) = shift*x(i)
         if (i > 1) y(i) = y(i) + scale*x(i - 1)
         if (i < n_chain) y(i) = y(i) + scale*x(i + 1)
      end do
   end subroutine chain

   subroutine start_vector(n, v)
      integer, intent(in) :: n
      complex(rp), allocatable, intent(out) :: v(:)
      integer :: i
      allocate (v(n))
      do i = 1, n
         v(i) = cmplx(cos(1.3_rp*i), sin(0.7_rp*i), rp) + 0.5_rp
      end do
   end subroutine start_vector

   subroutine report(name, ok, tmin, tmax, edge)
      character(len=*), intent(in) :: name
      logical, intent(in) :: ok
      real(rp), intent(in) :: tmin, tmax, edge
      if (ok) then
         print '(a,a,3es18.10)', 'PASS ', name//' theta_min, theta_max, edge =', tmin, tmax, edge
      else
         print '(a,a,3es18.10)', 'FAIL ', name//' theta_min, theta_max, edge =', tmin, tmax, edge
         failed = .true.
      end if
   end subroutine report

end program test_lanczos_extremes
