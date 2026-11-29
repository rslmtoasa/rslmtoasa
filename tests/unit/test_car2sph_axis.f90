!------------------------------------------------------------------------------
! RS-LMTO-ASA -- unit test
!------------------------------------------------------------------------------
!
!> @brief car2sph on axis-aligned unit vectors carrying 1e-13 noise.
!> @details Analytic angles: (0,0,1) -> phi = 0 (theta undefined, not checked); (1,0,0) -> theta = 0, phi = pi/2;
!>          (0,1,0) -> theta = pi/2, phi = pi/2; (1,1,1)/sqrt3 -> theta = pi/4, phi = acos(1/sqrt3).
!>          A car2sph that passes Z/R2 = 1 + 4.4e-16 to ACOS returns NaN for the z case (the local_axis NaN).
!------------------------------------------------------------------------------
program test_car2sph_axis
   use math_mod, only: car2sph, pi
   implicit none

   real(selected_real_kind(15)), parameter :: tol = 1.0d-12
   real(selected_real_kind(15)) :: c(3), s(3), s3
   integer :: nfail

   nfail = 0
   s3 = 1.0d0/sqrt(3.0d0)

   c = [4.1d-13, -1.3d-12, 1.0d0 - epsilon(1.0d0)]
   call check('z', c, 0.0d0, 0.0d0, .false.)
   c = [1.0d0, -2.0d-13, 1.5d-13]
   call check('x', c, 0.0d0, 0.5d0*pi, .true.)
   c = [3.0d-13, 1.0d0, -1.0d-13]
   call check('y', c, 0.5d0*pi, 0.5d0*pi, .true.)
   c = [s3 + 1.0d-13, s3 - 1.0d-13, s3 + 2.0d-13]
   call check('111', c, 0.25d0*pi, acos(s3), .true.)

   if (nfail /= 0) then
      print '(a,i0,a)', 'FAIL: ', nfail, ' car2sph checks'
      stop 1
   end if
   print '(a)', 'PASS: car2sph axis-aligned'

contains

   subroutine check(name, v, theta_ref, phi_ref, check_theta)
      character(*), intent(in) :: name
      real(selected_real_kind(15)), intent(in) :: v(3), theta_ref, phi_ref
      logical, intent(in) :: check_theta
      call car2sph(v, s)
      print '(a,a,2es24.15)', 'car2sph ', name, s(1), s(2)
      if (.not. (abs(s(2) - phi_ref) < tol)) nfail = nfail + 1
      if (check_theta) then
         if (.not. (abs(s(1) - theta_ref) < tol)) nfail = nfail + 1
      end if
   end subroutine check

end program test_car2sph_axis
