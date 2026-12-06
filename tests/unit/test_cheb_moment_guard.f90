!------------------------------------------------------------------------------
! RS-LMTO-ASA -- unit test
!------------------------------------------------------------------------------
!
!> @brief Chebyshev moment guard (cheb_moment_ratio) against closed-form moments.
!> @details Moments of diagonal or rotated operators are written here from
!>          T_n(cos t) = cos(n t) and T_n(x) = cosh(n acosh x) for x > 1.
!>          G1: diag(cos 0.3, 1.1), 20 orders: ratio = cosh(19 acosh 1.1).
!>          G2: 2x2 rotated operator, eigenvalues cos 0.3 and cos 2.0: ratio <= 1;
!>              the same with 1.05 in place of cos 2.0: ratio > 1.
!>          G3: explicit bra/ket norms (1, 3) and (0.5, 1), only mu(1,2,n) = 0.5 cos(0.7 n):
!>              ratio 0.5 (bra and ket norms swapped would give 1/3).
!>          G4: one NaN moment gives a NaN ratio.
!>          G5: zero-norm orbital: its moments are skipped, ratio 1.
!>          These are plumbing checks of the guard, not validation of any route.
!------------------------------------------------------------------------------
program test_cheb_moment_guard
   use precision_mod, only: rp
   use spectrum_bounds_mod, only: cheb_moment_ratio
   use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_nan
   implicit none

   integer, parameter :: nmom = 20
   real(rp), parameter :: tol = 1.0e-12_rp
   complex(rp) :: mu(2, 2, nmom)
   real(rp) :: r, expected
   logical :: failed
   integer :: n

   failed = .false.

   ! G1
   mu = (0.0_rp, 0.0_rp)
   do n = 1, nmom
      mu(1, 1, n) = cos(0.3_rp*(n - 1))
      mu(2, 2, n) = cosh((n - 1)*acosh(1.1_rp))
   end do
   r = cheb_moment_ratio(mu)
   expected = cosh((nmom - 1)*acosh(1.1_rp))
   call report('G1 outside eigenvalue', abs(r - expected) <= tol*expected, r, expected)

   ! G2
   call rotated(cos(2.0_rp), mu)
   r = cheb_moment_ratio(mu)
   call report('G2 inside, rotated', r <= 1.0_rp + tol, r, 1.0_rp)
   call rotated(1.05_rp, mu)
   r = cheb_moment_ratio(mu)
   call report('G2 outside, rotated', r > 1.0_rp + 1.0e-3_rp, r, 1.0_rp)

   ! G3
   mu = (0.0_rp, 0.0_rp)
   do n = 1, nmom
      mu(1, 2, n) = 0.5_rp*cos(0.7_rp*(n - 1))
   end do
   r = cheb_moment_ratio(mu, [1.0_rp, 3.0_rp], [0.5_rp, 1.0_rp])
   call report('G3 explicit norms', abs(r - 0.5_rp) <= tol, r, 0.5_rp)

   ! G4
   call rotated(cos(2.0_rp), mu)
   mu(2, 1, 7) = cmplx(ieee_value(1.0_rp, ieee_quiet_nan), 0.0_rp, rp)
   r = cheb_moment_ratio(mu)
   call report('G4 NaN moment', ieee_is_nan(r), r, 0.0_rp)

   ! G5
   mu = (0.0_rp, 0.0_rp)
   do n = 1, nmom
      mu(1, 1, n) = cos(0.4_rp*(n - 1))
   end do
   mu(2, 2, 5) = (1.0e-3_rp, 0.0_rp)
   r = cheb_moment_ratio(mu)
   call report('G5 zero-norm orbital', abs(r - 1.0_rp) <= tol, r, 1.0_rp)

   if (failed) error stop 1
   print '(a)', 'ALL PASS'

contains

   !> Moments of U diag(cos 0.3, x2) U^H with U a rotation by 0.6 rad.
   subroutine rotated(x2, m)
      real(rp), intent(in) :: x2
      complex(rp), intent(out) :: m(2, 2, nmom)
      real(rp) :: c, s, t1, t2
      integer :: k
      c = cos(0.6_rp)
      s = sin(0.6_rp)
      do k = 1, nmom
         t1 = cos(0.3_rp*(k - 1))
         if (x2 <= 1.0_rp) then
            t2 = cos((k - 1)*acos(x2))
         else
            t2 = cosh((k - 1)*acosh(x2))
         end if
         m(1, 1, k) = c*c*t1 + s*s*t2
         m(2, 2, k) = s*s*t1 + c*c*t2
         m(1, 2, k) = c*s*(t1 - t2)
         m(2, 1, k) = m(1, 2, k)
      end do
   end subroutine rotated

   subroutine report(name, ok, got, want)
      character(len=*), intent(in) :: name
      logical, intent(in) :: ok
      real(rp), intent(in) :: got, want
      if (ok) then
         print '(a,a,es14.6)', 'PASS ', name//' ratio=', got
      else
         print '(a,a,2es14.6)', 'FAIL ', name//' ratio, expected=', got, want
         failed = .true.
      end if
   end subroutine report

end program test_cheb_moment_guard
