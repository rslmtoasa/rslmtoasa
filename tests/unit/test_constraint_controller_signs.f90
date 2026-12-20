! Sign of the field update for methods 2, 4 and 5 under H = ... + B.sigma
! (moment moves along -B, so the update must be restoring).
!
! One site, m = (1.2, 0, 1.6) (|m| = 2), target +z: the transverse deviation
! is along +x, so the returned field must have bx > 0.
! Method 2: B = lambda_t*(e_out - e_i), e_out = (0.6,0,0.8), e_i = (0,0,1),
!   lambda_t = 5 -> (3, 0, -1)  (no projection in method 2).
! Method 5 (beta = 1): B_new = 5*(m - 2 e_i) = 5*(1.2,0,-0.4) = (6,0,-2);
!   projection removes (e_i.B)e_i/|m|^2 with e_i = (0,0,2): -(-4)(0,0,2)/4,
!   leaving (6,0,0).
! Method 4 (PID): only the sign is checked, because the first-call 0.1
!   damping, the gains and the final longitudinal projection make the
!   magnitude a property of the implementation, not an independent oracle.
program test_constraint_controller_signs
   use cfd, only: initialize_cfd, constrain
   use Parameters, only: dblprec
   implicit none

   real(dblprec), parameter :: tol = 1.0d-12
   real(dblprec) :: mom(3, 1), ref(3, 1), b(3, 1), etcon
   integer :: icons, nfail

   nfail = 0
   mom(:, 1) = [1.2d0, 0.0d0, 1.6d0]
   ref(:, 1) = [0.0d0, 0.0d0, 1.0d0]
   do icons = 2, 5
      if (icons == 3) cycle
      call initialize_cfd(1, 0)
      call initialize_cfd(1, 1, icons, 1)
      b = 0.0d0
      call constrain(mom, ref, b, 1, etcon)
      write (*, '(a,i2,a,3f12.6)') 'method ', icons, ' B (Ry) = ', b(:, 1)
      ! bug caught: anti-restoring sign gives bx < 0
      call check(b(1, 1) > 0.0d0, 'bx > 0')
      if (icons == 2) then
         ! bug caught: wrong sign or wrong lambda_t scaling of the e_out - e_i term
         call check(all(abs(b(:, 1) - [3.0d0, 0.0d0, -1.0d0]) < tol), 'B = (3,0,-1)')
      else if (icons == 5) then
         ! bug caught: wrong sign or missing orthogonalization in the Ma-Dudarev update
         call check(all(abs(b(:, 1) - [6.0d0, 0.0d0, 0.0d0]) < tol), 'B = (6,0,0)')
      end if
   end do
   if (nfail > 0) then
      write (*, '(a,i3)') 'FAILED checks: ', nfail
      stop 1
   end if
   write (*, '(a)') 'all sign checks passed'

contains

   subroutine check(ok, name)
      logical, intent(in) :: ok
      character(*), intent(in) :: name
      if (.not. ok) then
         nfail = nfail + 1
         write (*, '(a,i2,2a)') 'FAIL method ', icons, ': ', name
      end if
   end subroutine check

end program test_constraint_controller_signs
