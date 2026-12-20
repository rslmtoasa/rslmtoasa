! Closed-form spinor oracle for the transverse constraint controller (method 3).
!
! Each site is a 2x2 model H = -(delta/2) e_xc.sigma + B.sigma.  The ground
! state has <sigma> = -h/|h| with h = (delta/2) e_xc - B, so the moment is
! m = M h/|h|.  The exact transverse holding field for a target e_t is
! B = (delta/2) (e_xc - (e_xc.e_t) e_t).  The test closes the loop
! B -> m(B) -> constrain() -> B and requires convergence to that field.
!
! Bug caught: a wrong field sign (field pushing the moment away from the
! target) or a gain too high for the response (delta of 0.1-0.25 Ry gives a
! response of order 10 rad/Ry) makes the iteration diverge or oscillate.
program test_constraint_controller_oracle
   use cfd, only: initialize_cfd, constrain
   use Parameters, only: dblprec
   implicit none

   integer, parameter :: ns = 3, maxit = 200
   real(dblprec), parameter :: delta(ns) = [0.10d0, 0.15d0, 0.25d0]
   real(dblprec), parameter :: moment(ns) = [2.2d0, 1.8d0, 0.9d0]
   real(dblprec), parameter :: ang(ns) = [0.3d0, 0.64d0, 0.9d0]
   real(dblprec), parameter :: phi(ns) = [0.0d0, 0.7d0, 2.1d0]
   real(dblprec) :: exc(3, ns), et(3, ns), bex(3, ns), b(3, ns), m(3, ns)
   real(dblprec) :: h(3), perp(3), energy, rms, maxang, maxdb, a
   real(dblprec) :: b1(3, 1)
   integer :: i, it

   ! exchange axes (site 2 and 3 are off the xz plane) and targets rotated by ang
   exc(:, 1) = [0.0d0, 0.0d0, 1.0d0]
   exc(:, 2) = [0.6d0, 0.0d0, 0.8d0]
   exc(:, 3) = [0.0d0, 0.6d0, 0.8d0]
   do i = 1, ns
      perp = cross(exc(:, i), [1.0d0, 0.3d0, 0.1d0])
      perp = perp/norm2(perp)
      perp = cos(phi(i))*perp + sin(phi(i))*cross(exc(:, i), perp)
      et(:, i) = cos(ang(i))*exc(:, i) + sin(ang(i))*perp
      bex(:, i) = 0.5d0*delta(i)*(exc(:, i) - dot_product(exc(:, i), et(:, i))*et(:, i))
   end do

   b = 0.0d0
   call initialize_cfd(ns, 1, 3, 1)
   do it = 1, maxit
      call model(b, m)
      rms = 0.0d0
      do i = 1, ns
         rms = rms + angle(m(:, i), et(:, i))**2
      end do
      rms = sqrt(rms/ns)
      if (rms < 1.0d-10) exit
      call constrain(m, et, b, ns, energy)
      if (.not. all(abs(b) < 1.0d3)) exit
   end do

   call model(b, m)
   maxang = 0.0d0
   do i = 1, ns
      a = angle(m(:, i), et(:, i))
      maxang = max(maxang, a)
   end do
   maxdb = maxval(abs(b - bex))
   write (*, '(a,i4)') 'iterations: ', it
   write (*, '(a,es12.4,a)') 'max |B - B_exact|: ', maxdb, ' Ry'
   write (*, '(a,es12.4,a)') 'max angle error  : ', maxang, ' rad'
   if (it >= maxit .or. maxdb > 1.0d-8 .or. maxang > 1.0d-8 .or. maxdb /= maxdb) then
      write (*, '(a)') 'RESULT: FAIL'
      error stop 1
   end if

   ! Capped initial gain: lambda_in = 0.005 < lambda0 = 0.02.  One call, fresh
   ! history, e_i = z, m = 2*(0.6,0,0.8) so the transverse error is
   ! d = (0.6,0,0) and B = 0.5*0.005*d = (0.0015,0,0).
   ! Bug caught: constraints_lambda ignored or initial gain not capped
   ! (B would be 0.5*0.02*0.6 = 0.006).
   call initialize_cfd(1, 0)
   call initialize_cfd(1, 1, 3, 1, lambda_in=0.005d0)
   b1 = 0.0d0
   call constrain(reshape([1.2d0, 0.0d0, 1.6d0], [3, 1]), reshape([0.0d0, 0.0d0, 1.0d0], [3, 1]), b1, 1, energy)
   write (*, '(a,3es12.4)') 'capped-gain B   : ', b1(:, 1)
   if (maxval(abs(b1(:, 1) - [0.0015d0, 0.0d0, 0.0d0])) > 1.0d-14) then
      write (*, '(a)') 'RESULT: FAIL'
      error stop 1
   end if
   write (*, '(a)') 'RESULT: PASS'

contains

   subroutine model(field, mom)
      real(dblprec), intent(in) :: field(3, ns)
      real(dblprec), intent(out) :: mom(3, ns)
      integer :: k
      do k = 1, ns
         h = 0.5d0*delta(k)*exc(:, k) - field(:, k)
         mom(:, k) = moment(k)*h/norm2(h)
      end do
   end subroutine model

   function angle(u, v) result(r)
      real(dblprec), intent(in) :: u(3), v(3)
      real(dblprec) :: r
      r = atan2(norm2(cross(u, v)), dot_product(u, v))
   end function angle

   function cross(u, v) result(w)
      real(dblprec), intent(in) :: u(3), v(3)
      real(dblprec) :: w(3)
      w = [u(2)*v(3) - u(3)*v(2), u(3)*v(1) - u(1)*v(3), u(1)*v(2) - u(2)*v(1)]
   end function cross

end program test_constraint_controller_oracle
