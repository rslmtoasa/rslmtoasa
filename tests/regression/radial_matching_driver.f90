! Synthetic p state in a pure Coulomb field. The radial equations add
! -2*Z/r explicitly. The supplied regular potential is identically zero.
program radial_matching_driver
   use isolated_radial
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   implicit none
   integer, parameter :: nr = 301, l = 1
   real(rp), parameter :: z = 3.0_rp, a = 0.032_rp, b = 0.000204410206537186_rp
   real(rp), parameter :: tol = 1.0e-12_rp, slope = -0.16822531226769408_rp
   real(rp) :: r(nr), v(nr), g(nr, 2), gp(nr, 2), gpp(nr, 2)
   real(rp) :: e, q, norm, m, phi, dphi, phip, dphip, p
   integer :: nre, match, i
   logical :: ok
   character(32) :: task

   call get_command_argument(1, task)
   v = 0.0_rp
   do i = 1, nr
      r(i) = b*(exp(a*(i - 1)) - 1.0_rp)
   end do
   select case (task)
   case ('switch')
      ! Just inside the interval where the first maximum switches between
      ! odd points 275 and 277. The old search exhausted all 400 trials.
      call solve(slope - 1.0e-9_rp)
      if (match /= 277 .or. abs(e + 2.35387972390765_rp) > 2*tol) error stop 'wrong match'
   case ('derivatives')
      ! Two nearby regular inputs have opposite choices of central index.
      ! Pin the discrete common-index results, allowing O(tol / 0.003**2)
      ! numerical differentiation noise. A mixed stencil misses by ~5e-5.
      call derivatives(slope + 1.0e-4_rp, 277, -0.28068576_rp)
      call derivatives(slope - 1.0e-4_rp, 275, -0.28079058_rp)
   case ('outside')
      ! A correct node count alone must not make an excluded root succeed.
      e = -2.15_rp
      call RSEQSR(-2.2_rp, -2.1_rp, e, tol, z, l, 0, 1.0_rp, slope, v, g, q, a, b, r, nr, nre, 0, ok)
      if (ok) error stop 'excluded root accepted'
   case ('wrong_nodes')
      e = -2.3_rp
      call RSEQSR(-25.0_rp, 10.0_rp, e, tol, z, l, 50, 1.0_rp, slope, v, g, q, a, b, r, nr, nre, 0, ok)
      if (ok) error stop 'wrong node count accepted'
   case ('displaced_failure')
      ! An impossible displaced request must stop before differentiation.
      call solve(slope)
      call PHDFSR(z, l, v, e, a, b, r, nr, g, 1.0_rp/sqrt(q), slope/sqrt(q), &
                  gp, gpp, phi, dphi, phip, dphip, p, tol, 50, match)
      error stop 'failed displacement continued'
   case ('second_failure')
      ! A constant shift places the root just below the PHDFSR upper
      ! energy limit. The first displacement is inside, the second outside.
      v = 17.3528797_rp
      call solve(slope)
      call PHDFSR(z, l, v, e, a, b, r, nr, g, 1.0_rp/sqrt(q), slope/sqrt(q), &
                  gp, gpp, phi, dphi, phip, dphip, p, tol, 0, match)
      error stop 'second displacement continued'
   case default
      error stop 'unknown test'
   end select
   write (*, *) 'PASS'

contains

   subroutine solve(s)
      real(rp), intent(in) :: s
      e = -2.3_rp + v(1)
      call RSEQSR(-25.0_rp + v(1), 10.0_rp + v(1), e, tol, z, l, 0, 1.0_rp, s, v, g, q, a, b, r, nr, nre, 0, ok, match)
      if (.not. ok .or. nre /= nr) error stop 'unresolved'
      if (.not. all(ieee_is_finite(g)) .or. .not. ieee_is_finite(e)) error stop 'nonfinite'
      if (any(g(2:, 1) <= 0.0_rp)) error stop 'extra node'
      call GINTSR(g, g, a, b, nr, z, e, l, v, r, norm)
      if (abs(norm - 1.0_rp) > 1.0e-13_rp) error stop 'metric'
      m = 274.074_rp + (2*z/r(nr) + e - v(nr))/274.074_rp
      if (abs(g(nr, 1)*sqrt(q) - 1.0_rp) > 1.0e-13_rp) error stop 'value'
      if (abs(m*g(nr, 2) + g(nr, 1)/r(nr) - s/sqrt(q)) > 1.0e-13_rp) error stop 'slope'
   end subroutine solve

   subroutine derivatives(s, expected_match, second)
      real(rp), intent(in) :: s, second
      integer, intent(in) :: expected_match
      call solve(s)
      if (match /= expected_match) error stop 'unexpected central match'
      call PHDFSR(z, l, v, e, a, b, r, nr, g, 1.0_rp/sqrt(q), s/sqrt(q), &
                  gp, gpp, phi, dphi, phip, dphip, p, tol, 0, match)
      if (.not. all(ieee_is_finite(gp)) .or. .not. all(ieee_is_finite(gpp))) error stop 'nonfinite derivative'
      if (abs(gpp(277, 1) - second) > 1.0e-6_rp) error stop 'mixed stencil'
   end subroutine derivatives

end program radial_matching_driver
