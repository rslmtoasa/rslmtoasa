!> Free-standing monopoles, with periodic translations in a subspace of R^3.
!> Bare 1/r in inverse bohr. The Ry factor and ASA sphere term belong to bulkpot.
module generalized_madelung_mod
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use precision_mod, only: rp
   use math_mod, only: pi, sqrt_pi, cross_product
   implicit none
   private
   public :: generalized_matrix

   ! Cut erfc and Fourier tails at exp(-48) before polynomial prefactors.
   real(rp), parameter :: cutoff = 48.0_rp

contains

   !> Positions and translations are columns in bohr. alpha_scale varies
   !> the numerical split at fixed gauge. Discard the matrix on any error.
   subroutine generalized_matrix(positions, vectors, mask, matrix, status, alpha_scale)
      real(rp), intent(in) :: positions(:, :), vectors(3, 3)
      logical, intent(in) :: mask(3)
      real(rp), intent(out) :: matrix(:, :)
      integer, intent(out) :: status
      real(rp), optional, intent(in) :: alpha_scale
      real(rp) :: a(3, 3), dual(3, 3), normal(3), measure, alpha, scale, bound(3)
      real(rp) :: r(3), g(3), shift(3), z, value, distance, gnorm, fraction(3), tol, coefficient
      real(rp) :: correction
      integer :: d, n, i, j, k, l, m, nr(3), ng(3)

      status = 1
      n = size(positions, 2)
      if (n < 1 .or. size(positions, 1) /= 3 .or. any(shape(matrix) /= n)) return
      if (.not.all(ieee_is_finite(positions))) return
      scale = 1.0_rp
      if (present(alpha_scale)) scale = alpha_scale
      if (.not.ieee_is_finite(scale) .or. scale <= 0) return
      a = 0
      dual = 0
      d = 0
      do i = 1, 3
         if (.not.mask(i)) cycle
         d = d + 1
         a(:, d) = vectors(:, i)
      end do
      if (.not.all(ieee_is_finite(a))) return

      ! dual(:,i) . a(:,j) = delta_ij in the periodic subspace.
      status = 2
      measure = 0
      alpha = 0
      select case (d)
      case (1)
         measure = norm2(a(:, 1))
         if (measure <= 0) return
         dual(:, 1) = (a(:, 1)/measure)/measure
      case (2)
         normal = cross_product(a(:, 1), a(:, 2))
         measure = norm2(normal)
         if (measure <= 0) return
         normal = normal/measure
         dual(:, 1) = cross_product(a(:, 2), normal)/measure
         dual(:, 2) = cross_product(normal, a(:, 1))/measure
      case (3)
         dual(:, 1) = cross_product(a(:, 2), a(:, 3))
         dual(:, 2) = cross_product(a(:, 3), a(:, 1))
         dual(:, 3) = cross_product(a(:, 1), a(:, 2))
         measure = dot_product(a(:, 1), dual(:, 1))
         if (abs(measure) <= 0) return
         dual = dual/measure
         measure = abs(measure)
      end select
      if (d > 0) then
         if (.not.all(ieee_is_finite(dual))) return
         if (norm2(a)*norm2(dual) > 1/sqrt(epsilon(scale))) return
         alpha = scale*sqrt_pi/measure**(1.0_rp/d)
         ! Cauchy-Schwarz bounds each index independently, including skew
         ! cells. Real displacements are first folded to +/- half a cell.
         bound = sqrt(cutoff)*norm2(dual, dim=1)/alpha
         if (.not.all(bound < huge(1)-2)) return
         nr = floor(bound + 0.5_rp)
         bound = sqrt(cutoff)*alpha*norm2(a, dim=1)/pi
         if (.not.all(bound < huge(1)-2)) return
         ng = floor(bound)
      end if

      status = 0
      do j = 1, n
         do i = 1, j
            r = positions(:, i) - positions(:, j)
            tol = 32*epsilon(scale)*max(norm2(positions(:, i)), norm2(positions(:, j)))
            if (d == 0) then
               value = 0
               if (i /= j) then
                  if (norm2(r) <= tol) then
                     status = 3
                     return
                  end if
                  value = 1/norm2(r)
               end if
            else
               fraction = matmul(r, dual)
               r = r - matmul(a, anint(fraction))
               if (i /= j .and. norm2(r) <= tol) then
                  status = 3
                  return
               end if
               ! Remove only the central singularity, retaining all images.
               correction = 0
               value = 0
               if (i == j) value = -2*alpha/sqrt_pi
               do m = -nr(3), nr(3)
                  do l = -nr(2), nr(2)
                     do k = -nr(1), nr(1)
                        if (i == j .and. all([k, l, m] == 0)) cycle
                        shift = matmul(a, real([k, l, m], rp))
                        distance = norm2(r + shift)
                        if (alpha*distance > sqrt(cutoff)) cycle
                        call accumulate(erfc(alpha*distance)/distance)
                     end do
                  end do
               end do

               ! Open-direction distance and the planar/line average.
               select case (d)
               case (1)
                  z = norm2(cross_product(r, a(:, 1)/measure))
                  call accumulate((2*log(alpha*measure) - ein((alpha*z)**2, status))/measure)
               case (2)
                  z = abs(dot_product(normal, r))
                  call accumulate(-2*pi/measure*(z*erf(alpha*z) + exp(-(alpha*z)**2)/(alpha*sqrt_pi)))
               case (3)
                  call accumulate(-pi/(measure*alpha**2))
               end select
               do m = -ng(3), ng(3)
                  do l = -ng(2), ng(2)
                     do k = -ng(1), ng(1)
                        if (all([k, l, m] == 0)) cycle
                        g = 2*pi*matmul(dual, real([k, l, m], rp))
                        gnorm = norm2(g)
                        if (gnorm > 2*alpha*sqrt(cutoff)) cycle
                        select case (d)
                        case (1)
                           coefficient = wire_integral((gnorm/(2*alpha))**2, (alpha*z)**2, status)
                        case (2)
                           ! Scale the potentially overflowing positive exponential.
                           coefficient = pi/gnorm*(exp(-(gnorm/(2*alpha))**2 - (alpha*z)**2) &
                              *erfc_scaled(gnorm/(2*alpha) + alpha*z) &
                              + exp(-gnorm*z)*erfc(gnorm/(2*alpha) - alpha*z))
                        case (3)
                           coefficient = 4*pi*exp(-(gnorm/(2*alpha))**2)/gnorm**2
                        end select
                        call accumulate(coefficient*cos(dot_product(g, r))/measure)
                     end do
                  end do
               end do
               if (status /= 0) return
            end if
            if (.not.ieee_is_finite(value)) then
               status = 1
               return
            end if
            matrix(i, j) = value
            matrix(j, i) = value
         end do
      end do
   contains

      ! Kahan summation for elongated cells with many small image terms.
      subroutine accumulate(term)
         real(rp), intent(in) :: term
         real(rp) :: delta, updated

         delta = term - correction
         updated = value + delta
         correction = (updated - value) - delta
         value = updated
      end subroutine accumulate
   end subroutine generalized_matrix

   !> Entire exponential integral, including the on-axis limit Ein(0)=0.
   real(rp) function ein(x, status)
      real(rp), intent(in) :: x
      integer, intent(inout) :: status
      real(rp), parameter :: euler = 0.57721566490153286061_rp
      real(rp) :: term
      integer :: i

      if (x > 1) then
         ein = euler + log(x) + wire_integral(x, 0.0_rp, status)
      else
         term = x
         ein = term
         do i = 2, 32
            term = -term*x/i
            ein = ein + term/i
            if (abs(term/i) <= epsilon(x)*ein) return
         end do
         status = 4
      end if
   end function ein

   !> Integral from 0 to infinity of exp(-x*exp(u)-y*exp(-u)) du.
   !> For y=0 this gives E1(x). Omitted tail <= exp(-cutoff)/cutoff.
   !> Composite Gauss-Legendre (order 8) with successive panel doubling.
   real(rp) function wire_integral(x, y, status) result(v)
      real(rp), intent(in) :: x, y
      integer, intent(inout) :: status
      real(rp), parameter :: nodes(4) = [0.1834346424956498_rp, 0.5255324099163290_rp, &
                                        0.7966664774136267_rp, 0.9602898564975362_rp]
      real(rp), parameter :: weights(4) = [0.3626837833783620_rp, 0.3137066458778873_rp, &
                                          0.2223810344533745_rp, 0.1012285362903763_rp]
      real(rp) :: h, upper, t, previous, panel
      integer :: i, j, level, panels, side

      v = 0
      if (x >= cutoff) return
      upper = log(cutoff/x)
      panels = ceiling(upper)
      do level = 1, 10
         previous = v
         v = 0
         h = upper/(2*panels)
         do i = 1, panels
            panel = 0
            do j = 1, 4
               do side = -1, 1, 2
                  t = exp(h*(2*i - 1 + side*nodes(j)))
                  panel = panel + weights(j)*exp(-x*t - y/t)
               end do
            end do
            v = v + h*panel
         end do
         if (level > 1 .and. abs(v - previous) <= 2.e-15_rp*max(1.0_rp, v)) return
         panels = 2*panels
      end do
      status = 4
   end function wire_integral
end module generalized_madelung_mod
