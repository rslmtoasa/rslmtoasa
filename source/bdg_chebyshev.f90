!------------------------------------------------------------------------------
! RS-LMTO-ASA
!------------------------------------------------------------------------------
!
! MODULE: bdg_chebyshev_mod
!
!> Real-space Chebyshev (Kernel Polynomial Method) Bogoliubov-de Gennes solver.
!> Implements the Stage 3 specification in docs/source/theory/bdg_chebyshev_gpu_spec.rst.
!------------------------------------------------------------------------------
module bdg_chebyshev_mod
   use precision_mod, only: rp
   use basis_mod, only: norb, nb
   use math_mod, only: pi, hcpx, jackson_kernel, lorentz_kernel
   use logger_mod, only: g_logger
   use string_mod, only: int2str
   implicit none
   private

   public :: bdg_cheb_kernel
   public :: bdg_cheb_fermi_coeffs
   public :: bdg_rs_to_cubic_blocks
   public :: bdg_rs_gershgorin_scale
   public :: bdg_rs_cheb_site_moments
   public :: bdg_rs_cheb_reconstruct

contains

   pure function fermi_occ(e, kT) result(f)
      real(rp), intent(in) :: e, kT
      real(rp) :: f, x

      if (kT <= 0.0_rp) then
         if (e < 0.0_rp) then
            f = 1.0_rp
         else if (e > 0.0_rp) then
            f = 0.0_rp
         else
            f = 0.5_rp
         end if
      else
         x = e/kT
         if (x > 50.0_rp) then
            f = 0.0_rp
         else if (x < -50.0_rp) then
            f = 1.0_rp
         else
            f = 1.0_rp/(1.0_rp + exp(x))
         end if
      end if
   end function fermi_occ

   !> @brief Compute Chebyshev damping kernel weights g(1:n_mom).
   subroutine bdg_cheb_kernel(n_mom, kernel_name, g)
      integer, intent(in) :: n_mom
      character(len=*), intent(in) :: kernel_name
      real(rp), intent(out) :: g(n_mom)

      select case (trim(adjustl(kernel_name)))
      case ('jackson')
         call jackson_kernel(n_mom, g)
      case ('lorentz')
         call lorentz_kernel(n_mom, g, 4.0_rp)
      case ('none')
         g = 1.0_rp
      case default
         call g_logger%fatal('[bdg_chebyshev.bdg_cheb_kernel]: unknown cheb_kernel "'// &
                             trim(kernel_name)//'" (expected jackson, lorentz, or none)', __FILE__, __LINE__)
      end select
   end subroutine bdg_cheb_kernel

   !> @brief Chebyshev expansion coefficients c_m * g_m of f_T(a*x) on x in [-1, 1].
   !> @details Uses exact Gauss-Chebyshev midpoint quadrature on N_q = max(4*n_mom, 4096) nodes.
   !>          By particle-hole symmetry of f_T(E) - 1/2, c_0 = 1/2 and all even c_{2k} (k >= 1) vanish.
   subroutine bdg_cheb_fermi_coeffs(a, kT, n_mom, kernel_name, coeffs)
      real(rp), intent(in) :: a, kT
      integer, intent(in) :: n_mom
      character(len=*), intent(in) :: kernel_name
      real(rp), intent(out) :: coeffs(n_mom)
      real(rp), allocatable :: g(:), theta(:), fval(:)
      integer :: nq, j, m
      real(rp) :: inv_nq, s

      if (a <= 0.0_rp) call g_logger%fatal('[bdg_chebyshev.bdg_cheb_fermi_coeffs]: a must be > 0', __FILE__, __LINE__)
      if (n_mom < 2) call g_logger%fatal('[bdg_chebyshev.bdg_cheb_fermi_coeffs]: n_mom must be >= 2', __FILE__, __LINE__)

      allocate (g(n_mom))
      call bdg_cheb_kernel(n_mom, kernel_name, g)

      nq = max(4*n_mom, 4096)
      allocate (theta(nq), fval(nq))
      inv_nq = 1.0_rp/real(nq, rp)
      do j = 1, nq
         theta(j) = pi*(real(j, rp) - 0.5_rp)*inv_nq
         fval(j) = fermi_occ(a*cos(theta(j)), kT)
      end do

      coeffs = 0.0_rp
      coeffs(1) = 0.5_rp*g(1)
      !$omp parallel do default(shared) private(m, j, s)
      do m = 1, n_mom - 1, 2
         s = 0.0_rp
         do j = 1, nq
            s = s + fval(j)*cos(real(m, rp)*theta(j))
         end do
         coeffs(m + 1) = (2.0_rp*inv_nq*s)*g(m + 1)
      end do
      !$omp end parallel do
   end subroutine bdg_cheb_fermi_coeffs

   !> @brief Transform a single nb x nb block from complex spherical harmonics to real cubic orbitals.
   subroutine block_to_cubic(blk)
      complex(rp), intent(inout) :: blk(:, :)
      integer :: p, q

      do q = 0, size(blk, 2) - norb, norb
         do p = 0, size(blk, 1) - norb, norb
            call hcpx(blk(p + 1:p + norb, q + 1:q + norb), 'sph2cart')
         end do
      end do
   end subroutine block_to_cubic

   !> @brief Fold lsham into on-site slots and convert ee/hall blocks to the real cubic basis once.
   subroutine bdg_rs_to_cubic_blocks(ee, hall, lsham, iz, nmax, has_lsham, ee_c, hall_c)
      complex(rp), intent(in) :: ee(:, :, :, :)
      complex(rp), intent(in) :: hall(:, :, :, :)
      complex(rp), intent(in) :: lsham(:, :, :)
      integer, intent(in) :: iz(:), nmax
      logical, intent(in) :: has_lsham
      complex(rp), allocatable, intent(out) :: ee_c(:, :, :, :), hall_c(:, :, :, :)
      integer :: it, ineigh, isite

      allocate (ee_c(size(ee, 1), size(ee, 2), size(ee, 3), size(ee, 4)))
      ee_c = ee
      do it = 1, size(ee_c, 4)
         if (has_lsham) ee_c(:, :, 1, it) = ee_c(:, :, 1, it) + lsham(:, :, it)
         do ineigh = 1, size(ee_c, 3)
            call block_to_cubic(ee_c(:, :, ineigh, it))
         end do
      end do

      if (nmax > 0 .and. size(hall, 4) >= nmax) then
         allocate (hall_c(size(hall, 1), size(hall, 2), size(hall, 3), nmax))
         hall_c = hall(:, :, :, 1:nmax)
         do isite = 1, nmax
            if (has_lsham) hall_c(:, :, 1, isite) = hall_c(:, :, 1, isite) + lsham(:, :, iz(isite))
            do ineigh = 1, size(hall_c, 3)
               call block_to_cubic(hall_c(:, :, ineigh, isite))
            end do
         end do
      else
         allocate (hall_c(size(ee, 1), size(ee, 2), 1, 0))
      end if
   end subroutine bdg_rs_to_cubic_blocks

   !> @brief Guaranteed spectral half-width a > ||H_BdG||_2 via Gershgorin bound + 5% safety margin.
   pure function bdg_rs_gershgorin_scale(ee_c, hall_c, nn, iz, kk, nmax, mu, delta) result(a)
      complex(rp), intent(in) :: ee_c(:, :, :, :), hall_c(:, :, :, :)
      integer, intent(in) :: nn(:, :), iz(:), kk, nmax
      real(rp), intent(in) :: mu
      complex(rp), intent(in) :: delta(:, :)
      real(rp) :: a
      integer :: s, ih, nr, ineigh, p, q, nloc
      real(rp) :: row_sum, max_row, dmax
      complex(rp) :: val

      nloc = size(ee_c, 1)
      max_row = 0.0_rp
      do s = 1, kk
         ih = iz(s)
         nr = nn(s, 1)
         do p = 1, nloc
            row_sum = 0.0_rp
            do ineigh = 1, nr
               if (ineigh > 1 .and. nn(s, ineigh) == 0) cycle
               do q = 1, nloc
                  if (s <= nmax) then
                     val = hall_c(p, q, ineigh, s)
                  else
                     val = ee_c(p, q, ineigh, ih)
                  end if
                  if (ineigh == 1 .and. p == q) val = val - cmplx(mu, 0.0_rp, rp)
                  row_sum = row_sum + abs(val)
               end do
            end do
            if (row_sum > max_row) max_row = row_sum
         end do
      end do
      dmax = 0.0_rp
      if (size(delta) > 0) dmax = maxval(abs(delta))
      a = 1.05_rp*max(max_row + dmax, 1.0_rp)
   end function bdg_rs_gershgorin_scale

   !> @brief Apply (H_BdG / a) to a Nambu block state psi_in(2*nb, 2*nb, kk) with light-cone tracking.
   subroutine apply_scaled_bdg(nb_in, norb_in, ee_c, hall_c, nn, iz, kk, nmax, mu, delta_site, a, &
                               active_in, psi_in, active_out, psi_out)
      integer, intent(in) :: nb_in, norb_in, kk, nmax
      complex(rp), intent(in) :: ee_c(:, :, :, :), hall_c(:, :, :, :)
      integer, intent(in) :: nn(:, :), iz(:)
      real(rp), intent(in) :: mu, a
      complex(rp), intent(in) :: delta_site(norb_in, kk)
      logical, intent(in) :: active_in(kk)
      complex(rp), intent(in) :: psi_in(2*nb_in, 2*nb_in, kk)
      logical, intent(out) :: active_out(kk)
      complex(rp), intent(out) :: psi_out(2*nb_in, 2*nb_in, kk)
      integer :: s, ih, nr, ineigh, j, L, n2
      real(rp) :: inv_a
      complex(rp), parameter :: cone = (1.0_rp, 0.0_rp), czero = (0.0_rp, 0.0_rp)
      complex(rp) :: hconj(nb_in, nb_in), dval, dcon
      logical :: touched
      external :: zgemm

      n2 = 2*nb_in
      inv_a = 1.0_rp/a
      active_out = .false.

      !$omp parallel do default(shared) private(s, ih, nr, ineigh, j, L, hconj, dval, dcon, touched)
      do s = 1, kk
         touched = active_in(s)
         nr = nn(s, 1)
         if (.not. touched) then
            do ineigh = 2, nr
               j = nn(s, ineigh)
               if (j > 0) then
                  if (active_in(j)) then
                     touched = .true.
                     exit
                  end if
               end if
            end do
         end if
         if (.not. touched) cycle

         active_out(s) = .true.
         psi_out(:, :, s) = czero
         ih = iz(s)

         ! On-site normal blocks: (H_ss - mu) on electron half, -(H_ss^* - mu) on hole half
         if (active_in(s)) then
            if (s <= nmax) then
               call zgemm('N', 'N', nb_in, n2, nb_in, cone, hall_c(1, 1, 1, s), nb_in, &
                          psi_in(1, 1, s), n2, cone, psi_out(1, 1, s), n2)
               hconj = -conjg(hall_c(:, :, 1, s))
            else
               call zgemm('N', 'N', nb_in, n2, nb_in, cone, ee_c(1, 1, 1, ih), nb_in, &
                          psi_in(1, 1, s), n2, cone, psi_out(1, 1, s), n2)
               hconj = -conjg(ee_c(:, :, 1, ih))
            end if
            call zgemm('N', 'N', nb_in, n2, nb_in, cone, hconj, nb_in, &
                       psi_in(nb_in + 1, 1, s), n2, cone, psi_out(nb_in + 1, 1, s), n2)

            psi_out(1:nb_in, :, s) = psi_out(1:nb_in, :, s) - mu*psi_in(1:nb_in, :, s)
            psi_out(nb_in + 1:n2, :, s) = psi_out(nb_in + 1:n2, :, s) + mu*psi_in(nb_in + 1:n2, :, s)

            ! On-site spin-singlet pairing: Delta (L up, L dn) = +d, (L dn, L up) = -d
            ! Delta^dag (L up, L dn) = -conjg(d), (L dn, L up) = +conjg(d)
            do L = 1, norb_in
               dval = delta_site(L, s)
               if (dval == czero) cycle
               dcon = conjg(dval)
               psi_out(L, :, s) = psi_out(L, :, s) + dval*psi_in(nb_in + norb_in + L, :, s)
               psi_out(norb_in + L, :, s) = psi_out(norb_in + L, :, s) - dval*psi_in(nb_in + L, :, s)
               psi_out(nb_in + L, :, s) = psi_out(nb_in + L, :, s) - dcon*psi_in(norb_in + L, :, s)
               psi_out(nb_in + norb_in + L, :, s) = psi_out(nb_in + norb_in + L, :, s) + dcon*psi_in(L, :, s)
            end do
         end if

         ! Hopping blocks from active neighbors
         do ineigh = 2, nr
            j = nn(s, ineigh)
            if (j <= 0) cycle
            if (.not. active_in(j)) cycle
            if (s <= nmax) then
               call zgemm('N', 'N', nb_in, n2, nb_in, cone, hall_c(1, 1, ineigh, s), nb_in, &
                          psi_in(1, 1, j), n2, cone, psi_out(1, 1, s), n2)
               hconj = -conjg(hall_c(:, :, ineigh, s))
            else
               call zgemm('N', 'N', nb_in, n2, nb_in, cone, ee_c(1, 1, ineigh, ih), nb_in, &
                          psi_in(1, 1, j), n2, cone, psi_out(1, 1, s), n2)
               hconj = -conjg(ee_c(:, :, ineigh, ih))
            end if
            call zgemm('N', 'N', nb_in, n2, nb_in, cone, hconj, nb_in, &
                       psi_in(nb_in + 1, 1, j), n2, cone, psi_out(nb_in + 1, 1, s), n2)
         end do

         psi_out(:, :, s) = inv_a*psi_out(:, :, s)
      end do
      !$omp end parallel do
   end subroutine apply_scaled_bdg

   !> @brief Compute Nambu Chebyshev moments mu_m = <site_i | T_m(H_BdG/a) | site_i> via double-trick.
   subroutine bdg_rs_cheb_site_moments(site_i, nb_in, norb_in, ee_c, hall_c, nn, iz, kk, nmax, &
                                       mu, delta_site, a, n_mom, mu_mom)
      integer, intent(in) :: site_i, nb_in, norb_in, kk, nmax, n_mom
      complex(rp), intent(in) :: ee_c(:, :, :, :), hall_c(:, :, :, :)
      integer, intent(in) :: nn(:, :), iz(:)
      real(rp), intent(in) :: mu, a
      complex(rp), intent(in) :: delta_site(norb_in, kk)
      complex(rp), intent(out) :: mu_mom(2*nb_in, 2*nb_in, n_mom)
      complex(rp), allocatable :: phi_prev(:, :, :), phi_curr(:, :, :), phi_next(:, :, :)
      logical, allocatable :: act_prev(:), act_curr(:), act_next(:)
      complex(rp) :: acc(2*nb_in, 2*nb_in)
      integer :: n2, nsteps, m, s, p
      complex(rp), parameter :: cone = (1.0_rp, 0.0_rp), czero = (0.0_rp, 0.0_rp)
      external :: zgemm

      if (n_mom < 4 .or. mod(n_mom, 2) /= 0) call g_logger%fatal( &
         '[bdg_chebyshev.bdg_rs_cheb_site_moments]: n_mom must be even and >= 4', __FILE__, __LINE__)
      if (site_i < 1 .or. site_i > kk) call g_logger%fatal( &
         '[bdg_chebyshev.bdg_rs_cheb_site_moments]: site_i out of range', __FILE__, __LINE__)

      n2 = 2*nb_in
      nsteps = (n_mom - 2)/2
      allocate (phi_prev(n2, n2, kk), phi_curr(n2, n2, kk), phi_next(n2, n2, kk))
      allocate (act_prev(kk), act_curr(kk), act_next(kk))
      phi_prev = czero
      phi_curr = czero
      phi_next = czero
      act_prev = .false.
      act_curr = .false.
      act_next = .false.

      ! |Phi_0> = |site_i> (x) I_{2*nb}
      act_prev(site_i) = .true.
      do p = 1, n2
         phi_prev(p, p, site_i) = cone
      end do
      mu_mom(:, :, 1) = phi_prev(:, :, site_i)

      ! |Phi_1> = (H_BdG / a) |Phi_0>
      call apply_scaled_bdg(nb_in, norb_in, ee_c, hall_c, nn, iz, kk, nmax, mu, delta_site, a, &
                            act_prev, phi_prev, act_curr, phi_curr)
      mu_mom(:, :, 2) = phi_curr(:, :, site_i)

      ! Double-trick recurrence: step m gives moments 2*m and 2*m + 1 (1-indexed: 2*m+1 and 2*m+2)
      do m = 1, nsteps
         ! mu_{2m} = 2 <Phi_m | Phi_m> - mu_0
         acc = czero
         do s = 1, kk
            if (.not. act_curr(s)) cycle
            call zgemm('C', 'N', n2, n2, n2, cone, phi_curr(1, 1, s), n2, phi_curr(1, 1, s), n2, cone, acc, n2)
         end do
         mu_mom(:, :, 2*m + 1) = 2.0_rp*acc - mu_mom(:, :, 1)

         ! |Phi_{m+1}> = 2 (H_BdG / a) |Phi_m> - |Phi_{m-1}>
         call apply_scaled_bdg(nb_in, norb_in, ee_c, hall_c, nn, iz, kk, nmax, mu, delta_site, a, &
                               act_curr, phi_curr, act_next, phi_next)
         do s = 1, kk
            if (act_next(s) .and. act_prev(s)) then
               phi_next(:, :, s) = 2.0_rp*phi_next(:, :, s) - phi_prev(:, :, s)
            else if (act_next(s)) then
               phi_next(:, :, s) = 2.0_rp*phi_next(:, :, s)
            else if (act_prev(s)) then
               phi_next(:, :, s) = -phi_prev(:, :, s)
               act_next(s) = .true.
            end if
         end do

         ! mu_{2m+1} = 2 <Phi_m | Phi_{m+1}> - mu_1
         acc = czero
         do s = 1, kk
            if (.not. (act_curr(s) .and. act_next(s))) cycle
            call zgemm('C', 'N', n2, n2, n2, cone, phi_curr(1, 1, s), n2, phi_next(1, 1, s), n2, cone, acc, n2)
         end do
         mu_mom(:, :, 2*m + 2) = 2.0_rp*acc - mu_mom(:, :, 2)

         ! Advance (prev <- curr, curr <- next)
         do s = 1, kk
            if (act_curr(s)) then
               phi_prev(:, :, s) = phi_curr(:, :, s)
            else if (act_prev(s)) then
               phi_prev(:, :, s) = czero
            end if
            if (act_next(s)) then
               phi_curr(:, :, s) = phi_next(:, :, s)
            else if (act_curr(s)) then
               phi_curr(:, :, s) = czero
            end if
         end do
         act_prev = act_curr
         act_curr = act_next
      end do
   end subroutine bdg_rs_cheb_site_moments

   !> @brief Reconstruct chi_i, nel_i, and (optionally) electron-projected LDOS from site Chebyshev moments.
   subroutine bdg_rs_cheb_reconstruct(mu_mom, coeffs, a, kernel_name, norb_in, chi_i, nel_i, energies, dos_i)
      complex(rp), intent(in) :: mu_mom(:, :, :)
      real(rp), intent(in) :: coeffs(:), a
      character(len=*), intent(in) :: kernel_name
      integer, intent(in) :: norb_in
      complex(rp), intent(out) :: chi_i(norb_in)
      real(rp), intent(out) :: nel_i(2)
      real(rp), intent(in), optional :: energies(:)
      real(rp), intent(out), optional :: dos_i(:)
      integer :: n2, nb_in, n_mom, m, L, ie, ne
      complex(rp), allocatable :: pmat(:, :)
      real(rp), allocatable :: g(:), tr_ee(:)
      real(rp) :: x, t0, t1, t2, s, denom

      n2 = size(mu_mom, 1)
      nb_in = n2/2
      n_mom = size(mu_mom, 3)
      allocate (pmat(n2, n2))
      pmat = (0.0_rp, 0.0_rp)
      do m = 1, n_mom
         if (coeffs(m) == 0.0_rp) cycle
         pmat = pmat + coeffs(m)*mu_mom(:, :, m)
      end do

      nel_i = 0.0_rp
      do L = 1, norb_in
         nel_i(1) = nel_i(1) + real(pmat(L, L), rp)
         nel_i(2) = nel_i(2) + real(pmat(norb_in + L, norb_in + L), rp)
         ! Singlet antisymmetrized chi = 0.5 * (P_eh(L dn, L up) - P_eh(L up, L dn))
         chi_i(L) = 0.5_rp*(pmat(norb_in + L, nb_in + L) - pmat(L, nb_in + norb_in + L))
      end do

      if (present(energies) .and. present(dos_i)) then
         ne = size(energies)
         allocate (g(n_mom), tr_ee(n_mom))
         call bdg_cheb_kernel(n_mom, kernel_name, g)
         do m = 1, n_mom
            s = 0.0_rp
            do L = 1, nb_in
               s = s + real(mu_mom(L, L, m), rp)
            end do
            tr_ee(m) = s*g(m)
         end do
         do ie = 1, ne
            x = energies(ie)/a
            if (abs(x) >= 1.0_rp) then
               dos_i(ie) = 0.0_rp
               cycle
            end if
            denom = pi*a*sqrt(1.0_rp - x*x)
            t0 = 1.0_rp
            t1 = x
            s = tr_ee(1)*t0 + 2.0_rp*tr_ee(2)*t1
            do m = 3, n_mom
               t2 = 2.0_rp*x*t1 - t0
               s = s + 2.0_rp*tr_ee(m)*t2
               t0 = t1
               t1 = t2
            end do
            dos_i(ie) = s/denom
         end do
      end if
   end subroutine bdg_rs_cheb_reconstruct

end module bdg_chebyshev_mod
