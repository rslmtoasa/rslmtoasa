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
   use basis_mod, only: lmax_basis, norb, nb
   use math_mod, only: pi, hcpx, jackson_kernel, lorentz_kernel
   use mpi_mod, only: rank, numprocs, ierr, g_parallel_context
   use bdg_mod, only: bdg_gap, anderson_step
   use bdg_gpu_mod, only: bdg_gpu_context, bdg_rs_gpu_open, bdg_rs_gpu_close, bdg_rs_gpu_set_hamiltonian, &
                          bdg_rs_build_nambu_blocks, bdg_rs_gpu_cheb_moments
   use logger_mod, only: g_logger
   use string_mod, only: int2str, real2str
#ifdef USE_MPI
   use mpi
#endif
   implicit none
   private

   public :: bdg_cheb_kernel
   public :: bdg_cheb_fermi_coeffs
   public :: bdg_rs_to_cubic_blocks
   public :: bdg_rs_gershgorin_scale
   public :: bdg_rs_cheb_site_moments
   public :: bdg_rs_cheb_reconstruct
   public :: bdg_rs_cheb_iterate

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

   !> @brief Tight spectral half-width via 25-step Hermitian Lanczos on (H - mu) + 15% margin, capped by Gershgorin.
   function bdg_rs_lanczos_scale(site_i, nb_in, ee_c, hall_c, nn, iz, kk, nmax, mu, delta) result(a)
      integer, intent(in) :: site_i, nb_in, kk, nmax
      complex(rp), intent(in) :: ee_c(:, :, :, :), hall_c(:, :, :, :)
      integer, intent(in) :: nn(:, :), iz(:)
      real(rp), intent(in) :: mu
      complex(rp), intent(in) :: delta(:, :)
      real(rp) :: a
      integer, parameter :: n_lanc = 25
      complex(rp), allocatable :: v_prev(:, :), v_curr(:, :), w(:, :)
      logical, allocatable :: act_curr(:), act_next(:)
      real(rp) :: alpha(n_lanc), beta(n_lanc), diag(n_lanc), offd(n_lanc), work(max(1, 2*n_lanc - 2)), z_dummy(1, 1)
      real(rp) :: nrm, dmax, a_gersh, a_lanc
      integer :: k, s, ih, nr, ineigh, j, p, m_eff, info
      complex(rp), parameter :: cone = (1.0_rp, 0.0_rp), czero = (0.0_rp, 0.0_rp)
      external :: zgemv, dstev

      a_gersh = bdg_rs_gershgorin_scale(ee_c, hall_c, nn, iz, kk, nmax, mu, delta)
      allocate (v_prev(nb_in, kk), v_curr(nb_in, kk), w(nb_in, kk), act_curr(kk), act_next(kk))
      v_prev = czero
      v_curr = czero
      act_curr = .false.
      act_curr(site_i) = .true.
      do p = 1, nb_in
         v_curr(p, site_i) = cmplx(cos(real(p, rp)*1.3_rp), sin(real(p, rp)*0.7_rp), rp)
      end do
      nrm = sqrt(real(sum(conjg(v_curr(:, site_i))*v_curr(:, site_i)), rp))
      v_curr(:, site_i) = v_curr(:, site_i)/nrm

      alpha = 0.0_rp
      beta = 0.0_rp
      m_eff = 0
      do k = 1, n_lanc
         m_eff = k
         act_next = .false.
         do s = 1, kk
            if (.not. act_curr(s)) then
               nr = nn(s, 1)
               do ineigh = 2, nr
                  j = nn(s, ineigh)
                  if (j > 0) then
                     if (act_curr(j)) then
                        act_next(s) = .true.
                        exit
                     end if
                  end if
               end do
            else
               act_next(s) = .true.
            end if
            if (.not. act_next(s)) cycle
            w(:, s) = czero
            ih = iz(s)
            nr = nn(s, 1)
            if (act_curr(s)) then
               if (s <= nmax) then
                  call zgemv('N', nb_in, nb_in, cone, hall_c(1, 1, 1, s), nb_in, v_curr(1, s), 1, cone, w(1, s), 1)
               else
                  call zgemv('N', nb_in, nb_in, cone, ee_c(1, 1, 1, ih), nb_in, v_curr(1, s), 1, cone, w(1, s), 1)
               end if
               w(:, s) = w(:, s) - mu*v_curr(:, s)
            end if
            do ineigh = 2, nr
               j = nn(s, ineigh)
               if (j <= 0) cycle
               if (.not. act_curr(j)) cycle
               if (s <= nmax) then
                  call zgemv('N', nb_in, nb_in, cone, hall_c(1, 1, ineigh, s), nb_in, v_curr(1, j), 1, cone, w(1, s), 1)
               else
                  call zgemv('N', nb_in, nb_in, cone, ee_c(1, 1, ineigh, ih), nb_in, v_curr(1, j), 1, cone, w(1, s), 1)
               end if
            end do
         end do

         alpha(k) = 0.0_rp
         do s = 1, kk
            if (act_curr(s)) alpha(k) = alpha(k) + real(sum(conjg(v_curr(:, s))*w(:, s)), rp)
         end do
         do s = 1, kk
            if (act_next(s)) then
               if (act_curr(s)) w(:, s) = w(:, s) - alpha(k)*v_curr(:, s)
               if (k > 1) w(:, s) = w(:, s) - beta(k - 1)*v_prev(:, s)
            end if
         end do
         nrm = 0.0_rp
         do s = 1, kk
            if (act_next(s)) nrm = nrm + real(sum(conjg(w(:, s))*w(:, s)), rp)
         end do
         nrm = sqrt(nrm)
         if (nrm < 1.0e-12_rp) exit
         beta(k) = nrm
         v_prev = v_curr
         v_curr = czero
         do s = 1, kk
            if (act_next(s)) v_curr(:, s) = w(:, s)/nrm
         end do
         act_curr = act_next
      end do

      diag(1:m_eff) = alpha(1:m_eff)
      if (m_eff > 1) offd(1:m_eff - 1) = beta(1:m_eff - 1)
      call dstev('N', m_eff, diag, offd, z_dummy, 1, work, info)
      if (info == 0 .and. m_eff > 0) then
         dmax = 0.0_rp
         if (size(delta) > 0) dmax = maxval(abs(delta))
         a_lanc = 1.15_rp*(maxval(abs(diag(1:m_eff))) + dmax + 0.05_rp)
         a = min(a_gersh, max(a_lanc, 0.5_rp))
      else
         a = a_gersh
      end if
   end function bdg_rs_lanczos_scale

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

   !> @brief Broadcast site-resolved Delta(norb, nrec) onto every cluster site 1..kk.
   subroutine map_delta_to_cluster(delta, irec, iz, kk, ntype, delta_site)
      complex(rp), intent(in) :: delta(:, :)
      integer, intent(in) :: irec(:), iz(:), kk, ntype
      complex(rp), intent(out) :: delta_site(:, :)
      integer :: type_to_rec(ntype), i, s, t

      type_to_rec = 0
      do i = 1, size(irec)
         t = iz(irec(i))
         if (t >= 1 .and. t <= ntype) then
            if (type_to_rec(t) == 0) type_to_rec(t) = i
         end if
      end do
      delta_site = (0.0_rp, 0.0_rp)
      do s = 1, kk
         t = iz(s)
         if (t >= 1 .and. t <= ntype) then
            if (type_to_rec(t) > 0) delta_site(:, s) = delta(:, type_to_rec(t))
         end if
      end do
      do i = 1, size(irec)
         delta_site(:, irec(i)) = delta(:, i)
      end do
   end subroutine map_delta_to_cluster

   subroutine write_rs_state_header(ntype)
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
   end subroutine write_rs_state_header

   subroutine write_rs_state_row(iter, dmax, n_normal, nel, delta, chi, type_of, ntype)
      integer, intent(in) :: iter, type_of(:), ntype
      real(rp), intent(in) :: dmax, n_normal, nel(2)
      complex(rp), intent(in) :: delta(:, :), chi(:, :)
      integer :: funit, t, l, i, L1, nl, cnt
      real(rp) :: dsum, csum

      if (rank /= 0) return
      nl = lmax_basis + 1
      if (iter == 1) call write_rs_state_header(ntype)
      open (newunit=funit, file='bdg_state.dat', action='write', status='old', position='append')
      write (funit, '(i6,2es24.16)', advance='no') iter, dmax, sum(nel) - n_normal
      do t = 1, ntype
         do l = 0, nl - 1
            dsum = 0.0_rp
            csum = 0.0_rp
            cnt = 0
            do i = 1, size(type_of)
               if (type_of(i) /= t) cycle
               do L1 = l**2 + 1, (l + 1)**2
                  dsum = dsum + abs(delta(L1, i))
                  csum = csum + abs(chi(L1, i))
                  cnt = cnt + 1
               end do
            end do
            if (cnt > 0) then
               write (funit, '(2es24.16)', advance='no') dsum/cnt, csum/cnt
            else
               write (funit, '(2es24.16)', advance='no') 0.0_rp, 0.0_rp
            end if
         end do
      end do
      write (funit, *)
      close (funit)
   end subroutine write_rs_state_row

   !> @brief Self-consistent real-space Chebyshev BdG driver with MPI parallelization over nrec sites.
   subroutine bdg_rs_cheb_iterate(ee_c, hall_c, nn, iz, irec, kk, nmax, ntype, mu, kT, kmat, type_of, &
                                  mix, tol, tol_rel, anderson_m, max_iter, n_mom, kernel_name, scale_in, &
                                  delta, chi, nel, n_normal, niter, dmax, dos_energies, dos, use_gpu, gpu_fp64)
      complex(rp), intent(in) :: ee_c(:, :, :, :), hall_c(:, :, :, :)
      integer, intent(in) :: nn(:, :), iz(:), irec(:), kk, nmax, ntype, type_of(:)
      real(rp), intent(in) :: mu, kT, kmat(:, :, :), mix, tol, tol_rel, scale_in
      integer, intent(in) :: anderson_m, max_iter, n_mom
      character(len=*), intent(in) :: kernel_name
      complex(rp), intent(inout) :: delta(:, :)
      complex(rp), intent(out) :: chi(:, :)
      real(rp), intent(out) :: nel(2), n_normal, dmax
      integer, intent(out) :: niter
      real(rp), intent(in) :: dos_energies(:)
      real(rp), intent(out) :: dos(:, :)
      logical, intent(in), optional :: use_gpu, gpu_fp64
      integer :: nrec, first, last, cnt, i, iter, nv, n_hist, m_eff, t
      real(rp) :: a, nel_i(2), dnorm, thresh
      complex(rp), allocatable :: delta_site(:, :), delta_new(:, :), mu_mom(:, :, :)
      complex(rp), allocatable :: delta_type(:, :), ee_nambu(:, :, :, :), hall_nambu(:, :, :, :)
      real(rp), allocatable :: coeffs(:), x_cur(:), f_cur(:), x_nxt(:), hist_x(:, :), hist_f(:, :), dos_i(:)
      logical :: converged, gpu_ready
      type(bdg_gpu_context) :: gpu_ctx

      nrec = size(irec)
      call g_parallel_context%split_range(nrec, first, last, cnt)
      allocate (delta_site(norb, kk), delta_new(norb, nrec), mu_mom(2*nb, 2*nb, n_mom))
      allocate (coeffs(n_mom), dos_i(size(dos_energies)), delta_type(norb, ntype))

      gpu_ready = .false.
      if (present(use_gpu)) then
         if (use_gpu) then
            call bdg_rs_gpu_open(gpu_ctx, kk, nb, size(nn, 2), ntype, nmax, present(gpu_fp64) .and. gpu_fp64)
            if (rank == 0) then
               if (gpu_ctx%active) then
                  call g_logger%info('bdg(chebyshev): rsrec CUDA plugin active', __FILE__, __LINE__)
               else
                  call g_logger%warning('bdg(chebyshev): gpu_plugin requested but CUDA plugin/device unavailable; using CPU', &
                                        __FILE__, __LINE__)
               end if
            end if
         end if
      end if

      if (scale_in > 0.0_rp) then
         a = scale_in
      else
         a = bdg_rs_lanczos_scale(irec(1), nb, ee_c, hall_c, nn, iz, kk, nmax, mu, delta)
      end if
      call bdg_cheb_fermi_coeffs(a, kT, n_mom, kernel_name, coeffs)
      if (rank == 0) then
         call g_logger%info('bdg(chebyshev): n_mom='//int2str(n_mom)//' kernel='//trim(kernel_name)// &
                            ' scale='//real2str(a, '(F10.5)')//' Ry', __FILE__, __LINE__)
         if (pi*a/real(n_mom, rp) > 2.0_rp*kT) then
            call g_logger%warning('bdg(chebyshev): KPM energy resolution pi*a/n_mom = '// &
                                  real2str(pi*a/real(n_mom, rp), '(ES10.2)')//' Ry exceeds 2*kT = '// &
                                  real2str(2.0_rp*kT, '(ES10.2)')//' Ry; increase cheb_moments to resolve the gap', &
                                  __FILE__, __LINE__)
         end if
      end if

      n_normal = 0.0_rp
      niter = 0
      dmax = 0.0_rp

      if (max_iter > 0) then
         ! Normal-state reference electron count (Delta = 0)
         delta_site = (0.0_rp, 0.0_rp)
         call gpu_upload(delta_site)
         nel = 0.0_rp
         do i = first, last
            call compute_site_moments(irec(i), delta_site, mu_mom)
            call bdg_rs_cheb_reconstruct(mu_mom, coeffs, a, kernel_name, norb, chi(:, i), nel_i)
            nel = nel + nel_i
         end do
#ifdef USE_MPI
         if (numprocs > 1) call MPI_ALLREDUCE(MPI_IN_PLACE, nel, 2, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
#endif
         n_normal = sum(nel)
         if (rank == 0) call g_logger%info('bdg: N_normal = '//real2str(n_normal, '(F16.10)')//' electrons', __FILE__, __LINE__)

         nv = 2*size(delta)
         m_eff = max(0, anderson_m)
         allocate (x_cur(nv), f_cur(nv), x_nxt(nv))
         if (m_eff > 0) allocate (hist_x(nv, m_eff), hist_f(nv, m_eff))
         n_hist = 0

         do iter = 1, max_iter
            call map_delta_to_cluster(delta, irec, iz, kk, ntype, delta_site)
            call gpu_upload(delta_site)
            chi = (0.0_rp, 0.0_rp)
            nel = 0.0_rp
            do i = first, last
               call compute_site_moments(irec(i), delta_site, mu_mom)
               call bdg_rs_cheb_reconstruct(mu_mom, coeffs, a, kernel_name, norb, chi(:, i), nel_i)
               nel = nel + nel_i
            end do
#ifdef USE_MPI
            if (numprocs > 1) then
               call MPI_ALLREDUCE(MPI_IN_PLACE, chi, size(chi), MPI_DOUBLE_COMPLEX, MPI_SUM, MPI_COMM_WORLD, ierr)
               call MPI_ALLREDUCE(MPI_IN_PLACE, nel, 2, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
            end if
#endif
            call bdg_gap(kmat, type_of, chi, delta_new)
            dmax = maxval(abs(delta_new - delta))
            if (m_eff > 0) then
               x_cur = [real(reshape(delta, [size(delta)]), rp), aimag(reshape(delta, [size(delta)]))]
               f_cur = [real(reshape(delta_new - delta, [size(delta)]), rp), &
                        aimag(reshape(delta_new - delta, [size(delta)]))]
               call anderson_step(x_cur, f_cur, hist_x, hist_f, n_hist, m_eff, mix, x_nxt)
               delta = reshape(cmplx(x_nxt(1:size(delta)), x_nxt(size(delta) + 1:nv), rp), shape(delta))
            else
               delta = (1.0_rp - mix)*delta + mix*delta_new
            end if
            niter = iter
            call write_rs_state_row(iter, dmax, n_normal, nel, delta, chi, type_of, ntype)

            dnorm = maxval(abs(delta))
            if (dnorm < tol) then
               converged = (dmax < tol)
            else
               thresh = tol
               if (tol_rel > 0.0_rp) thresh = min(tol, tol_rel*dnorm)
               converged = (dmax < thresh)
            end if
            if (converged) exit
         end do
      else
         call write_rs_state_header(ntype)
      end if

      ! Final pass at converged/given delta: populate final chi, nel, and electron-projected LDOS
      call map_delta_to_cluster(delta, irec, iz, kk, ntype, delta_site)
      call gpu_upload(delta_site)
      chi = (0.0_rp, 0.0_rp)
      nel = 0.0_rp
      dos = 0.0_rp
      do i = first, last
         call compute_site_moments(irec(i), delta_site, mu_mom)
         call bdg_rs_cheb_reconstruct(mu_mom, coeffs, a, kernel_name, norb, chi(:, i), nel_i, dos_energies, dos_i)
         nel = nel + nel_i
         dos(:, type_of(i)) = dos(:, type_of(i)) + dos_i
      end do
#ifdef USE_MPI
      if (numprocs > 1) then
         call MPI_ALLREDUCE(MPI_IN_PLACE, chi, size(chi), MPI_DOUBLE_COMPLEX, MPI_SUM, MPI_COMM_WORLD, ierr)
         call MPI_ALLREDUCE(MPI_IN_PLACE, nel, 2, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
         call MPI_ALLREDUCE(MPI_IN_PLACE, dos, size(dos), MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
      end if
#endif
      if (max_iter == 0) then
         n_normal = sum(nel)
         if (rank == 0) call g_logger%info('bdg: N_normal = '//real2str(n_normal, '(F16.10)')//' electrons', __FILE__, __LINE__)
      end if
      call bdg_rs_gpu_close(gpu_ctx)

   contains

      !> Uploads the Nambu blocks of d_site for one pass over the sites; the pass uses the CPU if the upload fails.
      subroutine gpu_upload(d_site)
         complex(rp), intent(in) :: d_site(:, :)
         logical :: seen(ntype)
         integer :: ir

         gpu_ready = .false.
         if (.not. gpu_ctx%active) return
         delta_type = (0.0_rp, 0.0_rp)
         seen = .false.
         do ir = 1, nrec
            t = iz(irec(ir))
            if (t >= 1 .and. t <= ntype) then
               if (.not. seen(t)) then
                  delta_type(:, t) = d_site(:, irec(ir))
                  seen(t) = .true.
               end if
            end if
         end do
         call bdg_rs_build_nambu_blocks(nb, norb, ee_c, hall_c, iz, nmax, mu, delta_type, d_site, ee_nambu, hall_nambu)
         call bdg_rs_gpu_set_hamiltonian(gpu_ctx, nmax, ee_nambu, hall_nambu, nn, iz, gpu_ready)
         if (.not. gpu_ready) call g_logger%warning('bdg(chebyshev): GPU Hamiltonian upload failed; CPU fallback for this pass', &
                                                    __FILE__, __LINE__)
      end subroutine gpu_upload

      subroutine compute_site_moments(site_i, d_site, mu_out)
         integer, intent(in) :: site_i
         complex(rp), intent(in) :: d_site(:, :)
         complex(rp), intent(out) :: mu_out(:, :, :)
         real(rp) :: max_mu
         logical :: gpu_ok

         gpu_ok = .false.
         if (gpu_ready) then
            call bdg_rs_gpu_cheb_moments(gpu_ctx, kk, nb, site_i, n_mom, a, mu_out, gpu_ok)
            if (.not. gpu_ok) call g_logger%warning('bdg(chebyshev): GPU moments failed at site '//int2str(site_i)// &
                                                    '; CPU fallback', __FILE__, __LINE__)
         end if
         if (.not. gpu_ok) then
            call bdg_rs_cheb_site_moments(site_i, nb, norb, ee_c, hall_c, nn, iz, kk, nmax, mu, d_site, a, n_mom, mu_out)
         end if
         max_mu = maxval(abs(mu_out))
         if (.not. (max_mu <= 2.5_rp)) call g_logger%fatal( &
            'bdg(chebyshev): Chebyshev moment overflow (max|mu| = '//real2str(max_mu, '(ES10.2)')// &
            ' at scale a = '//real2str(a, '(F10.5)')//' Ry); spectrum exceeds [-a, a] — increase cheb_scale', &
            __FILE__, __LINE__)
      end subroutine compute_site_moments
   end subroutine bdg_rs_cheb_iterate

end module bdg_chebyshev_mod
