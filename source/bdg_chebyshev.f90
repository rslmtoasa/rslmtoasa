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
   use math_mod, only: pi, jackson_kernel, lorentz_kernel
   use mpi_mod, only: rank, numprocs, ierr, g_parallel_context
   use bdg_mod, only: bdg_gap, anderson_step, bdg_converged, bdg_assemble, bdg_to_cubic, bdg_write_state_header, &
                      bdg_write_state_row
   use reciprocal_mod, only: fermi_dirac_occupation
   use rsrec_cuda_plugin_mod, only: rsrec_cuda_backend
   use logger_mod, only: g_logger
   use string_mod, only: int2str, real2str
#ifdef USE_MPI
   use mpi
#endif
   implicit none
   private

   public :: bdg_cheb_kernel
   public :: bdg_cheb_fermi_coeffs
   public :: bdg_cheb_moment_coeffs
   public :: bdg_rs_to_cubic_blocks
   public :: bdg_rs_gershgorin_scale
   public :: bdg_rs_cheb_site_moments
   public :: bdg_rs_cheb_reconstruct
   public :: bdg_rs_cheb_scf_moments
   public :: bdg_rs_cheb_iterate
   public :: bdg_rs_build_nambu_blocks
   public :: bdg_cheb_required_moments
   public :: bdg_rs_gpu_delta_ok

   !> Target size of the first neglected Fermi-function Chebyshev coefficient, which decays as exp(-pi*kT*m/a).
   real(rp), parameter :: cheb_fermi_eps = 1.0e-6_rp

contains

   !> @brief Moments needed for the Fermi function: even ceiling of a*ln(1/cheb_fermi_eps)/(pi*kT), at least 4.
   !> @details The argument is capped at 1e9 to keep the integer finite; no cluster supports that many hops.
   pure function bdg_cheb_required_moments(a, kT) result(m)
      real(rp), intent(in) :: a, kT
      integer :: m

      m = max(4, 2*ceiling(0.5_rp*min(a*log(1.0_rp/cheb_fermi_eps)/(pi*kT), 1.0e9_rp)))
   end function bdg_cheb_required_moments

   !> @brief True when the GPU blocks hold the same Delta as map_delta_to_cluster: beyond nmax the GPU has one on-site
   !>        block per type, built from the first recursion site of that type, so every recursion site beyond nmax
   !>        must be the first recursion site of its type.
   pure logical function bdg_rs_gpu_delta_ok(irec, iz, nmax, ntype) result(ok)
      integer, intent(in) :: irec(:), iz(:), nmax, ntype
      integer :: first_rec(ntype), i, t

      ok = .true.
      first_rec = 0
      do i = 1, size(irec)
         t = iz(irec(i))
         if (t < 1 .or. t > ntype) cycle
         if (first_rec(t) == 0) first_rec(t) = i
         if (irec(i) > nmax .and. first_rec(t) /= i) ok = .false.
      end do
   end function bdg_rs_gpu_delta_ok

   !> @brief Hops from site_i to the nearest cluster site with a missing neighbour (nn(s, j) = 0); huge(1) if none.
   function edge_hops(site_i, nn, kk) result(d)
      integer, intent(in) :: site_i, kk
      integer, intent(in) :: nn(:, :)
      integer :: d
      integer :: dist(kk), queue(kk), head, tail, s, j, ineigh

      dist = -1
      dist(site_i) = 0
      queue(1) = site_i
      head = 1
      tail = 1
      d = huge(1)
      do while (head <= tail)
         s = queue(head)
         head = head + 1
         do ineigh = 2, nn(s, 1)
            j = nn(s, ineigh)
            if (j <= 0) then
               d = dist(s)
               return
            end if
            if (dist(j) < 0) then
               dist(j) = dist(s) + 1
               tail = tail + 1
               queue(tail) = j
            end if
         end do
      end do
   end function edge_hops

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
         fval(j) = fermi_dirac_occupation(a*cos(theta(j)), 0.0_rp, kT)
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

   !> @brief Damped Chebyshev coefficients of f_T(a*x), (a*x+mu)*f_T(a*x), and (a*x+mu)^2*f_T(a*x) on [-1, 1].
   subroutine bdg_cheb_moment_coeffs(a, mu, kT, n_mom, kernel_name, c0, c1, c2)
      real(rp), intent(in) :: a, mu, kT
      integer, intent(in) :: n_mom
      character(len=*), intent(in) :: kernel_name
      real(rp), intent(out) :: c0(n_mom), c1(n_mom), c2(n_mom)
      real(rp), allocatable :: g(:), theta(:), f0(:), f1(:), f2(:)
      integer :: nq, j, m
      real(rp) :: inv_nq, e_abs, fv, s0, s1, s2, cm, fac

      if (a <= 0.0_rp) call g_logger%fatal('[bdg_chebyshev.bdg_cheb_moment_coeffs]: a must be > 0', __FILE__, __LINE__)
      if (n_mom < 2) call g_logger%fatal('[bdg_chebyshev.bdg_cheb_moment_coeffs]: n_mom must be >= 2', __FILE__, __LINE__)

      allocate (g(n_mom))
      call bdg_cheb_kernel(n_mom, kernel_name, g)

      nq = max(4*n_mom, 4096)
      allocate (theta(nq), f0(nq), f1(nq), f2(nq))
      inv_nq = 1.0_rp/real(nq, rp)
      do j = 1, nq
         theta(j) = pi*(real(j, rp) - 0.5_rp)*inv_nq
         e_abs = a*cos(theta(j)) + mu
         fv = fermi_dirac_occupation(a*cos(theta(j)), 0.0_rp, kT)
         f0(j) = fv
         f1(j) = e_abs*fv
         f2(j) = e_abs*e_abs*fv
      end do

      c0 = 0.0_rp
      c1 = 0.0_rp
      c2 = 0.0_rp
      !$omp parallel do default(shared) private(m, j, s0, s1, s2, cm, fac)
      do m = 0, n_mom - 1
         s0 = 0.0_rp
         s1 = 0.0_rp
         s2 = 0.0_rp
         if (m == 0) then
            do j = 1, nq
               s0 = s0 + f0(j)
               s1 = s1 + f1(j)
               s2 = s2 + f2(j)
            end do
            fac = inv_nq*g(1)
         else
            do j = 1, nq
               cm = cos(real(m, rp)*theta(j))
               s0 = s0 + f0(j)*cm
               s1 = s1 + f1(j)*cm
               s2 = s2 + f2(j)*cm
            end do
            fac = 2.0_rp*inv_nq*g(m + 1)
         end if
         c0(m + 1) = s0*fac
         c1(m + 1) = s1*fac
         c2(m + 1) = s2*fac
      end do
      !$omp end parallel do
   end subroutine bdg_cheb_moment_coeffs

   !> @brief Shifted Fermi-Dirac Chebyshev coefficients of f_T(a*x - dmu) on [-1, 1] (for Delta = 0 mu solve).
   subroutine cheb_fermi_shifted_coeffs(a, dmu, kT, n_mom, kernel_name, coeffs)
      real(rp), intent(in) :: a, dmu, kT
      integer, intent(in) :: n_mom
      character(len=*), intent(in) :: kernel_name
      real(rp), intent(out) :: coeffs(n_mom)
      real(rp), allocatable :: g(:), theta(:), fval(:)
      integer :: nq, j, m
      real(rp) :: inv_nq, s, fac

      allocate (g(n_mom))
      call bdg_cheb_kernel(n_mom, kernel_name, g)
      nq = max(4*n_mom, 4096)
      allocate (theta(nq), fval(nq))
      inv_nq = 1.0_rp/real(nq, rp)
      do j = 1, nq
         theta(j) = pi*(real(j, rp) - 0.5_rp)*inv_nq
         fval(j) = fermi_dirac_occupation(a*cos(theta(j)), dmu, kT)
      end do
      !$omp parallel do default(shared) private(m, j, s, fac)
      do m = 0, n_mom - 1
         s = 0.0_rp
         if (m == 0) then
            do j = 1, nq
               s = s + fval(j)
            end do
            fac = inv_nq*g(1)
         else
            do j = 1, nq
               s = s + fval(j)*cos(real(m, rp)*theta(j))
            end do
            fac = 2.0_rp*inv_nq*g(m + 1)
         end if
         coeffs(m + 1) = s*fac
      end do
      !$omp end parallel do
   end subroutine cheb_fermi_shifted_coeffs

   !> @brief Damped Chebyshev coefficients of -df_T/dE = f_T(1 - f_T)/kT (even in x) for thermal dN/dmu.
   subroutine cheb_dfermi_coeffs(a, kT, n_mom, kernel_name, dcoeffs)
      real(rp), intent(in) :: a, kT
      integer, intent(in) :: n_mom
      character(len=*), intent(in) :: kernel_name
      real(rp), intent(out) :: dcoeffs(n_mom)
      real(rp), allocatable :: g(:), theta(:), dfval(:)
      integer :: nq, j, m
      real(rp) :: inv_nq, fv, s, fac

      allocate (g(n_mom))
      call bdg_cheb_kernel(n_mom, kernel_name, g)
      nq = max(4*n_mom, 4096)
      allocate (theta(nq), dfval(nq))
      inv_nq = 1.0_rp/real(nq, rp)
      do j = 1, nq
         theta(j) = pi*(real(j, rp) - 0.5_rp)*inv_nq
         fv = fermi_dirac_occupation(a*cos(theta(j)), 0.0_rp, kT)
         dfval(j) = fv*(1.0_rp - fv)/kT
      end do
      dcoeffs = 0.0_rp
      !$omp parallel do default(shared) private(m, j, s, fac)
      do m = 0, n_mom - 1, 2
         s = 0.0_rp
         if (m == 0) then
            do j = 1, nq
               s = s + dfval(j)
            end do
            fac = inv_nq*g(1)
         else
            do j = 1, nq
               s = s + dfval(j)*cos(real(m, rp)*theta(j))
            end do
            fac = 2.0_rp*inv_nq*g(m + 1)
         end if
         dcoeffs(m + 1) = s*fac
      end do
      !$omp end parallel do
   end subroutine cheb_dfermi_coeffs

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
            call bdg_to_cubic(ee_c(:, :, ineigh, it))
         end do
      end do

      if (nmax > 0 .and. size(hall, 4) >= nmax) then
         allocate (hall_c(size(hall, 1), size(hall, 2), size(hall, 3), nmax))
         hall_c = hall(:, :, :, 1:nmax)
         do isite = 1, nmax
            if (has_lsham) hall_c(:, :, 1, isite) = hall_c(:, :, 1, isite) + lsham(:, :, iz(isite))
            do ineigh = 1, size(hall_c, 3)
               call bdg_to_cubic(hall_c(:, :, ineigh, isite))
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

   !> @brief Extract normal-channel ASA band moments (q0, cg, q2), spinor moment, and eband from site Chebyshev moments.
   !> @details Reuses mu_mom already computed by bdg_rs_cheb_site_moments with zero additional SpMVs.
   subroutine bdg_rs_cheb_scf_moments(mu_mom, c0, c1, c2, mu, norb_in, q0_i, cg_i, q2_i, spin_mom_i, eband_i)
      complex(rp), intent(in) :: mu_mom(:, :, :)
      real(rp), intent(in) :: c0(:), c1(:), c2(:), mu
      integer, intent(in) :: norb_in
      real(rp), intent(out) :: q0_i(:, :), cg_i(:, :), q2_i(:, :), spin_mom_i(3), eband_i
      integer :: n_mom, nl, L, ll, m, p_up, p_dn
      real(rp) :: q1_i(size(q0_i, 1), 2), m2_i(size(q0_i, 1), 2)
      real(rp) :: d0_u, d1_u, d2_u, d0_d, d1_d, d2_d, r_u, r_d
      complex(rp) :: p_du

      n_mom = size(mu_mom, 3)
      nl = size(q0_i, 1)
      q0_i = 0.0_rp
      q1_i = 0.0_rp
      m2_i = 0.0_rp
      spin_mom_i = 0.0_rp

      do L = 1, norb_in
         ll = int(sqrt(real(L - 1, rp))) + 1
         p_up = L
         p_dn = norb_in + L
         d0_u = 0.0_rp
         d1_u = 0.0_rp
         d2_u = 0.0_rp
         d0_d = 0.0_rp
         d1_d = 0.0_rp
         d2_d = 0.0_rp
         p_du = (0.0_rp, 0.0_rp)
         do m = 1, n_mom
            r_u = real(mu_mom(p_up, p_up, m), rp)
            r_d = real(mu_mom(p_dn, p_dn, m), rp)
            d0_u = d0_u + c0(m)*r_u
            d1_u = d1_u + c1(m)*r_u
            d2_u = d2_u + c2(m)*r_u
            d0_d = d0_d + c0(m)*r_d
            d1_d = d1_d + c1(m)*r_d
            d2_d = d2_d + c2(m)*r_d
            if (c0(m) /= 0.0_rp) p_du = p_du + c0(m)*mu_mom(p_dn, p_up, m)
         end do
         q0_i(ll, 1) = q0_i(ll, 1) + d0_u
         q1_i(ll, 1) = q1_i(ll, 1) + d1_u
         m2_i(ll, 1) = m2_i(ll, 1) + d2_u
         q0_i(ll, 2) = q0_i(ll, 2) + d0_d
         q1_i(ll, 2) = q1_i(ll, 2) + d1_d
         m2_i(ll, 2) = m2_i(ll, 2) + d2_d
         spin_mom_i(1) = spin_mom_i(1) + 2.0_rp*real(p_du, rp)
         spin_mom_i(2) = spin_mom_i(2) + 2.0_rp*aimag(p_du)
         spin_mom_i(3) = spin_mom_i(3) + (d0_u - d0_d)
      end do

      eband_i = sum(q1_i)
      cg_i = mu
      q2_i = 0.0_rp
      do ll = 1, nl
         if (q0_i(ll, 1) > 1.0e-12_rp) then
            cg_i(ll, 1) = q1_i(ll, 1)/q0_i(ll, 1)
            q2_i(ll, 1) = max(0.0_rp, m2_i(ll, 1) - q0_i(ll, 1)*cg_i(ll, 1)**2)
         end if
         if (q0_i(ll, 2) > 1.0e-12_rp) then
            cg_i(ll, 2) = q1_i(ll, 2)/q0_i(ll, 2)
            q2_i(ll, 2) = max(0.0_rp, m2_i(ll, 2) - q0_i(ll, 2)*cg_i(ll, 2)**2)
         end if
      end do
   end subroutine bdg_rs_cheb_scf_moments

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

   !> @brief Explicit (2 nb x 2 nb) Nambu real-space blocks for the GPU path: on-site blocks from bdg_assemble
   !>        (per type from delta_type; per site s <= nmax from delta_local), hopping blocks diag(h, -h^*).
   subroutine bdg_rs_build_nambu_blocks(nb_in, norb_in, ee_c, hall_c, nmax, mu, delta_type, delta_local, &
                                        ee_nambu, hall_nambu)
      integer, intent(in) :: nb_in, norb_in, nmax
      complex(rp), intent(in) :: ee_c(:, :, :, :), hall_c(:, :, :, :)
      real(rp), intent(in) :: mu
      complex(rp), intent(in) :: delta_type(:, :), delta_local(:, :)
      complex(rp), allocatable, intent(out) :: ee_nambu(:, :, :, :), hall_nambu(:, :, :, :)

      call blocks(ee_c, delta_type, ee_nambu)
      if (nmax > 0 .and. size(hall_c, 4) >= nmax) then
         call blocks(hall_c(:, :, :, 1:nmax), delta_local, hall_nambu)
      else
         allocate (hall_nambu(2*nb_in, 2*nb_in, 1, 0))
      end if

   contains

      subroutine blocks(h, d, h_nambu)
         complex(rp), intent(in) :: h(:, :, :, :), d(:, :)
         complex(rp), allocatable, intent(out) :: h_nambu(:, :, :, :)
         integer :: it, ineigh, L, site_of(nb_in), orb_of(nb_in), spin_of(nb_in)

         do L = 1, nb_in
            site_of(L) = 1
            orb_of(L) = mod(L - 1, norb_in) + 1
            spin_of(L) = merge(1, 2, L <= norb_in)
         end do
         allocate (h_nambu(2*nb_in, 2*nb_in, size(h, 3), size(h, 4)))
         h_nambu = (0.0_rp, 0.0_rp)
         do it = 1, size(h, 4)
            call bdg_assemble(h(:, :, 1, it), h(:, :, 1, it), mu, d(:, it:it), site_of, orb_of, spin_of, &
                              h_nambu(:, :, 1, it))
            do ineigh = 2, size(h, 3)
               h_nambu(1:nb_in, 1:nb_in, ineigh, it) = h(:, :, ineigh, it)
               h_nambu(nb_in + 1:, nb_in + 1:, ineigh, it) = -conjg(h(:, :, ineigh, it))
            end do
         end do
      end subroutine blocks
   end subroutine bdg_rs_build_nambu_blocks

   !> @brief Self-consistent real-space Chebyshev BdG driver with MPI parallelization over nrec sites.
   subroutine bdg_rs_cheb_iterate(ee_c, hall_c, nn, iz, irec, kk, nmax, ntype, mu, kT, kmat, type_of, &
                                  mix, tol, tol_rel, anderson_m, max_iter, n_mom_in, kernel_name, scale_in, &
                                  delta, chi, nel, n_normal, niter, dmax, dos_energies, dos, converged, use_gpu, &
                                  adjust_mu, n_target, mu_out, q0_out, cg_out, q2_out, spin_mom_out, eband_out, &
                                  compute_dos, write_state)
      complex(rp), intent(in) :: ee_c(:, :, :, :), hall_c(:, :, :, :)
      integer, intent(in) :: nn(:, :), iz(:), irec(:), kk, nmax, ntype, type_of(:)
      real(rp), intent(in) :: mu, kT, kmat(:, :, :), mix, tol, tol_rel, scale_in
      integer, intent(in) :: anderson_m, max_iter, n_mom_in
      character(len=*), intent(in) :: kernel_name
      complex(rp), intent(inout) :: delta(:, :)
      complex(rp), intent(out) :: chi(:, :)
      real(rp), intent(out) :: nel(2), n_normal, dmax
      integer, intent(out) :: niter
      real(rp), intent(in) :: dos_energies(:)
      real(rp), intent(out) :: dos(:, :)
      logical, intent(out) :: converged
      logical, intent(in), optional :: use_gpu, adjust_mu, compute_dos, write_state
      real(rp), intent(in), optional :: n_target
      real(rp), intent(out), optional :: mu_out, q0_out(:, :, :), cg_out(:, :, :), q2_out(:, :, :)
      real(rp), intent(out), optional :: spin_mom_out(:, :), eband_out
      integer :: nrec, first, last, cnt, i, iter, nv, n_hist, m_eff, t, n_mom, m_req, hops, ios, L, m, ipass
      real(rp) :: a, nel_i(2), dnorm, gb_mom, mu_curr, n_tgt, dn_dmu, dn, slope, dmu_step
      real(rp) :: mu_prev, nel_prev, eband_i, eband_loc, mu_tol, dmu_solve
      complex(rp), allocatable :: delta_site(:, :), delta_new(:, :), mu_mom(:, :, :)
      complex(rp), allocatable :: delta_type(:, :), ee_nambu(:, :, :, :), hall_nambu(:, :, :, :)
      real(rp), allocatable :: coeffs(:), dcoeffs(:), c0(:), c1(:), c2(:), tr_ee(:)
      real(rp), allocatable :: x_cur(:), f_cur(:), x_nxt(:), hist_x(:, :), hist_f(:, :), dos_i(:)
      logical :: on_gpu, do_adjust_mu, do_dos, do_state, want_moments, have_prev_mu, zero_coupling
      character(len=:), allocatable :: hops_str
      type(rsrec_cuda_backend) :: gpu
      complex(rp), allocatable :: psi0(:, :, :)

      if (.not. (kT > 0.0_rp)) call g_logger%fatal("bdg(chebyshev): needs &reciprocal temperature > 0 "// &
         "(the moment count grows as a/kT; dos_method = 'blochl' sets the temperature to 0)", __FILE__, __LINE__)
      nrec = size(irec)
      call g_parallel_context%split_range(nrec, first, last, cnt)
      allocate (delta_site(norb, kk), delta_new(norb, nrec))
      allocate (dos_i(size(dos_energies)), delta_type(norb, ntype))

      on_gpu = .false.
      if (present(use_gpu)) on_gpu = use_gpu
      do_adjust_mu = .false.
      if (present(adjust_mu)) do_adjust_mu = adjust_mu
      do_dos = .true.
      if (present(compute_dos)) do_dos = compute_dos
      do_state = .true.
      if (present(write_state)) do_state = write_state
      want_moments = present(q0_out) .and. present(cg_out) .and. present(q2_out) .and. &
                     present(spin_mom_out) .and. present(eband_out)
      mu_curr = mu
      zero_coupling = all(kmat == 0.0_rp)

      ! GPU: the shared rsrec backend (device policy and failures as for every gpu_plugin route), always fp64.
      if (on_gpu) then
         if (.not. bdg_rs_gpu_delta_ok(irec, iz, nmax, ntype)) call g_logger%fatal('bdg(chebyshev): the GPU path '// &
            'has one on-site Delta per type beyond nmax = '//int2str(nmax)//', but several recursion sites of one '// &
            'type lie beyond it; raise nmax to cover the recursion sites or run without gpu_plugin', __FILE__, __LINE__)
         call gpu%ensure_context(kk, 2*nb, size(ee_c, 3), ntype, nmax)
         call gpu%set_precision(1)
         allocate (psi0(2*nb, 2*nb, kk))
         psi0 = (0.0_rp, 0.0_rp)
         if (rank == 0) call g_logger%info('bdg(chebyshev): rsrec CUDA plugin active', __FILE__, __LINE__)
      end if

      if (scale_in > 0.0_rp) then
         a = scale_in
      else
         a = bdg_rs_lanczos_scale(irec(1), nb, ee_c, hall_c, nn, iz, kk, nmax, mu_curr, delta)
         if (do_adjust_mu) a = a + 0.15_rp
      end if
      m_req = bdg_cheb_required_moments(a, kT)
      n_mom = n_mom_in
      if (n_mom == 0) n_mom = m_req
      if (n_mom < m_req) call g_logger%fatal('bdg(chebyshev): cheb_moments = '//int2str(n_mom)// &
         ' is below M_req = '//int2str(m_req)//' = even ceiling of a*ln(1/eps)/(pi*kT) with a = '// &
         real2str(a, '(ES12.5)')//' Ry, kT = '//real2str(kT, '(ES12.5)')//' Ry, eps = '// &
         real2str(cheb_fermi_eps, '(ES8.1)')//'; set cheb_moments = 0 or >= M_req', __FILE__, __LINE__)
      hops = huge(1)
      do i = 1, nrec
         hops = min(hops, edge_hops(irec(i), nn, kk))
      end do
      if (n_mom/2 > hops) call g_logger%fatal('bdg(chebyshev): '//int2str(n_mom)//' moments need '// &
         int2str(n_mom/2)//' hops from the recursion sites; the cluster supports '//int2str(hops)// &
         ' before its truncated edge; increase rc or the temperature', __FILE__, __LINE__)
      gb_mom = 16.0_rp*real(2*nb, rp)**2*real(n_mom, rp)/1.0e9_rp
      allocate (mu_mom(2*nb, 2*nb, n_mom), coeffs(n_mom), stat=ios)
      if (ios /= 0) call g_logger%fatal('bdg(chebyshev): cannot allocate '//int2str(n_mom)//' moments ('// &
         real2str(gb_mom, '(ES10.3)')//' GB per rank); raise the temperature', __FILE__, __LINE__)
      call bdg_cheb_fermi_coeffs(a, kT, n_mom, kernel_name, coeffs)
      if (do_adjust_mu) then
         allocate (dcoeffs(n_mom), tr_ee(n_mom))
         call cheb_dfermi_coeffs(a, kT, n_mom, kernel_name, dcoeffs)
      end if
      hops_str = 'none (periodic)'
      if (hops < huge(1)) hops_str = int2str(hops)
      if (rank == 0 .and. do_state) call g_logger%info('bdg(chebyshev): n_mom='//int2str(n_mom)// &
         ' (M_req='//int2str(m_req)//') kernel='//trim(kernel_name)//' scale='//real2str(a, '(F10.5)')// &
         ' Ry, cluster edge hops='//hops_str//', moments '//real2str(gb_mom, '(ES10.3)')//' GB per rank', &
         __FILE__, __LINE__)

      n_normal = 0.0_rp
      niter = 0
      dmax = 0.0_rp
      converged = .false.
      mu_tol = max(1.0e-7_rp, 10.0_rp*tol)

      if (present(n_target)) then
         n_tgt = n_target
         n_normal = n_target
      else
         n_tgt = 0.0_rp
      end if

      if (max_iter > 0 .and. .not. zero_coupling) then
         if (.not. present(n_target)) then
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
            n_tgt = n_normal
            if (rank == 0) call g_logger%info('bdg: N_normal = '//real2str(n_normal, '(F16.10)')//' electrons', __FILE__, __LINE__)
         end if

         nv = 2*size(delta)
         m_eff = max(0, anderson_m)
         allocate (x_cur(nv), f_cur(nv), x_nxt(nv))
         if (m_eff > 0) allocate (hist_x(nv, m_eff), hist_f(nv, m_eff))
         n_hist = 0
         have_prev_mu = .false.
         mu_prev = mu_curr
         nel_prev = n_tgt

         do iter = 1, max_iter
            call map_delta_to_cluster(delta, irec, iz, kk, ntype, delta_site)
            call gpu_upload(delta_site)
            chi = (0.0_rp, 0.0_rp)
            nel = 0.0_rp
            dn_dmu = 0.0_rp
            do i = first, last
               call compute_site_moments(irec(i), delta_site, mu_mom)
               call bdg_rs_cheb_reconstruct(mu_mom, coeffs, a, kernel_name, norb, chi(:, i), nel_i)
               nel = nel + nel_i
               if (do_adjust_mu) then
                  do m = 1, n_mom
                     if (dcoeffs(m) == 0.0_rp) cycle
                     do L = 1, nb
                        dn_dmu = dn_dmu + dcoeffs(m)*real(mu_mom(L, L, m), rp)
                     end do
                  end do
               end if
            end do
#ifdef USE_MPI
            if (numprocs > 1) then
               call MPI_ALLREDUCE(MPI_IN_PLACE, chi, size(chi), MPI_DOUBLE_COMPLEX, MPI_SUM, MPI_COMM_WORLD, ierr)
               call MPI_ALLREDUCE(MPI_IN_PLACE, nel, 2, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
               if (do_adjust_mu) call MPI_ALLREDUCE(MPI_IN_PLACE, dn_dmu, 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
            end if
#endif
            call bdg_gap(kmat, type_of, chi, delta_new)
            dmax = maxval(abs(delta_new - delta))
            dnorm = maxval(abs(delta_new))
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
            if (do_state) call bdg_write_state_row(iter, dmax, sum(nel) - n_normal, delta, chi, type_of, ntype)

            dn = n_tgt - sum(nel)
            converged = bdg_converged(dmax, dnorm, tol, tol_rel) .and. ((.not. do_adjust_mu) .or. abs(dn) <= mu_tol)
            if (converged) exit

            if (do_adjust_mu .and. abs(dn) > 1.0e-12_rp) then
               slope = max(dn_dmu, 10.0_rp*real(nrec, rp))
               if (have_prev_mu .and. abs(mu_curr - mu_prev) > 1.0e-12_rp) then
                  if ((sum(nel) - nel_prev)/(mu_curr - mu_prev) > 0.5_rp*real(nrec, rp)) then
                     slope = min(200.0_rp*real(nrec, rp), (sum(nel) - nel_prev)/(mu_curr - mu_prev))
                  end if
               end if
               dmu_step = max(-0.02_rp*a, min(0.02_rp*a, dn/slope))
               mu_prev = mu_curr
               nel_prev = sum(nel)
               have_prev_mu = .true.
               mu_curr = mu_curr + dmu_step
            end if
         end do
      else
         if (zero_coupling) delta = (0.0_rp, 0.0_rp)
         if (do_state) call bdg_write_state_header(ntype)
         if (do_adjust_mu .and. present(n_target)) then
            ! Delta = 0 exact chemical-potential solve via shifted Fermi coefficients on tr_ee(m) (zero extra SpMVs)
            delta_site = (0.0_rp, 0.0_rp)
            do ipass = 1, 2
               call gpu_upload(delta_site)
               tr_ee = 0.0_rp
               do i = first, last
                  call compute_site_moments(irec(i), delta_site, mu_mom)
                  do m = 1, n_mom
                     do L = 1, nb
                        tr_ee(m) = tr_ee(m) + real(mu_mom(L, L, m), rp)
                     end do
                  end do
               end do
#ifdef USE_MPI
               if (numprocs > 1) call MPI_ALLREDUCE(MPI_IN_PLACE, tr_ee, n_mom, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
#endif
               call solve_dmu_from_trace(tr_ee, a, kT, n_mom, kernel_name, n_tgt, dmu_solve)
               mu_curr = mu_curr + dmu_solve
               if (abs(dmu_solve) <= 0.03_rp*a) exit
            end do
         end if
         converged = .true.
      end if

      ! Final pass at converged/given (delta, mu_curr): populate chi, nel, optional LDOS, and optional ASA SCF moments
      call map_delta_to_cluster(delta, irec, iz, kk, ntype, delta_site)
      call gpu_upload(delta_site)
      if (want_moments) then
         allocate (c0(n_mom), c1(n_mom), c2(n_mom))
         call bdg_cheb_moment_coeffs(a, mu_curr, kT, n_mom, kernel_name, c0, c1, c2)
         q0_out = 0.0_rp
         cg_out = 0.0_rp
         q2_out = 0.0_rp
         spin_mom_out = 0.0_rp
         eband_loc = 0.0_rp
      end if
      chi = (0.0_rp, 0.0_rp)
      nel = 0.0_rp
      dos = 0.0_rp
      do i = first, last
         call compute_site_moments(irec(i), delta_site, mu_mom)
         if (do_dos) then
            call bdg_rs_cheb_reconstruct(mu_mom, coeffs, a, kernel_name, norb, chi(:, i), nel_i, dos_energies, dos_i)
            dos(:, type_of(i)) = dos(:, type_of(i)) + dos_i
         else
            call bdg_rs_cheb_reconstruct(mu_mom, coeffs, a, kernel_name, norb, chi(:, i), nel_i)
         end if
         nel = nel + nel_i
         if (want_moments) then
            call bdg_rs_cheb_scf_moments(mu_mom, c0, c1, c2, mu_curr, norb, &
                                         q0_out(i, :, :), cg_out(i, :, :), q2_out(i, :, :), spin_mom_out(:, i), eband_i)
            eband_loc = eband_loc + eband_i
         end if
      end do
#ifdef USE_MPI
      if (numprocs > 1) then
         call MPI_ALLREDUCE(MPI_IN_PLACE, chi, size(chi), MPI_DOUBLE_COMPLEX, MPI_SUM, MPI_COMM_WORLD, ierr)
         call MPI_ALLREDUCE(MPI_IN_PLACE, nel, 2, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
         if (do_dos) call MPI_ALLREDUCE(MPI_IN_PLACE, dos, size(dos), MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
         if (want_moments) then
            call MPI_ALLREDUCE(MPI_IN_PLACE, q0_out, size(q0_out), MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
            call MPI_ALLREDUCE(MPI_IN_PLACE, cg_out, size(cg_out), MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
            call MPI_ALLREDUCE(MPI_IN_PLACE, q2_out, size(q2_out), MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
            call MPI_ALLREDUCE(MPI_IN_PLACE, spin_mom_out, size(spin_mom_out), MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
            call MPI_ALLREDUCE(MPI_IN_PLACE, eband_loc, 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
         end if
      end if
#endif
      if (want_moments) eband_out = eband_loc
      if (present(mu_out)) mu_out = mu_curr
      if (max_iter == 0 .and. .not. present(n_target)) then
         n_normal = sum(nel)
         if (rank == 0) call g_logger%info('bdg: N_normal = '//real2str(n_normal, '(F16.10)')//' electrons', __FILE__, __LINE__)
      end if
      if (on_gpu) call gpu%destroy()

   contains

      subroutine solve_dmu_from_trace(tr_in, a_in, kT_in, nm, kname, n_goal, dmu_res)
         real(rp), intent(in) :: tr_in(:), a_in, kT_in, n_goal
         integer, intent(in) :: nm
         character(len=*), intent(in) :: kname
         real(rp), intent(out) :: dmu_res
         real(rp) :: lo, hi, mid, n_lo, n_hi, n_mid, ctmp(nm)
         integer :: it

         lo = -0.5_rp*a_in
         hi = 0.5_rp*a_in
         call cheb_fermi_shifted_coeffs(a_in, lo, kT_in, nm, kname, ctmp)
         n_lo = dot_product(ctmp, tr_in)
         call cheb_fermi_shifted_coeffs(a_in, hi, kT_in, nm, kname, ctmp)
         n_hi = dot_product(ctmp, tr_in)
         if (n_lo > n_goal) then
            dmu_res = lo
            return
         end if
         if (n_hi < n_goal) then
            dmu_res = hi
            return
         end if
         do it = 1, 60
            mid = 0.5_rp*(lo + hi)
            call cheb_fermi_shifted_coeffs(a_in, mid, kT_in, nm, kname, ctmp)
            n_mid = dot_product(ctmp, tr_in)
            if (abs(n_mid - n_goal) <= 1.0e-11_rp .or. abs(hi - lo) <= 1.0e-12_rp) exit
            if (n_mid < n_goal) then
               lo = mid
            else
               hi = mid
            end if
         end do
         dmu_res = 0.5_rp*(lo + hi)
      end subroutine solve_dmu_from_trace

      !> Uploads the Nambu blocks of d_site for one pass over the sites.
      subroutine gpu_upload(d_site)
         complex(rp), intent(in) :: d_site(:, :)
         logical :: seen(ntype)
         integer :: ir

         if (.not. on_gpu) return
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
         call bdg_rs_build_nambu_blocks(nb, norb, ee_c, hall_c, nmax, mu_curr, delta_type, d_site, ee_nambu, hall_nambu)
         if (nmax > 0) then
            call gpu%set_hamiltonian(ee_nambu, hall=hall_nambu, nn=nn, iz=iz, nmax=nmax)
         else
            call gpu%set_hamiltonian(ee_nambu, nn=nn, iz=iz, nmax=nmax)
         end if
      end subroutine gpu_upload

      subroutine compute_site_moments(site_i, d_site, mu_out_loc)
         integer, intent(in) :: site_i
         complex(rp), intent(in) :: d_site(:, :)
         complex(rp), intent(out) :: mu_out_loc(:, :, :)
         real(rp) :: max_mu
         integer :: p

         if (on_gpu) then
            do p = 1, 2*nb
               psi0(p, p, site_i) = (1.0_rp, 0.0_rp)
            end do
            call gpu%chebyshev_moments(psi0, (n_mom - 2)/2, a, 0.0_rp, mu_out_loc)
            psi0(:, :, site_i) = (0.0_rp, 0.0_rp)
         else
            call bdg_rs_cheb_site_moments(site_i, nb, norb, ee_c, hall_c, nn, iz, kk, nmax, mu_curr, d_site, a, n_mom, mu_out_loc)
         end if
         max_mu = maxval(abs(mu_out_loc))
         ! |<p|T_m(H/a)|q>| <= 1 when the spectrum lies in [-a, a]; 1e-8 allows fp64 round-off of the recurrence.
         if (.not. (max_mu <= 1.0_rp + 1.0e-8_rp)) call g_logger%fatal( &
            'bdg(chebyshev): Chebyshev moment overflow (max|mu| = '//real2str(max_mu, '(ES10.2)')// &
            ' at scale a = '//real2str(a, '(F10.5)')//' Ry); spectrum exceeds [-a, a] — increase cheb_scale', &
            __FILE__, __LINE__)
      end subroutine compute_site_moments
   end subroutine bdg_rs_cheb_iterate

end module bdg_chebyshev_mod
