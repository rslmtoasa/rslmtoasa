!------------------------------------------------------------------------------
! RS-LMTO-ASA -- unit test
!> @brief BdG kernels (bdg_assemble, bdg_accumulate, bdg_gap, bdg_iterate) on the developer oracles O1-O4.
!> @details Argument after the case name: oracle directory. Model Hamiltonians are diagonal in the index
!>          L + (sigma-1)*norb, built from band arrays eps(nk, nmat) on the mesh k_n = (n-1/2)/nk (w = 1/nk).
!>          Tolerances come from <dir>/tolerances.nml. Real parts are compared signed, relative error |x-ref|/|ref|.
!------------------------------------------------------------------------------
module test_bdg_mod
   use precision_mod, only: rp
   use bdg_mod
   use bdg_chebyshev_mod
   use math_mod, only: hermitian_eigensystem
   use reciprocal_mod, only: fermi_dirac_occupation, kB_Ry_per_K
   implicit none

   integer, parameter :: nmax = 4096, max_iter_budget = 3000
   real(rp) :: delta_rel, delta_near_tc_rel, chi_rel, delta_imag_abs, nel_abs, moment_abs, normal_abs, spectrum_abs
   logical :: failed = .false.

   !> Model: H(k_ik) = diag(eps(ik, :)) + h0, H(-k_ik) = diag(eps(nk+1-ik, :)) + h0 (h0 optional, k-independent).
   type, extends(bdg_hamiltonian_source) :: model_source
      real(rp), allocatable :: eps(:, :)
      complex(rp), allocatable :: h0(:, :) !< optional k-independent matrix added to H(k) and H(-k)
   contains
      procedure :: hk => model_hk
   end type model_source

contains

   subroutine model_hk(this, ik, hk, hmk)
      class(model_source), intent(in) :: this
      integer, intent(in) :: ik
      complex(rp), intent(out) :: hk(:, :), hmk(:, :)
      integer :: a

      hk = (0.0_rp, 0.0_rp)
      hmk = (0.0_rp, 0.0_rp)
      do a = 1, size(hk, 1)
         hk(a, a) = this%eps(ik, a)
         hmk(a, a) = this%eps(size(this%eps, 1) + 1 - ik, a)
      end do
      if (allocated(this%h0)) then
         hk = hk + this%h0
         hmk = hmk + this%h0
      end if
   end subroutine model_hk

   subroutine read_tolerances(dir)
      character(len=*), intent(in) :: dir
      integer :: iu
      namelist /bdg_tolerances/ delta_rel, delta_near_tc_rel, chi_rel, delta_imag_abs, nel_abs, moment_abs, normal_abs, &
         spectrum_abs
      open (newunit=iu, file=dir//'/tolerances.nml', status='old', action='read')
      read (iu, nml=bdg_tolerances)
      close (iu)
      write (*, '(a)') 'test | measured | tolerance'
   end subroutine read_tolerances

   subroutine report(name, err, tol)
      character(len=*), intent(in) :: name
      real(rp), intent(in) :: err, tol
      write (*, '(a,a,es10.2,a,es10.2,a)') name, ' | ', err, ' | ', tol, merge('      ', ' FAIL ', err < tol)
      if (.not. (err < tol)) failed = .true.
   end subroutine report

   !> Convergence row: the last iteration's max|delta_new - delta_old| must be below the iteration tolerance.
   subroutine report_conv(name, niter, dmax, tol)
      character(len=*), intent(in) :: name
      integer, intent(in) :: niter
      real(rp), intent(in) :: dmax, tol
      write (*, '(a,a,i0,a,i0)') name, ' niter = ', niter, ' of budget ', max_iter_budget
      call report(name//' dmax', dmax, tol)
   end subroutine report_conv

   real(rp) function rel(x, ref)
      real(rp), intent(in) :: x, ref
      rel = abs(x - ref)/abs(ref)
   end function rel

   subroutine finish()
      if (failed) error stop 1
   end subroutine finish

   !> One site, norb orbitals; runs bdg_iterate on bands eps(nk, 2 norb). delta holds the seed on input.
   subroutine solve(eps, norb, mu, kt, kmat, mix, tol, max_iter, delta, chi, nel, niter, dmax, h0, anderson_m)
      real(rp), intent(in) :: eps(:, :), mu, kt, kmat(:, :), mix, tol
      complex(rp), intent(in), optional :: h0(:, :)
      integer, intent(in) :: norb, max_iter
      integer, intent(in), optional :: anderson_m
      complex(rp), intent(inout) :: delta(:, :)
      complex(rp), intent(out) :: chi(:, :)
      real(rp), intent(out) :: nel(2), dmax
      integer, intent(out) :: niter
      type(model_source) :: src
      integer :: a, site_of(2*norb), orb_of(2*norb), spin_of(2*norb), nk

      nk = size(eps, 1)
      src%eps = eps
      if (present(h0)) src%h0 = h0
      site_of = 1
      do a = 1, 2*norb
         orb_of(a) = mod(a - 1, norb) + 1
         spin_of(a) = merge(1, 2, a <= norb)
      end do
      call bdg_iterate(src, spread(1.0_rp/nk, 1, nk), mu, kt, reshape(kmat, [norb, norb, 1]), [1], site_of, orb_of, &
                       spin_of, mix, tol, max_iter, delta, chi, nel, niter, dmax, anderson_m=anderson_m)
   end subroutine solve

   !> Reads the O1 band e1(nk), mu and g from the o1 file.
   subroutine read_o1_band(dir, e1, mu, g)
      character(len=*), intent(in) :: dir
      real(rp), allocatable, intent(out) :: e1(:)
      real(rp), intent(out) :: mu, g
      character(len=512) :: mesh_rule, basis_rule, band_rule
      integer :: nk, norb, iu
      real(rp) :: t, k(nmax), eps(nmax)
      namelist /o1_inputs/ nk, mu, mesh_rule, basis_rule, norb, t, g, band_rule, k, eps
      open (newunit=iu, file=dir//'/o1_single_band.nml', status='old', action='read')
      read (iu, nml=o1_inputs)
      close (iu)
      e1 = eps(1:nk)
   end subroutine read_o1_band

   !> Catches: overall sign of D, f in place of (1 - f) (dmax row), missing (1 - f), wrong k weights, wrong N formula.
   !> Not caught here: the sign of D(dn,up) alone (D = Delta x 1), which spin-diagonal H hides; see test_bdg_o2x.
   subroutine test_bdg_o1(dir)
      character(len=*), intent(in) :: dir
      character(len=512) :: mesh_rule, basis_rule, band_rule
      integer :: nk, norb, iu, it, niter
      real(rp) :: mu, t, g, k(nmax), eps(nmax), nel(2), dmax, mix(3), tol(3), kt(4)
      real(rp) :: delta_ref(4), chi_ref(3), nel_ref(3), nnor_ref(3)
      real(rp) :: ktc, kt_t0, delta_t0, chi_t0, nel_t0, nel_normal_t0, kt_t05, delta_t05, chi_t05, nel_t05, nel_normal_t05
      real(rp) :: kt_t09, delta_t09, chi_t09, nel_t09, nel_normal_t09, kt_t11, delta_t11, lin_rate_t11
      complex(rp) :: delta(1, 1), chi(1, 1)
      character(len=4), parameter :: lab(3) = ['t0 ', 't05', 't09']
      namelist /o1_inputs/ nk, mu, mesh_rule, basis_rule, norb, t, g, band_rule, k, eps
      namelist /o1_reference/ ktc, kt_t0, delta_t0, chi_t0, nel_t0, nel_normal_t0, kt_t05, delta_t05, chi_t05, nel_t05, &
         nel_normal_t05, kt_t09, delta_t09, chi_t09, nel_t09, nel_normal_t09, kt_t11, delta_t11, lin_rate_t11

      call read_tolerances(dir)
      open (newunit=iu, file=dir//'/o1_single_band.nml', status='old', action='read')
      read (iu, nml=o1_inputs)
      read (iu, nml=o1_reference)
      close (iu)
      kt = [kt_t0, kt_t05, kt_t09, kt_t11]
      delta_ref = [delta_t0, delta_t05, delta_t09, delta_t11]
      chi_ref = [chi_t0, chi_t05, chi_t09]
      nel_ref = [nel_t0, nel_t05, nel_t09]
      nnor_ref = [nel_normal_t0, nel_normal_t05, nel_normal_t09]
      mix = [1.0_rp, 1.0_rp, 4.0_rp]
      tol = [1.0e-15_rp, 1.0e-15_rp, 1.0e-15_rp]
      do it = 1, 3
         delta = 0.003_rp
         call solve(reshape(spread(eps(1:nk), 2, 2), [nk, 2]), 1, mu, kt(it), reshape([g], [1, 1]), mix(it), tol(it), max_iter_budget, &
                    delta, chi, nel, niter, dmax)
         write (*, '(a,a,i0,a,es9.2,a,f4.1)') lab(it), ' niter = ', niter, ' tol = ', tol(it), ' mix = ', mix(it)
         call report_conv('O1 '//trim(lab(it)), niter, dmax, tol(it))
         call report('O1 delta '//trim(lab(it)), rel(real(delta(1, 1), rp), delta_ref(it)), &
                     merge(delta_near_tc_rel, delta_rel, it == 3))
         call report('O1 chi '//trim(lab(it)), rel(real(chi(1, 1), rp), chi_ref(it)), chi_rel)
         call report('O1 sum nel '//trim(lab(it)), abs(sum(nel) - nel_ref(it)), nel_abs)
         call report('O1 |Im delta| '//trim(lab(it)), abs(aimag(delta(1, 1))), delta_imag_abs)
         delta = 0.0_rp
         call solve(reshape(spread(eps(1:nk), 2, 2), [nk, 2]), 1, mu, kt(it), reshape([g], [1, 1]), 1.0_rp, 1.0_rp, 0, &
                    delta, chi, nel, niter, dmax)
         call report('O1 normal nel '//trim(lab(it)), abs(sum(nel) - nnor_ref(it)), nel_abs)
      end do
      delta = 0.003_rp
      call solve(reshape(spread(eps(1:nk), 2, 2), [nk, 2]), 1, mu, kt(4), reshape([g], [1, 1]), 10.0_rp, 1.0e-14_rp, max_iter_budget, &
                 delta, chi, nel, niter, dmax)
      write (*, '(a,i0,a)') 't11 niter = ', niter, ' tol = 1.0e-14 mix = 10.0'
      call report_conv('O1 t11', niter, dmax, 1.0e-14_rp)
      call report('O1 |delta| t11', abs(delta(1, 1)), normal_abs)
      call finish()
   end subroutine test_bdg_o1

   !> Catches: K applied as a diagonal g/3 * I instead of the full matrix (then Delta = 0).
   subroutine test_bdg_o1b(dir)
      character(len=*), intent(in) :: dir
      character(len=512) :: mesh_rule, basis_rule, band_rule
      integer :: nk, norb, iu, niter, l
      real(rp) :: mu, g, kmat(nmax), kt, nel(2), dmax, delta(nmax), chi(nmax)
      real(rp), allocatable :: e1(:)
      complex(rp) :: dl(3, 1), ch(3, 1)
      namelist /o1b_inputs/ nk, mu, mesh_rule, basis_rule, norb, kmat, kt, band_rule
      namelist /o1b_reference/ delta, chi

      call read_tolerances(dir)
      call read_o1_band(dir, e1, mu, g)
      open (newunit=iu, file=dir//'/o1b_uniform_k.nml', status='old', action='read')
      read (iu, nml=o1b_inputs)
      read (iu, nml=o1b_reference)
      close (iu)
      dl(:, 1) = [0.003_rp, 0.004_rp, 0.005_rp]
      call solve(spread(e1, 2, 6), 3, mu, kt, reshape(kmat(1:9), [3, 3]), 1.0_rp, 1.0e-15_rp, max_iter_budget, dl, ch, nel, niter, dmax, anderson_m=5)
      write (*, '(a,i0,a)') 'o1b niter = ', niter, ' tol = 1.0e-15 mix = 1.0 anderson_m = 5'
      call report_conv('O1b', niter, dmax, 1.0e-15_rp)
      do l = 1, 3
         call report('O1b delta L='//char(48 + l), rel(real(dl(l, 1), rp), delta(l)), delta_rel)
         call report('O1b chi L='//char(48 + l), rel(real(ch(l, 1), rp), chi(l)), chi_rel)
         call report('O1b |Im delta| L='//char(48 + l), abs(aimag(dl(l, 1))), delta_imag_abs)
      end do
      call finish()
   end subroutine test_bdg_o1b

   !> Catches: Zeeman field acting as a pair breaker at kT = 0, or dropped from the pair energies, or occupations mixed up.
   subroutine test_bdg_o2(dir)
      character(len=*), intent(in) :: dir
      character(len=512) :: mesh_rule, basis_rule, band_rule
      integer :: nk, norb, iu, niter, ic
      real(rp) :: mu, g, nel(2), dmax, h(2), kt(2), dref(2), cref(2), nu(2), nd(2)
      real(rp) :: kt_a, h_a, delta_a, chi_a, n_up_a, n_dn_a, kt_b, h_b, delta_b, chi_b, n_up_b, n_dn_b
      real(rp), allocatable :: e1(:), eps2(:, :)
      complex(rp) :: delta(1, 1), chi(1, 1)
      character(len=1), parameter :: lab(2) = ['a', 'b']
      namelist /o2_inputs/ nk, mu, mesh_rule, basis_rule, norb, g, band_rule
      namelist /o2_reference/ kt_a, h_a, delta_a, chi_a, n_up_a, n_dn_a, kt_b, h_b, delta_b, chi_b, n_up_b, n_dn_b

      call read_tolerances(dir)
      call read_o1_band(dir, e1, mu, g)
      open (newunit=iu, file=dir//'/o2_zeeman.nml', status='old', action='read')
      read (iu, nml=o2_inputs)
      read (iu, nml=o2_reference)
      close (iu)
      kt = [kt_a, kt_b]
      h = [h_a, h_b]
      dref = [delta_a, delta_b]
      cref = [chi_a, chi_b]
      nu = [n_up_a, n_up_b]
      nd = [n_dn_a, n_dn_b]
      allocate (eps2(nk, 2))
      do ic = 1, 2
         eps2(:, 1) = e1 - h(ic)
         eps2(:, 2) = e1 + h(ic)
         delta = 0.003_rp
         call solve(eps2, 1, mu, kt(ic), reshape([g], [1, 1]), 1.0_rp, 1.0e-15_rp, max_iter_budget, delta, chi, nel, niter, dmax, anderson_m=5)
         write (*, '(a,a,a,i0,a)') 'o2', lab(ic), ' ', niter, ' iterations, tol = 1.0e-15 mix = 1.0 anderson_m = 5'
         call report_conv('O2'//lab(ic), niter, dmax, 1.0e-15_rp)
         call report('O2'//lab(ic)//' delta', rel(real(delta(1, 1), rp), dref(ic)), delta_rel)
         call report('O2'//lab(ic)//' chi', rel(real(chi(1, 1), rp), cref(ic)), chi_rel)
         call report('O2'//lab(ic)//' n_up', abs(nel(1) - nu(ic)), nel_abs)
         call report('O2'//lab(ic)//' n_dn', abs(nel(2) - nd(ic)), nel_abs)
         call report('O2'//lab(ic)//' |Im delta|', abs(aimag(delta(1, 1))), delta_imag_abs)
         if (ic == 1) call report('O2a |n_up - n_dn|', abs(nel(1) - nel(2)), moment_abs)
      end do
      call finish()
   end subroutine test_bdg_o2

   !> O2 with the field along x: H = eps(k) I - h sigma_x. On-site same-orbital pairing is a spin singlet, invariant under a
   !> global spin rotation, so Delta, chi, N_up + N_dn equal the O2 (field along z) references and nel(1) = nel(2).
   !> Catches: the sign of D(dn,up) (D = Delta x 1 instead of Delta x i sigma_y), invisible when H is spin-diagonal.
   subroutine test_bdg_o2x(dir)
      character(len=*), intent(in) :: dir
      character(len=512) :: mesh_rule, basis_rule, band_rule
      integer :: nk, norb, iu, niter, ic
      real(rp) :: mu, g, nel(2), dmax, h(2), kt(2), dref(2), cref(2), nu(2), nd(2)
      real(rp) :: kt_a, h_a, delta_a, chi_a, n_up_a, n_dn_a, kt_b, h_b, delta_b, chi_b, n_up_b, n_dn_b
      real(rp), allocatable :: e1(:), eps2(:, :)
      complex(rp) :: delta(1, 1), chi(1, 1), h0(2, 2)
      character(len=1), parameter :: lab(2) = ['a', 'b']
      namelist /o2_inputs/ nk, mu, mesh_rule, basis_rule, norb, g, band_rule
      namelist /o2_reference/ kt_a, h_a, delta_a, chi_a, n_up_a, n_dn_a, kt_b, h_b, delta_b, chi_b, n_up_b, n_dn_b

      call read_tolerances(dir)
      call read_o1_band(dir, e1, mu, g)
      open (newunit=iu, file=dir//'/o2_zeeman.nml', status='old', action='read')
      read (iu, nml=o2_inputs)
      read (iu, nml=o2_reference)
      close (iu)
      kt = [kt_a, kt_b]
      h = [h_a, h_b]
      dref = [delta_a, delta_b]
      cref = [chi_a, chi_b]
      nu = [n_up_a, n_up_b]
      nd = [n_dn_a, n_dn_b]
      allocate (eps2(nk, 2))
      eps2(:, 1) = e1
      eps2(:, 2) = e1
      do ic = 1, 2
         h0 = (0.0_rp, 0.0_rp)
         h0(1, 2) = -h(ic)
         h0(2, 1) = -h(ic)
         delta = 0.003_rp
         call solve(eps2, 1, mu, kt(ic), reshape([g], [1, 1]), 1.0_rp, 1.0e-15_rp, max_iter_budget, delta, chi, nel, niter, dmax, h0, anderson_m=5)
         write (*, '(a,a,a,i0,a)') 'o2x', lab(ic), ' ', niter, ' iterations, tol = 1.0e-15 mix = 1.0 anderson_m = 5'
         call report_conv('O2x'//lab(ic), niter, dmax, 1.0e-15_rp)
         call report('O2x'//lab(ic)//' delta', rel(real(delta(1, 1), rp), dref(ic)), delta_rel)
         call report('O2x'//lab(ic)//' chi', rel(real(chi(1, 1), rp), cref(ic)), chi_rel)
         call report('O2x'//lab(ic)//' N_up + N_dn', abs(nel(1) + nel(2) - nu(ic) - nd(ic)), nel_abs)
         call report('O2x'//lab(ic)//' nel(1)', abs(nel(1) - 0.5_rp*(nu(ic) + nd(ic))), nel_abs)
         call report('O2x'//lab(ic)//' nel(2)', abs(nel(2) - 0.5_rp*(nu(ic) + nd(ic))), nel_abs)
         call report('O2x'//lab(ic)//' |Im delta|', abs(aimag(delta(1, 1))), delta_imag_abs)
      end do
      call finish()
   end subroutine test_bdg_o2x

   !> Catches: hole block built from -H(k)* instead of -H(-k)* (spectra off by 4e-3 Ry, Delta collapses to 0).
   subroutine test_bdg_o3(dir)
      character(len=*), intent(in) :: dir
      character(len=512) :: mesh_rule, basis_rule, band_rule, spectra_dims, wrong_note
      integer :: nk, norb, iu, niter, j, nidx, ik
      real(rp) :: mu, g, kt, alpha, delta_fixed, spectrum_k_index(16), delta, chi, n_up, n_dn
      real(rp) :: spectra(64), wrong_spectra(64), wrong_delta, nel(2), dmax, ev(4), eps_up(nmax), eps_dn(nmax)
      complex(rp) :: dl(1, 1), ch(1, 1), hk(2, 2), hmk(2, 2), hbdg(4, 4)
      type(model_source) :: src
      namelist /o3_inputs/ nk, mu, mesh_rule, basis_rule, norb, g, kt, alpha, band_rule, eps_up, eps_dn, delta_fixed, &
         spectrum_k_index
      namelist /o3_reference/ delta, chi, n_up, n_dn, spectra, spectra_dims, wrong_spectra, wrong_delta, wrong_note

      call read_tolerances(dir)
      spectrum_k_index = 0.0_rp
      open (newunit=iu, file=dir//'/o3_kodd.nml', status='old', action='read')
      read (iu, nml=o3_inputs)
      read (iu, nml=o3_reference)
      close (iu)
      allocate (src%eps(nk, 2))
      src%eps(:, 1) = eps_up(1:nk)
      src%eps(:, 2) = eps_dn(1:nk)
      dl = 0.003_rp
      call solve(src%eps, 1, mu, kt, reshape([g], [1, 1]), 1.0_rp, 1.0e-15_rp, max_iter_budget, dl, ch, nel, niter, dmax, anderson_m=5)
      write (*, '(a,i0,a)') 'o3 niter = ', niter, ' tol = 1.0e-15 mix = 1.0 anderson_m = 5'
      call report_conv('O3', niter, dmax, 1.0e-15_rp)
      call report('O3 delta', rel(real(dl(1, 1), rp), delta), delta_rel)
      call report('O3 chi', rel(real(ch(1, 1), rp), chi), chi_rel)
      call report('O3 n_up', abs(nel(1) - n_up), nel_abs)
      call report('O3 n_dn', abs(nel(2) - n_dn), nel_abs)
      call report('O3 |Im delta|', abs(aimag(dl(1, 1))), delta_imag_abs)
      nidx = count(spectrum_k_index > 0.5_rp)
      do j = 1, nidx
         ik = nint(spectrum_k_index(j))
         call src%hk(ik, hk, hmk)
         call bdg_assemble(hk, hmk, mu, reshape([cmplx(delta_fixed, 0.0_rp, rp)], [1, 1]), [1, 1], [1, 1], [1, 2], hbdg)
         call hermitian_eigensystem(hbdg, ev)
         call report('O3 spectrum k#'//char(48 + j), maxval(abs(ev - spectra(4*j - 3:4*j))), spectrum_abs)
      end do
      call finish()
   end subroutine test_bdg_o3

   !> Catches: cross-channel coupling dropped (O4a), K transposed (O4b).
   subroutine test_bdg_o4(dir)
      character(len=*), intent(in) :: dir
      character(len=512) :: mesh_rule, basis_rule, band_rule, kmat_note
      integer :: nk, norb, iu, niter, ic, l
      real(rp) :: mu, kt, t_b, c_b, eps_a(nmax), eps_b(nmax), kmat_a(4), kmat_b(4), nel(2), dmax
      real(rp) :: delta_a(2), chi_a(2), delta_b(2), chi_b(2), kmat(4, 2), dref(2, 2), cref(2, 2)
      real(rp), allocatable :: eps4(:, :)
      complex(rp) :: dl(2, 1), ch(2, 1)
      character(len=1), parameter :: lab(2) = ['a', 'b']
      namelist /o4_inputs/ nk, mu, mesh_rule, basis_rule, norb, kt, t_b, c_b, band_rule, eps_a, eps_b, kmat_a, kmat_b, kmat_note
      namelist /o4_reference/ delta_a, chi_a, delta_b, chi_b

      call read_tolerances(dir)
      open (newunit=iu, file=dir//'/o4_two_band.nml', status='old', action='read')
      read (iu, nml=o4_inputs)
      read (iu, nml=o4_reference)
      close (iu)
      kmat(:, 1) = kmat_a
      kmat(:, 2) = kmat_b
      dref(:, 1) = delta_a
      dref(:, 2) = delta_b
      cref(:, 1) = chi_a
      cref(:, 2) = chi_b
      allocate (eps4(nk, 4))
      eps4(:, 1) = eps_a(1:nk)
      eps4(:, 2) = eps_b(1:nk)
      eps4(:, 3:4) = eps4(:, 1:2)
      do ic = 1, 2
         dl(:, 1) = [0.005_rp, 0.001_rp]
         call solve(eps4, 2, mu, kt, reshape(kmat(:, ic), [2, 2]), 1.0_rp, 1.0e-15_rp, max_iter_budget, dl, ch, nel, niter, dmax, anderson_m=5)
         write (*, '(a,a,a,i0,a)') 'o4', lab(ic), ' ', niter, ' iterations, tol = 1.0e-15 mix = 1.0 anderson_m = 5'
         call report_conv('O4'//lab(ic), niter, dmax, 1.0e-15_rp)
         do l = 1, 2
            call report('O4'//lab(ic)//' delta L='//char(48 + l), rel(real(dl(l, 1), rp), dref(l, ic)), delta_rel)
            call report('O4'//lab(ic)//' chi L='//char(48 + l), rel(real(ch(l, 1), rp), cref(l, ic)), chi_rel)
            call report('O4'//lab(ic)//' |Im delta| L='//char(48 + l), abs(aimag(dl(l, 1))), delta_imag_abs)
         end do
      end do
      call finish()
   end subroutine test_bdg_o4

   !> Closed form, independent of the kernel: per spin block the state at +E_k carries |u|^2 = (1 + xi/E)/2 and the state at
   !> -E_k carries (1 - xi/E)/2, xi = eps_k - mu, E = sqrt(xi^2 + Delta^2); two blocks; Gaussian of width sigma.
   !> The tolerance is nel_abs: DOS is a state count per cell (integrates to a number of electrons).
   !> Catches: hole weights |v|^2 in place of |u|^2, missing factor 2 (spin blocks), wrong Gaussian normalization.
   subroutine test_bdg_dos(dir)
      character(len=*), intent(in) :: dir
      integer, parameter :: ne = 50
      integer :: nk, ik, ie
      real(rp) :: mu, g, delta0, wk, xi, ee, emax, sigma, energies(ne), dos(ne, 1), ref(ne), ev(4), x
      real(rp), allocatable :: e1(:)
      complex(rp) :: hk(2, 2), hmk(2, 2), hbdg(4, 4)
      type(model_source) :: src

      call read_tolerances(dir)
      call read_o1_band(dir, e1, mu, g)
      nk = size(e1)
      delta0 = 0.003_rp
      wk = 1.0_rp/nk
      allocate (src%eps(nk, 2))
      src%eps(:, 1) = e1
      src%eps(:, 2) = e1
      emax = sqrt(maxval((e1 - mu)**2) + delta0**2)
      sigma = 0.05_rp*emax
      do ie = 1, ne
         energies(ie) = -1.1_rp*emax + 2.2_rp*emax*(ie - 1)/(ne - 1)
      end do
      dos = 0.0_rp
      ref = 0.0_rp
      do ik = 1, nk
         call src%hk(ik, hk, hmk)
         call bdg_assemble(hk, hmk, mu, reshape([cmplx(delta0, 0.0_rp, rp)], [1, 1]), [1, 1], [1, 1], [1, 2], hbdg)
         call hermitian_eigensystem(hbdg, ev)
         call bdg_dos_accumulate(ev, hbdg, wk, energies, sigma, [1, 1], [1], dos)
         xi = e1(ik) - mu
         ee = sqrt(xi**2 + delta0**2)
         do ie = 1, ne
            x = energies(ie) - ee
            ref(ie) = ref(ie) + 2.0_rp*wk*0.5_rp*(1.0_rp + xi/ee)*exp(-x**2/(2.0_rp*sigma**2))/(sigma*sqrt(2.0_rp*acos(-1.0_rp)))
            x = energies(ie) + ee
            ref(ie) = ref(ie) + 2.0_rp*wk*0.5_rp*(1.0_rp - xi/ee)*exp(-x**2/(2.0_rp*sigma**2))/(sigma*sqrt(2.0_rp*acos(-1.0_rp)))
         end do
      end do
      write (*, '(a,es10.2)') 'max reference DOS (states/Ry) ', maxval(ref)
      call report('dos max abs error', maxval(abs(dos(:, 1) - ref)), nel_abs)
      call finish()
   end subroutine test_bdg_dos

   !> Internal plumbing check, not validation. Catches: wrong L->l map, transposed l/l', missing eV->Ry.
   subroutine test_bdg_kmat()
      integer, parameter :: norb = 9, ntype = 2
      integer, parameter :: l_of(norb) = [0, 1, 1, 1, 2, 2, 2, 2, 2]
      real(rp) :: lambda(3, 3, ntype), kmat(norb, norb, ntype), err, ref
      integer :: i, j, t, l, lp

      do t = 1, ntype
         do lp = 0, 2
            do l = 0, 2
               lambda(l + 1, lp + 1, t) = 10.0_rp*l + lp + 100.0_rp*t
            end do
         end do
      end do
      call bdg_kmat_from_lambda(lambda, kmat)
      err = 0.0_rp
      do t = 1, ntype
         do j = 1, norb
            do i = 1, norb
               ref = (10.0_rp*l_of(i) + l_of(j) + 100.0_rp*t)/13.605703976_rp
               err = max(err, abs(kmat(i, j, t) - ref)/ref)
            end do
         end do
      end do
      write (*, '(a)') 'test | measured | tolerance'
      write (*, '(a,es10.2,a)') 'kmat max relative error | ', err, ' | 1.00E-14'
      if (err > 1.0e-14_rp) error stop 'kmat mismatch'
   end subroutine test_bdg_kmat

   !> Catches: missing spin-down partner returning n+1 out of bounds instead of failing cleanly.
   subroutine test_bdg_partner_missing()
      complex(rp) :: hk(2, 2), hmk(2, 2), delta(1, 1), hbdg(4, 4)

      hk = (0.0_rp, 0.0_rp)
      hmk = (0.0_rp, 0.0_rp)
      delta = (1.0e-3_rp, 0.0_rp)
      call bdg_assemble(hk, hmk, 0.0_rp, delta, [1, 1], [1, 1], [1, 1], hbdg)
   end subroutine test_bdg_partner_missing

   !> Catches: broken Anderson acceleration (slow or wrong fixed point at 0.9 Tc) and false convergence of decaying runs at 1.1 Tc.
   subroutine test_bdg_mix(dir)
      character(len=*), intent(in) :: dir
      character(len=512) :: mesh_rule, basis_rule, band_rule
      integer :: nk, norb, iu, niter, a, site_of(2), orb_of(2), spin_of(2)
      real(rp) :: mu, t, g, k(nmax), eps(nmax), nel(2), dmax
      real(rp) :: ktc, kt_t0, delta_t0, chi_t0, nel_t0, nel_normal_t0, kt_t05, delta_t05, chi_t05, nel_t05, nel_normal_t05
      real(rp) :: kt_t09, delta_t09, chi_t09, nel_t09, nel_normal_t09, kt_t11, delta_t11, lin_rate_t11
      complex(rp) :: delta(1, 1), chi(1, 1)
      type(model_source) :: src
      namelist /o1_inputs/ nk, mu, mesh_rule, basis_rule, norb, t, g, band_rule, k, eps
      namelist /o1_reference/ ktc, kt_t0, delta_t0, chi_t0, nel_t0, nel_normal_t0, kt_t05, delta_t05, chi_t05, nel_t05, &
         nel_normal_t05, kt_t09, delta_t09, chi_t09, nel_t09, nel_normal_t09, kt_t11, delta_t11, lin_rate_t11

      call read_tolerances(dir)
      open (newunit=iu, file=dir//'/o1_single_band.nml', status='old', action='read')
      read (iu, nml=o1_inputs)
      read (iu, nml=o1_reference)
      close (iu)
      allocate (src%eps(nk, 2))
      src%eps(:, 1) = eps(1:nk)
      src%eps(:, 2) = eps(1:nk)
      site_of = 1
      orb_of = 1
      spin_of = [1, 2]

      ! (1) O1 at 0.9 Tc: Anderson (m = 5, mix = 0.5) must reach delta_t09 to 1e-12 in <= 25 iterations.
      delta = (0.003_rp, 0.0_rp)
      call bdg_iterate(src, spread(1.0_rp/nk, 1, nk), mu, kt_t09, reshape([g], [1, 1, 1]), [1], site_of, orb_of, &
                       spin_of, 0.5_rp, 1.0e-14_rp, 50, delta, chi, nel, niter, dmax, anderson_m=5, tol_rel=1.0e-12_rp)
      write (*, '(a,i0,a,es10.2)') 'anderson 0.9 Tc: niter = ', niter, ' dmax = ', dmax
      call report('mix anderson 0.9Tc niter', real(niter, rp), 26.0_rp)
      call report('mix anderson 0.9Tc delta', rel(real(delta(1, 1), rp), delta_t09), 1.0e-11_rp)

      ! (2) O1 at 1.1 Tc (decaying to 0): relative/decay rule must drive |Delta| below tol (not stop early at ~10*tol).
      delta = (0.003_rp, 0.0_rp)
      call bdg_iterate(src, spread(1.0_rp/nk, 1, nk), mu, kt_t11, reshape([g], [1, 1, 1]), [1], site_of, orb_of, &
                       spin_of, 0.5_rp, 1.0e-6_rp, 200, delta, chi, nel, niter, dmax, anderson_m=5, tol_rel=1.0e-4_rp)
      write (*, '(a,i0,a,es10.2)') 'anderson 1.1 Tc: niter = ', niter, ' |Delta| = ', abs(delta(1, 1))
      call report('mix decay 1.1Tc |delta|', abs(delta(1, 1)), 1.0e-6_rp)
      call finish()
   end subroutine test_bdg_mix

   !> Catches: wrong particle-hole conjugate sign/weights in (k,-k) halving for non-collinear (2n x 2n) H(k).
   subroutine test_bdg_ph(dir)
      character(len=*), intent(in) :: dir
      character(len=512) :: mesh_rule, basis_rule, band_rule
      integer :: nk, nh, norb, iu, niter
      real(rp) :: mu, g, nel(2), dmax
      real(rp) :: kt_a, h_a, delta_a, chi_a, n_up_a, n_dn_a, kt_b, h_b, delta_b, chi_b, n_up_b, n_dn_b
      real(rp), allocatable :: e1(:), wk_half(:)
      logical, allocatable :: pair_half(:)
      complex(rp) :: delta(1, 1), chi(1, 1), h0(2, 2)
      type(model_source) :: src
      namelist /o2_inputs/ nk, mu, mesh_rule, basis_rule, norb, g, band_rule
      namelist /o2_reference/ kt_a, h_a, delta_a, chi_a, n_up_a, n_dn_a, kt_b, h_b, delta_b, chi_b, n_up_b, n_dn_b

      call read_tolerances(dir)
      call read_o1_band(dir, e1, mu, g)
      open (newunit=iu, file=dir//'/o2_zeeman.nml', status='old', action='read')
      read (iu, nml=o2_inputs)
      read (iu, nml=o2_reference)
      close (iu)
      nh = nk/2
      allocate (src%eps(nk, 2), wk_half(nh), pair_half(nh))
      src%eps(:, 1) = e1
      src%eps(:, 2) = e1
      h0 = (0.0_rp, 0.0_rp)
      h0(1, 2) = -h_b
      h0(2, 1) = -h_b
      src%h0 = h0
      wk_half = 1.0_rp/nk
      pair_half = .true.
      delta = (0.003_rp, 0.0_rp)
      call bdg_iterate(src, wk_half, mu, kt_b, reshape([g], [1, 1, 1]), [1], [1, 1], [1, 1], [1, 2], &
                       1.0_rp, 1.0e-15_rp, max_iter_budget, delta, chi, nel, niter, dmax, paired=pair_half)
      call report('ph O2xb delta', rel(real(delta(1, 1), rp), delta_b), delta_rel)
      call report('ph O2xb chi', rel(real(chi(1, 1), rp), chi_b), chi_rel)
      call report('ph O2xb N_up+N_dn', abs(sum(nel) - n_up_b - n_dn_b), nel_abs)
      call report('ph O2xb |Im delta|', abs(aimag(delta(1, 1))), delta_imag_abs)
      call finish()
   end subroutine test_bdg_ph

   !> Real-space BdG matrix written independently of bdg_assemble. Site s holds nb_c = 2*norb orbitals (spin up
   !> 1:norb, spin down norb+1:2*norb). H_BdG = [[H - mu, D], [D^H, mu - H^*]] with D(up L s, dn L s) = Delta(L, s)
   !> and D(dn L s, up L s) = -Delta(L, s).
   subroutine ed_bdg_matrix(h_full, mu, delta_site, nb_c, h_bdg)
      complex(rp), intent(in) :: h_full(:, :), delta_site(:, :)
      real(rp), intent(in) :: mu
      integer, intent(in) :: nb_c
      complex(rp), intent(out) :: h_bdg(:, :)
      integer :: n_tot, norb, s, L, p, q

      n_tot = size(h_full, 1)
      norb = nb_c/2
      h_bdg = (0.0_rp, 0.0_rp)
      h_bdg(1:n_tot, 1:n_tot) = h_full
      h_bdg(n_tot + 1:, n_tot + 1:) = -conjg(h_full)
      do p = 1, n_tot
         h_bdg(p, p) = h_bdg(p, p) - mu
         h_bdg(n_tot + p, n_tot + p) = h_bdg(n_tot + p, n_tot + p) + mu
      end do
      do s = 1, size(delta_site, 2)
         do L = 1, norb
            p = (s - 1)*nb_c + L
            q = (s - 1)*nb_c + norb + L
            h_bdg(p, n_tot + q) = delta_site(L, s)
            h_bdg(q, n_tot + p) = -delta_site(L, s)
            h_bdg(n_tot + q, p) = conjg(delta_site(L, s))
            h_bdg(n_tot + p, q) = -conjg(delta_site(L, s))
         end do
      end do
   end subroutine ed_bdg_matrix

   !> Full-cluster BdG reference for the real-space Chebyshev checks: ed_bdg_matrix diagonalized with LAPACK and
   !> occupied with an explicit Fermi function (no BdG kernel or fermi_dirac_occupation).
   !> chi(L, s) = sum_m u_up(m) v_dn(m)^* (1 - f(E_m)), nel(:, s) = sum_m f(E_m) |u_(up, dn)(m)|^2.
   subroutine ed_bdg_reference(h_full, mu, kT, delta_site, nb_c, chi, nel, min_abs_eval, &
                               q0_ed, cg_ed, q2_ed, spin_ed, eband_ed)
      complex(rp), intent(in) :: h_full(:, :), delta_site(:, :)
      real(rp), intent(in) :: mu, kT
      integer, intent(in) :: nb_c
      complex(rp), intent(out) :: chi(:, :)
      real(rp), intent(out) :: nel(:, :)
      real(rp), intent(out), optional :: min_abs_eval
      real(rp), intent(out), optional :: q0_ed(:, :, :), cg_ed(:, :, :), q2_ed(:, :, :), spin_ed(:, :), eband_ed
      complex(rp), allocatable :: h_bdg(:, :)
      real(rp), allocatable :: evals(:), q1_ed(:, :, :), m2_ed(:, :, :)
      integer :: n_tot, norb, s, L, ll, p, q, m, nl_ed, ns_ed
      real(rp) :: f, ep, wu, wd
      complex(rp) :: ud
      logical :: want_mom

      n_tot = size(h_full, 1)
      norb = nb_c/2
      ns_ed = size(delta_site, 2)
      want_mom = present(q0_ed) .and. present(cg_ed) .and. present(q2_ed) .and. present(spin_ed) .and. present(eband_ed)
      allocate (h_bdg(2*n_tot, 2*n_tot), evals(2*n_tot))
      call ed_bdg_matrix(h_full, mu, delta_site, nb_c, h_bdg)
      call hermitian_eigensystem(h_bdg, evals)
      if (present(min_abs_eval)) min_abs_eval = minval(abs(evals))
      chi = (0.0_rp, 0.0_rp)
      nel = 0.0_rp
      if (want_mom) then
         nl_ed = size(q0_ed, 2)
         allocate (q1_ed(ns_ed, nl_ed, 2), m2_ed(ns_ed, nl_ed, 2))
         q0_ed = 0.0_rp
         q1_ed = 0.0_rp
         m2_ed = 0.0_rp
         spin_ed = 0.0_rp
      end if
      do m = 1, 2*n_tot
         f = 1.0_rp/(1.0_rp + exp(evals(m)/kT))
         ep = evals(m) + mu
         do s = 1, ns_ed
            do L = 1, norb
               p = (s - 1)*nb_c + L
               q = (s - 1)*nb_c + norb + L
               wu = f*abs(h_bdg(p, m))**2
               wd = f*abs(h_bdg(q, m))**2
               nel(1, s) = nel(1, s) + wu
               nel(2, s) = nel(2, s) + wd
               chi(L, s) = chi(L, s) + h_bdg(p, m)*conjg(h_bdg(n_tot + q, m))*(1.0_rp - f)
               if (want_mom) then
                  ll = int(sqrt(real(L - 1, rp))) + 1
                  q0_ed(s, ll, 1) = q0_ed(s, ll, 1) + wu
                  q1_ed(s, ll, 1) = q1_ed(s, ll, 1) + wu*ep
                  m2_ed(s, ll, 1) = m2_ed(s, ll, 1) + wu*ep*ep
                  q0_ed(s, ll, 2) = q0_ed(s, ll, 2) + wd
                  q1_ed(s, ll, 2) = q1_ed(s, ll, 2) + wd*ep
                  m2_ed(s, ll, 2) = m2_ed(s, ll, 2) + wd*ep*ep
                  ud = conjg(h_bdg(p, m))*h_bdg(q, m)
                  spin_ed(1, s) = spin_ed(1, s) + f*2.0_rp*real(ud, rp)
                  spin_ed(2, s) = spin_ed(2, s) + f*2.0_rp*aimag(ud)
                  spin_ed(3, s) = spin_ed(3, s) + (wu - wd)
               end if
            end do
         end do
      end do
      if (want_mom) then
         eband_ed = sum(q1_ed)
         cg_ed = mu
         q2_ed = 0.0_rp
         do s = 1, ns_ed
            do ll = 1, nl_ed
               if (q0_ed(s, ll, 1) > 1.0e-12_rp) then
                  cg_ed(s, ll, 1) = q1_ed(s, ll, 1)/q0_ed(s, ll, 1)
                  q2_ed(s, ll, 1) = max(0.0_rp, m2_ed(s, ll, 1) - q0_ed(s, ll, 1)*cg_ed(s, ll, 1)**2)
               end if
               if (q0_ed(s, ll, 2) > 1.0e-12_rp) then
                  cg_ed(s, ll, 2) = q1_ed(s, ll, 2)/q0_ed(s, ll, 2)
                  q2_ed(s, ll, 2) = max(0.0_rp, m2_ed(s, ll, 2) - q0_ed(s, ll, 2)*cg_ed(s, ll, 2)**2)
               end if
            end do
         end do
      end if
   end subroutine ed_bdg_reference

   !> Finite-cluster reference for real-space Chebyshev BdG: 4-site chain with hopping, Zeeman, SOC, and inhomogeneous complex Delta.
   !> Reference: ed_bdg_reference (full-cluster diagonalization written in this file, independent of the BdG kernels).
   subroutine test_bdg_cheb()
      integer, parameter :: kk = 4, norb_c = 2, nb_c = 4, nl_c = 2, n_tot = kk*nb_c, n_mom = 200, n_mom_j = 400, ne_dos = 101
      complex(rp) :: hall_c(nb_c, nb_c, 3, kk), ee_c(nb_c, nb_c, 1, 1)
      complex(rp) :: delta_site(norb_c, kk), h_full(n_tot, n_tot)
      complex(rp) :: mu_mom(2*nb_c, 2*nb_c, n_mom), mu_mom_j(2*nb_c, 2*nb_c, n_mom_j)
      complex(rp) :: chi_ed(norb_c, kk), chi_cheb(norb_c, kk), chi_jack(norb_c, kk)
      real(rp) :: coeffs(n_mom), coeffs_j(n_mom_j), nel_ed(2, kk), nel_cheb(2, kk), nel_jack(2, kk)
      real(rp) :: c0(n_mom), c1(n_mom), c2(n_mom)
      real(rp) :: q0_ed(kk, nl_c, 2), cg_ed(kk, nl_c, 2), q2_ed(kk, nl_c, 2), spin_ed(3, kk), eband_ed
      real(rp) :: q0_ch(kk, nl_c, 2), cg_ch(kk, nl_c, 2), q2_ch(kk, nl_c, 2), spin_ch(3, kk), eband_ch, eb_i
      real(rp) :: energies(ne_dos), dos_i(ne_dos)
      integer :: nn(kk, 3), iz(kk)
      integer :: s, m, idx, ie
      real(rp) :: mu, kT, a, err_chi, err_nel, err_chi_j, min_dos, scale_chi
      complex(rp) :: hop(nb_c, nb_c)

      mu = 0.08_rp
      kT = 0.05_rp
      iz = 1
      ee_c = (0.0_rp, 0.0_rp)
      hall_c = (0.0_rp, 0.0_rp)

      ! 4-site open chain neighbor table: nn(s, 1) = degree + 1 (slot 1 is self)
      nn = 0
      nn(1, 1) = 2; nn(1, 2) = 2
      nn(2, 1) = 3; nn(2, 2) = 1; nn(2, 3) = 3
      nn(3, 1) = 3; nn(3, 2) = 2; nn(3, 3) = 4
      nn(4, 1) = 2; nn(4, 2) = 3

      ! Asymmetric Hermitian on-site blocks (orbital energies + Zeeman + complex spin-flip SOC)
      do s = 1, kk
         hall_c(1, 1, 1, s) = cmplx(-0.20_rp + 0.05_rp*s, 0.0_rp, rp)
         hall_c(2, 2, 1, s) = cmplx( 0.15_rp - 0.03_rp*s, 0.0_rp, rp)
         hall_c(3, 3, 1, s) = cmplx(-0.10_rp + 0.05_rp*s, 0.0_rp, rp)
         hall_c(4, 4, 1, s) = cmplx( 0.25_rp - 0.03_rp*s, 0.0_rp, rp)
         ! Complex spin-flip SOC term
         hall_c(1, 4, 1, s) = cmplx(0.03_rp,  0.02_rp*s, rp)
         hall_c(4, 1, 1, s) = conjg(hall_c(1, 4, 1, s))
         hall_c(2, 3, 1, s) = cmplx(-0.02_rp, 0.015_rp*s, rp)
         hall_c(3, 2, 1, s) = conjg(hall_c(2, 3, 1, s))
      end do

      ! Complex Hermitian nearest-neighbor hopping (H_{s, s+1} = hop, H_{s+1, s} = hop^H)
      hop = (0.0_rp, 0.0_rp)
      hop(1, 1) = cmplx(-0.25_rp,  0.03_rp, rp)
      hop(2, 2) = cmplx(-0.18_rp, -0.02_rp, rp)
      hop(3, 3) = cmplx(-0.25_rp,  0.03_rp, rp)
      hop(4, 4) = cmplx(-0.18_rp, -0.02_rp, rp)
      hop(1, 2) = cmplx( 0.07_rp,  0.01_rp, rp)
      hop(2, 1) = cmplx(-0.05_rp,  0.02_rp, rp)
      hop(3, 4) = hop(1, 2)
      hop(4, 3) = hop(2, 1)

      hall_c(:, :, 2, 1) = hop
      hall_c(:, :, 2, 2) = conjg(transpose(hop)); hall_c(:, :, 3, 2) = hop
      hall_c(:, :, 2, 3) = conjg(transpose(hop)); hall_c(:, :, 3, 3) = hop
      hall_c(:, :, 2, 4) = conjg(transpose(hop))

      ! Site-inhomogeneous complex pairing Delta(L, s)
      delta_site(1, :) = [cmplx(0.06_rp, 0.01_rp, rp), cmplx(0.04_rp, -0.02_rp, rp), &
                          cmplx(0.02_rp, 0.03_rp, rp), cmplx(0.05_rp,  0.00_rp, rp)]
      delta_site(2, :) = [cmplx(0.03_rp, -0.01_rp, rp), cmplx(0.07_rp, 0.02_rp, rp), &
                          cmplx(0.05_rp, -0.02_rp, rp), cmplx(0.01_rp, 0.04_rp, rp)]

      ! Full N_tot x N_tot normal Hamiltonian and 2*N_tot BdG matrix
      h_full = (0.0_rp, 0.0_rp)
      do s = 1, kk
         h_full((s - 1)*nb_c + 1:s*nb_c, (s - 1)*nb_c + 1:s*nb_c) = hall_c(:, :, 1, s)
         do m = 2, nn(s, 1)
            idx = nn(s, m)
            h_full((s - 1)*nb_c + 1:s*nb_c, (idx - 1)*nb_c + 1:idx*nb_c) = hall_c(:, :, m, s)
         end do
      end do
      call ed_bdg_reference(h_full, mu, kT, delta_site, nb_c, chi_ed, nel_ed, &
                            q0_ed=q0_ed, cg_ed=cg_ed, q2_ed=q2_ed, spin_ed=spin_ed, eband_ed=eband_ed)

      ! Real-space Chebyshev: undamped (converges exponentially for smooth kT = 0.05 Ry) + Jackson (positive LDOS)
      a = bdg_rs_gershgorin_scale(ee_c, hall_c, nn, iz, kk, kk, mu, delta_site)
      call bdg_cheb_fermi_coeffs(a, kT, n_mom, 'none', coeffs)
      call bdg_cheb_fermi_coeffs(a, kT, n_mom_j, 'jackson', coeffs_j)
      call bdg_cheb_moment_coeffs(a, mu, kT, n_mom, 'none', c0, c1, c2)
      do ie = 1, ne_dos
         energies(ie) = -0.8_rp + 1.6_rp*real(ie - 1, rp)/real(ne_dos - 1, rp)
      end do

      min_dos = huge(1.0_rp)
      eband_ch = 0.0_rp
      do s = 1, kk
         call bdg_rs_cheb_site_moments(s, nb_c, norb_c, ee_c, hall_c, nn, iz, kk, kk, mu, delta_site, a, n_mom, mu_mom)
         call bdg_rs_cheb_reconstruct(mu_mom, coeffs, a, 'none', norb_c, chi_cheb(:, s), nel_cheb(:, s))
         call bdg_rs_cheb_scf_moments(mu_mom, c0, c1, c2, mu, norb_c, &
                                      q0_ch(s, :, :), cg_ch(s, :, :), q2_ch(s, :, :), spin_ch(:, s), eb_i)
         eband_ch = eband_ch + eb_i
         call bdg_rs_cheb_site_moments(s, nb_c, norb_c, ee_c, hall_c, nn, iz, kk, kk, mu, delta_site, a, n_mom_j, mu_mom_j)
         call bdg_rs_cheb_reconstruct(mu_mom_j, coeffs_j, a, 'jackson', norb_c, chi_jack(:, s), nel_jack(:, s), energies, dos_i)
         min_dos = min(min_dos, minval(dos_i))
      end do

      scale_chi = maxval(abs(chi_ed))
      err_chi = maxval(abs(chi_cheb - chi_ed))/scale_chi
      err_nel = maxval(abs(nel_cheb - nel_ed))
      err_chi_j = maxval(abs(chi_jack - chi_ed))/scale_chi
      call report('cheb undamped chi rel', err_chi, 1.0e-11_rp)
      call report('cheb undamped nel abs', err_nel, 1.0e-11_rp)
      call report('cheb scf q0 abs', maxval(abs(q0_ch - q0_ed)), 1.0e-10_rp)
      call report('cheb scf cg abs', maxval(abs(cg_ch - cg_ed)), 1.0e-10_rp)
      call report('cheb scf q2 abs', maxval(abs(q2_ch - q2_ed)), 1.0e-10_rp)
      call report('cheb scf spin abs', maxval(abs(spin_ch - spin_ed)), 1.0e-10_rp)
      call report('cheb scf eband abs', abs(eband_ch - eband_ed), 1.0e-10_rp)
      call report('cheb jackson chi rel', err_chi_j, 2.0e-3_rp)
      call report('cheb jackson ldos min neg', max(0.0_rp, -min_dos), 1.0e-14_rp)
      ! M_req = even ceiling of a*ln(1/eps)/(pi*kT), eps = 1e-6, at least 4 (docs/source/keywords/bdg.rst);
      ! integers from python: 300.89 -> 302 (odd ceiling 301 rounds up), 4397.61 -> 4398, 2.20 -> 4 (floor of 4).
      call report('cheb M_req a=1.3 kT=0.019', real(abs(bdg_cheb_required_moments(1.3_rp, 0.019_rp) - 302), rp), 0.5_rp)
      call report('cheb M_req a=2 kT=0.002', real(abs(bdg_cheb_required_moments(2.0_rp, 0.002_rp) - 4398), rp), 0.5_rp)
      call report('cheb M_req a=0.5 kT=1', real(abs(bdg_cheb_required_moments(0.5_rp, 1.0_rp) - 4), rp), 0.5_rp)
      ! GPU Delta map (plumbing): sites 1..4, types iz = [1, 1, 2, 1]; beyond nmax only the first recursion site of a type.
      call report('cheb gpu map one site per type', merge(0.0_rp, 1.0_rp, &
                  bdg_rs_gpu_delta_ok([1, 3], [1, 1, 2, 1], 0, 2)), 0.5_rp)
      call report('cheb gpu map two same-type sites beyond nmax', merge(0.0_rp, 1.0_rp, &
                  .not. bdg_rs_gpu_delta_ok([1, 2], [1, 1, 2, 1], 0, 2)), 0.5_rp)
      call report('cheb gpu map second site within nmax', merge(0.0_rp, 1.0_rp, &
                  bdg_rs_gpu_delta_ok([1, 2], [1, 1, 2, 1], 2, 2)), 0.5_rp)
      call report('cheb gpu map first within, second beyond nmax', merge(0.0_rp, 1.0_rp, &
                  .not. bdg_rs_gpu_delta_ok([1, 4], [1, 1, 2, 1], 2, 2)), 0.5_rp)
      call finish()
   end subroutine test_bdg_cheb

   !> Stage 4: use_gpu k-space loop on O2xb (with ph halving) against the O2 oracle, and the Nambu real-space block builder.
   subroutine test_bdg_gpu(dir)
      character(len=*), intent(in) :: dir
      character(len=512) :: mesh_rule, basis_rule, band_rule
      integer :: nk, nh, norb, iu, niter_g
      real(rp) :: mu, g, nel_g(2), dmax_g
      real(rp) :: kt_a, h_a, delta_a, chi_a, n_up_a, n_dn_a, kt_b, h_b, delta_b, chi_b, n_up_b, n_dn_b
      real(rp), allocatable :: e1(:), wk_half(:)
      logical, allocatable :: pair_half(:)
      complex(rp) :: delta_g(1, 1), chi_g(1, 1), h0(2, 2)
      complex(rp) :: ee_c(4, 4, 1, 1), hall_c(4, 4, 1, 0), d_type(2, 1), d_loc(2, 1), h_ref(8, 8)
      complex(rp), allocatable :: ee_nambu(:, :, :, :), hall_nambu(:, :, :, :)
      type(model_source) :: src
      namelist /o2_inputs/ nk, mu, mesh_rule, basis_rule, norb, g, band_rule
      namelist /o2_reference/ kt_a, h_a, delta_a, chi_a, n_up_a, n_dn_a, kt_b, h_b, delta_b, chi_b, n_up_b, n_dn_b

      call read_tolerances(dir)
      call read_o1_band(dir, e1, mu, g)
      open (newunit=iu, file=dir//'/o2_zeeman.nml', status='old', action='read')
      read (iu, nml=o2_inputs)
      read (iu, nml=o2_reference)
      close (iu)
      nh = nk/2
      allocate (src%eps(nk, 2), wk_half(nh), pair_half(nh))
      src%eps(:, 1) = e1
      src%eps(:, 2) = e1
      h0 = (0.0_rp, 0.0_rp)
      h0(1, 2) = -h_b
      h0(2, 1) = -h_b
      src%h0 = h0
      wk_half = 1.0_rp/nk
      pair_half = .true.

      ! use_gpu = .true. on (k, -k)-halved O2xb against the O2 oracle values (cuSOLVER when a device is present,
      ! otherwise the CPU path). Catches a batched solve or chunking error that shifts Delta, chi or N.
      delta_g = (0.003_rp, 0.0_rp)
      call bdg_iterate(src, wk_half, mu, kt_b, reshape([g], [1, 1, 1]), [1], [1, 1], [1, 1], [1, 2], &
                       0.5_rp, 1.0e-14_rp, max_iter_budget, delta_g, chi_g, nel_g, niter_g, dmax_g, &
                       anderson_m=5, paired=pair_half, use_gpu=.true.)
      call report('gpu O2xb delta', rel(real(delta_g(1, 1), rp), delta_b), delta_rel)
      call report('gpu O2xb chi', rel(real(chi_g(1, 1), rp), chi_b), chi_rel)
      call report('gpu O2xb N_up + N_dn', abs(sum(nel_g) - n_up_b - n_dn_b), nel_abs)

      ! Nambu real-space block builder against the independent ed_bdg_matrix
      ee_c = (0.0_rp, 0.0_rp)
      ee_c(1, 1, 1, 1) = cmplx(-0.2_rp, 0.0_rp, rp)
      ee_c(2, 2, 1, 1) = cmplx( 0.1_rp, 0.0_rp, rp)
      ee_c(3, 3, 1, 1) = cmplx(-0.1_rp, 0.0_rp, rp)
      ee_c(4, 4, 1, 1) = cmplx( 0.3_rp, 0.0_rp, rp)
      ee_c(1, 4, 1, 1) = cmplx( 0.04_rp, 0.02_rp, rp)
      ee_c(4, 1, 1, 1) = conjg(ee_c(1, 4, 1, 1))
      d_type(:, 1) = [cmplx(0.05_rp, -0.02_rp, rp), cmplx(0.03_rp, 0.04_rp, rp)]
      d_loc = d_type
      call bdg_rs_build_nambu_blocks(4, 2, ee_c, hall_c, 0, 0.07_rp, d_type, d_loc, ee_nambu, hall_nambu)
      call ed_bdg_matrix(ee_c(:, :, 1, 1), 0.07_rp, d_type, 4, h_ref)
      call report('gpu nambu block vs ed_bdg_matrix', maxval(abs(ee_nambu(:, :, 1, 1) - h_ref)), 1.0e-15_rp)
      call report('gpu nambu block hermitian', &
                  maxval(abs(ee_nambu(:, :, 1, 1) - conjg(transpose(ee_nambu(:, :, 1, 1))))), 1.0e-15_rp)
      call finish()
   end subroutine test_bdg_gpu

   !> Verifies Stage 5.1 (adjust_mu) and Stage 6.3 (grand potential condensation energy, stationarity, and linearized Tc finder).
   subroutine test_bdg_thermo(dir)
      character(len=*), intent(in) :: dir
      character(len=512) :: mesh_rule, basis_rule, band_rule
      integer :: nk, nk_mu, norb, iu, niter, site_of(2), orb_of(2), spin_of(2), ik
      real(rp) :: mu, t, g, k(nmax), eps(nmax), nel(2), dmax, om_s, om_n, om_p, om_m, d_eps, tc_k, tc_ref, mu_adj, n_norm
      real(rp) :: om_ref, xi, e_qp
      real(rp) :: ktc, kt_t0, delta_t0, chi_t0, nel_t0, nel_normal_t0, kt_t05, delta_t05, chi_t05, nel_t05, nel_normal_t05
      real(rp) :: kt_t09, delta_t09, chi_t09, nel_t09, nel_normal_t09, kt_t11, delta_t11, lin_rate_t11
      complex(rp) :: delta(1, 1), chi(1, 1), d_pert(1, 1)
      type(model_source) :: src
      logical :: found
      namelist /o1_inputs/ nk, mu, mesh_rule, basis_rule, norb, t, g, band_rule, k, eps
      namelist /o1_reference/ ktc, kt_t0, delta_t0, chi_t0, nel_t0, nel_normal_t0, kt_t05, delta_t05, chi_t05, nel_t05, &
         nel_normal_t05, kt_t09, delta_t09, chi_t09, nel_t09, nel_normal_t09, kt_t11, delta_t11, lin_rate_t11

      call read_tolerances(dir)
      open (newunit=iu, file=dir//'/o1_single_band.nml', status='old', action='read')
      read (iu, nml=o1_inputs)
      read (iu, nml=o1_reference)
      close (iu)
      allocate (src%eps(nk, 2))
      src%eps(:, 1) = eps(1:nk)
      src%eps(:, 2) = eps(1:nk)
      site_of = 1
      orb_of = 1
      spin_of = [1, 2]

      ! (1) Grand potential condensation energy dOmega = Omega_S - Omega_N < 0, stationarity dOmega/dDelta = 0, and dOmega > 0 at T > Tc
      delta = (0.003_rp, 0.0_rp)
      call bdg_iterate(src, spread(1.0_rp/nk, 1, nk), mu, kt_t05, reshape([g], [1, 1, 1]), [1], site_of, orb_of, &
                       spin_of, 0.5_rp, 1.0e-14_rp, 200, delta, chi, nel, niter, dmax, anderson_m=5)
      call bdg_grand_potential(src, spread(1.0_rp/nk, 1, nk), mu, kt_t05, reshape([g], [1, 1, 1]), [1], &
                               site_of, orb_of, spin_of, delta, om_s)
      call bdg_grand_potential(src, spread(1.0_rp/nk, 1, nk), mu, kt_t05, reshape([g], [1, 1, 1]), [1], &
                               site_of, orb_of, spin_of, delta*0.0_rp, om_n)
      call report('thermo dOmega < 0', merge(0.0_rp, 1.0_rp, om_s < om_n), 0.5_rp)
      ! Textbook single-band BCS (spin-degenerate band, E = sqrt(xi^2 + |Delta|^2), no BdG matrix):
      ! Omega_S - Omega_N = sum_k w_k [|xi| - E - 2kT ln((1 + exp(-E/kT))/(1 + exp(-|xi|/kT)))] + |Delta|^2/g.
      ! Catches a wrong factor or sign in the quasiparticle sum or the double-counting term.
      om_ref = abs(delta(1, 1))**2/g
      do ik = 1, nk
         xi = eps(ik) - mu
         e_qp = sqrt(xi**2 + abs(delta(1, 1))**2)
         om_ref = om_ref + (abs(xi) - e_qp - 2.0_rp*kt_t05*log((1.0_rp + exp(-e_qp/kt_t05))/ &
                                                                (1.0_rp + exp(-abs(xi)/kt_t05))))/nk
      end do
      call report('thermo dOmega vs BCS closed form', abs((om_s - om_n) - om_ref)/abs(om_ref), 1.0e-10_rp)

      ! Stationarity: perturb Delta by +-d_eps (double-counting uses Delta^H K^+ Delta directly)
      d_eps = 1.0e-5_rp
      d_pert = delta + cmplx(d_eps, 0.0_rp, rp)
      call bdg_grand_potential(src, spread(1.0_rp/nk, 1, nk), mu, kt_t05, reshape([g], [1, 1, 1]), [1], &
                               site_of, orb_of, spin_of, d_pert, om_p)
      d_pert = delta - cmplx(d_eps, 0.0_rp, rp)
      call bdg_grand_potential(src, spread(1.0_rp/nk, 1, nk), mu, kt_t05, reshape([g], [1, 1, 1]), [1], &
                               site_of, orb_of, spin_of, d_pert, om_m)
      call report('thermo |dOmega/dDelta|', abs(om_p - om_m)/(2.0_rp*d_eps), 1.0e-7_rp)
      call report('thermo minimum', merge(0.0_rp, 1.0_rp, om_p > om_s .and. om_m > om_s), 0.5_rp)

      ! Above Tc (1.1 Tc): any nonzero trial gap must raise Omega above Omega_N
      d_pert = (0.003_rp, 0.0_rp)
      call bdg_grand_potential(src, spread(1.0_rp/nk, 1, nk), mu, kt_t11, reshape([g], [1, 1, 1]), [1], &
                               site_of, orb_of, spin_of, d_pert, om_p)
      call bdg_grand_potential(src, spread(1.0_rp/nk, 1, nk), mu, kt_t11, reshape([g], [1, 1, 1]), [1], &
                               site_of, orb_of, spin_of, d_pert*0.0_rp, om_m)
      call report('thermo dOmega(T>Tc) > 0', merge(0.0_rp, 1.0_rp, (om_p - om_m) > 1.0e-8_rp), 0.5_rp)

      ! (2) Linearized-gap Tc finder against the O1 ktc reference
      tc_ref = ktc/kB_Ry_per_K
      call bdg_find_tc(src, spread(1.0_rp/nk, 1, nk), mu, reshape([g], [1, 1, 1]), [1], site_of, orb_of, spin_of, &
                       0.2_rp*tc_ref, 2.0_rp*tc_ref, 1.0e-4_rp*tc_ref, tc_k, found)
      call report('thermo Tc found', merge(0.0_rp, 1.0_rp, found), 0.5_rp)
      call report('thermo Tc rel err', rel(tc_k, tc_ref), 2.0e-4_rp)

      ! (2b) Two identical decoupled bands with K = [[0, sqrt(3) g], [sqrt(3) g, -2g]], eigenvalues +g and -3g
      ! (eigenvectors at 30 degrees, so a uniform start vector overlaps both). The repulsive mode dominates in
      ! magnitude; Tc must still follow the attractive one, i.e. the O1 ktc.
      ! Catches a Tc finder that tracks the largest-|eigenvalue| mode (it reports no Tc here).
      deallocate (src%eps)
      allocate (src%eps(nk, 4))
      src%eps = spread(eps(1:nk), 2, 4)
      call bdg_find_tc(src, spread(1.0_rp/nk, 1, nk), mu, reshape([0.0_rp, sqrt(3.0_rp)*g, sqrt(3.0_rp)*g, -2.0_rp*g], [2, 2, 1]), [1], &
                       [1, 1, 1, 1], [1, 2, 1, 2], [1, 1, 2, 2], 0.2_rp*tc_ref, 2.0_rp*tc_ref, 1.0e-4_rp*tc_ref, tc_k, found)
      call report('thermo Tc two-mode found', merge(0.0_rp, 1.0_rp, found), 0.5_rp)
      call report('thermo Tc two-mode rel err', rel(tc_k, tc_ref), 2.0e-4_rp)

      ! (3) Self-consistent adjust_mu on a particle-hole asymmetric band conserves N to < 1e-9
      nk_mu = size(eps(1:nk:10))
      deallocate (src%eps)
      allocate (src%eps(nk_mu, 2))
      src%eps(:, 1) = eps(1:nk:10) + 0.4_rp*eps(1:nk:10)**2
      src%eps(:, 2) = src%eps(:, 1)
      delta = (0.0_rp, 0.0_rp)
      call bdg_iterate(src, spread(1.0_rp/nk_mu, 1, nk_mu), mu, kt_t05, reshape([g], [1, 1, 1]), [1], site_of, orb_of, &
                       spin_of, 1.0_rp, 1.0e-12_rp, 0, delta, chi, nel, niter, dmax)
      n_norm = sum(nel)
      delta = (0.05_rp, 0.0_rp)
      call bdg_iterate(src, spread(1.0_rp/nk_mu, 1, nk_mu), mu, kt_t05, reshape([g], [1, 1, 1]), [1], site_of, orb_of, &
                       spin_of, 0.5_rp, 1.0e-12_rp, 60, delta, chi, nel, niter, dmax, anderson_m=5, &
                       adjust_mu=.true., n_target=n_norm, mu_out=mu_adj)
      call report('thermo adjust_mu |N-N0|', abs(sum(nel) - n_norm), 1.0e-9_rp)
      call report('thermo adjust_mu shifted', merge(0.0_rp, 1.0_rp, abs(mu_adj - mu) > 1.0e-6_rp), 0.5_rp)
      call finish()
   end subroutine test_bdg_thermo

   !> Stage 6.1 check: odd-frequency triplet spectral function symmetry (F_0 odd in E; F_z, F_uu, F_dd even in E).
   subroutine test_bdg_trip()
      integer, parameter :: ne = 41
      real(rp) :: energies(ne), evals(4), sigma, odd_err, even_err_z, even_err_u
      complex(rp) :: hk(2, 2), hbdg(4, 4), evecs(4, 4), delta(1, 1), spec0(ne, 4), specz(ne, 4), specx(ne, 4)
      integer :: ie

      sigma = 0.04_rp
      do ie = 1, ne
         energies(ie) = -0.6_rp + 1.2_rp*real(ie - 1, rp)/real(ne - 1, rp)
      end do
      delta = cmplx(0.10_rp, 0.0_rp, rp)

      ! (1) Non-magnetic (h = 0): F_0 odd in E, all triplet components vanish identically
      hk = (0.0_rp, 0.0_rp)
      hk(1, 1) = cmplx(0.05_rp, 0.0_rp, rp)
      hk(2, 2) = cmplx(0.05_rp, 0.0_rp, rp)
      call bdg_assemble(hk, hk, 0.0_rp, delta, [1, 1], [1, 1], [1, 2], hbdg)
      evecs = hbdg
      call hermitian_eigensystem(evecs, evals)
      spec0 = (0.0_rp, 0.0_rp)
      call bdg_triplet_accumulate(evals, evecs, 1.0_rp, energies, sigma, [1, 1], [1, 1], [1, 2], spec0)
      odd_err = maxval(abs(spec0(:, 1) + spec0(ne:1:-1, 1)))/maxval(abs(spec0(:, 1)))
      call report('trip h=0 F0 odd in E', odd_err, 1.0e-13_rp)
      call report('trip h=0 |Fz,Fuu,Fdd|', maxval(abs(spec0(:, 2:4))), 1.0e-13_rp)

      ! (2) Collinear Zeeman (h_z = 0.08): odd-frequency S_z=0 triplet F_z even in E, F_uu=F_dd=0
      hk(1, 1) = cmplx(0.05_rp - 0.08_rp, 0.0_rp, rp)
      hk(2, 2) = cmplx(0.05_rp + 0.08_rp, 0.0_rp, rp)
      call bdg_assemble(hk, hk, 0.0_rp, delta, [1, 1], [1, 1], [1, 2], hbdg)
      evecs = hbdg
      call hermitian_eigensystem(evecs, evals)
      specz = (0.0_rp, 0.0_rp)
      call bdg_triplet_accumulate(evals, evecs, 1.0_rp, energies, sigma, [1, 1], [1, 1], [1, 2], specz)
      even_err_z = maxval(abs(specz(:, 2) - specz(ne:1:-1, 2)))/maxval(abs(specz(:, 2)))
      call report('trip hz Fz nonzero', merge(0.0_rp, 1.0_rp, maxval(abs(specz(:, 2))) > 0.1_rp), 0.5_rp)
      call report('trip hz Fz even in E', even_err_z, 1.0e-13_rp)
      call report('trip hz |Fuu,Fdd|', maxval(abs(specz(:, 3:4))), 1.0e-13_rp)

      ! (3) Transverse Zeeman (h_x = 0.08): odd-frequency equal-spin triplets F_uu, F_dd nonzero and even in E
      hk = (0.0_rp, 0.0_rp)
      hk(1, 1) = cmplx(0.05_rp, 0.0_rp, rp)
      hk(2, 2) = cmplx(0.05_rp, 0.0_rp, rp)
      hk(1, 2) = cmplx(-0.08_rp, 0.0_rp, rp)
      hk(2, 1) = cmplx(-0.08_rp, 0.0_rp, rp)
      call bdg_assemble(hk, hk, 0.0_rp, delta, [1, 1], [1, 1], [1, 2], hbdg)
      evecs = hbdg
      call hermitian_eigensystem(evecs, evals)
      specx = (0.0_rp, 0.0_rp)
      call bdg_triplet_accumulate(evals, evecs, 1.0_rp, energies, sigma, [1, 1], [1, 1], [1, 2], specx)
      even_err_u = maxval(abs(specx(:, 3) - specx(ne:1:-1, 3)))/maxval(abs(specx(:, 3)))
      call report('trip hx Fuu nonzero', merge(0.0_rp, 1.0_rp, maxval(abs(specx(:, 3))) > 0.1_rp), 0.5_rp)
      call report('trip hx Fuu even in E', even_err_u, 1.0e-13_rp)
      call finish()
   end subroutine test_bdg_trip

   !> Stage 6.2 check: Real-space Chebyshev BdG Yu-Shiba-Rusinov magnetic impurity in a 7-site superconducting host.
   subroutine test_bdg_ysr()
      integer, parameter :: kk = 7, norb_c = 1, nb_c = 2, n_tot = kk*nb_c, n_mom = 400, ne_dos = 101
      complex(rp) :: hall_c(nb_c, nb_c, 3, kk), ee_c(nb_c, nb_c, 1, 1), delta_site(norb_c, kk)
      complex(rp) :: h_full(n_tot, n_tot), mu_mom(2*nb_c, 2*nb_c, n_mom), chi_ed(norb_c, kk), chi_cheb(norb_c, kk)
      complex(rp) :: chi_host(norb_c)
      real(rp) :: coeffs(n_mom), nel_cheb(2, kk), nel_ed(2, kk), nel_host(2), energies(ne_dos), dos_imp(ne_dos), dos_host(ne_dos)
      integer :: nn(kk, 3), iz(kk)
      integer :: s, m, idx, ie
      real(rp) :: mu, kT, a, d0, j_imp, err_chi, min_eval

      mu = 0.0_rp
      kT = 0.02_rp
      d0 = 0.08_rp
      j_imp = 0.35_rp
      iz = 1
      ee_c = (0.0_rp, 0.0_rp)
      hall_c = (0.0_rp, 0.0_rp)
      nn = 0
      do s = 1, kk
         if (s == 1) then
            nn(s, 1) = 2; nn(s, 2) = 2
            hall_c(1, 1, 2, s) = cmplx(-0.25_rp, 0.0_rp, rp); hall_c(2, 2, 2, s) = cmplx(-0.25_rp, 0.0_rp, rp)
         else if (s == kk) then
            nn(s, 1) = 2; nn(s, 2) = kk - 1
            hall_c(1, 1, 2, s) = cmplx(-0.25_rp, 0.0_rp, rp); hall_c(2, 2, 2, s) = cmplx(-0.25_rp, 0.0_rp, rp)
         else
            nn(s, 1) = 3; nn(s, 2) = s - 1; nn(s, 3) = s + 1
            hall_c(1, 1, 2, s) = cmplx(-0.25_rp, 0.0_rp, rp); hall_c(2, 2, 2, s) = cmplx(-0.25_rp, 0.0_rp, rp)
            hall_c(1, 1, 3, s) = cmplx(-0.25_rp, 0.0_rp, rp); hall_c(2, 2, 3, s) = cmplx(-0.25_rp, 0.0_rp, rp)
         end if
      end do
      ! Magnetic impurity at center site 4: local Zeeman field +-j_imp
      hall_c(1, 1, 1, 4) = cmplx(-j_imp, 0.0_rp, rp)
      hall_c(2, 2, 1, 4) = cmplx( j_imp, 0.0_rp, rp)
      delta_site = cmplx(d0, 0.0_rp, rp)

      ! Full-cluster diagonalization reference
      h_full = (0.0_rp, 0.0_rp)
      do s = 1, kk
         h_full((s - 1)*nb_c + 1:s*nb_c, (s - 1)*nb_c + 1:s*nb_c) = hall_c(:, :, 1, s)
         do m = 2, nn(s, 1)
            idx = nn(s, m)
            h_full((s - 1)*nb_c + 1:s*nb_c, (idx - 1)*nb_c + 1:idx*nb_c) = hall_c(:, :, m, s)
         end do
      end do
      call ed_bdg_reference(h_full, mu, kT, delta_site, nb_c, chi_ed, nel_ed, min_eval)

      ! Real-space Chebyshev BdG across all 7 sites
      a = bdg_rs_gershgorin_scale(ee_c, hall_c, nn, iz, kk, kk, mu, delta_site)
      call bdg_cheb_fermi_coeffs(a, kT, n_mom, 'none', coeffs)
      do ie = 1, ne_dos
         energies(ie) = -0.15_rp + 0.30_rp*real(ie - 1, rp)/real(ne_dos - 1, rp)
      end do
      do s = 1, kk
         call bdg_rs_cheb_site_moments(s, nb_c, norb_c, ee_c, hall_c, nn, iz, kk, kk, mu, delta_site, a, n_mom, mu_mom)
         if (s == 4) then
            call bdg_rs_cheb_reconstruct(mu_mom, coeffs, a, 'jackson', norb_c, chi_cheb(:, s), nel_cheb(:, s), energies, dos_imp)
         else
            call bdg_rs_cheb_reconstruct(mu_mom, coeffs, a, 'none', norb_c, chi_cheb(:, s), nel_cheb(:, s))
         end if
      end do
      err_chi = maxval(abs(chi_cheb - chi_ed))/maxval(abs(chi_ed))
      ! Clean host (J_imp = 0) LDOS at the same center site 4
      hall_c(1, 1, 1, 4) = (0.0_rp, 0.0_rp)
      hall_c(2, 2, 1, 4) = (0.0_rp, 0.0_rp)
      call bdg_rs_cheb_site_moments(4, nb_c, norb_c, ee_c, hall_c, nn, iz, kk, kk, mu, delta_site, a, n_mom, mu_mom)
      call bdg_rs_cheb_reconstruct(mu_mom, coeffs, a, 'jackson', norb_c, chi_host, nel_host, energies, dos_host)

      call report('ysr cheb vs ED chi', err_chi, 1.0e-10_rp)
      call report('ysr impurity chi suppressed', merge(0.0_rp, 1.0_rp, abs(chi_cheb(1, 4)) < abs(chi_cheb(1, 1))), 0.5_rp)
      call report('ysr in-gap bound state', merge(0.0_rp, 1.0_rp, min_eval < d0), 0.5_rp)
      call report('ysr imp in-gap LDOS > host', &
                  merge(0.0_rp, 1.0_rp, maxval(dos_imp, mask=(abs(energies) < 0.75_rp*d0)) > &
                        maxval(dos_host, mask=(abs(energies) < 0.75_rp*d0))), 0.5_rp)
      call finish()
   end subroutine test_bdg_ysr

   !> Verifies bdg_compute_scf_moments: exact Delta=0 normal-state identity and (k, -k) halving invariance (including m_y).
   subroutine test_bdg_scfmom()
      type(model_source) :: src
      integer :: site_of(4), orb_of(4), spin_of(4), ik, m, a, b, ll, sp
      real(rp) :: mu, kT, wk_full(2), wk_half(1), eband_f, eband_h, eband_ref
      real(rp) :: q0_f(1, 2, 2), cg_f(1, 2, 2), q2_f(1, 2, 2), sm_f(3, 1)
      real(rp) :: q0_h(1, 2, 2), cg_h(1, 2, 2), q2_h(1, 2, 2), sm_h(3, 1)
      real(rp) :: q0_r(1, 2, 2), q1_r(1, 2, 2), m2_r(1, 2, 2), cg_r(1, 2, 2), q2_r(1, 2, 2), sm_r(3, 1)
      real(rp) :: ev(4), f, wt
      complex(rp) :: hk(4, 4), hmk(4, 4), vec(4, 4), delta(2, 1), u, d, ud

      ! 1 site, 2 orbitals (L=1 s-shell, L=2 p-shell), 2 spins -> n = 4, asymmetric eps(k) /= eps(-k) + complex h_x, h_y, h_z
      allocate (src%eps(2, 4), src%h0(4, 4))
      src%eps(1, :) = [-0.25_rp, 0.10_rp, -0.15_rp, 0.22_rp]
      src%eps(2, :) = [-0.08_rp, 0.30_rp, -0.32_rp, 0.05_rp]
      src%h0 = (0.0_rp, 0.0_rp)
      ! Complex transverse Zeeman (h_x + i h_y) so all 3 spin components (m_x, m_y, m_z) are nonzero
      src%h0(1, 3) = cmplx(0.06_rp, -0.05_rp, rp); src%h0(3, 1) = conjg(src%h0(1, 3))
      src%h0(2, 4) = cmplx(-0.04_rp, 0.07_rp, rp); src%h0(4, 2) = conjg(src%h0(2, 4))
      src%h0(1, 2) = cmplx(0.03_rp, 0.02_rp, rp); src%h0(2, 1) = conjg(src%h0(1, 2))
      src%h0(3, 4) = cmplx(0.03_rp, -0.02_rp, rp); src%h0(4, 3) = conjg(src%h0(3, 4))

      site_of = [1, 1, 1, 1]
      orb_of = [1, 2, 1, 2]
      spin_of = [1, 1, 2, 2]
      mu = 0.02_rp
      kT = 0.05_rp
      wk_full = [0.5_rp, 0.5_rp]
      wk_half = [0.5_rp]

      ! (1) Nonzero complex Delta: halved (k,-k) must match full 2-k-point moments and all 3 spin components
      delta(:, 1) = [cmplx(0.09_rp, 0.03_rp, rp), cmplx(0.04_rp, -0.05_rp, rp)]
      call bdg_compute_scf_moments(src, wk_full, mu, kT, site_of, orb_of, spin_of, delta, &
                                   q0_f, cg_f, q2_f, sm_f, eband_f, paired=[.false., .false.])
      call bdg_compute_scf_moments(src, wk_half, mu, kT, site_of, orb_of, spin_of, delta, &
                                   q0_h, cg_h, q2_h, sm_h, eband_h, paired=[.true.])
      call report('scfmom ph q0', maxval(abs(q0_h - q0_f)), 1.0e-13_rp)
      call report('scfmom ph cg', maxval(abs(cg_h - cg_f)), 1.0e-13_rp)
      call report('scfmom ph q2', maxval(abs(q2_h - q2_f)), 1.0e-13_rp)
      call report('scfmom ph spin_mom', maxval(abs(sm_h - sm_f)), 1.0e-13_rp)
      call report('scfmom ph eband', abs(eband_h - eband_f), 1.0e-13_rp)
      call report('scfmom my nonzero', merge(0.0_rp, 1.0_rp, abs(sm_f(2, 1)) > 1.0e-3_rp), 0.5_rp)

      ! (2) Delta = 0: must match direct normal-state diagonalization of H(k) and H(-k)
      delta = (0.0_rp, 0.0_rp)
      call bdg_compute_scf_moments(src, wk_half, mu, kT, site_of, orb_of, spin_of, delta, &
                                   q0_h, cg_h, q2_h, sm_h, eband_h, paired=[.true.])
      q0_r = 0.0_rp; q1_r = 0.0_rp; m2_r = 0.0_rp; sm_r = 0.0_rp
      do ik = 1, 2
         call src%hk(ik, hk, hmk)
         vec = hk
         call hermitian_eigensystem(vec, ev)
         do m = 1, 4
            f = fermi_dirac_occupation(ev(m), mu, kT)
            do a = 1, 4
               ll = int(sqrt(real(orb_of(a) - 1, rp))) + 1
               sp = spin_of(a)
               wt = wk_full(ik)*f*abs(vec(a, m))**2
               q0_r(1, ll, sp) = q0_r(1, ll, sp) + wt
               q1_r(1, ll, sp) = q1_r(1, ll, sp) + wt*ev(m)
               m2_r(1, ll, sp) = m2_r(1, ll, sp) + wt*ev(m)**2
               if (sp == 1) then
                  b = a + 2
                  u = vec(a, m); d = vec(b, m); ud = conjg(u)*d
                  sm_r(1, 1) = sm_r(1, 1) + wk_full(ik)*f*2.0_rp*real(ud, rp)
                  sm_r(2, 1) = sm_r(2, 1) + wk_full(ik)*f*2.0_rp*aimag(ud)
                  sm_r(3, 1) = sm_r(3, 1) + wk_full(ik)*f*(abs(u)**2 - abs(d)**2)
               end if
            end do
         end do
      end do
      eband_ref = sum(q1_r)
      cg_r = q1_r/q0_r
      q2_r = max(0.0_rp, m2_r - q0_r*cg_r**2)
      call report('scfmom d=0 q0', maxval(abs(q0_h - q0_r)), 1.0e-13_rp)
      call report('scfmom d=0 cg', maxval(abs(cg_h - cg_r)), 1.0e-13_rp)
      call report('scfmom d=0 q2', maxval(abs(q2_h - q2_r)), 1.0e-13_rp)
      call report('scfmom d=0 spin_mom', maxval(abs(sm_h - sm_r)), 1.0e-13_rp)
      call report('scfmom d=0 eband', abs(eband_h - eband_ref), 1.0e-13_rp)
      call finish()
   end subroutine test_bdg_scfmom

end module test_bdg_mod
