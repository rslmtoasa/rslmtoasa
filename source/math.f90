!
! Copyright (C) 2017
! Cyrille Barreteau <mailto:cyrille.barreteau@cea.fr>,
! Mathieu Cesar <mailto:mathieu.cesar@cea.fr>,
! Pascal Thibaudeau <mailto:pascal.thibaudeau@cea.fr>.
!
! This software is a computer program whose purpose is DyNaMol.
!
! This software is governed by the CeCILL license under French law and
! abiding by the rules of distribution of free software. You can use,
! modify and/ or redistribute the software under the terms of the CeCILL
! license as circulated by CEA, CNRS and inRIA at the following URL
! ″http://www.cecill.info″.
!
! As a counterpart to the access to the source code and rights to copy,
! modify and redistribute granted by the license, users are provided only
! with a limited warranty and the software´s author, the holder of the
! economic rights, and the successive licensors have only limited
! liability.
!
! In this respect, the user´s attention is drawn to the risks associated
! with loading, using, modifying and/or developing or reproducing the
! software by the user in light of its specific status of free software,
! that may mean that it is complicated to manipulate, and that also
! therefore means that it is reserved for developers and experienced
! professionals having in-depth computer knowledge. Users are therefore
! encouraged to load and test the software´s suitability as regards their
! requirements in conditions enabling the security of their systems and/or
! data to be ensured and, more generally, to use and operate it in the
! same conditions as regards security.
!
! The fact that you are presently reading this means that you have had
! knowledge of the CeCILL license and that you accept its terms.
!
!  math.f90
!  DyNaMol
!
!
! !  Modified by Ivan Miranda and Ramon Cardias to include more functions.
module math_mod
#if defined(LAPACK95_FOUND)
!  use lapack95, only: getrf, getri
#endif
   use precision_mod, only: ip, rp, longint
   use basis_mod, only: norb, nb, spin_off, lmax_basis
   use logger_mod, only: g_logger
   use string_mod, only: int2str
   implicit none

   !> type for sorting routine
   type, public :: group
      integer :: order        ! original order of unsorted data
      real(rp) :: value       ! values to be sorted by
   end type group

   ! To do: precise the quantity (charge, energy, etc)
   real(rp), parameter :: epsilon = 1.0E-10_rp

   !> Boltzmann constant (Ry/K) used by simpson_f
   real(rp), parameter :: kB_simpson_f = 0.633362019d-5
   !> Extra Gauss-Legendre nodes on the Fermi panel [e_f-40kbt, e_f+40kbt] of the Chebyshev energy integrals:
   !> f is analytic within pi kbt of the real axis, so 80 kbt need about 200 nodes for 1e-14, independent of n.
   integer, parameter :: cheb_fermi_nodes = 192

   ! Irrational
   !> \f$ \sqrt{2} \f$
   real(rp), parameter :: sqrt_two = sqrt(2.0_rp)
   !> \f$ 1/\sqrt{2} \f$
   real(rp), parameter :: one_over_sqrt_two = 1.0_rp/sqrt_two
   !> \f$ \sqrt{3} \f$
   real(rp), parameter :: sqrt_three = sqrt(3.0_rp)
   !> \f$ 1/3 \f$
   real(rp), parameter :: one_third = 0.333333333333333333333_rp
   !> \f$ 2/3 \f$
   real(rp), parameter :: two_third = 0.666666666666666666666_rp

   ! Transcendental
   !> \f$ \pi \f$
   real(rp), parameter :: pi = 3.14159265358979323846_rp
   !> \f$ 2\times\pi \f$
   real(rp), parameter :: two_pi = 2.0_rp*pi
   !> \f$ 4\times\pi \f$
   real(rp), parameter :: four_pi = 4.0_rp*pi
   !> \f$ \sqrt{\pi} \f$
   real(rp), parameter :: sqrt_pi = sqrt(pi)
   !> \f$ 1/\sqrt{\pi} \f$
   real(rp), parameter :: one_over_sqrt_pi = 1.0_rp/sqrt_pi
   !> \f$ \sqrt{2\pi} \f$
   real(rp), parameter :: sqrt_two_pi = sqrt_two*sqrt_pi
   !> \f$ 1/\sqrt{2\pi} \f$
   real(rp), parameter :: one_over_sqrt_two_pi = 1.0_rp/sqrt_two_pi
   !> \f$ \pi/180 \f$
   real(rp), parameter :: deg2rad = pi/180.0_rp
   !> \f$ 180/\pi \f$
   real(rp), parameter :: rad2deg = 180.0_rp/pi
   !> \f$ angstrom to atomic units \f$
   real(rp), parameter :: ang2au = 1.8897259886_rp
   !> \f$ Rydberg to eV \f$
   real(rp), parameter :: ry2ev = 13.605703976_rp
   !> \f$ Rydberg to Tesla \f$
   real(rp), parameter :: ry2tesla = 2.35051754997e5_rp
   !> \f$ Rydberg to Joule \f$
   real(rp), parameter :: ry2joule = 2.179874099e-18_rp
   !> \f$ Gyromagnetic ratio in rad/(s·T) \f$
   real(rp), parameter :: gama = 1.76e11_rp
   !> Elementary charge (Coulombs)
   real(rp), parameter :: e_const    = 1.602176634e-19_rp
   !> Planck’s constant (J·s)
   real(rp), parameter :: h_const    = 6.62607015e-34_rp
   !> Reduced Planck’s constant h-bar (J·s)
   real(rp), parameter :: hbar_const = 1.054571817e-34_rp
   ! Angstrom to centimeter factor
   !> 1 Å = 1.0e-8 cm
   real(rp), parameter :: ang2cent   = 1.0e-8_rp

   ! Screening parameters
   !> Original screening (From Jepsen)
   real(rp), dimension(3), parameter :: qm_canonical = [.348485d0, .053030d0, .010714d0]
   !> Screening from LMTO47 (RWS = average WS for all)
   real(rp), dimension(3), parameter :: qm_lmto47 = [0.3500000d0, 0.0571667d0, 0.0168070d0]

   ! Complex
   !> Imaginary unit \f$ \mathrm{i} \f$
   complex(rp), parameter :: i_unit = cmplx(0.0_rp, 1.0_rp, kind=rp)
   complex(rp), parameter :: cone = (1.0d0, 0.0d0)
   complex(rp), parameter :: cmone = (-1.0d0, 0.0d0)
   complex(rp), parameter :: czero = (0.0d0, 0.0d0)
   !> Identity matrix \f$ \mathbf{I} \f$ (rank 2)
   complex(rp), dimension(2, 2), parameter :: sigma_0 &
                                              = reshape((/1.0_rp, 0.0_rp, 0.0_rp, 1.0_rp/), (/2, 2/))
   ! Pauli matrices
   !> Pauli matrix \f$ \sigma_x \f$
   complex(rp), dimension(2, 2), parameter :: sigma_x &
                                              = reshape((/0.0_rp, 1.0_rp, 1.0_rp, 0.0_rp/), (/2, 2/))
   !> Pauli matrix \f$ \sigma_y \f$
   complex(rp), dimension(2, 2), parameter :: sigma_y &
                                              = reshape((/0.0_rp, 1.0_rp, -1.0_rp, 0.0_rp/), (/2, 2/))*i_unit
   !> Pauli matrix \f$ \sigma_z \f$
   complex(rp), dimension(2, 2), parameter :: sigma_z &
                                              = reshape((/1.0_rp, 0.0_rp, 0.0_rp, -1.0_rp/), (/2, 2/))
   !> Angular momentum operators (spd basis; norb x norb).
   !> Allocated and filled by init_math_operators().
   complex(rp), allocatable, public, protected :: L_x(:, :)
   complex(rp), allocatable, public, protected :: L_y(:, :)
   complex(rp), allocatable, public, protected :: L_z(:, :)

   !> Spin operators S_k = (1/2) * I_norb ⊗ σ_k  (nb x nb).
   !> Allocated and filled by init_math_operators().
   complex(rp), allocatable, public, protected :: S_x(:, :)
   complex(rp), allocatable, public, protected :: S_y(:, :)
   complex(rp), allocatable, public, protected :: S_z(:, :)

   public :: init_math_operators, orbital_rotation, spin_rotation, group_average_dm
   public :: hubbard_projector_element, hubbard_spectral_density_element
   public :: project_spectral_density_2x2
   public :: hubbard_density_diagnostics, spinor_dm_summary, spinor_orbital_moment
   public :: correct_d_shell_moments, correct_d_shell_moments_spinor
   public :: extract_hubbard_d_shell_potential, extract_hubbard_d_spinor_potential
   public :: fixed_impurity_atom_carries_uj
   public :: hermitian_eigensystem

contains

   !> Standard fixed-Liechtenstein occupation projector element P_ab=psi_a psi_b*.
   pure function hubbard_projector_element(psi_a, psi_b) result(p_ab)
      complex(rp), intent(in) :: psi_a, psi_b
      complex(rp) :: p_ab
      p_ab = psi_a*conjg(psi_b)
   end function hubbard_projector_element

   !> Hermitian spectral matrix from a retarded Green matrix element pair.
   pure function hubbard_spectral_density_element(g_ab, g_ba) result(a_ab)
      complex(rp), intent(in) :: g_ab, g_ba
      complex(rp) :: a_ab
      a_ab = i_unit*(g_ab-conjg(g_ba))/(2.0_rp*pi)
   end function hubbard_spectral_density_element

   !> Project a Hermitian 2x2 spectral-density block onto the positive
   !> semidefinite cone.  For a retarded Green function this block is a
   !> physical spin density and must obey a_uu >= 0, a_dd >= 0, and
   !> |a_ud|^2 <= a_uu*a_dd.  Small violations arise from finite Chebyshev
   !> expansions and reduced-precision reconstruction.  Keeping the diagonal
   !> entries non-negative and reducing only an overlarge coherence is the
   !> least invasive projection needed for charge and spin moments.
   pure subroutine project_spectral_density_2x2(a_uu, a_ud, a_dd, corrected)
      real(rp), intent(inout) :: a_uu, a_dd
      complex(rp), intent(inout) :: a_ud
      logical, intent(out) :: corrected
      real(rp) :: coherence, coherence_limit

      corrected = .false.
      if (a_uu < 0.0_rp) then
         a_uu = 0.0_rp
         corrected = .true.
      end if
      if (a_dd < 0.0_rp) then
         a_dd = 0.0_rp
         corrected = .true.
      end if

      coherence = abs(a_ud)
      coherence_limit = sqrt(a_uu)*sqrt(a_dd)
      if (coherence > coherence_limit) then
         if (coherence_limit == 0.0_rp) then
            a_ud = cmplx(0.0_rp, 0.0_rp, rp)
         else
            a_ud = a_ud*(coherence_limit/coherence)
         end if
         corrected = .true.
      end if
   end subroutine project_spectral_density_2x2

   !> Report trace, anti-Hermitian residual, and eigenvalue bounds for an LDM.
   !> Eigenvalues are evaluated on the Hermitian part solely for diagnostics;
   !> the input matrix is never modified or projected.
   subroutine hubbard_density_diagnostics(matrix, trace_value, min_eigenvalue, max_eigenvalue, &
                                          max_antihermitian, info)
      complex(rp), intent(in) :: matrix(:, :)
      real(rp), intent(out) :: trace_value, min_eigenvalue, max_eigenvalue, max_antihermitian
      integer, intent(out) :: info
      complex(rp), allocatable :: work(:), hermitian_part(:, :)
      real(rp), allocatable :: rwork(:), eigenvalues(:)
      complex(rp) :: work_query(1)
      integer :: n, lwork, i

      n = size(matrix, 1)
      trace_value = 0.0_rp
      min_eigenvalue = 0.0_rp
      max_eigenvalue = 0.0_rp
      max_antihermitian = 0.0_rp
      info = 0
      if (n == 0 .or. size(matrix, 2) /= n) then
         info = -1
         return
      end if
      do i = 1, n
         trace_value = trace_value + real(matrix(i, i), rp)
      end do
      max_antihermitian = maxval(abs(matrix - transpose(conjg(matrix))))
      allocate(hermitian_part(n, n), eigenvalues(n), rwork(max(1, 3*n - 2)))
      hermitian_part = 0.5_rp*(matrix + transpose(conjg(matrix)))
      call zheev('N', 'U', n, hermitian_part, n, eigenvalues, work_query, -1, rwork, info)
      if (info /= 0) return
      lwork = max(1, int(real(work_query(1), rp)))
      allocate(work(lwork))
      call zheev('N', 'U', n, hermitian_part, n, eigenvalues, work, lwork, rwork, info)
      if (info /= 0) return
      min_eigenvalue = minval(eigenvalues)
      max_eigenvalue = maxval(eigenvalues)
   end subroutine hubbard_density_diagnostics

   !> One-line summary of a spinor d-shell density P(10,10) (index (sigma-1)*5+(m+3)): Hermiticity,
   !> traces against the radial d charges ql_up and ql_dn, eigenvalue bounds, max|P_up,dn|.
   !> n_up and n_dn are Tr(Pi_+-(axis) P), the d charges along the site's radial spin axis;
   !> `detailed` appends the axis and both of them.
   subroutine spinor_dm_summary(p, ql_up, ql_dn, axis, detailed, line)
      complex(rp), intent(in) :: p(10, 10)
      real(rp), intent(in) :: ql_up, ql_dn, axis(3)
      logical, intent(in) :: detailed
      character(len=*), intent(out) :: line
      real(rp) :: trace_value, min_eig, max_eig, antiherm, tr_up, tr_dn
      complex(rp) :: pi_up(10, 10), pi_dn(10, 10)
      integer :: info, k, l

      call hubbard_density_diagnostics(p, trace_value, min_eig, max_eig, antiherm, info)
      call spin_axis_projector(axis, 1, pi_up)
      call spin_axis_projector(axis, 2, pi_dn)
      tr_up = 0.0_rp
      tr_dn = 0.0_rp
      do k = 1, 10
         do l = 1, 10
            tr_up = tr_up + real(pi_up(k, l)*p(l, k), rp)
            tr_dn = tr_dn + real(pi_dn(k, l)*p(l, k), rp)
         end do
      end do
      write (line, '(a,es10.3,a,f12.8,a,es10.3,a,es10.3,a,f10.6,a,f10.6,a,es10.3,a,es10.3)') &
         'antiherm=', antiherm, ' trace=', trace_value, ' trace_minus_ql=', trace_value - ql_up - ql_dn, &
         ' tr_up_minus_ql=', tr_up - ql_up, ' eig_min=', min_eig, ' eig_max=', max_eig, &
         ' max_up_dn=', maxval(abs(p(1:5, 6:10))), ' info=', real(info, rp)
      if (detailed) write (line, '(a,a,3f12.8,a,f12.8,a,f12.8,a,f12.8)') trim(line), ' axis=', axis, &
         ' n_up=', tr_up, ' n_dn=', tr_dn, ' m_L=', spinor_orbital_moment(p, axis)
   end subroutine spinor_dm_summary

   !> d-shell orbital moment along the unit vector n from the spinor P (index (sigma-1)*5+(m+3), P(a,b) =
   !> sum f psi(a) conj(psi(b))): m_L = Tr(P (L.n x 1_spin)), with L the d block of the same spherical-basis
   !> angular momentum matrices that build_lsham uses.
   function spinor_orbital_moment(p, axis) result(ml)
      complex(rp), intent(in) :: p(10, 10)
      real(rp), intent(in) :: axis(3)
      real(rp) :: ml
      complex(rp) :: ln(norb, norb)
      integer :: s, i, j

      ln = axis(1)*L_x + axis(2)*L_y + axis(3)*L_z
      call hcpx(ln, 'cart2sph')
      ml = 0.0_rp
      do s = 1, 2
         do i = 1, 5
            do j = 1, 5
               ml = ml + real(ln(4 + i, 4 + j)*p((s - 1)*5 + j, (s - 1)*5 + i), rp)
            end do
         end do
      end do
   end function spinor_orbital_moment

   !> Correct the d-shell radial first and second moments for the local
   !> Hubbard operator present in the Hamiltonian.  Matrices use the
   !> conventional P_ab = <c^+_b c_a> convention and are expressed in Ry.
   !> A nonphysical density is rejected; no projection or q2 clamping occurs.
   subroutine correct_d_shell_moments(p, m1, vin, q0, c, q2, cprime, q2prime, t, status)
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      complex(rp), intent(in) :: p(5, 5), m1(5, 5), vin(5, 5)
      real(rp), intent(in) :: q0, c, q2
      real(rp), intent(out) :: cprime, q2prime, t
      integer, intent(out) :: status
      real(rp) :: p_trace, p_min, p_max, p_antiherm
      real(rp) :: m1_antiherm, vin_antiherm
      complex(rp) :: covariance(5, 5), product(5, 5)
      integer :: info, i

      cprime = c
      q2prime = q2
      t = 0.0_rp
      status = 0
      if (.not. all(ieee_is_finite(real(p, rp))) .or. .not. all(ieee_is_finite(aimag(p))) .or. &
          .not. all(ieee_is_finite(real(m1, rp))) .or. .not. all(ieee_is_finite(aimag(m1))) .or. &
          .not. all(ieee_is_finite(real(vin, rp))) .or. .not. all(ieee_is_finite(aimag(vin))) .or. &
          .not. ieee_is_finite(q0) .or. .not. ieee_is_finite(c) .or. .not. ieee_is_finite(q2)) then
         status = 5
         return
      end if
      call hubbard_density_diagnostics(p, p_trace, p_min, p_max, p_antiherm, info)
      if (info /= 0 .or. p_antiherm > 1.0e-6_rp .or. p_min < -1.0e-3_rp .or. &
          p_max > 1.0_rp + 1.0e-3_rp) then
         status = 1
         return
      end if
      m1_antiherm = maxval(abs(m1 - transpose(conjg(m1))))
      vin_antiherm = maxval(abs(vin - transpose(conjg(vin))))
      if (m1_antiherm > 1.0e-6_rp .or. vin_antiherm > 1.0e-6_rp) then
         status = 2
         return
      end if
      if (q0 <= 0.0_rp) then
         status = 3
         return
      end if

      t = 0.0_rp
      do i = 1, 5
         t = t + real(sum(vin(i, :)*p(:, i)), rp)
      end do
      cprime = c - t/q0
      covariance = m1 - c*p
      product = matmul(vin, vin)
      q2prime = q2
      do i = 1, 5
         q2prime = q2prime - 2.0_rp*real(sum(vin(i, :)*covariance(:, i)), rp) &
            + real(sum(product(i, :)*p(:, i)), rp)
      end do
      q2prime = q2prime - t*t/q0
      if (.not. ieee_is_finite(cprime) .or. .not. ieee_is_finite(q2prime) .or. .not. ieee_is_finite(t)) then
         status = 5
         return
      end if
      if (q2prime < 0.0_rp) status = 4
   end subroutine correct_d_shell_moments

   !> Extract the on-site, spin-diagonal d-shell block from the operator that
   !> is actually stored in the Hamiltonian.  In the spherical onsite basis,
   !> the d channels are m=-2..2 at indices 5:9 (see PHASE1.md and
   !> PROJECTOR_CONTRACT.md). `spin_off` is the per-spin basis stride.
   subroutine extract_hubbard_d_shell_potential(hubbard_u_pot, site_type, spin, spin_off, v_d, status)
      complex(rp), intent(in) :: hubbard_u_pot(:, :, :)
      integer, intent(in) :: site_type, spin, spin_off
      complex(rp), intent(out) :: v_d(5, 5)
      integer, intent(out) :: status
      integer :: i, j, orbital_i, orbital_j

      v_d = cmplx(0.0_rp, 0.0_rp, rp)
      status = 0
      if (site_type < 1 .or. site_type > size(hubbard_u_pot, 3) .or. &
          (spin /= 1 .and. spin /= 2) .or. spin_off < 9) then
         status = 1
         return
      end if
      do i = 1, 5
         orbital_i = 4 + i + spin_off*(spin - 1)
         do j = 1, 5
            orbital_j = 4 + j + spin_off*(spin - 1)
            if (orbital_i > size(hubbard_u_pot, 1) .or. orbital_j > size(hubbard_u_pot, 2)) then
               status = 2
               v_d = cmplx(0.0_rp, 0.0_rp, rp)
               return
            end if
            v_d(i, j) = hubbard_u_pot(orbital_i, orbital_j, site_type)
         end do
      end do
   end subroutine extract_hubbard_d_shell_potential

   !> Full 10x10 on-site d-shell block (index (sigma-1)*5+(m+3)) of the operator stored in the
   !> Hamiltonian, including the spin-off-diagonal blocks.
   subroutine extract_hubbard_d_spinor_potential(hubbard_u_pot, site_type, spin_off, v_d, status)
      complex(rp), intent(in) :: hubbard_u_pot(:, :, :)
      integer, intent(in) :: site_type, spin_off
      complex(rp), intent(out) :: v_d(10, 10)
      integer, intent(out) :: status
      integer :: i, j, si, sj

      v_d = cmplx(0.0_rp, 0.0_rp, rp)
      status = 0
      if (site_type < 1 .or. site_type > size(hubbard_u_pot, 3) .or. spin_off < 9 .or. &
          4 + 5 + spin_off > size(hubbard_u_pot, 1) .or. 4 + 5 + spin_off > size(hubbard_u_pot, 2)) then
         status = 1
         return
      end if
      do si = 1, 2
         do sj = 1, 2
            do i = 1, 5
               do j = 1, 5
                  v_d((si - 1)*5 + i, (sj - 1)*5 + j) = &
                     hubbard_u_pot(4 + i + spin_off*(si - 1), 4 + j + spin_off*(sj - 1), site_type)
               end do
            end do
         end do
      end do
   end subroutine extract_hubbard_d_spinor_potential

   !> Spinor generalisation of correct_d_shell_moments: the d-shell radial moments of each spin
   !> channel s along the site's radial spin axis n, with the Hubbard operator removed, from the spinor
   !> P, the energy-weighted M1 and V_in (10x10 in the global spin frame, index (sigma-1)*5+(m+3)).
   !> Pi_s = (1 +- n.sigma)/2 x 1_orb (s=1: +, along n) and q0_s = Tr(Pi_s P) is passed in:
   !>   t_s   = Re Tr(Pi_s V P),            c'_s  = c_s - t_s/q0_s,
   !>   q2'_s = q2_s - 2 Re Tr(Pi_s V M1c_s) + Tr(V Pi_s V P) - t_s^2/q0_s,   M1c_s = M1 - c_s P.
   !> Only V is subtracted. Rejections and status codes are those of correct_d_shell_moments.
   subroutine correct_d_shell_moments_spinor(p, m1, vin, axis, q0, c, q2, cprime, q2prime, t, status)
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      complex(rp), intent(in) :: p(10, 10), m1(10, 10), vin(10, 10)
      real(rp), intent(in) :: axis(3)
      real(rp), intent(in) :: q0(2), c(2), q2(2)
      real(rp), intent(out) :: cprime(2), q2prime(2), t(2)
      integer, intent(out) :: status
      real(rp) :: p_trace, p_min, p_max, p_antiherm
      complex(rp) :: vp(10, 10), vpv(10, 10), vm1c(10, 10), pi_s(10, 10)
      integer :: info, s, k, l

      cprime = c
      q2prime = q2
      t = 0.0_rp
      status = 0
      if (.not. all(ieee_is_finite(real(p, rp))) .or. .not. all(ieee_is_finite(aimag(p))) .or. &
          .not. all(ieee_is_finite(real(m1, rp))) .or. .not. all(ieee_is_finite(aimag(m1))) .or. &
          .not. all(ieee_is_finite(real(vin, rp))) .or. .not. all(ieee_is_finite(aimag(vin))) .or. &
          .not. all(ieee_is_finite(q0)) .or. .not. all(ieee_is_finite(c)) .or. .not. all(ieee_is_finite(q2))) then
         status = 5
         return
      end if
      call hubbard_density_diagnostics(p, p_trace, p_min, p_max, p_antiherm, info)
      if (info /= 0 .or. p_antiherm > 1.0e-6_rp .or. p_min < -1.0e-3_rp .or. p_max > 1.0_rp + 1.0e-3_rp) then
         status = 1
         return
      end if
      if (maxval(abs(m1 - transpose(conjg(m1)))) > 1.0e-6_rp .or. &
          maxval(abs(vin - transpose(conjg(vin)))) > 1.0e-6_rp) then
         status = 2
         return
      end if
      if (any(q0 <= 0.0_rp)) then
         status = 3
         return
      end if
      vp = matmul(vin, p)
      vpv = matmul(vp, vin)
      do s = 1, 2
         call spin_axis_projector(axis, s, pi_s)
         vm1c = matmul(vin, m1 - c(s)*p)
         t(s) = 0.0_rp
         q2prime(s) = q2(s)
         do k = 1, 10
            do l = 1, 10
               t(s) = t(s) + real(pi_s(k, l)*vp(l, k), rp)
               q2prime(s) = q2prime(s) - 2.0_rp*real(pi_s(k, l)*vm1c(l, k), rp) + real(pi_s(k, l)*vpv(l, k), rp)
            end do
         end do
         cprime(s) = c(s) - t(s)/q0(s)
         q2prime(s) = q2prime(s) - t(s)*t(s)/q0(s)
      end do
      if (.not. all(ieee_is_finite(cprime)) .or. .not. all(ieee_is_finite(q2prime)) .or. &
          .not. all(ieee_is_finite(t))) then
         status = 5
         return
      end if
      if (any(q2prime < 0.0_rp)) status = 4
   end subroutine correct_d_shell_moments_spinor

   !> Spin projector Pi_s = (1 +- n.sigma)/2 x 1_orb on the 10-component d spinor (index (sigma-1)*5+(m+3)),
   !> s=1 (+, along the unit vector n) or 2 (-). sigma in the global frame: (1,2) element n_x - i n_y.
   pure subroutine spin_axis_projector(axis, s, pi_s)
      real(rp), intent(in) :: axis(3)
      integer, intent(in) :: s
      complex(rp), intent(out) :: pi_s(10, 10)
      real(rp) :: sgn
      integer :: i

      sgn = merge(1.0_rp, -1.0_rp, s == 1)
      pi_s = (0.0_rp, 0.0_rp)
      do i = 1, 5
         pi_s(i, i) = cmplx(0.5_rp*(1.0_rp + sgn*axis(3)), 0.0_rp, rp)
         pi_s(i + 5, i + 5) = cmplx(0.5_rp*(1.0_rp - sgn*axis(3)), 0.0_rp, rp)
         pi_s(i, i + 5) = 0.5_rp*sgn*cmplx(axis(1), -axis(2), rp)
         pi_s(i + 5, i) = 0.5_rp*sgn*cmplx(axis(1), axis(2), rp)
      end do
   end subroutine spin_axis_projector

   pure logical function fixed_impurity_atom_carries_uj(u_row, j_row)
      real(rp), intent(in) :: u_row(:), j_row(:)
      fixed_impurity_atom_carries_uj = any(abs(u_row) > 1.0e-10_rp) .or. any(abs(j_row) > 1.0e-10_rp)
   end function fixed_impurity_atom_carries_uj

   !---------------------------------------------------------------------------
   ! DESCRIPTION:
   !> @brief Allocate and fill the spin and orbital angular momentum operators.
   !>
   !> Must be called after basis_init().  Fills:
   !>   L_x, L_y, L_z  (norb x norb)  – orbital angular momentum (real-harmonics
   !>                                     spdf basis; other lmax values are not yet
   !>                                     implemented and trigger an error stop)
   !>   S_x, S_y, S_z  (nb   x nb)    – S = (1/2) I_norb ⊗ σ  (computed for any norb)
   !---------------------------------------------------------------------------
   subroutine init_math_operators()

      integer :: i
      real(rp), dimension(3, 3) :: Lx_block, Ly_block, Lz_block
      real(rp), parameter :: sqrt_six = sqrt(6.0_rp), sqrt_five_half = sqrt(2.5_rp), sqrt_three_half = sqrt(1.5_rp)

      ! ---- Orbital angular momentum operators --------------------------------
      if (allocated(L_x)) deallocate(L_x, L_y, L_z)
      allocate(L_x(norb, norb), L_y(norb, norb), L_z(norb, norb))

      select case (lmax_basis)
      case (1)
         ! sp basis: s + p_x, p_y, p_z  (lmax=1, norb=4)
         L_x = czero
         L_y = czero
         L_z = czero

         ! Orbital block indices for p orbitals: 2..4 (1 = s)
         ! Real representation (p_x, p_y, p_z) — generators for l=1
         ! L_i (in cartesian real basis) given by (-i) * J_i where
         ! (J_x)_{jk} = [ [0,0,0],[0,0,-1],[0,1,0] ] etc.
         Lx_block = reshape((/0.0_rp, 0.0_rp, 0.0_rp, &
                              0.0_rp, 0.0_rp, -1.0_rp, &
                              0.0_rp, 1.0_rp, 0.0_rp/), (/3,3/))
         Ly_block = reshape((/0.0_rp, 0.0_rp, 1.0_rp, &
                              0.0_rp, 0.0_rp, 0.0_rp, &
                              -1.0_rp, 0.0_rp, 0.0_rp/), (/3,3/))
         Lz_block = reshape((/0.0_rp, -1.0_rp, 0.0_rp, &
                              1.0_rp, 0.0_rp, 0.0_rp, &
                              0.0_rp, 0.0_rp, 0.0_rp/), (/3,3/))

         L_x(2:4, 2:4) = Lx_block * (-i_unit)
         L_y(2:4, 2:4) = Ly_block * (-i_unit)
         L_z(2:4, 2:4) = Lz_block * (-i_unit)

         ! s orbital (index 1) has zero orbital angular momentum
         L_x(1, :) = czero; L_x(:, 1) = czero
         L_y(1, :) = czero; L_y(:, 1) = czero
         L_z(1, :) = czero; L_z(:, 1) = czero

      case (2, 3)
         ! spd basis: hardcoded real-harmonics matrix elements (lmax=2, norb=9); also the spd block at lmax=3
         L_x = czero
         L_y = czero
         L_z = czero
         L_x(1:9, 1:9) = reshape((/0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, &
                         0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, &
                         0.0_rp, 0.0_rp, 0.0_rp, -1.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, &
                         0.0_rp, 0.0_rp, 1.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, &
                         0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, -1.0_rp, 0.0_rp, 0.0_rp, &
                         0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, -1.0_rp, -sqrt_three, &
                         0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 1.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, &
                         0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 1.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, &
                         0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, sqrt_three, 0.0_rp, 0.0_rp, 0.0_rp/), &
                       (/9, 9/))*(-i_unit)
         L_y(1:9, 1:9) = reshape((/0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, &
                         0.0_rp, 0.0_rp, 0.0_rp, 1.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, &
                         0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, &
                         0.0_rp, -1.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, &
                         0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 1.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, &
                         0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, -1.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, &
                         0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, -1.0_rp, sqrt_three, &
                         0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 1.0_rp, 0.0_rp, 0.0_rp, &
                         0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, -sqrt_three, 0.0_rp, 0.0_rp/), &
                       (/9, 9/))*(-i_unit)
         L_z(1:9, 1:9) = reshape((/0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, &
                         0.0_rp, 0.0_rp, -1.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, &
                         0.0_rp, 1.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, &
                         0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, &
                         0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 2.0_rp, 0.0_rp, &
                         0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 1.0_rp, 0.0_rp, 0.0_rp, &
                         0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, -1.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, &
                         0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, -2.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, &
                         0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp/), &
                       (/9, 9/))*(-i_unit)
         if (lmax_basis == 3) then
            ! f block, canso order 10:fz3 11:fxz2 12:fyz2 13:fz(x2-y2) 14:fxyz 15:fx3 16:fy3 (normalised real harmonics):
            ! L = -i A with A real antisymmetric, A = r x grad applied to the f polynomials
            L_x(10:16, 10:16) = reshape([0.0_rp, 0.0_rp, -sqrt_six, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, &
                                         0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, -sqrt_five_half, 0.0_rp, 0.0_rp, &
                                         sqrt_six, 0.0_rp, 0.0_rp, sqrt_five_half, 0.0_rp, 0.0_rp, 0.0_rp, &
                                         0.0_rp, 0.0_rp, -sqrt_five_half, 0.0_rp, 0.0_rp, 0.0_rp, -sqrt_three_half, &
                                         0.0_rp, sqrt_five_half, 0.0_rp, 0.0_rp, 0.0_rp, sqrt_three_half, 0.0_rp, &
                                         0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, -sqrt_three_half, 0.0_rp, 0.0_rp, &
                                         0.0_rp, 0.0_rp, 0.0_rp, sqrt_three_half, 0.0_rp, 0.0_rp, 0.0_rp], &
                                        [7, 7], order=[2, 1])*(-i_unit)
            L_y(10:16, 10:16) = reshape([0.0_rp, sqrt_six, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, &
                                         -sqrt_six, 0.0_rp, 0.0_rp, sqrt_five_half, 0.0_rp, 0.0_rp, 0.0_rp, &
                                         0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, sqrt_five_half, 0.0_rp, 0.0_rp, &
                                         0.0_rp, -sqrt_five_half, 0.0_rp, 0.0_rp, 0.0_rp, sqrt_three_half, 0.0_rp, &
                                         0.0_rp, 0.0_rp, -sqrt_five_half, 0.0_rp, 0.0_rp, 0.0_rp, sqrt_three_half, &
                                         0.0_rp, 0.0_rp, 0.0_rp, -sqrt_three_half, 0.0_rp, 0.0_rp, 0.0_rp, &
                                         0.0_rp, 0.0_rp, 0.0_rp, 0.0_rp, -sqrt_three_half, 0.0_rp, 0.0_rp], &
                                        [7, 7], order=[2, 1])*(-i_unit)
            L_z(11, 12) = -i_unit
            L_z(12, 11) = i_unit
            L_z(13, 14) = -2.0_rp*i_unit
            L_z(14, 13) = 2.0_rp*i_unit
            L_z(15, 16) = -3.0_rp*i_unit
            L_z(16, 15) = 3.0_rp*i_unit
         end if
      case default
         write (*, '(a,i0)') 'init_math_operators: L_x/L_y/L_z not implemented for lmax=', lmax_basis
         error stop 'init_math_operators: only lmax=1-3 (sp/spd/spdf) are implemented for L operators'
      end select

      ! ---- Spin operators: S_k = (1/2) * I_norb ⊗ σ_k -----------------------
      if (allocated(S_x)) deallocate(S_x, S_y, S_z)
      allocate(S_x(nb, nb), S_y(nb, nb), S_z(nb, nb))
      S_x = czero
      S_y = czero
      S_z = czero

      do i = 1, norb
         ! S_z: +1/2 on spin-up diagonal, -1/2 on spin-down diagonal
         S_z(i, i)                  = cmplx( 0.5_rp, 0.0_rp, kind=rp)
         S_z(i + spin_off, i + spin_off) = cmplx(-0.5_rp, 0.0_rp, kind=rp)
         ! S_x: off-diagonal (I_norb ⊗ σ_x) / 2
         S_x(i, i + spin_off)       = cmplx(0.5_rp, 0.0_rp, kind=rp)
         S_x(i + spin_off, i)       = cmplx(0.5_rp, 0.0_rp, kind=rp)
         ! S_y: off-diagonal (I_norb ⊗ σ_y) / 2
         ! σ_y = [[0,-i],[i,0]]  →  S_y(up,dn) = -i/2,  S_y(dn,up) = +i/2, so [S_x, S_y] = +i S_z
         S_y(i, i + spin_off)       = cmplx(0.0_rp, -0.5_rp, kind=rp)
         S_y(i + spin_off, i)       = cmplx(0.0_rp,  0.5_rp, kind=rp)
      end do

   end subroutine init_math_operators

   !> Axis n and angle theta in [0, pi] of the proper part of the orthogonal matrix r (R = exp(theta [n]x)).
   subroutine rotation_axis_angle(r, theta, n)
      real(rp), intent(in) :: r(3, 3)
      real(rp), intent(out) :: theta, n(3)
      real(rp) :: rp3(3, 3), c, s
      integer :: i

      rp3 = r
      if (determinant(r) < 0.0_rp) rp3 = -r
      c = max(-1.0_rp, min(1.0_rp, 0.5_rp*(rp3(1, 1) + rp3(2, 2) + rp3(3, 3) - 1.0_rp)))
      theta = acos(c)
      n = [rp3(3, 2) - rp3(2, 3), rp3(1, 3) - rp3(3, 1), rp3(2, 1) - rp3(1, 2)]
      s = sqrt(sum(n**2))
      if (s > 1.0e-6_rp) then
         n = n/s
      else if (c > 0.0_rp) then
         theta = 0.0_rp
         n = [0.0_rp, 0.0_rp, 1.0_rp]
      else   ! half turn: R + 1 = 2 n n^T
         i = maxloc([rp3(1, 1), rp3(2, 2), rp3(3, 3)], 1)
         n = 0.5_rp*(rp3(:, i) + merge(1.0_rp, 0.0_rp, [1, 2, 3] == i))
         n = n/sqrt(sum(n**2))
      end if
   end subroutine rotation_axis_angle

   !> Orbital rotation matrix d (norb x norb) of the orthogonal matrix r in the basis of L_x, L_y, L_z: exp(-i theta n.L) for
   !> the proper part, times (-1)^l on each l block when det(r) < 0. For the real-harmonic blocks (s, p, d) it satisfies
   !> d Y(r0) = Y(r r0).
   subroutine orbital_rotation(r, d)
      real(rp), intent(in) :: r(3, 3)
      complex(rp), intent(out) :: d(norb, norb)
      complex(rp) :: a(norb, norb), work(3*norb)
      real(rp) :: theta, n(3), w(norb), rwork(3*norb)
      integer :: l, info
      external :: zheev

      call rotation_axis_angle(r, theta, n)
      a = n(1)*L_x + n(2)*L_y + n(3)*L_z
      call zheev('V', 'U', norb, a, norb, w, work, 3*norb, rwork, info)
      if (info /= 0) error stop 'orbital_rotation: zheev failed'
      d = matmul(a*spread(exp(-i_unit*theta*w), 1, norb), conjg(transpose(a)))
      if (determinant(r) < 0.0_rp) then
         do l = 0, lmax_basis
            d(l**2 + 1:(l + 1)**2, :) = real((-1)**l, rp)*d(l**2 + 1:(l + 1)**2, :)
         end do
      end if
   end subroutine orbital_rotation

   !> SU(2) matrix exp(-i theta n.sigma/2) of the proper part of the orthogonal matrix r.
   subroutine spin_rotation(r, s)
      real(rp), intent(in) :: r(3, 3)
      complex(rp), intent(out) :: s(2, 2)
      real(rp) :: theta, n(3)

      call rotation_axis_angle(r, theta, n)
      s = cos(0.5_rp*theta)*sigma_0 - i_unit*sin(0.5_rp*theta)*(n(1)*sigma_x + n(2)*sigma_y + n(3)*sigma_z)
   end subroutine spin_rotation

   !> Group average rho_(perm(i,k)) = 1/|G| sum_k U_k T_k[rho_i] U_k^dagger of per-site matrices rho(:, :, i) with two spin blocks
   !> of n = size(rho, 1)/2 real-harmonic orbitals. T_k is the identity, or for tr(k) the antiunitary i sigma_y K on the
   !> spin blocks: x_(st) -> e_s e_t conj(x_(s't')), s' the other spin, e = (+1, -1).
   subroutine group_average_dm(rho, perm, u, tr)
      complex(rp), intent(inout) :: rho(:, :, :)
      integer, intent(in) :: perm(:, :)
      complex(rp), intent(in) :: u(:, :, :)
      logical, intent(in) :: tr(:)
      complex(rp) :: avg(size(rho, 1), size(rho, 2), size(rho, 3)), x(size(rho, 1), size(rho, 2))
      integer :: k, i, n

      n = size(rho, 1)/2
      avg = czero
      do k = 1, size(u, 3)
         do i = 1, size(rho, 3)
            x = rho(:, :, i)
            if (tr(k)) then
               x(1:n, 1:n) = conjg(rho(n + 1:, n + 1:, i))
               x(n + 1:, n + 1:) = conjg(rho(1:n, 1:n, i))
               x(1:n, n + 1:) = -conjg(rho(n + 1:, 1:n, i))
               x(n + 1:, 1:n) = -conjg(rho(1:n, n + 1:, i))
            end if
            avg(:, :, perm(i, k)) = avg(:, :, perm(i, k)) + matmul(u(:, :, k), matmul(x, conjg(transpose(u(:, :, k)))))
         end do
      end do
      rho = avg/real(size(u, 3), rp)
   end subroutine group_average_dm

   !> Factorial function by Ivan Miranda (17.09.2023)
   !> This function takes factorial(n<0) = 0, as necessary for
   !> calculating the Wigner-3j symbol. If you want the conventional
   !> definition, just use the built-in function gamma.
   function fact(n) result(f)
      !
      implicit none
      !
      real(rp), intent(in) :: n
      real(rp) :: f
      !
      if (n .lt. 0) then
         f = 0.0_rp
      else
         f = gamma(n + 1.0_rp)
      end if

   end function fact

   !> Regular double factorial function by Ivan Miranda (18.09.2023)
   !> Can accept real arguments.
   function factorial2(n) result(f)
      !
      implicit none
      !
      real(rp), intent(in) :: n
      real(rp) :: f
      !
      ! Local variables
      real(rp) :: exponent
      !
      exponent = 0.25_rp*(1.0_rp - cos(pi*n))
      f = ((2.0_rp/pi)**(exponent))*(2.0_rp**(n/2.0_rp))*gamma((n/2.0_rp) + 1.0_rp)

   end function factorial2

   !> Calculates the Wigner-3j symbol for the integers (j1, j2, j3, m1, m2, m3)
   !> Implemented by Ivan Miranda (17.09.2023)
   !> Computed here using the Racah formula.
   function wigner3j(j1, j2, j3, m1, m2, m3) result(w)
      !
      implicit none
      !
      integer, intent(in) :: j1, j2, j3, m1, m2, m3
      real(rp) :: w ! final result
      !
      ! Local variables
      integer :: N, K, i
      integer, dimension(3) :: array1, array2
      real(rp) :: part1, part2, part3
      real(rp) :: temp1, temp2, temp3, temp4, temp5, temp6, temp7, temp8
      !

      array1(1) = 0; array1(2) = (j2 - j3 - m1); array1(3) = (j1 - j3 + m2)
      array2(1) = (j1 + j2 - j3); array2(2) = (j1 - m1); array2(3) = (j2 + m2)

      K = maxval(array1)
      N = minval(array2)

      part3 = 0.0_rp

      if ((m1 + m2 + m3) .ne. 0) then
         w = 0.0_rp
      else
         temp1 = fact(1.0_rp*real(j1 + j2 - j3))
         temp2 = fact(1.0_rp*real(j1 - j2 + j3))
         temp3 = fact(1.0_rp*real(j2 + j3 - j1))
         temp4 = fact(1.0_rp*real(j1 + j2 + j3 + 1))
         part1 = real((cmone)**(cone*real(j1 - j2 - m3)))*sqrt(temp1*temp2*temp3/temp4)
         temp5 = fact(1.0_rp*real(j1 - m1))*fact(1.0_rp*real(j1 + m1))*fact(1.0_rp*real(j2 - m2))
         temp6 = fact(1.0_rp*real(j2 + m2))*fact(1.0_rp*real(j3 - m3))*fact(1.0_rp*real(j3 + m3))
         part2 = sqrt(temp5*temp6)
         do i = K, N
            temp7 = fact(1.0_rp*real(i))*fact(1.0_rp*real(j1 + j2 - j3 - i))*fact(1.0_rp*real(j1 - m1 - i))
            temp8 = fact(1.0_rp*real(j2 + m2 - i))*fact(1.0_rp*real(j3 - j2 + m1 + i))*fact(1.0_rp*real(j3 - j1 - m2 + i))
            part3 = part3 + real((cmone)**(cone*real(i)))*(1.0_rp/(temp7*temp8))
         end do
         w = part1*part2*part3
      end if

   end function wigner3j

   !> Computes the Gaunt coefficients using the Cruzan-Racah expression
   !> More about: Didier Sébilleau 1998 J. Phys. A: Math. Gen. 31 7157
   !> Implemented by Ivan Miranda on 17.09.2023
   function gaunt(l1, l2, l3, m1, m2, m3) result(g)
      !
      implicit none
      !
      integer, intent(in) :: l1, l2, l3, m1, m2, m3
      real(rp) :: g
      !
      ! Local Variables
      real(rp) :: part1, part2, part3
      real(rp) :: temp1

      part1 = wigner3j(l1, l2, l3, 0, 0, 0)
      part2 = wigner3j(l1, l2, l3, m1, m2, m3)

      temp1 = (2.0_rp*real(l1) + 1.0_rp)*(2.0_rp*real(l2) + 1.0_rp)*(2.0_rp*real(l3) + 1.0_rp)
      part3 = sqrt(temp1/four_pi)

      g = part1*part2*part3

   end function gaunt

   !> Computes the Gaunt coefficients, but for real spherical harmonics
   !> Uses Eqs. of Homeier, Journal of Molecular Structure (Theochem) 368 (1996) 31-37
   !> Implemented by Ivan Miranda on 17.09.2023
   !> Assumes the order u1 >= u2 >= u3
   function realgaunt_ord(l1, l2, l3, u1, u2, u3) result(g)
      !
      implicit none
      !
      integer, intent(in) :: l1, l2, l3, u1, u2, u3
      complex(rp) :: g
      !
      ! Local Variables
      complex(rp) :: factor
      !
      factor = (1.0_rp/sqrt(2.0_rp))*cone
      if ((u1 .gt. 0) .and. (u2 .gt. 0) .and. (u3 .gt. 0)) then
         if ((u2 + u3) .eq. u1) then
            g = factor*((cmone)**(cone*u1))*gaunt(l1, l2, l3, -u1, u2, u3)
         else if ((u1 + u3) .eq. u2) then
            g = factor*((cmone)**(cone*u2))*gaunt(l1, l2, l3, u1, -u2, u3)
         else if ((u1 + u2) .eq. u3) then
            g = factor*((cmone)**(cone*u3))*gaunt(l1, l2, l3, u1, u2, -u3)
         else
            g = czero
         end if
      else if ((u1 .gt. 0) .and. (u2 .lt. 0) .and. (u3 .lt. 0)) then
         if ((u1 + u3) .eq. u2) then
            g = factor*((cmone)**(cone*u3))*gaunt(l1, l2, l3, u1, -u2, u3)
         else if ((u1 + u2) .eq. u3) then
            g = factor*((cmone)**(cone*u2))*gaunt(l1, l2, l3, u1, u2, -u3)
         else if ((u1 + u2 + u3) .eq. 0) then
            g = factor*((cmone)**(cone*u1 + cone))*gaunt(l1, l2, l3, u1, u2, u3)
         else
            g = czero
         end if
      else if ((u3 .eq. 0) .and. (u1 .eq. u2) .and. (u1 .gt. 0)) then
         g = ((cmone)**(cone*u1))*gaunt(l1, l2, l3, u1, -u1, 0)*cone
      else if ((u1 .eq. 0) .and. (u2 .eq. u3) .and. (u3 .lt. 0)) then
         g = ((cmone)**(cone*u2))*gaunt(l1, l2, l3, 0, u2, -u2)*cone
      else if ((u1 .eq. 0) .and. (u2 .eq. 0) .and. (u3 .eq. 0)) then
         g = gaunt(l1, l2, l3, 0, 0, 0)*cone
      else
         g = czero
      end if

   end function realgaunt_ord

   !> Computes the Gaunt coefficients, but for real spherical harmonics
   !> Considering any order of u1, u2, u3 and the symmetry properties
   !> of the gaunt function
   !> Implemented by Ivan Miranda
   function realgaunt(l1, l2, l3, u1, u2, u3) result(g)
      !
      implicit none
      !
      integer, intent(in) :: l1, l2, l3, u1, u2, u3
      complex(rp) :: g
      !
      if ((u1 .ge. u2) .and. (u2 .ge. u3)) then
         g = realgaunt_ord(l1, l2, l3, u1, u2, u3)
      else if ((u1 .ge. u3) .and. (u3 .ge. u2)) then
         g = realgaunt_ord(l1, l3, l2, u1, u3, u2)
      else if ((u2 .ge. u1) .and. (u1 .ge. u3)) then
         g = realgaunt_ord(l2, l1, l3, u2, u1, u3)
      else if ((u2 .ge. u3) .and. (u3 .ge. u1)) then
         g = realgaunt_ord(l2, l3, l1, u2, u3, u1)
      else if ((u3 .ge. u1) .and. (u1 .ge. u2)) then
         g = realgaunt_ord(l3, l1, l2, u3, u1, u2)
      else if ((u3 .ge. u2) .and. (u2 .ge. u1)) then
         g = realgaunt_ord(l3, l2, l1, u3, u2, u1)
      end if

   end function realgaunt

   !> The generalized Newton binomial factor
   !> Supports n as a real number, and it is well defined for k>=0
   !> Implemented by Ivan Miranda on 20.09.2023
   function genew(n, k) result(b)
      !
      implicit none
      !
      integer, intent(in) :: k
      real(rp), intent(in) :: n
      real(rp) :: b
      !
      ! Local Variables
      integer :: i
      real(rp) :: numerator, denominator
      !
      numerator = 1.0_rp
      denominator = 1.0_rp
      !
      do i = 0, (k - 1)
         numerator = numerator*(n - 1.0_rp*i)
         denominator = denominator*(1.0_rp*(k - i))
      end do

      b = numerator/denominator

   end function genew

   !> Calculate the associated Legendre polynomials Plm
   !> Implemented by Ivan Miranda on 20.09.2023
   !> Without the factor (-1)^m in the front
   function associated_lp(x, l, m) result(a)
      !
      implicit none
      !
      real(rp), intent(in) :: x
      integer, intent(in) :: l, m
      real(rp) :: a
      !
      ! Local Variables
      integer :: i, new_l, new_m
      real(rp) :: part1, part2, part3
      real(rp) :: temp1, temp2, temp3
      !
      if (abs(m) .gt. abs(l)) then
         a = 0.0_rp
      else
         part1 = 0.0_rp
         new_l = l
         new_m = m
         if (l .lt. 0) then; new_l = abs(l) - 1; end if
         if (m .lt. 0) then; new_m = abs(m); end if
         do i = new_m, new_l
            temp1 = gamma(1.0_rp*i + 1.0_rp)/gamma(1.0_rp*(i - new_m) + 1.0_rp)
            temp2 = x**(1.0_rp*(i - new_m))
            temp3 = genew(0.5_rp*(new_l + i - 1), new_l)*genew(1.0_rp*new_l, i)
            part1 = part1 + (temp1*temp2*temp3)
         end do
         part2 = (2.0_rp**(1.0_rp*new_l))
         part3 = (1.0_rp - x**(2.0_rp))**(0.5_rp*new_m)
         a = part1*part2*part3
         if (m .lt. 0) then
            a = a*(gamma(1.0_rp*(new_l - new_m) + 1.0_rp)/gamma(1.0_rp*(new_l + new_m) + 1.0_rp))
            a = a*real((cmone)**(cone*new_m))
         end if
      end if

   end function associated_lp

   !> Computes the complex spherical harmonics
   !> for a given unit vector in cartesian coordinates (v_x, v_y, v_z)
   !> (if the vector is not unitary, the function forces it)
   !> Implemented by Ivan Miranda on 20.09.2023
   function complex_spharm(v, l, m) result(s)
      !
      implicit none
      !
      integer, intent(in) :: l, m
      real(rp), dimension(3), intent(in) :: v ! Input in cartesian coordinates (vx, vy, vz)
      complex(rp) :: s
      !
      ! Local Variables
      real(rp), dimension(3) :: unit_v, unit_sph
      real(rp) :: temp1, temp2
      complex(rp) :: part1, part2, part3
      !
      if (abs(norm2(v)) .eq. 0) then
         unit_sph(:) = 0.0_rp
      else
         unit_v(1) = v(1)/norm2(v)
         unit_v(2) = v(2)/norm2(v)
         unit_v(3) = v(3)/norm2(v)
         unit_sph = cart2sph(unit_v)
      end if

      temp1 = (2.0_rp*l + 1.0_rp)/(four_pi)
      temp2 = gamma(1.0_rp*(l - m) + 1.0_rp)/gamma(1.0_rp*(l + m) + 1.0_rp)
      part1 = real((cmone)**(cone*m))*sqrt(temp1*temp2)*cone
      part2 = associated_lp(cos(unit_sph(2)), l, m)*cone
      part3 = zexp(i_unit*1.0_rp*m*unit_sph(3))

      s = part1*part2*part3*unit_sph(1)

   end function complex_spharm

   !> Computes the real spherical harmonics (orbitals)
   !> for a given unit vector in cartesian coordinates (v_x, v_y, v_z)
   !> (if the vector is not unitary, the function forces it)
   !> Implemented by Ivan Miranda on 21.09.2023
   function real_spharm(v, l, m) result(s)
      !
      implicit none
      !
      integer, intent(in) :: l, m
      real(rp), dimension(3), intent(in) :: v ! same as for the complex spherical harmonics
      real(rp) :: s
      !
      ! Local Variables
      complex(rp) :: temp1
      !
      if (m .lt. 0) then
         temp1 = complex_spharm(v, l, abs(m))
         s = sqrt(2.0_rp)*real((cmone)**(cone*m))*aimag(temp1)
      else if (m .eq. 0) then
         s = real(complex_spharm(v, l, 0))
      else
         temp1 = complex_spharm(v, l, m)
         s = sqrt(2.0_rp)*real((cmone)**(cone*m))*real(temp1)
      end if

   end function real_spharm

   !> Computes the operator C^1_q = sqrt(4*pi/3)Y_1q
   !> Implemented by Ivan Miranda on 05.12.2026
   function dipole_angular(l_final, m_final, l_initial, m_initial, q) result(value)
      !
      implicit none
      !
      integer, intent(in) :: l_initial, l_final, m_initial, m_final, q
      complex(rp) :: value
      !
      value = angular_parity(m_initial + m_final)*sqrt(four_pi/3.0_rp)*&
              complex_gaunt(l_final, m_final, 1, q, l_initial, m_initial)
      !        
   end function dipole_angular

   !> -------------- Beginning of the Slater-integral block of functions --------------------
   !> The next two functions deal with the question for the bare Slater integrals (R^k):
   !> how can we ensure that the integrals are converged without input of r-mesh, distance, etc, from 
   !> the user in all cases? The functions, thus, compose a kind of "automatic"
   !> code for computing the Slater integrals with machine precision in all cases.
   !> The maximum radius is first fixed as the radius of the atomic sphere (R_ASA),
   !> due to the atomic sphere approximation and the lack of intersticial space
   !> (this is an initial choice of methodology, which can be verified)
   !> Implemented by Ivan Miranda on the first weeks of Dec. 2026 (both)
   !> Based on the equation (A6) of PRB 109, 115126 (2024) - these constitute a
   !> unified set of functions for such calculation.
   !> Here, rho_ab = u_a*u_b, with u=r*R.
   !> With radii in bohr and normalized orbitals the result is in Hartree.

   !> This first function (slater_rk_mesh) divides the domain in two triangles.
   !> Meaning that the original Slater integral,
   !> R^k[A,B] = int_0^R dr int_0^R dr' A(r)B(r')*(min(r,r')^k/max(r,r')^(k+1))
   !> is conveniently written as
   !> R^k[A,B] = int_0^R dr/r [A(r)I_B(r)+B(r)I_A(r)], where 
   !> I_X(r) = int_0^r X(r')(r'/r)^k dr', for X = (A,B)
   !> This is interesting because in this way, I_X are accumulated moments, 
   !> and the integration becomes O(N) instead of O(N^2) (double integral)
   !> By Ivan Miranda
   function slater_rk_mesh(k, r, drdi, ab, cd) result(rk)
      !
      use radial_ground_state_mod, only: radial_simpson_weight
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      implicit none
      !
      integer, intent(in) :: k ! the order of the Slater integral
      real(rp), intent(in) :: r(:) ! the radial mesh
      real(rp), intent(in) :: drdi(:) ! the gradient dr/di
      real(rp), intent(in) :: ab(:), cd(:) ! the functions rho_ab and rho_cd
      !real(rp), intent(out) :: radius_sensitivity ! computes the sensitivity of rk due to the truncation
      real(rp) :: rk ! The result
      !
      ! Local Variables
      real(rp) :: moment(2), moment_corr(2), panel(2), rk_corr
      real(rp) :: left(2), middle(2), right(2)
      real(rp) :: left_scale, mid_scale, outer_weight
      integer :: n, i, outer_i, outer_n, simpson_n
      !
      n = size(r)

      ! Check for some possible problems
      if (k<0 .or. n<5 .or. mod(n,2)==0) then
         error stop 'slater_rk_mesh function: wrong definition of k or n.'
      end if
      if (size(drdi).ne.n .or. size(ab).ne.n .or. size(cd).ne. n) then
         error stop 'slater_rk_mesh function: expected size of drdi or ab or cd does not coincide with n.'
      end if
      if (.not. all(ieee_is_finite(r)) .or. .not. all(ieee_is_finite(drdi)) .or. &
         .not. all(ieee_is_finite(ab)) .or. .not. all(ieee_is_finite(cd))) then
         error stop 'slater_rk_mesh function: input is not finite.'
      end if
      if (r(1).ne.0 .or. ab(1).ne.0 .or. cd(1).ne.0) then
         error stop 'slater_rk_mesh function: initial values of r, ab, or cd not zero at the origin.'
      end if
      if (any(r(2:)<=r(:n-1)).or.any(drdi<=0)) then
         error stop 'slater_rk_mesh function: r(:) not strictly increasing.'
      end if

      ! Outer mesh (radial points 1, 3, 5, ..., n)
      outer_n = (n-1)/2 + 1
      simpson_n = outer_n
      if (mod(outer_n,2)==0) then
         simpson_n = outer_n - 3 ! just in case simpson_n is even
      end if

      rk = 0.0_rp
      rk_corr = 0.0_rp
      moment = 0.0_rp
      moment_corr = 0.0_rp
      left = 0.0_rp
      do i = 3, n, 2
         middle = drdi(i-1)*[ab(i-1),cd(i-1)]
         right = drdi(i)*[ab(i),cd(i)]
         left_scale = 1.0_rp
         mid_scale = 1.0_rp
         if (k>0) then
            left_scale = (r(i-2)/r(i))**k
            mid_scale = (r(i-1)/r(i))**k
         end if
         panel = (left_scale*left + 4.0_rp*mid_scale*middle + right)/3.0_rp
         moment = left_scale*moment
         moment_corr = left_scale*moment_corr
         call add_term(moment, moment_corr, panel)
         outer_i = (i-1)/2 + 1
         outer_weight = 0.0_rp
         if (outer_i<=simpson_n) then
            outer_weight = 2.0_rp*radial_simpson_weight(outer_i, simpson_n)
         end if
         if (simpson_n<outer_n .and. outer_i>=simpson_n) then
            outer_weight = outer_weight + merge(0.75_rp,2.25_rp,outer_i==simpson_n .or. outer_i==outer_n)
         end if
         call add_term(rk, rk_corr, outer_weight*(right(1)*moment(2)+right(2)*moment(1))/r(i))
      left = right
      end do

   contains

      pure elemental subroutine add_term(total, corr, term)
         real(rp), intent(inout) :: total, corr
         real(rp), intent(in) :: term
         real(rp) :: y,s

         y = term - corr
         s = total + y
         corr = (s-total) - y
         total = s
      end subroutine add_term

   end function slater_rk_mesh

   !> This second subroutine (slater_rk_converged) deals with the convergence problem of the 
   !> Slater integrals. Here, instead of using the "original" radial mesh from the 
   !> self-consistent calculation and assuming this is sufficient to converge R^k,
   !> this function tests the convergence automatically.
   !> This function uses the typical mesh for LMTO methods: ri = b*(exp(a*(i-1))-1), 
   !> for i = 1,...,N (where N is the maximum number of points).
   !> By Ivan Miranda
   subroutine slater_rk_converged(k, r_max, b, n0, get_products, rk, delta, &
                               n_used, info, rtol, atol, max_points)
      !
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quite_nan
      implicit none
      intrinsic :: epsilon
      !
      integer, intent(in) :: k, n0
      real(rp), intent(in) :: r_max, b
      real(rp), intent(out) :: rk, delta
      integer, intent(out) :: n_used, info
      real(rp), intent(in), optional :: rtol, atol
      integer, intent(in), optional :: max_points
      !
      ! Local Variables
      real(rp), allocatable :: r(:), drdi(:), ab(:), cd(:)
      real(rp) :: tol_r, tol_a, a, t, value
      integer :: n, i, limit, consecutive, ierr
      !
      interface
         subroutine get_products(r, a, b, ab, cd, ierr)
            import :: rp
            real(rp), intent(in) :: r(:), a, b
            real(rp), intent(out) :: ab(:), cd(:)
            integer, intent(out) :: ierr
         end subroutine get_products
      end interface
      !
      rk = ieee_value(0.0_rp, ieee_quiet_nan)
      delta = rk
      n_used = 0
      info = 3
      tol_r = 64.0_rp*epsilon(1.0_rp)
      tol_a = 1.0e-14_rp
      limit = 1048577
      if (present(rtol)) tol_r = rtol
      if (present(atol)) tol_a = atol
      if (present(max_points)) limit = max_points

      ! Check for some possible problems
      if (.not. all(ieee_is_finite([r_max, b, tol_r, tol_a]))) then
         error stop 'slater_rk_converged function: input is not finite.'
      end if
      if (k < 0 .or. r_max <= 0 .or. b <= 0) then
         error stop 'slater_rk_converged function: wrong definition of k, r_max and/or b.'
      end if
      if (tol_r < 0 .or. tol_a < 0) then
         error stop 'slater_rk_converged function: tolerances are negative.'
      end if
      if (n0 < 5 .or. mod(n0,2) == 0 .or. n0 > limit) then
         error stop 'slater_rk_converged function: too small number of points (n0), or even, or too large (n0 > limit)'
      end if

      n = n0
      consecutive = 0
      do
         allocate(r(n), drdi(n), ab(n), cd(n), stat=ierr)
         if (ierr /= 0) then
            info = 1
            return
         end if
         a = log(1.0_rp + r_max/b)/real(n-1,rp)
         do i = 1, n
            t = 0.5_rp*a*real(i-1,rp)
            r(i) = b*(2.0_rp*sinh(t))*exp(t)
         end do
         r(n) = r_max
         drdi = a*(r+b)
         if (.not. all(ieee_is_finite(r)) .or. .not. all(ieee_is_finite(drdi))) then
            error stop 'slater_rk_converged function: r or drdi have non-finite terms'
         end if
         if (any(r(2:)<=r(:n-1)).or.any(drdi<=0)) then
            error stop 'slater_rk_converged function: r(:) not strictly increasing.'
         end if
         call get_products(r, a, b, ab, cd, ierr)
         info = 2
         if (ierr.neq.0) return
         if (.not. all(ieee_is_finite(ab)) .or. .not. all(ieee_is_finite(cd))) return
         if (ab(1).neq.0.0_rp .or. cd(1).neq.0.0_rp) return
         info = 3  
         value = slater_rk_mesh(k, r, drdi, ab, cd)
         deallocate(r, drdi, ab, cd)
         if (.not. ieee_is_finite(value)) then
            error stop 'slater_rk_converged function: slater_rk_mesh returned a non-finite value.'
         end if
         if (n_used > 0) then
            delta = abs(value-rk)
            if (delta <= max(tol_a, tol_r*abs(value))) then
               consecutive = consecutive + 1
            else
               consecutive = 0
            end if
         end if
         rk = value
         n_used = n
         if (consecutive >= 2) then
            info = 0
            return
         end if
         if (n-1>(limit-1)/2) then
            info = 1
            return
         end if
         n = n + (n-1)
      end do

   end subroutine slater_rk_converged

   !> These next subroutines are the splines (cubic Hermite) to interpolate the functions rho_ab=ua*ub, and rho_cd=uc*ud
   !> - derivative_point_ri: calculates the derivative of the large radial component u'(r) using the information from the atomic part of the code
   !> Example of use for the derivative_point_ri: uprime(2:NR) = derivative_point_ri(G(2:NR, 1), G(2:NR, 2), E, atom%element%atomic_number, ROFI(2:NR), C, V(2:NR, I), L)
   !> - hermite_cubic_value: evaluates a Hermite cubic polynomial
   !> By Ivan Miranda

   !> The next function deals with the derivative of the radial function u'(r), which
   !> necessary for the interpolation via cubic Hermite spline.
   !> The derivative uses the formulas already implemented in the atomic part of the code
   !> The origin (when ri = 0) is treated separately.
   !> By Ivan Miranda
   pure elemental function derivative_point_ri(u, f, E, Z, ri, C, V, ell) result(uprime)
      !
      use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
      implicit none
      !
      integer, intent(in) :: ell ! the orbital angular moment
      real(rp), intent(in) :: u ! the large radial component
      real(rp), intent(in) :: f ! the small radial component
      real(rp), intent(in) :: E ! Energy
      real(rp), intent(in) :: Z ! Z atomic number
      real(rp), intent(in) :: ri ! the radial coordinate of interest
      real(rp), intent(in) :: C ! speed of light in Rydberg units (usually C = 274.074)
      real(rp), intent(in) :: V ! Radial potential at ri
      real(rp) :: uprime
      !
      ! Local Variables
      real(rp) :: tmc, s2
      !
      if (ri < 0.0_rp .or. C <= 0.0_rp .or. ell < 0) then
         uprime = ieee_value(0.0_rp, ieee_quiet_nan)
         return
      end if
      if (ri > 0.0_rp) then
         tmc = C + (E + 2.0_rp*Z/ri - V)/C
         uprime = u/ri + tmc*f
      else
         if (Z < 0.9_rp) then 
            s2 = (ell + 1.0_rp)**2
         else
            s2 = ell*(ell + 1.0_rp) + 1.0_rp - (2.0_rp*Z/C)**2
         end if
         if (s2 > 1.0_rp) then
            uprime = 0.0_rp
         else
            uprime = ieee_value(0.0_rp, ieee_quiet_nan)
         end if
         return
      end if 
   end function derivative_point_ri

   !> This next function evaluate the cubic polynomial in Hermite form and the first derivative in all points
   !> By Ivan Miranda
   subroutine hermite_cubic_value(x1, x2, f1, f2, d1, d2, nv, xv, fv, dv, nex, ierr)
      !
      implicit none
      !
      integer, intent(in) :: nv ! number of points for evaluation (error return if nv<1)
      real(rp), intent(in) :: x1, f1, d1 ! the left endpoint, function value and local derivative
      real(rp), intent(in) :: x2, f2, d2 ! the right endpoint, function value and local derivative
      real(rp), dimension(*), intent(in) :: xv ! the points at which the Hermite cubic is to be evaluated. if the points are outside the interval [x1,x2], returns error.
      real(rp), dimension(*), intent(out) :: fv ! array of values of the cubic function defined by the other variables (x1, x2, ...)
      real(rp), dimension(*), intent(out) :: dv ! arrays of values of the first derivative of the same function at the points xv
      integer, intent(out) :: nex(2) ! array indicating the number of evaluation points. nex(1) -> left of the interval; nex(2) -> right of the interval
      integer, intent(out) :: ierr ! error flag. if ierr = 0 : no errors; ierr = 1 : an error
      !
      ! Local Variables
      integer :: i
      real(rp) :: h, xmi, xma, delta, dd1, dd2, cc, ccc, x
      !
      ierr = 0
      if (nv<1) then 
         ierr = 1
         error stop 'hermite_cubic_value function: wrong number of points for evaluation.'
      end if
      h = x2 - x1
      if (h == 0.0_rp) then
         ierr = 1
         error stop 'hermite_cubic_value function: interval endpoints equal (x1 = x2).'
      end if
      nex = 0
      xmi = min(0.0_rp, h)
      xma = max(0.0_rp, h)
      delta = (f2 - f1)/h
      dd1 = (d1 - delta)/h
      dd2 = (d2 - delta)/h
      cc = -(2.0_rp*dd1 + dd2)
      ccc = (dd1 + dd2)/h
      do i = 1, nv
         x = xv(i) - x1
         fv(i) = f1 + x*(d1 + x*(cc + x*ccc))
         dv(i) = d1 + x*(2.0_rp*cc + x*(3.0_rp*ccc))
         if (x<xmi) nex(1) = nex(1) + 1
         if (x>xma) nex(2) = nex(2) + 1
      end do
   end subroutine hermite_cubic_value

   !> This next subroutine evaluates a piecewise cubic Hermite function and
   !> its first derivative at an array of points. 
   !> By Ivan Miranda
   subroutine hermite_evaluator(n, x, f, d, inccfd, skip, nv, xv, fv, dv, ierr)
      !
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      implicit none
      !
      integer, intent(in) :: n ! number of data points
      integer, intent(in) :: inccfd ! increment between successive values of f and d
      integer, intent(in) :: nv ! number of evaluation points
      integer, intent(out) :: ierr ! 0 if successful, 1 otherwise. Use fv and dv only if ierr = 0
      real(rp), intent(in) :: x(n) ! strictly increasing array of data points
      real(rp), intent(in) :: f(inccfd,n) ! function values in f(1,i)
      real(rp), intent(in) :: d(inccfd,n) ! derivatives df/dx in d(1,i)
      real(rp), intent(in) :: xv(nv) ! evaluation points in [x(1),x(n)], in any order
      real(rp), intent(out) :: fv(nv) ! values of the piecewise cubic Hermite function
      real(rp), intent(out) :: dv(nv) ! first derivatives with respect to x
      logical, intent(inout) :: skip ! set to .false. on the first call and whenever n or x changes
      !
      ! Local Variables
      integer :: i, il, ir, im, j, jf
      real(rp) :: h, delta, dd1, dd2, cc, ccc, t
      logical :: ordered
      !
      ! Check for some possible problems. Only the check of the original mesh can be skipped
      ierr = 1
      if (n < 2 .or. inccfd < 1 .or. nv < 1) return
      if (.not. skip) then
         if (.not. all(ieee_is_finite(x))) return
         if (any(x(2:n) <= x(1:n-1))) return
         skip = .true.
      end if
      if (.not. all(ieee_is_finite(f(1,:)))) return
      if (.not. all(ieee_is_finite(d(1,:)))) return
      if (.not. all(ieee_is_finite(xv))) return
      if (any(xv < x(1) .or. xv > x(n))) return
      !
      ! The radial meshes are usually ordered. Repeated evaluation points are allowed
      ordered = all(xv(2:nv) >= xv(1:nv-1))
      jf = 1
      ir = 2
      do while (jf <= nv)
         if (ordered) then
            ! Move to the next interval only when necessary
            do while (ir < n)
               if (xv(jf) <= x(ir)) exit
               ir = ir + 1
            end do
         else
            ! For unordered points use a binary search, keeping the original order
            il = 1
            ir = n
            do while (ir - il > 1)
               im = il + (ir - il)/2
               if (xv(jf) <= x(im)) then
                  ir = im
               else
                  il = im
               end if
            end do
         end if
         !
         ! All points from jf to j-1 belong to the same interval
         j = jf + 1
         do while (j <= nv)
            if (xv(j) > x(ir) .or. xv(j) < x(ir-1)) exit
            j = j + 1
         end do
         !
         ! Calculate the coefficients only once for all the points of this interval
         il = ir - 1
         h = x(ir) - x(il)
         if (h <= 0.0_rp .or. .not. ieee_is_finite(h)) return
         delta = (f(1,ir) - f(1,il))/h
         dd1 = (d(1,il) - delta)/h
         dd2 = (d(1,ir) - delta)/h
         cc = -(2.0_rp*dd1 + dd2)
         ccc = (dd1 + dd2)/h
         if (.not. ieee_is_finite(cc) .or. .not. ieee_is_finite(ccc)) return
         !
         ! Evaluate the cubic and its derivative in Horner form
         do i = jf, j-1
            t = xv(i) - x(il)
            fv(i) = f(1,il) + t*(d(1,il) + t*(cc + t*ccc))
            dv(i) = d(1,il) + t*(2.0_rp*cc + t*(3.0_rp*ccc))
            ! Keep the original data at the right endpoint as well
            if (xv(i) == x(ir)) then
               fv(i) = f(1,ir)
               dv(i) = d(1,ir)
            end if
         end do
         jf = j
      end do
      ierr = 0
   end subroutine hermite_evaluator
   !> -------------- End of the Slater-integral block of functions --------------------

   !> Vector cross product
   function cross_product(v1, v2) result(v3)
      real(rp), dimension(:), intent(in) :: v1, v2
      real(rp), dimension(3) :: v3

      v3(1) = v1(2)*v2(3) - v1(3)*v2(2)
      v3(2) = v1(3)*v2(1) - v1(1)*v2(3)
      v3(3) = v1(1)*v2(2) - v1(2)*v2(1)
   end function cross_product

   !> Normalize a vector
   function normalize(v1) result(v2)
      real(rp), dimension(3), intent(in) :: v1
      real(rp), dimension(3) :: v2
      real(rp) :: norm
      norm = norm2(v1)
      v2(:) = v1(:)/norm
   end function normalize

   !> Euler-Rodrigues rotation
   function erodrigues(v1, axis, phi) result(v2)
      real(rp), dimension(3), intent(in) :: v1, axis
      real(rp), intent(in) :: phi
      real(rp), dimension(3) :: v2, norm
      real(rp), dimension(3, 3) :: matrix
      real(rp) :: a, b, c, d

      norm = normalize(axis)
      a = cos(phi/2)
      b = norm(1)*sin(phi/2)
      c = norm(2)*sin(phi/2)
      d = norm(3)*sin(phi/2)
      matrix(1, 1) = a**2 + b**2 - c**2 - d**2
      matrix(1, 2) = 2*(b*c - a*d)
      matrix(1, 3) = 2*(b*d + a*c)
      matrix(2, 1) = 2*(b*c + a*d)
      matrix(2, 2) = a**2 + c**2 - b**2 - d**2
      matrix(2, 3) = 2*(c*d - a*b)
      matrix(3, 1) = 2*(b*d - a*c)
      matrix(3, 2) = 2*(c*d + a*b)
      matrix(3, 3) = a**2 + d**2 - b**2 - c**2
      v2(:) = matmul(matrix, v1)

   end function erodrigues

   !> Matrix determinant
   function determinant(m) result(d)
      real(rp), dimension(3, 3), intent(in) :: m
      real(rp) :: d
      real(rp), dimension(3) :: v1, v2, v3

      v1(:) = m(1, :)
      v2(:) = m(2, :)
      v3(:) = m(3, :)

      d = dot_product(v1, cross_product(v2, v3))

   end function determinant

   !> Distance between two positions
   function distance(v1, v2) result(d)
      real(rp), dimension(3), intent(in) :: v1, v2
      real(rp), dimension(3) :: v3
      real(rp) :: d

      v3(1) = v1(1) - v2(1)
      v3(2) = v1(2) - v2(2)
      v3(3) = v1(3) - v2(3)

      d = sqrt(v3(1)**2 + v3(2)**2 + v3(3)**2)

   end function distance

   !> Angle between two vectors, in radians
   function angle(v1, v2) result(d)
      real(rp), dimension(3), intent(in) :: v1, v2
      real(rp) :: d
      real(rp) :: c, nprod

      nprod = norm2(v1)*norm2(v2)
      if (nprod <= TINY(1.0_rp)) then
         d = 0.0_rp
      else
         c = dot_product(v1, v2)/nprod
         c = MAX(-1.0_rp, MIN(1.0_rp, c))
         d = acos(c)
      end if

   end function angle

   !> Vector position between two atoms
   function pos(v1, v2) result(v3)
      real(rp), dimension(3), intent(in) :: v1, v2
      real(rp), dimension(3) :: v3

      v3(:) = v1(:) - v2(:)

   end function pos

   !> Matrix inverse
   function inverse(m1) result(m2)
      real(rp), dimension(:, :), intent(in) :: m1
      real(rp), dimension(size(m1, 1), size(m1, 2)) :: m2
      integer, dimension(min(size(m1, 1), size(m1, 2))) :: ipiv
#if !defined(LAPACK95_FOUND)
      integer :: m
      integer :: lda
      real(rp), dimension(max(1, size(m1, 1))) :: work
      integer :: lwork
      integer :: info
#endif
#if defined(LAPACK95_FOUND)
      m2 = m1
      call getrf(m2, ipiv)
      call getri(m2, ipiv)
#else
      m = size(m1, 1)
      lda = max(1, m)
      lwork = max(1, m)
      m2 = m1
      call dgetrf(m, m, m2, lda, ipiv, info)
      call dgetri(m, m2, lda, ipiv, work, lwork, info)
#endif
   end function inverse

   !> Calculates numerically the second derivative of a given function
   !> by the central difference method.
   !> Implemented by Ivan Miranda on 14.11.2023
   function second_derivative(x, h) result(second_deriv)
      !
      implicit none
      !
      real(rp), intent(in) :: x(:) ! Array of elements representing the function
      real(rp), intent(in) :: h ! Step size
      real(rp) :: second_deriv(size(x) - 2)
      !
      ! Local Variables
      integer :: i
      !
      do i = 2, size(x) - 1
         second_deriv(i - 1) = (x(i + 1) - 2.0_rp*x(i) + x(i - 1))/(h**2)
      end do

   end function second_derivative

   !> Matrix inverse of a 3x3 matrix
   function inverse_3x3(m1) result(m2)
      real(rp), dimension(3, 3), intent(in) :: m1
      real(rp), dimension(3, 3) :: m2
      real(rp) :: det

      det = determinant(m1)
      if (abs(det) >= epsilon) then

         m2(1, 1) = (m1(2, 2)*m1(3, 3) - m1(2, 3)*m1(3, 2))/det; 
         m2(1, 2) = -(m1(1, 2)*m1(3, 3) - m1(1, 3)*m1(3, 2))/det; 
         m2(1, 3) = (m1(1, 2)*m1(2, 3) - m1(1, 3)*m1(2, 2))/det; 
         m2(2, 1) = -(m1(2, 1)*m1(3, 3) - m1(2, 3)*m1(3, 1))/det; 
         m2(2, 2) = (m1(1, 1)*m1(3, 3) - m1(1, 3)*m1(3, 1))/det; 
         m2(2, 3) = -(m1(1, 1)*m1(2, 3) - m1(1, 3)*m1(2, 1))/det; 
         m2(3, 1) = (m1(2, 1)*m1(3, 2) - m1(2, 2)*m1(3, 1))/det; 
         m2(3, 2) = -(m1(1, 1)*m1(3, 2) - m1(1, 2)*m1(3, 1))/det; 
         m2(3, 3) = (m1(1, 1)*m1(2, 2) - m1(1, 2)*m1(2, 1))/det; 
      else
         write (*, *) 'math%inverse_3x3(): Warning - determinant is nearely zero'
         stop
      end if

   end function inverse_3x3

   ! Unique values c in a real array a down to precision epsilon, index ia is
   ! such that c = a(ia) andindex ic is such that a = c(ic)
   !subroutine unique_real(a, c, ia, ic)

   !> Returns a spherical vector \f$ v_{\mathrm{sph}} = (v_r, v_{\theta}, v_{\phi})
   !> \f$ from a cartesian vector \f$ v_{\mathrm{cart}} = (v_x, v_y, v_z) \f$ where
   !> \f$ 0 \leq v_{\theta} \leq \pi \f$ and
   !> \f$ -\pi \leq v_{\phi} < \pi \f$
   function cart2sph(v_cart) result(v_sph)
      real(rp), dimension(3), intent(in) :: v_cart
      real(rp), dimension(3) :: v_sph

      v_sph(1) = norm2(v_cart)

      if (v_sph(1) < epsilon) then
         v_sph(2) = 0.0_rp
      else
         v_sph(2) = acos(v_cart(3)/v_sph(1))
      end if

      if (sqrt(v_cart(1)*v_cart(1) + v_cart(2)*v_cart(2)) < epsilon) then
         v_sph(3) = 0.0_rp
      else
         if (abs(v_cart(2)) > epsilon) then
            if (v_cart(2) > 0.0_rp) then
               v_sph(3) = acos(v_cart(1)/sqrt(v_cart(1)*v_cart(1) + v_cart(2)*v_cart(2)))
            else
               v_sph(3) = -acos(v_cart(1)/sqrt(v_cart(1)*v_cart(1) + v_cart(2)*v_cart(2)))
            end if
         elseif (abs(v_cart(2)) < epsilon) then
            if (v_cart(1) > 0.0_rp) then
               v_sph(3) = 0.0_rp
            else
               v_sph(3) = -pi
            end if
         end if
      end if
      ! write(6, *) ″v_cart=″, v_cart(:)
      ! write(6, *) ″v_sph=″, v_sph(:)
   end function cart2sph

   subroutine rho2nm(rho, n, m_cart)
      complex(rp), dimension(2, 2), intent(in) :: rho
      real(rp), intent(out) :: n
      real(rp), dimension(3), intent(out) :: m_cart
      integer :: ispin, jspin

      do ispin = 1, 2
         do jspin = 1, 2
            if ((abs(rho(ispin, jspin) - conjg(rho(jspin, ispin)))) > epsilon) then
               write (*, *) 'math%rho2nm(): Warning - non Hermitian density'
            end if
         end do
      end do

      n = real(rho(1, 1) + rho(2, 2))
      m_cart(1) = real(rho(1, 2) + rho(2, 1))
      !m_cart(2) = i_unit*(rho(1, 2)-rho(2, 1))
      m_cart(2) = aimag(rho(2, 1) - rho(1, 2))
      m_cart(3) = real(rho(1, 1) - rho(2, 2))
   end subroutine rho2nm

   function fermifun(e, ef, kbt)
      implicit none
      real(rp), intent(in) :: e, ef, kbt
      real(rp) :: fermifun
      real(rp) :: argument

      argument = (e - ef)/kbt
      if (argument >= 50.0_rp) then
         fermifun = 0.0_rp
      else if (argument <= -50.0_rp) then
         fermifun = 1.0_rp
      else
         fermifun = 1.0_rp/(exp(argument) + 1.0_rp)
      end if
   end function fermifun

   function dfermifun(e, ef, kbt)
      implicit none
      real(rp), intent(in) :: e, ef, kbt
      real(rp) :: dfermifun
      if ((e - ef)/kbt > 100.0d0) then
         dfermifun = 0.0d0
      else
         dfermifun = -1.0d0/kbt*exp((e - ef)/kbt)/(exp((e - ef)/kbt) + 1.0d0)**2
      end if
   end function dfermifun

   !> fill an array arr and sort it to get the indx of sorted values
   recursive subroutine QSort(na, a, indx)

      ! DUMMY ARGUMENTS
      integer, intent(in) :: nA
      type(group), dimension(nA), intent(in) :: A
      integer, dimension(nA), intent(out) :: indx

      ! LOCAL VARIABLES
      integer :: left, right
      real(rp) :: random
      real(rp) :: pivot
      type(group) :: temp
      type(group), dimension(nA) :: B
      integer :: i, marker

      forall (i=1:nA) B(i) = A(i)

      if (nA > 1) then
         call random_number(random)
         pivot = B(int(random*real(nA - 1)) + 1)%value   ! random pivot (not best performance, but avoids worst-case)
         left = 0
         right = nA + 1
         do while (left < right)
            right = right - 1
            do while (B(right)%value > pivot)
               right = right - 1
            end do
            left = left + 1
            do while (B(left)%value < pivot)
               left = left + 1
            end do
            if (left < right) then
               temp = B(left)
               B(left) = B(right)
               B(right) = temp
            end if
         end do

         if (left == right) then
            marker = left + 1
         else
            marker = left
         end if

         call QSort(marker - 1, B(:marker - 1), indx)
         call QSort(nA - marker + 1, B(marker:), indx)
      end if
      do i = 1, nA
         indx(i) = B(i)%order
      end do

   end subroutine QSort

   ! Transform the sp/spd/spdf matrix between the real cubic order (s | x y z | xy yz zx x2-y2 3z2-r2 | f in canso order)
   ! and the spherical basis (-1)^m Y_lm, m = +l..-l per shell (docs/source/theory/orbital_basis.rst)
   subroutine hcpx(ham, transformation)
      ! Transform between cartesian and spherical-harmonic representations
      ! Input
      character(len=*), intent(in) :: transformation
      complex(rp), dimension(:, :), intent(inout) :: ham
      ! local variables
      integer :: ii, n, m, ic
      real(rp) :: sg
      complex(rp) :: const, cone
      complex(rp), allocatable :: hesf(:, :), hcart(:, :), v(:, :), vc(:, :), htmp(:, :)

      n = size(ham, 1)
      cone = (1.0d0, 0.0d0)
      const = CMPLX(1.0d0/sqrt(2.0d0), KIND=Kind(.0d0))

      allocate(v(n, n), vc(n, n), hesf(n, n), hcart(n, n), htmp(n, n))
      v = czero
      vc = czero

      if (n == 4 .or. n == 9 .or. n == 16) then
         !--- spherical basis (-1)^m Y_lm, m = +l..-l within each shell: (00)(11)(10)(1-1)(22)(21)(20)(2-1)(2-2)(33)...(3-3) ---
         ! s
         v(1, 1) = cone
         vc(1, 1) = cone
         ! p
         v(2, 4) = -const
         vc(4, 2) = -const
         v(2, 2) = const
         vc(2, 2) = const
         v(3, 4) = i_unit*const
         vc(4, 3) = -i_unit*const
         v(3, 2) = i_unit*const
         vc(2, 3) = -i_unit*const
         v(4, 3) = cone
         vc(3, 4) = cone
      end if
      if (n >= 9) then
         ! d
         v(5, 5) = i_unit*const
         v(5, 9) = -i_unit*const
         v(6, 6) = i_unit*const
         v(6, 8) = i_unit*const
         v(7, 6) = const
         v(7, 8) = -const
         v(8, 5) = const
         v(8, 9) = const
         v(9, 7) = cone
         vc(5, 5) = -i_unit*const
         vc(9, 5) = i_unit*const
         vc(6, 6) = -i_unit*const
         vc(8, 6) = -i_unit*const
         vc(6, 7) = const
         vc(8, 7) = -const
         vc(5, 8) = const
         vc(9, 8) = const
         vc(7, 9) = cone
      end if
      if (n == 16) then
         ! f, same convention as d: Y(3,-m) = (c_m + i s_m)/sqrt(2), Y(3,+m) = (-1)^m (c_m - i s_m)/sqrt(2), Y(3,0) = fz3.
         ! Cosine-type c_m / sine-type s_m in canso order: m=1 (11 fxz2, 12 fyz2), m=2 (13 fz(x2-y2), 14 fxyz), m=3 (15 fx3, 16 fy3).
         v(10, 13) = cone
         vc(13, 10) = cone
         do m = 1, 3
            ic = 9 + 2*m
            sg = real((-1)**m, rp)
            v(ic, 13 - m) = const
            v(ic + 1, 13 - m) = i_unit*const
            v(ic, 13 + m) = sg*const
            v(ic + 1, 13 + m) = -sg*i_unit*const
            vc(13 - m, ic) = const
            vc(13 - m, ic + 1) = -i_unit*const
            vc(13 + m, ic) = sg*const
            vc(13 + m, ic + 1) = sg*i_unit*const
         end do
      end if
      if (n /= 4 .and. n /= 9 .and. n /= 16) then
         ! other basis sizes: identity (no-op)
         do ii = 1, n
            v(ii, ii) = cone
            vc(ii, ii) = cone
         end do
      end if

      hesf = czero
      hcart = czero

      select case (transformation)
      case ('cart2sph')
         htmp = matmul(ham, v)
         hesf = matmul(vc, htmp)
         ham(:, :) = hesf(:, :)
      case ('sph2cart')
         htmp = matmul(ham, vc)
         hcart = matmul(v, htmp)
         ham(:, :) = hcart(:, :)
      end select

      deallocate(v, vc, hesf, hcart, htmp)
   end subroutine hcpx

   !> Integration of a given function Y by Simpson, modified to integrate
   !energy^(n)*f
   subroutine simpson_m(AINT, H, EF, NPTS, Y, EA, nexp, Ene)
      ! Input
      integer, intent(in) :: NPTS, nexp
      real(rp), intent(in) :: EA, EF, H
      real(rp), dimension(:), intent(in) :: Y
      real(rp), dimension(:), intent(in) :: Ene
      ! Output
      real(rp), intent(out) :: AINT
      ! Local variables
      integer :: I

      if (NPTS < 3 .or. size(Y) < NPTS + 2 .or. size(Ene) < NPTS + 2) then
         error stop 'simpson_m: invalid NPTS or integration array extent'
      end if

      AINT = 0.d0
      do I = 2, NPTS - 1, 2
         AINT = AINT + Y(I - 1)*Ene(I - 1)**nexp + 4.d0*Y(I)*Ene(I)**nexp + Y(I + 1)*Ene(I + 1)**nexp
      end do
      AINT = H*AINT/3.d0
      if ((EA /= EF)) then
         AINT = AINT + (EF - EA)*(Y(NPTS)*Ene(NPTS)**nexp + 4.d0*Y(NPTS + 1)*Ene(NPTS + 1)**nexp + Y(NPTS + 2)*Ene(NPTS + 2)**nexp)/6.d0
      end if
   end subroutine simpson_m

   subroutine simpson_f(AINT, Ene, EF, NPTS, Y, fermi, dfermi, T)
      implicit none
      ! Input
      integer, intent(in) :: NPTS
      real(rp), intent(in) :: EF, T
      logical, intent(in) :: fermi, dfermi
      real(rp), intent(out) :: AINT
      ! Callers always pass arrays of length en%channels_ldos+10, while NPTS is
      ! en%nv1 = channels_ldos+1 (even channels_ldos), so the true extent is
      ! NPTS+9, not NPTS+10. The Fermi loops therefore run to NPTS+8 and read at
      ! most Y(NPTS+9)/Ene(NPTS+9) -- in bounds. (The old NPTS+10 declaration and
      ! NPTS+9 bound read one element past the allocation; that garbage read is
      ! the source of the layout-sensitive J_ij NaN, KNOWN_ISSUES 2026-07-16.)
      real(rp), dimension(NPTS + 9), intent(in) :: Y, Ene
      ! Local variables
      integer :: I
      real(rp) :: H
      real(rp) :: kBT

      AINT = 0.d0
      H = Ene(2) - Ene(1)
      kBT = kB_simpson_f*T + 1.0d-15
      !
      if (fermi) then
         do I = 2, NPTS + 8, 2
            AINT = AINT + Y(I - 1)*fermifun(Ene(i - 1), Ef, kBT) + 4.d0*Y(I)*fermifun(Ene(i), Ef, kBT) + Y(I + 1)*fermifun(Ene(i + 1), Ef, kBT)
         end do
      else if (dfermi) then
         do I = 2, NPTS + 8, 2
            AINT = AINT + Y(I - 1)*dfermifun(Ene(i - 1), Ef, kBT) + 4.d0*Y(I)*dfermifun(Ene(i), Ef, kBT) + Y(I + 1)*dfermifun(Ene(i + 1), Ef, kBT)
         end do
      else
         do I = 2, NPTS - 1, 2
            AINT = AINT + Y(I - 1) + 4.d0*Y(I) + Y(I + 1)
         end do
      end if
      AINT = H*AINT/3.d0
   end subroutine simpson_f

   !---------------------------------------------------------------------------
   ! DESCRIPTION:
   !> @brief
   !> The optimal Jackson (gaussian) kernel of order `N` for the Chebyshev
   !moments Eq. (71) in the KPM review
   ![https://doi.org/10.1103/RevModPhys.78.275]
   !---------------------------------------------------------------------------
   subroutine jackson_kernel(n, k)
      integer, intent(in) :: n
      real(rp), dimension(n), intent(inout) :: k
      ! Local variables
      integer ::  ll, bign
      real(rp) :: theta

      bign = size(k(:))

      do ll = 1, bign
         theta = pi*(real(ll) - 1)/(real(bign) + 1)
         k(ll) = (real(bign) - (real(ll) - 1) + 1)*cos(theta) + sin(theta)/tan(pi/(real(bign) + 1))
         k(ll) = k(ll)/(real(bign) + 1)
      end do
   end subroutine jackson_kernel

   !---------------------------------------------------------------------------
   ! DESCRIPTION:
   !> @brief
   !> The Lorentz kernel, the best for the Green Function
   ! Eq.(79) of [https://doi.org/10.1103/RevModPhys.78.275]
   !---------------------------------------------------------------------------
   subroutine lorentz_kernel(n, k, lambda)
      integer, intent(in) :: n
      real(rp), dimension(n), intent(inout) :: k
      real(rp), intent(in) :: lambda
      ! Local variables
      integer ::  ll, bign
      real(rp) :: theta

      bign = size(k(:))

      do ll = 1, bign
         theta = lambda*(1 - (real(ll) - 1)/real(bign))
         k(ll) = sinh(theta)/sinh(lambda)
      end do
   end subroutine lorentz_kernel

   subroutine t_polynomial(m, n, x, v)
      !*****************************************************************************80
      !
  !! T_POLYNOMIAL evaluates Chebyshev polynomials T(n, x).
      !
      !  Licensing:
      !
      !    This code is distributed under the GNU LGPL license.
      !
      !  Modified:
      !
      !    01 March 2001
      !
      !  Author:
      !
      !    John Burkardt
      !
      !  Reference:
      !
      !    Milton Abramowitz, Irene Stegun,
      !    Handbook of Mathematical Functions,
      !    National Bureau of Standards, 1964,
      !    ISBN: 0-486-61272-4,
      !    LC: QA47.A34.
      !
      !  Parameters:
      !
      !    Input, integer M, the number of evaluation points.
      !
      !    Input, integer N, the highest polynomial to compute.
      !
      !    Input, real ( kind = rk ) X(1:M), the evaluation points.
      !
      !    Output, real ( kind = rk ) V(1:M, 0:N), the values of the polynomials.
      !*******************************************************************************

      implicit none

      integer, parameter :: rk = kind(1.0D+00)

      integer m
      integer n

      integer j
      real(kind=rk) v(1:m, 0:n)
      real(kind=rk) x(1:m)

      if (n < 0) then
         return
      end if

      v(1:m, 0) = 1.0D+00

      if (n < 1) then
         return
      end if

      v(1:m, 1) = x(1:m)

      do j = 2, n
         v(1:m, j) = 2.0D+00*x(1:m)*v(1:m, j - 1) - v(1:m, j - 2)
      end do

      return
   end subroutine t_polynomial

   subroutine chebyshev_gauss_quadrature(recursion_steps, x_i, w_i)
      ! Chebyshev-Gauss quadrature points and weights.
      ! Jie Shen, Tao Tang, Li-Lian Wang, Spectral methods (2011)
      integer, intent(inout) :: recursion_steps
      real(rp), dimension(recursion_steps), intent(inout) ::  x_i, w_i
      ! Local variables
      integer, dimension(recursion_steps) :: i
      integer :: j

      i(:) = 0
      do j = 2, recursion_steps
         i(j) = i(j - 1) + 1
      end do

      x_i(:) = -cos((2*i(:) + 1)*pi/(2*recursion_steps + 2))
      w_i(:) = (pi/(recursion_steps + 1))*sqrt(1 - x_i(:)**2)
   end subroutine chebyshev_gauss_quadrature

   subroutine gauss_legendre(n, a, b, x, w)
      implicit none
      integer, intent(in) :: n
      real(rp), intent(in) :: a, b
      real(rp), dimension(n), intent(out) :: x, w
      real(rp) :: z, z1, p1, p2, p3, pp
      real(rp), parameter :: eps = 1.0d-14
      integer :: m, i, j

      m = nint((n + 1)/2.0d0)

      do i = 1, m
         z = cos(pi*(i - 0.25d0)/(n + 0.5d0))
         do
            p1 = 1.0d0
            p2 = 0.0d0
            do j = 1, n
               p3 = p2
               p2 = p1
               p1 = ((2.0d0*j - 1.0d0)*z*p2 - (j - 1.0d0)*p3)/j
            end do
            pp = n*(z*p1 - p2)/(z*z - 1.0d0)
            z1 = z
            z = z1 - p1/pp
            if (abs(z - z1) .le. eps) exit
         end do
         x(i) = a + (b - a)*(z + 1)/2
         x(n + 1 - i) = a + (b - a)*(1 - z)/2
         w(i) = (b - a)*2.0d0/((1.0d0 - z*z)*pp*pp)/2
         w(n + 1 - i) = w(i)
      end do
   end subroutine gauss_legendre

   !> Energy integrals of the Chebyshev Green-function bilinear
   !> \f$ \int f(E) E^p \mathrm{Tr}[A G_X(E) B G_Y(E)] dE \f$, with
   !> \f$ G(E) = \sum_m w_m k_m \mu_m (-i e^{-im\theta})/\sqrt{a^2-(E-b)^2} \f$, \f$ E = a\cos\theta + b \f$.
   !> Returns h(s,p) = - int f(E) E^p exp(-i s theta) / (a^2-(E-b)^2) dE, s = 0..2n-2, p = 0..2,
   !> over [e_lo, e_f] (kbt = 0, step f) or with f = fermifun (kbt > 0; panels split at e_f -+ 40 kbt).
   !> Gauss-Legendre in theta, 2n+64 nodes per panel (+ cheb_fermi_nodes on the Fermi panel).
   subroutine cheb_bilinear_weights(n, a, b, e_lo, e_f, kbt, h)
      integer, intent(in) :: n
      real(rp), intent(in) :: a, b, e_lo, e_f, kbt
      complex(rp), intent(out) :: h(0:2*n - 2, 0:2)
      integer :: nq, ipan, iq, s, p
      real(rp) :: edge(3), th_lo, th_up, fe, e
      real(rp), allocatable :: x(:), w(:)

      call cheb_panel_edges(a, b, e_lo, e_f, kbt, edge)
      h = (0.0_rp, 0.0_rp)
      do ipan = 1, 2
         if (edge(ipan + 1) <= edge(ipan)) cycle
         nq = 2*n + 64 + merge(cheb_fermi_nodes, 0, ipan == 2)
         if (allocated(x)) deallocate (x, w)
         allocate (x(nq), w(nq))
         th_lo = acos((edge(ipan) - b)/a)
         th_up = acos((edge(ipan + 1) - b)/a)
         call gauss_legendre(nq, th_up, th_lo, x, w)
         do iq = 1, nq
            e = a*cos(x(iq)) + b
            fe = 1.0_rp
            if (kbt > 0.0_rp) fe = fermifun(e, e_f, kbt)
            do p = 0, 2
               do s = 0, 2*n - 2
                  h(s, p) = h(s, p) - w(iq)*fe*e**p*exp(-i_unit*s*x(iq))/(a*sin(x(iq)))
               end do
            end do
         end do
      end do
   end subroutine cheb_bilinear_weights

   !> Panel edges shared by the Chebyshev energy integrals: [e_lo, e_f] (kbt = 0) or
   !> [e_lo, max(e_lo, e_f-40kbt)], [.., e_f+40kbt] (kbt > 0). Stops if outside (b-a, b+a).
   subroutine cheb_panel_edges(a, b, e_lo, e_f, kbt, edge)
      real(rp), intent(in) :: a, b, e_lo, e_f, kbt
      real(rp), intent(out) :: edge(3)

      if (kbt > 0.0_rp) then
         edge = [e_lo, max(e_lo, e_f - 40.0_rp*kbt), e_f + 40.0_rp*kbt]
      else
         edge = [e_lo, e_f, e_f]
      end if
      if (minval(edge) <= b - a .or. maxval(edge) >= b + a) &
         error stop 'cheb_panel_edges: integration limits outside (b-a, b+a)'
   end subroutine cheb_panel_edges

   !> Quadrature nodes e(q) and weights w(q) (ascending e) such that
   !> int_{e_lo}^{inf} f(E) y(E) dE ~= sum_q w(q) y(e(q)) for y = E^p G(E), p = 0..2, G the damped
   !> Chebyshev series of n moments. Gauss-Legendre in theta on the cheb_bilinear_weights panels, n+64 nodes each
   !> (+ cheb_fermi_nodes on the Fermi panel).
   subroutine cheb_energy_nodes(n, a, b, e_lo, e_f, kbt, e, w)
      integer, intent(in) :: n
      real(rp), intent(in) :: a, b, e_lo, e_f, kbt
      real(rp), allocatable, intent(out) :: e(:), w(:)
      integer :: nq(2), ipan, iq, np
      real(rp) :: edge(3)
      real(rp), allocatable :: x(:), wx(:)

      call cheb_panel_edges(a, b, e_lo, e_f, kbt, edge)
      nq = [n + 64, n + 64 + cheb_fermi_nodes]
      where (edge(2:3) <= edge(1:2)) nq = 0
      allocate (e(sum(nq)), w(sum(nq)))
      np = 0
      do ipan = 1, 2
         if (nq(ipan) == 0) cycle
         if (allocated(x)) deallocate (x, wx)
         allocate (x(nq(ipan)), wx(nq(ipan)))
         call gauss_legendre(nq(ipan), acos((edge(ipan + 1) - b)/a), acos((edge(ipan) - b)/a), x, wx)
         do iq = 1, nq(ipan)
            np = np + 1
            e(np) = a*cos(x(iq)) + b
            w(np) = wx(iq)*a*sin(x(iq))
            if (kbt > 0.0_rp) w(np) = w(np)*fermifun(e(np), e_f, kbt)
         end do
      end do
   end subroutine cheb_energy_nodes

   !> Ytilde_m = sum_n c_mn Y_n, c_mn = w_m k_m w_n k_n h(m+n), w_0 = 1, w_m = 2 (m>0).
   !> h is one column h(:,p) of cheb_bilinear_weights; mu(:,:,m+1) = Y_m.
   subroutine cheb_bilinear_transform(h, kernel, mu, nt)
      complex(rp), intent(in) :: h(0:)
      real(rp), intent(in) :: kernel(:)
      complex(rp), intent(in) :: mu(:, :, :)
      complex(rp), intent(out) :: nt(:, :, :)
      external :: zgemm
      integer :: n, m, l, nm
      real(rp) :: wk(size(mu, 3))
      complex(rp), allocatable :: c(:, :)

      n = size(mu, 3)
      nm = size(mu, 1)*size(mu, 2)
      wk = 2.0_rp*kernel(1:n)
      wk(1) = kernel(1)
      allocate (c(n, n))
      do l = 0, n - 1
         do m = 0, n - 1
            c(m + 1, l + 1) = wk(m + 1)*wk(l + 1)*h(m + l)
         end do
      end do
      ! c is symmetric: nt(:, m) = sum_n mu(:, n) c(n, m)
      call zgemm('N', 'N', nm, n, n, (1.0_rp, 0.0_rp), mu, nm, c, n, (0.0_rp, 0.0_rp), nt, nm)
   end subroutine cheb_bilinear_transform

   !> g0_m(E) = w_m k_m F_m(E) and its second E-derivative at E = e, m = 0..n-1, with
   !> F_m = -i exp(-i m theta)/(a sin(theta)), theta = acos((E-b)/a), w_0 = 1, w_m = 2.
   !> With N = i m + cot(theta), d/dE = -1/(a sin(theta)) d/dtheta gives
   !> F' = F N/(a sin), F'' = F [N^2 + N cot + 1/sin^2]/(a sin)^2.
   subroutine cheb_green_point_weights(kernel, a, b, e, g0, g2)
      real(rp), intent(in) :: kernel(:)
      real(rp), intent(in) :: a, b, e
      complex(rp), intent(out) :: g0(:), g2(:)
      integer :: m
      real(rp) :: th, s, c, wk
      complex(rp) :: f, nn

      if (e <= b - a .or. e >= b + a) error stop 'cheb_green_point_weights: e outside (b-a, b+a)'
      th = acos((e - b)/a)
      s = sin(th)
      c = cos(th)/s
      do m = 0, size(kernel) - 1
         wk = 2.0_rp*kernel(m + 1)
         if (m == 0) wk = kernel(1)
         f = -i_unit*exp(-i_unit*m*th)/(a*s)
         nn = i_unit*m + c
         g0(m + 1) = wk*f
         g2(m + 1) = wk*f*(nn*nn + nn*c + 1.0_rp/(s*s))/(a*s)**2
      end do
   end subroutine cheb_green_point_weights

   !> Linear moment-space weights c(m+1) = sum_q w(q) g0_m(e(q)) on cheb_energy_nodes(size(kernel), a, b, e_lo, e_f, kbt):
   !> int_{e_lo}^{inf} f(E) G(E) dE ~= sum_m c(m+1) mu_m for the damped series G = sum_m g0_m mu_m (cheb_green_point_weights).
   !> Optional c1(m+1) = sum_q w(q) e(q) g0_m(e(q)), c2(m+1) = sum_q w(q) e(q)^2 g0_m(e(q)): the same for int f(E) E^p G(E) dE.
   subroutine cheb_linear_weights(kernel, a, b, e_lo, e_f, kbt, c, c1, c2)
      real(rp), intent(in) :: kernel(:), a, b, e_lo, e_f, kbt
      complex(rp), intent(out) :: c(:)
      complex(rp), intent(out), optional :: c1(:), c2(:)
      real(rp), allocatable :: e(:), w(:)
      complex(rp) :: g0(size(kernel)), g2(size(kernel))
      integer :: q

      call cheb_energy_nodes(size(kernel), a, b, e_lo, e_f, kbt, e, w)
      c = (0.0_rp, 0.0_rp)
      if (present(c1)) c1 = (0.0_rp, 0.0_rp)
      if (present(c2)) c2 = (0.0_rp, 0.0_rp)
      do q = 1, size(e)
         call cheb_green_point_weights(kernel, a, b, e(q), g0, g2)
         c = c + w(q)*g0
         if (present(c1)) c1 = c1 + w(q)*e(q)*g0
         if (present(c2)) c2 = c2 + w(q)*e(q)**2*g0
      end do
   end subroutine cheb_linear_weights

   !> Calculates the imaginary part of the trace
   !> of a square matrix of any dimension.
   !> Implemented by Ivan Miranda on 04.10.2023
   function imtrace(mat) result(ires)
      !
      implicit none
      !
      complex(rp), intent(in) :: mat(:, :)
      real(rp) :: ires
      !
      ! Local Variables
      integer :: i

      ires = 0.0_rp
      do i = 1, size(mat, 1)
         ires = ires + aimag(mat(i, i))
      end do

   end function imtrace

   !> Calculated the real part of the trace
   !> of a square matrix of any dimension.
   !> Implemented by Ivan Miranda on 04.10.2023
   function rtrace(mat) result(rres)
      !
      implicit none
      !
      complex(rp), intent(in) :: mat(:, :)
      real(rp) :: rres
      !
      ! Local Variables
      integer :: i

      rres = 0.0_rp
      do i = 1, size(mat, 1)
         rres = rres + real(mat(i, i))
      end do

   end function rtrace


   !> Calculates the multiplication of a matrix
   !> by a scalar number (both complex).
   !> Implemented by Ivan Miranda on 16.10.2023
   function scalar_multiply(A, s) result(B)
      !
      implicit none
      !
      complex(rp), intent(in) :: A(:, :), s
      complex(rp), dimension(size(A, 1), size(A, 2)) :: B
      !
      ! Local Variables
      integer :: i, j

      do i = 1, size(A, 1)
         do j = 1, size(A, 2)
            B(i, j) = A(i, j)*s
         end do
      end do

   end function scalar_multiply

   function imtrace9(mat)
      implicit none
      complex(rp), intent(in) :: mat(:, :)
      real(rp) :: imtrace9
      integer :: i, n

      n = min(size(mat, 1), size(mat, 2))
      imtrace9 = 0.0_rp
      do i = 1, n
         imtrace9 = imtrace9 + aimag(mat(i, i))
      end do
   end function imtrace9

   function rtrace9(mat)
      implicit none
      complex(rp), intent(in) :: mat(:, :)
      real(rp) :: rtrace9
      integer :: i, n

      n = min(size(mat, 1), size(mat, 2))
      rtrace9 = 0.0_rp
      do i = 1, n
         rtrace9 = rtrace9 + real(mat(i, i))
      end do
   end function rtrace9

   function trace9(mat)
      implicit none
      complex(rp), intent(in) :: mat(:, :)
      complex(rp) :: trace9
      integer :: i, n

      n = min(size(mat, 1), size(mat, 2))
      trace9 = czero
      do i = 1, n
         trace9 = trace9 + mat(i, i)
      end do
   end function trace9

   function cartesian_to_direct(a, crd_car)
      implicit none
      real(rp), intent(in) :: a(3, 3), crd_car(3)
      real(rp) :: cartesian_to_direct(3)
      real(rp) :: a_inv(3, 3), work(3)
      integer :: pivot(3), info

      ! calculate inverse of a using LAPACK
      call DGETRF(3, 3, a, 3, pivot, info)
      if (info /= 0) stop "Error in DGETRF"
      a_inv = a
      call DGETRI(3, a_inv, 3, pivot, work, 3, info)
      if (info /= 0) stop "Error in DGETRI"

      ! transform from cartesian to direct coordinates
      cartesian_to_direct = matmul(a_inv, crd_car)
   end function cartesian_to_direct

   function direct_to_cartesian(a, crd_dir)
      implicit none
      real(rp), intent(in) :: a(3, 3), crd_dir(3)
      real(rp) :: direct_to_cartesian(3)

      ! transform from direct to cartesian coordinates
      direct_to_cartesian = matmul(a, crd_dir)
   end function direct_to_cartesian

!
   subroutine rotmag_loc(MATout, MATin, sdim, MOM)
      !
      !.. Implicit Declarations ..
      implicit none
      !
      !.. Parameters ..
      complex(rp), parameter :: cone_  = (1.0d+0, 0.0d+0)
      complex(rp), parameter :: czero_ = (0.0d+0, 0.0d+0)
      !
      !.. Formal Arguments ..
      integer, intent(in) :: sdim
      complex(rp), dimension(nb, nb, sdim), intent(out) :: MATout
      complex(rp), dimension(nb, nb, sdim), intent(out) :: MATin
      real(rp), dimension(3), intent(in) :: MOM
      !
      !.. Local Scalars ..
      integer :: J, K, M, ndim
      real(rp) :: ALFA, BETA, GAMA
      !
      !.. Local Arrays ..
      real(rp), dimension(3) :: v, sv
      complex(rp), dimension(nb, nb) :: MATs, RMAT, tmpMAT
      !
      ! ... Executable Statements ...
      !
      ndim = nb
      RMAT = czero_
      !
      v = MOM

      ! Option 1)  Spherical angles
      call car2sph(v, sv)
      alfa = sv(1)
      beta = sv(2)
      gama = 0.0d0

      call ROTMAT(RMAT, alfa, beta, gama)

      do J = 1, sdim
         do M = 1, ndim
            do K = 1, ndim
               MATs(K, M) = MATin(K, M, J)
            end do
         end do
         !  h*Ux
         call zgemm("N", "N", ndim, ndim, ndim, cone_, MATs, ndim, RMAT, ndim, czero_, tmpMAT, &
                    ndim)
         !  Ux’*(h*Ux)
         call zgemm("C", "N", ndim, ndim, ndim, cone_, RMAT, ndim, tmpMAT, ndim, czero_, MATs, &
                    ndim)
         !
         do M = 1, ndim
            do K = 1, ndim
               MATout(K, M, J) = MATs(K, M)
            end do
         end do
      end do
      return
      !
   end subroutine rotmag_loc

   subroutine ROTMAT(MAT, A, B, G)
      implicit none

      ! Formal Arguments
      complex(rp), dimension(:, :), intent(inout) :: MAT
      real(rp), intent(in) :: A, B, G

      ! Local Scalars
      integer :: J, M, Mprime, S
      real(rp) :: BETA
      complex(rp) :: ALFA, GAMA, IM

      ! Local Arrays
      complex(rp), dimension(2, 2)       :: SM
      complex(rp), dimension(norb, norb) :: MAT9

      ! Initialization
      SM   = czero
      MAT  = czero
      MAT9 = czero
      IM   = CMPLX(0.0_rp, 1.0_rp, kind=rp)
      ALFA = CMPLX(A, KIND=KIND(0.0_rp))
      BETA = B
      GAMA = CMPLX(G, KIND=KIND(0.0_rp))

      ! Generate the spin-1/2 submatrix SM for the rotation
      SM(1, 1) = DSs(0.5_rp,  0.5_rp,  0.5_rp, BETA)*exp(-IM*( 0.5_rp*ALFA + 0.5_rp*GAMA))
      SM(1, 2) = DSs(0.5_rp,  0.5_rp, -0.5_rp, BETA)*exp(-IM*( 0.5_rp*ALFA - 0.5_rp*GAMA))
      SM(2, 1) = DSs(0.5_rp, -0.5_rp,  0.5_rp, BETA)*exp(-IM*(-0.5_rp*ALFA + 0.5_rp*GAMA))
      SM(2, 2) = DSs(0.5_rp, -0.5_rp, -0.5_rp, BETA)*exp(-IM*(-0.5_rp*ALFA - 0.5_rp*GAMA))

      ! Calculate MAT9 (orbital part) for J = 0, 1, ..., lmax_basis
      ! The shell basis is (-1)^m Y_lm with m descending, so the block is conj(D^l) filled in ascending M
      do J = 0, lmax_basis
         S = J*J + 1 + J
         do M = -J, J
            do Mprime = -J, J
               MAT9(S + M, S + Mprime) = DSs(J*1.0d0, M*1.0d0, Mprime*1.0d0, BETA) &
                                        *exp(IM*(M*ALFA + Mprime*GAMA))
            end do
         end do
      end do

      ! Populate the full nb×nb spinor matrix MAT using the Kronecker product
      ! MAT = MAT9 ⊗ SM  (spin-orbit direct product)
      do M = 1, norb
         do Mprime = 1, norb
            MAT(Mprime,            M           ) = MAT9(Mprime, M)*SM(1, 1)
            MAT(Mprime,            M + spin_off) = MAT9(Mprime, M)*SM(1, 2)
            MAT(Mprime + spin_off, M           ) = MAT9(Mprime, M)*SM(2, 1)
            MAT(Mprime + spin_off, M + spin_off) = MAT9(Mprime, M)*SM(2, 2)
         end do
      end do
   end subroutine ROTMAT

   function DSs(J, M, Mp, beta)
      use precision_mod, only: rp
      implicit none
      real(rp), intent(in) :: J, M, Mp, beta
      real(rp) :: DSs, DSt, ds
      integer :: s, smax, smin

      smin = max(0, nint(-Mp - M))
      smax = min(nint(J - Mp), nint(J - M))
      DSs = 0.0_rp

      do s = smin, smax
         ds = s*1.0_rp
         DSt = binom(nint(J + M), nint(J - Mp - ds))*binom(nint(J - M), s)*(-1.0_rp)**nint(J - Mp - ds)
         DSs = DSs + DSt*cos(0.5_rp*beta)**(2*ds + Mp + M)*sin(0.5_rp*beta)**(2*J - 2*ds - Mp - M)
      end do

      DSs = DSs*sqrt(1.0d0*factint(nint(J + Mp))*factint(nint(J - Mp))/(factint(nint(J - M))*factint(nint(J + M))))
   end function DSs

   integer function binom(x, y)
      implicit none
      integer, intent(in) :: x, y

      if (y < 0 .or. y > x) then
         binom = 0
         return
      end if

      binom = factint(x)/(factint(y)*factint(x - y))
   end function binom

   integer function factint(n)
      implicit none
      integer, intent(in) :: n
      integer :: i

      if (n < 0) then
         factint = 0
         return
      end if

      factint = 1
      do i = 1, n
         factint = factint*i
      end do
   end function factint

   subroutine car2sph(C, S)
      ! transforms cartesian (x,y,z) to spherical (Theta,Phi,R) coordinates
      !
      !
      !.. Implicit Declarations ..
      implicit none
      !
      !
      !.. Formal Arguments ..
      real(selected_real_kind(15)) :: X, Y, Z, THETA, PHI, D2, R2
      real(selected_real_kind(15)), dimension(3), intent(in) :: C
      real(selected_real_kind(15)), dimension(3), intent(out) :: S
      !
      !
      ! ... Executable Statements ...
      !
      !
      X = C(1)
      Y = C(2)
      Z = C(3)
      D2 = X*X + Y*Y
      R2 = X*X + Y*Y + Z*Z

      IF (D2 .EQ. 0D0) THEN
         THETA = 0D0
      ELSE
         THETA = ATAN2(Y, X)!-4.0d0*atan(1.0d0)
      END IF

      PHI = ACOS(Z/R2)

      S(1) = THETA
      S(2) = PHI
      S(3) = R2

      return
      !
   end subroutine car2sph

   subroutine updatrotmom_single(Mvect, MOM)
      !
      !
      !.. Implicit Declarations ..
      implicit none
      !
      !.. Parameters ..
      complex(selected_real_kind(15)), parameter :: cone = (1.0d+0, 0.0d+0)
      complex(selected_real_kind(15)), parameter :: czero = (0.0d+0, 0.0d+0)
      !
      !.. Formal Arguments ..
      real(selected_real_kind(15)), dimension(3), intent(inout) :: Mvect
      real(selected_real_kind(15)), dimension(3), intent(in) :: MOM
      !
      !
      !.. Local Scalars ..
      integer :: j
      real(selected_real_kind(15)) :: alfa, beta, theta
      !
      !.. Local Arrays ..
      real(selected_real_kind(15)), dimension(3) :: v, vout, sv, vrod, mz
      real(selected_real_kind(15)), dimension(3, 3) :: B, Rx, Ry, Rz, Rrod
      !complex(selected_real_kind(15)), dimension(3,3) :: Rz,Ry,R
      !
      !.. Intrinsic Functions ..
      intrinsic selected_real_kind
      !
      ! ... Executable Statements ...
      !
      !
      mz = (/0.0d0, 0.0d0, 1.0d0/)
      do j = 1, 3
         v(j) = MOM(j)
      end do
      ! Plan B) User Euler rotation
      !
      call car2sph(v, sv)
      alfa = 0.0d0*atan(1.0d0) + sv(2)
      beta = -0.0d0*atan(1.0d0) + sv(1)
      ! Rx
      Rx(1, 1) = 1.0d0
      Rx(2, 1) = 0.0d0
      Rx(3, 1) = 0.0d0
      Rx(1, 2) = 0.0d0
      Rx(2, 2) = cos(alfa)
      Rx(3, 2) = sin(alfa)
      Rx(1, 3) = 0.0d0
      Rx(2, 3) = -sin(alfa)
      Rx(3, 3) = cos(alfa)
      ! Ry
      Ry(1, 1) = cos(alfa)
      Ry(2, 1) = 0.0d0
      Ry(3, 1) = -sin(alfa)
      Ry(1, 2) = 0.0d0
      Ry(2, 2) = 1.0d0
      Ry(3, 2) = 0.0d0
      Ry(1, 3) = sin(alfa)
      Ry(2, 3) = 0.0d0
      Ry(3, 3) = cos(alfa)
    !! Rz
      Rz(1, 1) = cos(beta)
      Rz(2, 1) = sin(beta)
      Rz(3, 1) = 0.0d0
      Rz(1, 2) = -sin(beta)
      Rz(2, 2) = cos(beta)
      Rz(3, 2) = 0.0d0
      Rz(1, 3) = 0.0d0
      Rz(2, 3) = 0.0d0
      Rz(3, 3) = 1.0d0

      ! Rotate!
      v = mvect
      vout = matmul(Rz, matmul(Ry, v))

      do j = 1, 3
         mvect(j) = vout(j)
      end do
      return
      !
      ! ... Format Declarations ...
      !
10000 format(3x, a8, f10.4, a8, f10.4, a8, f10.4)
   end subroutine updatrotmom_single

   ! --------------------------------------------------------------------------------------
   !> Tabulated values of hydrogenic Slater radial integrals.
   !> Returns only diagonal terms F^k(l l, l l) for l = s,p,d.
   ! --------------------------------------------------------------------------------------
   function tabulated_slater_integrals(k, l1, l2, l3, l4) result(res)
      integer, intent(in) :: k, l1, l2, l3, l4 ! l=1..4 (=s,p,d,f), k=1..4 (=0,2,4,6)
      real(rp) :: res
      real(rp) :: ha_to_ry
      real(rp), dimension(4, 4, 4, 4, 4) :: slater

      ! Tabulated values are treated as Hartree atomic units (Ha).
      ! Internal Hamiltonian energy unit is Rydberg (Ry): 1 Ha = 2 Ry.
      ha_to_ry = 2.0_rp
      slater = 0.0_rp

      ! 4s-electrons
      slater(1, 1, 1, 1, 1) = 0.0372715_rp*ha_to_ry
      ! 3p-electrons
      slater(1, 2, 2, 2, 2) = 0.0718678_rp*ha_to_ry
      slater(2, 2, 2, 2, 2) = 0.0359881_rp*ha_to_ry
      ! 3d-electrons
      slater(1, 3, 3, 3, 3) = 0.0860460_rp*ha_to_ry
      slater(2, 3, 3, 3, 3) = 0.0454210_rp*ha_to_ry
      slater(3, 3, 3, 3, 3) = 0.0296224_rp*ha_to_ry

      if (k < 1 .or. k > 4) then
         res = 0.0_rp
      else
         res = slater(k, l1, l2, l3, l4)
      end if
   end function tabulated_slater_integrals

   !> Coulomb tensor in the normalized complex spherical-harmonic basis.
   !> The pair-pair convention is
   !>   T(a,b,c,d) = integral Y_a^*(1)Y_b(1) r12^-1 Y_c^*(2)Y_d(2).
   !> Equivalently this is the two-electron matrix element <a c|b d>.
   !> Its selection rule is m_a + m_c = m_b + m_d. The conjugated second
   !> Gaunt factor therefore uses the reversed pair (d,c).
   function Coulomb_mat_spherical(l, m1, m2, m3, m4, f0, f2, f4, f6) result(res)
      integer, intent(in) :: l, m1, m2, m3, m4
      real(rp), intent(in) :: f0, f2, f4, f6
      complex(rp) :: res
      integer :: k, q
      real(rp) :: fk, prefactor

      res = (0.0_rp, 0.0_rp)
      do k = 0, min(2*l, 6)
         if (mod(k, 2) /= 0) cycle
         select case (k)
         case (0)
            fk = f0
         case (2)
            fk = f2
         case (4)
            fk = f4
         case (6)
            fk = f6
         end select
         if (fk == 0.0_rp) cycle
         prefactor = four_pi*fk/real(2*k + 1, rp)
         do q = -k, k
            res = res + prefactor*complex_gaunt(l, m1, k, q, l, m2)* &
                  conjg(complex_gaunt(l, m4, k, q, l, m3))
         end do
      end do
   end function Coulomb_mat_spherical

   !> Normalized complex Gaunt coefficient integral Y_l1,m1^* Y_k,q Y_l2,m2.
   function complex_gaunt(l1, m1, k, q, l2, m2) result(res)
      integer, intent(in) :: l1, m1, k, q, l2, m2
      complex(rp) :: res
      real(rp) :: factor

      res = (0.0_rp, 0.0_rp)
      if (abs(m1) > l1 .or. abs(q) > k .or. abs(m2) > l2) return
      factor = angular_parity(m1)*sqrt(real((2*l1 + 1)*(2*k + 1)*(2*l2 + 1), rp)/(four_pi))
      factor = factor*wigner_3j_integer(l1, k, l2, 0, 0, 0)* &
               wigner_3j_integer(l1, k, l2, -m1, q, m2)
      res = cmplx(factor, 0.0_rp, kind=rp)
   end function complex_gaunt

   !> Integer-angular-momentum Wigner 3j symbol (Racah finite-sum formula).
   function wigner_3j_integer(j1, j2, j3, m1, m2, m3) result(res)
      integer, intent(in) :: j1, j2, j3, m1, m2, m3
      real(rp) :: res, prefactor, summation, denominator
      integer :: z, zmin, zmax

      res = 0.0_rp
      if (j1 < 0 .or. j2 < 0 .or. j3 < 0) return
      if (abs(m1) > j1 .or. abs(m2) > j2 .or. abs(m3) > j3) return
      if (m1 + m2 + m3 /= 0) return
      if (j3 > j1 + j2 .or. j3 < abs(j1 - j2)) return

      prefactor = sqrt(real(factorial_integer(j1 + j2 - j3)*factorial_integer(j1 - j2 + j3)* &
                            factorial_integer(-j1 + j2 + j3), rp)/ &
                       real(factorial_integer(j1 + j2 + j3 + 1), rp))
      prefactor = prefactor*sqrt(real(factorial_integer(j1 + m1)*factorial_integer(j1 - m1)* &
                                       factorial_integer(j2 + m2)*factorial_integer(j2 - m2)* &
                                       factorial_integer(j3 + m3)*factorial_integer(j3 - m3), rp))
      zmin = max(0, j2 - j3 - m1, j1 - j3 + m2)
      zmax = min(j1 + j2 - j3, j1 - m1, j2 + m2)
      summation = 0.0_rp
      do z = zmin, zmax
         denominator = real(factorial_integer(z)*factorial_integer(j1 + j2 - j3 - z)* &
                            factorial_integer(j1 - m1 - z)*factorial_integer(j2 + m2 - z)* &
                            factorial_integer(j3 - j2 + m1 + z)*factorial_integer(j3 - j1 - m2 + z), rp)
         summation = summation + real((-1)**z, rp)/denominator
      end do
      res = angular_parity(j1 - j2 - m3)*prefactor*summation
   end function wigner_3j_integer

   function factorial_integer(n) result(res)
      integer, intent(in) :: n
      integer :: i
      real(rp) :: res

      res = 1.0_rp
      do i = 2, n
         res = res*real(i, rp)
      end do
   end function factorial_integer

   pure function angular_parity(n) result(res)
      integer, intent(in) :: n
      real(rp) :: res

      if (mod(abs(n), 2) == 0) then
         res = 1.0_rp
      else
         res = -1.0_rp
      end if
   end function angular_parity

   !> @brief Diagonalize a Hermitian matrix.
   !> @details The routine calls LAPACK zheev on mat. It returns the
   !>          eigenvalues in eval, ascending order, and the eigenvectors in
   !>          mat, in place. It raises a fatal error if mat is
   !>          not square, if eval does not match its dimension, or if zheev
   !>          reports a nonzero info.
   !> @param[inout] mat Hermitian matrix on input; eigenvectors on output.
   !> @param[out] eval Eigenvalues, ascending order.
   subroutine hermitian_eigensystem(mat, eval)
      complex(rp), intent(inout) :: mat(:, :)
      real(rp), intent(out) :: eval(:)
      complex(rp), allocatable :: work(:)
      real(rp), allocatable :: rwork(:)
      integer :: n, lwork, info
      external :: zheev

      n = size(mat, 1)
      if (size(mat, 2) /= n .or. size(eval) /= n) then
         call g_logger%fatal('[math.hermitian_eigensystem]: inconsistent matrix dimensions', &
                             __FILE__, __LINE__)
      end if
      lwork = max(1, 2*n - 1)
      allocate (work(lwork), rwork(max(1, 3*n - 2)))
      call zheev('V', 'U', n, mat, n, eval, work, lwork, rwork, info)
      if (info /= 0) then
         call g_logger%fatal('[math.hermitian_eigensystem]: zheev failed with info='// &
                             int2str(info), __FILE__, __LINE__)
      end if
      deallocate (work, rwork)
   end subroutine hermitian_eigensystem

end module math_mod
