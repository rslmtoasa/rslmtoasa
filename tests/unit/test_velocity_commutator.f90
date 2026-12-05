! The transport velocity must be v = i[H, x] for the H that the Chebyshev
! recursion propagates. On a five-site open chain along x, H and v are built
! column by column with the production applies (kubo_ham_vec_matmul and
! velo_vec_matmul / velo_hoh_vec_matmul), and v is compared with i(HX - XH),
! X = diag(x). Would catch: a velocity that omits hopping terms H contains
! (the ccor_2c blocks), a missing or wrong hoh correction, or a bond-sign error.
! Without hoh it also compares the v_a blocks of build_realspace_velocity_operators
! (the k-space route) with the same bonds of the real-space v.
! This checks one identity between two production routines; it is not a
! reference value for the conductivity.
program test_velocity_commutator
   use precision_mod, only: rp
   use basis_mod, only: basis_init, nb
   use control_mod, only: control
   use charge_mod, only: charge
   use lattice_mod, only: lattice
   use hamiltonian_mod, only: hamiltonian
   use recursion_mod, only: recursion
   use logger_mod, only: g_logger
   use math_mod, only: init_math_operators, i_unit
   implicit none

   integer, parameter :: nsite = 5
   real(rp), parameter :: tolerance = 1.0e-12_rp
   type(control), target :: ctl
   type(lattice), target :: lat
   type(charge), target :: charge_obj
   type(hamiltonian), target :: ham
   type(recursion) :: rec
   logical :: failed

   failed = .false.
   call g_logger%init()
   call basis_init(1)
   call init_math_operators()
   call setup_fixture()

   call check_case(ccor=.true., hoh=.false.)
   call check_case(ccor=.true., hoh=.true.)
   call check_case(ccor=.false., hoh=.true.)
   call check_case(ccor=.false., hoh=.false.)

   if (failed) then
      write (*, '(a)') 'RESULT: FAIL'
      error stop 1
   end if
   write (*, '(a)') 'RESULT: PASS'

contains

   subroutine setup_fixture()
      integer :: k
      integer, allocatable :: seed(:)
      integer :: seed_size
      complex(rp) :: hop(nb, nb), hop_cc(nb, nb)

      call ctl%restore_to_default()
      call random_seed(size=seed_size)
      allocate(seed(seed_size), source=20261204)
      call random_seed(put=seed)

      lat%ntype = 1
      lat%kk = nsite
      lat%nmax = 0
      lat%alat = 1.0_rp
      lat%pbc = .false.
      allocate(lat%iz(nsite), lat%nn(nsite, 3), lat%cr(3, nsite), lat%atlist(1))
      ! The type's representative atom is the middle site, which has both neighbours.
      lat%atlist = 3
      lat%iz = 1
      lat%cr = 0.0_rp
      do k = 1, nsite
         lat%cr(1, k) = real(k, rp)
         ! Slot 2 is the neighbour at -x, slot 3 the one at +x; 0 past the chain ends.
         lat%nn(k, :) = [3, merge(k - 1, 0, k > 1), merge(k + 1, 0, k < nsite)]
      end do

      charge_obj%lattice => lat
      ham%charge => charge_obj
      ham%lattice => lat
      ham%control => ctl
      ham%v_alpha = [1.0_rp, 0.0_rp, 0.0_rp]
      ham%v_beta = ham%v_alpha
      allocate(ham%v_a(nb, nb, 3, 1), ham%v_b(nb, nb, 3, 1))
      allocate(ham%ee(nb, nb, 3, 1), ham%eecc(nb, nb, 3, 1), ham%lsham(nb, nb, 1), &
               ham%enim(nb, nb, 1), ham%obarm(nb, nb, 1), ham%velocity_scale(1))
      ham%velocity_scale = 1.0_rp
      ham%ee(:, :, 1, 1) = hermitian_block()
      hop = random_block()
      ham%ee(:, :, 2, 1) = hop
      ham%ee(:, :, 3, 1) = conjg(transpose(hop))
      ham%eecc(:, :, 1, 1) = hermitian_block()
      hop_cc = random_block()
      ham%eecc(:, :, 2, 1) = hop_cc
      ham%eecc(:, :, 3, 1) = conjg(transpose(hop_cc))
      ham%lsham(:, :, 1) = hermitian_block()
      ham%enim(:, :, 1) = hermitian_block()
      ham%obarm(:, :, 1) = hermitian_block()

      rec%lattice => lat
      rec%hamiltonian => ham
      rec%control => ctl
      allocate(rec%izero(nsite), rec%idum(nsite))
   end subroutine setup_fixture

   subroutine check_case(ccor, hoh)
      logical, intent(in) :: ccor, hoh
      complex(rp) :: psi(nb, 1, nsite), out(nb, 1, nsite), work(nb, 1, nsite, 3)
      complex(rp) :: h(nb*nsite, nb*nsite), v(nb*nsite, nb*nsite), commutator(nb*nsite, nb*nsite)
      real(rp) :: x(nb*nsite), error, scale
      integer :: j, l, col, row
      character(len=64) :: label

      ham%ccor_2c = ccor
      ham%hoh = hoh
      do j = 1, nsite
         do l = 1, nb
            col = l + nb*(j - 1)
            x(col) = lat%cr(1, j)*lat%alat
            psi = (0.0_rp, 0.0_rp)
            psi(l, 1, j) = (1.0_rp, 0.0_rp)
            rec%izero = 1
            call rec%kubo_ham_vec_matmul(psi, out, work, a=1.0_rp, b=0.0_rp)
            h(:, col) = reshape(out, [nb*nsite])
            rec%izero = 1
            if (hoh) then
               call rec%velo_hoh_vec_matmul(psi, out, work, [1.0_rp, 0.0_rp, 0.0_rp], .false.)
            else
               call rec%velo_vec_matmul(psi, out, [1.0_rp, 0.0_rp, 0.0_rp], .false.)
            end if
            v(:, col) = reshape(out, [nb*nsite])
         end do
      end do
      do col = 1, nb*nsite
         do row = 1, nb*nsite
            commutator(row, col) = i_unit*h(row, col)*(x(col) - x(row))
         end do
      end do
      scale = maxval(abs(commutator))
      error = maxval(abs(v - commutator))/scale
      write (label, '(a,l1,a,l1)') 'v = i[H, x] with ccor_2c=', ccor, ' hoh=', hoh
      write (*, '(a,es10.3,a,es10.3)') trim(label)//': max|v - i[H,x]|/max|i[H,x]| = ', error, &
         '  max|i[H,x]| = ', scale
      if (error > tolerance) then
         write (*, '(a)') 'FAIL: '//trim(label)
         failed = .true.
      end if
      if (hoh) return
      ! k-space blocks: slot m of the type is the bond from site 3 to lat%nn(3, m).
      call ham%build_realspace_velocity_operators()
      error = 0.0_rp
      do j = 2, 3
         col = nb*(lat%nn(3, j) - 1)
         error = max(error, maxval(abs(ham%v_a(:, :, j, 1) - v(nb*2 + 1:nb*3, col + 1:col + nb))))
      end do
      write (label, '(a,l1)') 'k-space v_a blocks = real-space v with ccor_2c=', ccor
      write (*, '(a,es10.3)') trim(label)//': max|difference|/max|i[H,x]| = ', error/scale
      if (error/scale > tolerance) then
         write (*, '(a)') 'FAIL: '//trim(label)
         failed = .true.
      end if
   end subroutine check_case

   function random_block() result(block)
      complex(rp) :: block(nb, nb)
      real(rp) :: re(nb, nb), im(nb, nb)
      call random_number(re)
      call random_number(im)
      block = cmplx(re - 0.5_rp, im - 0.5_rp, rp)
   end function random_block

   function hermitian_block() result(block)
      complex(rp) :: block(nb, nb)
      block = random_block()
      block = 0.5_rp*(block + conjg(transpose(block)))
   end function hermitian_block

end program test_velocity_commutator
