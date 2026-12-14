program test_neighbor_capacity
   use precision_mod, only: rp
   use basis_mod, only: basis_init, nb
   use lattice_mod, only: lattice
   use charge_mod, only: charge
   use hamiltonian_mod, only: hamiltonian
   use recursion_mod, only: recursion
   use safe_alloc_mod, only: g_safe_alloc, safe_alloc
   use mpi_mod, only: g_parallel_context, parallel_context, rank, get_mpi_range
#ifdef USE_MPI
   use mpi
#endif
   implicit none
   type(lattice), target :: lat
   type(charge), target :: ch
   type(hamiltonian), target :: ham
   type(recursion) :: rec
   integer :: ierr

#ifdef USE_MPI
   call MPI_Init(ierr)
#endif
   g_parallel_context = parallel_context()
#ifdef USE_SAFE_ALLOC
   g_safe_alloc = safe_alloc()
#endif
   call basis_init(1)
   lat%alat = 1.0_rp
   lat%n1 = 1
   lat%n2 = 1
   lat%n3 = 1
   lat%ntot = 1
   lat%a = 0.0_rp
   lat%strux_backend = 'strux_lib'
   call dense_graph(107, .false.)
   call dense_graph(1027, .true.)
   call finite_slots()
   call periodic_graph()
   call operator_storage()
#ifdef USE_MPI
   call MPI_Finalize(ierr)
#endif
contains
   subroutine dense_graph(n, flagged)
      integer, intent(in) :: n
      logical, intent(in) :: flagged
      integer :: i, j, k, isolated, order, labels(n)
      real(rp) :: crd(3, n)
      integer, allocatable :: nn(:, :)

      ! One isolated site and n-1 all-to-all sites. Exercise both the
      ! finite spatial bins and the masked (no active direction) search.
      lat%kk = n
      lat%pbc = flagged
      lat%b1 = .false.
      lat%b2 = .false.
      lat%b3 = .false.
      labels = 1
      do order = 1, 2
         isolated = merge(1, n/2, order == 1)
         crd = 0.0_rp
         crd(1, :) = [(real(i, rp), i=1,n)]
         crd(1, isolated) = -2*n
         call lat%build_neighbor_map([real(n, rp)], crd, labels, nn)
         if (size(nn, 2) /= n .or. nn(isolated, 1) /= 1) error stop 'Incorrect maximum slot or isolated coordination'
         do i = 1, n
            if (i == isolated) cycle
            if (nn(i, 1) /= n - 1) error stop 'Missing dense neighbors'
            k = 1
            do j = 1, n
               if (j == i .or. j == isolated) cycle
               k = k + 1
               if (nn(i, k) /= j) error stop 'Wrong directed edge or ordering'
            end do
         end do
      end do
      if (rank == 0) print '(a,i0,a,i0)', 'Shuffled dense graph sites=', n, ' max slots=', maxval(nn(:, 1))
      call lat%build_neighbor_map([0.0_rp], crd, labels, nn)
      if (any(nn(:, 1) /= 1)) error stop 'Zero cutoff lost onsite'
   end subroutine dense_graph

   subroutine finite_slots()
      real(rp) :: crd(3,3), vec(3,3), ref(3), disp(3,3,4)
      integer :: k, labels(3), slots(4)

      lat%pbc = .false.
      lat%kk = 3
      lat%ntot = 3
      labels = [1,2,3]
      crd = 0
      crd(1,:) = [0.0_rp,2.0_rp,1.0_rp]
      ! r2 can span more atoms than the electronic graph, or vice versa.
      call lat%build_neighbor_map([0.5_rp], crd, labels, lat%nn)
      call lat%clusba(6.25_rp, crd, 1, 3, 3, k, vec, cache_vectors=.false.)
      if (k /= 1) error stop 'Finite support exceeds the native row'
      call lat%build_neighbor_map([2.5_rp], crd, labels, lat%nn)
      call lat%clusba(1.5_rp**2, crd, 1, 3, 3, k, vec, cache_vectors=.false.)
      if (k /= 3 .or. any(vec(1,2:3) /= [2.0_rp,1.0_rp])) error stop 'Finite interleaved slots'
      open(12, status='scratch', form='unformatted')
      call lat%remd(crd, labels, [2,3,1], lat%nn, 3, 3, 3, 3, 4, disp, slots, ref)
      close(12)
      if (any(lat%nn(1,2:3) /= [2,3])) error stop 'Permutation of representatives'
      deallocate(lat%nn)
   end subroutine finite_slots

   subroutine periodic_graph()
      integer :: i, j, labels(8)
      integer, allocatable :: nn(:, :)
      real(rp) :: crd(3, 8), d(3), rev(3)
      logical :: tie

      ! Exactly two bins per direction. Each of the other seven sites
      ! must occur just once, even in a corner of the periodic box.
      lat%kk = 8
      lat%pbc = .true.
      lat%b1 = .true.
      lat%b2 = .true.
      lat%b3 = .true.
      labels = 1
      do i = 1, 3
         lat%a(i, i) = 2.4_rp
         crd(i, :) = [(merge(0.05_rp, 2.35_rp, btest(j, i - 1)), j=0,7)]
      end do
      call lat%build_neighbor_map([1.0_rp], crd, labels, nn)
      if (any(nn(:, 1) /= 8)) error stop 'Repeated periodic bin'
      do i = 1, 8
         do j = 1, 8
            if (count(nn(i, 2:8) == j) /= merge(0, 1, i == j)) error stop 'Invalid periodic edge'
         end do
      end do

      ! The shortest displacement requires a shift (+3,-1,0). Moving
      ! the destination by a further (+4,+2,0) cannot change the result.
      lat%a(:, 1) = [1.0_rp, 0.0_rp, 0.0_rp]
      lat%a(:, 2) = [3.2_rp, 1.0_rp, 0.0_rp]
      lat%b3 = .false.
      lat%kk = 2
      crd(:, 1) = 0.0_rp
      crd(:, 2) = [0.05_rp, 0.92_rp, 0.11_rp]
      do i = 1, 2
         call lat%f_wrap_coord_diff(2, crd, 1, 2, d, tie)
         call lat%f_wrap_coord_diff(2, crd, 2, 1, rev)
         if (tie .or. maxval(abs(d + rev)) > 1e-13_rp) error stop 'Skew image reversal'
         if (maxval(abs(d - [-0.15_rp,-0.08_rp,0.11_rp])) > 1e-13_rp) error stop 'Skew image missing'
         call lat%build_neighbor_map([0.21_rp], crd, labels, nn)
         if (any(nn(:, 2) /= [2, 1])) error stop 'Skew graph incomplete'
         crd(:, 2) = crd(:, 2) + 4*lat%a(:, 1) + 2*lat%a(:, 2)
      end do
      crd(:, 2) = 0.5_rp*lat%a(:, 1)
      call lat%f_wrap_coord_diff(2, crd, 1, 2, d, tie)
      if (.not. tie) error stop 'Ambiguous image not reported'
      if (rank == 0) print '(a)', 'Periodic bins, skew rewrapping, reverse and tie passed'
   end subroutine periodic_graph

   subroutine operator_storage()
      integer :: i, j, k, m, slot, first, last, owned, ids(4), slots(4)
      real(rp) :: crd(3, 4), vectors(3, 4), ref(3), disp(3, 4, 4), residual
      complex(rp) :: psi(nb, 1, 4), result(nb, 1, 4), expected(nb, 1, 4), work(nb, 1, 4, 3)

      lat%a = 0.0_rp
      lat%a(1, 1) = 8.0_rp
      lat%b2 = .false.
      lat%kk = 4
      lat%ntot = 4
      lat%nmax = 2
      lat%ntype = 4
      lat%nrec = 4
      ids = [1, 2, 3, 4]
      lat%iz = ids
      crd = 0.0_rp
      crd(1, :) = [2.4_rp, 7.9_rp, 0.9_rp, 7.4_rp]
      call lat%build_neighbor_map([1.25_rp], crd, ids, lat%nn)
      open(12, status='scratch', form='unformatted')
      call lat%remd(crd, ids, ids, lat%nn, 4, 4, 4, 4, 4, disp, slots, ref)
      close(12)
      if (any(lat%nn(:, 1) /= [1, 3, 2, 2])) error stop 'Uneven coordination'
      call lat%clusba(1.25_rp**2, crd, 2, 4, 4, k, vectors, cache_vectors=.false.)
      if (k /= 3 .or. maxval(abs(vectors(1, 2:3) - [1.0_rp,-0.5_rp])) > 1e-13_rp) error stop 'Slot alignment'
      ch%lattice => lat
      ham%charge => ch
      ham%lattice => lat
      call ham%restore_to_default()
      if (any([size(ham%ee, 3), size(ham%eecc, 3), size(ham%hall, 3), size(ham%hallcc, 3), &
               size(ham%eeo, 3), size(ham%eeoee, 3), size(ham%v_a, 3), size(ham%vo_b, 3), &
               size(ham%hall_glob, 3), size(ham%eecc_glob, 3)] /= 4)) error stop 'First-site sizing'
      ! Own two groups of rows, deliberately leaving empty owners at 3+ ranks.
      call get_mpi_range(rank, 2, first, last, owned)
      ham%ccor_2c = .true.
      do i = 2*first - 1, 2*last
         do slot = 1, lat%nn(i, 1)
            do m = 1, nb
               ham%ee(m,m,slot,i) = 0.25_rp
               ham%eecc(m,m,slot,i) = -0.125_rp
            end do
         end do
      end do
#ifdef USE_MPI
      call MPI_Allreduce(MPI_IN_PLACE, ham%ee, size(ham%ee), MPI_DOUBLE_COMPLEX, MPI_SUM, MPI_COMM_WORLD, ierr)
      call MPI_Allreduce(MPI_IN_PLACE, ham%eecc, size(ham%eecc), MPI_DOUBLE_COMPLEX, MPI_SUM, MPI_COMM_WORLD, ierr)
#endif
      ham%hall = ham%ee(:, :, :, 1:2)
      ham%hallcc = ham%eecc(:, :, :, 1:2)
      rec%hamiltonian => ham
      rec%lattice => lat
      allocate(rec%izero(0:4), rec%idum(0:4))
      rec%izero = [0, 1, 1, 1, 1]
      do i = 1, 4
         do j = 1, nb
            psi(j,1,i) = cmplx(i + j, i - j, rp)
         end do
      end do
      expected = psi
      expected(:, :, 2) = psi(:, :, 2) + psi(:, :, 3) + psi(:, :, 4)
      expected(:, :, 3) = psi(:, :, 3) + psi(:, :, 2)
      expected(:, :, 4) = psi(:, :, 4) + psi(:, :, 2)
      call rec%kubo_ham_vec_matmul(psi, result, work)
      residual = maxval(abs(result - 0.125_rp*expected))
      print '(a,i0,a,i0,a,es12.4)', 'rank=', rank, ' owned=', owned, ' max native action error=', residual
      if (.not. (residual <= 1e-13_rp)) error stop 'Native action mismatch'
   end subroutine operator_storage
end program test_neighbor_capacity
