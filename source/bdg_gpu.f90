!------------------------------------------------------------------------------
! RS-LMTO-ASA
!------------------------------------------------------------------------------
!
! MODULE: bdg_gpu_mod
!
!> Stage 4 GPU acceleration bridge for k-space (batched cuSOLVER) and
!> real-space Chebyshev (rsrec CUDA plugin) Bogoliubov-de Gennes solvers.
!> Automatically falls back to OpenMP-parallel CPU execution when built
!> without CUDA or when no CUDA device is available at runtime.
!------------------------------------------------------------------------------
module bdg_gpu_mod
   use iso_c_binding, only: c_ptr, c_null_ptr, c_associated, c_int, c_double, c_loc
   use precision_mod, only: rp
   use mpi_mod, only: rank, g_parallel_context
   use logger_mod, only: g_logger
   use string_mod, only: int2str
   implicit none
   private

   public :: bdg_gpu_context
   public :: bdg_gpu_init
   public :: bdg_gpu_solve_batch
   public :: bdg_gpu_destroy
   public :: bdg_rs_gpu_open
   public :: bdg_rs_gpu_close
   public :: bdg_rs_gpu_set_hamiltonian
   public :: bdg_rs_build_nambu_blocks
   public :: bdg_rs_gpu_cheb_moments

   type :: bdg_gpu_context
      type(c_ptr) :: handle = c_null_ptr
      logical :: active = .false.
      integer :: device = -1
   end type bdg_gpu_context

#ifdef USE_CUDA_RECIPROCAL
   !> Values of enum rslmto_reciprocal_cuda_solver_strategy in cuda/reciprocal_cuda.h.
   integer(c_int), parameter :: zheevd_serial = 0_c_int, zheevj_batched = 1_c_int, zheev_batched = 4_c_int

   interface
      function rslmto_reciprocal_cuda_device_count(count) bind(C, name='rslmto_reciprocal_cuda_device_count')
         import :: c_int
         integer(c_int), intent(out) :: count
         integer(c_int) :: rslmto_reciprocal_cuda_device_count
      end function rslmto_reciprocal_cuda_device_count

      function rslmto_reciprocal_cuda_create(device) bind(C, name='rslmto_reciprocal_cuda_create')
         import :: c_int, c_ptr
         integer(c_int), value :: device
         type(c_ptr) :: rslmto_reciprocal_cuda_create
      end function rslmto_reciprocal_cuda_create

      function rslmto_reciprocal_cuda_solve_zheevd_batch(context, n, batch_size, host_h, host_w, host_v, req_v) &
         bind(C, name='rslmto_reciprocal_cuda_solve_zheevd_batch')
         import :: c_ptr, c_int, c_double
         type(c_ptr), value :: context
         integer(c_int), value :: n, batch_size, req_v
         type(c_ptr), value :: host_h, host_v
         real(c_double), intent(out) :: host_w(*)
         integer(c_int) :: rslmto_reciprocal_cuda_solve_zheevd_batch
      end function rslmto_reciprocal_cuda_solve_zheevd_batch

      function rslmto_reciprocal_cuda_set_solver_strategy(context, strategy) &
         bind(C, name='rslmto_reciprocal_cuda_set_solver_strategy')
         import :: c_ptr, c_int
         type(c_ptr), value :: context
         integer(c_int), value :: strategy
         integer(c_int) :: rslmto_reciprocal_cuda_set_solver_strategy
      end function rslmto_reciprocal_cuda_set_solver_strategy

      subroutine rslmto_reciprocal_cuda_destroy(context) bind(C, name='rslmto_reciprocal_cuda_destroy')
         import :: c_ptr
         type(c_ptr), value :: context
      end subroutine rslmto_reciprocal_cuda_destroy
   end interface
#endif

#ifdef USE_CUDA_PLUGIN
   interface
      function rsrec_cuda_device_count(count) bind(C, name='rsrec_cuda_device_count')
         import :: c_int
         integer(c_int), intent(out) :: count
         integer(c_int) :: rsrec_cuda_device_count
      end function rsrec_cuda_device_count

      function rsrec_cuda_create(kk, nb, nnmax, ntype, nmax, device) bind(C, name='rsrec_cuda_create')
         import :: c_int, c_ptr
         integer(c_int), value :: kk, nb, nnmax, ntype, nmax, device
         type(c_ptr) :: rsrec_cuda_create
      end function rsrec_cuda_create

      subroutine rsrec_cuda_destroy(ctx) bind(C, name='rsrec_cuda_destroy')
         import :: c_ptr
         type(c_ptr), value :: ctx
      end subroutine rsrec_cuda_destroy

      function rsrec_cuda_set_hamiltonian(ctx, ee, hall, lsham, nn, iz, eeo, hallo, enim, eecc, hallcc) &
         bind(C, name='rsrec_cuda_set_hamiltonian')
         import :: c_ptr, c_int
         type(c_ptr), value :: ctx, ee, hall, lsham, nn, iz, eeo, hallo, enim, eecc, hallcc
         integer(c_int) :: rsrec_cuda_set_hamiltonian
      end function rsrec_cuda_set_hamiltonian

      function rsrec_cuda_chebyshev_moments(ctx, psi0, lld, a, b, mu_out) bind(C, name='rsrec_cuda_chebyshev_moments')
         import :: c_ptr, c_int, c_double
         type(c_ptr), value :: ctx, psi0, mu_out
         integer(c_int), value :: lld
         real(c_double), value :: a, b
         integer(c_int) :: rsrec_cuda_chebyshev_moments
      end function rsrec_cuda_chebyshev_moments

      function rsrec_cuda_set_precision(ctx, prec) bind(C, name='rsrec_cuda_set_precision')
         import :: c_ptr, c_int
         type(c_ptr), value :: ctx
         integer(c_int), value :: prec
         integer(c_int) :: rsrec_cuda_set_precision
      end function rsrec_cuda_set_precision
   end interface
#endif

contains

   !> @brief Initialize k-space CUDA eigensolver context if requested and available.
   subroutine bdg_gpu_init(ctx, requested)
      type(bdg_gpu_context), intent(inout) :: ctx
      logical, intent(in) :: requested
#ifdef USE_CUDA_RECIPROCAL
      integer(c_int) :: ndev, rc
      integer :: sel_dev
      logical :: valid
#endif

      ctx%handle = c_null_ptr
      ctx%active = .false.
      ctx%device = -1
      if (.not. requested) return

#ifdef USE_CUDA_RECIPROCAL
      ndev = 0_c_int
      rc = rslmto_reciprocal_cuda_device_count(ndev)
      if (rc /= 0_c_int .or. ndev <= 0_c_int) then
         if (rank == 0) call g_logger%warning('bdg(gpu): no CUDA device found; falling back to CPU batched solver', &
                                              __FILE__, __LINE__)
         return
      end if
      call g_parallel_context%device_index(int(ndev), sel_dev, valid)
      if (.not. valid) sel_dev = mod(max(rank, 0), int(ndev))
      ctx%handle = rslmto_reciprocal_cuda_create(int(sel_dev, c_int))
      if (.not. c_associated(ctx%handle)) then
         if (rank == 0) call g_logger%warning('bdg(gpu): CUDA context creation failed; falling back to CPU batched solver', &
                                              __FILE__, __LINE__)
         return
      end if
      ctx%device = sel_dev
      ctx%active = .true.
      if (rank == 0) call g_logger%info('bdg(gpu): k-space batched cuSOLVER active on device '//int2str(sel_dev), &
                                        __FILE__, __LINE__)
#else
      if (rank == 0) call g_logger%warning( &
         'bdg(gpu): executable built without CUDA reciprocal support; falling back to CPU batched solver', &
         __FILE__, __LINE__)
#endif
   end subroutine bdg_gpu_init

   !> @brief Solve a batch of nbatch Hermitian nmat x nmat eigenproblems on GPU (cuSOLVER) or CPU (OpenMP zheev).
   subroutine bdg_gpu_solve_batch(ctx, nmat, nbatch, h_batch, evals_batch, evecs_batch)
      type(bdg_gpu_context), intent(in) :: ctx
      integer, intent(in) :: nmat, nbatch
      complex(rp), target, intent(in) :: h_batch(nmat, nmat, nbatch)
      real(rp), target, intent(out) :: evals_batch(nmat, nbatch)
      complex(rp), target, intent(out) :: evecs_batch(nmat, nmat, nbatch)
      integer :: ib, lwork, info, err_info
      complex(rp) :: wquery(1)
      complex(rp), allocatable :: work(:)
      real(rp), allocatable :: rwork(:)
      external :: zheev
#ifdef USE_CUDA_RECIPROCAL
      integer(c_int) :: rc
#endif

      if (nbatch <= 0) return

#ifdef USE_CUDA_RECIPROCAL
      if (ctx%active .and. c_associated(ctx%handle)) then
         ! cuSOLVER ZheevjBatched accepts n <= 32 only; XsyevBatched takes any n.
         if (nmat <= 32 .and. nbatch > 1) then
            rc = rslmto_reciprocal_cuda_set_solver_strategy(ctx%handle, zheevj_batched)
         else if (nbatch > 1) then
            rc = rslmto_reciprocal_cuda_set_solver_strategy(ctx%handle, zheev_batched)
            ! Older CUDA toolkits lack XsyevBatched: use the serial Zheevd loop.
            if (rc /= 0_c_int) rc = rslmto_reciprocal_cuda_set_solver_strategy(ctx%handle, zheevd_serial)
         else
            rc = rslmto_reciprocal_cuda_set_solver_strategy(ctx%handle, zheevd_serial)
         end if
         rc = rslmto_reciprocal_cuda_solve_zheevd_batch(ctx%handle, int(nmat, c_int), int(nbatch, c_int), &
                                                        c_loc(h_batch(1, 1, 1)), evals_batch(1, 1), &
                                                        c_loc(evecs_batch(1, 1, 1)), 1_c_int)
         if (rc == 0_c_int) return
         if (rank == 0) call g_logger%warning('bdg(gpu): cuSOLVER batch failed (rc='//int2str(int(rc))//'); falling back to CPU', &
                                              __FILE__, __LINE__)
      end if
#endif

      ! CPU batched fallback (OpenMP-parallel over batch entries)
      evecs_batch = h_batch
      allocate (rwork(max(1, 3*nmat - 2)))
      call zheev('V', 'U', nmat, evecs_batch(1, 1, 1), nmat, evals_batch(1, 1), wquery, -1, rwork, info)
      lwork = max(1, int(real(wquery(1), rp)))
      deallocate (rwork)

      err_info = 0
      !$omp parallel default(shared) private(ib, work, rwork, info)
      allocate (work(lwork), rwork(max(1, 3*nmat - 2)))
      !$omp do schedule(static)
      do ib = 1, nbatch
         call zheev('V', 'U', nmat, evecs_batch(1, 1, ib), nmat, evals_batch(1, ib), work, lwork, rwork, info)
         if (info /= 0) then
            !$omp critical(bdg_gpu_err)
            if (err_info == 0) err_info = info
            !$omp end critical(bdg_gpu_err)
         end if
      end do
      !$omp end do
      deallocate (work, rwork)
      !$omp end parallel
      if (err_info /= 0) call g_logger%fatal('[bdg_gpu.bdg_gpu_solve_batch]: zheev failed with info='//int2str(err_info), &
                                             __FILE__, __LINE__)
   end subroutine bdg_gpu_solve_batch

   subroutine bdg_gpu_destroy(ctx)
      type(bdg_gpu_context), intent(inout) :: ctx
#ifdef USE_CUDA_RECIPROCAL
      if (ctx%active .and. c_associated(ctx%handle)) then
         call rslmto_reciprocal_cuda_destroy(ctx%handle)
      end if
#endif
      ctx%handle = c_null_ptr
      ctx%active = .false.
      ctx%device = -1
   end subroutine bdg_gpu_destroy

   !> @brief Open one rsrec CUDA context at the requested Chebyshev precision (ctx%active = .false. if unavailable).
   subroutine bdg_rs_gpu_open(ctx, kk, nb_in, nnmax, ntype, nmax, fp64)
      type(bdg_gpu_context), intent(out) :: ctx
      integer, intent(in) :: kk, nb_in, nnmax, ntype, nmax
      logical, intent(in) :: fp64
#ifdef USE_CUDA_PLUGIN
      integer(c_int) :: ndev, rc
      integer :: sel_dev
      logical :: valid

      ! Shared memory per block in rsrec_gpu.cu stays within the 48 KB default limit up to nb = 36 (spd Nambu).
      if (2*nb_in > 36) return
      ndev = 0_c_int
      rc = rsrec_cuda_device_count(ndev)
      if (rc /= 0_c_int .or. ndev <= 0_c_int) return
      call g_parallel_context%device_index(int(ndev), sel_dev, valid)
      if (.not. valid) sel_dev = mod(max(rank, 0), int(ndev))
      ctx%handle = rsrec_cuda_create(int(kk, c_int), int(2*nb_in, c_int), int(nnmax, c_int), &
                                     int(ntype, c_int), int(nmax, c_int), int(sel_dev, c_int))
      if (.not. c_associated(ctx%handle)) return
      rc = rsrec_cuda_set_precision(ctx%handle, merge(1_c_int, 0_c_int, fp64))
      if (rc /= 0_c_int) then
         call rsrec_cuda_destroy(ctx%handle)
         ctx%handle = c_null_ptr
         return
      end if
      ctx%device = sel_dev
      ctx%active = .true.
#endif
   end subroutine bdg_rs_gpu_open

   !> @brief Release the rsrec CUDA context opened by bdg_rs_gpu_open.
   subroutine bdg_rs_gpu_close(ctx)
      type(bdg_gpu_context), intent(inout) :: ctx
#ifdef USE_CUDA_PLUGIN
      if (ctx%active .and. c_associated(ctx%handle)) call rsrec_cuda_destroy(ctx%handle)
#endif
      ctx%handle = c_null_ptr
      ctx%active = .false.
      ctx%device = -1
   end subroutine bdg_rs_gpu_close

   !> @brief Build explicit (2*nb x 2*nb) Nambu real-space blocks for GPU rsrec_cuda_set_hamiltonian.
   subroutine bdg_rs_build_nambu_blocks(nb_in, norb_in, ee_c, hall_c, iz, nmax, mu, delta_type, delta_local, &
                                        ee_nambu, hall_nambu)
      integer, intent(in) :: nb_in, norb_in, iz(:), nmax
      complex(rp), intent(in) :: ee_c(:, :, :, :), hall_c(:, :, :, :)
      real(rp), intent(in) :: mu
      complex(rp), intent(in) :: delta_type(:, :), delta_local(:, :)
      complex(rp), allocatable, intent(out) :: ee_nambu(:, :, :, :), hall_nambu(:, :, :, :)
      integer :: n2, ntype, nnmax_e, nnmax_h, it, s, ineigh, L, p
      complex(rp) :: dval

      n2 = 2*nb_in
      nnmax_e = size(ee_c, 3)
      ntype = size(ee_c, 4)
      allocate (ee_nambu(n2, n2, nnmax_e, ntype))
      ee_nambu = (0.0_rp, 0.0_rp)
      do it = 1, ntype
         do ineigh = 1, nnmax_e
            ee_nambu(1:nb_in, 1:nb_in, ineigh, it) = ee_c(:, :, ineigh, it)
            ee_nambu(nb_in + 1:n2, nb_in + 1:n2, ineigh, it) = -conjg(ee_c(:, :, ineigh, it))
         end do
         do p = 1, nb_in
            ee_nambu(p, p, 1, it) = ee_nambu(p, p, 1, it) - cmplx(mu, 0.0_rp, rp)
            ee_nambu(nb_in + p, nb_in + p, 1, it) = ee_nambu(nb_in + p, nb_in + p, 1, it) + cmplx(mu, 0.0_rp, rp)
         end do
         do L = 1, norb_in
            dval = delta_type(L, it)
            ee_nambu(L, nb_in + norb_in + L, 1, it) = dval
            ee_nambu(norb_in + L, nb_in + L, 1, it) = -dval
            ee_nambu(nb_in + L, norb_in + L, 1, it) = -conjg(dval)
            ee_nambu(nb_in + norb_in + L, L, 1, it) = conjg(dval)
         end do
      end do

      if (nmax > 0 .and. size(hall_c, 4) >= nmax) then
         nnmax_h = size(hall_c, 3)
         allocate (hall_nambu(n2, n2, nnmax_h, nmax))
         hall_nambu = (0.0_rp, 0.0_rp)
         do s = 1, nmax
            do ineigh = 1, nnmax_h
               hall_nambu(1:nb_in, 1:nb_in, ineigh, s) = hall_c(:, :, ineigh, s)
               hall_nambu(nb_in + 1:n2, nb_in + 1:n2, ineigh, s) = -conjg(hall_c(:, :, ineigh, s))
            end do
            do p = 1, nb_in
               hall_nambu(p, p, 1, s) = hall_nambu(p, p, 1, s) - cmplx(mu, 0.0_rp, rp)
               hall_nambu(nb_in + p, nb_in + p, 1, s) = hall_nambu(nb_in + p, nb_in + p, 1, s) + cmplx(mu, 0.0_rp, rp)
            end do
            do L = 1, norb_in
               dval = delta_local(L, s)
               hall_nambu(L, nb_in + norb_in + L, 1, s) = dval
               hall_nambu(norb_in + L, nb_in + L, 1, s) = -dval
               hall_nambu(nb_in + L, norb_in + L, 1, s) = -conjg(dval)
               hall_nambu(nb_in + norb_in + L, L, 1, s) = conjg(dval)
            end do
         end do
      else
         allocate (hall_nambu(n2, n2, 1, 0))
      end if
   end subroutine bdg_rs_build_nambu_blocks

   !> @brief Upload the Nambu blocks of the current Delta to the open rsrec context (ok = .false. on failure).
   subroutine bdg_rs_gpu_set_hamiltonian(ctx, nmax, ee_nambu, hall_nambu, nn, iz, ok)
      type(bdg_gpu_context), intent(in) :: ctx
      integer, intent(in) :: nmax
      complex(rp), target, intent(in) :: ee_nambu(:, :, :, :), hall_nambu(:, :, :, :)
      integer, target, intent(in) :: nn(:, :), iz(:)
      logical, intent(out) :: ok
#ifdef USE_CUDA_PLUGIN
      type(c_ptr) :: hall_ptr
      complex(rp), allocatable, target :: lsham_zero(:, :, :)
      integer(c_int) :: rc
#endif

      ok = .false.
#ifdef USE_CUDA_PLUGIN
      if (.not. ctx%active) return
      allocate (lsham_zero(size(ee_nambu, 1), size(ee_nambu, 2), size(ee_nambu, 4)))
      lsham_zero = (0.0_rp, 0.0_rp)
      hall_ptr = c_null_ptr
      if (nmax > 0 .and. size(hall_nambu, 4) >= nmax) hall_ptr = c_loc(hall_nambu(1, 1, 1, 1))
      rc = rsrec_cuda_set_hamiltonian(ctx%handle, c_loc(ee_nambu(1, 1, 1, 1)), hall_ptr, c_loc(lsham_zero(1, 1, 1)), &
                                      c_loc(nn(1, 1)), c_loc(iz(1)), c_null_ptr, c_null_ptr, c_null_ptr, &
                                      c_null_ptr, c_null_ptr)
      ok = (rc == 0_c_int)
#endif
   end subroutine bdg_rs_gpu_set_hamiltonian

   !> @brief Nambu Chebyshev moments from site site_i with the uploaded Hamiltonian (ok = .false. on failure).
   subroutine bdg_rs_gpu_cheb_moments(ctx, kk, nb_in, site_i, n_mom, a, mu_mom, ok)
      type(bdg_gpu_context), intent(in) :: ctx
      integer, intent(in) :: kk, nb_in, site_i, n_mom
      real(rp), intent(in) :: a
      complex(rp), target, intent(out) :: mu_mom(:, :, :)
      logical, intent(out) :: ok
#ifdef USE_CUDA_PLUGIN
      complex(rp), allocatable, target :: psi0(:, :, :)
      integer(c_int) :: rc
      integer :: p
#endif

      ok = .false.
#ifdef USE_CUDA_PLUGIN
      if (.not. ctx%active) return
      allocate (psi0(2*nb_in, 2*nb_in, kk))
      psi0 = (0.0_rp, 0.0_rp)
      do p = 1, 2*nb_in
         psi0(p, p, site_i) = (1.0_rp, 0.0_rp)
      end do
      rc = rsrec_cuda_chebyshev_moments(ctx%handle, c_loc(psi0(1, 1, 1)), int((n_mom - 2)/2, c_int), &
                                        real(a, c_double), 0.0_c_double, c_loc(mu_mom(1, 1, 1)))
      ok = (rc == 0_c_int)
#endif
   end subroutine bdg_rs_gpu_cheb_moments

end module bdg_gpu_mod
