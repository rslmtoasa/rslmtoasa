!------------------------------------------------------------------------------
! RS-LMTO-ASA
!------------------------------------------------------------------------------
!
! MODULE: bdg_gpu_mod
!
!> Stage 4 GPU bridge: batched cuSOLVER eigensolves for the k-space BdG loop.
!> Without CUDA or a device, ctx%active stays .false. and bdg_iterate uses its
!> CPU path. The real-space Chebyshev GPU path runs on rsrec_cuda_backend.
!------------------------------------------------------------------------------
module bdg_gpu_mod
   use iso_c_binding, only: c_ptr, c_null_ptr, c_associated, c_int, c_double, c_loc
   use precision_mod, only: rp
   use mpi_mod, only: rank, g_parallel_context, get_cuda_device_override
   use logger_mod, only: g_logger
   use string_mod, only: int2str
   implicit none
   private

   public :: bdg_gpu_context
   public :: bdg_gpu_init
   public :: bdg_gpu_solve_batch
   public :: bdg_gpu_destroy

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

contains

   !> @brief Open the k-space cuSOLVER context if requested. Device choice follows the reciprocal CUDA backend:
   !>        MPI local rank, or RSLMTO_CUDA_DEVICE; ctx%active stays .false. (CPU path) when no device can be used.
   subroutine bdg_gpu_init(ctx, requested)
      type(bdg_gpu_context), intent(inout) :: ctx
      logical, intent(in) :: requested
#ifdef USE_CUDA_RECIPROCAL
      integer(c_int) :: ndev, rc
      integer :: sel_dev, override_dev
      logical :: valid, override_set, override_valid
#endif

      ctx%handle = c_null_ptr
      ctx%active = .false.
      ctx%device = -1
      if (.not. requested) return

#ifdef USE_CUDA_RECIPROCAL
      ndev = 0_c_int
      rc = rslmto_reciprocal_cuda_device_count(ndev)
      if (rc /= 0_c_int .or. ndev <= 0_c_int) then
         call g_logger%warning('bdg(gpu): no CUDA device found; using the CPU path', __FILE__, __LINE__)
         return
      end if
      call get_cuda_device_override(override_dev, override_set, override_valid)
      if (override_set .and. .not. override_valid) then
         call g_logger%error('bdg(gpu): RSLMTO_CUDA_DEVICE must be a non-negative integer; using the CPU path', &
                             __FILE__, __LINE__)
         return
      end if
      if (override_set) then
         call g_parallel_context%device_index(int(ndev), sel_dev, valid, override_dev)
      else
         call g_parallel_context%device_index(int(ndev), sel_dev, valid)
      end if
      if (.not. valid) then
         call g_logger%error('bdg(gpu): MPI local-rank/device mapping is invalid (set RSLMTO_CUDA_DEVICE only for '// &
                             'intentional sharing); using the CPU path', __FILE__, __LINE__)
         return
      end if
      ctx%handle = rslmto_reciprocal_cuda_create(int(sel_dev, c_int))
      if (.not. c_associated(ctx%handle)) then
         call g_logger%warning('bdg(gpu): CUDA context creation failed; using the CPU path', __FILE__, __LINE__)
         return
      end if
      ctx%device = sel_dev
      ctx%active = .true.
      if (rank == 0) call g_logger%info('bdg(gpu): k-space batched cuSOLVER active on device '//int2str(sel_dev), &
                                        __FILE__, __LINE__)
#else
      call g_logger%warning('bdg(gpu): executable built without CUDA reciprocal support; using the CPU path', &
                            __FILE__, __LINE__)
#endif
   end subroutine bdg_gpu_init

   !> @brief Solve nbatch Hermitian nmat x nmat eigenproblems with cuSOLVER on an active context (fatal on failure).
   subroutine bdg_gpu_solve_batch(ctx, nmat, nbatch, h_batch, evals_batch, evecs_batch)
      type(bdg_gpu_context), intent(in) :: ctx
      integer, intent(in) :: nmat, nbatch
      complex(rp), target, intent(in) :: h_batch(nmat, nmat, nbatch)
      real(rp), target, intent(out) :: evals_batch(nmat, nbatch)
      complex(rp), target, intent(out) :: evecs_batch(nmat, nmat, nbatch)
#ifdef USE_CUDA_RECIPROCAL
      integer(c_int) :: rc

      if (nbatch <= 0) return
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
      if (rc /= 0_c_int) call g_logger%fatal('bdg(gpu): cuSOLVER batch solve failed (rc='//int2str(int(rc))//')', &
                                             __FILE__, __LINE__)
#else
      call g_logger%fatal('bdg(gpu): bdg_gpu_solve_batch called without CUDA reciprocal support', __FILE__, __LINE__)
#endif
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

end module bdg_gpu_mod
