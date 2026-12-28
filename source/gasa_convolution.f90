! Periodic real-space block action on a bulk or open-z torus.  Batch all right-hand sides.
! Cell indices are 1 + ix + n*(iy + n*iz), with ix,iy,iz starting at zero.
module gasa_convolution_mod
   use precision_mod, only: rp
#ifdef USE_GASA_FFTW
   use iso_c_binding, only: c_ptr, c_int, c_double, c_loc, c_null_ptr, c_associated
#endif
   implicit none
   private
   public :: gasa_plan, conv_init, conv_apply, conv_inverse, conv_free

   ! Each plan owns its buffers. Do not copy it or share it between threads.
   type :: gasa_plan
      private
      integer :: m = 0, nrhs = 0, n = 0, nc = 0
      complex(rp), allocatable :: a(:,:,:), b(:,:,:)
#ifdef USE_GASA_FFTW
      type(c_ptr) :: forward = c_null_ptr, backward = c_null_ptr
#else
      complex(rp), allocatable :: w(:,:)
#endif
   end type

   complex(rp), parameter :: one = (1.0_rp,0.0_rp), zero = (0.0_rp,0.0_rp)
#ifdef USE_GASA_FFTW
   integer(c_int), parameter :: fftw_estimate = 64_c_int
   interface
      function plan_many(rank,dims,batch,x,ix,sx,dx,y,iy,sy,dy,sign,flags) &
            bind(C,name="fftw_plan_many_dft") result(p)
         import :: c_ptr,c_int
         integer(c_int), value :: rank,batch,sx,dx,sy,dy,sign,flags
         integer(c_int), intent(in) :: dims(*),ix(*),iy(*)
         type(c_ptr), value :: x,y
         type(c_ptr) :: p
      end function
      subroutine execute(p,x,y) bind(C,name="fftw_execute_dft")
         import :: c_ptr
         type(c_ptr), value :: p,x,y
      end subroutine
      subroutine destroy(p) bind(C,name="fftw_destroy_plan")
         import :: c_ptr
         type(c_ptr), value :: p
      end subroutine
   end interface
#endif
contains
   subroutine conv_init(plan,m,n,nz,nrhs)
      type(gasa_plan), intent(inout), target :: plan
      integer, intent(in) :: m,n
      integer, optional, intent(in) :: nz,nrhs
#ifdef USE_GASA_FFTW
      integer(c_int) :: dims(3),batch
      type(c_ptr) :: a,b
#else
      integer :: j,k
      real(rp) :: angle
#endif
      call conv_free(plan)
      if (m<1 .or. n<1) error stop "gasa: invalid convolution dimensions"
      plan%m = m
      plan%n = n
      plan%nc = n**3
      if (present(nz)) then
         if (nz/=n.and.nz/=1) error stop 'GASA invalid convolution depth'
         plan%nc=n*n*nz
      end if
      plan%nrhs=m
      if (present(nrhs)) plan%nrhs=nrhs
      if (plan%nrhs<1) error stop 'GASA empty convolution batch'
      allocate(plan%a(m,plan%nrhs,plan%nc), plan%b(m,plan%nrhs,plan%nc))
#ifdef USE_GASA_FFTW
      if (rp/=c_double) error stop "gasa: FFTW requires double precision"
      dims = [plan%nc/(n*n),n,n]
      batch = m*plan%nrhs
      a = c_loc(plan%a)
      b = c_loc(plan%b)
      ! In-place work on private buffers means external arrays need no special alignment.
      plan%forward = plan_many(3_c_int,dims,batch,a,dims,batch,1_c_int,a,dims,batch,1_c_int,-1_c_int,fftw_estimate)
      plan%backward = plan_many(3_c_int,dims,batch,b,dims,batch,1_c_int,b,dims,batch,1_c_int,1_c_int,fftw_estimate)
      if (.not.c_associated(plan%forward) .or. .not.c_associated(plan%backward)) then
         call conv_free(plan)
         error stop "gasa: FFTW plan creation failed"
      end if
#else
      allocate(plan%w(n,n))
      do k=0,n-1
         do j=0,n-1
            angle = -2.0_rp*acos(-1.0_rp)*real(mod(j*k,n),rp)/real(n,rp)
            plan%w(j+1,k+1) = cmplx(cos(angle),sin(angle),kind=rp)
         end do
      end do
#endif
   end subroutine

   subroutine conv_apply(plan,symbol,x,y)
      type(gasa_plan), intent(inout), target :: plan
      complex(rp), intent(in) :: symbol(plan%m,plan%m,plan%nc),x(plan%m,plan%nrhs,plan%nc)
      complex(rp), intent(out) :: y(plan%m,plan%nrhs,plan%nc)
      integer :: j,m
      complex(rp) :: scale
#ifdef USE_GASA_FFTW
      type(c_ptr) :: a
#else
      integer :: n,q
#endif
      if (plan%nc==0) error stop "gasa: uninitialized convolution plan"
      m = plan%m
      scale = one/real(plan%nc,rp)
#ifdef USE_GASA_FFTW
      a = c_loc(plan%a)
      plan%a(:,:,:) = x
      call execute(plan%forward,a,a)
#else
      n = plan%n
      q = m*plan%nrhs
      if (plan%nc==n*n) then
         call axis_dft('N',n,q,n,plan%w,x,plan%b)
         call axis_dft('N',n,q*n,1,plan%w,plan%b,plan%a)
      else
         call axis_dft('N',n,q,n*n,plan%w,x,plan%a)
         call axis_dft('N',n,q*n,n,plan%w,plan%a,plan%b)
         call axis_dft('N',n,q*n*n,1,plan%w,plan%b,plan%a)
      end if
#endif
      ! Combine inverse normalization with each block multiply.
      !$omp parallel do schedule(static) if(m>=72.and.plan%nc>=8)
      do j=1,plan%nc
         call zgemm('N','N',m,plan%nrhs,m,scale,symbol(1,1,j),m,plan%a(1,1,j),m,zero,plan%b(1,1,j),m)
      end do
      !$omp end parallel do
      call backward(plan,y)
   end subroutine

   ! Load Fourier-space seeds on the same real-space grid as conv_apply.
   subroutine conv_inverse(plan,x)
      type(gasa_plan), intent(inout) :: plan
      complex(rp), intent(inout) :: x(plan%m,plan%nrhs,plan%nc)
      if (plan%nc==0) error stop "gasa: uninitialized convolution plan"
      plan%b(:,:,:)=x/real(plan%nc,rp)
      call backward(plan,x)
   end subroutine

   subroutine backward(plan,y)
      type(gasa_plan), intent(inout), target :: plan
      complex(rp), intent(out) :: y(plan%m,plan%nrhs,plan%nc)
#ifdef USE_GASA_FFTW
      type(c_ptr) :: b
      b=c_loc(plan%b)
      call execute(plan%backward,b,b)
      y = plan%b
#else
      integer :: n,q
      n=plan%n
      q=plan%m*plan%nrhs
      if (plan%nc==n*n) then
         call axis_dft('C',n,q,n,plan%w,plan%b,plan%a)
         call axis_dft('C',n,q*n,1,plan%w,plan%a,y)
      else
         call axis_dft('C',n,q,n*n,plan%w,plan%b,plan%a)
         call axis_dft('C',n,q*n,n,plan%w,plan%a,plan%b)
         call axis_dft('C',n,q*n*n,1,plan%w,plan%b,y)
      end if
#endif
   end subroutine

#ifndef USE_GASA_FFTW
   ! The first input axis groups all channels and all faster spatial indices.
   subroutine axis_dft(direction,n,stride,blocks,w,u,v)
      character, intent(in) :: direction
      integer, intent(in) :: n,stride,blocks
      complex(rp), intent(in) :: w(n,n),u(stride,n,blocks)
      complex(rp), intent(out) :: v(stride,n,blocks)
      integer :: j
      do j=1,blocks
         call zgemm('N',direction,stride,n,n,one,u(1,1,j),stride,w,n,zero,v(1,1,j),stride)
      end do
   end subroutine
#endif

   subroutine conv_free(plan)
      type(gasa_plan), intent(inout) :: plan
#ifdef USE_GASA_FFTW
      if (c_associated(plan%forward)) call destroy(plan%forward)
      if (c_associated(plan%backward)) call destroy(plan%backward)
      plan%forward = c_null_ptr
      plan%backward = c_null_ptr
#else
      if (allocated(plan%w)) deallocate(plan%w)
#endif
      if (allocated(plan%a)) deallocate(plan%a)
      if (allocated(plan%b)) deallocate(plan%b)
      plan%nrhs=0
      plan%m=0
      plan%n=0
      plan%nc=0
   end subroutine
end module gasa_convolution_mod
