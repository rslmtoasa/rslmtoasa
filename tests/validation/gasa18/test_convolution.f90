program test_convolution
   use precision_mod, only: rp
   use iso_fortran_env, only: int64
   use gasa_convolution_mod
   implicit none
   integer :: n,m
   type(gasa_plan) :: plan
   do m=9,18,9
      do n=8,16,4
         call trial(m,n,merge(202,2,n==8.and.m==9))
      end do
   end do
   call conv_free(plan)
   call conv_free(plan)
contains
   subroutine trial(m,n,steps)
      integer,intent(in) :: m,n,steps
      integer,parameter :: nd=7
      integer,parameter :: shift(3,nd)=reshape([0,0,0,1,0,0,0,2,-1,2,1,-3,-1,-1,3,11,-9,13,-1,7,-19],[3,nd])
      integer :: i,j,p,r,k(3),t(3),l,ir
      integer(int64) :: start,finish,rate
      complex(rp),allocatable :: s(:,:,:),x(:,:,:),y(:,:,:),u(:,:,:),h(:,:,:)
      complex(rp) :: phase
      real(rp) :: err,theta,secs
      allocate(s(m,m,n**3),x(m,m,n**3),y(m,m,n**3),u(m,m,n**3),h(m,m,nd))
      do l=1,nd
         do j=1,m
            do i=1,m
               h(i,j,l)=cmplx(cos(0.03_rp*i*j*l),sin(0.23_rp*(i+2*j*l)),kind=rp)/m
            end do
         end do
      end do
      do p=1,n**3
         do j=1,m
            do i=1,m
               x(i,j,p)=cmplx(sin(0.47_rp*(i*j+p)),cos(0.57_rp*(i+j*p)),kind=rp)
            end do
         end do
      end do
      s=0
      u=0
      do r=1,n**3
         k=[mod(r-1,n),mod((r-1)/n,n),(r-1)/(n*n)]
         do l=1,nd
            theta=-2*acos(-1.0_rp)*real(dot_product(shift(:,l),k),rp)/real(n,rp)
            phase=exp(cmplx(0.0_rp,theta,kind=rp))
            s(:,:,r)=s(:,:,r)+phase*h(:,:,l)
            t=modulo(k-shift(:,l),n)
            ir=1+t(1)+n*(t(2)+n*t(3))
            u(:,:,r)=u(:,:,r)+matmul(h(:,:,l),x(:,:,ir))
         end do
      end do
      call conv_init(plan,m,n)
      call conv_apply(plan,s,x,y)
      err=maxval(abs(y-u))
      if (.not.(err < 1e-12_rp)) then
         print *,err
         error stop "Convolution error"
      end if
      call system_clock(start,rate)
      do l=1,steps
         call conv_apply(plan,s,x,y)
      end do
      call system_clock(finish)
      secs=real(finish-start,rp)/real(rate,rp)
      err=maxval(abs(y-u))
      if (.not.(err < 1e-12_rp)) error stop "Repeat convolution error"
      print '(3i7,es15.5,f12.6,f12.6)',m,n,steps,err,secs,secs*1e3_rp/steps
   end subroutine
end program
