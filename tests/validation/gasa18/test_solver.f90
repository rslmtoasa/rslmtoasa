! Complex periodic generalized pencil, both collinear and coupled-spin layouts.
program test_solver
   use precision_mod, only: rp
   use gasa_solver_mod, only: gasa_solve
   implicit none
   integer,parameter :: n=3, nc=n**3, lld=200
   complex(rp),allocatable :: h(:,:,:,:),o(:,:,:,:)
   complex(rp) :: phase
   integer :: m,ns,k,i,s
   real(rp) :: mu,mu1,x(18,0:2),y(18,0:2),st(8),err
   character(20) :: arg
   call get_command_argument(1,arg)
   do m=9,18,9
      ns=18/m
      allocate(h(m,m,nc,ns),o(m,m,nc,ns))
      h=0
      o=0
      do s=1,ns
         do k=1,nc
            phase=exp(cmplx(0.0_rp,2*acos(-1.0_rp)*mod(k-1,n)/n,rp))
            do i=1,m
               h(i,i,k,s)=0.035_rp*(i-5*s)+0.15_rp*real(phase,rp)
               o(i,i,k,s)=1.0_rp+0.1_rp*cos(real(k*i,rp))
               if (i==1) cycle
               h(i-1,i,k,s)=0.05_rp*conjg(phase)
               h(i,i-1,k,s)=conjg(h(i-1,i,k,s))
               o(i-1,i,k,s)=0.11_rp*phase
               o(i,i-1,k,s)=conjg(o(i-1,i,k,s))
            end do
         end do
      end do
      if (arg=='bad_metric') o(1,1,1,1)=-1.0_rp
      if (arg=='bad_h') h(1,2,1,1)=1.0_rp
      call gasa_solve('rs',n,lld,8.0_rp,h,o,mu,x,st)
      call gasa_solve('matched',n,lld,8.0_rp,h,o,mu1,y,st)
      err=max(maxval(abs(x-y)),abs(mu-mu1))
      if (.not.(err<1.e-11_rp)) error stop 'RS recurrence vs generalized Clenshaw'
      print *, 'block size, maximum matched discrepancy',m,err
      call gasa_solve('k',n,lld,8.0_rp,h,o,mu1,y,st)
      ! Shift the zero of energy in a nonorthogonal basis, H -> H + c O.
      h=h+0.25_rp*o
      call gasa_solve('k',n,lld,8.0_rp,h,o,mu,x,st)
      err=max(abs(mu-mu1-0.25_rp),maxval(abs(x(:,0)-y(:,0))), &
         maxval(abs(x(:,1)-y(:,1)-0.25_rp*y(:,0))), &
         maxval(abs(x(:,2)-y(:,2)-0.5_rp*y(:,1)-0.0625_rp*y(:,0))))
      if (.not.(err<1.e-11_rp)) error stop 'generalized energy gauge'
      print *, 'block size, maximum gauge discrepancy',m,err
      deallocate(h,o)
   end do
end program
