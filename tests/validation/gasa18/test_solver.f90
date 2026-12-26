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
   real(rp) :: hx(18,3:4),hy(18,3:4)
   real(rp),parameter :: shift=0.25_rp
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
      call gasa_solve('rs',n,lld,8.0_rp,h,o,mu1,y,st,hx)
      if (any(x/=y).or.mu/=mu1) error stop 'extra products changed RS occupation or lower moments'
      call gasa_solve('matched',n,lld,8.0_rp,h,o,mu1,y,st,hy)
      err=max(maxval(abs(hx-hy)),maxval(abs(x-y)),abs(mu-mu1))
      if (.not.(err<1.e-11_rp)) error stop 'RS fourth-order products vs generalized Clenshaw'
      print *, 'block size, maximum through fourth order',m,err
      call gasa_solve('k',n,lld,8.0_rp,h,o,mu1,y,st,hy)
      ! Shift the zero of energy in a nonorthogonal basis, H -> H + c O.
      h=h+shift*o
      call gasa_solve('k',n,lld,8.0_rp,h,o,mu,x,st,hx)
      err=max(abs(mu-mu1-shift),maxval(abs(x(:,0)-y(:,0))), &
         maxval(abs(x(:,1)-y(:,1)-shift*y(:,0))), &
         maxval(abs(x(:,2)-y(:,2)-2*shift*y(:,1)-shift**2*y(:,0))), &
         maxval(abs(hx(:,3)-hy(:,3)-3*shift*y(:,2)-3*shift**2*y(:,1)-shift**3*y(:,0))), &
         maxval(abs(hx(:,4)-hy(:,4)-4*shift*hy(:,3)-6*shift**2*y(:,2)-4*shift**3*y(:,1)-shift**4*y(:,0))))
      if (.not.(err<1.e-11_rp)) error stop 'generalized energy gauge'
      print *, 'block size, maximum gauge discrepancy',m,err
      ! At short depth the last two Chebyshev coefficients have visible
      ! weight. This catches truncation of the extra product moments.
      call gasa_solve('rs',n,2,8.0_rp,h,o,mu,x,st,hx)
      call gasa_solve('matched',n,2,8.0_rp,h,o,mu1,y,st,hy)
      err=max(maxval(abs(hx-hy)),maxval(abs(x-y)),abs(mu-mu1))
      if (.not.(err<1.e-11_rp)) error stop 'shifted low-depth fourth-order products'
      deallocate(h,o)
   end do
end program
