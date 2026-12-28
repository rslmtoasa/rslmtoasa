! Complex periodic pencils for one spinor site and one to three collinear sites.
program test_solver
   use precision_mod, only: rp
   use gasa_solver_mod, only: gasa_solve
   implicit none
   integer,parameter :: n=3, nc=n**3, lld=200
   complex(rp),allocatable :: h(:,:,:,:),o(:,:,:,:)
   complex(rp) :: phase
   integer,parameter :: widths(*)=[9,18,18,27], spins(*)=[2,1,2,2]
   integer :: layout,m,ns,k,i,s,nt
   integer,allocatable :: perm(:),rows(:)
   real(rp) :: mu,mu1,st(8),err,target
   real(rp),allocatable :: x(:,:),y(:,:),hx(:,:),hy(:,:)
   real(rp),parameter :: shift=0.25_rp
   character(20) :: arg
   call get_command_argument(1,arg)
   if (arg=='') call test_pairs()
   do layout=1,size(widths)
      m=widths(layout)
      ns=spins(layout)
      nt=m*ns
      target=merge(8.0_rp,real(10*(nt/18),rp),nt==18)
      allocate(x(nt,0:2),y(nt,0:2),hx(nt,3:4),hy(nt,3:4))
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
      call gasa_solve('rs',n,lld,target,h,o,mu,x,st)
      call gasa_solve('matched',n,lld,target,h,o,mu1,y,st)
      err=max(maxval(abs(x-y)),abs(mu-mu1))
      if (.not.(err<1.e-11_rp)) error stop 'RS recurrence vs generalized Clenshaw'
      print *, 'block size, spins, maximum matched discrepancy',m,ns,err
      call gasa_solve('rs',n,lld,target,h,o,mu1,y,st,hx)
      if (any(x/=y).or.mu/=mu1) error stop 'extra products changed RS occupation or lower moments'
      call gasa_solve('matched',n,lld,target,h,o,mu1,y,st,hy)
      err=max(maxval(abs(hx-hy)),maxval(abs(x-y)),abs(mu-mu1))
      if (.not.(err<1.e-11_rp)) error stop 'RS fourth-order products vs generalized Clenshaw'
      print *, 'block size, spins, maximum through fourth order',m,ns,err
      if (nt>18) then
         ! Exchange spin blocks and cycle the site labels. Every local moment
         ! must follow its orbital while the common chemical potential stays put.
         allocate(perm(m),rows(nt))
         ! Isolate spin reversal on exactly the same input matrices first.
         rows=[(mod(i-1+m,nt)+1,i=1,nt)]
         call gasa_solve('matched',n,lld,target,h(:,:,:,2:1:-1),o(:,:,:,2:1:-1),mu1,y,st,hy)
         err=max(maxval(abs(hx(rows,:)-hy)),maxval(abs(x(rows,:)-y)),abs(mu-mu1))
         call gasa_solve('rs',n,lld,target,h(:,:,:,2:1:-1),o(:,:,:,2:1:-1),mu1,y,st,hy)
         err=max(err,maxval(abs(hx(rows,:)-hy)),maxval(abs(x(rows,:)-y)),abs(mu-mu1))
         if (.not.(err<1.e-11_rp)) error stop 'multisite spin reversal'
         print *, 'block size, spins, maximum spin reversal discrepancy',m,ns,err
         perm=[(mod(i-1+9,m)+1,i=1,m)]
         rows=[perm+m,perm]
         call gasa_solve('rs',n,lld,target,h(perm,perm,:,2:1:-1),o(perm,perm,:,2:1:-1),mu1,y,st,hy)
         err=max(maxval(abs(hx(rows,:)-hy)),maxval(abs(x(rows,:)-y)),abs(mu-mu1))
         if (.not.(err<1.e-11_rp)) error stop 'multisite orbital ordering'
         print *, 'block size, spins, maximum permutation discrepancy',m,ns,err
         deallocate(perm,rows)
      end if
      call gasa_solve('k',n,lld,target,h,o,mu1,y,st,hy)
      ! Shift the zero of energy in a nonorthogonal basis, H -> H + c O.
      h=h+shift*o
      call gasa_solve('k',n,lld,target,h,o,mu,x,st,hx)
      err=max(abs(mu-mu1-shift),maxval(abs(x(:,0)-y(:,0))), &
         maxval(abs(x(:,1)-y(:,1)-shift*y(:,0))), &
         maxval(abs(x(:,2)-y(:,2)-2*shift*y(:,1)-shift**2*y(:,0))), &
         maxval(abs(hx(:,3)-hy(:,3)-3*shift*y(:,2)-3*shift**2*y(:,1)-shift**3*y(:,0))), &
         maxval(abs(hx(:,4)-hy(:,4)-4*shift*hy(:,3)-6*shift**2*y(:,2)-4*shift**3*y(:,1)-shift**4*y(:,0))))
      if (.not.(err<1.e-11_rp)) error stop 'generalized energy gauge'
      print *, 'block size, spins, maximum gauge discrepancy',m,ns,err
      ! At short depth the last two Chebyshev coefficients have visible
      ! weight. This catches truncation of the extra product moments.
      call gasa_solve('rs',n,2,target,h,o,mu,x,st,hx)
      call gasa_solve('matched',n,2,target,h,o,mu1,y,st,hy)
      err=max(maxval(abs(hx-hy)),maxval(abs(x-y)),abs(mu-mu1))
      if (.not.(err<1.e-11_rp)) error stop 'shifted low-depth fourth-order products'
      deallocate(h,o,x,y,hx,hy)
   end do
contains
   subroutine test_pairs()
      ! Two distinct sites, with complex spin coherences and a known
      ! occupied eigenvector in the symmetric orthogonal frame.
      complex(rp) :: hh(36,36,nc,1),oo(36,36,nc,1),ud(2),rs(2),want(2)
      real(rp) :: r(36,0:2),ref(36,0:2),stats(8),ef
      integer :: a,j,l
      hh=0
      oo=0
      want=[(0.3_rp,0.4_rp),(-0.4_rp,0.3_rp)]
      do j=1,36
         oo(j,j,:,1)=merge(1.0_rp,4.0_rp,j<=18)
         hh(j,j,:,1)=oo(j,j,:,1)
      end do
      do a=1,2
         l=9*a
         hh(l,l,:,1)=0
         hh(l+18,l+18,:,1)=0
         hh(l,l+18,:,1)=-2*want(a)
         hh(l+18,l,:,1)=conjg(hh(l,l+18,:,1))
      end do
      call gasa_solve('k',n,lld,2.0_rp,hh,oo,ef,r,stats,rho_ud=ud)
      if (.not.(maxval(abs(ud-want))<1.e-11_rp)) error stop 'GASA Pauli coherence sign'
      call gasa_solve('matched',n,lld,2.0_rp,hh,oo,ef,ref,stats,rho_ud=ud)
      call gasa_solve('rs',n,lld,2.0_rp,hh,oo,ef,r,stats,rho_ud=rs)
      if (.not.(maxval(abs(ud-rs))<1.e-11_rp.and.maxval(abs(r-ref))<1.e-11_rp)) &
          error stop 'GASA spin projection vs matched'
      print *, 'maximum spin coherence discrepancy',maxval(abs(ud-rs))
   end subroutine test_pairs
end program
