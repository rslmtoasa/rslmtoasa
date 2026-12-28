! Two inequivalent spd sites in a nonorthogonal periodic pencil.
program test_windows
   use precision_mod, only: rp
   use gasa_solver_mod, only: gasa_solve, project_rows
   use gasa_density_mod, only: gasa_density4, gasa_window_density
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   implicit none
   integer, parameter :: n=3, m=18, nt=2*m, lld=200
   real(rp), parameter :: target=17, tol=1.e-11_rp, pi=acos(-1.0_rp), shift=0.25_rp
   real(rp), parameter :: probe=-0.5_rp, kt=0.0258519998_rp/13.605703976_rp
   complex(rp) :: h(m,m,n**3,2), o(m,m,n**3,2), phase
   real(rp) :: x(nt,0:2), y(nt,0:2), hx(nt,3:4), hy(nt,3:4), mu, mu1, st(8), stats(8)
   real(rp) :: cuts(3), other(3), w(nt,0:4,4), v(nt,0:4,4), err, mid, half, amount
   integer :: i,j,k,s,p,perm(m),rows(nt)
   character(20) :: arg

   ! The isolated end levels dominate the enclosure bound, which is 1 Ry
   ! both before and after shifting H. The translation spans an integer
   ! number of bisection intervals, so the scaled polynomials stay identical.
   h=0
   o=0
   do s=1,2
      do k=1,n**3
         phase=exp(cmplx(0.0_rp,2*pi*mod(k-1,n)/n,rp))
         h(1,1,k,s)=-0.865_rp-shift/2
         h(m,m,k,s)=0.865_rp-shift/2
         h(2,2,k,s)=probe
         o(1,1,k,s)=1
         o(2,2,k,s)=1
         o(m,m,k,s)=1
         do i=3,m-1
            h(i,i,k,s)=0.052_rp*(i-10)-0.07_rp*s+0.055_rp*real(phase,rp)
            o(i,i,k,s)=1+0.065_rp*cos(real(i*k,rp))
            if (i==3) cycle
            h(i-1,i,k,s)=0.021_rp*conjg(phase)
            h(i,i-1,k,s)=conjg(h(i-1,i,k,s))
            o(i-1,i,k,s)=0.055_rp*phase
            o(i,i-1,k,s)=conjg(o(i-1,i,k,s))
         end do
      end do
   end do
   call get_command_argument(1,arg)
   cuts=0
   select case (arg)
   case ('bad_k')
      call gasa_solve('k',n,lld,target,h,o,mu,x,st,hx,cuts,w)
      stop
   case ('bad_cuts')
      cuts=[-0.1_rp,-0.2_rp,-0.05_rp]
      call gasa_solve('rs',n,lld,target,h,o,mu,x,st,hx,cuts,w)
      stop
   case ('no_higher')
      call gasa_solve('rs',n,lld,target,h,o,mu,x,st,cuts=cuts,window=w)
      stop
   case ('no_cuts')
      call gasa_solve('rs',n,lld,target,h,o,mu,x,st,hx,window=w)
      stop
   case ('short_grid')
      call gasa_solve('matched',n,2,target,h,o,mu,x,st,hx,cuts,w)
      stop
   end select

   call gasa_solve('rs',n,lld,target,h,o,mu,x,st,hx)
   call gasa_solve('rs',n,lld,target,h,o,mu1,y,stats,hy,cuts,w)
   if (any(x/=y).or.any(hx/=hy).or.mu/=mu1.or.any(st/=stats)) error stop 'window changed global moments'
   if (.not.all(ieee_is_finite(w)).or..not.all(ieee_is_finite(cuts))) error stop 'nonfinite window result'
   if (any(cuts(2:)<=cuts(:2)).or.cuts(3)>=0) error stop 'automatic cut order'
   ! Independent frozen reference using scipy.linalg.eigvalsh(H,O) and
   ! multiwindow/filters.py with the same Chebyshev scale and filling.
   call check('automatic grid nodes',maxval(abs((mu+cuts-st(6))/st(7)+cos(pi*[100,163,180]/(2*lld+3)))))
   if (minval(w(:,0,:))< -tol.or.minval(sum(w(:,0,:),dim=1))<0.001_rp*target-tol) &
      error stop 'window occupation'
   err=max(maxval(abs(sum(w(:,:2,:),dim=3)-x)),maxval(abs(sum(w(:,3:,:),dim=3)-hx)))
   call check('window sum through order four',err)

   other=0
   call gasa_solve('matched',n,lld,target,h,o,mu1,y,stats,hy,other,v)
   call check('matched automatic cuts and moments',max(abs(mu1-mu),maxval(abs(cuts-other)),maxval(abs(w-v))))
   perm=[(mod(i-1+9,m)+1,i=1,m)]
   rows=[perm+m,perm]
   other=0
   call gasa_solve('rs',n,lld,target,h(perm,perm,:,2:1:-1),o(perm,perm,:,2:1:-1),mu1,y,stats,hy,other,v)
   call check('site and spin permutation',max(abs(mu1-mu),maxval(abs(cuts-other)),maxval(abs(w(rows,:,:)-v))))

   other=0
   call gasa_solve('rs',n,lld,target,h+shift*o,o,mu1,y,stats,hy,other,v)
   ! Repeated descending additions implement the binomial translation.
   do p=1,4
      do j=4,p,-1
         w(:,j,:)=w(:,j,:)+shift*w(:,j-1,:)
      end do
   end do
   err=max(abs(mu1-mu-shift),abs(stats(6)-st(6)-shift),abs(stats(7)-st(7)),maxval(abs(cuts-other)))
   call check('energy translation',max(err,maxval(abs(w-v))))

   ! Supply deliberate cuts, with one crossing an isolated level and one
   ! inside the thermal transition. The probe is shared by two filters.
   other=[probe-mu,(probe-mu)/2,-0.5_rp*kt]
   cuts=other
   call gasa_solve('rs',n,lld,target,h,o,mu1,y,stats,hy,other,v)
   if (any(other/=cuts)) error stop 'overwrote supplied Fermi-relative cuts'
   if (abs(v(2,0,1)-0.5_rp)>0.01_rp) error stop 'expected soft boundary at probe'
   call gasa_solve('matched',n,lld,target,h,o,mu1,y,stats,hy,other,w)
   err=maxval(abs(w-v))
   mid=st(6)
   half=st(7)
   do i=1,4
      amount=occupation(probe,i)
      do j=0,4
         err=max(err,abs(v(2,j,i)-amount*probe**j))
      end do
   end do
   call check('retained cuts and isolated level quadrature',err)

   ! Replay the same relative cuts on a different, independently filled pencil.
   h(2,2,:,:)=probe+0.16_rp
   h(8,8,:,:)=h(8,8,:,:)+0.05_rp
   call gasa_solve('rs',n,lld,target,h,o,mu1,y,stats,hy,other,v)
   if (any(other/=cuts).or.abs(mu1-mu)<1.e-6_rp) error stop 'fixed-cut replay ineffective'
   mu=mu1
   mid=stats(6)
   half=stats(7)
   err=0
   do i=1,4
      err=max(err,abs(v(2,0,i)-occupation(probe+0.16_rp,i)))
   end do
   call check('moving Fermi level with locked cuts',err)
   call radial_check()
   call spinor_layer_check()
contains
   ! Mix spin sectors in a nonorthogonal two-site layer. The new FFT strides
   ! have no z sum and the windowed projections keep all 36 spinor rows.
   subroutine spinor_layer_check()
      complex(rp) :: hs(nt,nt,n*n,1),os(nt,nt,n*n,1),flip
      complex(rp) :: frame(2,2,2),u(nt,nt),ud(2),pair(2)
      real(rp) :: a(3),b(3)
      integer :: ik,is,lo,hi,j
      hs=0
      os=0
      do is=1,2
         lo=1+(is-1)*m
         hi=lo+m-1
         hs(lo:hi,lo:hi,:,1)=h(:,:,:n*n,is)
         os(lo:hi,lo:hi,:,1)=o(:,:,:n*n,is)
      end do
      do ik=1,n*n
         flip=0.028_rp*exp(cmplx(0.0_rp,2*pi*((ik-1)/n)/n,rp))
         hs(5,m+14,ik,1)=flip
         hs(m+14,5,ik,1)=conjg(flip)
      end do
      a=0
      call gasa_solve('matched',n,lld,target,hs,os,mu,x,st,hx,a,w,nz=1,rho_ud=ud)
      b=a
      call gasa_solve('rs',n,lld,target,hs,os,mu1,y,stats,hy,b,v,nz=1)
      call check('layer spinor window moments',max(maxval(abs(w-v)),maxval(abs(x-y)),maxval(abs(hx-hy)),abs(mu-mu1)))

      ! Rotate this same nonorthogonal pencil into laboratory coordinates.
      ! Complex and inequivalent spinors exercise both ends of every link.
      frame(:,:,1)=reshape([(1,0),(0,1),(0,1),(1,0)],[2,2])/sqrt(2.0_rp)
      frame(:,:,2)=reshape([(2,0),(1,2),(-1,2),(2,0)],[2,2])/3.0_rp
      u=0
      do j=1,m
         u([j,m+j],[j,m+j])=frame(:,:,(j-1)/9+1)
      end do
      do ik=1,n*n
         hs(:,:,ik,1)=matmul(u,matmul(hs(:,:,ik,1),conjg(transpose(u))))
         os(:,:,ik,1)=matmul(u,matmul(os(:,:,ik,1),conjg(transpose(u))))
      end do
      if (arg=='bad_rot') frame(1,1,1)=0
      if (arg=='bad_rows') call project_rows(frame,u(:nt-1,:))
      b=0
      call gasa_solve('rs',n,lld,target,hs,os,mu1,y,stats,hy,b,v,1,pair,frame)
      call check('laboratory RS projectors',max(maxval(abs(w-v)),maxval(abs(x-y)),maxval(abs(hx-hy)), &
         abs(mu-mu1),maxval(abs(ud-pair)),maxval(abs(a-b))))
      b=0
      call gasa_solve('matched',n,lld,target,hs,os,mu1,y,stats,hy,b,v,1,pair,frame)
      call check('laboratory state projectors',max(maxval(abs(w-v)),maxval(abs(x-y)),maxval(abs(hx-hy)), &
         abs(mu-mu1),maxval(abs(ud-pair)),maxval(abs(a-b))))
   end subroutine

   subroutine radial_check()
      integer, parameter :: nr=401
      real(rp), parameter :: a=0.02_rp, b=0.0005_rp, z=2, u=0.03125_rp
      real(rp) :: r(nr),dr(nr),pot(nr,2),enu(3,2),mixed(0:4,4,3,2),pop(3,2),y(nr,3,2)
      real(rp) :: ref(nr,3,2),part(nr,3,2),q(0:4,3,2),wt(3,2),d
      integer :: ir,iw,l
      do ir=1,nr
         r(ir)=b*(exp(a*(ir-1))-1)
         dr(ir)=merge(4,2,mod(ir,2)==0)*a*(r(ir)+b)/3
      end do
      dr([1,nr])=0.5_rp*dr([1,nr])
      pot(:,1)=0
      pot(:,2)=0.13_rp*r**2
      enu(:,1)=[-2.0_rp,-0.4_rp,-0.2_rp]
      enu(:,2)=[-2.2_rp,0.1_rp,0.3_rp]
      ref=0
      ! Each window contains two discrete energies with weight ratio 1:3.
      ! Form the centered moments explicitly, including a nonzero skew.
      do iw=1,4
         wt=0.0625_rp*iw
         wt(2,1)=merge(0.0_rp,0.5_rp,iw==2)
         d=0.25_rp*(iw-2)
         do l=0,4
            mixed(l,iw,:,:)=wt*((d-3*u)**l+3*(d+u)**l)/4
            q(l,:,:)=wt*((-3*u)**l+3*u**l)/4
         end do
         call gasa_density4(z,a,b,r,pot,enu+d,q,part)
         ref=ref+part
      end do
      pop=sum(mixed(0,:,:,:),dim=1)
      call gasa_window_density(z,a,b,r,pot,enu,mixed,pop,y)
      call check('four-window radial recentering',maxval(abs(y-ref)))

      ! A tiny line and two empty windows must not lose any electron weight.
      mixed=0
      mixed(0,3,:,:)=1
      do l=0,4
         mixed(l,1,:,:)=8.e-13_rp*(-0.5_rp)**l
      end do
      pop=1+8.e-13_rp
      call gasa_window_density(z,a,b,r,pot,enu,mixed,pop,y)
      do l=1,3
         if (.not.all(abs(matmul(dr,y(:,l,:))-pop(l,:))<1.e-13_rp)) error stop 'empty window charge'
      end do
   end subroutine

   ! Evaluate the integral on each interval directly with cosine sums.
   ! This path uses neither differences of prefix vectors nor Clenshaw.
   real(rp) function occupation(energy,iw) result(f)
      real(rp), intent(in) :: energy
      integer, intent(in) :: iw
      integer, parameter :: nf=2*lld+2
      real(rp), parameter :: d=pi/(nf+1)
      real(rp) :: edges(0:4),lower,upper,angle,theta,weight,q,g
      integer :: l,t
      edges=[mid-half,mu+cuts,mid+half]
      angle=acos((energy-mid)/half)
      upper=acos(max(-1.0_rp,min(1.0_rp,(edges(iw-1)-mid)/half)))
      f=0
      do t=-80,80
         theta=min(edges(iw),max(edges(iw-1),mu+0.5_rp*t*kt))
         lower=acos(max(-1.0_rp,min(1.0_rp,(theta-mid)/half)))
         weight=0.125_rp/cosh(0.25_rp*t)**2
         q=upper-lower
         do l=1,nf-1
            g=((nf+1-l)*cos(l*d)+sin(l*d)/tan(d))/(nf+1)
            q=q+2*g*cos(l*angle)*(sin(l*upper)-sin(l*lower))/l
         end do
         f=f+weight*q/pi
      end do
   end function

   subroutine check(label,delta)
      character(*),intent(in) :: label
      real(rp),intent(in) :: delta
      print *,label,delta
      if (.not.(delta<tol)) error stop 'four-window pencil discrepancy'
   end subroutine
end program
