! Electronic solvers for the periodic spd ASA experiment.
! Population convention: project in the symmetric orthonormal basis. This
! retains Tr(O P) and defines the same band moments on both solver paths.
module gasa_solver_mod
   use precision_mod, only: rp
   use gasa_convolution_mod
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   implicit none
   private
   public :: gasa_solve
   real(rp), parameter :: pi=acos(-1.0_rp), kt=0.0258519998_rp/13.605703976_rp
contains
   ! Map metric to the identity, retaining the positive square root for
   ! the physical projection in the independent generalized eigenproblem.
   subroutine one_block(h,o,t,ld,stats,e,w)
      complex(rp), intent(in) :: h(:,:),o(:,:)
      complex(rp), intent(out) :: t(:,:)
      integer, intent(in) :: ld
      real(rp), intent(out), optional :: e(:),w(:,:)
      real(rp), intent(inout) :: stats(:)
      complex(rp) :: a(ld,ld),b(ld,ld),v(ld,ld),rt(ld,ld),r(ld,ld),work(max(2048,33*ld))
      real(rp) :: ow(ld),rw(max(128,3*ld))
      integer :: m,info,i
      m=size(o,1)
      if (.not.all(ieee_is_finite(abs(h))).or..not.all(ieee_is_finite(abs(o)))) error stop 'GASA nonfinite pencil'
      stats(1)=max(stats(1),maxval(abs(h-conjg(transpose(h)))))
      stats(2)=max(stats(2),maxval(abs(o-conjg(transpose(o)))))
      if (stats(1)>1.e-10_rp.or.stats(2)>1.e-11_rp) error stop 'GASA non-Hermitian pencil'
      associate(aa=>a(:m,:m),bb=>b(:m,:m),u=>v(:m,:m),y=>rt(:m,:m),x=>r(:m,:m))
         aa=(h+conjg(transpose(h)))*0.5_rp
         bb=(o+conjg(transpose(o)))*0.5_rp
         u=bb
         call zheev('V','U',m,v,ld,ow,work,size(work),rw,info)
         if (info/=0.or.ow(1)<=1.e-10_rp) error stop 'GASA invalid overlap'
         stats(3)=min(stats(3),ow(1))
         do i=1,m
            x(:,i)=u(:,i)/sqrt(ow(i))
         end do
         x=matmul(x,conjg(transpose(u)))
         y=matmul(bb,x)
         u=matmul(x,y)
         do i=1,m
            u(i,i)=u(i,i)-1
         end do
         stats(4)=max(stats(4),maxval(abs(u)))
         if (stats(4)>1.e-11_rp) error stop 'GASA metric identity failed'
         t=matmul(x,matmul(aa,x))
         if (present(e).and.present(w)) then
            call zhegv(1,'V','L',m,a,ld,b,ld,e,work,size(work),rw,info)
            if (info/=0) error stop 'GASA generalized eigensolver failed'
            u=matmul(o,aa)
            do i=1,m
               u(:,i)=u(:,i)*e(i)
            end do
            stats(5)=max(stats(5),maxval(abs(matmul(h,aa)-u)))
            w=abs(matmul(y,aa))**2
            if (maxval(abs(sum(w,dim=1)-1))>1.e-11_rp.or.stats(5)>1.e-10_rp) &
               error stop 'GASA bad generalized state'
         end if
      end associate
   end subroutine

   ! Bracket extremal energies by definiteness tests on translated blocks.
   ! Only O is diagonalized in the RS branch. No energy eigenpairs enter it.
   subroutine enclosure(t,mid,half)
      complex(rp), intent(in) :: t(:,:,:,:)
      real(rp), intent(out) :: mid,half
      real(rp) :: bound,lo,hi,z,edge(2)
      complex(rp) :: q(max(18,size(t,1)),max(18,size(t,1)))
      integer :: m,j,s,k,i,info,signum,step
      m=size(t,1)
      bound=maxval(sum(abs(t),dim=1))+0.01_rp
      if (.not.ieee_is_finite(bound)) error stop 'GASA invalid spectrum'
      do j=1,2
         signum=2*j-3
         lo=-bound
         hi=bound
         do step=1,16
            z=(lo+hi)/2
            search: do s=1,size(t,4)
               do k=1,size(t,3)
                  q(:m,:m)=-signum*t(:,:,k,s)
                  do i=1,m
                     q(i,i)=q(i,i)+z
                  end do
                  call zpotrf('L',m,q,size(q,1),info)
                  if (info<0) error stop 'GASA bound test'
                  if (info>0) exit search
               end do
            end do search
            if (info==0) then
               hi=z
            else
               lo=z
            end if
         end do
         edge(j)=signum*hi
      end do
      mid=sum(edge)/2
      half=(edge(2)-edge(1))/1.70_rp
      if (half<1.e-5_rp) error stop 'GASA degenerate spectrum'
   end subroutine

   ! Seed every orbital of every site in the origin cell. Double the
   ! recurrence using 2*T_j*T_k = T_(j+k)+T_|j-k| in real space.
   subroutine propagate(t,n,mom)
      complex(rp), intent(in) :: t(:,:,:)
      integer, intent(in) :: n
      real(rp), intent(out) :: mom(:,0:)
      complex(rp), allocatable :: u(:,:,:),v(:,:,:),z(:,:,:),tmp(:,:,:)
      integer :: m,nc,i,k,j,d
      real(rp) :: even,odd
      type(gasa_plan) :: plan
      m=size(t,1)
      nc=n**3
      d=ubound(mom,2)
      allocate(u(m,m,nc),v(m,m,nc),z(m,m,nc))
      call conv_init(plan,m,n)
      u=0
      do i=1,m
         u(i,i,1)=1
      end do
      call conv_apply(plan,t,u,v)
      mom(:,0)=1
      do i=1,m
         mom(i,1)=real(v(i,i,1),rp)
      end do
      do j=1,d/2
         call conv_apply(plan,t,v,z)
         z=2*z-u
         do i=1,m
            even=0
            odd=0
            do k=1,nc
               even=even+real(dot_product(v(:,i,k),v(:,i,k)),rp)
               odd=odd+real(dot_product(v(:,i,k),z(:,i,k)),rp)
            end do
            mom(i,2*j)=2*even-1
            mom(i,2*j+1)=2*odd-mom(i,1)
         end do
         ! Rotate the three buffers without copying two full cell matrices.
         call move_alloc(u,tmp)
         call move_alloc(v,u)
         call move_alloc(z,v)
         call move_alloc(tmp,z)
      end do
      call conv_free(plan)
      if (.not.all(ieee_is_finite(mom)).or.maxval(abs(mom))>1.0_rp+1.e-10_rp) error stop 'GASA unbounded moments'
   end subroutine

   ! Integrate Jackson-damped step coefficients against the 300 K
   ! logistic derivative, with a half-kT trapezoid mesh extending to 40 kT.
   subroutine coeff(mu,mid,half,c)
      real(rp), intent(in) :: mu,mid,half
      real(rp), intent(out) :: c(0:)
      real(rp) :: x,theta,wt,s0,s1,s2,d,g
      integer :: n,j,k
      n=size(c)
      c=0
      do j=-80,80
         x=max(-1.0_rp,min(1.0_rp,(mu+0.5_rp*j*kt-mid)/half))
         theta=acos(x)
         wt=0.125_rp/cosh(0.25_rp*j)**2
         c(0)=c(0)+wt*(1-theta/pi)
         s0=0
         s1=sin(theta)
         do k=1,n-1
            c(k)=c(k)-wt*s1
            s2=2*x*s1-s0
            s0=s1
            s1=s2
         end do
      end do
      d=pi/(n+1)
      do k=1,n-1
         g=((n+1-k)*cos(k*d)+sin(k*d)/tan(d))/(n+1)
         c(k)=c(k)*2*g/(pi*k)
      end do
   end subroutine

   ! Contract E^3 f and E^4 f against the same real-space trace. Each
   ! multiplication by E = mid + half*x increases the degree by one.
   ! The two x*T_0 contributions coincide and both belong to T_1.
   subroutine higher_products(mid,half,c,mom,higher)
      real(rp), intent(in) :: mid,half,c(0:),mom(:,0:)
      real(rp), intent(out) :: higher(size(mom,1),3:4)
      real(rp) :: a(0:size(c)+3),b(0:size(c)+3),term
      integer :: j,k,d
      d=ubound(c,1)
      a(0:d)=c
      do k=1,4
         b(0:d)=mid*a(0:d)
         b(d+1)=0
         do j=0,d
            term=0.5_rp*half*a(j)
            b(abs(j-1))=b(abs(j-1))+term
            b(j+1)=b(j+1)+term
         end do
         d=d+1
         a(0:d)=b(0:d)
         if (k>=3) higher(:,k)=matmul(mom(:,0:d),a(0:d))
      end do
   end subroutine

   ! A single chemical potential fills all sites and both spins in the cell.
   ! For collinear cells each output column is [sites 1..N up, sites 1..N down],
   ! with nine consecutive cubic harmonics per site. Preserve the one-site
   ! coupled-spin layout and its LAPACK leading dimensions.
   subroutine gasa_solve(mode,n,lld,target,h,o,mu,raw,stats,higher)
      character(*), intent(in) :: mode
      integer, intent(in) :: n,lld
      real(rp), intent(in) :: target
      complex(rp), intent(in) :: h(:,:,:,:),o(:,:,:,:)
      real(rp), intent(out) :: mu,raw(:,0:),stats(8)
      ! Optional uncentered products in the same global energy gauge as raw.
      real(rp), intent(out), optional :: higher(:,3:)
      real(rp), allocatable :: eig(:,:,:),w(:,:,:,:),mom(:,:),c(:),f(:,:,:)
      complex(rp), allocatable :: t(:,:,:,:)
      integer :: m,nc,ns,ncfs,i,j,k,s,it,p,q,ld
      real(rp) :: lo,hi,mid,half,ne,x,xx,base(size(raw,1)),b0,b1,b2
      logical :: rs
      m=size(h,1)
      ns=size(h,4)
      ld=max(18,m)
      nc=n**3
      ncfs=2*lld+2
      rs=mode=='rs'
      if (.not.rs.and.mode/='matched'.and.mode/='k') error stop 'GASA invalid solver'
      if (.not.((ns==2.and.m>=9.and.mod(m,9)==0).or.(ns==1.and.m==18)).or. &
          size(h,2)/=m.or.size(h,3)/=nc.or.any(shape(raw)/=[ns*m,3]).or. &
          any(shape(o)/=shape(h)).or.n<2.or.lld<2) error stop 'GASA inconsistent shape or depth'
      if (present(higher)) then
         if (any(shape(higher)/=[ns*m,2])) error stop 'GASA inconsistent higher moment shape'
      end if
      if (.not.ieee_is_finite(target).or.target<=0.or.target>=ns*m) error stop 'GASA invalid electron count'
      allocate(t(m,m,nc,ns),c(0:ncfs-1))
      if (.not.rs) allocate(eig(m,nc,ns),w(m,m,nc,ns),f(m,nc,ns))
      allocate(mom(ns*m,0:ncfs-1+merge(4,2,present(higher))))
      stats=0
      stats(3)=huge(1.0_rp)
      do s=1,ns
         do k=1,nc
            if (rs) then
               call one_block(h(:,:,k,s),o(:,:,k,s),t(:,:,k,s),ld,stats)
            else
               call one_block(h(:,:,k,s),o(:,:,k,s),t(:,:,k,s),ld,stats,eig(:,k,s),w(:,:,k,s))
            end if
         end do
      end do
      call enclosure(t,mid,half)
      stats(6:7)=[mid,half]
      if (rs) then
         do s=1,ns
            do k=1,nc
               do i=1,m
                  t(i,i,k,s)=t(i,i,k,s)-mid
               end do
            end do
            t(:,:,:,s)=t(:,:,:,s)/half
            call propagate(t(:,:,:,s),n,mom(1+(s-1)*m:s*m,:))
         end do
      else
         if (maxval(abs(eig-mid))/half>0.850001_rp) error stop 'GASA spectral enclosure failed'
         if (mode=='matched') then
            ! Trace for the root only. Occupied eigenvectors are integrated
            ! below by a separate Clenshaw evaluation at each scalar energy.
            mom=0
            do s=1,ns
               do k=1,nc
                  do i=1,m
                     x=(eig(i,k,s)-mid)/half
                     b0=1
                     b1=x
                     do j=0,ncfs-1
                        mom(1,j)=mom(1,j)+b0
                        b2=2*x*b1-b0
                        b0=b1
                        b1=b2
                     end do
                  end do
               end do
            end do
            mom=mom/nc
         end if
      end if
      lo=mid-half-48*kt
      hi=mid+half+48*kt
      do it=1,64
         mu=(lo+hi)/2
         if (mode=='k') then
            f=1/(1+exp(min(600.0_rp,(eig-mu)/kt)))
            ne=sum(f)/nc
         else
            call coeff(mu,mid,half,c)
            ne=dot_product(c,sum(mom(:,:ncfs-1),dim=1))
         end if
         if (abs(ne-target)<2.e-13_rp) exit
         if (ne<target) then
            lo=mu
         else
            hi=mu
         end if
      end do
      raw=0
      if (present(higher)) higher=0
      if (rs) then
         ! Form E and E^2 times the same degree-(ncfs-1) occupation.
         ! Two extra product moments do not change its Jackson resolution.
         do j=0,ncfs-1
            base=c(j)*mom(:,j)
            raw(:,0)=raw(:,0)+base
            raw(:,1)=raw(:,1)+0.5_rp*c(j)*(mom(:,abs(j-1))+mom(:,j+1))
            raw(:,2)=raw(:,2)+0.25_rp*c(j)*(mom(:,abs(j-2))+mom(:,j+2))+0.5_rp*base
         end do
         raw(:,2)=half**2*raw(:,2)+2*mid*half*raw(:,1)+mid**2*raw(:,0)
         raw(:,1)=half*raw(:,1)+mid*raw(:,0)
         if (present(higher)) call higher_products(mid,half,c,mom,higher)
      else
         do s=1,ns
            p=(s-1)*m+1
            q=s*m
            do k=1,nc
               do i=1,m
                  xx=eig(i,k,s)
                  if (mode=='matched') then
                     x=(xx-mid)/half
                     b1=0
                     b2=0
                     do j=ncfs-1,1,-1
                        b0=2*x*b1-b2+c(j)
                        b2=b1
                        b1=b0
                     end do
                     f(i,k,s)=x*b1-b2+c(0)
                  end if
                  do j=0,2
                     raw(p:q,j)=raw(p:q,j)+w(:,i,k,s)*(f(i,k,s)*xx**j/nc)
                  end do
                  if (present(higher)) then
                     do j=3,4
                        higher(p:q,j)=higher(p:q,j)+w(:,i,k,s)*(f(i,k,s)*xx**j/nc)
                     end do
                  end if
               end do
            end do
         end do
      end if
      stats(8)=sum(raw(:,0))-target
      if (present(higher)) then
         if (.not.all(ieee_is_finite(higher))) error stop 'GASA nonfinite higher moments'
      end if
      if (.not.all(ieee_is_finite(raw)).or.abs(stats(8))>1.e-11_rp.or. &
          minval(raw(:,0))< -1.e-11_rp.or.maxval(raw(:,0))>1+1.e-11_rp) error stop 'GASA invalid population'
   end subroutine
end module
