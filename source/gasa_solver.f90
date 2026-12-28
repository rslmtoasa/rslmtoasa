! Electronic solvers for the periodic spd ASA experiment.
! Population convention: project in the symmetric orthonormal basis. This
! retains Tr(O P) and defines the same band moments on both solver paths.
module gasa_solver_mod
   use precision_mod, only: rp
   use gasa_convolution_mod
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   implicit none
   private
   public :: gasa_solve, project_rows, gasa_onsite, gasa_scalar_dos
   ! Keep the last scalar solve for final output only. Coupled spinors
   ! collect spectral projections in the existing final orbital pass.
   type, public :: gasa_scalar_spectrum
      real(rp), allocatable :: mom(:,:),eig(:,:,:),weights(:,:,:,:)
   end type
   real(rp), parameter :: pi=acos(-1.0_rp), kt=0.0258519998_rp/13.605703976_rp
contains
   ! Apply the local spinor bra to each *orbital* before contracting
   ! populations. A single transverse trace per site would lose the
   ! differences between the s, p and d channels.
   subroutine project_rows(u,x)
      complex(rp), intent(in) :: u(:,:,:)
      complex(rp), intent(inout) :: x(:,:)
      integer :: i,j,a,m
      complex(rp) :: up,dn
      if (size(u,1)/=2.or.size(u,2)/=2.or.size(x,1)/=18*size(u,3)) &
         error stop 'GASA inconsistent spin row dimensions'
      m=size(x,1)/2
      do j=1,size(x,2)
         do i=1,m
            a=(i-1)/9+1
            up=x(i,j)
            dn=x(i+m,j)
            x(i,j)=conjg(u(1,1,a))*up+conjg(u(2,1,a))*dn
            x(i+m,j)=conjg(u(1,2,a))*up+conjg(u(2,2,a))*dn
         end do
      end do
   end subroutine

   ! Map metric to the identity, retaining the positive square root for
   ! the physical projection in the independent generalized eigenproblem.
   subroutine one_block(h,o,t,ld,stats,e,w,ud,rot,vec,inverse_root)
      complex(rp), intent(in) :: h(:,:),o(:,:)
      complex(rp), intent(out) :: t(:,:)
      integer, intent(in) :: ld
      real(rp), intent(out), optional :: e(:),w(:,:)
      complex(rp), intent(out), optional :: ud(:,:),vec(:,:),inverse_root(:,:)
      complex(rp), intent(in), optional :: rot(:,:,:)
      real(rp), intent(inout) :: stats(:)
      complex(rp) :: a(ld,ld),b(ld,ld),v(ld,ld),rt(ld,ld),r(ld,ld),work(max(2048,33*ld))
      real(rp) :: ow(ld),rw(max(128,3*ld))
      integer :: m,info,i,ia,l,ell,last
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
         if (present(inverse_root)) inverse_root=x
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
            x=matmul(y,aa)
            if (present(vec)) vec=x
            if (present(rot)) call project_rows(rot,x)
            w=abs(x)**2
            if (present(ud)) then
               do ia=1,size(ud,1)
                  ell=mod(ia-1,3)
                  l=9*((ia-1)/3)+ell*ell+1
                  last=l+2*ell
                  ud(ia,:)=sum(x(l:last,:)*conjg(x(l+m/2:last+m/2,:)),dim=1)
               end do
            end if
            if (maxval(abs(sum(w,dim=1)-1))>1.e-11_rp.or.stats(5)>1.e-10_rp) &
               error stop 'GASA bad generalized state'
         end if
      end associate
   end subroutine

   ! Bracket extremal energies by definiteness tests on translated blocks.
   ! Only O is diagonalized in the RS branch. No energy eigenpairs enter it.
   subroutine enclosure(t,mid,half,rot)
      complex(rp), intent(in) :: t(:,:,:,:)
      real(rp), intent(out) :: mid,half
      complex(rp), optional, intent(in) :: rot(:,:,:)
      complex(rp) :: cols(size(t,1),2)
      real(rp) :: bound,lo,hi,z,edge(2),origin
      complex(rp) :: q(max(18,size(t,1)),max(18,size(t,1)))
      integer :: m,j,s,k,i,info,signum,step
      m=size(t,1)
      ! A fixed number of bisections about zero changes the Jackson
      ! width under H -> H + delta O. Centre the search and its norm on
      ! the spin and orbital mean at Gamma, which shifts by exactly delta.
      origin=0
      do i=1,m
         origin=origin+real(sum(t(i,i,1,:)),rp)
      end do
      origin=origin/(m*size(t,4))
      bound=0
      if (present(rot)) then
         ! Only the starting norm needs the local spin frame.
         do k=1,size(t,3)
            do i=1,m/2
               cols=matmul(t(:,[i,i+m/2],k,1),rot(:,:,(i-1)/9+1))
               call project_rows(rot,cols)
               cols(i,1)=cols(i,1)-origin
               cols(i+m/2,2)=cols(i+m/2,2)-origin
               bound=max(bound,maxval(sum(abs(cols),dim=1)))
            end do
         end do
      else
         do s=1,size(t,4)
            do k=1,size(t,3)
               q(:m,:m)=t(:,:,k,s)
               do i=1,m
                  q(i,i)=q(i,i)-origin
               end do
               bound=max(bound,maxval(sum(abs(q(:m,:m)),dim=1)))
            end do
         end do
      end if
      bound=bound+0.01_rp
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
                     q(i,i)=q(i,i)+(z+signum*origin)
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
      mid=origin+sum(edge)/2
      half=(edge(2)-edge(1))/1.70_rp
      if (half<1.e-5_rp) error stop 'GASA degenerate spectrum'
   end subroutine

   ! Seed every orbital of every site in the origin cell. Double the
   ! recurrence using 2*T_j*T_k = T_(j+k)+T_|j-k| in real space.
   subroutine propagate(t,n,mom,ud,rot)
      complex(rp), intent(in) :: t(:,:,:)
      integer, intent(in) :: n
      real(rp), intent(out) :: mom(:,0:)
      complex(rp), allocatable :: u(:,:,:),v(:,:,:),z(:,:,:),tmp(:,:,:)
      complex(rp), optional, intent(out) :: ud(:,0:)
      complex(rp), optional, intent(in) :: rot(:,:,:)
      complex(rp) :: pair_even,pair_odd
      integer :: m,nc,i,k,j,d,ia,ell,lo
      real(rp) :: even,odd
      type(gasa_plan) :: plan
      m=size(t,1)
      nc=size(t,3)
      d=ubound(mom,2)
      allocate(u(m,m,nc),v(m,m,nc),z(m,m,nc))
      call conv_init(plan,m,n,nc/(n*n))
      u=0
      if (present(rot)) then
         ! Seed U|i,s> in the laboratory basis. The double-moment
         ! contractions below then give U^dagger T_j(H) U directly.
         do i=1,m/2
            u([i,i+m/2],[i,i+m/2],1)=rot(:,:,(i-1)/9+1)
         end do
      else
         do i=1,m
            u(i,i,1)=1
         end do
      end if
      call conv_apply(plan,t,u,v)
      ! T1 needs the left projector explicitly. Use the idle third
      ! buffer to keep both recursion vectors in laboratory coordinates.
      z(:,:,1)=v(:,:,1)
      if (present(rot)) call project_rows(rot,z(:,:,1))
      mom(:,0)=1
      do i=1,m
         mom(i,1)=real(z(i,i,1),rp)
      end do
      if (present(ud)) then
         ud=0
         do ia=1,size(ud,1)
            ell=mod(ia-1,3)
            lo=9*((ia-1)/3)+ell*ell+1
            do i=lo,lo+2*ell
               ud(ia,1)=ud(ia,1)+z(i,i+m/2,1)
            end do
         end do
      end if
      do j=1,d/2
         call conv_apply(plan,t,v,z)
         z=2*z-u
         !$omp parallel do private(even,odd,k) schedule(static) if(m>=72.and.nc>=8)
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
         !$omp end parallel do
         ! Same propagated columns as the longitudinal moments. For a
         ! spin-flip matrix element the zeroth Chebyshev moment is zero.
         if (present(ud)) then
            !$omp parallel do private(ell,lo,pair_even,pair_odd,k,i) schedule(static) if(m>=72.and.nc>=8)
            do ia=1,size(ud,1)
               ell=mod(ia-1,3)
               lo=9*((ia-1)/3)+ell*ell+1
               pair_even=0
               pair_odd=0
               do k=1,nc
                  do i=lo,lo+2*ell
                     pair_even=pair_even+dot_product(v(:,i,k),v(:,i+m/2,k))
                     pair_odd=pair_odd+dot_product(v(:,i,k),z(:,i+m/2,k))
                  end do
               end do
               ud(ia,2*j)=2*pair_even
               ud(ia,2*j+1)=2*pair_odd-ud(ia,1)
            end do
            !$omp end parallel do
         end if
         ! Rotate the three buffers without copying two full cell matrices.
         call move_alloc(u,tmp)
         call move_alloc(v,u)
         call move_alloc(z,v)
         call move_alloc(tmp,z)
      end do
      call conv_free(plan)
      if (.not.all(ieee_is_finite(mom)).or.maxval(abs(mom))>1.0_rp+1.e-10_rp) error stop 'GASA unbounded moments'
   end subroutine

   ! Real spherical products of regular and derivative amplitudes.
   ! Pair j is (A_j,B_j). The mixed product is Re(Y), without the factor 2.
   subroutine wave_gram(x,y,g)
      complex(rp), intent(in) :: x(:,:,:),y(:,:,:)
      real(rp), intent(out) :: g(:,:)
      real(rp) :: xx,xy,yy
      integer :: i,k,w
      w=size(g,1)
      !$omp parallel do private(k,xx,xy,yy) schedule(static) if(size(x,3)>=8.and.w>=18)
      do i=1,w
         xx=0
         xy=0
         yy=0
         do k=1,size(x,3)
            xx=xx+real(dot_product(x(:,i,k),y(:,i,k)),rp)
            xy=xy+real(dot_product(x(:,w+i,k),y(:,i,k)),rp)
            yy=yy+real(dot_product(x(:,w+i,k),y(:,w+i,k)),rp)
         end do
         g(i,:)=[xx,xy,yy]
      end do
      !$omp end parallel do
   end subroutine

   ! Both contractions use the same doubled recurrence. With a full torus,
   ! propagate the inverse-transformed seeds using the native convolution.
   ! For a single Fourier block the convolution reduces to one GEMM.
   subroutine wave_series(t,r,a,b,c,n,out,rot)
      complex(rp), intent(in), contiguous :: t(:,:,:),r(:,:,:),a(:,:,:),b(:,:,:)
      complex(rp), intent(in), optional :: rot(:,:,:)
      real(rp), intent(in) :: c(0:)
      integer, intent(in) :: n
      real(rp), intent(out) :: out(:,:)
      type(gasa_plan) :: plan
      complex(rp), allocatable :: u(:,:,:),v(:,:,:),z(:,:,:),tmp(:,:,:),local(:,:)
      real(rp), allocatable :: g0(:,:),g1(:,:),even(:,:),odd(:,:)
      complex(rp), parameter :: one=(1.0_rp,0.0_rp),zero=(0.0_rp,0.0_rp)
      integer :: m,nc,w,k,j,p
      m=size(t,1)
      nc=size(t,3)
      ! Work in groups of nine orbitals, targeting at most a quarter
      ! of the rows per family on large real-space grids.
      w=m
      if (nc>1) then
         w=9*max(1,m/36)
         do while(mod(m,w)/=0)
            w=w-9
         end do
         allocate(z(m,2*w,nc))
         call conv_init(plan,m,n,nc/(n*n),2*w)
      end if
      if (present(rot)) allocate(local(m,m))
      allocate(u(m,2*w,nc),v(m,2*w,nc))
      allocate(g0(w,3),g1(w,3),even(w,3),odd(w,3))
      do p=1,m,w
         do k=1,nc
            call seeds(a(:,:,k),u(:,1:w,k))
            call seeds(b(:,:,k),u(:,w+1:,k))
         end do
         if (nc>1) then
            call conv_inverse(plan,u)
            call conv_apply(plan,t,u,v)
         else
            call zgemm('N','N',m,2*w,m,one,t(:,:,1),m,u,m,zero,v,m)
         end if
         ! Nonorthogonal seeds require both actual subtractions, including
         ! their cross terms. Do not use the unit-seed constants here.
         call wave_gram(u,u,g0)
         call wave_gram(u,v,g1)
         associate(acc=>out(p:p+w-1,:))
            acc=c(0)*g0+c(1)*g1
            do j=1,ubound(c,1)/2
               if (nc>1) then
                  call conv_apply(plan,t,v,z)
                  u=2*z-u
               else
                  call zgemm('N','N',m,2*w,m,2*one,t(:,:,1),m,v,m,-one,u,m)
               end if
               call wave_gram(v,v,even)
               call wave_gram(v,u,odd)
               acc=acc+c(2*j)*(2*even-g0)+c(2*j+1)*(2*odd-g1)
               call move_alloc(u,tmp)
               call move_alloc(v,u)
               call move_alloc(tmp,v)
            end do
         end associate
      end do
      if (nc>1) call conv_free(plan)
   contains
      subroutine seeds(map,seed)
         complex(rp), intent(in) :: map(m,m)
         complex(rp), intent(out) :: seed(m,w)
         if (present(rot)) then
            local=map
            call project_rows(rot,local)
            call zgemm('N','C',m,w,m,one,r(:,:,k),m,local(p,1),m,zero,seed,m)
         else
            call zgemm('N','C',m,w,m,one,r(:,:,k),m,map(p,1),m,zero,seed,m)
         end if
      end subroutine
   end subroutine

   ! Parseval permits accumulating the three products one Fourier sector
   ! at a time. Keep the sector order fixed for reproducible reductions.
   subroutine project_waves(t,r,a,b,c,n,xyz,rot,xyz_fft)
      complex(rp), intent(in), contiguous :: t(:,:,:),r(:,:,:),a(:,:,:),b(:,:,:)
      complex(rp), intent(in), optional :: rot(:,:,:)
      real(rp), intent(in) :: c(0:)
      integer, intent(in) :: n
      real(rp), intent(out) :: xyz(:,:)
      logical, optional, intent(in) :: xyz_fft
      real(rp), allocatable :: part(:,:,:)
      integer :: nc,k
      logical :: spatial
      spatial=.false.
      if (present(xyz_fft)) spatial=xyz_fft
      nc=size(t,3)
      if (spatial) then
         call wave_series(t,r,a,b,c,n,xyz,rot)
      else
         allocate(part(size(t,1),3,nc))
         !$omp parallel do schedule(static) if(nc>=8)
         do k=1,nc
            call wave_series(t(:,:,k:k),r(:,:,k:k),a(:,:,k:k),b(:,:,k:k),c,n,part(:,:,k),rot)
         end do
         !$omp end parallel do
         xyz=sum(part,dim=3)/nc
      end if
      if (.not.all(ieee_is_finite(xyz))) error stop 'GASA nonfinite projected products'
   end subroutine

   ! Integrate Jackson-damped step coefficients against the 300 K
   ! logistic derivative, with a half-kT trapezoid mesh extending to 40 kT.
   subroutine coeff(mu,mid,half,c,cut)
      real(rp), intent(in) :: mu,mid,half
      real(rp), intent(out) :: c(0:)
      real(rp), optional, intent(in) :: cut
      real(rp) :: x,theta,wt,s0,s1,s2,d,g
      integer :: n,j,k
      n=size(c)
      c=0
      do j=-80,80
         x=max(-1.0_rp,min(1.0_rp,(mu+0.5_rp*j*kt-mid)/half))
         if (present(cut)) then
            if (cut<=-1) return
            x=min(x,cut)
         end if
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

   ! Multiply each filter by energy in the Chebyshev basis, without
   ! damping a second time. Degrees 0:ncfs+3 are already available at T4.
   ! For j=0, x*T_0 gives two equal contributions to T_1.
   ! The full-band path already has degrees 0:2 and starts at 3.
   subroutine power_sums(mid,half,c,mom,first,q)
      integer, intent(in) :: first
      real(rp), intent(in) :: mid,half,c(0:),mom(:,0:)
      real(rp), intent(out) :: q(:,first:)
      real(rp) :: a(0:size(c)+3),b(0:size(c)+3),term
      integer :: j,k,d
      d=ubound(c,1)
      a(0:d)=c
      do k=0,ubound(q,2)
         if (k>=first) q(:,k)=matmul(mom(:,0:d),a(0:d))
         if (k==ubound(q,2)) exit
         b(0:d)=mid*a(0:d)
         b(d+1)=0
         do j=0,d
            term=0.5_rp*half*a(j)
            b(abs(j-1))=b(abs(j-1))+term
            b(j+1)=b(j+1)+term
         end do
         d=d+1
         a(0:d)=b(0:d)
      end do
   end subroutine

   ! Use the whole cell and both spins. Each candidate is an occupied
   ! prefix, not a hard truncation of a broadened DOS. Minimize the sum
   ! of unnormalized fourth central moments over four contiguous bins.
   subroutine select_cuts(mu,mid,half,c,mom,cuts)
      real(rp), intent(in) :: mu,mid,half,c(0:),mom(:,0:)
      real(rp), intent(out) :: cuts(3)
      real(rp), allocatable :: x(:),prefix(:,:),score(:,:),filter(:)
      real(rp) :: trace(1,0:ubound(mom,2)),q(1,0:4),w(0:4),u,cost,t
      integer, allocatable :: parent(:,:)
      integer :: i,j,k,n,last
      n=size(c)
      allocate(x(0:n+1),prefix(0:4,0:n+1),filter(0:n-1))
      trace(1,:)=sum(mom,dim=1)
      last=0
      prefix(:,0)=0
      do j=1,n
         t=-cos(pi*j/(n+1))
         if (t<=-0.90_rp.or.t>=(mu-mid)/half) cycle
         last=last+1
         x(last)=t
         call coeff(mu,mid,half,filter,t)
         call power_sums(0.0_rp,1.0_rp,filter,trace,0,q)
         prefix(:,last)=q(1,:)
      end do
      last=last+1
      call power_sums(0.0_rp,1.0_rp,c,trace,0,q)
      prefix(:,last)=q(1,:)
      allocate(score(0:4,0:last),parent(4,0:last))
      score=huge(1.0_rp)
      score(0,0)=0
      parent=-1
      do j=1,last
         do i=0,j-1
            w=prefix(:,j)-prefix(:,i)
            if (w(0)<0.001_rp*prefix(0,last)) cycle
            u=w(1)/w(0)
            cost=w(4)-4*u*w(3)+6*u*u*w(2)-3*u**4*w(0)
            if (cost < -1.e-11_rp) error stop 'GASA invalid window fourth moment'
            do k=1,4
               if (score(k-1,i)==huge(1.0_rp)) cycle
               if (score(k-1,i)+cost>=score(k,j)) cycle
               score(k,j)=score(k-1,i)+cost
               parent(k,j)=i
            end do
         end do
      end do
      if (parent(4,last)<0) error stop 'GASA insufficient occupied windows'
      j=last
      do k=4,2,-1
         j=parent(k,j)
         cuts(k-1)=half*x(j)+(mid-mu)
      end do
   end subroutine

   subroutine partition(mu,mid,half,c,mom,cuts,filters)
      real(rp), intent(in) :: mu,mid,half,c(0:),mom(:,0:)
      real(rp), intent(inout) :: cuts(3)
      real(rp), intent(out) :: filters(0:,:)
      real(rp) :: last(0:size(c)-1),prefix(0:size(c)-1)
      integer :: i
      if (all(cuts==0)) call select_cuts(mu,mid,half,c,mom,cuts)
      if (.not.all(ieee_is_finite(cuts)).or.any(cuts(2:)<=cuts(:2)).or.cuts(3)>=0) &
         error stop 'GASA invalid window boundaries'
      last=0
      do i=1,3
         call coeff(mu,mid,half,prefix,(mu-mid+cuts(i))/half)
         filters(:,i)=prefix-last
         last=prefix
      end do
      filters(:,4)=c-last
   end subroutine

   ! A single chemical potential fills all sites and both spins in the cell.
   ! For collinear cells each output column is [sites 1..N up, sites 1..N down],
   ! with nine consecutive cubic harmonics per site. Preserve the one-site
   ! coupled-spin layout and its LAPACK leading dimensions.
   subroutine gasa_solve(mode,n,lld,target,h,o,mu,raw,stats,higher,cuts,window,nz,rho_ud,rot,cross,scalar, &
                         wave_a,wave_b,xyz,xyz_fft)
      character(*), intent(in) :: mode
      integer, intent(in) :: n,lld
      integer, optional, intent(in) :: nz
      real(rp), intent(in) :: target
      complex(rp), intent(in) :: h(:,:,:,:),o(:,:,:,:)
      real(rp), intent(out) :: mu,raw(:,0:),stats(8)
      ! Optional uncentered products in the same global energy gauge as raw.
      real(rp), intent(out), optional :: higher(:,3:)
      ! Zero cuts request selection. Subsequent calls keep their offsets
      ! relative to the chemical potential in Ry. Window powers are global.
      real(rp), optional, intent(inout) :: cuts(3)
      real(rp), optional, intent(out) :: window(:,0:,:)
      ! Lab-frame inputs use rot to request local spinor projections of
      ! every moment. The optional site coherence uses the same frame.
      complex(rp), optional, intent(in) :: rot(:,:,:)
      ! This diagnostic is independent of the radial feedback.
      complex(rp), optional, intent(out) :: rho_ud(:)
      ! Off-diagonal shell moments in the same frame as the diagonals.
      ! (3*(site-1)+l+1, energy power, 0 for full band or 1:4 for windows)
      complex(rp), optional, intent(out) :: cross(:,0:,0:)
      type(gasa_scalar_spectrum), optional, intent(out) :: scalar
      ! Optional frozen RS radial projection. Maps follow the layout of H in the
      ! incoming spin frame. Return one row [X,Re Y,Z] per spin-orbital.
      complex(rp), contiguous, optional, intent(in) :: wave_a(:,:,:,:),wave_b(:,:,:,:)
      real(rp), optional, intent(out) :: xyz(:,:)
      logical, optional, intent(in) :: xyz_fft
      complex(rp), allocatable :: roots(:,:,:,:)
      complex(rp), allocatable :: pair(:,:),states(:,:,:)
      real(rp), allocatable :: xy(:,:),temp(:,:)
      integer :: sh,deg
      real(rp), allocatable :: filters(:,:)
      real(rp) :: f0(4),f1(4),f2(4)
      integer :: iw
      real(rp), allocatable :: eig(:,:,:),w(:,:,:,:),mom(:,:),c(:),f(:,:,:)
      complex(rp), allocatable :: t(:,:,:,:)
      integer :: m,nc,ns,ncfs,i,j,k,s,it,p,q,ld
      real(rp) :: lo,hi,mid,half,ne,x,xx,base(size(raw,1)),b0,b1,b2
      logical :: rs
      m=size(h,1)
      ns=size(h,4)
      ld=max(18,m)
      nc=n**3
      if (present(nz)) then
         if (nz/=n.and.nz/=1) error stop 'GASA invalid third grid dimension'
         nc=n*n*nz
      end if
      ncfs=2*lld+2
      rs=mode=='rs'
      if (.not.rs.and.mode/='matched'.and.mode/='k') error stop 'GASA invalid solver'
      if (.not.((ns==2.and.m>=9.and.mod(m,9)==0).or.(ns==1.and.m>=18.and.mod(m,18)==0)).or. &
          size(h,2)/=m.or.size(h,3)/=nc.or.any(shape(raw)/=[ns*m,3]).or. &
          any(shape(o)/=shape(h)).or.n<2.or.lld<2) error stop 'GASA inconsistent shape or depth'
      if (present(rot)) then
         if (ns/=1.or.any(shape(rot)/=[2,2,m/18]).or..not.all(ieee_is_finite(abs(rot)))) &
            error stop 'GASA invalid spin projectors'
         do i=1,m/18
            if (maxval(abs(matmul(conjg(transpose(rot(:,:,i))),rot(:,:,i))- &
                  reshape([1,0,0,1],[2,2])))>1.e-12_rp) error stop 'GASA nonunitary spin projectors'
         end do
      end if
      if (present(xyz).or.present(wave_a).or.present(wave_b).or.present(xyz_fft)) then
         if (.not.(present(xyz).and.present(wave_a).and.present(wave_b))) error stop 'GASA incomplete radial projection'
         if (.not.rs.or.any(shape(wave_a)/=shape(h)).or.any(shape(wave_b)/=shape(h)).or. &
             any(shape(xyz)/=[ns*m,3])) error stop 'GASA invalid radial projection'
         allocate(roots(m,m,nc,ns))
      end if
      if (present(window).neqv.present(cuts)) error stop 'GASA needs windows and cuts together'
      if (present(window)) then
         if (.not.present(higher).or.mode=='k'.or.any(shape(window)/=[ns*m,5,4])) &
            error stop 'GASA windows require rs or matched fourth order'
         allocate(filters(0:ncfs-1,4))
         window=0
      end if
      if (present(higher)) then
         if (any(shape(higher)/=[ns*m,2])) error stop 'GASA inconsistent higher moment shape'
      end if
      if (.not.ieee_is_finite(target).or.target<=0.or.target>=ns*m) error stop 'GASA invalid electron count'
      if (present(rho_ud)) then
         if (ns/=1.or.size(rho_ud)/=m/18) error stop 'GASA invalid spin trace dimensions'
         rho_ud=0
      end if
      sh=m/6
      deg=merge(4,2,present(higher))
      if (present(cross)) then
         if (ns/=1.or.any(shape(cross)/=[sh,deg+1,merge(5,1,present(window))])) &
            error stop 'GASA inconsistent shell coherence'
         cross=0
      end if
      if (present(rho_ud).or.present(cross)) then
         if (rs) then
            allocate(pair(sh,0:ncfs-1+deg))
         else
            allocate(states(sh,m,nc))
         end if
      end if
      allocate(t(m,m,nc,ns),c(0:ncfs-1))
      if (.not.rs) allocate(eig(m,nc,ns),w(m,m,nc,ns),f(m,nc,ns))
      allocate(mom(ns*m,0:ncfs-1+merge(4,2,present(higher))))
      stats=0
      stats(3)=huge(1.0_rp)
      do s=1,ns
         do k=1,nc
            if (present(xyz)) then
               call one_block(h(:,:,k,s),o(:,:,k,s),t(:,:,k,s),ld,stats,inverse_root=roots(:,:,k,s))
            else if (rs) then
               call one_block(h(:,:,k,s),o(:,:,k,s),t(:,:,k,s),ld,stats)
            else if (allocated(states)) then
               call one_block(h(:,:,k,s),o(:,:,k,s),t(:,:,k,s),ld,stats,eig(:,k,s),w(:,:,k,s),states(:,:,k),rot)
            else
               call one_block(h(:,:,k,s),o(:,:,k,s),t(:,:,k,s),ld,stats,eig(:,k,s),w(:,:,k,s),rot=rot)
            end if
         end do
      end do
      call enclosure(t,mid,half,rot)
      stats(6:7)=[mid,half]
      if (rs) then
         do s=1,ns
            do k=1,nc
               do i=1,m
                  t(i,i,k,s)=t(i,i,k,s)-mid
               end do
            end do
            t(:,:,:,s)=t(:,:,:,s)/half
            call propagate(t(:,:,:,s),n,mom(1+(s-1)*m:s*m,:),pair,rot)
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
                     do j=0,merge(ubound(mom,2),ncfs-1,present(window))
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
      if (present(xyz)) then
         do s=1,ns
            call project_waves(t(:,:,:,s),roots(:,:,:,s),wave_a(:,:,:,s),wave_b(:,:,:,s),c,n, &
                               xyz(1+(s-1)*m:s*m,:),rot,xyz_fft)
         end do
         deallocate(roots)
      end if
      if (present(window)) call partition(mu,mid,half,c,mom,cuts,filters)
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
         if (present(cross)) then
            ! Reuse the real diagonal filter, including its E and E^2 tails.
            allocate(xy(2*sh,0:ubound(pair,2)),temp(2*sh,0:deg))
            xy(1:sh,:)=real(pair,rp)
            xy(sh+1:,:)=aimag(pair)
            call power_sums(mid,half,c,xy,0,temp)
            cross(:,:,0)=cmplx(temp(:sh,:),temp(sh+1:,:),rp)
         else if (present(rho_ud)) then
            do i=1,m/18
               do j=0,ncfs-1
                  rho_ud(i)=rho_ud(i)+c(j)*sum(pair(3*i-2:3*i,j))
               end do
            end do
         end if
         if (present(higher)) call power_sums(mid,half,c,mom,3,higher)
         if (present(window)) then
            do iw=1,4
               call power_sums(mid,half,filters(:,iw),mom,0,window(:,:,iw))
               if (present(cross)) then
                  call power_sums(mid,half,filters(:,iw),xy,0,temp)
                  cross(:,:,iw)=cmplx(temp(:sh,:),temp(sh+1:,:),rp)
               end if
            end do
         end if
      else
         do s=1,ns
            p=(s-1)*m+1
            q=s*m
            do k=1,nc
               do i=1,m
                  xx=eig(i,k,s)
                  if (mode=='matched') then
                     x=(xx-mid)/half
                     f(i,k,s)=occupation_clenshaw(x,c)
                     if (present(window)) then
                        ! Independent direct projection on the matched path.
                        f1=0
                        f2=0
                        do j=ncfs-1,1,-1
                           f0=2*x*f1-f2+filters(j,:)
                           f2=f1
                           f1=f0
                        end do
                        f0=(x*f1-f2+filters(0,:))/nc
                        do j=0,4
                           do iw=1,4
                              window(p:q,j,iw)=window(p:q,j,iw)+w(:,i,k,s)*f0(iw)
                              if (present(cross)) cross(:,j,iw)=cross(:,j,iw)+states(:,i,k)*f0(iw)
                           end do
                           f0=f0*xx
                        end do
                     end if
                  end if
                  if (present(cross)) then
                     do j=0,deg
                        cross(:,j,0)=cross(:,j,0)+states(:,i,k)*(f(i,k,s)*xx**j/nc)
                     end do
                  else if (present(rho_ud)) then
                     do j=1,m/18
                        rho_ud(j)=rho_ud(j)+sum(states(3*j-2:3*j,i,k))*(f(i,k,s)/nc)
                     end do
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
      if (present(window)) then
         if (.not.all(ieee_is_finite(window)).or.minval(window(:,0,:))< -1.e-11_rp.or. &
             maxval(abs(sum(window(:,:2,:),dim=3)-raw))>1.e-10_rp.or. &
             maxval(abs(sum(window(:,3:4,:),dim=3)-higher))>1.e-10_rp) &
            error stop 'GASA inconsistent window projections'
      end if
      if (present(cross)) then
         if (.not.all(ieee_is_finite(abs(cross)))) error stop 'GASA nonfinite shell coherence'
         if (present(window)) then
            if (maxval(abs(sum(cross(:,:,1:4),dim=3)-cross(:,:,0)))>1.e-10_rp) &
               error stop 'GASA inconsistent window coherence'
         end if
         if (present(rho_ud)) then
            do i=1,m/18
               rho_ud(i)=sum(cross(3*i-2:3*i,0,0))
            end do
         end if
      end if
      stats(8)=sum(raw(:,0))-target
      if (present(higher)) then
         if (.not.all(ieee_is_finite(higher))) error stop 'GASA nonfinite higher moments'
      end if
      if (.not.all(ieee_is_finite(raw)).or.abs(stats(8))>1.e-11_rp.or. &
          minval(raw(:,0))< -1.e-11_rp.or.maxval(raw(:,0))>1+1.e-11_rp) error stop 'GASA invalid population'
      if (present(scalar).and.ns==2) then
         if (rs) then
            call move_alloc(mom,scalar%mom)
         else
            call move_alloc(eig,scalar%eig)
            call move_alloc(w,scalar%weights)
         end if
      end if
   end subroutine

   ! Columns contain T_j(x_b) for all states b at one k point, including
   ! the uniform k weight. Both eigensolvers use the same plotted width.
   subroutine spectral_polynomials(x,nk,poly)
      real(rp), intent(in) :: x(:)
      integer, intent(in) :: nk
      real(rp), intent(out) :: poly(:,0:)
      integer :: j
      poly(:,0)=1.0_rp/nk
      poly(:,1)=x/nk
      do j=2,ubound(poly,2)
         poly(:,j)=2*x*poly(:,j-1)-poly(:,j-2)
      end do
   end subroutine

   ! Scalar channels have real symmetric onsite blocks on the complete
   ! inversion-paired periodic grid. Each complex m pair mixes real
   ! harmonics in quadrature, so its cross terms cancel in the diagonal.
   subroutine gasa_scalar_dos(cache,mid,half,basis,channels)
      type(gasa_scalar_spectrum), intent(inout) :: cache
      real(rp), intent(in) :: mid,half
      complex(rp), intent(in) :: basis(9,9)
      real(rp), intent(out) :: channels(:,:,0:)
      real(rp), allocatable :: poly(:,:),up(:,:),dn(:,:)
      integer :: m,last,i,k,nk,s,lo
      m=size(channels,2)
      last=ubound(channels,3)
      if (allocated(cache%eig)) then
         nk=size(cache%eig,2)
         allocate(cache%mom(2*m,0:last),source=0.0_rp)
         allocate(poly(m,0:last))
         do s=1,2
            lo=(s-1)*m+1
            do k=1,nk
               call spectral_polynomials((cache%eig(:,k,s)-mid)/half,nk,poly)
               cache%mom(lo:lo+m-1,:)=cache%mom(lo:lo+m-1,:)+matmul(cache%weights(:,:,k,s),poly)
            end do
         end do
         deallocate(cache%eig,cache%weights)
      end if
      channels=0
      allocate(up(9,0:last),dn(9,0:last))
      do i=1,m,9
         up=matmul(abs(basis)**2,cache%mom(i:i+8,0:last))
         dn=matmul(abs(basis)**2,cache%mom(i+m:i+m+8,0:last))
         channels(1,i:i+8,:)=up+dn
         channels(4,i:i+8,:)=up-dn
      end do
      deallocate(cache%mom)
   end subroutine

   ! Charge and Pauli traces of one orbital, with c = rho(up,down).
   pure function pauli_channel(up,dn,c) result(a)
      real(rp), intent(in) :: up,dn
      complex(rp), intent(in) :: c
      real(rp) :: a(4)
      a=[up+dn,2*real(c,rp),-2*aimag(c),up-dn]
   end function

   ! Take the spherical diagonal from the full origin block before the
   ! recurrence buffers rotate. No further Hamiltonian action is needed.
   subroutine spinor_moment(block,basis,channels)
      complex(rp), intent(in) :: block(:,:),basis(9,9)
      real(rp), intent(out) :: channels(:,:)
      complex(rp) :: up(9,9),dn(9,9),ud(9,9)
      integer :: i,j,q,m
      m=size(block,1)/2
      do i=1,m,9
         q=i+m
         up=matmul(basis,block(i:i+8,i:i+8))
         dn=matmul(basis,block(q:q+8,q:q+8))
         ud=matmul(basis,block(i:i+8,q:q+8))
         do j=1,9
            channels(:,i+j-1)=pauli_channel(real(dot_product(basis(j,:),up(j,:)),rp), &
                                  real(dot_product(basis(j,:),dn(j,:)),rp),dot_product(basis(j,:),ud(j,:)))
         end do
      end do
   end subroutine

   ! Independent eigensolver projection, before occupations are applied.
   subroutine spinor_states(vec,basis,x,nk,channels)
      complex(rp), intent(in) :: vec(:,:),basis(9,9)
      real(rp), intent(in) :: x(:)
      integer, intent(in) :: nk
      real(rp), intent(inout) :: channels(:,:,0:)
      real(rp), allocatable :: poly(:,:),weights(:,:)
      complex(rp), allocatable :: up(:,:),dn(:,:)
      integer :: i,j,k,m
      m=size(vec,1)/2
      allocate(poly(2*m,0:ubound(channels,3)),weights(36,2*m),up(9,2*m),dn(9,2*m))
      call spectral_polynomials(x,nk,poly)
      do i=1,m,9
         up=matmul(basis,vec(i:i+8,:))
         dn=matmul(basis,vec(i+m:i+m+8,:))
         do k=1,2*m
            do j=1,9
               weights(4*j-3:4*j,k)=pauli_channel(abs(up(j,k))**2,abs(dn(j,k))**2,up(j,k)*conjg(dn(j,k)))
            end do
         end do
         associate(bin=>channels(:,i:i+8,:))
            bin=bin+reshape(matmul(weights,poly),shape(bin))
         end associate
      end do
   end subroutine

   ! One diagnostic pass on the last electronic pencil. Return the complete
   ! origin-cell block in the laboratory, spin-major symmetric Lowdin basis.
   ! The incoming chemical potential and scale belong to this same pencil.
   subroutine gasa_onsite(mode,n,lld,h,o,mu,mid,half,density,basis,channels)
      character(*), intent(in) :: mode
      integer, intent(in) :: n,lld
      complex(rp), intent(in) :: h(:,:,:,:),o(:,:,:,:)
      real(rp), intent(in) :: mu,mid,half
      complex(rp), intent(out) :: density(:,:)
      complex(rp), optional, intent(in) :: basis(9,9)
      real(rp), optional, intent(out) :: channels(:,:,0:)
      type(gasa_plan) :: plan
      integer :: m,nc,i,j,k
      real(rp) :: stats(8),occ
      real(rp), allocatable :: c(:),e(:),w(:,:)
      complex(rp), allocatable :: t(:,:,:),u(:,:,:),v(:,:,:),z(:,:,:),tmp(:,:,:)
      complex(rp), allocatable :: vec(:,:),weighted(:,:)
      complex(rp), parameter :: one=(1.0_rp,0.0_rp)

      m=size(h,1)
      nc=size(h,3)
      if (m<18.or.mod(m,18)/=0.or.size(h,2)/=m.or.size(h,4)/=1.or. &
          any(shape(o)/=shape(h)).or.any(shape(density)/=[m,m]).or. &
          n<2.or.(nc/=n*n.and.nc/=n**3).or.lld<2) error stop 'GASA invalid onsite dimensions'
      if (.not.all(ieee_is_finite([mu,mid,half])).or.half<=0) error stop 'GASA invalid onsite scale'
      stats=0
      stats(3)=huge(1.0_rp)
      if (mode/='k') then
         allocate(c(0:2*lld+1))
         call coeff(mu,mid,half,c)
      end if
      density=0
      if (present(channels).neqv.present(basis)) error stop 'GASA missing spectral arguments'
      if (present(channels)) then
         if (any(shape(channels)/=[4,m/2,2*lld+2])) error stop 'GASA invalid spectrum dimensions'
         channels=0
      end if
      select case (mode)
      case ('rs')
         allocate(t(m,m,nc),u(m,m,nc),v(m,m,nc),z(m,m,nc))
         do k=1,nc
            call one_block(h(:,:,k,1),o(:,:,k,1),t(:,:,k),m,stats)
            do i=1,m
               t(i,i,k)=t(i,i,k)-mid
            end do
         end do
         t=t/half
         call conv_init(plan,m,n,nc/(n*n))
         u=0
         do i=1,m
            u(i,i,1)=one
         end do
         ! conv_apply already includes 1/nc. Use the full origin matrix
         ! of each Chebyshev vector, without the diagonal doubling trick.
         call conv_apply(plan,t,u,v)
         density=c(0)*u(:,:,1)+c(1)*v(:,:,1)
         if (present(channels)) then
            call spinor_moment(u(:,:,1),basis,channels(:,:,0))
            call spinor_moment(v(:,:,1),basis,channels(:,:,1))
         end if
         do j=2,ubound(c,1)
            call conv_apply(plan,t,v,z)
            z=2*z-u
            density=density+c(j)*z(:,:,1)
            if (present(channels)) call spinor_moment(z(:,:,1),basis,channels(:,:,j))
            call move_alloc(u,tmp)
            call move_alloc(v,u)
            call move_alloc(z,v)
            call move_alloc(tmp,z)
         end do
         call conv_free(plan)
      case ('matched','k')
         allocate(t(m,m,1),e(m),w(m,m),vec(m,m),weighted(m,m))
         do k=1,nc
            call one_block(h(:,:,k,1),o(:,:,k,1),t(:,:,1),m,stats,e,w,vec=vec)
            if (maxval(abs(e-mid))/half>0.850001_rp) error stop 'GASA onsite spectral enclosure failed'
            if (present(channels)) call spinor_states(vec,basis,(e-mid)/half,nc,channels)
            do i=1,m
               if (mode=='matched') then
                  occ=occupation_clenshaw((e(i)-mid)/half,c)
               else
                  occ=1/(1+exp(min(600.0_rp,(e(i)-mu)/kt)))
               end if
               weighted(:,i)=(occ/nc)*vec(:,i)
            end do
            call zgemm('N','C',m,m,m,one,weighted,m,vec,m,one,density,m)
         end do
      case default
         error stop 'GASA invalid onsite solver'
      end select
      if (.not.all(ieee_is_finite(abs(density)))) error stop 'GASA nonfinite onsite density'
      if (maxval(abs(density-conjg(transpose(density))))>1.e-10_rp) error stop 'GASA non-Hermitian onsite density'
   end subroutine gasa_onsite

   pure real(rp) function occupation_clenshaw(x,c) result(f)
      real(rp), intent(in) :: x,c(0:)
      real(rp) :: b0,b1,b2
      integer :: j
      b1=0
      b2=0
      do j=ubound(c,1),1,-1
         b0=2*x*b1-b2+c(j)
         b2=b1
         b1=b0
      end do
      f=x*b1-b2+c(0)
   end function occupation_clenshaw
end module
