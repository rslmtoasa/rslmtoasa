! Projected spin-orbit matrix for spd sites in common or local spin frames.
! A and B=hbar act in the native real cubic harmonic orbital frame.
module gasa_soc_mod
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use precision_mod, only: rp
   use radial_ground_state_mod, only: radial_ground_state, radial_simpson_weight
   use math_mod, only: L_x, L_y, L_z, cross_product, normalize
   implicit none
   private
   public :: gasa_local_frame, gasa_spin_links, gasa_soc_local
   public :: gasa_spin_frame, gasa_soc_radial, gasa_soc_matrix, gasa_soc_multisite, gasa_soc_spinor
contains
   ! Columns are spin axes in the Cartesian laboratory frame. The choice of
   ! transverse pair fixes only a spinor phase. Preserve the +z convention.
   subroutine gasa_spin_frame(axis,frame)
      real(rp), intent(in) :: axis(3)
      real(rp), intent(out) :: frame(3,3)
      real(rp) :: ref(3)
      if (.not.all(ieee_is_finite(axis)).or.norm2(axis)<=tiny(1.0_rp)) error stop 'GASA invalid spin axis'
      frame(:,3)=normalize(axis)
      ref=[0.0_rp,0.0_rp,1.0_rp]
      if (abs(frame(3,3))>0.9_rp) ref=[1.0_rp,0.0_rp,0.0_rp]
      frame(:,2)=normalize(cross_product(frame(:,3),ref))
      frame(:,1)=cross_product(frame(:,2),frame(:,3))
   end subroutine gasa_spin_frame

   ! U maps local spinors to the laboratory basis. Use the larger
   ! diagonal of (1+n.sigma)/2 at the poles to avoid subtractive loss.
   ! The off-diagonal Pauli matrix elements give e1 - i e2 in this gauge.
   subroutine gasa_local_frame(axis,frame,u)
      use math_mod, only: sigma_x, sigma_y, sigma_z
      real(rp), intent(in) :: axis(3)
      real(rp), intent(out) :: frame(3,3)
      complex(rp), intent(out) :: u(2,2)
      complex(rp) :: v(3)
      real(rp) :: n(3)
      if (.not.all(ieee_is_finite(axis)).or.norm2(axis)<=tiny(1.0_rp)) error stop 'GASA invalid local spin axis'
      n=normalize(axis)
      if (n(3)>=0) then
         u(:,1)=[cmplx(1+n(3),0.0_rp,rp),cmplx(n(1),n(2),rp)]
      else
         u(:,1)=[cmplx(n(1),-n(2),rp),cmplx(1-n(3),0.0_rp,rp)]
      end if
      u(:,1)=u(:,1)/sqrt(2*(1+abs(n(3))))
      u(:,2)=[-conjg(u(2,1)),conjg(u(1,1))]
      v=[dot_product(u(:,1),matmul(sigma_x,u(:,2))),dot_product(u(:,1),matmul(sigma_y,u(:,2))), &
         dot_product(u(:,1),matmul(sigma_z,u(:,2)))]
      frame(:,1)=real(v,rp)
      frame(:,2)=-aimag(v)
      frame(:,3)=n
   end subroutine gasa_local_frame

   ! Change basis on both ends before contracting intermediate sites in
   ! hbar, O, H and K3. For any cell translation the link is the same.
   subroutine gasa_spin_links(u,s,sdot,ss,ds)
      complex(rp), intent(in) :: u(:,:,:),s(:,:),sdot(:,:)
      complex(rp), intent(out) :: ss(:,:),ds(:,:)
      complex(rp) :: link(2,2)
      integer :: i,j,a,b,k,l,x,y,m,ns
      ns=size(u,3)
      m=9*ns
      if (any(shape(u)/=[2,2,ns]).or.any(shape(s)/=[m,m]).or.any(shape(sdot)/=[m,m]).or. &
          any(shape(ss)/=[2*m,2*m]).or.any(shape(ds)/=[2*m,2*m])) error stop 'GASA spin link dimensions'
      do j=1,ns
         b=9*(j-1)
         do i=1,ns
            a=9*(i-1)
            link=matmul(conjg(transpose(u(:,:,i))),u(:,:,j))
            do l=1,2
               y=b+m*(l-1)
               do k=1,2
                  x=a+m*(k-1)
                  ss(x+1:x+9,y+1:y+9)=link(k,l)*s(a+1:a+9,b+1:b+9)
                  ds(x+1:x+9,y+1:y+9)=link(k,l)*sdot(a+1:a+9,b+1:b+9)
               end do
            end do
         end do
      end do
   end subroutine gasa_spin_links

   ! Every local (site,spin,shell) row now contains both spin columns.
   ! Contract the two radial functions against all these columns, using
   ! U_i^dagger (L.sigma) U_i on the site carrying the radial integral.
   subroutine gasa_soc_local(a,b,xi,frame,hso)
      complex(rp), intent(in) :: a(:,:),b(:,:)
      real(rp), intent(in) :: xi(:,:,:,:),frame(:,:,:)
      complex(rp), intent(out) :: hso(:,:)
      complex(rp), parameter :: zi=(0.0_rp,1.0_rp),one=(1.0_rp,0.0_rp),zero=(0.0_rp,0.0_rp)
      complex(rp), allocatable :: q0(:,:),q1(:,:)
      complex(rp) :: op(9,9),angular(9,9,3)
      integer :: m,n,ns,i,j,k,l,ia,s,t,r,c,u,v
      ns=size(xi,4)
      m=9*ns
      n=2*m
      if (ns<1.or.any(shape(a)/=[n,n]).or.any(shape(b)/=[n,n]).or.any(shape(hso)/=[n,n]).or. &
          any(shape(xi)/=[4,4,2,ns]).or.any(shape(frame)/=[3,3,ns])) error stop 'GASA local SOC dimensions'
      if (.not.allocated(L_x)) error stop 'GASA SOC: initialize native math operators first'
      if (size(L_x,1)/=9) error stop 'GASA SOC requires spd'
      allocate(q0(n,n),q1(n,n))
      q0=zero
      q1=zero
      do ia=1,ns
         do k=1,3
            angular(:,:,k)=frame(1,k,ia)*L_x+frame(2,k,ia)*L_y+frame(3,k,ia)*L_z
         end do
         do s=1,2
            r=9*(ia-1)+m*(s-1)
            u=2*s-1
            do t=1,2
               c=9*(ia-1)+m*(t-1)
               v=2*t-1
               if (s==t) then
                  op=merge(0.5_rp,-0.5_rp,s==1)*angular(:,:,3)
               else
                  op=0.5_rp*(angular(:,:,1)+merge(-zi,zi,s==1)*angular(:,:,2))
               end if
               do l=1,2
                  i=l*l+1
                  j=(l+1)**2
                  associate(at=>a(c+i:c+j,:),bt=>b(c+i:c+j,:),x=>xi(u:u+1,v:v+1,l,ia), &
                            qa=>q0(r+i:r+j,:),qb=>q1(r+i:r+j,:))
                     qa=qa+matmul(op(i:j,i:j),x(1,1)*at+x(1,2)*bt)
                     qb=qb+matmul(op(i:j,i:j),x(2,1)*at+x(2,2)*bt)
                  end associate
               end do
            end do
         end do
      end do
      call zgemm('C','N',n,n,n,one,a,n,q0,n,zero,hso,n)
      call zgemm('C','N',n,n,n,one,b,n,q1,n,one,hso,n)
   end subroutine gasa_soc_local

   ! Derivatives at all knots of the not-a-knot cubic spline. The
   ! independent variable is log(r) on positive radii only.
   subroutine spline_derivatives(x,y,d)
      real(rp), intent(in) :: x(:),y(:)
      real(rp), intent(out) :: d(:)
      real(rp), allocatable :: h(:),s(:),lo(:),mid(:),hi(:)
      integer :: i,n
      real(rp) :: span,q
      n=size(x)
      allocate(h(n-1),s(n-1),lo(n),mid(n),hi(n))
      h=x(2:)-x(:n-1)
      if (n<4 .or. any(h<=0.0_rp)) error stop 'GASA SOC: invalid log mesh'
      s=(y(2:)-y(:n-1))/h
      span=h(1)+h(2)
      mid(1)=h(2)
      hi(1)=span
      d(1)=((h(1)+2*span)*h(2)*s(1)+h(1)**2*s(2))/span
      do i=2,n-1
         lo(i)=h(i)
         mid(i)=2*(h(i-1)+h(i))
         hi(i)=h(i-1)
         d(i)=3*(h(i)*s(i-1)+h(i-1)*s(i))
      end do
      span=h(n-1)+h(n-2)
      lo(n)=span
      mid(n)=h(n-2)
      d(n)=((h(n-1)+2*span)*h(n-2)*s(n-1)+h(n-1)**2*s(n-2))/span
      do i=2,n
         q=lo(i)/mid(i-1)
         mid(i)=mid(i)-q*hi(i-1)
         d(i)=d(i)-q*d(i-1)
      end do
      d(n)=d(n)/mid(n)
      do i=n-1,1,-1
         d(i)=(d(i)-hi(i)*d(i+1))/mid(i)
      end do
   end subroutine spline_derivatives

   ! Call immediately after LMTST, before VZT is reused. VZT is the local
   ! total potential in Ry including -2Z/r. Both energies share this gauge.
   ! Magnetic indices are (P_up, dP_up/dE, P_down, dP_down/dE).
   ! The 2x2 form is the equal-channel limit. Shell indices 1,2 are p,d.
   subroutine gasa_soc_radial(rg,vzt,z,xi)
      type(radial_ground_state), intent(in) :: rg
      real(rp), intent(in) :: vzt(:,:),z
      real(rp), intent(out) :: xi(:,:,:)
      real(rp), parameter :: c2=274.074_rp**2
      real(rp), allocatable :: v(:),grad(:)
      real(rp) :: r,w,enu,mass,p(4)
      integer :: n,i,l,j,d
      if (.not.rg%valid .or. rg%lmax/=2 .or. .not.allocated(rg%r) .or. &
          .not.allocated(rg%pauli_large) .or. .not.allocated(rg%sr_large_dot) .or. &
          .not.allocated(rg%sr_enu)) error stop 'GASA SOC: missing accepted spd radial state'
      n=size(rg%r)
      if (n<5 .or. mod(n,2)==0 .or. size(vzt,1)<n .or. size(vzt,2)/=2) error stop 'GASA SOC: mesh size'
      if (any(rg%r(2:)<=0.0_rp)) error stop 'GASA SOC: nonpositive radius'
      d=size(xi,1)
      if ((d/=2.and.d/=4).or.any(shape(xi)/=[d,d,2])) error stop 'GASA SOC: invalid radial block'
      if (d==2) then
         if (maxval(abs(vzt(2:n,1)-vzt(2:n,2)))>1.e-8_rp .or. &
             maxval(abs(rg%sr_enu(:,1)-rg%sr_enu(:,2)))>1.e-8_rp) error stop 'GASA SOC requires equal spin channels'
      end if
      ! Common spin-mean gradient and mass, separate bra and ket waves.
      allocate(v(2:n),grad(2:n))
      v=0.5_rp*(vzt(2:n,1)+vzt(2:n,2))
      call spline_derivatives(log(rg%r(2:)),v+2*z/rg%r(2:),grad)
      grad=grad/rg%r(2:)+2*z/rg%r(2:)**2
      xi=0.0_rp
      do l=1,2
         enu=0.5_rp*sum(rg%sr_enu(l+1,:))
         do i=2,n
            r=rg%r(i)
            mass=1.0_rp+(enu-v(i))/c2
            if (mass<=0.0_rp) error stop 'GASA SOC: nonpositive scalar mass'
            w=radial_simpson_weight(i,n)*rg%a*(r+rg%b)*2*grad(i)/(c2*r*mass**2)
            ! Upper components only in the B.5 volume term. The scalar
            ! normalization continues to use both components.
            p(1:2)=[rg%pauli_large(i,l+1,1),rg%sr_large_dot(i,l+1,1)]
            if (d==4) p(3:4)=[rg%pauli_large(i,l+1,2),rg%sr_large_dot(i,l+1,2)]
            do j=1,d
               xi(:,j,l)=xi(:,j,l)+w*p(:d)*p(j)
            end do
         end do
      end do
      if (.not.all(ieee_is_finite(xi))) error stop 'GASA SOC: invalid radial integral'
   end subroutine gasa_soc_radial

   ! Return only H_soc. Do not add legacy LSHAM to the same Hamiltonian.
   subroutine gasa_soc_matrix(a,b,xi,hso)
      complex(rp), intent(in) :: a(9,9),b(9,9)
      real(rp), intent(in) :: xi(2,2,2)
      complex(rp), intent(out) :: hso(18,18)
      complex(rp), parameter :: zi=(0.0_rp,1.0_rp)
      complex(rp) :: op(9,9),q0(9,9),q1(9,9)
      integer :: k,l,i,j
      if (.not.allocated(L_x)) error stop 'GASA SOC: initialize native math operators first'
      if (size(L_x,1)/=9) error stop 'GASA SOC requires spd'
      do k=1,2
         if (k==1) then
            op=0.5_rp*L_z
         else
            op=0.5_rp*(L_x-zi*L_y)
         end if
         q0=0.0_rp
         q1=0.0_rp
         do l=1,2
            i=l**2+1
            j=(l+1)**2
            q0(i:j,:)=matmul(op(i:j,i:j),xi(1,1,l)*a(i:j,:)+xi(1,2,l)*b(i:j,:))
            q1(i:j,:)=matmul(op(i:j,i:j),xi(2,1,l)*a(i:j,:)+xi(2,2,l)*b(i:j,:))
         end do
         hso(1:9,9*k-8:9*k)=matmul(conjg(transpose(a)),q0)+matmul(conjg(transpose(b)),q1)
      end do
      hso(10:18,10:18)=-hso(1:9,1:9)
      hso(10:18,1:9)=conjg(transpose(hso(1:9,10:18)))
   end subroutine gasa_soc_matrix

   ! Equal-channel interface for callers with a single scalar basis.
   subroutine gasa_soc_multisite(a,b,xi,hso)
      complex(rp), intent(in) :: a(:,:),b(:,:)
      real(rp), intent(in) :: xi(:,:,:,:)
      complex(rp), intent(out) :: hso(:,:)
      integer :: m
      m=size(a,1)
      if (any(shape(a)/=[m,m]).or.any(shape(b)/=[m,m])) error stop 'GASA SOC: invalid scalar basis'
      call gasa_soc_spinor(reshape(a,[m,m,1]),reshape(b,[m,m,1]),xi,hso)
   end subroutine gasa_soc_multisite

   ! X(s,0)=A_s, X(s,1)=h_s. Each local shell uses all columns on both
   ! sides. For magnetic inputs compute every (bra,ket) spin pair. Only
   ! the full xi matrix is symmetric, not each spin-flip subblock.
   subroutine gasa_soc_spinor(a,b,xi,hso,frame)
      complex(rp), intent(in) :: a(:,:,:),b(:,:,:)
      real(rp), intent(in) :: xi(:,:,:,:)
      complex(rp), intent(out) :: hso(:,:)
      real(rp), optional, intent(in) :: frame(3,3)
      complex(rp), parameter :: zi=(0.0_rp,1.0_rp),one=(1.0_rp,0.0_rp),zero=(0.0_rp,0.0_rp)
      complex(rp), allocatable :: q0(:,:),q1(:,:),block(:,:)
      complex(rp) :: op(9,9),angular(9,9,3)
      integer :: s,t,k,l,i,j,ia,m,nsite,offset,ns,u,v
      nsite=size(xi,4)
      m=9*nsite
      ns=size(a,3)
      if (nsite<1.or.ns<1.or.ns>2.or.any(shape(xi)/=[2*ns,2*ns,2,nsite]).or. &
          any(shape(a)/=[m,m,ns]).or.any(shape(b)/=[m,m,ns]).or. &
          any(shape(hso)/=[2*m,2*m])) error stop 'GASA SOC: invalid spinor dimensions'
      if (.not.allocated(L_x)) error stop 'GASA SOC: initialize native math operators first'
      if (size(L_x,1)/=9) error stop 'GASA SOC requires spd'
      ! Only the spin quantization frame rotates. Do not rotate the crystal
      ! harmonics, the structure constants, or the shared math operators.
      if (present(frame)) then
         do j=1,3
            angular(:,:,j)=frame(1,j)*L_x+frame(2,j)*L_y+frame(3,j)*L_z
         end do
      else
         angular(:,:,1)=L_x
         angular(:,:,2)=L_y
         angular(:,:,3)=L_z
      end if
      allocate(q0(m,m),q1(m,m),block(m,m))
      do s=1,ns
         u=2*s-1
         do t=1,2
            k=min(t,ns)
            v=2*k-1
            if (s==t) then
               op=merge(0.5_rp,-0.5_rp,s==1)*angular(:,:,3)
            else
               op=0.5_rp*(angular(:,:,1)+merge(-zi,zi,s==1)*angular(:,:,2))
            end if
            q0=zero
            q1=zero
            do ia=1,nsite
               offset=9*(ia-1)
               do l=1,2
                  i=l**2+1
                  j=(l+1)**2
                  associate(rows_a=>a(offset+i:offset+j,:,k),rows_b=>b(offset+i:offset+j,:,k), &
                            x=>xi(u:u+1,v:v+1,l,ia))
                     q0(offset+i:offset+j,:)=matmul(op(i:j,i:j),x(1,1)*rows_a+x(1,2)*rows_b)
                     q1(offset+i:offset+j,:)=matmul(op(i:j,i:j),x(2,1)*rows_a+x(2,2)*rows_b)
                  end associate
               end do
            end do
            call zgemm('C','N',m,m,m,one,a(:,:,s),m,q0,m,zero,block,m)
            call zgemm('C','N',m,m,m,one,b(:,:,s),m,q1,m,one,block,m)
            hso((s-1)*m+1:s*m,(t-1)*m+1:t*m)=block
         end do
      end do
      if (ns==1) then
         hso(m+1:,m+1:)=-hso(1:m,1:m)
         hso(m+1:,1:m)=conjg(transpose(hso(1:m,m+1:)))
      end if
   end subroutine gasa_soc_spinor
end module gasa_soc_mod
