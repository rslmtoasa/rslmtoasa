! Unit B.5 spin-orbit matrix for nonmagnetic spd sites.
! A and B=hbar act in the native real cubic harmonic orbital frame.
module gasa_soc_mod
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use precision_mod, only: rp
   use radial_ground_state_mod, only: radial_ground_state, radial_simpson_weight
   use math_mod, only: L_x, L_y, L_z
   implicit none
   private
   public :: gasa_soc_radial, gasa_soc_matrix, gasa_soc_multisite
contains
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
   ! xi(u,v,l) uses u,v=1,2 for P and dP/dE, and l=1,2 for p,d.
   subroutine gasa_soc_radial(rg,vzt,z,xi)
      type(radial_ground_state), intent(in) :: rg
      real(rp), intent(in) :: vzt(:,:),z
      real(rp), intent(out) :: xi(2,2,2)
      real(rp), parameter :: c2=274.074_rp**2
      real(rp), allocatable :: v(:),grad(:)
      real(rp) :: r,w,enu,mass,p(2)
      integer :: n,i,l
      if (.not.rg%valid .or. rg%lmax/=2 .or. .not.allocated(rg%r) .or. &
          .not.allocated(rg%pauli_large) .or. .not.allocated(rg%sr_large_dot) .or. &
          .not.allocated(rg%sr_enu)) error stop 'GASA SOC: missing accepted spd radial state'
      n=size(rg%r)
      if (n<5 .or. mod(n,2)==0 .or. size(vzt,1)<n .or. size(vzt,2)/=2) error stop 'GASA SOC: mesh size'
      if (any(rg%r(2:)<=0.0_rp)) error stop 'GASA SOC: nonpositive radius'
      if (maxval(abs(vzt(2:n,1)-vzt(2:n,2)))>1.e-8_rp .or. &
          maxval(abs(rg%sr_enu(:,1)-rg%sr_enu(:,2)))>1.e-8_rp) error stop 'GASA SOC requires equal spin channels'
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
            p=[rg%pauli_large(i,l+1,1),rg%sr_large_dot(i,l+1,1)]
            xi(:,1,l)=xi(:,1,l)+w*p*p(1)
            xi(:,2,l)=xi(:,2,l)+w*p*p(2)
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

   ! Spin-major B.5 projection using the current radial integrals of every site.
   ! The angular interaction is local to a row shell. All columns of A and B
   ! participate, including intersite tails on either side of that shell.
   subroutine gasa_soc_multisite(a,b,xi,hso)
      complex(rp), intent(in) :: a(:,:),b(:,:)
      real(rp), intent(in) :: xi(:,:,:,:)
      complex(rp), intent(out) :: hso(:,:)
      complex(rp), parameter :: zi=(0.0_rp,1.0_rp),one=(1.0_rp,0.0_rp),zero=(0.0_rp,0.0_rp)
      complex(rp), allocatable :: q0(:,:),q1(:,:),block(:,:)
      complex(rp) :: op(9,9)
      integer :: k,l,i,j,ia,m,nsite,t

      nsite=size(xi,4)
      m=9*nsite
      if (nsite<1.or.any(shape(xi)/=[2,2,2,nsite]).or.any(shape(a)/=[m,m]).or. &
          any(shape(b)/=[m,m]).or.any(shape(hso)/=[2*m,2*m])) error stop 'GASA SOC: invalid multisite dimensions'
      if (.not.allocated(L_x)) error stop 'GASA SOC: initialize native math operators first'
      if (size(L_x,1)/=9) error stop 'GASA SOC requires spd'
      allocate(q0(m,m),q1(m,m),block(m,m))
      do k=1,2
         if (k==1) then
            op=0.5_rp*L_z
         else
            op=0.5_rp*(L_x-zi*L_y)
         end if
         q0=zero
         q1=zero
         do ia=1,nsite
            t=9*(ia-1)
            do l=1,2
               i=l**2+1
               j=(l+1)**2
               associate(rows_a=>a(t+i:t+j,:),rows_b=>b(t+i:t+j,:),x=>xi(:,:,l,ia))
                  q0(t+i:t+j,:)=matmul(op(i:j,i:j),x(1,1)*rows_a+x(1,2)*rows_b)
                  q1(t+i:t+j,:)=matmul(op(i:j,i:j),x(2,1)*rows_a+x(2,2)*rows_b)
               end associate
            end do
         end do
         call zgemm('C','N',m,m,m,one,a,m,q0,m,zero,block,m)
         call zgemm('C','N',m,m,m,one,b,m,q1,m,one,block,m)
         hso(1:m,(k-1)*m+1:k*m)=block
      end do
      hso(m+1:,m+1:)=-hso(1:m,1:m)
      hso(m+1:,1:m)=conjg(transpose(hso(1:m,m+1:)))
   end subroutine gasa_soc_multisite
end module gasa_soc_mod
