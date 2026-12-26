! Manufactured spin-independent spd test of the radial and angular projections.
program test_gasa_soc
   use precision_mod, only: rp
   use radial_ground_state_mod, only: radial_ground_state
   use math_mod, only: L_x,L_y,L_z,init_math_operators
   use gasa_soc_mod, only: gasa_soc_radial,gasa_soc_matrix
   implicit none
   integer, parameter :: n=151
   real(rp), parameter :: z=78.0_rp,c2=274.074_rp**2
   complex(rp), parameter :: zi=(0.0_rp,1.0_rp)
   type(radial_ground_state) :: rg
   real(rp) :: v(n,2),exact(2,2,2),xi(2,2,2),r,t,w,grad,p(2),m
   complex(rp) :: a(9,9),b(9,9),h(18,18),probe(36,18),ls(18,18),ref(36,36),want(18,18)
   integer :: i,j,l,u
   call init_math_operators()
   rg%a=0.02_rp
   rg%b=0.13_rp
   allocate(rg%r(n))
   rg%valid=.true.
   call rg%begin_pauli_basis(2)
   rg%sr_enu(2,:)=0.1_rp
   rg%sr_enu(3,:)=-0.4_rp
   rg%r(1)=0.0_rp
   v(1,:)=0.0_rp
   exact=0.0_rp
   do i=2,n
      r=rg%b*(exp(rg%a*(i-1))-1.0_rp)
      t=log(r)
      rg%r(i)=r
      ! A not-a-knot spline is exact for the regular cubic in log radius.
      v(i,:)=-2*z/r+t+0.5_rp*t**2+0.2_rp*t**3
      grad=2*z/r**2+(1.0_rp+t+0.6_rp*t**2)/r
      w=merge(4.0_rp,2.0_rp,mod(i,2)==0)
      if (i==n) w=1.0_rp
      w=w*rg%a*(r+rg%b)/3
      do l=1,2
         p(1)=r**(l+1)*exp(-r)
         p(2)=(0.5_rp-r)*p(1)
         rg%pauli_large(i,l+1,:)=p(1)
         rg%sr_large_dot(i,l+1,:)=p(2)
         m=1.0_rp+(rg%sr_enu(l+1,1)-v(i,1))/c2
         do u=1,2
            exact(u,:,l)=exact(u,:,l)+(2*w*grad/(r*c2*m*m))*p(u)*p
         end do
      end do
   end do
   call gasa_soc_radial(rg,v,z,xi)
   if (maxval(abs(xi-exact))>1.e-11_rp) error stop 'SOC radial blocks'
   do i=1,9
      do j=1,9
         b(i,j)=cmplx(real(i+j,rp),real(i-j,rp),rp)/45
         a(i,j)=b(i,j)/i
      end do
      a(i,i)=a(i,i)+1
   end do
   call gasa_soc_matrix(a,b,xi,h)
   ls(1:9,1:9)=L_z/2
   ls(1:9,10:18)=(L_x-zi*L_y)/2
   ls(10:18,1:9)=(L_x+zi*L_y)/2
   ls(10:18,10:18)=-L_z/2
   probe=0
   probe(1:9,1:9)=a
   probe(10:18,10:18)=a
   probe(19:27,1:9)=b
   probe(28:36,10:18)=b
   ref=0
   do i=1,36
      l=int(sqrt(real(mod(i-1,9),rp)))
      if (l==0) cycle
      do j=1,36
         ref(i,j)=ls(mod(i-1,18)+1,mod(j-1,18)+1)*exact(merge(2,1,i>18),merge(2,1,j>18),l)
      end do
   end do
   want=matmul(conjg(transpose(probe)),matmul(ref,probe))
   if (maxval(abs(want-h))>1.e-11_rp) error stop 'SOC projection'
   if (maxval(abs(h-conjg(transpose(h))))>1.e-11_rp) error stop 'SOC Hermiticity'
   print *, 'SOC radial and projected errors',maxval(abs(xi-exact)),maxval(abs(h-want))
end program test_gasa_soc
