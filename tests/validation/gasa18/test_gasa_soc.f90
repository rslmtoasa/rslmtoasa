! Manufactured spd tests of the equal-channel and magnetic SOC projections.
program test_gasa_soc
   use precision_mod, only: rp
   use radial_ground_state_mod, only: radial_ground_state
   use math_mod, only: L_x,L_y,L_z,init_math_operators
   use gasa_soc_mod, only: gasa_soc_radial,gasa_soc_matrix,gasa_soc_multisite,gasa_soc_spinor,gasa_spin_frame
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
   call check_multisite()
   call check_frame()
   call check_magnetic()
   call check_local()
contains
   ! Use the laboratory L.sigma operator and explicitly rotate the entire
   ! spinor basis. Different axes and nonzero spin-flip columns test terms
   ! that disappear for a single rotation of the complete crystal.
   subroutine check_local()
      use gasa_soc_mod, only: gasa_local_frame, gasa_spin_links, gasa_soc_local
      use math_mod, only: sigma_x, sigma_y, sigma_z
      real(rp) :: frame(3,3,2),axes(3,2),x(4,4,2,2),err
      complex(rp) :: unitary(2,2,2),rot(36,36),s(18,18),d(18,18),ss(36,36),dd(36,36)
      complex(rp) :: lab(36,36),coupled(36,36),projected(36,36),local(36,36),expected(36,36),pauli(2,2)
      integer :: ia,k,h1,h2,q,f,g,it
      axes(:,1)=[2.0_rp,-3.0_rp,6.0_rp]/7
      axes(:,2)=[0.0_rp,0.0_rp,-1.0_rp]
      rot=0
      lab=0
      do ia=1,2
         call gasa_local_frame(axes(:,ia),frame(:,:,ia),unitary(:,:,ia))
         pauli=axes(1,ia)*sigma_x+axes(2,ia)*sigma_y+axes(3,ia)*sigma_z
         if (maxval(abs(matmul(pauli,unitary(:,:,ia))-matmul(unitary(:,:,ia),sigma_z)))>1.e-13_rp) &
            error stop 'Incorrect local spin eigensystem'
         do k=9*ia-8,9*ia
            rot(k:k+18:18,k:k+18:18)=unitary(:,:,ia)
         end do
         do f=1,2
            h1=9*(ia-1)+18*(f-1)
            do g=1,2
               h2=9*(ia-1)+18*(g-1)
               lab(h1+1:h1+9,h2+1:h2+9)=ls(9*f-8:9*f,9*g-8:9*g)
            end do
         end do
         ! Spin-independent radial limit, different at each site.
         do f=1,4
            do g=1,4
               x(f,g,:,ia)=ia*xi(1+mod(f-1,2),1+mod(g-1,2),:)
            end do
         end do
      end do
      do k=1,18
         do q=1,18
            s(q,k)=cmplx(k+q,q-k,rp)/53
            d(q,k)=cmplx(q*k,q-k,rp)/371
         end do
      end do
      call gasa_spin_links(unitary,s,d,ss,dd)
      coupled=0
      coupled(:18,:18)=s
      coupled(19:,19:)=s
      err=maxval(abs(ss-matmul(conjg(transpose(rot)),matmul(coupled,rot))))
      coupled(:18,:18)=d
      coupled(19:,19:)=d
      err=max(err,maxval(abs(dd-matmul(conjg(transpose(rot)),matmul(coupled,rot)))))
      ! Add a genuinely mixed spin block to the wave coefficients.
      ss(3,31)=cmplx(0.3_rp,-0.2_rp,rp)
      dd(26,6)=cmplx(0.7_rp,0.4_rp,rp)
      call gasa_soc_local(ss,dd,x,frame,projected)
      expected=0
      do f=1,2
         do g=1,2
            local=lab
            do k=1,36
               ia=1+mod((k-1)/9,2)
               it=int(sqrt(real(mod(k-1,9),rp)))
               if (it>0) local(k,:)=lab(k,:)*ia*xi(f,g,it)
            end do
            coupled=matmul(rot,merge(ss,dd,g==1))
            local=matmul(local,coupled)
            coupled=matmul(rot,merge(ss,dd,f==1))
            expected=expected+matmul(conjg(transpose(coupled)),local)
         end do
      end do
      err=max(err,maxval(abs(expected-projected)))
      if (.not.(err<1.e-12_rp)) error stop 'Local spin links or SOC projection'
      print *, 'Local spin links and laboratory SOC error',err
   end subroutine check_local

   subroutine check_frame()
      ! Independent spin-1/2 eigenvectors for n = (12,16,15)/25.
      ! Equal radial channels allow rotating the original projected H.
      real(rp) :: frame(3,3)
      complex(rp) :: aa(9,9,1),bb(9,9,1),x(18,18),rot(18,18),expected(18,18)
      integer :: k
      aa(:,:,1)=a
      bb(:,:,1)=b
      call gasa_spin_frame([12.0_rp,16.0_rp,15.0_rp],frame)
      call gasa_soc_spinor(aa,bb,reshape(xi,[2,2,2,1]),x,frame)
      rot=0
      do k=1,9
         rot(k,k)=2
         rot(k,k+9)=1
         rot(k+9,k)=(0.6_rp,0.8_rp)
         rot(k+9,k+9)=-2*rot(k+9,k)
      end do
      rot=rot/sqrt(5.0_rp)
      expected=matmul(conjg(transpose(rot)),matmul(h,rot))
      if (.not.(maxval(abs(x-expected))<1.e-12_rp)) error stop 'SOC tilted spin frame'
      call gasa_spin_frame([0.0_rp,0.0_rp,-1.0_rp],frame)
      call gasa_soc_spinor(aa,bb,reshape(xi,[2,2,2,1]),x,frame)
      if (maxval(abs(x-cshift(cshift(h,9,dim=1),9,dim=2)))>1.e-12_rp) error stop 'SOC south pole'
      print *, 'SOC tilted frame and pole passed'
   end subroutine check_frame

   subroutine check_magnetic()
      real(rp) :: x(4,4,2,1),potential(n,2),split,err,weight,rad,logr,deriv,mass
      complex(rp) :: aa(9,9,2),bb(9,9,2),so(18,18),direct(18,18),wave(18,18)
      integer :: ir,il,s,k,j1,j2

      aa(:,:,1)=a
      aa(:,:,2)=a
      bb(:,:,1)=b
      bb(:,:,2)=b
      call gasa_soc_radial(rg,v,z,x(:,:,:,1))
      call gasa_soc_spinor(aa,bb,x,so)
      if (.not.(maxval(abs(so-h))<1.e-11_rp)) error stop 'SOC equal-spin limit'

      ! Split both potential and energy about the original spin mean.
      ! Choose a different radial basis and different coefficients for down.
      potential=v
      do ir=2,n
         split=0.1_rp*(1+rg%r(ir))
         potential(ir,:)=v(ir,:)+[split,-split]
      end do
      do il=2,3
         rg%sr_enu(il,:)=rg%sr_enu(il,:)+[-0.07_rp,0.07_rp]
         rg%pauli_large(:,il,2)=rg%pauli_large(:,il,1)+0.3_rp*rg%sr_large_dot(:,il,1)
         rg%sr_large_dot(:,il,2)=rg%sr_large_dot(:,il,1)-0.2_rp*rg%pauli_large(:,il,1)
      end do
      aa(:,:,2)=transpose(a)+zi*b/5
      bb(:,:,2)=conjg(b)-a/3
      call gasa_soc_radial(rg,potential,z,x(:,:,:,1))
      if (maxval(abs(x(1,4,:,1)-x(2,3,:,1)))<1.e-7_rp) error stop 'SOC mixed test is degenerate'
      call gasa_soc_spinor(aa,bb,x,so)
      ! Form the complete spinor wave at each radius before integrating.
      direct=0
      do ir=2,n
         rad=rg%r(ir)
         logr=log(rad)
         deriv=2*z/rad**2+(1+logr+0.6_rp*logr**2)/rad
         weight=merge(4.0_rp,2.0_rp,mod(ir,2)==0)
         if (ir==n) weight=1
         weight=weight*rg%a*(rad+rg%b)*2*deriv/(3*c2*rad)
         wave=0
         do il=1,2
            mass=1+(merge(0.1_rp,-0.4_rp,il==1)-v(ir,1))/c2
            j1=il**2+1
            j2=(il+1)**2
            do s=1,2
               k=9*(s-1)
               wave(k+j1:k+j2,k+1:k+9)=(rg%pauli_large(ir,il+1,s)*aa(j1:j2,:,s)+ &
                                         rg%sr_large_dot(ir,il+1,s)*bb(j1:j2,:,s))/mass
            end do
         end do
         direct=direct+weight*matmul(conjg(transpose(wave)),matmul(ls,wave))
      end do
      err=maxval(abs(so-direct))
      if (.not.(err<1.e-11_rp)) error stop 'SOC magnetic spinor projection'
      if (maxval(abs(so(10:,10:)+so(:9,:9)))<1.e-7_rp) error stop 'SOC copied diagonal block'
      if (.not.(maxval(abs(so-conjg(transpose(so))))<1.e-11_rp)) error stop 'SOC magnetic Hermiticity'
      print *, 'SOC magnetic projected error',err
   end subroutine check_magnetic

   subroutine check_multisite()
      complex(rp) :: aa(18,18),bb(18,18),one(18,18),so(36,36),expected(36,36),swapped(36,36)
      complex(rp) :: coeff(36,36),q(36,36)
      real(rp) :: x(2,2,2,2),err
      integer :: site,first,last,s,row,col,perm(18),spin_perm(36),k

      x(:,:,:,1)=xi
      x(:,:,1,2)=3*xi(:,:,1)
      x(:,:,2,2)=xi(:,:,2)/2
      call gasa_soc_multisite(a,b,x(:,:,:,1:1),one)
      if (.not.(maxval(abs(h-one))<1.e-11_rp)) error stop 'SOC one-site reduction'
      aa(:9,:9)=a
      aa(10:,10:)=transpose(a)
      aa(:9,10:)=zi*b/2
      aa(10:,:9)=-zi*b/3
      bb(:9,:9)=b
      bb(10:,10:)=transpose(b)
      bb(:9,10:)=zi*a/3
      bb(10:,:9)=conjg(transpose(bb(:9,10:)))
      call gasa_soc_multisite(aa,bb,x,so)

      ! Project each full 36-component radial-spin operator independently.
      expected=0
      do site=1,2
         first=9*(site-1)+1
         last=first+8
         coeff=0
         do s=0,1
            row=9*s+1
            col=18*s+1
            coeff(row:row+8,col:col+17)=aa(first:last,:)
            coeff(row+18:row+26,col:col+17)=bb(first:last,:)
         end do
         q=ref
         if (site==2) then
            do row=1,36,9
               q(row+1:row+3,:)=3*ref(row+1:row+3,:)
               q(row+4:row+8,:)=ref(row+4:row+8,:)/2
            end do
         end if
         expected=expected+matmul(conjg(transpose(coeff)),matmul(q,coeff))
      end do
      err=maxval(abs(so-expected))
      if (.not.(err<1.e-11_rp)) error stop 'SOC two-site projection'

      perm=[(k,k=10,18),(k,k=1,9)]
      spin_perm=[perm,perm+18]
      call gasa_soc_multisite(aa(perm,perm),bb(perm,perm),x(:,:,:,2:1:-1),swapped)
      if (.not.(maxval(abs(swapped-so(spin_perm,spin_perm)))<1.e-11_rp)) error stop 'SOC site permutation'
      print *, 'SOC two-site projected error',err
   end subroutine check_multisite
end program test_gasa_soc
