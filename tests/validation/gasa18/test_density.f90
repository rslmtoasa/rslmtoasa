! Exact Coulomb 1s density, invariance under a shift of the energy zero,
! and the fifth-order Taylor remainder at a displaced spectral line.
program test_density
   use precision_mod, only: rp
   use gasa_density_mod, only: gasa_density4
   implicit none
   integer, parameter :: n=401
   real(rp), parameter :: z=2.0_rp,a=0.02_rp,b=0.0005_rp,c=274.074_rp
   real(rp) :: r(n),dr(n),v(n,2),e(3,2),mom(0:4,3,2),mono(0:4,3,2)
   real(rp) :: y(n,3,2),ref(n,3,2),exact(n),nu,err(3,2,2),delta(3,2)
   integer :: i,j,l,s
   do i=1,n
      r(i)=b*(exp(a*(i-1))-1)
      dr(i)=merge(4,2,mod(i,2)==0)*a*(r(i)+b)/3
   end do
   dr([1,n])=0.5_rp*dr([1,n])
   nu=sqrt(1-(2*z/c)**2)
   v(:,1)=0
   v(:,2)=0.13_rp*r**2
   e(:,1)=[0.5_rp*c**2*(nu-1),-0.4_rp,-0.2_rp]
   e(:,2)=[-2.2_rp,0.1_rp,0.3_rp]
   mono=0
   mono(0,:,:)=1
   call gasa_density4(z,a,b,r,v,e,mono,y)
   exact=r**(2*nu)*exp(-2*z*r)
   exact=exact/dot_product(dr,exact)
   if (dot_product(dr,abs(y(:,1,1)-exact))>1.e-8_rp) error stop 'Coulomb density'

   do i=1,2
      ! Each population sits at a single energy offset from its expansion
      ! energy. Recompute at that energy to measure the Taylor remainder.
      delta(:,1)=0.2_rp/2**(i-1)
      delta(:,2)=-delta(:,1)
      do j=0,4
         mom(j,:,:)=delta**j
      end do
      call gasa_density4(z,a,b,r,v,e,mom,y)
      call gasa_density4(z,a,b,r,v,e+delta,mono,ref)
      do s=1,2
         do l=1,3
            if (abs(dot_product(dr,y(:,l,s))-1)>1.e-12_rp) error stop 'Shell normalization'
            err(l,s,i)=dot_product(dr,abs(y(:,l,s)-ref(:,l,s)))
         end do
      end do
   end do
   if (any(err(:,:,2)<=0) .or. any(err(:,:,1)<28*err(:,:,2)) .or. any(err(:,:,1)>36*err(:,:,2))) &
      error stop 'Taylor remainder'
   call gasa_density4(z,a,b,r,v+0.75_rp,e+0.75_rp,mom,ref)
   if (maxval(abs(y-ref))>1.e-11_rp) error stop 'Density energy shift'
   print *, 'Fourth-order density, Taylor errors and gauge residual',sum(err(:,:,1)),sum(err(:,:,2)),maxval(abs(y-ref))
end program test_density
