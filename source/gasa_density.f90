! Normalized scalar-relativistic radial density through fourth order in E-E_nu.
module gasa_density_mod
   use precision_mod, only: rp
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   implicit none
   private
   public :: gasa_density4, gasa_window_density, translate_powers
   real(rp), parameter :: c=274.074_rp ! Rydberg units, as in NEWRHO
contains
   ! V is the regular part of the potential. Interpolate in the native mesh
   ! coordinate, excluding its special origin value. For the first interval
   ! extrapolate the six innermost positive-radius samples towards the origin.
   pure subroutine sample(v,lo,x,f)
      real(rp), intent(in) :: v(:,:),x
      integer, intent(in) :: lo
      real(rp), intent(out) :: f(2)
      real(rp), parameter :: den(0:5)=[-120,24,-12,12,-24,120]
      real(rp) :: d(0:5),w(0:5),p
      integer :: i
      do i=0,5
         d(i)=x-(lo+i)
      end do
      p=1
      do i=0,5
         w(i)=p/den(i)
         p=p*d(i)
      end do
      p=1
      do i=5,0,-1
         w(i)=w(i)*p
         p=p*d(i)
      end do
      do i=1,2
         f(i)=dot_product(w,v(lo:lo+5,i))
      end do
   end subroutine sample

   ! Integrate the regular solution in log(r) with r**nu factored out.
   ! Every row is a Taylor coefficient, so factorials are already included.
   ! h(delta) = h + delta*r/c and q(delta) = u(delta)/h(delta).
   pure subroutine derivative(ang,nu,cr,eta,p,y,dy)
      real(rp), intent(in) :: ang,nu,cr,eta,p,y(0:4,2)
      real(rp), intent(out) :: dy(0:4,2)
      real(rp) :: h,hinv,q,u,w
      integer :: j
      h=cr+eta
      hinv=1.0_rp/h
      q=0
      u=0
      w=0
      do j=0,4
         q=(y(j,1)-p*q)*hinv
         dy(j,1)=(1-nu)*y(j,1)+h*y(j,2)+p*w
         dy(j,2)=ang*q-eta*y(j,1)-p*u-(1+nu)*y(j,2)
         u=y(j,1)
         w=y(j,2)
      end do
   end subroutine derivative

   ! Regular origin of an empty sphere. G ~ r**(l+1), F ~ r**l.
   ! Factor out r**(l+1) from G and r**l from F. With M=c+(E-V)/c
   ! this removes both the Coulomb initializer and the angular 1/r term.
   pure subroutine regular_step(ang,nu,r,eta,y,dy)
      real(rp), intent(in) :: ang,nu,r,eta,y(0:4,2)
      real(rp), intent(out) :: dy(0:4,2)
      real(rp) :: mass,q,u,w
      integer :: j
      mass=c+eta/r
      q=0
      u=0
      w=0
      do j=0,4
         q=(y(j,1)-q/c)/mass
         dy(j,1)=(1-nu)*y(j,1)+mass*y(j,2)+w/c
         dy(j,2)=ang*q-r*(eta*y(j,1)+r*u/c)-nu*y(j,2)
         u=y(j,1)
         w=y(j,2)
      end do
   end subroutine regular_step

   ! Return 4*pi*r**2 times the occupied valence density for each shell.
   ! Energies and V use a common local zero. mom(j,l+1,s) is the occupied
   ! moment of (E_local - enu(l+1,s))**j, including its sign for odd j.
   subroutine gasa_density4(z,a,b,r,v,enu,mom,rho)
      real(rp), intent(in) :: z,a,b,r(:),v(size(r),2),enu(3,2),mom(0:4,3,2)
      real(rp), intent(out) :: rho(size(r),3,2)
      real(rp), parameter :: max_step=0.045_rp
      real(rp), allocatable :: radius(:),pot(:,:),coef(:,:),dr(:)
      integer :: i,j,k,l,s,m,nr,lo,nstep,stop(size(r))
      real(rp) :: dt(size(r)),left,h0,ang,nu,cr(3),eta(3),p(3),step,h,q(0:4),d,norm(0:4)
      real(rp) :: small(0:4),y(0:4,2),k1(0:4,2),k2(0:4,2),k3(0:4,2),k4(0:4,2)
      nr=size(r)
      if (nr<7 .or. mod(nr,2)==0 .or. a<=0 .or. b<=0 .or. .not.ieee_is_finite(z) .or. z<0 .or. 2*z>=c) &
         error stop 'GASA fourth order: invalid mesh or nuclear charge'
      if (.not.all(ieee_is_finite(r)) .or. r(1)/=0 .or. any(r(2:)<=r(:nr-1))) &
         error stop 'GASA fourth order: invalid radial knots'
      if (.not.all(ieee_is_finite(v(2:,:))) .or. .not.all(ieee_is_finite(enu)) .or. &
          .not.all(ieee_is_finite(mom))) error stop 'GASA fourth order: nonfinite input'

      ! Two RK4 steps per elementary log interval. Share radii and potential
      ! samples across shells. Every native knot is retained exactly.
      allocate(dr(nr),coef(nr,0:4))
      left=r(2)/2**18
      stop(1)=0
      dr(1)=a*b/3
      do m=2,nr
         step=log(r(m)/left)
         nstep=2*ceiling(step/max_step)
         stop(m)=stop(m-1)+nstep
         dt(m)=step/nstep
         left=r(m)
         dr(m)=merge(4,2,mod(m,2)==0)*a*(r(m)+b)/3
      end do
      dr(nr)=a*(r(nr)+b)/3
      allocate(radius(0:2*stop(nr)),pot(2,0:2*stop(nr)))
      left=r(2)/2**18
      do m=2,nr
         lo=max(2,min(nr-5,m-3))
         do i=2*stop(m-1),2*stop(m)-1
            if (i>0 .and. i==2*stop(m-1)) cycle
            radius(i)=left*exp(0.5_rp*dt(m)*(i-2*stop(m-1)))
            call sample(v,lo,1+log(1+radius(i)/b)/a,pot(:,i))
         end do
         radius(2*stop(m))=r(m)
         pot(:,2*stop(m))=v(m,:)
         left=r(m)
      end do
      h0=2*z/c
      do s=1,2
         do l=1,3
            ang=l*(l-1)
            nu=sqrt(1+ang-h0**2)
            y=0
            y(0,1)=1
            if (z==0) then
               nu=real(l,rp)
               h=c+(enu(l,s)-pot(s,0))/c
               if (h<=0) error stop 'GASA nonpositive initial mass'
               y(0,2)=(l-1)/h
               do j=1,4
                  y(j,2)=-y(j-1,2)/(c*h)
               end do
            else
               y(0,2)=(nu-1)/h0
            end if
            coef(1,:)=0
            do m=2,nr
               step=dt(m)
               do i=2*stop(m-1),2*stop(m)-2,2
                  cr=c*radius(i:i+2)
                  p=radius(i:i+2)/c
                  eta=h0+(enu(l,s)-pot(s,i:i+2))*p
                  if (any(cr+eta<=0)) error stop 'GASA fourth order: nonpositive scalar mass'
                  if (z==0) then
                     call regular_step(ang,nu,radius(i),eta(1),y,k1)
                     call regular_step(ang,nu,radius(i+1),eta(2),y+0.5_rp*step*k1,k2)
                     call regular_step(ang,nu,radius(i+1),eta(2),y+0.5_rp*step*k2,k3)
                     call regular_step(ang,nu,radius(i+2),eta(3),y+step*k3,k4)
                  else
                     call derivative(ang,nu,cr(1),eta(1),p(1),y,k1)
                     call derivative(ang,nu,cr(2),eta(2),p(2),y+0.5_rp*step*k1,k2)
                     call derivative(ang,nu,cr(2),eta(2),p(2),y+0.5_rp*step*k2,k3)
                     call derivative(ang,nu,cr(3),eta(3),p(3),y+step*k3,k4)
                  end if
                  y=y+(step/6)*(k1+2*(k2+k3)+k4)
               end do
               ! Include both components and the full energy-dependent
               ! scalar-relativistic metric in each density coefficient.
               h=cr(3)+eta(3)
               q(0)=y(0,1)/h
               do j=1,4
                  q(j)=(y(j,1)-p(3)*q(j-1))/h
               end do
               small=y(:,2)
               if (z==0) small=small/r(m)
               d=r(m)**(2*nu)
               do j=0,4
                  coef(m,j)=0
                  do k=0,j
                     coef(m,j)=coef(m,j)+y(k,1)*y(j-k,1)+small(k)*small(j-k)+ang*q(k)*q(j-k)
                  end do
                  coef(m,j)=d*coef(m,j)
               end do
            end do

            ! Divide the density series by its norm series before contraction.
            do j=0,4
               norm(j)=dot_product(dr,coef(:,j))
            end do
            if (.not.all(ieee_is_finite(norm)) .or. norm(0)<=0) error stop 'GASA fourth order: invalid norm'
            rho(:,l,s)=0
            do j=0,4
               do k=1,j
                  coef(:,j)=coef(:,j)-norm(k)*coef(:,j-k)
               end do
               coef(:,j)=coef(:,j)/norm(0)
               rho(:,l,s)=rho(:,l,s)+mom(j,l,s)*coef(:,j)
            end do
            if (.not.all(ieee_is_finite(rho(:,l,s))) .or. &
                abs(dot_product(dr,rho(:,l,s))-mom(0,l,s))>1.e-10_rp) &
               error stop 'GASA fourth order: radial charge mismatch'
         end do
      end do
   end subroutine gasa_density4
   ! Translate moments of x to moments of x-d. No normalization here.
   pure function translate_powers(q,d) result(t)
      real(rp), intent(in) :: q(0:4),d
      real(rp) :: t(0:4)
      t(0)=q(0)
      t(1)=q(1)-d*q(0)
      t(2)=q(2)-d*(2*q(1)-d*q(0))
      t(3)=q(3)-d*(3*q(2)-d*(3*q(1)-d*q(0)))
      t(4)=q(4)-d*(4*q(3)-d*(6*q(2)-d*(4*q(1)-d*q(0))))
   end function

   ! Recenter the mixed measure locally in each window. A numerically
   ! empty component is merged before division, conserving all five powers.
   subroutine gasa_window_density(z,a,b,r,v,enu,mixed,pop,rho)
      real(rp), intent(in) :: z,a,b,r(:),v(size(r),2),enu(3,2),mixed(0:4,4,3,2),pop(3,2)
      real(rp), intent(out) :: rho(size(r),3,2)
      real(rp) :: pieces(size(r),3,2),powers(0:4,4,3,2),centers(3,2),q(0:4,3,2),d,u(0:4)
      integer :: s,l,w,j
      if (.not.all(ieee_is_finite(mixed)).or.minval(mixed(0,:,:,:)) < -1.e-11_rp) &
         error stop 'GASA invalid mixed window weights'
      if (maxval(abs(sum(mixed(0,:,:,:),dim=1)-pop))>1.e-10_rp) error stop 'GASA window charge mismatch'
      powers=mixed
      do s=1,2
         do l=1,3
            j=maxloc(powers(0,:,l,s),dim=1)
            do w=1,4
               if (w==j.or.powers(0,w,l,s)>1.e-12_rp) cycle
               powers(:,j,l,s)=powers(:,j,l,s)+powers(:,w,l,s)
               powers(:,w,l,s)=0
            end do
         end do
      end do
      rho=0
      do w=1,4
         q=0
         centers=enu
         do s=1,2
            do l=1,3
               u=powers(:,w,l,s)
               if (u(0)==0) cycle
               d=u(1)/u(0)
               centers(l,s)=enu(l,s)+d
               q(:,l,s)=translate_powers(u,d)
               if (q(2,l,s)< -1.e-11_rp.or.q(4,l,s)< -1.e-11_rp.or. &
                   q(2,l,s)*(q(4,l,s)-q(2,l,s)**2/u(0))<q(3,l,s)**2-1.e-12_rp) &
                  error stop 'GASA invalid mixed window moments'
            end do
         end do
         if (all(q(0,:,:)==0)) cycle
         call gasa_density4(z,a,b,r,v,centers,q,pieces)
         rho=rho+pieces
      end do
   end subroutine gasa_window_density
end module gasa_density_mod
