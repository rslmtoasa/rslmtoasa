! Two inequivalent spd sites. A known spin direction in each shell fixes
! its complex coherence for every spectral filter, including partial windows.
program test_onsite
   use precision_mod, only: rp
   use gasa_solver_mod, only: gasa_solve,gasa_onsite
   use math_mod, only: init_math_operators,L_x,L_y,L_z
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   implicit none
   integer, parameter :: n=2, m=36, off=m/2, lld=32
   real(rp), parameter :: target=18.0_rp, tol=1.e-11_rp
   complex(rp), parameter :: zi=(0.0_rp,1.0_rp)
   character(7), parameter :: modes(*)=[character(7)::'rs','matched','k']
   complex(rp) :: h(m,m,n**3,1),o(m,m,n**3,1),d(m,m),ref(m,m),orb(9,9)
   complex(rp) :: pair(2),ratio(6),t2(6,0:2,0:0),t4(6,0:4,0:4),rs(6,0:4,0:4)
   real(rp) :: raw(m,0:2),mom(m,0:4,0:4),mu,st(8),cuts(3),err,lvec(3),metric,amp
   integer :: i,j,k,s,l,lo,hi,p,w,mode

   call init_math_operators()
   h=0
   o=0
   do s=1,6
      l=mod(s-1,3)
      lo=9*((s-1)/3)+l*l+1
      hi=lo+2*l
      ! n_z=0.6 and n_x-i*n_y=0.8*exp(-i phi).
      ratio(s)=(0.8_rp/1.2_rp)*exp(-zi*0.71_rp*s)
      do k=1,n**3
         metric=1+0.06_rp*cos(real(k*s,rp))
         amp=metric*(0.05_rp*s+0.014_rp*cos(real(k,rp)))
         do i=lo,hi
            j=i+off
            o(i,i,k,1)=metric
            o(j,j,k,1)=metric
            h(i,i,k,1)=-0.6_rp*amp
            h(j,j,k,1)= 0.6_rp*amp
            h(i,j,k,1)=-1.2_rp*amp*ratio(s)
            h(j,i,k,1)=conjg(h(i,j,k,1))
         end do
         ! -0.5 Lz on site 1 puts both spin states of px+i py below mu.
         if (s==2) then
            do i=2,2+off,off
               h(i,i+1,k,1)=zi*0.5_rp*metric
               h(i+1,i,k,1)=conjg(h(i,i+1,k,1))
            end do
         end if
      end do
   end do
   err=0
   do mode=1,3
      call gasa_solve(modes(mode),n,lld,target,h,o,mu,raw,st,rho_ud=pair,cross=t2)
      call gasa_onsite(modes(mode),n,lld,h,o,mu,st(6),st(7),d)
      err=max(err,abs(sum(raw(:,0))-target),maxval(abs(d-conjg(transpose(d)))))
      do i=1,m
         err=max(err,abs(d(i,i)-raw(i,0)))
      end do
      do i=1,2
         lo=9*i-8
         hi=9*i
         orb=d(lo:hi,lo:hi)+d(lo+off:hi+off,lo+off:hi+off)
         lvec=real([sum(L_x*transpose(orb)),sum(L_y*transpose(orb)),sum(L_z*transpose(orb))],rp)
         err=max(err,abs(pair(i)-sum([(d(j,j+off),j=lo,hi)])),maxval(abs(lvec(1:2))))
         if (i==1.and.lvec(3)<1.9_rp) error stop 'px+i py orbital sign'
         if (i==2.or.mode==3) err=max(err,abs(lvec(3)-merge(2,0,i==1)))
      end do
      if (mode==3) exit
      cuts=[-0.34_rp,-0.22_rp,-0.13_rp]
      call gasa_solve(modes(mode),n,lld,target,h,o,mu,mom(:,:2,0),st,mom(:,3:,0), &
                      cuts,mom(:,:,1:4),cross=t4)
      err=max(err,maxval(abs(t4(:,:2,0)-t2(:,:,0))),maxval(abs(mom(:,:2,0)-raw)), &
              maxval(abs(sum(t4(:,:,1:4),dim=3)-t4(:,:,0))))
      do s=1,6
         l=mod(s-1,3)
         lo=9*((s-1)/3)+l*l+1
         hi=lo+2*l
         err=max(err,abs(sum([(d(j,j+off),j=lo,hi)])-t4(s,0,0)))
         do w=0,4
            do p=0,4
               err=max(err,abs(t4(s,p,w)-ratio(s)*sum(mom(lo:hi,p,w)-mom(lo+off:hi+off,p,w))))
            end do
         end do
      end do
      if (mode==1) then
         ref=d
         rs=t4
      else
         err=max(err,maxval(abs(d-ref)),maxval(abs(t4-rs)))
      end if
   end do
   write(*,'(a,es12.4)') 'Onsite matrix and shell coherence, maximum error ',err
   if (.not.ieee_is_finite(err).or.err>tol) error stop 'onsite regression'
end program test_onsite
