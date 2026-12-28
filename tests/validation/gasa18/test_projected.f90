! Exact radial projections for dispersive pencils with noncommuting metric and energy matrices.
program test_projected
   use precision_mod, only: rp
   use gasa_solver_mod, only: gasa_solve
   implicit none
   complex(rp) :: rot(2,2,1)
   character(20) :: arg
   call get_command_argument(1,arg)
   rot(:,:,1)=reshape([(0.8_rp,0.0_rp),(0.0_rp,0.6_rp),(0.0_rp,0.6_rp),(0.8_rp,0.0_rp)],[2,2])
   call trial(9,2,3,2)
   call trial(18,1,1,40,rot)
contains
   subroutine trial(m,ns,nz,lld,frame)
      integer,intent(in) :: m,ns,nz,lld
      complex(rp),optional,intent(in) :: frame(:,:,:)
      integer,parameter :: n=3
      real(rp),parameter :: target=8.0_rp,shift=0.25_rp,t=-0.65_rp
      complex(rp),parameter :: u=(-0.38_rp,0.11_rp),v=(1.1_rp,-0.27_rp)
      complex(rp) :: h(m,m,n*n*nz,ns),o(m,m,n*n*nz,ns),a(m,m,n*n*nz,ns),b(m,m,n*n*nz,ns)
      complex(rp) :: q(m,m),f(m,m),phase
      real(rp) :: raw(18,0:2),ref(18,0:2),xyz(18,3),want(18,3),grid(18,3),mu,ef,stats(8),err
      integer :: i,k,s
      do s=1,ns
         do k=1,n*n*nz
            phase=exp(cmplx(0.0_rp,2*acos(-1.0_rp)*mod(k-1,n)/n,rp))
            q=0
            f=0
            do i=1,m
               q(i,i)=1.2_rp+0.1_rp*cos(real(i*k,rp))
               f(i,i)=0.04_rp*(i-4*s)+0.15_rp*real(phase,rp)
            end do
            do i=2,m
               q(i-1,i)=0.08_rp*phase
               q(i,i-1)=conjg(q(i-1,i))
               f(i-1,i)=0.11_rp*conjg(phase)
               f(i,i-1)=conjg(f(i-1,i))
            end do
            if (present(frame)) then
               f(3,12)=(0.07_rp,0.14_rp)
               f(12,3)=conjg(f(3,12))
            end if
            ! Q is positive by strict diagonal dominance. The orthogonalized operator is F.
            o(:,:,k,s)=matmul(q,q)
            h(:,:,k,s)=matmul(q,matmul(f,q))
            a(:,:,k,s)=q
            b(:,:,k,s)=u*q+v*matmul(f,q)
         end do
      end do
      select case(arg)
      case('missing_xyz')
         call gasa_solve('rs',n,lld,target,h,o,mu,raw,stats,wave_a=a,wave_b=b)
      case('missing_a')
         call gasa_solve('rs',n,lld,target,h,o,mu,raw,stats,wave_b=b,xyz=xyz)
      case('missing_b')
         call gasa_solve('rs',n,lld,target,h,o,mu,raw,stats,wave_a=a,xyz=xyz)
      case('missing_maps')
         call gasa_solve('rs',n,lld,target,h,o,mu,raw,stats,xyz_fft=.true.)
      case('bad_wave')
         call gasa_solve('rs',n,lld,target,h,o,mu,raw,stats,wave_a=a,wave_b=b(:m-1,:,:,:),xyz=xyz)
      case('bad_xyz')
         call gasa_solve('rs',n,lld,target,h,o,mu,raw,stats,wave_a=a,wave_b=b,xyz=xyz(:,:2))
      case('bad_mode')
         call gasa_solve('matched',n,lld,target,h,o,mu,raw,stats,wave_a=a,wave_b=b,xyz=xyz)
      end select
      if (arg/='') error stop 'expected projection rejection'

      ! With A=Q and B=(u+vF)Q, the three diagonals follow from the matched energy moments.
      call gasa_solve('matched',n,lld,target,h,o,ef,ref,stats,nz=nz,rot=frame)
      want(:,1)=ref(:,0)
      want(:,2)=real(u,rp)*ref(:,0)+real(v,rp)*ref(:,1)
      want(:,3)=abs(u)**2*ref(:,0)+2*real(conjg(u)*v,rp)*ref(:,1)+abs(v)**2*ref(:,2)
      call gasa_solve('rs',n,lld,target,h,o,mu,raw,stats,nz=nz,rot=frame,wave_a=a,wave_b=b,xyz=xyz)
      err=max(abs(mu-ef),maxval(abs(raw-ref)),maxval(abs(xyz-want)))
      if (.not.(err<1.e-11_rp)) error stop 'GASA projected moments vs matched'

      ! Mix the nonorthogonal seeds while shifting the energy zero. Filling must be unchanged.
      a=a+t*b
      want(:,1)=want(:,1)+2*t*want(:,2)+t*t*want(:,3)
      want(:,2)=want(:,2)+t*want(:,3)
      call gasa_solve('rs',n,lld,target,h+shift*o,o,mu,raw,stats,nz=nz,rot=frame,wave_a=a,wave_b=b,xyz=xyz)
      err=max(err,abs(mu-ef-shift),maxval(abs(raw(:,0)-ref(:,0))),maxval(abs(xyz-want)))
      if (.not.(err<1.e-11_rp)) error stop 'GASA mixed radial seeds or energy gauge'
      call gasa_solve('rs',n,lld,target,h+shift*o,o,mu,raw,stats,nz=nz,rot=frame, &
                      wave_a=a,wave_b=b,xyz=grid,xyz_fft=.true.)
      err=max(err,maxval(abs(grid-xyz)),maxval(abs(grid-want)))
      if (.not.(err<1.e-11_rp)) error stop 'GASA spatial vs sector radial seeds'
      print *, 'projected block size, spins, maximum discrepancy',m,ns,err
   end subroutine
end program
