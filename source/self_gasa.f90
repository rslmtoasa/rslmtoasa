! One-site, three-dimensional Bravais benchmark. The existing SCF driver
! still owns PL, mixing, electrostatics, LMTST, PREDLS and restart output.
submodule(self_mod) self_gasa
   use gasa_solver_mod, only: gasa_solve
   use gasa_soc_mod, only: gasa_soc_matrix, gasa_soc_radial
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
contains
   module subroutine gasa_moments(this,iteration)
      class(self), intent(inout) :: this
      integer, intent(in) :: iteration
      complex(rp), allocatable :: h(:,:,:,:),o(:,:,:,:)
      complex(rp) :: sb(9,9),sd(9,9),aa(9,9),hh(9,9),h0(9,9),o0(9,9),k2(9,9),k3(9,9)
      complex(rp) :: hs(9,9),os(9,9),so(18,18),phase
      real(rp) :: xi(2,2,2),raw(18,0:2),mu,stats(8),val,zspin,shift,total,centre,var
      real(rp) :: inv(3,3),x(3),mom(0:2),maxk,err
      integer :: n,m,ns,k,u,l,j,s,i1,i2,idx(3),nbond
      integer, allocatable :: cell(:,:)
      logical :: soc,cc
      logical :: fourth
      real(rp) :: higher(18,3:4),extra(3,2,3),c3,c4,seed(3,2),old(3,2,3),beta
      associate(lat=>this%lattice,ham=>this%hamiltonian,atom=>this%symbolic_atom(1),p=>this%symbolic_atom(1)%potential)
         if (this%control%calctype/='B'.or.lat%nbas/=1.or.lat%nrec/=1.or.lat%nbulk/=0.or.lat%ntype/=1.or. &
             this%control%lmax/=2.or..not.lat%pbc.or..not.(lat%b1.and.lat%b2.and.lat%b3).or. &
             lat%strux_backend/='strux_lib'.or.lat%ndisp/=0.or.this%control%nsp<1.or.this%control%nsp>2) &
            error stop 'GASA expects one periodic spd Bravais site, strux_lib, nsp=1 or nonmagnetic nsp=2'
         if (this%control%recur/='chebyshev'.or.this%control%cheb_kernel/='jackson'.or.this%control%cheb_lp) &
            error stop 'GASA requires Jackson Chebyshev without prediction'
         if (this%en%fix_fermi) error stop 'GASA requires a self-consistent chemical potential'
         n=lat%n1
         if (n<2.or.lat%n2/=n.or.lat%n3/=n.or.lat%kk/=n**3) error stop 'GASA needs an n x n x n torus'
         cc=ham%ccor_2c
         if (cc) then
            call ham%validate_ccor_inputs()
            if (.not.lat%strux_sdot_ready.or.ham%ccor_sum/='standard') error stop 'GASA requires full Sdot and standard support'
         end if
         soc=this%control%has_soc()
         if (soc) then
            if (.not.this%force_nonmagnetic(1)) error stop 'GASA SOC requires force_nonmagnetic for this prototype'
            call gasa_soc_radial(atom%radial_ground_state,this%vzt,real(atom%element%atomic_number,rp),xi)
         end if
         m=merge(18,9,soc)
         ns=18/m
         allocate(h(m,m,n**3,ns),o(m,m,n**3,ns))
         h=0
         o=0
         call atom%build_pot()
         nbond=lat%nn(1,1)
         allocate(cell(3,nbond))
         inv=inverse_3x3(lat%a)/lat%alat
         if (.not.allocated(lat%sbarvec)) error stop 'GASA missing STRUX vectors'
         do j=1,nbond
            x=matmul(inv,lat%sbarvec(:,j))
            cell(:,j)=nint(x)
            if (maxval(abs(x-cell(:,j)))>1.e-7_rp) then
               write(*,*) 'GASA invalid translation ',j,x,lat%sbarvec(:,j)
               error stop 'GASA inconsistent periodic translation'
            end if
         end do
         maxk=0
         do k=1,n**3
            idx=[mod(k-1,n),mod((k-1)/n,n),(k-1)/(n*n)]
            sb=0
            sd=0
            do j=1,nbond
               phase=exp(cmplx(0.0_rp,2*pi*dot_product(idx,cell(:,j))/n,rp))
               sb=sb+phase*transpose(lat%sbar(1:9,1:9,j,1))
               if (cc) sd=sd+phase*transpose(lat%sdot(1:9,1:9,j,1))
            end do
            do s=1,2
               call ham%build_ccor_scalar(s,sb,sd,hh,aa,h0,o0,k2,k3,hs,os,asa_only=.not.cc)
               maxk=max(maxk,maxval(abs(k2+k3)))
               if (soc) then
                  i1=(s-1)*9+1
                  h(i1:i1+8,i1:i1+8,k,1)=hs
                  o(i1:i1+8,i1:i1+8,k,1)=os
               else
                  h(:,:,k,s)=hs
                  o(:,:,k,s)=os
               end if
            end do
            if (soc) then
               call gasa_soc_matrix(aa,hh,xi,so)
               h(:,:,k,1)=h(:,:,k,1)+this%soc_scale*so
            end if
         end do
         if (cc.and.maxk<1.e-12_rp) error stop 'GASA empty combined correction'
         val=atom%element%valence
         fourth=this%gasa_density_order==4
         if (fourth) then
            call gasa_solve(this%gasa_solver,n,this%control%lld,val,h,o,mu,raw,stats,higher)
            if (atom%force_nonmagnetic) then
               raw(:9,:)=0.5_rp*(raw(:9,:)+raw(10:,:))
               raw(10:,:)=raw(:9,:)
               higher(:9,:)=0.5_rp*(higher(:9,:)+higher(10:,:))
               higher(10:,:)=higher(:9,:)
            end if
            if (.not.this%gasa_ready) then
               ! A legacy seed contains no higher moments. Use a symmetric
               ! two-point measure with its given population and variance.
               seed=p%ql(1,0:2,:)
               if (any(seed<1.e-5_rp).or.any(p%ql(3,0:2,:)<0)) error stop 'GASA4 invalid seed'
               this%gasa_extra(:,:,1)=0
               this%gasa_extra(:,:,2)=0
               this%gasa_extra(:,:,3)=p%ql(3,0:2,:)**2/seed
            end if
         else
            call gasa_solve(this%gasa_solver,n,this%control%lld,val,h,o,mu,raw,stats)
         end if
         this%en%fermi=mu
         this%bands%qqv=val
         this%bands%eband=sum(raw(:,1))
         ! Native ASA spectral closure. Keep the site energy zero out of
         ! the centered variance and subtract VMAD just once in the PL input.
         shift=p%vmad
         do s=1,2
            do l=0,2
               i1=(s-1)*9+l*l+1
               i2=(s-1)*9+(l+1)**2
               mom=sum(raw(i1:i2,:),dim=1)
               total=mom(0)
               if (total<1.e-12_rp) error stop 'GASA empty radial channel'
               centre=mom(1)/total
               var=mom(2)-centre*mom(1)
               if (var< -1.e-11_rp) error stop 'GASA negative second moment'
               p%gravity_center(l+1,s)=centre-shift
               p%ql(:,l,s)=[total,0.0_rp,max(0.0_rp,var)]
               if (fourth) then
                  ! Center the global moments before shifting to the atomic zero.
                  c3=sum(higher(i1:i2,3))-centre*(3*var+centre*mom(1))
                  c4=sum(higher(i1:i2,4))-centre*(4*c3+centre*(6*var+centre*mom(1)))
                  if (c4 < -1.e-11_rp .or. var*(c4-var**2/total) < c3**2-1.e-12_rp) &
                     error stop 'GASA4 invalid central moments'
                  extra(l+1,s,:)=[centre-shift-p%enu(l,s),c3,c4]
               end if
            end do
         end do
         zspin=sum(raw(:9,0))-sum(raw(10:,0))
         p%mom0=[0.0_rp,0.0_rp,zspin]
         p%mtot=abs(zspin)
         call p%copy_mom_to_scal()
         call this%bands%calculate_pl(iteration=iteration)
         call this%mix%save_to('new',iteration=iteration,guard_collinear=this%control%nsp==1)
         if (fourth) then
            ! Mix the centroid offset and the centered shape separately, exactly
            ! as the native linear mixer handles Q0, central Q2 and PL.
            beta=this%mix%beta
            old=this%gasa_extra
            this%gasa_residual=sqrt(sum((extra-old)**2))/9
            this%gasa_extra=(1-beta)*old+beta*extra
            if (.not.all(ieee_is_finite(this%gasa_extra))) error stop 'GASA4 nonfinite feedback'
            this%gasa_ready=.true.
            if (iteration==1) then
               open(newunit=u,file='gasa4.dat',status='replace',action='write')
               write(u,'(a)') '# it residual input(18) output(18) mixed(18)  [local centroid minus E_nu, central Q3, central Q4]'
            else
               open(newunit=u,file='gasa4.dat',position='append',status='old',action='write')
            end if
            write(u,'(i6,*(1x,es25.16e3))') iteration,this%gasa_residual,old,extra,this%gasa_extra
            close(u)
         end if
         err=maxval(abs(this%mix%qia_new(1,:18)-this%mix%qia_old(1,:18)))
         if (.not.all(ieee_is_finite(this%mix%qia_new(1,:18)))) error stop 'GASA nonfinite feedback'
         if (.not.ieee_is_finite(err)) error stop 'GASA bad feedback'
         if (iteration==1) then
            open(newunit=u,file='gasa.dat',status='replace',action='write')
            write(u,'(a)') '# it mu mz valence band Ry_offset maxK maxResidual Hdef Odef minO metric eigResidual center half chargeError Q0(6) Q2(6) PL(6) centers(6)'
         else
            open(newunit=u,file='gasa.dat',position='append',status='old',action='write')
         end if
         write(u,'(i6,*(1x,es25.16e3))') iteration,mu,zspin,sum(raw(:,0)),sum(raw(:,1)),shift,maxk,err,stats, &
            this%mix%qia_new(1,:18),p%gravity_center(1:3,1:2)
         close(u)
      end associate
   end subroutine
end submodule
