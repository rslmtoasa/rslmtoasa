! One independent radial problem per periodic spd site. The native driver
! owns PL, mixing, electrostatics, LMTST, PREDLS and atomic output.
submodule(self_mod) self_gasa
   use gasa_solver_mod, only: gasa_solve, project_rows, gasa_onsite
   use gasa_density_mod, only: translate_powers
   use gasa_soc_mod, only: gasa_soc_matrix, gasa_soc_spinor, gasa_spin_frame
   use gasa_soc_mod, only: gasa_local_frame, gasa_soc_local
   use magnetic_representation_mod, only: periodic_nc
   use spin_density_mod, only: sd_cartesian_from_matrix, sd_project_block, spin_density
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
contains
   ! Accept both a shared spin marker with signed PL/QL (legacy GASA)
   ! and antiparallel mom vectors with local majority-first seeds. Convert
   ! once, before the initial atomic rematch regenerates all radial data.
   module subroutine initialize_gasa_axis(this)
      class(self), intent(inout) :: this
      real(rp), parameter :: tol=1.e-8_rp
      real(rp) :: axis(3),spin(this%lattice%nrec)
      integer :: ia
      logical :: found,opposite

      if (allocated(this%gasa_spin)) deallocate(this%gasa_spin)
      if (allocated(this%gasa_axes)) deallocate(this%gasa_axes)
      if (allocated(this%gasa_rot)) deallocate(this%gasa_rot)
      allocate(this%gasa_spin(3,this%lattice%nrec),source=0.0_rp)
      allocate(this%gasa_axes(3,3,this%lattice%nrec))
      this%gasa_transverse=0
      if (this%control%is_noncollinear()) then
         if (this%control%do_comom.or.this%hamiltonian%magnetic_representation/=periodic_nc.or. &
             this%control%density_policy/=sd_relaxed_reference) error stop 'GASA needs periodic local moments without fields'
         if (.not.all(ieee_is_finite(this%mix%magbeta)).or.any(this%mix%magbeta<0).or.any(this%mix%magbeta>1)) &
            error stop 'GASA needs site magbeta in [0,1]'
         allocate(this%gasa_rot(2,2,this%lattice%nrec))
         ! In a local basis the channel order belongs to the site. There
         ! is no common quantization axis or implicit AFM spin swap.
         return
      end if
      axis=[0.0_rp,0.0_rp,1.0_rp]
      found=.false.
      opposite=.false.
      spin=0
      do ia=1,this%lattice%nrec
         if (this%symbolic_atom(ia)%force_nonmagnetic) cycle
         associate(p=>this%symbolic_atom(ia)%potential)
            spin(ia)=sum(p%ql(1,:,1)-p%ql(1,:,2))
            if (abs(spin(ia))<=tol) cycle
            if (.not.found) then
               axis=p%mom
               found=.true.
            end if
            if (.not.all(ieee_is_finite(p%mom)).or. &
                min(norm2(axis-p%mom),norm2(axis+p%mom))>tol) &
               error stop 'GASA requires collinear mom directions on polarized sites'
            if (dot_product(axis,p%mom)<0) opposite=.true.
         end associate
      end do
      call gasa_spin_frame(axis,this%gasa_frame)
      this%gasa_axes=spread(this%gasa_frame,3,this%lattice%nrec)
      if (this%control%do_comom.and.axis(3)/=1.0_rp) error stop 'GASA common moment field requires +z'
      do ia=1,this%lattice%nrec
         if (this%symbolic_atom(ia)%force_nonmagnetic) cycle
         associate(p=>this%symbolic_atom(ia)%potential)
            if (opposite.and.abs(spin(ia))>tol.and.spin(ia)*dot_product(axis,p%mom)<0) then
               p%pl=p%pl(:,2:1:-1)
               p%ql=p%ql(:,:,2:1:-1)
            end if
            ! Persist a common marker with signed channels, including sites
            ! that were unpolarized on input and may polarize during SCF.
            p%mom=this%gasa_frame(:,3)
            call p%copy_mom_to_scal()
         end associate
      end do
   end subroutine initialize_gasa_axis

   module subroutine gasa_moments(this,iteration)
      class(self), intent(inout) :: this
      integer, intent(in) :: iteration
      complex(rp), allocatable :: h(:,:,:,:),o(:,:,:,:),rho_ud(:),coherence(:,:,:)
      type(spin_density), allocatable :: sd
      real(rp), allocatable :: windows(:,:,:)
      real(rp), allocatable :: raw(:,:),higher(:,:),extra(:,:,:,:),zspin(:),ne(:),eb(:)
      real(rp) :: mu,stats(8),val,maxk,err,old(3,2,3),beta,residual
      integer :: n,m,ns,u,ia,nsite,unit4
      logical :: soc,cc,fourth,nc,physical
      character(256) :: reason
      associate(lat=>this%lattice,ham=>this%hamiltonian)
         nsite=lat%nbas
         if (this%control%calctype/='B'.or.nsite<1.or.lat%nrec/=nsite.or.lat%nbulk/=0.or.lat%ntype/=nsite.or. &
             this%control%lmax/=2.or..not.lat%pbc.or..not.(lat%b1.and.lat%b2).or. &
             lat%strux_backend/='strux_lib'.or.lat%ndisp/=0.or.this%control%nsp<1.or.this%control%nsp>4) &
            error stop 'GASA expects periodic spd Bravais sites, strux_lib, nsp=1 through 4'
         if (this%control%recur/='chebyshev'.or.this%control%cheb_kernel/='jackson'.or.this%control%cheb_lp) &
            error stop 'GASA requires Jackson Chebyshev without prediction'
         if (this%en%fix_fermi) error stop 'GASA requires a self-consistent chemical potential'
         n=lat%n1
         if (n<2.or.lat%n2/=n.or.lat%n3/=merge(n,1,lat%b3).or.lat%kk/=nsite*n*n*lat%n3) &
            error stop 'GASA needs an n x n x n bulk or n x n x 1 open-z layer'
         if (.not.lat%b3.and.this%charge%madelung_backend/='generalized') &
            error stop 'Open-z GASA requires the generalized Madelung backend'
         cc=ham%ccor_2c
         if (cc) then
            call ham%validate_ccor_inputs()
            if (.not.lat%strux_sdot_ready.or.ham%ccor_sum/='standard') error stop 'GASA requires full Sdot and standard support'
         end if
         soc=this%control%has_soc()
         nc=this%control%is_noncollinear()
         m=merge(18,9,soc.or.nc)*nsite
         ns=merge(1,2,soc.or.nc)
         if (allocated(this%gasa_h)) deallocate(this%gasa_h,this%gasa_o)
         allocate(h(m,m,n*n*lat%n3,ns),o(m,m,n*n*lat%n3,ns),raw(18*nsite,0:2),zspin(nsite),ne(nsite),eb(nsite))
         val=0
         do ia=1,nsite
            val=val+this%symbolic_atom(ia)%element%valence
            call this%symbolic_atom(ia)%build_pot()
            if (nc) call gasa_local_frame(this%mix%mag_old(ia,:),this%gasa_axes(:,:,ia),this%gasa_rot(:,:,ia))
         end do
         if (nsite==1) then
            call single_pencil(this,n,cc,soc,h,o,maxk)
         else
            call multisite_pencil(this,n,cc,soc,h,o,maxk)
         end if
         if (cc.and.maxk<1.e-12_rp) error stop 'GASA empty combined correction'
         if (nc) then
            allocate(coherence(3*nsite,0:this%gasa_density_order,0:merge(4,0,this%gasa_density_windows==4)))
            allocate(sd)
            sd=spin_density(nsite,3)
            sd%policy=this%control%density_policy
         else if (soc) then
            if (size(this%gasa_xi,1)==4) allocate(rho_ud(nsite))
         end if
         fourth=this%gasa_density_order==4
         if (fourth) then
            allocate(higher(18*nsite,3:4),extra(3,2,3,nsite))
            if (this%gasa_density_windows==4) then
               allocate(windows(18*nsite,0:4,4))
               call gasa_solve(this%gasa_solver,n,this%control%lld,val,h,o,mu,raw,stats,higher,this%gasa_cuts,windows,lat%n3, &
                               rho_ud,this%gasa_rot,coherence)
            else
               call gasa_solve(this%gasa_solver,n,this%control%lld,val,h,o,mu,raw,stats,higher,nz=lat%n3, &
                            rho_ud=rho_ud,rot=this%gasa_rot,cross=coherence)
            end if
         else
            call gasa_solve(this%gasa_solver,n,this%control%lld,val,h,o,mu,raw,stats,nz=lat%n3, &
                            rho_ud=rho_ud,rot=this%gasa_rot,cross=coherence)
         end if
         if (nc) then
            call move_alloc(h,this%gasa_h)
            call move_alloc(o,this%gasa_o)
            this%gasa_scale=[mu,stats(6:7)]
            call collect_shells(sd,raw,coherence)
            call sd%check_physicality(1.e-10_rp,physical,reason,val)
            if (.not.physical) error stop 'GASA raw density: '//trim(reason)
         end if
         call record_spin(this,iteration,raw,rho_ud,sd)
         if (nc) then
            ! Keep the measured moment in the lab. Express the new axis
            ! in the incoming spinor coordinates of *all* spectral blocks.
            call update_gasa_axes(this,iteration)
            do ia=1,nsite
               call sd%set_axis(ia,matmul(transpose(this%gasa_axes(:,:,ia)),this%mix%mag_mix(ia,:)))
               if (this%symbolic_atom(ia)%force_nonmagnetic) call unpolarize(sd,ia)
            end do
         end if
         ! Take window seeds before project_site overwrites the input QL.
         if (allocated(windows)) call mix_windows(this,iteration,mu,windows,sd,coherence)
         this%en%fermi=mu
         this%bands%qqv=val
         this%bands%eband=sum(raw(:,1))

         ! Spin-major cell traces. Project all sites before PL and the native mixer.
         do ia=1,nsite
            if (fourth) then
               call project_site(this,ia,raw,zspin(ia),ne(ia),eb(ia),sd,coherence,higher,extra(:,:,:,ia))
            else
               call project_site(this,ia,raw,zspin(ia),ne(ia),eb(ia),sd,coherence)
            end if
         end do
         call this%bands%calculate_pl(iteration=iteration)
         call this%mix%save_to('new',iteration=iteration,guard_collinear=.true.)
         if (fourth) then
            beta=this%mix%beta
            this%gasa_residual=0
            if (iteration==1) then
               open(newunit=unit4,file='gasa4.dat',status='replace',action='write')
               write(unit4,'(a)') '# it residual input(18) output(18) mixed(18)  [local centroid minus E_nu, central Q3, central Q4]'
               if (nsite>1) write(unit4,'(a)') '# final column is primitive site'
            else
               open(newunit=unit4,file='gasa4.dat',position='append',status='old',action='write')
            end if
         end if
         if (iteration==1) then
            open(newunit=u,file='gasa.dat',status='replace',action='write')
            write(u,'(a)') '# it mu mz valence band Ry_offset maxK maxResidual Hdef Odef minO metric eigResidual center half chargeError Q0(6) Q2(6) PL(6) centers(6)'
            if (nc) write(u,'(a)') '# mz = signed radial Q+ minus Q- on the mixed marker after constraints'
            if (nsite>1) write(u,'(a)') '# mz, valence, band and feedback per site. Final columns are site, electron excess, site residual'
         else
            open(newunit=u,file='gasa.dat',position='append',status='old',action='write')
         end if
         this%gasa_site_residual=0
         do ia=1,nsite
            if (fourth) then
               associate(new=>extra(:,:,:,ia),mixed=>this%gasa_extra(:,:,:,ia))
                  old=mixed
                  residual=sqrt(sum((new-old)**2))/9
                  this%gasa_residual=max(this%gasa_residual,residual)
                  mixed=(1-beta)*old+beta*new
                  if (.not.all(ieee_is_finite(mixed))) error stop 'GASA4 nonfinite feedback'
                  if (nsite==1) then
                     write(unit4,'(i6,*(1x,es25.16e3))') iteration,residual,old,new,mixed
                  else
                     write(unit4,'(i6,*(1x,es25.16e3))') iteration,residual,old,new,mixed,real(ia,rp)
                  end if
               end associate
            end if
            associate(p=>this%symbolic_atom(ia)%potential,q=>this%mix%qia_new(ia,:18),qold=>this%mix%qia_old(ia,:18))
               err=maxval(abs(q-qold))
               if (.not.all(ieee_is_finite(q)).or..not.all(ieee_is_finite(qold))) error stop 'GASA nonfinite feedback'
               residual=sqrt(sum((q-qold)**2))/9
               this%gasa_site_residual=max(this%gasa_site_residual,residual)
               if (nsite==1) then
                  write(u,'(i6,*(1x,es25.16e3))') iteration,mu,zspin(ia),ne(ia),eb(ia),p%vmad,maxk,err,stats,q,p%gravity_center(1:3,1:2)
               else
                  write(u,'(i6,*(1x,es25.16e3))') iteration,mu,zspin(ia),ne(ia),eb(ia),p%vmad,maxk,err,stats,q,p%gravity_center(1:3,1:2), &
                     real(ia,rp),ne(ia)-this%symbolic_atom(ia)%element%valence,residual
               end if
            end associate
         end do
         close(u)
         if (fourth) close(unit4)
         this%gasa_ready=.true.
      end associate
   end subroutine gasa_moments

   ! Trace the real harmonics of one shell, retaining the complex spin
   ! coherence. All three inputs use the same incoming frame and gauge.
   pure function shell_block(d,ud,ia,l) result(block)
      real(rp), intent(in) :: d(:)
      complex(rp), intent(in) :: ud(:)
      integer, intent(in) :: ia,l
      complex(rp) :: block(2,2)
      integer :: i,j,m
      i=9*(ia-1)+l*l+1
      j=i+2*l
      m=size(d)/2
      block(1,1)=sum(d(i:j))
      block(2,2)=sum(d(i+m:j+m))
      block(1,2)=ud(3*(ia-1)+l+1)
      block(2,1)=conjg(block(1,2))
   end function shell_block

   subroutine collect_shells(sd,raw,coherence)
      type(spin_density), intent(inout) :: sd
      real(rp), intent(in) :: raw(:,0:)
      complex(rp), intent(in) :: coherence(:,0:,0:)
      integer :: ia,l,k
      do ia=1,sd%nsite
         do l=0,2
            do k=0,2
               call sd%accumulate_block(ia,l+1,k+1,shell_block(raw(:,k),coherence(:,k,0),ia,l))
            end do
         end do
      end do
   end subroutine collect_shells

   ! Suppress spin feedback only after measuring the raw valence spin.
   subroutine unpolarize(sd,ia)
      type(spin_density), intent(inout) :: sd
      integer, intent(in) :: ia
      associate(b=>sd%rho(:,:,:,ia,:))
         b(1,1,:,:)=0.5_rp*(b(1,1,:,:)+b(2,2,:,:))
         b(2,2,:,:)=b(1,1,:,:)
         b(1,2,:,:)=0
         b(2,1,:,:)=0
      end associate
   end subroutine unpolarize

   subroutine record_spin(this,iteration,raw,rho_ud,sd)
      class(self), intent(inout) :: this
      integer, intent(in) :: iteration
      real(rp), intent(in) :: raw(:,0:)
      complex(rp), optional, intent(in) :: rho_ud(:)
      type(spin_density), optional, intent(in) :: sd
      complex(rp) :: block(2,2)
      real(rp) :: pop,spin(3)
      integer :: ia,i,m,u
      m=size(raw,1)/2
      if (iteration==1) then
         open(newunit=u,file='gasa_spin.dat',status='replace',action='write')
         write(u,'(a)') '# it site longitudinal Mx My Mz (muB), incoming axis, raw Lowdin valence spin before constraints'
      else
         open(newunit=u,file='gasa_spin.dat',status='old',position='append',action='write')
      end if
      do ia=1,this%lattice%nbas
         if (present(sd)) then
            call sd%site_cartesian(ia,1,pop,spin)
         else
            i=9*ia
            block=0
            block(1,1)=sum(raw(i-8:i,0))
            block(2,2)=sum(raw(m+i-8:m+i,0))
            if (present(rho_ud)) then
               block(1,2)=rho_ud(ia)
               block(2,1)=conjg(rho_ud(ia))
            end if
            call sd_cartesian_from_matrix(block,pop,spin)
         end if
         if (.not.all(ieee_is_finite(spin)).or.norm2(spin)>pop+1.e-10_rp) error stop 'GASA invalid spin density'
         this%gasa_spin(:,ia)=matmul(this%gasa_axes(:,:,ia),spin)
         if (present(sd)) then
            associate(p=>this%symbolic_atom(ia)%potential)
               p%mom0=this%gasa_spin(:,ia)
               if (this%symbolic_atom(ia)%force_nonmagnetic) p%mom0=0
               p%mtot=norm2(p%mom0)
            end associate
         end if
         write(u,'(2i6,4(1x,es25.16e3))') iteration,ia,spin(3),this%gasa_spin(:,ia)
      end do
      close(u)
   end subroutine record_spin

   ! Measure the residual on the incoming axis before using the Cartesian
   ! mixer. A signed negative longitudinal spin belongs to the down
   ! channel, so follow the nearest parallel/antiparallel axis without
   ! flipping the radial labels. A zero magbeta pins this axis only.
   subroutine update_gasa_axes(this,iteration)
      class(self), intent(inout) :: this
      integer, intent(in) :: iteration
      real(rp) :: axis(3),v(3),z,trans(this%lattice%nrec),axis_floor
      integer :: ia,u
      ! A normalized roundoff vector rotates even a spin-degenerate
      ! sphere and perturbs the finite-depth enclosure. Keep the marker
      ! below the population tolerance. Never zero the measured spin.
      axis_floor=max(1.e-12_rp,min(1.e-11_rp,0.1_rp*this%conv_thr))
      this%gasa_transverse=0
      do ia=1,this%lattice%nrec
         axis=this%gasa_axes(:,3,ia)
         v=this%symbolic_atom(ia)%potential%mom0
         z=dot_product(axis,v)
         trans(ia)=norm2(v-z*axis)
         this%mix%mag_old(ia,:)=axis
         this%mix%mag_new(ia,:)=axis
         if (this%symbolic_atom(ia)%force_nonmagnetic.or.this%mix%magbeta(ia)==0) cycle
         this%gasa_transverse=max(this%gasa_transverse,trans(ia))
         if (norm2(v)>axis_floor) this%mix%mag_new(ia,:)=merge(-1.0_rp,1.0_rp,z<0)*v/norm2(v)
      end do
      call this%mix_magnetic_state()
      if (iteration==1) then
         open(newunit=u,file='gasa_axes.dat',status='replace',action='write')
         write(u,'(a)') '# it site input_xyz next_xyz magbeta transverse_muB forced'
      else
         open(newunit=u,file='gasa_axes.dat',position='append',action='write')
      end if
      do ia=1,this%lattice%nrec
         v=this%mix%mag_mix(ia,:)
         if (.not.all(ieee_is_finite(v)).or.norm2(v)<1.e-12_rp) error stop 'GASA invalid mixed axis'
         this%mix%mag_mix(ia,:)=v/norm2(v)
         associate(atom=>this%symbolic_atom(ia))
            atom%potential%mom=this%mix%mag_mix(ia,:)
            call atom%potential%copy_mom_to_scal()
            write(u,'(2i6,8(1x,es25.16e3),1x,i1)') iteration,ia,this%mix%mag_old(ia,:),atom%potential%mom, &
               this%mix%magbeta(ia),trans(ia),merge(1,0,atom%force_nonmagnetic)
         end associate
      end do
      close(u)
   end subroutine update_gasa_axes

   ! Project uncentered T4 and window moments using the same operation
   ! as spin_density%project_radial. Keep the collinear sum unchanged.
   function shell_pair(d,ia,l,forced,sd,coherence,k,w) result(pair)
      real(rp), intent(in) :: d(:)
      integer, intent(in) :: ia,l,k,w
      logical, intent(in) :: forced
      type(spin_density), optional, intent(in) :: sd
      complex(rp), optional, intent(in) :: coherence(:,0:,0:)
      real(rp) :: pair(2)
      integer :: i,j,m
      if (present(sd).and..not.forced) then
         call sd_project_block(shell_block(d,coherence(:,k,w),ia,l),sd%axis(:,ia),pair(1),pair(2))
      else
         i=9*(ia-1)+l*l+1
         j=i+2*l
         m=size(d)/2
         pair=[sum(d(i:j)),sum(d(i+m:j+m))]
         if (forced) pair=0.5_rp*sum(pair)
      end if
   end function shell_pair

   ! Mix linear moments, never window centroids or normalized moments.
   ! Following the original rematch convention, store offsets relative
   ! to the input local E_nu and carry them with the moving radial basis.
   subroutine mix_windows(this,iteration,mu,windows,sd,coherence)
      type(spin_density), optional, intent(in) :: sd
      complex(rp), optional, intent(in) :: coherence(:,0:,0:)
      class(self), intent(inout) :: this
      integer, intent(in) :: iteration
      real(rp), intent(in) :: mu,windows(:,0:,:)
      real(rp) :: new(0:4,4,3,2),old(0:4,4,3,2),origin(3,2),q(0:4,2),beta,residual,d,pop
      integer :: u,ia,l,s,w,k,signum
      beta=this%mix%beta
      this%gasa_window_residual=0
      if (iteration==1) then
         open(newunit=u,file='gasa_windows.dat',status='replace',action='write')
         write(u,'(a)') '# it site residual cuts(3) E_nu+VMAD(6) old(120) output(120) mixed(120) [degree, window, l, spin]'
      else
         open(newunit=u,file='gasa_windows.dat',status='old',position='append',action='write')
      end if
      do ia=1,this%lattice%nbas
         associate(p=>this%symbolic_atom(ia)%potential,mixed=>this%gasa_windows(:,:,:,:,ia))
            origin=p%enu(0:2,:)+p%vmad
            old=mixed
            do l=0,2
               do w=1,4
                  do k=0,4
                     q(k,:)=shell_pair(windows(:,k,w),ia,l,this%symbolic_atom(ia)%force_nonmagnetic,sd,coherence,k,w)
                  end do
                  do s=1,2
                     new(:,w,l+1,s)=translate_powers(q(:,s),origin(l+1,s))
                  end do
               end do
               do s=1,2
                  if (.not.this%gasa_ready) then
                     ! Same symmetric two-point seed as the T4 closure.
                     ! Place each point only once, using its global energy.
                     pop=p%ql(1,l,s)
                     if (pop<1.e-5_rp.or.p%ql(3,l,s)<0) error stop 'GASA4 invalid window seed'
                     do signum=-1,1,2
                        d=signum*sqrt(p%ql(3,l,s)/pop)
                        w=1+count(this%gasa_cuts < (origin(l+1,s)-mu)+d)
                        do k=0,4
                           old(k,w,l+1,s)=old(k,w,l+1,s)+0.5_rp*pop*d**k
                        end do
                     end do
                  end if
               end do
            end do
            residual=sqrt(sum((new-old)**2))/9
            this%gasa_window_residual=max(this%gasa_window_residual,residual)
            mixed=(1-beta)*old+beta*new
            if (.not.all(ieee_is_finite(mixed))) error stop 'GASA4 nonfinite window feedback'
            write(u,'(2i6,*(1x,es25.16e3))') iteration,ia,residual,this%gasa_cuts,origin,old,new,mixed
         end associate
      end do
      close(u)
   end subroutine mix_windows

   subroutine project_site(this,ia,raw,zspin,ne,eb,sd,coherence,higher,extra)
      type(spin_density), optional, intent(in) :: sd
      complex(rp), optional, intent(in) :: coherence(:,0:,0:)
      class(self), intent(inout) :: this
      integer, intent(in) :: ia
      real(rp), intent(in) :: raw(:,0:)
      real(rp), intent(out) :: zspin,ne,eb
      real(rp), optional, intent(in) :: higher(:,3:)
      real(rp), optional, intent(out) :: extra(3,2,3)
      real(rp) :: high(3:4,2),seed(3,2),mom(0:2,2),shift,total,centre,var,c3,c4
      integer :: l,s,k
      logical :: fourth,forced

      fourth=present(higher)
      associate(atom=>this%symbolic_atom(ia),p=>this%symbolic_atom(ia)%potential)
         forced=atom%force_nonmagnetic.and.(present(sd).or.fourth.or.this%lattice%nbas>1)
         if (fourth) then
            if (.not.this%gasa_ready) then
               ! A legacy seed contains no higher moments. Use a symmetric
               ! two-point measure with its given population and variance.
               seed=p%ql(1,0:2,:)
               if (any(seed<1.e-5_rp).or.any(p%ql(3,0:2,:)<0)) error stop 'GASA4 invalid seed'
               this%gasa_extra(:,:,1,ia)=0
               this%gasa_extra(:,:,2,ia)=0
               this%gasa_extra(:,:,3,ia)=p%ql(3,0:2,:)**2/seed
            end if
         end if
         ne=0
         eb=0
         zspin=0
         shift=p%vmad
         do l=0,2
            if (.not.present(sd)) then
               do k=0,2
                  mom(k,:)=shell_pair(raw(:,k),ia,l,forced,k=k,w=0)
               end do
            end if
            if (fourth) then
               do k=3,4
                  high(k,:)=shell_pair(higher(:,k),ia,l,forced,sd,coherence,k,0)
               end do
            end if
            do s=1,2
               if (present(sd)) then
                  call sd%radial_band_moments(ia,l+1,s,total,centre,var)
                  mom(1,s)=centre*total
               else
                  total=mom(0,s)
                  if (total<1.e-12_rp) error stop 'GASA empty radial channel'
                  centre=mom(1,s)/total
                  var=mom(2,s)-centre*mom(1,s)
               end if
               if (total<1.e-12_rp) error stop 'GASA empty radial channel'
               ne=ne+total
               eb=eb+mom(1,s)
               zspin=zspin+(3-2*s)*total
               if (var< -1.e-11_rp) error stop 'GASA negative second moment'
               p%gravity_center(l+1,s)=centre-shift
               p%ql(:,l,s)=[total,0.0_rp,max(0.0_rp,var)]
               if (fourth) then
                  ! Center the global moments before shifting to the atomic zero.
                  c3=high(3,s)-centre*(3*var+centre*mom(1,s))
                  c4=high(4,s)-centre*(4*c3+centre*(6*var+centre*mom(1,s)))
                  if (c4 < -1.e-11_rp .or. var*(c4-var**2/total) < c3**2-1.e-12_rp) &
                     error stop 'GASA4 invalid central moments'
                  extra(l+1,s,:)=[centre-shift-p%enu(l,s),c3,c4]
               end if
            end do
         end do
         if (.not.present(sd)) then
            p%mom0=this%gasa_axes(:,3,ia)*zspin
            p%mtot=norm2(p%mom0)
         end if
         call p%copy_mom_to_scal()
      end associate
   end subroutine project_site

   ! Like HoH lmom, report +Tr(L D) in the real cubic basis. Take the
   ! orbital trace independently of spin and of the radial marker.
   module subroutine gasa_orbitals(this)
      class(self), intent(inout) :: this
      complex(rp), allocatable :: d(:,:)
      complex(rp) :: orb(9,9),block(2,2)
      integer :: ia,i,j,m,u
      real(rp) :: pop,spin(3),total
      m=9*this%lattice%nbas
      allocate(d(2*m,2*m))
      associate(scale=>this%gasa_scale)
         call gasa_onsite(this%gasa_solver,this%lattice%n1,this%control%lld,this%gasa_h,this%gasa_o, &
                          scale(1),scale(2),scale(3),d)
      end associate
      deallocate(this%gasa_h,this%gasa_o)
      open(newunit=u,file='gasa_orbital.dat',status='replace',action='write')
      write(u,'(a)') '# it site Lx Ly Lz (hbar), laboratory Lowdin valence, HoH sign'
      total=0
      do ia=1,this%lattice%nbas
         j=9*ia
         orb=d(j-8:j,j-8:j)+d(m+j-8:m+j,m+j-8:m+j)
         block=0
         do i=j-8,j
            block=block+d([i,i+m],[i,i+m])
         end do
         call sd_cartesian_from_matrix(block,pop,spin)
         if (norm2(spin-this%gasa_spin(:,ia))>1.e-9_rp) error stop 'GASA onsite spin mismatch'
         total=total+pop
         associate(v=>this%symbolic_atom(ia)%potential%lmom)
            v=real([sum(L_x*transpose(orb)),sum(L_y*transpose(orb)),sum(L_z*transpose(orb))],rp)
            if (.not.all(ieee_is_finite(v))) error stop 'GASA nonfinite orbital moment'
            write(u,'(2i6,3(1x,es25.16e3))') this%converged_iteration,ia,v
         end associate
         call this%symbolic_atom(ia)%potential%copy_mom_to_scal()
      end do
      close(u)
      if (abs(total-this%bands%qqv)>1.e-9_rp) error stop 'GASA onsite charge mismatch'
      call save_state_scf(this%lattice%symbolic_atoms(:))
   end subroutine gasa_orbitals

   ! In the laboratory basis the two radial channels of an orbital are
   ! f0 I + f1 n.sigma, as in the real-space HoH bond construction.
   pure function lab_factor(f,spin) result(block)
      real(rp), intent(in) :: f(2)
      complex(rp), intent(in) :: spin(2,2)
      complex(rp) :: block(2,2)
      block=0.5_rp*((f(1)+f(2))*sigma_0+(f(1)-f(2))*spin)
   end function lab_factor

   ! Spin-major laboratory H,O for both NC modes. S and Sdot are scalar
   ! in spin, including the sum over intermediate sites in three-centre K.
   subroutine lab_pencil(this,s,sd,cc,soc,vshift,h,o,maxk)
      class(self), intent(inout) :: this
      complex(rp), intent(in) :: s(:,:),sd(:,:)
      logical, intent(in) :: cc,soc
      real(rp), intent(in) :: vshift
      complex(rp), intent(out) :: h(:,:),o(:,:)
      real(rp), intent(inout) :: maxk
      complex(rp), allocatable :: w(:,:,:),d(:,:,:),e(:,:,:),q(:,:,:),p(:,:,:)
      complex(rp), allocatable :: a(:,:),b(:,:),pb(:,:),ba(:,:),epb(:,:),k2(:,:),k3(:,:)
      complex(rp) :: spin(2,2),ww(2,2),ai(2,2),bi(2,2),pi_b(2,2),ki(2,2)
      real(rp), allocatable :: unit_width(:),ccd(:,:)
      real(rp) :: vmt
      integer :: m,n,i,j,ia,ja,it,l,first,last

      m=size(s,1)
      n=2*m
      if (m/=9*size(this%gasa_rot,3).or.any(shape(s)/=[m,m]).or.any(shape(sd)/=[m,m]).or. &
          any(shape(h)/=[n,n]).or.any(shape(o)/=[n,n])) error stop 'GASA laboratory pencil dimensions'
      allocate(w(2,2,m),d(2,2,m),e(2,2,m),q(2,2,m),p(2,2,m))
      allocate(a(n,n),b(n,n),pb(n,n),ba(n,n),epb(n,n))
      associate(ham=>this%hamiltonian,lat=>this%hamiltonian%charge%lattice)
         if (lat%nbas*9/=m) error stop 'GASA inconsistent laboratory site count'
         if (cc) then
            if (.not.ham%ccor_2c.or..not.ham%ccor_strict.or.ham%ccor_vmt_mode/='surface_scalar') &
               error stop 'GASA CCOR requires strict surface_scalar data'
            if (.not.allocated(lat%alpha_dot).or..not.allocated(lat%num)) error stop 'GASA missing CCOR screening'
            if (size(lat%num)<lat%nbas.or.size(lat%alpha_dot,1)<9.or.size(lat%alpha_dot,3)<lat%nbas) &
               error stop 'GASA incomplete CCOR screening domain'
            allocate(unit_width(m),ccd(m,0:2),k2(m,m),k3(m,m))
            unit_width=1
            vmt=ham%ccor_vmt_scalar()+vshift
            if (.not.ieee_is_finite(vmt)) error stop 'GASA nonfinite CCOR reference'
         end if
         do ia=1,lat%nbas
            it=lat%iz(ia)
            first=9*(ia-1)
            associate(axis=>this%gasa_axes(:,3,ia),par=>lat%symbolic_atoms(it)%potential)
               spin=axis(1)*sigma_x+axis(2)*sigma_y+axis(3)*sigma_z
               if (cc) then
                  if (.not.allocated(par%screening_alpha).or.lat%num(ia)<1.or.lat%num(ia)>size(lat%alpha_dot,2)) &
                     error stop 'GASA missing site CCOR screening'
                  call ham%build_ccor_coefficients(ia,it,ccd(first+1:first+9,:))
               end if
               do l=0,2
                  if (any(par%ppar(l,:)<=0).or..not.all(ieee_is_finite(par%ppar(l,:)))) &
                     error stop 'GASA requires positive PPAR'
                  last=first+(l+1)**2
                  do i=first+l*l+1,last
                     w(:,:,i)=lab_factor(par%width_band(l+1,:),spin)
                     d(:,:,i)=lab_factor(par%shifted_band(l+1,:),spin)
                     e(:,:,i)=lab_factor(par%center_band(l+1,:)-par%shifted_band(l+1,:),spin)
                     q(:,:,i)=lab_factor(par%obar(l+1,:),spin)
                     p(:,:,i)=lab_factor(par%ppar(l,:)**(-2),spin)
                  end do
               end do
            end associate
         end do
         ! Reuse the scalar CCOR machinery. The endpoint widths are
         ! spin matrices, so they multiply the finished orbital kernel.
         if (cc) call ham%build_ccor_overlap(s,sd,unit_width,ccd(:,0),ccd(:,1),s,ccd(:,2),s,k2,k3)
      end associate

      h=czero
      o=czero
      do j=1,m
         ja=(j-1)/9+1
         do i=1,m
            ww=matmul(w(:,:,i),w(:,:,j))
            bi=s(i,j)*ww
            if (i==j) bi=bi+d(:,:,i)
            ai=matmul(q(:,:,i),bi)
            if (i==j) ai=ai+sigma_0
            pi_b=matmul(p(:,:,i),bi)
            b(i:i+m:m,j:j+m:m)=bi
            a(i:i+m:m,j:j+m:m)=ai
            pb(i:i+m:m,j:j+m:m)=pi_b
            ba(i:i+m:m,j:j+m:m)=bi+matmul(e(:,:,i),ai)
            epb(i:i+m:m,j:j+m:m)=matmul(e(:,:,i),pi_b)
            if (cc) then
               ki=(k2(i,j)+k3(i,j))*ww
               h(i:i+m:m,j:j+m:m)=vmt*ki
               o(i:i+m:m,j:j+m:m)=ki
               ! Retain the original channel-resolved maxK diagnostic.
               ia=(i-1)/9+1
               ki=matmul(conjg(transpose(this%gasa_rot(:,:,ia))),matmul(ki,this%gasa_rot(:,:,ja)))
               maxk=max(maxk,maxval(abs(ki)))
            end if
         end do
      end do
      ! O = A^dag A + B^dag p B + K
      ! H = A^dag (B + E A) + B^dag E p B + Vref K
      call zgemm('C','N',n,n,n,cone,a,n,a,n,cone,o,n)
      call zgemm('C','N',n,n,n,cone,b,n,pb,n,cone,o,n)
      call zgemm('C','N',n,n,n,cone,a,n,ba,n,cone,h,n)
      call zgemm('C','N',n,n,n,cone,b,n,epb,n,cone,h,n)
      if (soc) then
         ! The projected operator X^dag U_i [U_i^dag L.S U_i] U_i^dag X
         ! includes the radial xi_{s,u;t,v} between the two local channels.
         call project_rows(this%gasa_rot,a)
         call project_rows(this%gasa_rot,b)
         call gasa_soc_local(a,b,this%gasa_xi,this%gasa_axes,pb)
         h=h+this%soc_scale*pb
      end if
   end subroutine lab_pencil

   subroutine single_pencil(this,n,cc,soc,h,o,maxk)
      class(self), intent(inout) :: this
      integer, intent(in) :: n
      logical, intent(in) :: cc,soc
      complex(rp), intent(out) :: h(:,:,:,:),o(:,:,:,:)
      real(rp), intent(out) :: maxk
      real(rp) :: inv(3,3),x(3)
      integer :: s,j,k,idx(3),nbond,i1
      integer, allocatable :: cell(:,:)
      complex(rp) :: sb(9,9),sd(9,9),aa(9,9,2),hh(9,9,2),h0(9,9),o0(9,9),k2(9,9),k3(9,9)
      complex(rp) :: hs(9,9),os(9,9),so(18,18),phase
      associate(lat=>this%lattice,ham=>this%hamiltonian,atom=>this%symbolic_atom(1))
         h=0
         o=0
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
         do k=1,n*n*lat%n3
            idx=[mod(k-1,n),mod((k-1)/n,n),(k-1)/(n*n)]
            sb=0
            sd=0
            do j=1,nbond
               phase=exp(cmplx(0.0_rp,2*pi*dot_product(idx,cell(:,j))/n,rp))
               sb=sb+phase*transpose(lat%sbar(1:9,1:9,j,1))
               if (cc) sd=sd+phase*transpose(lat%sdot(1:9,1:9,j,1))
            end do
            if (this%control%is_noncollinear()) then
               call lab_pencil(this,sb,sd,cc,soc,0.0_rp,h(:,:,k,1),o(:,:,k,1),maxk)
               cycle
            end if
            do s=1,2
               call ham%build_ccor_scalar(s,sb,sd,hh(:,:,s),aa(:,:,s),h0,o0,k2,k3,hs,os,asa_only=.not.cc)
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
               if (size(this%gasa_xi,1)==2) then
                  call gasa_soc_matrix(aa(:,:,1),hh(:,:,1),this%gasa_xi(:,:,:,1),so)
               else
                  call gasa_soc_spinor(aa,hh,this%gasa_xi,so,this%gasa_frame)
               end if
               h(:,:,k,1)=h(:,:,k,1)+this%soc_scale*so
            end if
         end do
      end associate
   end subroutine single_pencil

   ! The periodic structure constants are in representative-neighbour order.
   ! Each row uses its own slots. The shared sbarvec cache holds only the
   ! most recently visited centre and cannot describe a multisite basis.
   subroutine multisite_pencil(this,n,cc,soc,h,o,maxk)
      class(self), intent(inout) :: this
      integer, intent(in) :: n
      logical, intent(in) :: cc,soc
      complex(rp), intent(out) :: h(:,:,:,:),o(:,:,:,:)
      real(rp), intent(out) :: maxk
      complex(rp), allocatable :: sb(:,:),sd(:,:),hh(:,:,:),aa(:,:,:),h0(:,:),o0(:,:),k2(:,:),k3(:,:)
      complex(rp), allocatable :: so(:,:)
      integer, allocatable :: cell(:,:,:),target(:,:)
      real(rp) :: inv(3,3),x(3),vshift,area,weight
      complex(rp) :: phase
      integer :: ia,ja,jb,j,k,s,m,i1,j1,idx(3),nsite,nchannels

      associate(lat=>this%lattice,ham=>this%hamiltonian)
         nsite=lat%nbas
         m=9*nsite
         if (lat%ntot/=nsite.or.lat%nrec/=nsite.or.lat%ntype/=nsite.or.lat%morton_sfc) &
            error stop 'GASA needs one ordered Bravais representative per primitive site'
         nchannels=2
         if (soc) nchannels=size(this%gasa_xi,1)/2
         allocate(sb(m,m),sd(m,m),hh(m,m,nchannels),aa(m,m,nchannels),h0(m,m),o0(m,m),k2(m,m),k3(m,m))
         if (soc) then
            allocate(so(2*m,2*m))
            h=0
            o=0
         end if
         allocate(cell(3,lat%nn_max,nsite),target(lat%nn_max,nsite))
         inv=inverse_3x3(lat%a)
         do ia=1,nsite
            if (lat%iu(ia)/=ia.or.lat%irec(ia)/=ia.or.lat%iz(ia)/=ia.or.lat%num(ia)/=ia) &
               error stop 'GASA needs iu, irec, izp and no in primitive site order'
            do j=1,lat%nn(ia,1)
               ja=ia
               if (j>1) ja=lat%nn(ia,j)
               if (ja<1.or.ja>lat%kk) error stop 'GASA incomplete periodic neighbour row'
               jb=lat%num(ja)
               if (jb<1.or.jb>nsite.or.lat%iz(ja)/=jb) error stop 'GASA invalid periodic site label'
               target(j,ia)=jb
               ! Cell gauge: subtract the basis offset tau_j - tau_i from
               ! the bond. Torus wraps by n primitive periods have unit phase.
               x=matmul(inv,lat%cr(:,ja)-lat%cr(:,jb))
               cell(:,j,ia)=nint(x)
               if (maxval(abs(x-cell(:,j,ia)))>1.e-7_rp) error stop 'GASA inconsistent periodic translation'
            end do
         end do

         ! ATOMSC stores VRMAX relative to the local electrostatic zero.
         ! The scalar CCOR builder uses that surface mean directly. Restore
         ! the common energy gauge with the same area weights, once for K.
         vshift=0
         if (cc) then
            area=0
            do ia=1,nsite
               weight=lat%symbolic_atoms(ia)%potential%ws_r**2
               vshift=vshift+weight*lat%symbolic_atoms(ia)%potential%vmad
               area=area+weight
            end do
            if (area<=tiny(1.0_rp)) error stop 'GASA invalid sphere areas'
            vshift=vshift/area
         end if

         maxk=0
         do k=1,n*n*lat%n3
            idx=[mod(k-1,n),mod((k-1)/n,n),(k-1)/(n*n)]
            sb=0
            sd=0
            do ia=1,nsite
               i1=9*(ia-1)+1
               do j=1,lat%nn(ia,1)
                  j1=9*(target(j,ia)-1)+1
                  phase=exp(cmplx(0.0_rp,2*pi*dot_product(idx,cell(:,j,ia))/n,rp))
                  sb(i1:i1+8,j1:j1+8)=sb(i1:i1+8,j1:j1+8)+phase*transpose(lat%sbar(1:9,1:9,j,ia))
                  if (cc) sd(i1:i1+8,j1:j1+8)=sd(i1:i1+8,j1:j1+8)+phase*transpose(lat%sdot(1:9,1:9,j,ia))
               end do
            end do
            if (this%control%is_noncollinear()) then
               call lab_pencil(this,sb,sd,cc,soc,vshift,h(:,:,k,1),o(:,:,k,1),maxk)
               cycle
            end if
            ! Contract the full symbol, retaining all intermediate sites in K3.
            if (soc) then
               ! Keep both scalar pencils and basis functions for magnetic SOC.
               ! The surface shift is relative to a common potential zero.
               do s=1,nchannels
                  i1=(s-1)*m+1
                  associate(hs=>h(i1:i1+m-1,i1:i1+m-1,k,1),os=>o(i1:i1+m-1,i1:i1+m-1,k,1))
                     call ham%build_ccor_scalar(s,sb,sd,hh(:,:,s),aa(:,:,s),h0,o0,k2,k3,hs,os,asa_only=.not.cc)
                     if (cc) hs=hs+vshift*(k2+k3)
                  end associate
                  maxk=max(maxk,maxval(abs(k2+k3)))
               end do
               if (nchannels==1) then
                  h(m+1:,m+1:,k,1)=h(:m,:m,k,1)
                  o(m+1:,m+1:,k,1)=o(:m,:m,k,1)
               end if
               call gasa_soc_spinor(aa,hh,this%gasa_xi,so,this%gasa_frame)
               h(:,:,k,1)=h(:,:,k,1)+this%soc_scale*so
            else
               do s=1,2
                  call ham%build_ccor_scalar(s,sb,sd,hh(:,:,s),aa(:,:,s),h0,o0,k2,k3,h(:,:,k,s),o(:,:,k,s),asa_only=.not.cc)
                  if (cc) h(:,:,k,s)=h(:,:,k,s)+vshift*(k2+k3)
                  maxk=max(maxk,maxval(abs(k2+k3)))
               end do
            end if
         end do
      end associate
   end subroutine multisite_pencil
end submodule
