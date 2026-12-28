! One independent radial problem per periodic spd site. The native driver
! owns PL, mixing, electrostatics, LMTST, PREDLS and atomic output.
submodule(self_mod) self_gasa
   use gasa_solver_mod, only: gasa_solve
   use gasa_density_mod, only: translate_powers
   use gasa_soc_mod, only: gasa_soc_matrix, gasa_soc_spinor, gasa_spin_frame
   use gasa_soc_mod, only: gasa_local_frame, gasa_spin_links, gasa_soc_local
   use magnetic_representation_mod, only: periodic_nc
   use spin_density_mod, only: sd_cartesian_from_matrix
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
      complex(rp), allocatable :: h(:,:,:,:),o(:,:,:,:),rho_ud(:)
      real(rp), allocatable :: windows(:,:,:)
      real(rp), allocatable :: raw(:,:),higher(:,:),extra(:,:,:,:),zspin(:),ne(:),eb(:)
      real(rp) :: mu,stats(8),val,maxk,err,old(3,2,3),beta,residual
      integer :: n,m,ns,u,ia,nsite,unit4
      logical :: soc,cc,fourth,nc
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
            allocate(rho_ud(nsite))
         else if (soc) then
            if (size(this%gasa_xi,1)==4) allocate(rho_ud(nsite))
         end if
         fourth=this%gasa_density_order==4
         if (fourth) then
            allocate(higher(18*nsite,3:4),extra(3,2,3,nsite))
            if (this%gasa_density_windows==4) then
               allocate(windows(18*nsite,0:4,4))
               call gasa_solve(this%gasa_solver,n,this%control%lld,val,h,o,mu,raw,stats,higher,this%gasa_cuts,windows,lat%n3,rho_ud)
               call mix_windows(this,iteration,mu,windows)
            else
               call gasa_solve(this%gasa_solver,n,this%control%lld,val,h,o,mu,raw,stats,higher,nz=lat%n3,rho_ud=rho_ud)
            end if
         else
            call gasa_solve(this%gasa_solver,n,this%control%lld,val,h,o,mu,raw,stats,nz=lat%n3,rho_ud=rho_ud)
         end if
         call record_spin(this,iteration,raw,rho_ud)
         this%en%fermi=mu
         this%bands%qqv=val
         this%bands%eband=sum(raw(:,1))

         ! Spin-major cell traces. Project all sites before PL and the native mixer.
         do ia=1,nsite
            if (fourth) then
               call project_site(this,ia,raw,zspin(ia),ne(ia),eb(ia),higher,extra(:,:,:,ia))
            else
               call project_site(this,ia,raw,zspin(ia),ne(ia),eb(ia))
            end if
         end do
         if (nc) call update_gasa_axes(this,iteration)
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

   ! Use the same Pauli
   ! convention as the other spin-density paths, including the sign of y.
   subroutine record_spin(this,iteration,raw,rho_ud)
      class(self), intent(inout) :: this
      integer, intent(in) :: iteration
      real(rp), intent(in) :: raw(:,0:)
      complex(rp), optional, intent(in) :: rho_ud(:)
      complex(rp) :: block(2,2)
      real(rp) :: pop,spin(3)
      integer :: ia,i,m,u
      m=size(raw,1)/2
      if (iteration==1) then
         open(newunit=u,file='gasa_spin.dat',status='replace',action='write')
         write(u,'(a)') '# it site longitudinal Mx My Mz (muB), raw Lowdin valence spin before constraints'
      else
         open(newunit=u,file='gasa_spin.dat',status='old',position='append',action='write')
      end if
      do ia=1,this%lattice%nbas
         i=9*ia
         block=0
         block(1,1)=sum(raw(i-8:i,0))
         block(2,2)=sum(raw(m+i-8:m+i,0))
         if (present(rho_ud)) then
            block(1,2)=rho_ud(ia)
            block(2,1)=conjg(rho_ud(ia))
         end if
         call sd_cartesian_from_matrix(block,pop,spin)
         if (.not.all(ieee_is_finite(spin)).or.norm2(spin)>pop+1.e-10_rp) error stop 'GASA invalid spin density'
         this%gasa_spin(:,ia)=matmul(this%gasa_axes(:,:,ia),spin)
         write(u,'(2i6,4(1x,es25.16e3))') iteration,ia,spin(3),this%gasa_spin(:,ia)
      end do
      close(u)
   end subroutine record_spin

   ! The radial measures are diagonal projections on the incoming axis.
   ! Rotate the site for the next rematch, using the existing Cartesian
   ! mixer. A signed negative longitudinal spin belongs to the down
   ! channel, so follow the nearest parallel/antiparallel axis without
   ! flipping the radial labels. A zero magbeta pins this axis only.
   subroutine update_gasa_axes(this,iteration)
      class(self), intent(inout) :: this
      integer, intent(in) :: iteration
      real(rp) :: axis(3),v(3),z,trans(this%lattice%nrec)
      integer :: ia,u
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
         if (norm2(v)>1.e-12_rp) this%mix%mag_new(ia,:)=sign(1.0_rp,z)*v/norm2(v)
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

   ! Mix linear moments, never window centroids or normalized moments.
   ! Following the original rematch convention, store offsets relative
   ! to the input local E_nu and carry them with the moving radial basis.
   subroutine mix_windows(this,iteration,mu,windows)
      class(self), intent(inout) :: this
      integer, intent(in) :: iteration
      real(rp), intent(in) :: mu,windows(:,0:,:)
      real(rp) :: new(0:4,4,3,2),old(0:4,4,3,2),origin(3,2),q(0:4),beta,residual,d,pop
      integer :: u,ia,l,s,w,i,j,m,k,signum
      m=9*this%lattice%nbas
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
            do s=1,2
               do l=0,2
                  i=9*(ia-1)+l*l+1
                  j=i+2*l
                  do w=1,4
                     if (this%symbolic_atom(ia)%force_nonmagnetic) then
                        q=0.5_rp*(sum(windows(i:j,:,w),dim=1)+sum(windows(m+i:m+j,:,w),dim=1))
                     else
                        q=sum(windows(i+(s-1)*m:j+(s-1)*m,:,w),dim=1)
                     end if
                     new(:,w,l+1,s)=translate_powers(q,origin(l+1,s))
                  end do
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

   subroutine project_site(this,ia,raw,zspin,ne,eb,higher,extra)
      class(self), intent(inout) :: this
      integer, intent(in) :: ia
      real(rp), intent(in) :: raw(:,0:)
      real(rp), intent(out) :: zspin,ne,eb
      real(rp), optional, intent(in) :: higher(:,3:)
      real(rp), optional, intent(out) :: extra(3,2,3)
      real(rp) :: local(18,0:2),high(18,3:4),seed(3,2),mom(0:2),shift,total,centre,var,c3,c4
      integer :: l,s,i1,i2,j
      logical :: fourth

      fourth=present(higher)
      associate(atom=>this%symbolic_atom(ia),p=>this%symbolic_atom(ia)%potential)
         do s=1,2
            i1=9*(s-1)+1
            j=9*(ia-1+(s-1)*this%lattice%nbas)+1
            local(i1:i1+8,:)=raw(j:j+8,:)
            if (fourth) high(i1:i1+8,:)=higher(j:j+8,:)
         end do
         ! For a constrained site hybridizing with a magnetic neighbour,
         ! combine spin measures before computing the central moments.
         if (atom%force_nonmagnetic.and.(fourth.or.this%lattice%nbas>1)) then
            local(:9,:)=0.5_rp*(local(:9,:)+local(10:,:))
            local(10:,:)=local(:9,:)
            if (fourth) then
               high(:9,:)=0.5_rp*(high(:9,:)+high(10:,:))
               high(10:,:)=high(:9,:)
            end if
         end if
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
         ne=sum(local(:,0))
         eb=sum(local(:,1))
         ! Native ASA spectral closure. Keep the site energy zero out of
         ! the centered variance and subtract VMAD just once in the PL input.
         shift=p%vmad
         do s=1,2
            do l=0,2
               i1=(s-1)*9+l*l+1
               i2=(s-1)*9+(l+1)**2
               mom=sum(local(i1:i2,:),dim=1)
               total=mom(0)
               if (total<1.e-12_rp) error stop 'GASA empty radial channel'
               centre=mom(1)/total
               var=mom(2)-centre*mom(1)
               if (var< -1.e-11_rp) error stop 'GASA negative second moment'
               p%gravity_center(l+1,s)=centre-shift
               p%ql(:,l,s)=[total,0.0_rp,max(0.0_rp,var)]
               if (fourth) then
                  ! Center the global moments before shifting to the atomic zero.
                  c3=sum(high(i1:i2,3))-centre*(3*var+centre*mom(1))
                  c4=sum(high(i1:i2,4))-centre*(4*c3+centre*(6*var+centre*mom(1)))
                  if (c4 < -1.e-11_rp .or. var*(c4-var**2/total) < c3**2-1.e-12_rp) &
                     error stop 'GASA4 invalid central moments'
                  extra(l+1,s,:)=[centre-shift-p%enu(l,s),c3,c4]
               end if
            end do
         end do
         zspin=sum(local(:9,0))-sum(local(10:,0))
         p%mom0=this%gasa_axes(:,3,ia)*zspin
         if (this%control%is_noncollinear().and..not.atom%force_nonmagnetic) p%mom0=this%gasa_spin(:,ia)
         p%mtot=norm2(p%mom0)
         call p%copy_mom_to_scal()
      end associate
   end subroutine project_site

   ! Assemble one coupled H,O pencil in site-local spin bases. Spin-major
   ! ordering lets the existing Lowdin solver and all moment paths project
   ! directly onto the incoming local radial channels, even without SOC.
   subroutine local_pencil(this,s,sd,cc,soc,vshift,h,o,maxk)
      class(self), intent(inout) :: this
      complex(rp), intent(in) :: s(:,:),sd(:,:)
      logical, intent(in) :: cc,soc
      real(rp), intent(in) :: vshift
      complex(rp), intent(out) :: h(:,:),o(:,:)
      real(rp), intent(inout) :: maxk
      complex(rp), allocatable :: ss(:,:),ds(:,:),b(:,:),a(:,:),h0(:,:),o0(:,:),k2(:,:),k3(:,:)
      integer :: m
      m=2*size(s,1)
      allocate(ss(m,m),ds(m,m),b(m,m),a(m,m),h0(m,m),o0(m,m),k2(m,m),k3(m,m))
      call gasa_spin_links(this%gasa_rot,s,sd,ss,ds)
      call this%hamiltonian%build_ccor_scalar(0,ss,ds,b,a,h0,o0,k2,k3,h,o,asa_only=.not.cc)
      if (cc) then
         maxk=max(maxk,maxval(abs(k2+k3)))
         h=h+vshift*(k2+k3)
      end if
      if (soc) then
         call gasa_soc_local(a,b,this%gasa_xi,this%gasa_axes,h0)
         h=h+this%soc_scale*h0
      end if
   end subroutine local_pencil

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
               call local_pencil(this,sb,sd,cc,soc,0.0_rp,h(:,:,k,1),o(:,:,k,1),maxk)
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
               call local_pencil(this,sb,sd,cc,soc,vshift,h(:,:,k,1),o(:,:,k,1),maxk)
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
