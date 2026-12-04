!------------------------------------------------------------------------------
! RS-LMTO-ASA
!
! SUBMODULE: Self BdG helpers
!
!> Coupled Kohn-Sham-BdG self-consistency inside `self%run` (`use_bdg = .true.`).
!> Runs a warm-started inner BdG solve at fixed normal-state Hamiltonian H^(n),
!> extracts normal-channel ASA band moments (q0, cg - vmad, q2) and spin moments
!> from the converged BdG eigensystem, and feeds them into `self%mix` and the
!> radial LMTO-ASA potential solver (`run_scf` / `atomsc`).
!------------------------------------------------------------------------------

submodule(self_mod) self_bdg
   use bdg_mod, only: bdg, bdg_reciprocal_source, bdg_iterate, bdg_solve_mu, &
                      bdg_compute_scf_moments, bdg_grand_potential, bdg_find_tc, &
                      bdg_converged, bdg_report_convergence
   use bdg_chebyshev_mod, only: bdg_rs_to_cubic_blocks, bdg_rs_cheb_iterate
   implicit none

contains

   subroutine build_rs_cubic_blocks(this, ee_c, hall_c)
      class(self), intent(in) :: this
      complex(rp), allocatable, intent(out) :: ee_c(:, :, :, :), hall_c(:, :, :, :)
      complex(rp), allocatable :: hall_empty(:, :, :, :), lsham_empty(:, :, :)
      logical :: has_lsham

      has_lsham = this%control%has_soc() .and. allocated(this%hamiltonian%lsham)
      allocate (hall_empty(size(this%hamiltonian%ee, 1), size(this%hamiltonian%ee, 2), 1, 0))
      allocate (lsham_empty(size(this%hamiltonian%ee, 1), size(this%hamiltonian%ee, 2), this%lattice%ntype))
      lsham_empty = (0.0_rp, 0.0_rp)
      if (this%lattice%nmax > 0 .and. allocated(this%hamiltonian%hall)) then
         if (has_lsham) then
            call bdg_rs_to_cubic_blocks(this%hamiltonian%ee, this%hamiltonian%hall, this%hamiltonian%lsham, &
                                        this%lattice%iz, this%lattice%nmax, .true., ee_c, hall_c)
         else
            call bdg_rs_to_cubic_blocks(this%hamiltonian%ee, this%hamiltonian%hall, lsham_empty, &
                                        this%lattice%iz, this%lattice%nmax, .false., ee_c, hall_c)
         end if
      else
         if (has_lsham) then
            call bdg_rs_to_cubic_blocks(this%hamiltonian%ee, hall_empty, this%hamiltonian%lsham, &
                                        this%lattice%iz, 0, .true., ee_c, hall_c)
         else
            call bdg_rs_to_cubic_blocks(this%hamiltonian%ee, hall_empty, lsham_empty, &
                                        this%lattice%iz, 0, .false., ee_c, hall_c)
         end if
      end if
   end subroutine build_rs_cubic_blocks

   subroutine read_or_seed_bdg_delta(bdg_in, type_of, nrec, delta)
      type(bdg), intent(in) :: bdg_in
      integer, intent(in) :: type_of(:), nrec
      complex(rp), intent(out) :: delta(:, :)
      integer :: i, L, funit, ios, site, orb
      real(rp) :: re_im(4)
      character(len=512) :: line

      delta = (0.0_rp, 0.0_rp)
      if (len_trim(bdg_in%delta_file) > 0) then
         if (rank == 0) then
            open (newunit=funit, file=trim(bdg_in%delta_file), action='read', status='old', iostat=ios)
            if (ios /= 0) call g_logger%fatal('bdg-scf: cannot open delta_file '//trim(bdg_in%delta_file), __FILE__, __LINE__)
            read (funit, '(a)', iostat=ios) line
            do i = 1, nrec
               do L = 1, norb
                  read (funit, *, iostat=ios) site, orb, re_im
                  if (ios /= 0 .or. site /= i .or. orb /= L) call g_logger%fatal( &
                     'bdg-scf: delta_file needs nrec x norb rows (site, orbital, Re, Im, Re, Im)', __FILE__, __LINE__)
                  delta(L, i) = cmplx(re_im(1), re_im(2), rp)
               end do
            end do
            do
               read (funit, '(a)', iostat=ios) line
               if (ios /= 0) exit
               if (len_trim(line) > 0) call g_logger%fatal('bdg-scf: delta_file has more than nrec x norb rows', &
                                                           __FILE__, __LINE__)
            end do
            close (funit)
         end if
#ifdef USE_MPI
         if (numprocs > 1) call MPI_BCAST(delta, size(delta), MPI_DOUBLE_COMPLEX, 0, MPI_COMM_WORLD, ierr)
#endif
      else
         do i = 1, nrec
            do L = 1, norb
               if (any(bdg_in%kmat(L, :, type_of(i)) /= 0.0_rp)) delta(L, i) = cmplx(bdg_in%delta_seed, 0.0_rp, rp)
            end do
         end do
      end if
   end subroutine read_or_seed_bdg_delta

   subroutine initialize_bdg_scf(this)
      class(self), intent(inout) :: this
      integer, allocatable :: rs_type_of(:)
      integer :: i

      if (this%hamiltonian%hubbard_u_general_check .or. this%hamiltonian%hubbard_u_sc_check .or. &
          this%hamiltonian%hubbard_v_check) then
         call g_logger%fatal('bdg-scf: use_bdg = .true. cannot yet be combined with Hubbard U/V.', __FILE__, __LINE__)
      end if
      if (this%control%calctype /= 'B') then
         call g_logger%fatal("bdg-scf: use_bdg = .true. currently supports bulk (calctype = 'B') only.", __FILE__, __LINE__)
      end if
      if (this%control%nsp >= 3) then
         call g_logger%fatal('bdg-scf: use_bdg = .true. currently supports collinear nsp = 1 or 2 (with SOC).', &
                             __FILE__, __LINE__)
      end if

      if (.not. allocated(this%reciprocal_scf_cache)) then
         allocate (this%reciprocal_scf_cache)
         this%reciprocal_scf_cache = reciprocal(this%hamiltonian)
      end if
      if (this%hamiltonian%imported_effective) call g_logger%fatal( &
         'bdg-scf: an imported effective Hamiltonian is not supported.', __FILE__, __LINE__)
      if (trim(this%reciprocal_scf_cache%dos_method) == 'blochl') call g_logger%fatal( &
         "bdg-scf: dos_method = 'blochl' (T = 0) is not supported; use Fermi-Dirac smearing (dos_method = 'gaussian').", &
         __FILE__, __LINE__)

      allocate (this%bdg_scf_input)
      this%bdg_scf_input = bdg(this%reciprocal_scf_cache)
      this%reciprocal_scf_cache%fermi_level = this%en%fermi

      allocate (this%bdg_delta(norb, this%lattice%nrec), this%bdg_chi(norb, this%lattice%nrec))
      this%bdg_chi = (0.0_rp, 0.0_rp)
      this%bdg_outer_converged = .false.

      if (this%bdg_scf_input%solver == 'chebyshev') then
         if (this%hamiltonian%hoh) call g_logger%fatal( &
            'bdg-scf: solver = "chebyshev" does not support higher-order (hoh) Hamiltonians.', __FILE__, __LINE__)
         allocate (rs_type_of(this%lattice%nrec))
         do i = 1, this%lattice%nrec
            rs_type_of(i) = this%lattice%iz(this%lattice%irec(i))
         end do
         call read_or_seed_bdg_delta(this%bdg_scf_input, rs_type_of, this%lattice%nrec, this%bdg_delta)
         if (rank == 0) call g_logger%info('bdg-scf: initialized coupled real-space Chebyshev Kohn-Sham-BdG SCF (kk='// &
                                           int2str(this%lattice%kk)//', nrec='//int2str(this%lattice%nrec)//')', &
                                           __FILE__, __LINE__)
      else
         if (this%reciprocal_scf_cache%reciprocal_mode /= 'ham_only') call g_logger%fatal( &
            "bdg-scf: reciprocal_mode must be 'ham_only' (generalized S(k) is not supported).", __FILE__, __LINE__)
         if (this%reciprocal_scf_cache%has_nonzero_q_gbt()) call g_logger%fatal( &
            'bdg-scf: a GBT spiral (nonzero q) is not supported.', __FILE__, __LINE__)
         if (any(abs(this%reciprocal_scf_cache%k_offset) > 1.0e-12_rp)) call g_logger%fatal( &
            'bdg-scf: k_offset must be zero (mesh must be closed under k -> -k).', __FILE__, __LINE__)

         this%reciprocal_scf_cache%use_symmetry_reduction = .false.
         call this%reciprocal_scf_cache%generate_mp_mesh()

         allocate (this%bdg_scf_src)
         call this%bdg_scf_src%init(this%reciprocal_scf_cache)
         if (this%bdg_scf_input%fs_refine > 1) then
            call this%bdg_scf_src%refine_fermi_surface(this%en%fermi, this%bdg_scf_input%fs_refine, this%bdg_scf_input%fs_window)
         end if

         call read_or_seed_bdg_delta(this%bdg_scf_input, this%bdg_scf_src%type_of, this%lattice%nrec, this%bdg_delta)
         if (rank == 0) call g_logger%info('bdg-scf: initialized coupled k-space Kohn-Sham-BdG SCF ('// &
                                           int2str(this%reciprocal_scf_cache%nk_mesh(1))//' x '// &
                                           int2str(this%reciprocal_scf_cache%nk_mesh(2))//' x '// &
                                           int2str(this%reciprocal_scf_cache%nk_mesh(3))//' full-BZ mesh)', __FILE__, __LINE__)
      end if
   end subroutine initialize_bdg_scf

   !> @brief One outer BdG-SCF density/moment step inside `self%run_dos`.
   module subroutine run_bdg_dos(this, iteration)
      class(self), intent(inout) :: this
      integer, intent(in) :: iteration
      real(rp), allocatable :: q0_bdg(:, :, :), cg_bdg(:, :, :), q2_bdg(:, :, :), spin_mom(:, :)
      complex(rp), allocatable :: delta_prev(:, :), ee_c(:, :, :, :), hall_c(:, :, :, :)
      integer, allocatable :: rs_type_of(:)
      real(rp) :: kT, n_val, mu_curr, nel(2), dmax_inner, dmax_outer, dnorm_outer, eband, q_up, q_dn, mz, mtot
      real(rp) :: n_normal_rs, scale_use, dos_e_dummy(1), dos_dummy(1, this%lattice%ntype)
      integer :: ia, l, lmax_site, plusbulk, spin_check, niter_inner
      logical :: inner_conv, use_gpu_k

      if (.not. allocated(this%bdg_scf_input)) call initialize_bdg_scf(this)

      kT = this%reciprocal_scf_cache%temperature*kB_Ry_per_K
      n_val = real(sum(this%lattice%symbolic_atoms(1:this%lattice%nbulk_bulk)%element%valence), rp)
      mu_curr = this%en%fermi

      allocate (delta_prev(norb, this%lattice%nrec))
      delta_prev = this%bdg_delta
      allocate (q0_bdg(this%lattice%nrec, lmax_basis + 1, 2), &
                cg_bdg(this%lattice%nrec, lmax_basis + 1, 2), &
                q2_bdg(this%lattice%nrec, lmax_basis + 1, 2), &
                spin_mom(3, this%lattice%nrec))

      if (this%bdg_scf_input%solver == 'chebyshev') then
         allocate (rs_type_of(this%lattice%nrec))
         do ia = 1, this%lattice%nrec
            rs_type_of(ia) = this%lattice%iz(this%lattice%irec(ia))
         end do
         call build_rs_cubic_blocks(this, ee_c, hall_c)
         scale_use = this%bdg_scf_input%cheb_scale
         if (scale_use <= 0.0_rp) then
            call this%hamiltonian%compute_hamiltonian_bounds(.false.)
            if (this%hamiltonian%bounds%e_max > this%hamiltonian%bounds%e_min) then
               scale_use = 1.05_rp*(max(abs(this%hamiltonian%bounds%e_min - mu_curr), &
                                        abs(this%hamiltonian%bounds%e_max - mu_curr)) &
                                    + maxval(abs(this%bdg_delta)) + 0.15_rp)
            end if
         end if
         dos_e_dummy = 0.0_rp
         call bdg_rs_cheb_iterate(ee_c, hall_c, this%lattice%nn, this%lattice%iz, this%lattice%irec, &
                                  this%lattice%kk, this%lattice%nmax, this%lattice%ntype, mu_curr, kT, &
                                  this%bdg_scf_input%kmat, rs_type_of, this%bdg_scf_input%mix, &
                                  this%bdg_scf_input%tol, this%bdg_scf_input%tol_rel, &
                                  this%bdg_scf_input%anderson_m, this%bdg_scf_input%max_iter, &
                                  this%bdg_scf_input%cheb_moments, this%bdg_scf_input%cheb_kernel, &
                                  scale_use, this%bdg_delta, this%bdg_chi, nel, n_normal_rs, niter_inner, &
                                  dmax_inner, dos_e_dummy, dos_dummy, inner_conv, &
                                  use_gpu=this%control%gpu_plugin, adjust_mu=.true., n_target=n_val, &
                                  mu_out=mu_curr, q0_out=q0_bdg, cg_out=cg_bdg, q2_out=q2_bdg, &
                                  spin_mom_out=spin_mom, eband_out=eband, compute_dos=.false., write_state=.false.)
         if (all(this%bdg_scf_input%kmat == 0.0_rp) .or. this%bdg_scf_input%max_iter == 0) then
            dmax_outer = 0.0_rp
            this%bdg_outer_converged = .true.
         else
            dmax_outer = maxval(abs(this%bdg_delta - delta_prev))
            dnorm_outer = maxval(abs(this%bdg_delta))
            this%bdg_outer_converged = inner_conv .and. &
               bdg_converged(dmax_outer, dnorm_outer, this%bdg_scf_input%tol, this%bdg_scf_input%tol_rel)
         end if
      else
         ! Rebuild H(+-k) cache from the newly updated normal-state Hamiltonian.
         this%bdg_scf_src%cache_hk = .false.
         if (allocated(this%bdg_scf_src%hk_cache)) deallocate (this%bdg_scf_src%hk_cache)
         if (allocated(this%bdg_scf_src%hmk_cache)) deallocate (this%bdg_scf_src%hmk_cache)
         call this%bdg_scf_src%enable_hk_cache()
         use_gpu_k = (this%reciprocal_scf_cache%reciprocal_backend == 'cuda')

         if (all(this%bdg_scf_input%kmat == 0.0_rp) .or. this%bdg_scf_input%max_iter == 0) then
            if (all(this%bdg_scf_input%kmat == 0.0_rp)) this%bdg_delta = (0.0_rp, 0.0_rp)
            call bdg_solve_mu(this%bdg_scf_src, this%bdg_scf_src%wk_local, kT, this%bdg_scf_src%site_of, &
                              this%bdg_scf_src%orb_of, this%bdg_scf_src%spin_of, this%bdg_delta, n_val, mu_curr, nel, &
                              paired=this%bdg_scf_src%paired_local)
            this%bdg_chi = (0.0_rp, 0.0_rp)
            niter_inner = 0
            dmax_outer = 0.0_rp
            inner_conv = .true.
            this%bdg_outer_converged = .true.
         else
            this%bdg_scf_src%n_normal = n_val
            call bdg_iterate(this%bdg_scf_src, this%bdg_scf_src%wk_local, mu_curr, kT, this%bdg_scf_input%kmat, &
                             this%bdg_scf_src%type_of, this%bdg_scf_src%site_of, this%bdg_scf_src%orb_of, &
                             this%bdg_scf_src%spin_of, this%bdg_scf_input%mix, this%bdg_scf_input%tol, &
                             this%bdg_scf_input%max_iter, this%bdg_delta, this%bdg_chi, nel, niter_inner, dmax_inner, &
                             anderson_m=this%bdg_scf_input%anderson_m, tol_rel=this%bdg_scf_input%tol_rel, &
                             paired=this%bdg_scf_src%paired_local, use_gpu=use_gpu_k, &
                             adjust_mu=.true., n_target=n_val, mu_out=mu_curr, converged=inner_conv)
            dmax_outer = maxval(abs(this%bdg_delta - delta_prev))
            dnorm_outer = maxval(abs(this%bdg_delta))
            this%bdg_outer_converged = inner_conv .and. &
               bdg_converged(dmax_outer, dnorm_outer, this%bdg_scf_input%tol, this%bdg_scf_input%tol_rel)
         end if

         call bdg_compute_scf_moments(this%bdg_scf_src, this%bdg_scf_src%wk_local, mu_curr, kT, &
                                      this%bdg_scf_src%site_of, this%bdg_scf_src%orb_of, this%bdg_scf_src%spin_of, &
                                      this%bdg_delta, q0_bdg, cg_bdg, q2_bdg, spin_mom, eband, &
                                      paired=this%bdg_scf_src%paired_local, use_gpu=use_gpu_k)
      end if

      if (this%control%nsp == 1) then
         do ia = 1, this%lattice%nrec
            plusbulk = this%lattice%nbulk + ia
            lmax_site = this%symbolic_atom(plusbulk)%potential%lmax
            do l = 0, lmax_site
               do spin_check = 1, 2
                  call guard_q0_capacity(this%symbolic_atom(plusbulk)%element%symbol, &
                                         ia, l, spin_check, iteration, q0_bdg(ia, l + 1, spin_check))
               end do
            end do
         end do
      end if

      do ia = 1, this%lattice%nrec
         plusbulk = this%lattice%nbulk + ia
         lmax_site = this%symbolic_atom(plusbulk)%potential%lmax
         do l = 0, lmax_site
            this%symbolic_atom(plusbulk)%potential%ql(:, l, :) = 0.0_rp
            this%symbolic_atom(plusbulk)%potential%ql(1, l, 1) = q0_bdg(ia, l + 1, 1)
            this%symbolic_atom(plusbulk)%potential%ql(1, l, 2) = q0_bdg(ia, l + 1, 2)
            this%symbolic_atom(plusbulk)%potential%gravity_center(l + 1, 1) = &
               cg_bdg(ia, l + 1, 1) - this%symbolic_atom(plusbulk)%potential%vmad
            this%symbolic_atom(plusbulk)%potential%gravity_center(l + 1, 2) = &
               cg_bdg(ia, l + 1, 2) - this%symbolic_atom(plusbulk)%potential%vmad
            this%symbolic_atom(plusbulk)%potential%ql(3, l, 1) = q2_bdg(ia, l + 1, 1)
            this%symbolic_atom(plusbulk)%potential%ql(3, l, 2) = q2_bdg(ia, l + 1, 2)
         end do

         if (this%control%uses_spinor_representation()) then
            this%symbolic_atom(plusbulk)%potential%mx = spin_mom(1, ia)
            this%symbolic_atom(plusbulk)%potential%my = spin_mom(2, ia)
            this%symbolic_atom(plusbulk)%potential%mz = spin_mom(3, ia)
            this%symbolic_atom(plusbulk)%potential%mom0(:) = spin_mom(:, ia)
            mtot = sqrt(sum(spin_mom(:, ia)**2)) + 1.0e-15_rp
         else
            q_up = sum(this%symbolic_atom(plusbulk)%potential%ql(1, 0:lmax_site, 1))
            q_dn = sum(this%symbolic_atom(plusbulk)%potential%ql(1, 0:lmax_site, 2))
            mz = q_up - q_dn
            this%symbolic_atom(plusbulk)%potential%mx = 0.0_rp
            this%symbolic_atom(plusbulk)%potential%my = 0.0_rp
            this%symbolic_atom(plusbulk)%potential%mz = mz
            this%symbolic_atom(plusbulk)%potential%mom0(:) = [0.0_rp, 0.0_rp, mz]
            mtot = abs(mz)
         end if
         this%symbolic_atom(plusbulk)%potential%mtot = mtot
         call this%symbolic_atom(plusbulk)%potential%copy_mom_to_scal()
         this%mix%mag_new(ia, :) = this%symbolic_atom(plusbulk)%potential%mom(:)
      end do

      call this%mix_magnetic_state()
      do ia = 1, this%lattice%nrec
         this%symbolic_atom(this%lattice%nbulk + ia)%potential%mom(:) = this%mix%mag_mix(ia, :)
      end do
      call this%apply_constraints()
      call this%bands%calculate_pl(iteration=iteration)

      this%en%fermi = mu_curr
      this%reciprocal_scf_cache%fermi_level = mu_curr
      this%bands%eband = eband
      call this%mix%save_to('new', iteration=iteration, guard_collinear=this%control%nsp == 1)

      if (rank == 0) call g_logger%info('bdg-scf: outer iter '//int2str(iteration)//'  EF = '// &
                                        real2str(mu_curr, '(ES16.8)')//' Ry  max|Delta| = '// &
                                        real2str(maxval(abs(this%bdg_delta)), '(ES12.4)')//' Ry  outer_dDelta = '// &
                                        real2str(dmax_outer, '(ES12.4)')//' Ry  inner_iter = '//int2str(niter_inner), &
                                        __FILE__, __LINE__)
   end subroutine run_bdg_dos

   !> @brief Write final BdG outputs (bdg_delta.dat, bdg_dos.dat, optional bdg_triplet.dat, dOmega, Tc) on the final accepted potential.
   module subroutine finalize_bdg_scf(this)
      class(self), intent(inout) :: this
      integer :: ia, i, L, funit, niter_dummy
      real(rp) :: kT, nel(2), dmax_dummy, omega_s, omega_n, tc_val, n_normal_rs, scale_use
      real(rp), allocatable :: dos_energies(:), dos_out(:, :)
      complex(rp), allocatable :: ee_c(:, :, :, :), hall_c(:, :, :, :)
      integer, allocatable :: rs_type_of(:)
      logical :: tc_found, use_gpu_k, conv_dummy, is_cheb

      if (.not. this%use_bdg .or. .not. allocated(this%bdg_scf_input)) return
      is_cheb = (this%bdg_scf_input%solver == 'chebyshev')
      if (.not. is_cheb .and. .not. allocated(this%bdg_scf_src)) return

      ! Refresh Hamiltonian on the final accepted ASA potential before writing spectra and dOmega.
      do ia = 1, this%lattice%nrec
         call this%symbolic_atom(ia)%build_pot()
      end do
      if (this%control%has_soc()) call this%hamiltonian%build_lsham()
      call this%hamiltonian%build_bulkham()

      kT = this%reciprocal_scf_cache%temperature*kB_Ry_per_K
      allocate (dos_energies(this%bdg_scf_input%n_dos), dos_out(this%bdg_scf_input%n_dos, this%lattice%ntype))
      if (this%bdg_scf_input%n_dos == 1) then
         dos_energies(1) = 0.0_rp
      else
         do i = 1, this%bdg_scf_input%n_dos
            dos_energies(i) = -this%bdg_scf_input%dos_window + &
                              2.0_rp*this%bdg_scf_input%dos_window*(i - 1)/(this%bdg_scf_input%n_dos - 1)
         end do
      end if

      if (is_cheb) then
         allocate (rs_type_of(this%lattice%nrec))
         do ia = 1, this%lattice%nrec
            rs_type_of(ia) = this%lattice%iz(this%lattice%irec(ia))
         end do
         call build_rs_cubic_blocks(this, ee_c, hall_c)
         scale_use = this%bdg_scf_input%cheb_scale
         if (scale_use <= 0.0_rp) then
            call this%hamiltonian%compute_hamiltonian_bounds(.false.)
            if (this%hamiltonian%bounds%e_max > this%hamiltonian%bounds%e_min) then
               scale_use = 1.05_rp*(max(abs(this%hamiltonian%bounds%e_min - this%en%fermi), &
                                        abs(this%hamiltonian%bounds%e_max - this%en%fermi)) &
                                    + maxval(abs(this%bdg_delta)) + 0.05_rp)
            end if
         end if
         call bdg_rs_cheb_iterate(ee_c, hall_c, this%lattice%nn, this%lattice%iz, this%lattice%irec, &
                                  this%lattice%kk, this%lattice%nmax, this%lattice%ntype, this%en%fermi, kT, &
                                  this%bdg_scf_input%kmat, rs_type_of, this%bdg_scf_input%mix, &
                                  this%bdg_scf_input%tol, this%bdg_scf_input%tol_rel, &
                                  this%bdg_scf_input%anderson_m, 0, this%bdg_scf_input%cheb_moments, &
                                  this%bdg_scf_input%cheb_kernel, scale_use, this%bdg_delta, this%bdg_chi, &
                                  nel, n_normal_rs, niter_dummy, dmax_dummy, dos_energies, dos_out, conv_dummy, &
                                  use_gpu=this%control%gpu_plugin, compute_dos=.true., write_state=.false.)
      else
         this%bdg_scf_src%cache_hk = .false.
         if (allocated(this%bdg_scf_src%hk_cache)) deallocate (this%bdg_scf_src%hk_cache)
         if (allocated(this%bdg_scf_src%hmk_cache)) deallocate (this%bdg_scf_src%hmk_cache)
         call this%bdg_scf_src%enable_hk_cache()
         use_gpu_k = (this%reciprocal_scf_cache%reciprocal_backend == 'cuda')

         if (allocated(this%bdg_scf_src%dos_energies)) deallocate (this%bdg_scf_src%dos_energies)
         if (allocated(this%bdg_scf_src%dos)) deallocate (this%bdg_scf_src%dos)
         allocate (this%bdg_scf_src%dos_energies(this%bdg_scf_input%n_dos), &
                   this%bdg_scf_src%dos(this%bdg_scf_input%n_dos, this%lattice%ntype))
         this%bdg_scf_src%dos_energies = dos_energies
         this%bdg_scf_src%dos = 0.0_rp
         this%bdg_scf_src%dos_sigma = this%bdg_scf_input%dos_sigma
         this%bdg_scf_src%dos_on = .true.
         if (this%bdg_scf_input%write_triplet) then
            if (allocated(this%bdg_scf_src%triplet_spec)) deallocate (this%bdg_scf_src%triplet_spec)
            allocate (this%bdg_scf_src%triplet_spec(this%bdg_scf_input%n_dos, 4))
            this%bdg_scf_src%triplet_spec = (0.0_rp, 0.0_rp)
            this%bdg_scf_src%triplet_on = .true.
         end if

         call bdg_iterate(this%bdg_scf_src, this%bdg_scf_src%wk_local, this%en%fermi, kT, this%bdg_scf_input%kmat, &
                          this%bdg_scf_src%type_of, this%bdg_scf_src%site_of, this%bdg_scf_src%orb_of, &
                          this%bdg_scf_src%spin_of, this%bdg_scf_input%mix, this%bdg_scf_input%tol, 0, &
                          this%bdg_delta, this%bdg_chi, nel, niter_dummy, dmax_dummy, &
                          paired=this%bdg_scf_src%paired_local, use_gpu=use_gpu_k)
         call this%bdg_scf_src%dos_reduce()
         dos_out = this%bdg_scf_src%dos
         this%bdg_scf_src%dos_on = .false.
         this%bdg_scf_src%triplet_on = .false.
      end if

      if (rank == 0) then
         open (newunit=funit, file='bdg_delta.dat', action='write', status='replace')
         write (funit, '(a)') '# site orbital Re_Delta[Ry] Im_Delta[Ry] Re_chi Im_chi'
         do i = 1, this%lattice%nrec
            do L = 1, norb
               write (funit, '(2i6,4es24.16)') i, L, real(this%bdg_delta(L, i), rp), aimag(this%bdg_delta(L, i)), &
                  real(this%bdg_chi(L, i), rp), aimag(this%bdg_chi(L, i))
            end do
         end do
         close (funit)

         open (newunit=funit, file='bdg_dos.dat', action='write', status='replace')
         write (funit, '(a)') '# E-mu[eV] total[1/eV/cell] type_1..ntype[1/eV/cell]'
         do i = 1, this%bdg_scf_input%n_dos
            write (funit, '(es24.16)', advance='no') dos_energies(i)*ry2ev
            write (funit, '(es24.16)', advance='no') sum(dos_out(i, :))/ry2ev
            do L = 1, this%lattice%ntype
               write (funit, '(es24.16)', advance='no') dos_out(i, L)/ry2ev
            end do
            write (funit, *)
         end do
         close (funit)

         if (.not. is_cheb .and. this%bdg_scf_input%write_triplet) then
            open (newunit=funit, file='bdg_triplet.dat', action='write', status='replace')
            write (funit, '(a)') '# E-mu[eV] Re_F0 Im_F0 Re_Fz Im_Fz Re_Fuu Im_Fuu Re_Fdd Im_Fdd [1/eV/cell]'
            do i = 1, this%bdg_scf_input%n_dos
               write (funit, '(9es25.16e3)') dos_energies(i)*ry2ev, &
                  real(this%bdg_scf_src%triplet_spec(i, 1), rp)/ry2ev, aimag(this%bdg_scf_src%triplet_spec(i, 1))/ry2ev, &
                  real(this%bdg_scf_src%triplet_spec(i, 2), rp)/ry2ev, aimag(this%bdg_scf_src%triplet_spec(i, 2))/ry2ev, &
                  real(this%bdg_scf_src%triplet_spec(i, 3), rp)/ry2ev, aimag(this%bdg_scf_src%triplet_spec(i, 3))/ry2ev, &
                  real(this%bdg_scf_src%triplet_spec(i, 4), rp)/ry2ev, aimag(this%bdg_scf_src%triplet_spec(i, 4))/ry2ev
            end do
            close (funit)
         end if
      end if

      if (.not. is_cheb .and. maxval(abs(this%bdg_delta)) > 0.0_rp) then
         call bdg_grand_potential(this%bdg_scf_src, this%bdg_scf_src%wk_local, this%en%fermi, kT, &
                                  this%bdg_scf_input%kmat, this%bdg_scf_src%type_of, &
                                  this%bdg_scf_src%site_of, this%bdg_scf_src%orb_of, this%bdg_scf_src%spin_of, &
                                  this%bdg_delta, omega_s, paired=this%bdg_scf_src%paired_local)
         call bdg_grand_potential(this%bdg_scf_src, this%bdg_scf_src%wk_local, this%en%fermi, kT, &
                                  this%bdg_scf_input%kmat, this%bdg_scf_src%type_of, &
                                  this%bdg_scf_src%site_of, this%bdg_scf_src%orb_of, this%bdg_scf_src%spin_of, &
                                  this%bdg_delta*0.0_rp, omega_n, paired=this%bdg_scf_src%paired_local)
         if (rank == 0) call g_logger%info('bdg-scf: Omega_S = '//real2str(omega_s, '(ES16.8)')//' Ry, dOmega = '// &
                                           real2str(omega_s - omega_n, '(ES12.4)')//' Ry', __FILE__, __LINE__)
      end if

      if (.not. is_cheb .and. this%bdg_scf_input%find_tc) then
         call bdg_find_tc(this%bdg_scf_src, this%bdg_scf_src%wk_local, this%en%fermi, this%bdg_scf_input%kmat, &
                          this%bdg_scf_src%type_of, this%bdg_scf_src%site_of, this%bdg_scf_src%orb_of, &
                          this%bdg_scf_src%spin_of, this%bdg_scf_input%tc_min, this%bdg_scf_input%tc_max, &
                          this%bdg_scf_input%tc_tol, tc_val, tc_found, paired=this%bdg_scf_src%paired_local)
         if (rank == 0) then
            if (tc_found) then
               call g_logger%info('bdg-scf: Tc = '//real2str(tc_val, '(F12.4)')//' K', __FILE__, __LINE__)
            else
               call g_logger%warning('bdg-scf: Tc not bracketed in ['//real2str(this%bdg_scf_input%tc_min, '(F10.3)')//','// &
                                     real2str(this%bdg_scf_input%tc_max, '(F10.3)')//'] K', __FILE__, __LINE__)
            end if
         end if
      end if
   end subroutine finalize_bdg_scf

end submodule self_bdg
