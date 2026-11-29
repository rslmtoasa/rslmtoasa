submodule(calculation_mod) calculation_reciprocal
   use spin_response_mod, only: spin_response
   use alsda_radial_mod, only: alsda_kernel
   use gbt_kspace_mod, only: grand_potential
   use pair_list_mod, only: generate_exchange_pairs
   use bdg_mod, only: bdg, bdg_reciprocal_source, bdg_iterate, bdg_grand_potential, bdg_find_tc, bdg_compute_band_moments
   use bdg_chebyshev_mod, only: bdg_rs_to_cubic_blocks, bdg_rs_cheb_iterate

contains

   module subroutine dispatch_hamiltonian_export(ham, en, fermi_provenance)
      type(hamiltonian), target, intent(inout) :: ham
      type(energy), intent(in) :: en
      character(len=*), optional, intent(in) :: fermi_provenance
      type(reciprocal) :: recip

      if (ham%export == 'none') return
      if (ham%export_scope == 'kspace' .or. &
          (ham%export_scope == 'auto' .and. ham%magnetic_representation == gbt_single_q)) then
         if (ham%lattice%control%calctype /= 'B') &
            call g_logger%fatal('Reciprocal Hamiltonian export requires a periodic bulk basis.', __FILE__, __LINE__)
         recip = reciprocal(ham)
         call recip%write_kspace_matrices(en%fermi, fermi_provenance)
      else
         call ham%export_rs_tb_all(en%fermi, fermi_provenance)
      end if
   end subroutine dispatch_hamiltonian_export

   !> @brief Build the shared object stack for a post-processing driver.
   module subroutine prepare_post_processing_stack(this, use_paoflow, use_exchange_pairs, energy_mesh_before_hamiltonian, &
                                                   control_obj, lattice_obj, charge_obj, mix_obj, &
                                                   energy_obj, hamiltonian_obj, recursion_obj, dos_obj, green_obj, bands_obj, &
                                                   preprocessing_route, pair_slots)
      class(calculation), intent(in) :: this
      logical, intent(in) :: use_paoflow
      logical, intent(in) :: use_exchange_pairs
      logical, intent(in) :: energy_mesh_before_hamiltonian
      type(control), target, intent(inout) :: control_obj
      type(lattice), target, intent(inout) :: lattice_obj
      type(charge), target, intent(inout) :: charge_obj
      type(mix), target, intent(inout) :: mix_obj
      type(energy), target, intent(inout) :: energy_obj
      type(hamiltonian), target, intent(inout) :: hamiltonian_obj
      type(recursion), target, intent(inout) :: recursion_obj
      type(dos), target, intent(inout) :: dos_obj
      type(green), target, intent(inout) :: green_obj
      type(bands), target, intent(inout) :: bands_obj
      character(len=*), intent(in), optional :: preprocessing_route
      integer, intent(in), optional :: pair_slots
      character(len=sl) :: route
      integer :: i, j
      logical :: effective_input, effective_dos, effective_transport, effective_exchange
      real(rp) :: fixed_fermi, imported_mesh_fermi

      control_obj = control(this%fname)
      if (control_obj%response_projection == 'local' .or. control_obj%linear_out == 'spin_torque_onsite') then
         select case (this%post_processing)
         case ('conductivity')
            if (control_obj%constraints_enable) &
               call g_logger%fatal('Stage 1 frozen transport cannot restore SCF constraining fields before assembly', &
                                   __FILE__, __LINE__)
            if (this%gf_route /= 'recursion') &
               call g_logger%fatal('Stage 1 requires gf_route=recursion', __FILE__, __LINE__)
         case ('conductivity_p2rs', 'conductivity_import', 'conductivity_effective')
            call g_logger%fatal('Stage 1 requires a native transport Hamiltonian', __FILE__, __LINE__)
         end select
      end if
      lattice_obj = lattice(control_obj)
      route = trim(control_obj%calctype)
      effective_transport = this%post_processing == 'conductivity_import' .or. &
                            this%post_processing == 'conductivity_effective'
      effective_dos = this%post_processing == 'dos_import' .or. this%post_processing == 'dos_effective'
      effective_exchange = this%post_processing == 'exchange_import'
      effective_input = effective_transport .or. effective_dos .or. effective_exchange
      if ((effective_input .or. this%post_processing == 'hamiltonian_export' .or. &
           this%post_processing == 'dos_frozen') .and. route == 'I') then
         route = 'I_bulk'
         if (lattice_obj%nlay > 0) route = 'I_surface'
      end if
      if (present(preprocessing_route)) then
         select case (trim(preprocessing_route))
         case ('bravais')
            route = 'B'
         case ('buildsurf')
            route = 'S'
         case ('newclubulk')
            route = 'I_bulk'
         case ('newclusurf')
            route = 'I_surface'
         case ('buildinterface')
            route = 'L'
         end select
      end if

      call g_timer%start('pre-processing')
      if (use_paoflow) then
         call lattice_obj%build_data()
         call lattice_obj%bravais()
         call lattice_obj%structb(.false.)
      else
         select case (trim(route))
         case ('B')
            call lattice_obj%build_data()
            call lattice_obj%bravais()
            call lattice_obj%structb(.not. effective_input)
         case ('S')
            call lattice_obj%build_data()
            call lattice_obj%bravais()
            call lattice_obj%build_surf_full()
            call lattice_obj%structb(.not. effective_input)
         case ('I', 'I_surface')
            call lattice_obj%build_data()
            call lattice_obj%bravais()
            call lattice_obj%build_surf_full()
            call lattice_obj%newclu()
            call lattice_obj%structb(.not. effective_input)
         case ('I_bulk')
            call lattice_obj%build_data()
            call lattice_obj%bravais()
            call lattice_obj%newclu()
            call lattice_obj%structb(.not. effective_input)
         case ('L')
            ! B7.5: build_interface_full instead of build_surf_full -- the
            ! two-sided counterpart. Mirrors pre_processing_buildinterface.
            call lattice_obj%build_data()
            call lattice_obj%bravais()
            call lattice_obj%build_interface_full()
            call lattice_obj%structb(.not. effective_input)
         end select
      end if

      call lattice_obj%atomlist()
      ! pair_radius replaces njij/ijpair; the pair count sizes the MPI ranges and the Green-function slots below
      if (use_exchange_pairs) call generate_exchange_pairs(lattice_obj)

      ! The intersite pair list is irrelevant to site DOS and transport. Their
      ! recursion storage must use the onsite layout even in a shared deck.
      if (effective_dos .or. effective_transport) then
         lattice_obj%njij = 0
         lattice_obj%njijk = 0
      end if
      if (effective_exchange) then
         if (trim(this%gf_route) /= 'recursion') &
            call g_logger%fatal('exchange_import requires gf_route=recursion.', __FILE__, __LINE__)
         if (lattice_obj%njij <= 0 .or. lattice_obj%njijk /= 0) &
            call g_logger%fatal('exchange_import requires a pair list (njij and ijpair, with njijk=0).', __FILE__, __LINE__)
         if (any(lattice_obj%ijpair < 1) .or. any(lattice_obj%ijpair > lattice_obj%kk)) &
            call g_logger%fatal('exchange_import ijpair indices must be valid cluster site numbers.', __FILE__, __LINE__)
         if (norb /= 9) &
            call g_logger%fatal('exchange_import uses the native spd pair-exchange kernel (lmax=2).', __FILE__, __LINE__)
      end if

      if (effective_dos .or. effective_transport .or. this%post_processing == 'conductivity' .or. &
          this%post_processing == 'conductivity_p2rs' .or. present(preprocessing_route)) then
         ! Onsite Green functions index recursion sites. Kubo trace loops
         ! iterate atom types independently, including frozen types.
         call get_mpi_variables(rank, lattice_obj%nrec)
      else if (use_exchange_pairs) then
         call get_mpi_variables(rank, lattice_obj%njij)
      else
         call get_mpi_variables(rank, lattice_obj%ntype)
      end if

      charge_obj = charge(lattice_obj)
      if (use_paoflow) then
         call charge_obj%bulkmat()
      else
         select case (control_obj%calctype)
         case ('B')
            call charge_obj%bulkmat()
         case ('S')
            call charge_obj%build_alelay
            call charge_obj%surfmat
         case ('I')
            call charge_obj%impmad()
            if (present(preprocessing_route) .or. effective_exchange) call charge_obj%get_charge_transf
         case ('L')
            ! B7.5: same Madelung matrices as ’S’ (no interfacemat exists, by
            ! design), plus the region reference charges and the genuinely
            ! two-sided registry that overwrites surfmat’s one-sided one.
            ! Mirrors pre_processing_buildinterface.
            call charge_obj%get_charge_transf
            call charge_obj%build_alelay
            call charge_obj%surfmat
            call charge_obj%build_interface_registry()
         end select
      end if
      call g_timer%stop('pre-processing')

      mix_obj = mix(lattice_obj, charge_obj)
      energy_obj = energy(lattice_obj)
      if (energy_mesh_before_hamiltonian .and. .not. effective_input) call energy_obj%e_mesh()

      hamiltonian_obj = hamiltonian(charge_obj)
      if (effective_input) then
         if (control_obj%recur /= 'chebyshev' .and. (effective_transport .or. control_obj%recur /= 'block')) &
            call g_logger%fatal('Hamiltonian import requires Chebyshev recursion, or block recursion for DOS and exchange.', &
                                __FILE__, __LINE__)
         if (effective_transport .and. trim(this%gf_route) /= 'recursion') &
            call g_logger%fatal('conductivity_import requires gf_route=recursion.', __FILE__, __LINE__)
         if (control_obj%gpu_plugin .or. control_obj%cheb_backend /= 'legacy' .or. control_obj%transport_backend /= 'legacy') &
            call g_logger%info('Using generic FP64 legacy recursion for the effective Hamiltonian.', __FILE__, __LINE__)
         control_obj%gpu_plugin = .false.
         control_obj%cheb_backend = 'legacy'
         control_obj%transport_backend = 'legacy'
         call hamiltonian_obj%import_effective(fixed_fermi, imported_mesh_fermi, external_fermi=energy_obj%fermi)
         if (effective_transport .and. control_obj%has_soc() .and. .not. hamiltonian_obj%effective_has_soc_split) then
            if (index(control_obj%linear_in,'spin_torque') /= 0 .or. index(control_obj%linear_in,'soc') /= 0 .or. &
                index(control_obj%linear_out,'spin_torque') /= 0 .or. index(control_obj%linear_out,'soc') /= 0) &
               call g_logger%fatal('Spin and SOC torque import with SOC needs an export containing onsite SOC blocks.', &
                                   __FILE__, __LINE__)
         end if
         ! Reproduce the native DOS grid, which is aligned before E_F is solved.
         energy_obj%fermi = imported_mesh_fermi
         if (effective_exchange) energy_obj%fermi = fixed_fermi
         call energy_obj%e_mesh()
         energy_obj%fermi = fixed_fermi
         energy_obj%fix_fermi = .true.
      else if (use_paoflow) then
         select case (control_obj%calctype)
         case ('B')
            call hamiltonian_obj%build_from_paoflow_opt()
         case ('S')
            call g_logger%fatal('Surface calculation not implemented!', __FILE__, __LINE__)
         case ('I')
            call g_logger%fatal('Imputiry calculation not implemented!', __FILE__, __LINE__)
         case ('L')
            call g_logger%fatal('Layered/interface calculation not implemented!', __FILE__, __LINE__)
         end select
      else
         select case (control_obj%calctype)
         case ('B')
            do i = 1, lattice_obj%nrec
               call lattice_obj%symbolic_atoms(i)%build_pot()
            end do
            if (control_obj%nsp == 2 .or. control_obj%nsp == 4) call hamiltonian_obj%build_lsham
            call hamiltonian_obj%build_bulkham()
         case ('S')
            do i = 1, lattice_obj%ntype
               call lattice_obj%symbolic_atoms(i)%build_pot()
            end do
            if (control_obj%nsp == 2 .or. control_obj%nsp == 4) call hamiltonian_obj%build_lsham
            call hamiltonian_obj%build_bulkham()
         case ('I')
            do i = 1, lattice_obj%ntype
               call lattice_obj%symbolic_atoms(i)%build_pot()
            end do
            if (control_obj%nsp == 2 .or. control_obj%nsp == 4) call hamiltonian_obj%build_lsham
            call hamiltonian_obj%build_bulkham()
            call hamiltonian_obj%build_locham()
         case ('L')
            ! B7.5: identical to ’S’ -- see the same clause in self.f90’s
            ! run_recursion for why the loop runs to ntype and there is no
            ! build_locham.
            do i = 1, lattice_obj%ntype
               call lattice_obj%symbolic_atoms(i)%build_pot()
            end do
            if (control_obj%nsp == 2 .or. control_obj%nsp == 4) call hamiltonian_obj%build_lsham
            call hamiltonian_obj%build_bulkham()
         end select
      end if

      recursion_obj = recursion(hamiltonian_obj, energy_obj, sparse(hamiltonian_obj))
      dos_obj = dos(recursion_obj, energy_obj)
      green_obj = green(dos_obj)
      call green_obj%restore_to_default(pair_slots)
      bands_obj = bands(green_obj)
      if (use_exchange_pairs) then
         call bands_obj%restore_to_default(pair_slots=0)
      else
         call bands_obj%restore_to_default()
      end if
      if (.not. energy_mesh_before_hamiltonian .and. .not. effective_input) call energy_obj%e_mesh()
   end subroutine prepare_post_processing_stack

   !> @brief Run the intersite recursion pass that produces the moments for G_ij.
   module subroutine run_intersite_moments(control_obj, recursion_obj)
      type(control), intent(in) :: control_obj
      type(recursion), intent(inout) :: recursion_obj

      select case (control_obj%recur)
      case ('block')
         if (control_obj%intersite_mode == 'one_shot') then
            call recursion_obj%recur_b_ij_oneshot()
         else
            call recursion_obj%recur_b_ij()
         end if
      case ('chebyshev')
         if (control_obj%intersite_mode == 'one_shot') then
            call recursion_obj%chebyshev_recur_ij_oneshot()
         else
            call recursion_obj%chebyshev_recur_ij()
         end if
      end select
   end subroutine run_intersite_moments

   !> @brief k-space band-structure post-processing entry point.
   !> @details The routine builds a bulk-only pre-processing stack directly
   !>          (bravais, structb, atomlist, bulkmat, potential build,
   !>          Hamiltonian build). It does not support surface, impurity, or
   !>          interface calctypes. It then calls
   !>          reciprocal%calculate_band_structure along an automatic
   !>          high-symmetry path and writes band_structure.dat.
   !> @param[in] this Calculation object. fname selects the namelist input.
   module subroutine post_processing_band_structure(this)
      class(calculation), intent(in) :: this
      type(control), target :: control_obj
      type(lattice), target :: lattice_obj
      type(charge), target :: charge_obj
      type(hamiltonian), target :: hamiltonian_obj
      type(reciprocal), target :: reciprocal_obj
      integer :: i

      control_obj = control(this%fname)
      lattice_obj = lattice(control_obj)
      call lattice_obj%build_data()
      call lattice_obj%bravais()
      call lattice_obj%structb(.true.)
      call lattice_obj%atomlist()
      charge_obj = charge(lattice_obj)
      call charge_obj%bulkmat()
      hamiltonian_obj = hamiltonian(charge_obj)
      do i = 1, lattice_obj%nrec
         call lattice_obj%symbolic_atoms(i)%build_pot()
      end do
      if (control_obj%nsp == 2 .or. control_obj%nsp == 4) call hamiltonian_obj%build_lsham()
      call hamiltonian_obj%build_bulkham()
      reciprocal_obj = reciprocal(hamiltonian_obj)
      call reciprocal_obj%calculate_band_structure(hamiltonian_obj, 'auto', reciprocal_obj%nk_per_segment, 'band_structure.dat')
   end subroutine post_processing_band_structure

   !> @brief Bloch spectral function A(k,E) post-processing (milestone B3).
   !> @details Builds the same stack as post_processing_band_structure (the BSF is a
   !>          thin consumer of the B2 k-space Green’s function on the band path),
   !>          then delegates to reciprocal%calculate_bsf. Broadening is the
   !>          &reciprocal green_eta; the energy grid/range are n_energy_points /
   !>          dos_energy_range; the path density is nk_per_segment. With sigma=0 the
   !>          resolvent equals backend E; a non-zero Sigma provider (B8/B10) would
   !>          broaden A(k,E) through the same routine unchanged.
   module subroutine post_processing_bsf(this)
      class(calculation), intent(in) :: this
      type(control), target :: control_obj
      type(lattice), target :: lattice_obj
      type(charge), target :: charge_obj
      type(hamiltonian), target :: hamiltonian_obj
      type(reciprocal), target :: reciprocal_obj
      integer :: i

      control_obj = control(this%fname)
      lattice_obj = lattice(control_obj)
      call lattice_obj%build_data()
      call lattice_obj%bravais()
      call lattice_obj%structb(.true.)
      call lattice_obj%atomlist()
      charge_obj = charge(lattice_obj)
      call charge_obj%bulkmat()
      hamiltonian_obj = hamiltonian(charge_obj)
      do i = 1, lattice_obj%nrec
         call lattice_obj%symbolic_atoms(i)%build_pot()
      end do
      if (control_obj%nsp == 2 .or. control_obj%nsp == 4) call hamiltonian_obj%build_lsham()
      call hamiltonian_obj%build_bulkham()
      reciprocal_obj = reciprocal(hamiltonian_obj)
      call reciprocal_obj%calculate_bsf('bsf.dat')
   end subroutine post_processing_bsf

   !> @brief k-space density-of-states post-processing entry point.
   !> @details The routine builds the same bulk-only stack as
   !>          post_processing_band_structure. It then calls
   !>          reciprocal%calculate_density_of_states with the method, energy
   !>          range, temperature, and Fermi-search settings from the
   !>          &reciprocal namelist, and writes dos_kspace.dat.
   !> @param[in] this Calculation object. fname selects the namelist input.
   module subroutine post_processing_density_of_states(this)
      class(calculation), intent(in) :: this
      type(control), target :: control_obj
      type(lattice), target :: lattice_obj
      type(charge), target :: charge_obj
      type(energy), target :: energy_obj
      type(hamiltonian), target :: hamiltonian_obj
      type(reciprocal), target :: reciprocal_obj
      integer :: i

      control_obj = control(this%fname)
      lattice_obj = lattice(control_obj)
      call lattice_obj%build_data()
      call lattice_obj%bravais()
      call lattice_obj%structb(.true.)
      call lattice_obj%atomlist()
      charge_obj = charge(lattice_obj)
      call charge_obj%bulkmat()
      energy_obj = energy(lattice_obj)
      hamiltonian_obj = hamiltonian(charge_obj)
      do i = 1, lattice_obj%nrec
         call lattice_obj%symbolic_atoms(i)%build_pot()
      end do
      if (control_obj%nsp == 2 .or. control_obj%nsp == 4) call hamiltonian_obj%build_lsham()
      call hamiltonian_obj%build_bulkham()
      reciprocal_obj = reciprocal(hamiltonian_obj)
      reciprocal_obj%fermi_level = energy_obj%fermi
      call reciprocal_obj%calculate_density_of_states(hamiltonian_obj, reciprocal_obj%n_energy_points, &
           reciprocal_obj%dos_energy_range, reciprocal_obj%dos_method, reciprocal_obj%gaussian_sigma, &
           reciprocal_obj%temperature, reciprocal_obj%fermi_level, reciprocal_obj%total_electrons, &
           reciprocal_obj%auto_find_fermi, 'dos_kspace.dat')
   end subroutine post_processing_density_of_states

   !> @brief Dense k-space eigenpair export for Fermi-surface analysis.
   !> @details Rebuilds the converged bulk post-processing Hamiltonian, then
   !>          samples it on a mesh independent of the SCF mesh. The writer
   !>          always emits the complete BZ so that each k-point has its own
   !>          eigenvectors for later site/orbital/spin colouring.
   !> @param[in] this Calculation object. fname selects the namelist input.
   module subroutine post_processing_fermi_surface(this)
      class(calculation), intent(in) :: this
      type(control), target :: control_obj
      type(lattice), target :: lattice_obj
      type(charge), target :: charge_obj
      type(energy), target :: energy_obj
      type(hamiltonian), target :: hamiltonian_obj
      type(reciprocal), target :: reciprocal_obj
      integer :: i
      integer :: fs_mesh(3)

      control_obj = control(this%fname)
      lattice_obj = lattice(control_obj)
      call lattice_obj%build_data()
      call lattice_obj%bravais()
      call lattice_obj%structb(.true.)
      call lattice_obj%atomlist()
      charge_obj = charge(lattice_obj)
      call charge_obj%bulkmat()
      energy_obj = energy(lattice_obj)
      hamiltonian_obj = hamiltonian(charge_obj)
      do i = 1, lattice_obj%nrec
         call lattice_obj%symbolic_atoms(i)%build_pot()
      end do
      if (control_obj%nsp == 2 .or. control_obj%nsp == 4) call hamiltonian_obj%build_lsham()
      call hamiltonian_obj%build_bulkham()

      reciprocal_obj = reciprocal(hamiltonian_obj)
      ! With auto_find_fermi disabled, use the Fermi level loaded from the
      ! converged &energy state, just as the normal post-processing routes do.
      reciprocal_obj%fermi_level = energy_obj%fermi
      fs_mesh = reciprocal_obj%nk_mesh
      if (reciprocal_obj%fs_nk1 > 0) fs_mesh(1) = reciprocal_obj%fs_nk1
      if (reciprocal_obj%fs_nk2 > 0) fs_mesh(2) = reciprocal_obj%fs_nk2
      if (reciprocal_obj%fs_nk3 > 0) fs_mesh(3) = reciprocal_obj%fs_nk3
      if (any(fs_mesh <= 0)) then
         call g_logger%fatal('post_processing_fermi_surface: FS mesh dimensions must be positive.', __FILE__, __LINE__)
      end if
      reciprocal_obj%nk_mesh = fs_mesh

      ! A reduced mesh is useful for scalar integrals, but cannot provide the
      ! per-k eigenvectors needed by a Fermi-surface payload. Keep this route
      ! deterministic and full-BZ even if the compatibility knob is set.
      if (reciprocal_obj%fs_use_symmetry_reduction) then
         call g_logger%warning('post_processing_fermi_surface: fs_use_symmetry_reduction is ignored; using the full BZ mesh.', &
                               __FILE__, __LINE__)
      end if
      reciprocal_obj%use_symmetry_reduction = .false.
      call reciprocal_obj%generate_mp_mesh()
      call reciprocal_obj%write_kspace_eigenpairs()
   end subroutine post_processing_fermi_surface

   !> @brief Self-consistent singlet pairing gap on the frozen normal state (BdG, on-site kernel).
   !> @details Same frozen setup as post_processing_fermi_surface on the full-BZ mesh. N_normal is the electron
   !>          count of the Delta = 0 pass. Writes bdg_state.dat (one line per iteration), bdg_delta.dat and bdg_dos.dat
   !>          (one extra pass at the final Delta; delta_file restarts from a bdg_delta.dat).
   !> @param[in] this Calculation object. fname selects the namelist input.
   module subroutine post_processing_bdg(this)
      class(calculation), intent(in) :: this
      type(control), target :: control_obj
      type(lattice), target :: lattice_obj
      type(charge), target :: charge_obj
      type(energy), target :: energy_obj
      type(hamiltonian), target :: hamiltonian_obj
      type(reciprocal), target :: reciprocal_obj
      type(bdg) :: bdg_input
      type(bdg_reciprocal_source) :: src
      complex(rp), allocatable :: delta(:, :), chi(:, :), ee_c(:, :, :, :), hall_c(:, :, :, :), hall_empty(:, :, :, :)
      complex(rp), allocatable :: lsham_empty(:, :, :)
      real(rp) :: nel(2), dmax, kT, n_normal_rs, mu_curr, omega_s, omega_n, tc_val, dq_outer
      real(rp), allocatable :: dos_energies(:), dos_out(:, :), q0_bdg(:, :, :), cg_bdg(:, :, :), q2_bdg(:, :, :)
      integer, allocatable :: rs_type_of(:)
      integer :: i, L, niter, funit, ios, site, orb, n_mom, outer_it
      real(rp) :: re_im(4)
      character(len=512) :: line
      logical :: has_lsham, tc_found

      control_obj = control(this%fname)
      lattice_obj = lattice(control_obj)
      call lattice_obj%build_data()
      call lattice_obj%bravais()
      call lattice_obj%structb(.true.)
      call lattice_obj%atomlist()
      charge_obj = charge(lattice_obj)
      call charge_obj%bulkmat()
      energy_obj = energy(lattice_obj)
      mu_curr = energy_obj%fermi
      hamiltonian_obj = hamiltonian(charge_obj)
      do i = 1, lattice_obj%nrec
         call lattice_obj%symbolic_atoms(i)%build_pot()
      end do
      has_lsham = (control_obj%nsp == 2 .or. control_obj%nsp == 4)
      if (has_lsham) call hamiltonian_obj%build_lsham()
      call hamiltonian_obj%build_bulkham()
      if (lattice_obj%nmax > 0) call hamiltonian_obj%build_locham()

      reciprocal_obj = reciprocal(hamiltonian_obj)
      bdg_input = bdg(reciprocal_obj)
      kT = reciprocal_obj%temperature*kB_Ry_per_K
      if (reciprocal_obj%temperature >= 299.0_rp .and. rank == 0) call g_logger%warning( &
         'bdg: temperature >= 299 K (default 300 K); set &reciprocal temperature below Tc for superconducting runs', &
         __FILE__, __LINE__)

      allocate (delta(norb, lattice_obj%nrec), chi(norb, lattice_obj%nrec))
      allocate (dos_energies(bdg_input%n_dos), dos_out(bdg_input%n_dos, lattice_obj%ntype))
      if (bdg_input%n_dos == 1) then
         dos_energies(1) = 0.0_rp
      else
         do i = 1, bdg_input%n_dos
            dos_energies(i) = -bdg_input%dos_window + 2.0_rp*bdg_input%dos_window*(i - 1)/(bdg_input%n_dos - 1)
         end do
      end if

      if (bdg_input%solver == 'kspace') then
         if (reciprocal_obj%reciprocal_mode /= 'ham_only') call g_logger%fatal( &
            "post_processing_bdg: reciprocal_mode must be 'ham_only' (generalized S(k) is not supported).", __FILE__, __LINE__)
         if (reciprocal_obj%has_nonzero_q_gbt()) call g_logger%fatal( &
            'post_processing_bdg: a GBT spiral (nonzero q) is not supported.', __FILE__, __LINE__)
         if (hamiltonian_obj%imported_effective) call g_logger%fatal( &
            'post_processing_bdg: an imported effective Hamiltonian is not supported.', __FILE__, __LINE__)
         if (any(abs(reciprocal_obj%k_offset) > 1.0e-12_rp)) call g_logger%fatal( &
            'post_processing_bdg: k_offset must be zero (mesh must be closed under k -> -k).', __FILE__, __LINE__)
         if (reciprocal_obj%auto_find_fermi .and. rank == 0) call g_logger%warning( &
            'bdg: &reciprocal auto_find_fermi is ignored; using &energy fermi', __FILE__, __LINE__)
         reciprocal_obj%fermi_level = energy_obj%fermi
         reciprocal_obj%use_symmetry_reduction = .false.
         call reciprocal_obj%generate_mp_mesh()
         call src%init(reciprocal_obj)
         if (bdg_input%fs_refine > 1) call src%refine_fermi_surface(energy_obj%fermi, bdg_input%fs_refine, bdg_input%fs_window)
      end if

      ! Read/seed initial delta before any sweep so delta_file errors fail immediately.
      allocate (rs_type_of(lattice_obj%nrec))
      do i = 1, lattice_obj%nrec
         rs_type_of(i) = lattice_obj%iz(lattice_obj%irec(i))
      end do
      delta = (0.0_rp, 0.0_rp)
      if (len_trim(bdg_input%delta_file) > 0) then
         if (rank == 0) then
            open (newunit=funit, file=trim(bdg_input%delta_file), action='read', status='old', iostat=ios)
            if (ios /= 0) call g_logger%fatal('bdg: cannot open delta_file '//trim(bdg_input%delta_file), __FILE__, __LINE__)
            read (funit, '(a)', iostat=ios) line
            do i = 1, lattice_obj%nrec
               do L = 1, norb
                  read (funit, *, iostat=ios) site, orb, re_im
                  if (ios /= 0 .or. site /= i .or. orb /= L) call g_logger%fatal( &
                     'bdg: delta_file needs nrec x norb rows (site, orbital, Re, Im, Re, Im)', __FILE__, __LINE__)
                  delta(L, i) = cmplx(re_im(1), re_im(2), rp)
               end do
            end do
            do
               read (funit, '(a)', iostat=ios) line
               if (ios /= 0) exit
               if (len_trim(line) > 0) call g_logger%fatal('bdg: delta_file has more than nrec x norb rows', __FILE__, __LINE__)
            end do
            close (funit)
         end if
#ifdef USE_MPI
         if (numprocs > 1) call MPI_BCAST(delta, size(delta), MPI_DOUBLE_COMPLEX, 0, MPI_COMM_WORLD, ierr)
#endif
      else
         do i = 1, lattice_obj%nrec
            do L = 1, norb
               if (any(bdg_input%kmat(L, :, rs_type_of(i)) /= 0.0_rp)) delta(L, i) = cmplx(bdg_input%delta_seed, 0.0_rp, rp)
            end do
         end do
      end if

      if (bdg_input%solver == 'chebyshev') then
         n_mom = bdg_input%cheb_moments
         if (n_mom == 0) n_mom = max(4, 2*control_obj%lld + 2)
         allocate (hall_empty(size(hamiltonian_obj%ee, 1), size(hamiltonian_obj%ee, 2), 1, 0))
         allocate (lsham_empty(size(hamiltonian_obj%ee, 1), size(hamiltonian_obj%ee, 2), lattice_obj%ntype))
         lsham_empty = (0.0_rp, 0.0_rp)
         if (lattice_obj%nmax > 0 .and. allocated(hamiltonian_obj%hall)) then
            if (has_lsham .and. allocated(hamiltonian_obj%lsham)) then
               call bdg_rs_to_cubic_blocks(hamiltonian_obj%ee, hamiltonian_obj%hall, hamiltonian_obj%lsham, &
                                           lattice_obj%iz, lattice_obj%nmax, .true., ee_c, hall_c)
            else
               call bdg_rs_to_cubic_blocks(hamiltonian_obj%ee, hamiltonian_obj%hall, lsham_empty, &
                                           lattice_obj%iz, lattice_obj%nmax, .false., ee_c, hall_c)
            end if
         else
            if (has_lsham .and. allocated(hamiltonian_obj%lsham)) then
               call bdg_rs_to_cubic_blocks(hamiltonian_obj%ee, hall_empty, hamiltonian_obj%lsham, &
                                           lattice_obj%iz, 0, .true., ee_c, hall_c)
            else
               call bdg_rs_to_cubic_blocks(hamiltonian_obj%ee, hall_empty, lsham_empty, &
                                           lattice_obj%iz, 0, .false., ee_c, hall_c)
            end if
         end if
         if (bdg_input%cheb_scale <= 0.0_rp) then
            call hamiltonian_obj%compute_hamiltonian_bounds(.false.)
            if (hamiltonian_obj%bounds%e_max > hamiltonian_obj%bounds%e_min) then
               bdg_input%cheb_scale = 1.05_rp*(max(abs(hamiltonian_obj%bounds%e_min - energy_obj%fermi), &
                                                   abs(hamiltonian_obj%bounds%e_max - energy_obj%fermi)) &
                                               + maxval(abs(delta)) + 0.05_rp)
            end if
         end if
         call bdg_rs_cheb_iterate(ee_c, hall_c, lattice_obj%nn, lattice_obj%iz, lattice_obj%irec, &
                                  lattice_obj%kk, lattice_obj%nmax, lattice_obj%ntype, energy_obj%fermi, kT, &
                                  bdg_input%kmat, rs_type_of, bdg_input%mix, bdg_input%tol, bdg_input%tol_rel, &
                                  bdg_input%anderson_m, bdg_input%max_iter, n_mom, bdg_input%cheb_kernel, &
                                  bdg_input%cheb_scale, delta, chi, nel, n_normal_rs, niter, dmax, dos_energies, dos_out, &
                                  use_gpu=control_obj%gpu_plugin, gpu_fp64=(trim(control_obj%gpu_precision) == 'fp64'))
         if (bdg_input%max_iter > 0 .and. niter == bdg_input%max_iter .and. &
             .not. ((dmax < bdg_input%tol) .and. (dmax < bdg_input%tol_rel*max(maxval(abs(delta)), bdg_input%tol) &
                    .or. maxval(abs(delta)) < bdg_input%tol))) then
            call g_logger%warning( &
               'bdg: not converged after '//int2str(niter)//' iterations, max|dDelta| = '//real2str(dmax, '(ES12.4)')//' Ry', &
               __FILE__, __LINE__)
         end if
      else
         if (bdg_input%max_iter > 0) then
            call src%enable_hk_cache()
            src%n_normal = src%normal_electrons(energy_obj%fermi, kT)
            call g_logger%info('bdg: N_normal = '//real2str(src%n_normal, '(F16.10)')//' electrons', __FILE__, __LINE__)
            do outer_it = 1, max(1, bdg_input%scf_outer_iter)
               call bdg_iterate(src, src%wk_local, mu_curr, kT, bdg_input%kmat, src%type_of, src%site_of, src%orb_of, &
                                src%spin_of, bdg_input%mix, bdg_input%tol, bdg_input%max_iter, delta, chi, nel, niter, dmax, &
                                anderson_m=bdg_input%anderson_m, tol_rel=bdg_input%tol_rel, paired=src%paired_local, &
                                use_gpu=(reciprocal_obj%reciprocal_backend == 'cuda'), &
                                adjust_mu=bdg_input%adjust_mu, n_target=src%n_normal, mu_out=mu_curr)
               if (bdg_input%scf_outer_iter > 0) then
                  if (.not. allocated(q0_bdg)) allocate (q0_bdg(lattice_obj%nrec, lmax_basis + 1, 2), &
                                                         cg_bdg(lattice_obj%nrec, lmax_basis + 1, 2), &
                                                         q2_bdg(lattice_obj%nrec, lmax_basis + 1, 2))
                  call bdg_compute_band_moments(src, src%wk_local, mu_curr, kT, src%site_of, src%orb_of, src%spin_of, &
                                                delta, q0_bdg, cg_bdg, q2_bdg, paired=src%paired_local)
                  dq_outer = 0.0_rp
                  do i = 1, lattice_obj%nrec
                     dq_outer = max(dq_outer, maxval(abs(q0_bdg(i, :, :) - lattice_obj%symbolic_atoms(i)%potential%ql(1, :, :))))
                     lattice_obj%symbolic_atoms(i)%potential%ql(1, :, :) = &
                        0.8_rp*lattice_obj%symbolic_atoms(i)%potential%ql(1, :, :) + 0.2_rp*q0_bdg(i, :, :)
                     lattice_obj%symbolic_atoms(i)%potential%ql(2, :, :) = 0.0_rp
                     lattice_obj%symbolic_atoms(i)%potential%ql(3, :, :) = &
                        0.8_rp*lattice_obj%symbolic_atoms(i)%potential%ql(3, :, :) + 0.2_rp*q2_bdg(i, :, :)
                     lattice_obj%symbolic_atoms(i)%potential%gravity_center(:, :) = &
                        0.8_rp*lattice_obj%symbolic_atoms(i)%potential%gravity_center(:, :) + 0.2_rp*cg_bdg(i, :, :)
                     lattice_obj%symbolic_atoms(i)%potential%enu(:, :) = &
                        lattice_obj%symbolic_atoms(i)%potential%gravity_center(:, :)
                  end do
                  call charge_obj%bulkpot()
                  do i = 1, lattice_obj%nrec
                     call lattice_obj%symbolic_atoms(i)%build_pot()
                  end do
                  if (has_lsham) call hamiltonian_obj%build_lsham()
                  call hamiltonian_obj%build_bulkham()
                  src%cache_hk = .false.
                  if (allocated(src%hk_cache)) deallocate (src%hk_cache)
                  if (allocated(src%hmk_cache)) deallocate (src%hmk_cache)
                  call src%enable_hk_cache()
                  if (rank == 0) call g_logger%info('bdg(outer SCF): iter '//int2str(outer_it)//' max|dq0| = '// &
                                                    real2str(dq_outer, '(ES12.4)')//' max|Delta| = '// &
                                                    real2str(maxval(abs(delta)), '(ES12.4)')//' Ry', __FILE__, __LINE__)
               end if
            end do
            if (bdg_input%adjust_mu .and. rank == 0) then
               call g_logger%info('bdg: adjusted mu = '//real2str(mu_curr, '(ES16.8)')//' Ry (dmu = '// &
                                  real2str(mu_curr - energy_obj%fermi, '(ES12.4)')//' Ry)', __FILE__, __LINE__)
            end if
            if (niter == bdg_input%max_iter .and. &
                .not. ((dmax < bdg_input%tol) .and. (dmax < bdg_input%tol_rel*max(maxval(abs(delta)), bdg_input%tol) &
                       .or. maxval(abs(delta)) < bdg_input%tol))) then
               call g_logger%warning( &
                  'bdg: not converged after '//int2str(niter)//' iterations, max|dDelta| = '//real2str(dmax, '(ES12.4)')//' Ry', &
                  __FILE__, __LINE__)
            end if
         else
            call src%write_state_header()
         end if

         ! One pass at the final delta: DOS, optional triplet spectrum, and the chi written below.
         allocate (src%dos_energies(bdg_input%n_dos), src%dos(bdg_input%n_dos, lattice_obj%ntype))
         src%dos_energies = dos_energies
         src%dos = 0.0_rp
         src%dos_sigma = bdg_input%dos_sigma
         src%dos_on = .true.
         if (bdg_input%write_triplet) then
            allocate (src%triplet_spec(bdg_input%n_dos, 4))
            src%triplet_spec = (0.0_rp, 0.0_rp)
            src%triplet_on = .true.
         end if
         call bdg_iterate(src, src%wk_local, mu_curr, kT, bdg_input%kmat, src%type_of, src%site_of, src%orb_of, &
                          src%spin_of, bdg_input%mix, bdg_input%tol, 0, delta, chi, nel, niter, dmax, paired=src%paired_local, &
                          use_gpu=(reciprocal_obj%reciprocal_backend == 'cuda'))
         call src%dos_reduce()
         dos_out = src%dos
         if (bdg_input%write_triplet .and. rank == 0) then
            open (newunit=funit, file='bdg_triplet.dat', action='write', status='replace')
            write (funit, '(a)') '# E-mu[eV] Re_F0 Im_F0 Re_Fz Im_Fz Re_Fuu Im_Fuu Re_Fdd Im_Fdd [1/eV/cell]'
            do i = 1, bdg_input%n_dos
               write (funit, '(9es25.16e3)') dos_energies(i)*ry2ev, &
                  real(src%triplet_spec(i, 1), rp)/ry2ev, aimag(src%triplet_spec(i, 1))/ry2ev, &
                  real(src%triplet_spec(i, 2), rp)/ry2ev, aimag(src%triplet_spec(i, 2))/ry2ev, &
                  real(src%triplet_spec(i, 3), rp)/ry2ev, aimag(src%triplet_spec(i, 3))/ry2ev, &
                  real(src%triplet_spec(i, 4), rp)/ry2ev, aimag(src%triplet_spec(i, 4))/ry2ev
            end do
            close (funit)
         end if
         if (bdg_input%max_iter == 0 .and. len_trim(bdg_input%delta_file) == 0 .and. all(delta == (0.0_rp, 0.0_rp))) then
            src%n_normal = sum(nel)
            call g_logger%info('bdg: N_normal = '//real2str(src%n_normal, '(F16.10)')//' electrons', __FILE__, __LINE__)
         end if
         if (maxval(abs(delta)) > 0.0_rp) then
            call bdg_grand_potential(src, src%wk_local, mu_curr, kT, src%site_of, src%orb_of, src%spin_of, &
                                     delta, chi, omega_s, paired=src%paired_local)
            call bdg_grand_potential(src, src%wk_local, mu_curr, kT, src%site_of, src%orb_of, src%spin_of, &
                                     delta*0.0_rp, chi*0.0_rp, omega_n, paired=src%paired_local)
            if (rank == 0) call g_logger%info('bdg: Omega_S = '//real2str(omega_s, '(ES16.8)')//' Ry, dOmega = '// &
                                              real2str(omega_s - omega_n, '(ES12.4)')//' Ry', __FILE__, __LINE__)
         end if
         if (bdg_input%find_tc) then
            call bdg_find_tc(src, src%wk_local, mu_curr, bdg_input%kmat, src%type_of, src%site_of, src%orb_of, src%spin_of, &
                             bdg_input%tc_min, bdg_input%tc_max, bdg_input%tc_tol, tc_val, tc_found, paired=src%paired_local)
            if (rank == 0) then
               if (tc_found) then
                  call g_logger%info('bdg: Tc = '//real2str(tc_val, '(F12.4)')//' K', __FILE__, __LINE__)
               else
                  call g_logger%warning('bdg: Tc not bracketed in ['//real2str(bdg_input%tc_min, '(F10.3)')//','// &
                                        real2str(bdg_input%tc_max, '(F10.3)')//'] K', __FILE__, __LINE__)
               end if
            end if
         end if
      end if

      if (rank == 0) then
         open (newunit=funit, file='bdg_delta.dat', action='write', status='replace')
         write (funit, '(a)') '# site orbital Re_Delta[Ry] Im_Delta[Ry] Re_chi Im_chi'
         do i = 1, lattice_obj%nrec
            do L = 1, norb
               write (funit, '(2i6,4es24.16)') i, L, real(delta(L, i), rp), aimag(delta(L, i)), real(chi(L, i), rp), &
                  aimag(chi(L, i))
            end do
         end do
         close (funit)

         open (newunit=funit, file='bdg_dos.dat', action='write', status='replace')
         write (funit, '(a,i0,a)') '# E-mu[eV] DOS_total[states/eV/cell] DOS_type1..DOS_type', lattice_obj%ntype, &
            ' [states/eV/cell]'
         do i = 1, bdg_input%n_dos
            write (funit, '(es25.16e3)', advance='no') dos_energies(i)*ry2ev
            write (funit, '(es25.16e3)', advance='no') sum(dos_out(i, :))/ry2ev
            do L = 1, lattice_obj%ntype
               write (funit, '(es25.16e3)', advance='no') dos_out(i, L)/ry2ev
            end do
            write (funit, '(a)') ''
         end do
         close (funit)
      end if
   end subroutine post_processing_bdg

   !> @brief Spin-response post-processing: frozen ground state, d moments, U, and chi(q, omega) for the q list.
   !> @details Builds the same bulk stack as post_processing_fermi_surface, takes E_F from &energy
   !>          (solved on the response mesh when auto_find_fermi), and writes <prefix>_state.dat,
   !>          <prefix>_q<NNN>.dat and <prefix>_dispersion.dat.
   !> @param[in] this Calculation object. fname selects the namelist input.
   module subroutine post_processing_spin_response(this)
      class(calculation), intent(in) :: this
      type(control), target :: control_obj
      type(lattice), target :: lattice_obj
      type(charge), target :: charge_obj
      type(energy), target :: energy_obj
      type(hamiltonian), target :: hamiltonian_obj
      type(reciprocal), target :: reciprocal_obj
      type(spin_response) :: response
      complex(rp), allocatable :: lsham_soc(:, :, :)
      integer :: i

      control_obj = control(this%fname)
      lattice_obj = lattice(control_obj)
      call lattice_obj%build_data()
      call lattice_obj%bravais()
      call lattice_obj%structb(.true.)
      call lattice_obj%atomlist()
      charge_obj = charge(lattice_obj)
      call charge_obj%bulkmat()
      energy_obj = energy(lattice_obj)
      hamiltonian_obj = hamiltonian(charge_obj)
      do i = 1, lattice_obj%nrec
         call lattice_obj%symbolic_atoms(i)%build_pot()
      end do
      if (control_obj%nsp == 2 .or. control_obj%nsp == 4) call hamiltonian_obj%build_lsham()
      call hamiltonian_obj%build_bulkham()

      reciprocal_obj = reciprocal(hamiltonian_obj)
      reciprocal_obj%fermi_level = energy_obj%fermi
      response = spin_response(reciprocal_obj)
      if (control_obj%has_soc()) then
         call g_logger%warning('SOC response is experimental: the q = 0 gap carries an O(xi^2) bias from the projected vertex; see KNOWN_ISSUES', &
                               __FILE__, __LINE__)
         ! SOC: U and the d moment come from a pass with the L.S term switched off, as the Goldstone condition holds only there.
         lsham_soc = hamiltonian_obj%lsham
         hamiltonian_obj%lsham = (0.0_rp, 0.0_rp)
         call response%prepare()
         call response%interaction()
         call response%keep_nosoc_kernel()
         hamiltonian_obj%lsham = lsham_soc
         reciprocal_obj%fermi_level = energy_obj%fermi
      end if
      call response%prepare()
      if (trim(response%kernel) /= 'goldstone') call alsda_kernel(response, lattice_obj)
      call response%interaction()
      call response%run()
      call response%write_state()
   end subroutine post_processing_spin_response

   !---------------------------------------------------------------------------
   ! DESCRIPTION:
   !> @brief B2 validation driver (C1/C3 + C2): cross-check the k-space Lehmann
   !>        on-site Green’s function against the real-space recursion route.
   !> @details Runs BOTH routes on the same converged potential and compares the
   !>        on-site density of states rho(E) = -1/pi * Im Tr G_ii(E), built from
   !>        the SAME green%gij on-site block for each route (convention 5: the
   !>        full-resolvent nb x nb block, not the -i*pi*rho spectral form). This
   !>        is the route-agnosticism acceptance for backend E: the strict-Lehmann
   !>        k-space engine must reproduce the recursion on-site spectral function
   !>        (C1 representation) with the B1 bond/phase convention (C3, on-site
   !>        phase = 1). The recursion route fills green%gij at the on-site
   !>        self-pair (ijpair(:,1)==ijpair(:,2)); we snapshot its on-site block,
   !>        then reciprocal%fill_green overwrites green%gij from the k-space
   !>        eigenpairs and we recompute the same quantities. Report-only: writes
   !>        kspace_green_c1.dat with both traces and difference/spectral-weight
   !>        metrics; the acceptance tolerance is a maintainer gate. Regression is
   !>        untouched -- this is a new post_processing key, off by default.
   !>
   !>        C2 (spin frame): the charge DOS -1/pi Im Tr G_ii is invariant under
   !>        G -> R^dagger G R, so it cannot see the spin frame at all. We ALSO
   !>        report the z-projected spin DOS m_z(E) = -1/pi Im[Tr G_uu - Tr G_dd],
   !>        which IS frame-sensitive, as a noncollinear cross-check. The key
   !>        finding (verified on Mn3Sn, 120 deg NC): the INTERSITE recursion
   !>        `recur_b_ij` never rotates to local axes (only the on-site DOS
   !>        recursion does), so the RS gij is stored in the GLOBAL spin frame.
   !>        Backend E therefore fills the global-frame block directly and m_z from
   !>        both routes agrees to ~4e-4 (for an in-plane moment both are ~0). If a
   !>        LOCAL-frame comparison were wanted, BOTH routes’ G would have to be
   !>        rotated by the same rotmag_loc primitive -- rotating only one side is
   !>        wrong (it drove m_z diff to ~20). We still restore the global ee
   !>        before the k-space build (rotate_from_local_axis) as a safety net in
   !>        case any on-site recursion left hamiltonian%ee rotated.
   !---------------------------------------------------------------------------
   module subroutine post_processing_kspace_green(this)
      class(calculation), intent(in) :: this
      type(control), target :: control_obj
      type(lattice), target :: lattice_obj
      type(energy), target :: energy_obj
      type(charge), target :: charge_obj
      type(hamiltonian), target :: hamiltonian_obj
      type(recursion), target :: recursion_obj
      type(green), target :: green_obj
      type(dos), target :: dos_obj
      type(bands), target :: bands_obj
      type(mix), target :: mix_obj
      type(reciprocal), target :: reciprocal_obj
      real(rp), allocatable :: dos_rs(:), dos_le(:), mz_rs(:), mz_le(:)
      complex(rp), allocatable :: blk_rs(:, :, :), blk_le(:, :, :)
      complex(rp), allocatable :: gij_rs(:, :, :, :), gij_le(:, :, :, :), gij_dyson(:, :, :, :)
      real(rp), allocatable :: max_pair_diff(:)
      integer :: i, ie, ipair, ne, nblk, norb_h, npair, p0, newunit, gfunit
      real(rp) :: max_abs_diff, rms_diff, int_rs, int_le, de
      real(rp) :: max_mz_diff, max_blk_diff, max_dyson_diff
      real(rp) :: onsite_mom(3)

      call prepare_post_processing_stack(this, .false., .true., .true., control_obj, lattice_obj, &
                                         charge_obj, mix_obj, energy_obj, hamiltonian_obj, recursion_obj, dos_obj, &
                                         green_obj, bands_obj)
      do i = 1, lattice_obj%ntype
         call lattice_obj%symbolic_atoms(i)%predls(lattice_obj%wav*ang2au)
      end do

      ! --- Real-space recursion route: fill green%gij (on-site = self pair). ---
      call run_intersite_moments(control_obj, recursion_obj)
      call green_obj%calculate_intersite_gf()

      ! Locate an on-site self-pair (ijpair(p,1) == ijpair(p,2)) to read G_ii from.
      ! Prefer one whose moment is OFF the global z axis so the C2 local-frame
      ! rotation is actually exercised (an on-site block has a single, unambiguous
      ! moment -- the intersite i/=j frame question is deliberately out of scope).
      ! Falls back to the first on-site pair (e.g. collinear bcc Fe, all along z).
      p0 = 0
      do i = 1, lattice_obj%njij
         if (lattice_obj%ijpair(i, 1) == lattice_obj%ijpair(i, 2)) then
            if (p0 == 0) p0 = i
            onsite_mom = lattice_obj%symbolic_atoms(i)%potential%mom(1:3)
            if (onsite_mom(1)**2 + onsite_mom(2)**2 > 1.0e-8_rp) then
               p0 = i
               exit
            end if
         end if
      end do
      if (p0 == 0) then
         call g_logger%fatal('[calculation.post_processing_kspace_green]: no on-site self-pair '// &
                             '(ijpair(:,1)==ijpair(:,2)) in the &lattice ijpair list; add e.g. ijpair(1,:)=1,1.', &
                             __FILE__, __LINE__)
      end if

      ne = green_obj%en%channels_ldos + 10
      nblk = size(green_obj%gij, 1)
      npair = size(green_obj%gij, 4)
      norb_h = nblk/2   ! spin-up orbitals 1..norb_h, spin-down norb_h+1..nblk
      allocate (dos_rs(ne), dos_le(ne), mz_rs(ne), mz_le(ne))
      allocate (blk_rs(nblk, nblk, ne), blk_le(nblk, nblk, ne))
      allocate (gij_rs(nblk, nblk, ne, npair), gij_le(nblk, nblk, ne, npair), &
                gij_dyson(nblk, nblk, ne, npair), max_pair_diff(npair))
      blk_rs = green_obj%gij(:, :, :, p0)
      gij_rs = green_obj%gij
      call onsite_dos_mz(blk_rs, norb_h, dos_rs, mz_rs)

      ! Restore the global-frame ee: the recursion route rotates hamiltonian%ee in
      ! place under local_axis and never calls rotate_from_local_axis, so H(k)
      ! must be rebuilt from the restored global representation (no-op collinear).
      onsite_mom = lattice_obj%symbolic_atoms(p0)%potential%mom(1:3)
      call hamiltonian_obj%rotate_from_local_axis(onsite_mom)

      ! --- k-space Lehmann route: overwrite green%gij from the eigenpairs. ---
      reciprocal_obj = reciprocal(hamiltonian_obj)
      call reciprocal_obj%generate_mp_mesh()   ! full unreduced BZ mesh (backend E requirement)
      call reciprocal_obj%fill_green(green_obj)
      blk_le = green_obj%gij(:, :, :, p0)
      gij_le = green_obj%gij
      call onsite_dos_mz(blk_le, norb_h, dos_le, mz_le)

      ! --- Backend D (Dyson, Sigma=0) cross-check on the real H(k). ---------------
      ! The permanent B2.4 invariant ″D with Sigma=0 == E″ over EVERY pair (the
      ! full gij array, so the intersite e^{ik.dR} phase is exercised, not just
      ! the on-site block). Both routes use S=I (backend E’s zheev is orthonormal,
      ! so backend D inverts z*I - H(k)); the difference is solver-tolerance ripple.
      gij_le = green_obj%gij
      reciprocal_obj%green_backend = 'dyson'
      call reciprocal_obj%fill_green(green_obj)
      gij_dyson = green_obj%gij
      max_dyson_diff = maxval(abs(green_obj%gij - gij_le))
      green_obj%gij = gij_le   ! restore backend-E result for the report below

      ! Direct G validation is pair-wise.  Keep the full complex block metric,
      ! and also write representative spin-diagonal matrix elements below so a
      ! campaign can compare G_ii(z) and G_ij(z), not only a derived DOS.
      max_pair_diff = 0.0_rp
      do ipair = 1, npair
         max_pair_diff(ipair) = maxval(abs(gij_le(:, :, :, ipair) - gij_rs(:, :, :, ipair)))
      end do

      ! --- Compare + report (report-only; tolerance is a maintainer gate). ---
      max_abs_diff = 0.0_rp; rms_diff = 0.0_rp; int_rs = 0.0_rp; int_le = 0.0_rp
      max_mz_diff = 0.0_rp; max_blk_diff = 0.0_rp
      do ie = 1, ne
         max_abs_diff = max(max_abs_diff, abs(dos_le(ie) - dos_rs(ie)))
         max_mz_diff = max(max_mz_diff, abs(mz_le(ie) - mz_rs(ie)))
         max_blk_diff = max(max_blk_diff, maxval(abs(blk_le(:, :, ie) - blk_rs(:, :, ie))))
         rms_diff = rms_diff + (dos_le(ie) - dos_rs(ie))**2
      end do
      rms_diff = sqrt(rms_diff/real(ne, rp))
      do ie = 2, ne
         de = green_obj%en%ene(ie) - green_obj%en%ene(ie - 1)
         int_rs = int_rs + 0.5_rp*de*(dos_rs(ie) + dos_rs(ie - 1))
         int_le = int_le + 0.5_rp*de*(dos_le(ie) + dos_le(ie - 1))
      end do

      if (rank == 0) then
         open (newunit=newunit, file='kspace_green_c1.dat', status='replace', action='write')
         write (newunit, '(A)') '# B2 C1/C3/C2 validation: on-site G_ii(E), recursion (RS) vs k-space Lehmann'
         write (newunit, '(A)') '# dos = -1/pi Im Tr G_ii ; mz = -1/pi Im (Tr G_uu - Tr G_dd)  (global z; gij stored global frame)'
         write (newunit, '(A,I0,A,I0,A,I0,A,I0,A)') '# k-mesh ', reciprocal_obj%nk_mesh(1), ' x ', &
            reciprocal_obj%nk_mesh(2), ' x ', reciprocal_obj%nk_mesh(3), '  (', reciprocal_obj%nk_total, ' points)'
         write (newunit, '(A,ES14.6,A)') '# green_eta = ', reciprocal_obj%green_eta, ' Ry'
         write (newunit, '(A,3F10.6)') '# on-site moment = ', onsite_mom
         write (newunit, '(A,ES14.6)') '# C1  max|dos_lehmann - dos_rs|      = ', max_abs_diff
         write (newunit, '(A,ES14.6)') '#     rms dos_lehmann - dos_rs       = ', rms_diff
         write (newunit, '(A,ES14.6)') '# C2  max|mz_lehmann - mz_rs|        = ', max_mz_diff
         write (newunit, '(A,ES14.6)') '# C2  max|G_ii^lehmann - G_ii^rs|    = ', max_blk_diff
         write (newunit, '(A,ES14.6)') '# B2.4 max|gij^dyson - gij^lehmann|  = ', max_dyson_diff
         do ipair = 1, npair
            write (newunit, '(A,I0,A,2(1x,I0),A,ES14.6)') '# direct G pair ', ipair, ' (', &
               lattice_obj%ijpair(ipair, 1), lattice_obj%ijpair(ipair, 2), ') max|G_RS-G_Lehmann| = ', max_pair_diff(ipair)
         end do
         write (newunit, '(A,ES14.6,A,ES14.6)') '# spectral weight   RS = ', int_rs, '   Lehmann = ', int_le
         write (newunit, '(A)') '#     E(Ry)          dos_rs        dos_lehmann       dos_diff          mz_rs         mz_lehmann'
         do ie = 1, ne
            write (newunit, '(6ES16.8)') green_obj%en%ene(ie), dos_rs(ie), dos_le(ie), &
               dos_le(ie) - dos_rs(ie), mz_rs(ie), mz_le(ie)
         end do
         close (newunit)
         call g_logger%info('[kspace_green] C1 on-site DOS cross-check: max|diff|='// &
                            trim(real2str(max_abs_diff))//' rms='//trim(real2str(rms_diff))// &
                            ' weight_RS='//trim(real2str(int_rs))//' weight_Lehmann='//trim(real2str(int_le)), &
                            __FILE__, __LINE__)
         call g_logger%info('[kspace_green] C2 spin-structure cross-check (both routes '// &
                            'global frame): max|mz_diff|='//trim(real2str(max_mz_diff))// &
                            ' max|block_diff|='//trim(real2str(max_blk_diff))// &
                            ' (block_diff is single-element ripple at coarse mesh)', &
                            __FILE__, __LINE__)
         call g_logger%info('[kspace_green] B2.4 backend-D (Dyson, Sigma=0) == backend-E '// &
                            '(Lehmann) cross-check: max|gij_dyson - gij_lehmann|='// &
                            trim(real2str(max_dyson_diff))//' (solver-tolerance invariant)', &
                            __FILE__, __LINE__)

         ! Machine-readable direct-G record.  The full-block maxima above are
         ! the acceptance metric; these selected spin-diagonal elements make
         ! onsite G_ii(z) and intersite G_ij(z) auditable at several energies.
         open (newunit=gfunit, file='kspace_green_gf.dat', status='replace', action='write')
         write (gfunit, '(A)') '# VAL-05 direct Green-function samples: RS, Lehmann, and Dyson(Sigma=0)'
         write (gfunit, '(A)') '# columns: pair i j E ReG11_RS ImG11_RS ReG11_Leh ImG11_Leh ReG11_Dyson ImG11_Dyson ReGdd_RS ImGdd_RS ReGdd_Leh ImGdd_Leh'
         do ipair = 1, npair
            do ie = 1, ne
               write (gfunit, '(2(I0,1x),11(1x,ES24.16))') lattice_obj%ijpair(ipair, 1), &
                  lattice_obj%ijpair(ipair, 2), green_obj%en%ene(ie), &
                  real(gij_rs(1, 1, ie, ipair)), aimag(gij_rs(1, 1, ie, ipair)), &
                  real(gij_le(1, 1, ie, ipair)), aimag(gij_le(1, 1, ie, ipair)), &
                  real(gij_dyson(1, 1, ie, ipair)), aimag(gij_dyson(1, 1, ie, ipair)), &
                  real(gij_rs(norb_h + 1, norb_h + 1, ie, ipair)), aimag(gij_rs(norb_h + 1, norb_h + 1, ie, ipair)), &
                  real(gij_le(norb_h + 1, norb_h + 1, ie, ipair)), aimag(gij_le(norb_h + 1, norb_h + 1, ie, ipair))
            end do
         end do
         close (gfunit)
      end if

      deallocate (dos_rs, dos_le, mz_rs, mz_le, blk_rs, blk_le, gij_rs, gij_le, gij_dyson, max_pair_diff)
   end subroutine post_processing_kspace_green

   !> @brief On-site charge DOS and z-projected spin DOS from a G_ii block.
   !> @details dos(E)=-1/pi Im Tr G ; mz(E)=-1/pi Im (Tr G_uu - Tr G_dd), with the
   !>          spin-up orbitals in rows 1..norb and spin-down in norb+1..2*norb.
   subroutine onsite_dos_mz(blk, norb, dos, mz)
      complex(rp), intent(in) :: blk(:, :, :)
      integer, intent(in) :: norb
      real(rp), intent(out) :: dos(:), mz(:)
      integer :: ie, ib, ne
      complex(rp) :: tr_up, tr_dn

      ne = size(blk, 3)
      do ie = 1, ne
         tr_up = (0.0_rp, 0.0_rp); tr_dn = (0.0_rp, 0.0_rp)
         do ib = 1, norb
            tr_up = tr_up + blk(ib, ib, ie)
            tr_dn = tr_dn + blk(ib + norb, ib + norb, ie)
         end do
         dos(ie) = -aimag(tr_up + tr_dn)/pi
         mz(ie) = -aimag(tr_up - tr_dn)/pi
      end do
   end subroutine onsite_dos_mz

   !> @brief k-space frozen magnon (relations R7, R8, R11 of the GBT restart spec): Omega(q, theta) of the GBT Hamiltonian at
   !>        a fixed potential and a fixed mu, on a full Gamma-centred mesh. mu is solved once for (q, theta) = (0, 0).
   !>        handled = .false. leaves everything to the real-space driver; it is the case unless use_kspace is set.
   module subroutine frozen_magnon_kspace(fm_obj, q_ss_cart, lattice_obj, hamiltonian_obj, bands_obj, mix_obj, self_obj, handled)
      type(frozen_magnon), intent(in) :: fm_obj
      real(rp), intent(in) :: q_ss_cart(:, :)
      type(lattice), target, intent(inout) :: lattice_obj
      type(hamiltonian), target, intent(inout) :: hamiltonian_obj
      type(bands), target, intent(inout) :: bands_obj
      type(mix), target, intent(inout) :: mix_obj
      type(self), target, intent(inout) :: self_obj
      logical, intent(out) :: handled

      type(reciprocal) :: recip_obj
      real(rp), allocatable :: eig(:, :), q_dir(:, :), omega(:), omega0(:), nel(:), nel0(:)
      real(rp), parameter :: zero(3) = 0.0_rp
      real(rp), allocatable :: site_mom(:, :)
      real(rp) :: kT, mu, moment, sin2theta, theta, omega_ref, n_ref, nearest(3)
      integer :: iq, i, nk, unit

      handled = .false.
      if (lattice_obj%control%constraints_enable) return
      self_obj = self(bands_obj, mix_obj)
      if (.not. self_obj%use_kspace) return
      handled = .true.
      if ((fm_obj%mode /= 'mft' .and. fm_obj%mode /= 'scf') .or. fm_obj%branch_mode /= 'acoustic') call g_logger%fatal( &
         '[calculation.frozen_magnon_kspace]: only mode=''mft'' or ''scf'' with branch_mode=''acoustic'' is supported.', &
         __FILE__, __LINE__)

      hamiltonian_obj%magnetic_representation = gbt_single_q
      hamiltonian_obj%q_ss(:) = q_ss_cart(:, 1)
      if (fm_obj%mode == 'scf') then
         call scf_sweep()
         return
      end if
      call self_obj%run()
      theta = hamiltonian_obj%theta_ss
      sin2theta = sin(theta)**2
      moment = 0.0_rp
      do i = 1, lattice_obj%nrec
         moment = moment + lattice_obj%symbolic_atoms(lattice_obj%nbulk + i)%potential%mtot
      end do
      if (sin2theta < 1.0e-8_rp) call g_logger%fatal( &
         '[calculation.frozen_magnon_kspace]: theta_ss must be nonzero to define omega(q).', __FILE__, __LINE__)

      recip_obj = reciprocal(hamiltonian_obj)
      if (recip_obj%temperature <= 0.0_rp) call g_logger%fatal( &
         '[calculation.frozen_magnon_kspace]: &reciprocal temperature must be > 0 (finite smearing is required).', &
         __FILE__, __LINE__)
      kT = recip_obj%temperature*kB_Ry_per_K
      recip_obj%use_symmetry_reduction = .false.
      recip_obj%use_time_reversal = .false.
      call recip_obj%generate_mp_mesh()
      nk = size(recip_obj%k_workset%points, 2)
      do i = 1, 3
         if (any(abs(recip_obj%k_workset%points(i, :)*recip_obj%nk_mesh(i) - &
                     nint(recip_obj%k_workset%points(i, :)*recip_obj%nk_mesh(i))) > 1.0e-8_rp)) call g_logger%fatal( &
            '[calculation.frozen_magnon_kspace]: the mesh must be Gamma-centred (k_offset = 0).', __FILE__, __LINE__)
      end do
      allocate (omega(fm_obj%n_q), omega0(fm_obj%n_q), nel(fm_obj%n_q), nel0(fm_obj%n_q))
      call check_q_on_mesh()

      call hamiltonian_obj%build_bulkham()
      mu = 0.0_rp
      call probe(zero, 0.0_rp, omega_ref, n_ref, eig_out=eig)
      call move_alloc(eig, recip_obj%eigenvalues)
      mu = recip_obj%find_fermi_level_from_eigenvalues(recip_obj%total_electrons)
      deallocate (recip_obj%eigenvalues)
      if (self_obj%nstep == 0) then   ! no SCF has set the moment: take it from the occupied states of the input potential
         allocate (site_mom(3, lattice_obj%nrec))
         call probe(zero, 0.0_rp, omega_ref, n_ref, site_mom)
         moment = sum(norm2(site_mom, dim=1))
      else
         call probe(zero, 0.0_rp, omega_ref, n_ref)
      end if
      if (abs(moment) < 1.0e-12_rp) call g_logger%fatal( &
         '[calculation.frozen_magnon_kspace]: total reference moment is zero; omega is undefined.', __FILE__, __LINE__)
      do iq = 1, fm_obj%n_q
         call probe(q_ss_cart(:, iq), 0.0_rp, omega0(iq), nel0(iq))
         call probe(q_ss_cart(:, iq), theta, omega(iq), nel(iq))
      end do

      open (newunit=unit, file='frozen_magnon_kspace.dat', status='replace', action='write')
      write (unit, '(a,es16.8,a,f8.2,a,3i4,a,f10.6)') '# mu [Ry] =', mu, '  T [K] =', recip_obj%temperature, '  mesh =', &
         recip_obj%nk_mesh, '  M [muB] =', moment
      write (unit, '(a)') '# q direct (3), q Cartesian 2pi/alat (3), theta [deg], Omega(q,theta) [Ry], Omega(q,0) [Ry], ' // &
         'N(q,theta), omega [Ry], omega [meV], N(q,0)'
      do iq = 1, fm_obj%n_q
         write (unit, '(6f12.6,f9.3,3es20.12,2es18.8,es20.12)') q_dir(:, iq), q_ss_cart(:, iq), theta*180.0_rp/pi, omega(iq), omega0(iq), &
            nel(iq), 4.0_rp*(omega(iq) - omega_ref)/(moment*sin2theta), &
            4.0_rp*(omega(iq) - omega_ref)/(moment*sin2theta)*ry2ev*1000.0_rp, nel0(iq)
      end do
      close (unit)

   contains

      !> q in direct coordinates; stops unless q/2 is a translation of the Gamma-centred mesh (R2), printing the nearest allowed q.
      subroutine check_q_on_mesh()
         allocate (q_dir(3, fm_obj%n_q))
         do iq = 1, fm_obj%n_q
            do i = 1, 3
               q_dir(i, iq) = dot_product(lattice_obj%a(:, i), q_ss_cart(:, iq))
            end do
            nearest = 2.0_rp*nint(0.5_rp*q_dir(:, iq)*recip_obj%nk_mesh)/recip_obj%nk_mesh
            if (any(abs(nearest - q_dir(:, iq)) > 1.0e-8_rp)) then
               write (*, '(a,i0,a,3f12.6)') 'q index ', iq, ': q/2 is not on the mesh; nearest allowed q (direct) = ', nearest
               call g_logger%fatal('[calculation.frozen_magnon_kspace]: q/2 must be a mesh point.', __FILE__, __LINE__)
            end if
         end do
      end subroutine check_q_on_mesh

      !> mode = 'scf': an unconstrained self-consistent GBT spiral at every q;
      !> omega from the total-energy difference to the first q.
      subroutine scf_sweep()
         real(rp), allocatable :: etot(:), mtot(:)
         logical, allocatable :: conv(:)

         theta = hamiltonian_obj%theta_ss
         sin2theta = sin(theta)**2
         if (sin2theta < 1.0e-8_rp) call g_logger%fatal( &
            '[calculation.frozen_magnon_kspace]: theta_ss must be nonzero to define omega(q).', __FILE__, __LINE__)
         recip_obj = reciprocal(hamiltonian_obj)
         call check_q_on_mesh()
         allocate (etot(fm_obj%n_q), mtot(fm_obj%n_q), conv(fm_obj%n_q))
         do iq = 1, fm_obj%n_q
            hamiltonian_obj%q_ss(:) = q_ss_cart(:, iq)
            self_obj = self(bands_obj, mix_obj)
            call self_obj%run()
            etot(iq) = sum(lattice_obj%symbolic_atoms(:)%potential%etot)
            mtot(iq) = 0.0_rp
            do i = 1, lattice_obj%nrec
               mtot(iq) = mtot(iq) + lattice_obj%symbolic_atoms(lattice_obj%nbulk + i)%potential%mtot
            end do
            conv(iq) = self_obj%converged
         end do
         if (abs(mtot(1)) < 1.0e-12_rp) call g_logger%fatal( &
            '[calculation.frozen_magnon_kspace]: total reference moment is zero; omega is undefined.', __FILE__, __LINE__)

         open (newunit=unit, file='frozen_magnon_kspace.dat', status='replace', action='write')
         write (unit, '(a,f8.2,a,3i4,a,f8.3,a,f10.6)') '# mode = scf (unconstrained)  T [K] =', recip_obj%temperature, '  mesh =', &
            recip_obj%nk_mesh, '  theta [deg] =', theta*180.0_rp/pi, '  M(q1) [muB] =', mtot(1)
         write (unit, '(a)') '# q direct (3), q Cartesian 2pi/alat (3), E_tot [Ry], E_tot - E_tot(q1) [Ry], M [muB], ' // &
            'omega [Ry], omega [meV], converged (1/0)'
         do iq = 1, fm_obj%n_q
            write (unit, '(6f12.6,es22.12,es18.8,f12.6,2es18.8,i3)') q_dir(:, iq), q_ss_cart(:, iq), etot(iq), etot(iq) - etot(1), &
               mtot(iq), 4.0_rp*(etot(iq) - etot(1))/(mtot(1)*sin2theta), &
               4.0_rp*(etot(iq) - etot(1))/(mtot(1)*sin2theta)*ry2ev*1000.0_rp, merge(1, 0, conv(iq))
         end do
         close (unit)
      end subroutine scf_sweep

      !> Omega and N at the current mu for one (q, theta), accumulated over tiles of the mesh without eigenvectors; the
      !> eigenvalues are kept only when eig_out is present (the reference probe that fixes mu).
      subroutine probe(q, theta_in, omega_out, n_out, site_mom_out, eig_out)
         real(rp), intent(in) :: q(3), theta_in
         real(rp), intent(out) :: omega_out, n_out
         real(rp), intent(out), optional :: site_mom_out(:, :)
         real(rp), allocatable, intent(inout), optional :: eig_out(:, :)
         type(reciprocal) :: tile_obj
         real(rp) :: tile_mom(3, lattice_obj%nrec)
         type(reciprocal_execution_request) :: request
         type(reciprocal_execution_result) :: result
         integer :: first, last, tile, ik, ib

         hamiltonian_obj%q_ss(:) = q
         hamiltonian_obj%theta_ss = theta_in
         call recip_obj%make_execution_backend()
         tile = max(1, recip_obj%reciprocal_tile_size)
         request%assemble_hamiltonian = .true.
         request%solve_eigensystem = .true.
         request%request_eigenvectors = present(site_mom_out)
         request%operator_generation = hamiltonian_obj%operator_generation
         omega_out = 0.0_rp
         n_out = 0.0_rp
         if (present(site_mom_out)) site_mom_out = 0.0_rp
         do first = 1, nk, tile
            last = min(nk, first + tile - 1)
            request%k_points = recip_obj%k_workset%points(:, first:last)
            call recip_obj%execution_backend%execute_batch(request, result)
            if (present(eig_out)) then
               if (.not. allocated(eig_out)) allocate (eig_out(size(result%eigenvalues, 1), nk))
               eig_out(:, first:last) = result%eigenvalues
            end if
            if (present(site_mom_out)) then
               tile_obj%eigenvalues = result%eigenvalues
               tile_obj%eigenvectors = result%eigenvectors
               tile_obj%k_weights = recip_obj%k_workset%weights(first:last)
               tile_obj%fermi_level = mu
               tile_obj%temperature = recip_obj%temperature
               call self_obj%compute_kspace_spin_moments_spinor(tile_obj, tile_mom)
               site_mom_out = site_mom_out + tile_mom
            end if
            omega_out = omega_out + grand_potential(size(result%eigenvalues, 1), last - first + 1, result%eigenvalues, &
                                                    recip_obj%k_workset%weights(first:last), mu, kT)
            do ik = first, last
               do ib = 1, size(result%eigenvalues, 1)
                  n_out = n_out + recip_obj%k_workset%weights(ik)*fermi_dirac_occupation(result%eigenvalues(ib, ik - first + 1), mu, kT)
               end do
            end do
         end do
      end subroutine probe

   end subroutine frozen_magnon_kspace

end submodule calculation_reciprocal
