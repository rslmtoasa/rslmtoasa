submodule(recursion_mod) recursion_chebyshev

   use spectrum_bounds_mod, only: check_cheb_moments, normalize_bounds_algorithm, apply_bounds_scaling, &
                                  lanczos_extremes, lanczos_bound_steps

contains

   !> @brief Dispatch Chebyshev moment generation to the configured CPU backend.
   !> @details Builds moments mu_n = <psi0|T_n((H-b)/a)|psi0> for the real-space
   !>          Chebyshev SCF and DOS workflows. The selector honors the requested
   !>          fast, batched, MKL, or legacy backend, with a fallback to legacy for
   !>          HOH on the BSR-based kernels.
   !> @param[inout] this Recursion object; may populate ccor operator work arrays.
   !> @param[in] psi0 Starting block state, stored site-major as (nb,nb,nsite).
   !> @param[in] lld Number of Chebyshev recursion steps requested.
   !> @param[in] a Hamiltonian scaling half-width.
   !> @param[in] b Hamiltonian scaling center.
   !> @param[inout] mu Moment tensor (nb,nb,nmoment) for one starting state.
   !> @note Logs the selected backend and may reuse fast-kernel caches.
   module subroutine cheb_moments_cpu(this, psi0, lld, a, b, mu)
      class(recursion), intent(inout) :: this
      complex(rp), intent(in) :: psi0(:, :, :)
      integer, intent(in) :: lld
      real(rp), intent(in) :: a, b
      complex(rp), intent(inout) :: mu(:, :, :)
      character(len=:), allocatable :: backend
      character(len=256) :: msg

      backend = trim(this%control%cheb_backend)

      ! 'fast_dp' is the fp64 selector for the block (Haydock) fast kernels; the
      ! Chebyshev fast kernel is single precision only, so 'fast_dp' runs the
      ! double-precision loops of 'legacy'.
      if (backend == 'fast_dp') backend = 'legacy'

      ! The orthogonalisation (hoh) term is now supported natively by the 'fast'
      ! kernel via a genuine two-sweep apply (h*x then eeo*(h*x)), mirroring the
      ! legacy recursion. The BSR-based kernels (batched / mkl_batch / mkl_sparse)
      ! do not yet carry the second sweep, so fall those back to legacy when hoh
      ! is active. 'legacy' stays available as an explicit choice.
      if (this%hamiltonian%hoh .and. backend /= 'fast' .and. backend /= 'legacy') then
         backend = 'legacy'
      end if
      ! With hoh, ccor_2c enters the fast kernel as an extra additive term and
      ! is not folded into h, so the folded ee_ccor_work blocks are for no-hoh only.
      if (this%hamiltonian%ccor_2c .and. .not. this%hamiltonian%hoh .and. backend /= 'legacy') &
         call ensure_ccor_operator_blocks(this)
      msg = 'Chebyshev moment driver backend: '//backend
      !print *, msg
      call g_logger%info(msg, __FILE__, __LINE__)
      if (this%hamiltonian%ccor_2c .and. .not. this%hamiltonian%hoh .and. backend /= 'legacy') then
         associate(ee_op => this%ee_ccor_work, hall_op => this%hall_ccor_work)
            call dispatch_cheb_backend(ee_op, hall_op)
         end associate
      else
         associate(ee_op => this%hamiltonian%ee, hall_op => this%hamiltonian%hall)
            call dispatch_cheb_backend(ee_op, hall_op)
         end associate
      end if

   contains

      subroutine dispatch_cheb_backend(ee_op, hall_op)
         complex(rp), intent(in), contiguous :: ee_op(:, :, :, :), hall_op(:, :, :, :)

         select case (backend)
         case ('fast')
            if (this%hamiltonian%hoh .and. this%hamiltonian%ccor_2c) then
               call cheb_moments_fast(psi0, this%hamiltonian%ee, this%hamiltonian%hall, &
                  this%hamiltonian%lsham, this%lattice%nn, this%lattice%iz, this%lattice%kk, &
                  nb, size(this%lattice%nn, 2), this%lattice%ntype, this%lattice%nmax, &
                  lld, a, b, mu, hoh=.true., eeo=this%hamiltonian%eeo, &
                  hallo=this%hamiltonian%hallo, enim=this%hamiltonian%enim, &
                  eecc=this%hamiltonian%eecc, hallcc=this%hamiltonian%hallcc)
            else if (this%hamiltonian%hoh) then
               call cheb_moments_fast(psi0, this%hamiltonian%ee, this%hamiltonian%hall, &
                  this%hamiltonian%lsham, this%lattice%nn, this%lattice%iz, this%lattice%kk, &
                  nb, size(this%lattice%nn, 2), this%lattice%ntype, this%lattice%nmax, &
                  lld, a, b, mu, hoh=.true., eeo=this%hamiltonian%eeo, &
                  hallo=this%hamiltonian%hallo, enim=this%hamiltonian%enim)
            else
               call cheb_moments_fast(psi0, ee_op, hall_op, &
                  this%hamiltonian%lsham, this%lattice%nn, this%lattice%iz, this%lattice%kk, &
                  nb, size(this%lattice%nn, 2), this%lattice%ntype, this%lattice%nmax, &
                  lld, a, b, mu)
            end if
         case ('batched')
            call cheb_moments_fast_batched(psi0, ee_op, hall_op, &
               this%hamiltonian%lsham, this%lattice%nn, this%lattice%iz, this%lattice%kk, &
               nb, size(this%lattice%nn, 2), this%lattice%ntype, this%lattice%nmax, &
               lld, a, b, mu)
         case ('mkl_batch')
            call cheb_moments_fast_mkl_batch(psi0, ee_op, hall_op, &
               this%hamiltonian%lsham, this%lattice%nn, this%lattice%iz, this%lattice%kk, &
               nb, size(this%lattice%nn, 2), this%lattice%ntype, this%lattice%nmax, &
               lld, a, b, mu)
         case ('mkl_sparse')
            call cheb_moments_fast_mkl_sparse(psi0, ee_op, hall_op, &
               this%hamiltonian%lsham, this%lattice%nn, this%lattice%iz, this%lattice%kk, &
               nb, size(this%lattice%nn, 2), this%lattice%ntype, this%lattice%nmax, &
               lld, a, b, mu)
         case ('legacy')
            call cheb_moments_legacy(this, psi0, lld, a, b, mu)
         case default
            call g_logger%fatal('Unknown cheb_backend "'//backend//'"', __FILE__, __LINE__)
         end select
      end subroutine dispatch_cheb_backend
   end subroutine cheb_moments_cpu

   !> @brief Compute Chebyshev moments with the original light-cone recursion.
   !> @details Applies the three-term Chebyshev recurrence explicitly through
   !>          cheb_0th_mom, cheb_1st_mom[_hoh], and chebyshev_recur_ll[_hoh].
   !>          This path remains the reference implementation for cases not
   !>          covered by the optimized CPU or GPU backends.
   !> @param[inout] this Recursion object holding Hamiltonian, light-cone maps,
   !>                temporary wavefunctions, and output moment buffers.
   !> @param[in] psi0 Starting block state, stored site-major as (nb,nb,nsite).
   !> @param[in] lld Number of Chebyshev recursion steps requested.
   !> @param[in] a Hamiltonian scaling half-width.
   !> @param[in] b Hamiltonian scaling center.
   !> @param[inout] mu Moment tensor (nb,nb,nmoment) for one starting state.
   !> @note Rebuilds this%izero from the support of psi0 and mutates psi0/psi1/psi2.
   module subroutine cheb_moments_legacy(this, psi0, lld, a, b, mu)
      class(recursion), intent(inout) :: this
      complex(rp), intent(in) :: psi0(:, :, :)
      integer, intent(in) :: lld
      real(rp), intent(in) :: a, b
      complex(rp), intent(inout) :: mu(:, :, :)
      ! Local variables
      integer :: k, ll

      ! Rebuild the initial lightcone from the support of psi0. The leaf
      ! routines propagate it dynamically through this%izero/this%idum.
      this%izero(:) = 0
      do k = 1, this%lattice%kk
         if (any(psi0(:, :, k) /= (0.0_rp, 0.0_rp))) this%izero(k) = 1
      end do

      ! Initialise the propagated states. psi0 also serves as the projection
      ! reference (diagonal double-trick), matching the original drivers.
      this%psi0(:, :, :) = psi0(:, :, :)
      this%psi1(:, :, :) = (0.0_rp, 0.0_rp)
      this%psi2(:, :, :) = (0.0_rp, 0.0_rp)

      ! 0th moment
      call this%cheb_0th_mom(psi0)
      mu(:, :, 1) = this%cheb_mom_temp(:, :)

      ! 1st moment
      if (this%hamiltonian%hoh) then
         call this%cheb_1st_mom_hoh(psi0, a, b)
      else
         call this%cheb_1st_mom(psi0, a, b)
      end if
      mu(:, :, 2) = this%cheb_mom_temp(:, :)

      this%izero(:) = this%idum(:)

      ! Higher moments via the double-trick recursion
      do ll = 1, lld
         if (this%hamiltonian%hoh) then
            call this%chebyshev_recur_ll_hoh(mu, ll, a, b)
         else
            call this%chebyshev_recur_ll(mu, ll, a, b)
         end if
      end do
   end subroutine cheb_moments_legacy

   !> @brief Return the energy window used to scale Chebyshev Hamiltonians.
   !> @details Uses the union of the Hamiltonian spectral bounds, when they have been
   !>          computed, and the namelist energy window, so that both the spectrum and
   !>          the energy mesh map inside (-1, 1); otherwise the namelist window. DOS and Green
   !>          reconstruction call this so that moment generation and evaluation
   !>          use the same affine map H -> (H-b)/a.
   !> @param[inout] this Recursion object with control, energy, and Hamiltonian bounds.
   !> @param[out] emin Lower edge of the scaling window.
   !> @param[out] emax Upper edge of the scaling window.
   !> @note Emits an informational log describing the chosen source of bounds.
   module subroutine resolve_chebyshev_window(this, emin, emax)
      class(recursion), intent(inout) :: this
      real(rp), intent(out) :: emin, emax
      character(len=256) :: msg
      character(len=16) :: algo

      emin = this%en%energy_min
      emax = this%en%energy_max

      if (this%control%recur /= 'chebyshev') return

      call normalize_bounds_algorithm(this%hamiltonian%bounds%algorithm, algo)
      if (algo == 'lanczos' .and. this%hamiltonian%bounds%generation /= this%hamiltonian%operator_generation) &
         call this%lanczos_window()

      if (this%hamiltonian%bounds%e_max > this%hamiltonian%bounds%e_min) then
         emin = min(this%hamiltonian%bounds%e_min, this%en%energy_min)
         emax = max(this%hamiltonian%bounds%e_max, this%en%energy_max)
         msg = 'Chebyshev scaling window from Hamiltonian bounds and energy window: ['// &
               trim(fmt('f12.6', emin))//','//trim(fmt('f12.6', emax))//']'
         call g_logger%info(msg, __FILE__, __LINE__)
      else
         msg = 'Chebyshev Hamiltonian bounds from energy namelist window ['// &
               trim(fmt('f12.6', emin))//','//trim(fmt('f12.6', emax))//']'
         call g_logger%info(msg, __FILE__, __LINE__)
      end if
   end subroutine resolve_chebyshev_window

   !> @brief Spectral bounds of the applied Hamiltonian by Lanczos (bounds_algorithm = 'lanczos').
   !> @details Runs lanczos_bound_steps plain Lanczos steps of the unscaled operator as the
   !>          transport moments apply it (kubo_ham_vec_matmul: hoh, SOC, CCOR and impurity
   !>          blocks), from a start vector with weight on every orbital of every cluster site.
   !>          The extreme Ritz values, widened by bounds%scaling, go to hamiltonian%bounds,
   !>          tagged with the operator generation. The start vector depends only on the
   !>          site and orbital index, so every MPI rank gets the same bounds.
   !> @param[inout] this Recursion object; izero/idum are restored on return.
   module subroutine lanczos_window(this)
      class(recursion), intent(inout) :: this
      complex(rp), allocatable :: v0(:), psi_in(:, :, :), psi_out(:, :, :), work(:, :, :, :)
      integer, allocatable :: izero_save(:), idum_save(:)
      real(rp) :: theta_min, theta_max, phase
      integer :: kk, p, steps

      kk = this%lattice%kk
      allocate (v0(nb*kk), psi_in(nb, 1, kk), psi_out(nb, 1, kk), work(nb, 1, kk, 3))
      izero_save = this%izero
      idum_save = this%idum
      do p = 1, nb*kk
         phase = 2.0_rp*pi*modulo(p*0.6180339887498949_rp, 1.0_rp)
         v0(p) = cmplx(cos(phase), sin(phase), rp)*(1.0_rp + modulo(p*0.4142135623730951_rp, 1.0_rp))
      end do
      call lanczos_extremes(apply_h, v0, lanczos_bound_steps, theta_min, theta_max, steps)
      this%izero = izero_save
      this%idum = idum_save

      this%hamiltonian%bounds%e_min = theta_min
      this%hamiltonian%bounds%e_max = theta_max
      call apply_bounds_scaling(this%hamiltonian%bounds%e_min, this%hamiltonian%bounds%e_max, &
                                this%hamiltonian%bounds%scaling)
      this%hamiltonian%bounds%generation = this%hamiltonian%operator_generation
      call g_logger%info('Chebyshev bounds algorithm=lanczos steps='//int2str(steps)//' Ritz=['// &
                         trim(fmt('f12.6', theta_min))//','//trim(fmt('f12.6', theta_max))//'] scaled=['// &
                         trim(fmt('f12.6', this%hamiltonian%bounds%e_min))//','// &
                         trim(fmt('f12.6', this%hamiltonian%bounds%e_max))//'] Ry', __FILE__, __LINE__)

   contains

      subroutine apply_h(x, y)
         complex(rp), intent(in) :: x(:)
         complex(rp), intent(out) :: y(:)
         psi_in(:, 1, :) = reshape(x, [nb, kk])
         this%izero(:) = 1
         call this%kubo_ham_vec_matmul(psi_in, psi_out, work)
         y = reshape(psi_out(:, 1, :), [nb*kk])
      end subroutine apply_h
   end subroutine lanczos_window

   !> @brief Accumulate the zeroth Chebyshev moment for one reference block.
   !> @details Computes <psiref|T_0|psiref> over the current light cone and stores
   !>          the result in cheb_mom_temp for the legacy Chebyshev driver.
   !> @param[inout] this Recursion object; writes cheb_mom_temp.
   !> @param[in] psiref Reference block state, site-major as (nb,nb,nsite).
   module subroutine cheb_0th_mom(this, psiref)
      class(recursion), intent(inout) :: this
      complex(rp), dimension(nb, nb, this%lattice%kk), intent(in) :: psiref
      integer :: nat, hblocksize, nlimplus1, k

      hblocksize = nb
      nat = this%lattice%kk
      nlimplus1 = this%lattice%nmax + 1

      this%cheb_mom_temp(:, :) = 0.0d0
      ! Write the 0th moment
      do k = 1, nat
         if (this%izero(k) /= 0) then
            call zgemm('c', 'n', nb, nb, nb, cone, psiref(:, :, k), nb, this%psi0(:, :, k), nb, cone, this%cheb_mom_temp, nb)
         end if
      end do
   end subroutine cheb_0th_mom

   !> @brief Accumulate the first Chebyshev moment without HOH correction.
   !> @details Applies the scaled Hamiltonian (H-b)/a once to the reference block
   !>          and stores <psiref|T_1|psiref> in cheb_mom_temp. This seeds the
   !>          legacy three-term Chebyshev recurrence.
   !> @param[inout] this Recursion object; mutates psi1, idum, and cheb_mom_temp.
   !> @param[in] psiref Reference block state, site-major as (nb,nb,nsite).
   !> @param[in] a Hamiltonian scaling half-width.
   !> @param[in] b Hamiltonian scaling center.
   module subroutine cheb_1st_mom(this, psiref, a, b)
      class(recursion), intent(inout) :: this
      real(rp), intent(in) :: a, b ! scale and shift
      complex(rp), dimension(nb, nb, this%lattice%kk), intent(in) :: psiref
      integer :: nat, hblocksize, nlimplus1, k, ih, nr, n, ineigh, nnmap, i

      hblocksize = nb
      nat = this%lattice%kk
      nlimplus1 = this%lattice%nmax + 1

      this%cheb_mom_temp(:, :) = 0.0d0

      ! Write |phi_1>=H|phi_0>
      nlimplus1 = this%lattice%nmax + 1
      if (this%lattice%nmax /= 0) then ! In case of impurities using the local hamiltonian
         do i = 1, this%lattice%nmax ! Loop in the neighbouring
            this%idum(i) = this%izero(i)
            ih = this%lattice%iz(i)
            nr = this%lattice%nn(i, 1) ! Number of neighbours of atom i
            if (this%izero(i) /= 0) then
               call zgemm('n', 'n', nb, nb, nb, cone, this%hamiltonian%hall(:, :, 1, i), nb, this%psi0(:, :, i), nb, cone, this%psi1(:, :, i), nb)
               if (this%hamiltonian%ccor_2c) call zgemm('n', 'n', nb, nb, nb, cone, this%hamiltonian%hallcc(:, :, 1, i), nb, this%psi0(:, :, i), nb, cone, this%psi1(:, :, i), nb)
               call zgemm('n', 'n', nb, nb, nb, cone, this%hamiltonian%lsham(:, :, ih), nb, this%psi0(:, :, i), nb, cone, this%psi1(:, :, i), nb)
            end if
            if (nr >= 2) then
               do ineigh = 2, nr ! Loop on the neighbouring
                  nnmap = this%lattice%nn(i, ineigh)
                  if (nnmap /= 0) then
                     if (this%izero(nnmap) /= 0) then
                        call zgemm('n', 'n', nb, nb, nb, cone, this%hamiltonian%hall(:, :, ineigh, i), nb, this%psi0(:, :, nnmap), nb, cone, this%psi1(:, :, i), nb)
                        if (this%hamiltonian%ccor_2c) call zgemm('n', 'n', nb, nb, nb, cone, this%hamiltonian%hallcc(:, :, ineigh, i), nb, this%psi0(:, :, nnmap), nb, cone, this%psi1(:, :, i), nb)
                        this%idum(i) = 1
                     end if
                  end if
               end do ! End of loop in the neighbouring
            end if
            ! Do the scaling and shifting
            this%psi1(:, :, i) = this%psi1(:, :, i) - b*this%psi0(:, :, i)
            this%psi1(:, :, i) = this%psi1(:, :, i)/a
         end do ! End of loop in the neighbouring
      end if ! End of local Hamiltonian loop

      ! Write |phi_1>=H|phi_0>
      do k = nlimplus1, this%lattice%kk ! Loop in the clust
         this%idum(k) = this%izero(k)
         ih = this%lattice%iz(k)
         nr = this%lattice%nn(k, 1)
         if (this%izero(k) /= 0) then
            call zgemm('n', 'n', nb, nb, nb, cone, this%hamiltonian%ee(1, 1, 1, ih), nb, this%psi0(:, :, k), nb, cone, this%psi1(:, :, k), nb)
            if (this%hamiltonian%ccor_2c) call zgemm('n', 'n', nb, nb, nb, cone, this%hamiltonian%eecc(:, :, 1, ih), nb, this%psi0(:, :, k), nb, cone, this%psi1(:, :, k), nb)
            call zgemm('n', 'n', nb, nb, nb, cone, this%hamiltonian%lsham(:, :, ih), nb, this%psi0(:, :, k), nb, cone, this%psi1(:, :, k), nb)
         end if
         if (nr >= 2) then
            do ineigh = 2, nr ! Loop in the neighbouring
               nnmap = this%lattice%nn(k, ineigh)
               if (nnmap == 0) cycle
               if (this%izero(nnmap) /= 0) then
                  call zgemm('n', 'n', nb, nb, nb, cone, this%hamiltonian%ee(1, 1, ineigh, ih), nb, this%psi0(:, :, nnmap), nb, cone, this%psi1(:, :, k), nb)
                  if (this%hamiltonian%ccor_2c) call zgemm('n', 'n', nb, nb, nb, cone, this%hamiltonian%eecc(:, :, ineigh, ih), nb, this%psi0(:, :, nnmap), nb, cone, this%psi1(:, :, k), nb)
                  this%idum(k) = 1
               end if
            end do ! End of the loop in the neighbouring
         end if
         ! Do the scaling and shifting
         this%psi1(:, :, k) = this%psi1(:, :, k) - b*this%psi0(:, :, k)
         this%psi1(:, :, k) = this%psi1(:, :, k)/a
      end do ! End loop in the clust

      ! Write the 1st moment
      do n = 1, this%lattice%kk
         if (this%izero(n) /= 0) then
            call zgemm('c', 'n', nb, nb, nb, cone, psiref(:, :, n), nb, this%psi1(:, :, n), nb, cone, this%cheb_mom_temp, nb)
         end if
      end do
   end subroutine cheb_1st_mom

   !> @brief Accumulate the first Chebyshev moment with HOH correction.
   !> @details Applies the scaled h - H O H + e_nu + l.s operator once to the
   !>          reference block and stores the T_1 projection in cheb_mom_temp.
   !> @param[inout] this Recursion object; uses psi1/psi2/hoh scratch and maps.
   !> @param[in] psiref Reference block state, site-major as (nb,nb,nsite).
   !> @param[in] a Hamiltonian scaling half-width.
   !> @param[in] b Hamiltonian scaling center.
   module subroutine cheb_1st_mom_hoh(this, psiref, a, b)
      class(recursion), intent(inout) :: this
      real(rp), intent(in) :: a, b ! scale and shift
      complex(rp), dimension(nb, nb, this%lattice%kk), intent(in) :: psiref
      integer :: nat, hblocksize, nlimplus1, k, ih, nr, n, ineigh, nnmap, i

      hblocksize = nb
      nat = this%lattice%kk
      nlimplus1 = this%lattice%nmax + 1

      this%cheb_mom_temp(:, :) = 0.0d0

      this%hohpsi(:, :, :) = (0.0d0, 0.0d0)
      this%enupsi(:, :, :) = (0.0d0, 0.0d0)
      this%socpsi(:, :, :) = (0.0d0, 0.0d0)

      ! Write |phi_1>=H|phi_0>
      nlimplus1 = this%lattice%nmax + 1
      if (this%lattice%nmax /= 0) then ! In case of impurities using the local hamiltonian
         do i = 1, this%lattice%nmax ! Loop in the neighbouring
            this%idum(i) = this%izero(i)
            ih = this%lattice%iz(i)
            nr = this%lattice%nn(i, 1) ! Number of neighbours of atom i
            if (this%izero(i) /= 0) then
               call zgemm('n', 'n', nb, nb, nb, cone, this%hamiltonian%hall(:, :, 1, i), nb, this%psi0(:, :, i), nb, cone, this%psi1(:, :, i), nb)
               call zgemm('n', 'n', nb, nb, nb, cone, this%hamiltonian%lsham(:, :, ih), nb, this%psi0(:, :, i), nb, cone, this%socpsi(:, :, i), nb)
               call zgemm('n', 'n', nb, nb, nb, cone, this%hamiltonian%enim(:, :, ih), nb, this%psi0(:, :, i), nb, cone, this%enupsi(:, :, i), nb)
               if (this%hamiltonian%ccor_2c) call zgemm('n', 'n', nb, nb, nb, cone, this%hamiltonian%hallcc(:, :, 1, i), nb, this%psi0(:, :, i), nb, cone, this%enupsi(:, :, i), nb)
            end if
            if (nr >= 2) then
               do ineigh = 2, nr ! Loop on the neighbouring
                  nnmap = this%lattice%nn(i, ineigh)
                  if (nnmap /= 0) then
                     if (this%izero(nnmap) /= 0) then
                        call zgemm('n', 'n', nb, nb, nb, cone, this%hamiltonian%hall(:, :, ineigh, i), nb, this%psi0(:, :, nnmap), nb, cone, this%psi1(:, :, i), nb)
                        if (this%hamiltonian%ccor_2c) call zgemm('n', 'n', nb, nb, nb, cone, this%hamiltonian%hallcc(:, :, ineigh, i), nb, this%psi0(:, :, nnmap), nb, cone, this%enupsi(:, :, i), nb)
                        this%idum(i) = 1
                     end if
                  end if
               end do ! End of loop in the neighbouring
            end if
         end do ! End of loop in the neighbouring
      end if ! End of local Hamiltonian loop

      ! Write |phi_1>=H|phi_0>
      do k = nlimplus1, this%lattice%kk ! Loop in the clust
         this%idum(k) = this%izero(k)
         ih = this%lattice%iz(k)
         nr = this%lattice%nn(k, 1)
         if (this%izero(k) /= 0) then
            call zgemm('n', 'n', nb, nb, nb, cone, this%hamiltonian%ee(:, :, 1, ih), nb, this%psi0(:, :, k), nb, cone, this%psi1(:, :, k), nb)
            call zgemm('n', 'n', nb, nb, nb, cone, this%hamiltonian%enim(:, :, ih), nb, this%psi0(:, :, k), nb, cone, this%enupsi(:, :, k), nb)
            call zgemm('n', 'n', nb, nb, nb, cone, this%hamiltonian%lsham(:, :, ih), nb, this%psi0(:, :, k), nb, cone, this%socpsi(:, :, k), nb)
            if (this%hamiltonian%ccor_2c) call zgemm('n', 'n', nb, nb, nb, cone, this%hamiltonian%eecc(:, :, 1, ih), nb, this%psi0(:, :, k), nb, cone, this%enupsi(:, :, k), nb)
         end if
         if (nr >= 2) then
            do ineigh = 2, nr ! Loop in the neighbouring
               nnmap = this%lattice%nn(k, ineigh)
               if (nnmap == 0) cycle
               if (this%izero(nnmap) /= 0) then
                  call zgemm('n', 'n', nb, nb, nb, cone, this%hamiltonian%ee(:, :, ineigh, ih), nb, this%psi0(:, :, nnmap), nb, cone, this%psi1(:, :, k), nb)
                  if (this%hamiltonian%ccor_2c) call zgemm('n', 'n', nb, nb, nb, cone, this%hamiltonian%eecc(:, :, ineigh, ih), nb, this%psi0(:, :, nnmap), nb, cone, this%enupsi(:, :, k), nb)
                  this%idum(k) = 1
               end if
            end do ! End of the loop in the neighbouring
         end if
         ! Do the scaling and shifting
         !this%psi1(:, :, k) = this%psi1(:, :, k) - b*this%psi0(:, :, k)
         !this%psi1(:, :, k) = this%psi1(:, :, k)/a
      end do ! End loop in the clust

      ! Mapping update for hoh calculation
      this%izero(:) = this%idum(:)

      if (this%lattice%nmax /= 0) then ! In case of impurities using the local hamiltonian
         do i = 1, this%lattice%nmax ! Loop in the neighbouring
            this%idum(i) = this%izero(i)
            ih = this%lattice%iz(i)
            nr = this%lattice%nn(i, 1) ! Number of neighbours of atom i
            if (this%izero(i) /= 0) then
               call zgemm('n', 'n', nb, nb, nb, cone, this%hamiltonian%hallo(:, :, 1, i), nb, this%psi1(:, :, i), nb, cone, this%hohpsi(:, :, i), nb)
            end if
            if (nr >= 2) then
               do ineigh = 2, nr ! Loop on the neighbouring
                  nnmap = this%lattice%nn(i, ineigh)
                  if (nnmap /= 0) then
                     if (this%izero(nnmap) /= 0) then
                        call zgemm('n', 'n', nb, nb, nb, cone, this%hamiltonian%hallo(:, :, ineigh, i), nb, this%psi1(:, :, nnmap), nb, cone, this%hohpsi(:, :, i), nb)
                        this%idum(i) = 1
                     end if
                  end if
               end do ! End of loop in the neighbouring
            end if
         end do ! End of loop in the neighbouring
      end if ! End of local Hamiltonian loop

      do i = nlimplus1, this%lattice%kk ! Loop to find the bulk atoms using the bulk Hamiltonian
         this%idum(i) = this%izero(i)
         ih = this%lattice%iz(i) ! Atom type
         nr = this%lattice%nn(i, 1) ! Number of neighbours
         if (this%izero(i) /= 0) then
            call zgemm('n', 'n', nb, nb, nb, cone, this%hamiltonian%eeo(:, :, 1, ih), nb, this%psi1(:, :, i), nb, cone, this%hohpsi(:, :, i), nb)
         end if
         if (nr >= 2) then
            do ineigh = 2, nr ! Loop on the neighbouring
               nnmap = this%lattice%nn(i, ineigh)
               if (nnmap /= 0) then
                  if (this%izero(nnmap) /= 0) then
                     call zgemm('n', 'n', nb, nb, nb, cone, this%hamiltonian%eeo(:, :, ineigh, ih), nb, this%psi1(:, :, nnmap), nb, cone, this%hohpsi(:, :, i), nb)
                     this%idum(i) = 1
                  end if
               end if
            end do ! End of loop in the neighbouring
         end if
      end do

      ! H = h - hoh + e_nu + l.s
      this%psi1(:, :, :) = this%psi1(:, :, :) - this%hohpsi(:, :, :) + this%enupsi(:, :, :) + this%socpsi(:, :, :)

      ! Do the scaling and shifting
      this%psi1(:, :, :) = this%psi1(:, :, :) - b*this%psi0(:, :, :)
      this%psi1(:, :, :) = this%psi1(:, :, :)/a

      ! Write the 1st moment
      do n = 1, this%lattice%kk
         if (this%izero(n) /= 0) then
            call zgemm('c', 'n', nb, nb, nb, cone, psiref(:, :, n), nb, this%psi1(:, :, n), nb, cone, this%cheb_mom_temp, nb)
         end if
      end do
   end subroutine cheb_1st_mom_hoh

   !> @brief Advance one no-HOH legacy Chebyshev recursion level.
   !> @details Applies the scaled Hamiltonian and the double-trick recurrence to
   !>          produce the next pair of moments for a single starting block.
   !> @param[inout] this Recursion object; mutates psi0/psi1/psi2 and light-cone maps.
   !> @param[inout] mu Moment tensor for the active starting block.
   !> @param[in] ll Current recursion level.
   !> @param[in] a Hamiltonian scaling half-width.
   !> @param[in] b Hamiltonian scaling center.
   module subroutine chebyshev_recur_ll(this, mu, ll, a, b)
      class(recursion), intent(inout) :: this
      complex(rp), intent(inout) :: mu(:, :, :)
      integer, intent(in) :: ll
      real(rp), intent(in) :: a, b
      ! Local variables
      integer :: ineigh, ih, k, nr, n, hblocksize, nat, nnmap, nlimplus1
      complex(rp), dimension(nb, nb) :: dum1, dum2, locham

      hblocksize = nb
      nat = this%lattice%kk

      ! Write H*|phi_1> for the local Hamiltonian
      nlimplus1 = this%lattice%nmax + 1
      if (this%lattice%nmax /= 0) then ! In case of impurities using the local hamiltonian
         !$omp parallel do default(shared) private(k, ih, nr, ineigh, nnmap,locham)
         do k = 1, this%lattice%nmax ! Loop in the neighbouring
            this%idum(k) = this%izero(k)
            ih = this%lattice%iz(k)
            nr = this%lattice%nn(k, 1) ! Number of neighbours of atom i
            if (this%izero(k) /= 0) then
               locham = this%hamiltonian%hall(1:nb, 1:nb, 1, k) + this%hamiltonian%lsham(1:nb, 1:nb, ih)
               if (this%hamiltonian%ccor_2c) locham = locham + this%hamiltonian%hallcc(1:nb, 1:nb, 1, k)
               call zgemm('n', 'n', nb, nb, nb, cone, locham, nb, this%psi1(:, :, k), nb, cone, this%psi2(:, :, k), nb)
            end if
            if (nr >= 2) then
               do ineigh = 2, nr ! Loop on the neighbouring
                  nnmap = this%lattice%nn(k, ineigh)
                  if (nnmap /= 0) then
                     if (this%izero(nnmap) /= 0) then
                        if (this%hamiltonian%ccor_2c) then
                           call zgemm('n', 'n', nb, nb, nb, cone, this%hamiltonian%hall(:, :, ineigh, k) + this%hamiltonian%hallcc(:, :, ineigh, k), nb, this%psi1(:, :, nnmap), nb, cone, this%psi2(:, :, k), nb)
                        else
                           call zgemm('n', 'n', nb, nb, nb, cone, this%hamiltonian%hall(:, :, ineigh, k), nb, this%psi1(:, :, nnmap), nb, cone, this%psi2(:, :, k), nb)
                        end if
                        this%idum(k) = 1
                     end if
                  end if
               end do ! End of loop in the neighbouring
            end if
            ! Do the scaling and shifting
            this%psi2(:, :, k) = this%psi2(:, :, k) - b*this%psi1(:, :, k)
            this%psi2(:, :, k) = this%psi2(:, :, k)/a
            ! Write 2*H*|phi_1>
            this%psi2(:, :, k) = 2*this%psi2(:, :, k)
         end do ! End of loop in the neighbouring
         !$omp end parallel do
      end if ! End of local Hamiltonian loop

      ! Write H*|phi_1> for the bulk Hamiltonian
      !$omp parallel do default(shared) private(k, ih, nr, ineigh, nnmap,locham)
      do k = nlimplus1, this%lattice%kk ! Loop in the clust
         this%idum(k) = this%izero(k)
         ih = this%lattice%iz(k)
         nr = this%lattice%nn(k, 1)
         if (this%izero(k) /= 0) then
            locham = this%hamiltonian%ee(1:nb, 1:nb, 1, ih) + this%hamiltonian%lsham(1:nb, 1:nb, ih)
            if (this%hamiltonian%ccor_2c) locham = locham + this%hamiltonian%eecc(1:nb, 1:nb, 1, ih)
            call zgemm('n', 'n', nb, nb, nb, cone, locham, nb, this%psi1(:, :, k), nb, cone, this%psi2(:, :, k), nb)
         end if
         if (nr >= 2) then
            do ineigh = 2, nr ! Loop in the neighbouring
               nnmap = this%lattice%nn(k, ineigh)
               if (nnmap == 0) cycle
               if (this%izero(nnmap) /= 0) then
                  if (this%hamiltonian%ccor_2c) then
                     call zgemm('n', 'n', nb, nb, nb, cone, this%hamiltonian%ee(:, :, ineigh, ih) + this%hamiltonian%eecc(:, :, ineigh, ih), nb, this%psi1(:, :, nnmap), nb, cone, this%psi2(:, :, k), nb)
                  else
                     call zgemm('n', 'n', nb, nb, nb, cone, this%hamiltonian%ee(:, :, ineigh, ih), nb, this%psi1(:, :, nnmap), nb, cone, this%psi2(:, :, k), nb)
                  end if
                  this%idum(k) = 1
               end if
            end do ! End of the loop in the neighbouring
         end if
         ! Do the scaling and shifting
         this%psi2(:, :, k) = this%psi2(:, :, k) - b*this%psi1(:, :, k)
         this%psi2(:, :, k) = this%psi2(:, :, k)/a
         ! Write 2*H*|phi_1>
         this%psi2(:, :, k) = 2*this%psi2(:, :, k)
      end do ! End loop in the clust
      !$omp end parallel do

      ! Write Moments
      dum1(:, :) = (0.0d0, 0.0d0)
      dum2(:, :) = (0.0d0, 0.0d0)

      ! Redefines idum for all clust atoms
      this%irnum = 0
      do n = 1, this%lattice%kk
         this%izero(n) = this%idum(n)
         if (this%izero(n) /= 0) then
            this%irnum = this%irnum + 1
            this%irlist(this%irnum) = n
         end if
      end do

      !$omp parallel do default(shared) private(n) reduction(+:dum1) reduction(+:dum2)
      do n = 1, this%irnum
         ! Write |phi_2>=2*H*|phi_1> - |phi_0>
         this%psi2(:, :, this%irlist(n)) = this%psi2(:, :, this%irlist(n)) - this%psi0(:, :, this%irlist(n))
         call zgemm('c', 'n', nb, nb, nb, cone, this%psi1(:, :, this%irlist(n)), nb, this%psi1(:, :, this%irlist(n)), nb, cone, dum1, nb)
         call zgemm('c', 'n', nb, nb, nb, cone, this%psi2(:, :, this%irlist(n)), nb, this%psi1(:, :, this%irlist(n)), nb, cone, dum2, nb)
         this%psi0(:, :, this%irlist(n)) = this%psi1(:, :, this%irlist(n))
         this%psi1(:, :, this%irlist(n)) = this%psi2(:, :, this%irlist(n))
         this%psi2(:, :, this%irlist(n)) = (0.0d0, 0.0d0)
      end do
      !$omp end parallel  do

      mu(:, :, 2*ll + 1) = 2.0_rp*dum1(:, :) - mu(:, :, 1)
      mu(:, :, 2*ll + 2) = 2.0_rp*dum2(:, :) - mu(:, :, 2)

   end subroutine chebyshev_recur_ll

   !> @brief Advance one HOH-aware legacy Chebyshev recursion level.
   !> @details Uses the two-sweep orthogonalized Hamiltonian action in the
   !>          Chebyshev three-term recurrence, producing the next moments for
   !>          a single starting block.
   !> @param[inout] this Recursion object; mutates psi0/psi1/psi2/hohpsi and maps.
   !> @param[inout] mu Moment tensor for the active starting block.
   !> @param[in] ll Current recursion level.
   !> @param[in] a Hamiltonian scaling half-width.
   !> @param[in] b Hamiltonian scaling center.
   module subroutine chebyshev_recur_ll_hoh(this, mu, ll, a, b)
      class(recursion), intent(inout) :: this
      complex(rp), intent(inout) :: mu(:, :, :)
      integer, intent(in) :: ll
      real(rp), intent(in) :: a, b
      ! Local variables
      integer :: ineigh, ih, k, nr, n, hblocksize, nat, nnmap, nlimplus1
      complex(rp), dimension(nb, nb) :: dum1, dum2, locham

      hblocksize = nb
      nat = this%lattice%kk

      this%hohpsi(:, :, :) = (0.0d0, 0.0d0)
      this%enupsi(:, :, :) = (0.0d0, 0.0d0)
      this%socpsi(:, :, :) = (0.0d0, 0.0d0)

      ! Write H*|phi_1> for the local Hamiltonian
      nlimplus1 = this%lattice%nmax + 1
      if (this%lattice%nmax /= 0) then ! In case of impurities using the local hamiltonian
         !$omp parallel do default(shared) private(k, ih, nr, ineigh, nnmap,locham)
         do k = 1, this%lattice%nmax ! Loop in the neighbouring
            this%idum(k) = this%izero(k)
            ih = this%lattice%iz(k)
            nr = this%lattice%nn(k, 1) ! Number of neighbours of atom i
            if (this%izero(k) /= 0) then
               locham = this%hamiltonian%hall(1:nb, 1:nb, 1, k)
               call zgemm('n', 'n', nb, nb, nb, cone, locham, nb, this%psi1(:, :, k), nb, cone, this%psi2(:, :, k), nb)
               call zgemm('n', 'n', nb, nb, nb, cone, this%hamiltonian%lsham(:, :, ih), nb, this%psi1(:, :, k), nb, cone, this%socpsi(:, :, k), nb)
               call zgemm('n', 'n', nb, nb, nb, cone, this%hamiltonian%enim(:, :, ih), nb, this%psi1(:, :, k), nb, cone, this%enupsi(:, :, k), nb)
               if (this%hamiltonian%ccor_2c) call zgemm('n', 'n', nb, nb, nb, cone, this%hamiltonian%hallcc(:, :, 1, k), nb, this%psi1(:, :, k), nb, cone, this%enupsi(:, :, k), nb)
            end if
            if (nr >= 2) then
               do ineigh = 2, nr ! Loop on the neighbouring
                  nnmap = this%lattice%nn(k, ineigh)
                  if (nnmap /= 0) then
                     if (this%izero(nnmap) /= 0) then
                        call zgemm('n', 'n', nb, nb, nb, cone, this%hamiltonian%hall(:, :, ineigh, k), nb, this%psi1(:, :, nnmap), nb, cone, this%psi2(:, :, k), nb)
                        if (this%hamiltonian%ccor_2c) call zgemm('n', 'n', nb, nb, nb, cone, this%hamiltonian%hallcc(:, :, ineigh, k), nb, this%psi1(:, :, nnmap), nb, cone, this%enupsi(:, :, k), nb)
                        this%idum(k) = 1
                     end if
                  end if
               end do ! End of loop in the neighbouring
            end if
         end do ! End of loop in the neighbouring
         !$omp end parallel do
      end if ! End of local Hamiltonian loop

      ! Write H*|phi_1> for the bulk Hamiltonian
      !$omp parallel do default(shared) private(k, ih, nr, ineigh, nnmap,locham)
      do k = nlimplus1, this%lattice%kk ! Loop in the clust
         this%idum(k) = this%izero(k)
         ih = this%lattice%iz(k)
         nr = this%lattice%nn(k, 1)
         if (this%izero(k) /= 0) then
            locham = this%hamiltonian%ee(1:nb, 1:nb, 1, ih)
            call zgemm('n', 'n', nb, nb, nb, cone, locham, nb, this%psi1(:, :, k), nb, cone, this%psi2(:, :, k), nb)
            call zgemm('n', 'n', nb, nb, nb, cone, this%hamiltonian%enim(:, :, ih), nb, this%psi1(:, :, k), nb, cone, this%enupsi(:, :, k), nb)
            call zgemm('n', 'n', nb, nb, nb, cone, this%hamiltonian%lsham(:, :, ih), nb, this%psi1(:, :, k), nb, cone, this%socpsi(:, :, k), nb)
            if (this%hamiltonian%ccor_2c) call zgemm('n', 'n', nb, nb, nb, cone, this%hamiltonian%eecc(:, :, 1, ih), nb, this%psi1(:, :, k), nb, cone, this%enupsi(:, :, k), nb)
         end if
         if (nr >= 2) then
            do ineigh = 2, nr ! Loop in the neighbouring
               nnmap = this%lattice%nn(k, ineigh)
               if (nnmap == 0) cycle
               if (this%izero(nnmap) /= 0) then
                  call zgemm('n', 'n', nb, nb, nb, cone, this%hamiltonian%ee(:, :, ineigh, ih), nb, this%psi1(:, :, nnmap), nb, cone, this%psi2(:, :, k), nb)
                  if (this%hamiltonian%ccor_2c) call zgemm('n', 'n', nb, nb, nb, cone, this%hamiltonian%eecc(:, :, ineigh, ih), nb, this%psi1(:, :, nnmap), nb, cone, this%enupsi(:, :, k), nb)
                  this%idum(k) = 1
               end if
            end do ! End of the loop in the neighbouring
         end if
      end do ! End loop in the clust
      !$omp end parallel do

      ! Mapping update for hoh calculation
      this%izero(:) = this%idum(:)

      if (this%lattice%nmax /= 0) then ! In case of impurities using the local hamiltonian
         !$omp parallel do default(shared) private(k, ih, nr, ineigh, nnmap,locham)
         do k = 1, this%lattice%nmax ! Loop in the neighbouring
            this%idum(k) = this%izero(k)
            ih = this%lattice%iz(k)
            nr = this%lattice%nn(k, 1) ! Number of neighbours of atom i
            if (this%izero(k) /= 0) then
               call zgemm('n', 'n', nb, nb, nb, cone, this%hamiltonian%hallo(:, :, 1, k), nb, this%psi2(:, :, k), nb, cone, this%hohpsi(:, :, k), nb)
            end if
            if (nr >= 2) then
               do ineigh = 2, nr ! Loop on the neighbouring
                  nnmap = this%lattice%nn(k, ineigh)
                  if (nnmap /= 0) then
                     if (this%izero(nnmap) /= 0) then
                        call zgemm('n', 'n', nb, nb, nb, cone, this%hamiltonian%hallo(:, :, ineigh, k), nb, this%psi2(:, :, nnmap), nb, cone, this%hohpsi(:, :, k), nb)
                        this%idum(k) = 1
                     end if
                  end if
               end do ! End of loop in the neighbouring
            end if
         end do ! End of loop in the neighbouring
         !$omp end parallel do
      end if ! End of local Hamiltonian loop

      !$omp parallel do default(shared) private(k, ih, nr, ineigh, nnmap,locham)
      do k = nlimplus1, this%lattice%kk ! Loop to find the bulk atoms using the bulk Hamiltonian
         this%idum(k) = this%izero(k)
         ih = this%lattice%iz(k) ! Atom type
         nr = this%lattice%nn(k, 1) ! Number of neighbours
         if (this%izero(k) /= 0) then
            call zgemm('n', 'n', nb, nb, nb, cone, this%hamiltonian%eeo(:, :, 1, ih), nb, this%psi2(:, :, k), nb, cone, this%hohpsi(:, :, k), nb)
         end if
         if (nr >= 2) then
            do ineigh = 2, nr ! Loop on the neighbouring
               nnmap = this%lattice%nn(k, ineigh)
               if (nnmap /= 0) then
                  if (this%izero(nnmap) /= 0) then
                     call zgemm('n', 'n', nb, nb, nb, cone, this%hamiltonian%eeo(:, :, ineigh, ih), nb, this%psi2(:, :, nnmap), nb, cone, this%hohpsi(:, :, k), nb)
                     this%idum(k) = 1
                  end if
               end if
            end do ! End of loop in the neighbouring
         end if
      end do
      !$omp end parallel do

      ! H = h - hoh + e_nu + l.s
      this%psi2(:, :, :) = this%psi2(:, :, :) - this%hohpsi(:, :, :) + this%enupsi(:, :, :) + this%socpsi(:, :, :)

      ! Do the scaling and shifting
      this%psi2(:, :, :) = this%psi2(:, :, :) - b*this%psi1(:, :, :)
      this%psi2(:, :, :) = this%psi2(:, :, :)/a
      ! Write 2*H*|phi_1>
      this%psi2(:, :, :) = 2*this%psi2(:, :, :)

      ! Write Moments
      dum1(:, :) = (0.0d0, 0.0d0)
      dum2(:, :) = (0.0d0, 0.0d0)

      ! Redefines idum for all clust atoms
      this%irnum = 0
      do n = 1, this%lattice%kk
         this%izero(n) = this%idum(n)
         if (this%izero(n) /= 0) then
            this%irnum = this%irnum + 1
            this%irlist(this%irnum) = n
         end if
      end do

      !$omp parallel do default(shared) private(n) reduction(+:dum1) reduction(+:dum2)
      do n = 1, this%irnum
         ! Write |phi_2>=2*H*|phi_1> - |phi_0>
         this%psi2(:, :, this%irlist(n)) = this%psi2(:, :, this%irlist(n)) - this%psi0(:, :, this%irlist(n))
         call zgemm('c', 'n', nb, nb, nb, cone, this%psi1(:, :, this%irlist(n)), nb, this%psi1(:, :, this%irlist(n)), nb, cone, dum1, nb)
         call zgemm('c', 'n', nb, nb, nb, cone, this%psi2(:, :, this%irlist(n)), nb, this%psi1(:, :, this%irlist(n)), nb, cone, dum2, nb)
         this%psi0(:, :, this%irlist(n)) = this%psi1(:, :, this%irlist(n))
         this%psi1(:, :, this%irlist(n)) = this%psi2(:, :, this%irlist(n))
         this%psi2(:, :, this%irlist(n)) = (0.0d0, 0.0d0)
      end do
      !$omp end parallel  do

      mu(:, :, 2*ll + 1) = 2.0_rp*dum1(:, :) - mu(:, :, 1)
      mu(:, :, 2*ll + 2) = 2.0_rp*dum2(:, :) - mu(:, :, 2)

   end subroutine chebyshev_recur_ll_hoh

   !> @brief Generate onsite Chebyshev moments for real-space SCF and DOS.
   !> @details For each recursion atom, initializes an orbital block state and
   !>          computes mu_n moments of T_n((H-b)/a). The Green/DOS layer later
   !>          applies kernels and reconstructs spectral quantities from mu_n.
   !> @param[inout] this Recursion object; fills local slices of mu_n.
   !> @note Work is MPI-partitioned and may dispatch to the CUDA plugin or fast CPU backends.
   module subroutine chebyshev_recur(this)
      use mpi_mod
      class(recursion), intent(inout) :: this
      ! Local variables
      integer :: i, j, l, hblocksize, nat, nlimplus1, llcheb
      integer, dimension(0:this%lattice%kk) :: idumll
      !complex(rp) :: cone = (1.0d0, 0.0d0)
      complex(rp), dimension(:, :, :, :), allocatable :: hcheb
      real(rp) :: a, b, emin_win, emax_win
      ! External functions
      complex(rp), external :: zdotc

      integer :: i_loc

      hblocksize = nb
      nat = this%lattice%kk
      nlimplus1 = this%lattice%nmax + 1
      llcheb = (2*this%control%lld) + 2

      call resolve_chebyshev_window(this, emin_win, emax_win)
      a = (emax_win - emin_win)/(2 - 0.3_rp)
      b = (emax_win + emin_win)/2.0_rp
      call cheb_fast_reset_cache()

      if (this%control%nonlocal_dm) then
         ! One-shot recursion per site: on-site moments for the SCF, neighbour moments kept in os_mu/req.
         ! The linear prediction is already applied per target there.
         call this%nld%neighbour_pairs(this%lattice, start_atom, end_atom)
         call this%chebyshev_oneshot_pairs(this%nld%pairs, 1, size(this%nld%pairs, 1))
         do i = start_atom, end_atom
            j = findloc(this%req%seed_site, this%lattice%irec(i), dim=1)
            this%mu_n(:, :, :, g2l_map(i)) = this%os_mu(:, :, :, this%req%target_ptr(j))
         end do
         return
      end if

      if (gpu_plugin_ready(this, 'chebyshev_recur()', allow_hoh=.true.)) then
         call gpu_plugin_upload_hamiltonian(this)
         do i = start_atom, end_atom
            i_loc = g2l_map(i)
            j = this%lattice%irec(i)
            call g_logger%info('CUDA Chebyshev recursion in progress for atom '// &
               int2str(j), __FILE__, __LINE__)
            this%psi0(:, :, :) = (0.0d0, 0.0d0)
            do l = 1, nb
               this%psi0(l, l, j) = (1.0d0, 0.0d0)
            end do
            call this%gpu_backend%chebyshev_moments(this%psi0, this%control%lld, a, b, &
               this%mu_n(:, :, 1:llcheb, i_loc))
            call check_cheb_moments(this%mu_n(:, :, 1:llcheb, i_loc), 'site '//int2str(j))
            call g_logger%info('CUDA Chebyshev recursion done for atom '// &
               int2str(j), __FILE__, __LINE__)
         end do
         call extend_moments()
         return
      end if

      do i = start_atom, end_atom ! Loop on the number of atoms to be treat self-consistently by this process
         i_loc = g2l_map(i)
         j = this%lattice%irec(i) ! Atom number in the clust file
         call g_logger%info('Chebyshev recursion on progress for atom '//int2str(j), __FILE__, __LINE__)

         ! Starting state |phi_0>: identity block on the recursion site j.
         this%psi0(:, :, :) = (0.0d0, 0.0d0)
         do l = 1, nb
            this%psi0(l, l, j) = (1.0d0, 0.0d0)
         end do

         ! Dispatch to the selected CPU backend (fast kernels or, for hoh /
         ! cheb_backend='legacy', the wrapped legacy recursion).
         call cheb_moments_cpu(this, this%psi0, this%control%lld, a, b, &
            this%mu_n(:, :, 1:llcheb, i_loc))
         call check_cheb_moments(this%mu_n(:, :, 1:llcheb, i_loc), 'site '//int2str(j))
      end do ! End loop on the number of atoms to be treat self-consistently
      call extend_moments()

   contains

      !> Linear prediction of the moments of every local atom (independent blocks, one thread each).
      subroutine extend_moments()
         integer :: ia

         if (.not. this%lp%enabled) return
         !$omp parallel do schedule(dynamic) private(ia)
         do ia = start_atom, end_atom
            call this%lp%apply(this%mu_n(:, :, :, g2l_map(ia)), llcheb, 'atom '//int2str(this%lattice%irec(ia)))
         end do
         !$omp end parallel do
      end subroutine extend_moments

   end subroutine chebyshev_recur

end submodule recursion_chebyshev
