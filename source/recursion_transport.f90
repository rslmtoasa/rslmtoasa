submodule(recursion_mod) recursion_transport

   use iso_fortran_env, only: int64
   use kpm_profile_mod, only: g_kpm_profile
   use spectrum_bounds_mod, only: check_cheb_moments

contains

   !> @brief Apply the scaled Hamiltonian block matrix of one site type to a block state (on-site only).
   !> @param[in] matrix On-site blocks indexed by atom type.
   !> @param[in] psi Input block state.
   !> @param[out] out Output block state.
   module subroutine onsite_vec_matmul(this, matrix, psi, out)
      class(recursion), intent(in) :: this
      complex(rp), contiguous, intent(in) :: matrix(:, :, :), psi(:, :, :)
      complex(rp), contiguous, intent(out) :: out(:, :, :)
      integer :: i, hblocksize, nrhs
      hblocksize = size(psi, 1)
      nrhs = size(psi, 2)
      out(:, :, :) = (0.0_rp, 0.0_rp)
      !$omp parallel do default(shared) private(i)
      do i = 1, size(psi, 3)
         if (this%izero(i) == 0) cycle
         call zgemm('n', 'n', hblocksize, nrhs, hblocksize, cone, matrix(:, :, this%lattice%iz(i)), &
                    hblocksize, psi(:, :, i), hblocksize, czero, out(:, :, i), hblocksize)
      end do
      !$omp end parallel do
   end subroutine onsite_vec_matmul

   !> @brief Apply the unscaled Hamiltonian (with or without H_SOC) to a block state for the Kubo operators.
   !> @details Uses the HOH action when hamiltonian%hoh is set. work holds the HOH scratch planes 1:3.
   module subroutine kubo_ham_vec_matmul(this, psi, out, work, include_soc, a, b)
      class(recursion), intent(inout) :: this
      complex(rp), contiguous, intent(in) :: psi(:, :, :)
      complex(rp), contiguous, intent(out) :: out(:, :, :)
      complex(rp), contiguous, intent(inout) :: work(:, :, :, :)
      logical, intent(in), optional :: include_soc
      real(rp), intent(in), optional :: a, b
      real(rp) :: scale, shift
      logical :: with_soc

      scale = 1.0_rp
      shift = 0.0_rp
      with_soc = .true.
      if (present(a)) scale = a
      if (present(b)) shift = b
      if (present(include_soc)) with_soc = include_soc
      if (this%hamiltonian%hoh) then
         call this%ham_hoh_vec_matmul(psi, out, scale, shift, work, with_soc)
      else
         call this%ham_vec_matmul(psi, out, scale, shift, with_soc)
      end if
   end subroutine kubo_ham_vec_matmul

   !> @brief Apply one Kubo response operator (charge or current, local, torque) to a block state.
   !> @details kind selects the action; q is the local 18x18 operator (polarization), direction the velocity direction,
   !>          weighted applies the bond weights velocity_scale (slot b). work: planes 1:3 H/V scratch, 4:6 operator products.
   module subroutine kubo_operator_vec_matmul(this, kind, q, direction, weighted, psi, out, work)
      class(recursion), intent(inout) :: this
      character(len=*), intent(in) :: kind
      complex(rp), contiguous, intent(in) :: q(:, :), psi(:, :, :)
      real(rp), intent(in) :: direction(3)
      logical, intent(in) :: weighted
      complex(rp), contiguous, intent(out) :: out(:, :, :)
      ! Caller-owned scratch: H/V use planes 1:3, operator products use 4:6.
      ! psi, out, and scratch must not overlap.
      complex(rp), contiguous, intent(inout) :: work(:, :, :, :)
      integer :: i, hblocksize, nrhs
      hblocksize = size(psi, 1)
      nrhs = size(psi, 2)
      this%idum(:) = this%izero(:)
      if (kind == 'onsite_torque') then
         out = czero
         !$omp parallel do default(shared) private(i)
         do i = 1, size(psi, 3)
            if (this%izero(i) == 0) cycle
            out(:, :, i) = matmul(this%torque_onsite(:, :, i), psi(:, :, i))
         end do
         !$omp end parallel do
         return
      end if
      if (kind == 'charge') then
         if (this%hamiltonian%hoh) then
            call this%velo_hoh_vec_matmul(psi, out, work(:, :, :, 1:3), direction, weighted)
         else
            call this%velo_vec_matmul(psi, out, direction, weighted)
         end if
         return
      end if

      work(:, :, :, 4) = (0.0_rp, 0.0_rp)
      !$omp parallel do default(shared) private(i)
      do i = 1, size(psi, 3)
         if (this%izero(i) == 0) cycle
         call zgemm('n', 'n', hblocksize, nrhs, hblocksize, cone, q, hblocksize, &
                    psi(:, :, i), hblocksize, czero, work(:, :, i, 4), hblocksize)
      end do
      !$omp end parallel do
      if (kind == 'local') then
         out = work(:, :, :, 4)
         return
      end if
      select case(kind)
      case('current')
         ! Keep V*psi and V*(q*psi) separate until the final anticommutator.
         if (this%hamiltonian%hoh) then
            call this%velo_hoh_vec_matmul(psi, work(:, :, :, 5), work(:, :, :, 1:3), direction, weighted)
         else
            call this%velo_vec_matmul(psi, work(:, :, :, 5), direction, weighted)
         end if
         if (this%hamiltonian%hoh) then
            call this%velo_hoh_vec_matmul(work(:, :, :, 4), work(:, :, :, 6), work(:, :, :, 1:3), direction, weighted)
         else
            call this%velo_vec_matmul(work(:, :, :, 4), work(:, :, :, 6), direction, weighted)
         end if
      case('spin_torque')
         call this%kubo_ham_vec_matmul(psi, work(:, :, :, 5), work(:, :, :, 1:3), .false.)
         call this%kubo_ham_vec_matmul(work(:, :, :, 4), work(:, :, :, 6), work(:, :, :, 1:3), .false.)
      case('orbital_torque')
         call this%kubo_ham_vec_matmul(psi, work(:, :, :, 5), work(:, :, :, 1:3))
         call this%kubo_ham_vec_matmul(work(:, :, :, 4), work(:, :, :, 6), work(:, :, :, 1:3))
      case('soc_torque')
         call this%onsite_vec_matmul(this%hamiltonian%lsham, psi, work(:, :, :, 5))
         call this%onsite_vec_matmul(this%hamiltonian%lsham, work(:, :, :, 4), work(:, :, :, 6))
      case default
         call g_logger%fatal('Invalid Kubo response kind: '//trim(kind), __FILE__, __LINE__)
      end select
      ! Left product q*(V*psi) or q*(Hpart*psi), then add/subtract right product.
      out(:, :, :) = (0.0_rp, 0.0_rp)
      !$omp parallel do default(shared) private(i)
      do i = 1, size(psi, 3)
         if (this%idum(i) == 0) cycle
         call zgemm('n', 'n', hblocksize, nrhs, hblocksize, cone, q, hblocksize, &
                    work(:, :, i, 5), hblocksize, czero, out(:, :, i), hblocksize)
         if (kind == 'current') then
            out(:, :, i) = 0.5_rp*(out(:, :, i) + work(:, :, i, 6))
         else
            out(:, :, i) = cmplx(0.0_rp, -1.0_rp, rp)*(out(:, :, i) - work(:, :, i, 6))
         end if
      end do
      !$omp end parallel do
   end subroutine kubo_operator_vec_matmul

   !> @brief Apply the matrix-free velocity -i direction.d_ij H_ij to a block state.
   !> @details The physical bond vectors d_ij are cached in transport_bond (periodic images included). weighted applies velocity_scale.
   !> @param[inout] this Recursion object; updates idum to the propagated support.
   !> @param[in] psi_in Input block state, site-major as (nb,nrhs,nsite).
   !> @param[out] psi_out Output block state in the same layout.
   !> @param[in] direction Cartesian velocity direction.
   !> @param[in] weighted Apply the bond weights.
   module subroutine velo_vec_matmul(this, psi_in, psi_out, direction, weighted)
      class(recursion), intent(inout) :: this
      complex(rp), dimension(:, :, :), intent(in) :: psi_in
      complex(rp), dimension(:, :, :), intent(out) :: psi_out
      real(rp), intent(in) :: direction(3)
      logical, intent(in) :: weighted
      ! Local variables
      integer :: ineigh, ih, k, nr, nrhs, nnmap, nlimplus1
      complex(rp) :: factor
      real(rp) :: distance

      if (.not. allocated(this%transport_bond)) call this%setup_kubo_bonds()
      nrhs = size(psi_in, 2)
      nlimplus1 = this%lattice%nmax + 1
      psi_out(:, :, :) = (0.0_rp, 0.0_rp)

      ! Local Hamiltonian: site-specific impurity-region blocks.
      if (this%lattice%nmax /= 0) then
         !$omp parallel do default(shared) private(k, ih, nr, ineigh, nnmap, distance, factor)
         do k = 1, this%lattice%nmax
            this%idum(k) = this%izero(k)
            ih = this%lattice%iz(k)
            nr = this%lattice%nn(k, 1)
            ! The on-site velocity vanishes because r_k-r_k = 0.
            if (nr >= 2) then
               do ineigh = 2, nr
                  nnmap = this%lattice%nn(k, ineigh)
                  if (nnmap /= 0) then
                     if (this%izero(nnmap) /= 0) then
                        distance = dot_product(direction, this%transport_bond(:, ineigh, k))
                        factor = cmplx(0.0_rp, -distance, rp)
                        if (weighted) then
                           factor = factor*max(this%hamiltonian%velocity_scale(ih), &
                                               this%hamiltonian%velocity_scale(this%lattice%iz(nnmap)))
                        end if
                        call zgemm('n', 'n', nb, nrhs, nb, factor, this%hamiltonian%hall(:, :, ineigh, k), nb, &
                                   psi_in(:, :, nnmap), nb, cone, psi_out(:, :, k), nb)
                        ! ccor_2c hopping is part of the propagated H, so it enters v = i[H, x].
                        if (this%hamiltonian%ccor_2c) &
                           call zgemm('n', 'n', nb, nrhs, nb, factor, this%hamiltonian%hallcc(:, :, ineigh, k), nb, &
                                      psi_in(:, :, nnmap), nb, cone, psi_out(:, :, k), nb)
                        this%idum(k) = 1
                     end if
                  end if
               end do
            end if
         end do
         !$omp end parallel do
      end if

      ! Bulk Hamiltonian: blocks indexed by atom type.
      !$omp parallel do default(shared) private(k, ih, nr, ineigh, nnmap, distance, factor)
      do k = nlimplus1, this%lattice%kk
         this%idum(k) = this%izero(k)
         ih = this%lattice%iz(k)
         nr = this%lattice%nn(k, 1)
         ! The on-site velocity vanishes because r_k-r_k = 0.
         if (nr >= 2) then
            do ineigh = 2, nr
               nnmap = this%lattice%nn(k, ineigh)
               if (nnmap /= 0) then
                  if (this%izero(nnmap) /= 0) then
                     distance = dot_product(direction, this%transport_bond(:, ineigh, k))
                     factor = cmplx(0.0_rp, -distance, rp)
                     if (weighted) then
                        factor = factor*max(this%hamiltonian%velocity_scale(ih), &
                                            this%hamiltonian%velocity_scale(this%lattice%iz(nnmap)))
                     end if
                     call zgemm('n', 'n', nb, nrhs, nb, factor, this%hamiltonian%ee(:, :, ineigh, ih), nb, &
                                psi_in(:, :, nnmap), nb, cone, psi_out(:, :, k), nb)
                     ! ccor_2c hopping is part of the propagated H, so it enters v = i[H, x].
                     if (this%hamiltonian%ccor_2c) &
                        call zgemm('n', 'n', nb, nrhs, nb, factor, this%hamiltonian%eecc(:, :, ineigh, ih), nb, &
                                   psi_in(:, :, nnmap), nb, cone, psi_out(:, :, k), nb)
                     this%idum(k) = 1
                  end if
               end if
            end do
         end if
      end do
      !$omp end parallel do
   end subroutine velo_vec_matmul

   !> @brief Apply the matrix-free velocity with the HOH corrections v - v O h - h O v to a block state.
   !> @param[inout] this Recursion object; mutates izero/idum while propagating the active light cone.
   !> @param[in] psi_in Input block state.
   !> @param[out] psi_out Output block state.
   !> @param[inout] work Scratch planes 1:3 (psi1, psi2, hohpsi).
   !> @param[in] direction Cartesian velocity direction.
   !> @param[in] weighted Apply the bond weights.
   module subroutine velo_hoh_vec_matmul(this, psi_in, psi_out, work, direction, weighted)
      class(recursion), intent(inout) :: this
      complex(rp), dimension(:, :, :), intent(in) :: psi_in
      complex(rp), dimension(:, :, :), intent(out) :: psi_out
      complex(rp), target, contiguous, intent(inout) :: work(:, :, :, :)
      real(rp), intent(in) :: direction(3)
      logical, intent(in) :: weighted
      ! Local variables
      integer :: ineigh, ih, k, nr, nrhs, nnmap, nlimplus1
      integer :: input_map(size(psi_in, 3))
      complex(rp), dimension(nb, nb) :: locham
      complex(rp), pointer :: psi1(:, :, :), psi2(:, :, :), hohpsi(:, :, :)
      complex(rp) :: factor
      real(rp) :: distance

      ! Name existing storage, matching the original intermediate wavefunctions.
      psi1 => work(:, :, :, 1)
      psi2 => work(:, :, :, 2)
      hohpsi => work(:, :, :, 3)
      if (.not. allocated(this%transport_bond)) call this%setup_kubo_bonds()
      nrhs = size(psi_in, 2)
      nlimplus1 = this%lattice%nmax + 1
      input_map(:) = this%izero(:)
      psi1(:, :, :) = (0.0_rp, 0.0_rp)
      psi2(:, :, :) = (0.0_rp, 0.0_rp)
      hohpsi(:, :, :) = (0.0_rp, 0.0_rp)
      ! ccor_2c is added to H after the hoh term (ham_hoh_vec_matmul), so its velocity is a separate
      ! term in psi_out and stays out of the h*O products, which use psi2.
      if (this%hamiltonian%ccor_2c) psi_out(:, :, :) = (0.0_rp, 0.0_rp)

      ! First pass: v*psi and h*psi, as in the original velocity routine.

      ! Local Hamiltonian: site-specific impurity-region blocks.
      if (this%lattice%nmax /= 0) then
         !$omp parallel do default(shared) private(k, ih, nr, ineigh, nnmap, locham, distance, factor)
         do k = 1, this%lattice%nmax
            this%idum(k) = this%izero(k)
            ih = this%lattice%iz(k)
            nr = this%lattice%nn(k, 1)
            if (this%izero(k) /= 0) then
               call zgemm('n', 'n', nb, nrhs, nb, cone, this%hamiltonian%hall(:, :, 1, k), nb, &
                          psi_in(:, :, k), nb, cone, psi1(:, :, k), nb)
            end if
            if (nr >= 2) then
               do ineigh = 2, nr
                  nnmap = this%lattice%nn(k, ineigh)
                  if (nnmap /= 0) then
                     if (this%izero(nnmap) /= 0) then
                        call zgemm('n', 'n', nb, nrhs, nb, cone, this%hamiltonian%hall(:, :, ineigh, k), nb, &
                                   psi_in(:, :, nnmap), nb, cone, psi1(:, :, k), nb)
                        distance = dot_product(direction, this%transport_bond(:, ineigh, k))
                        factor = cmplx(0.0_rp, -distance, rp)
                        if (weighted) then
                           factor = factor*max(this%hamiltonian%velocity_scale(ih), &
                                               this%hamiltonian%velocity_scale(this%lattice%iz(nnmap)))
                        end if
                        call zgemm('n', 'n', nb, nrhs, nb, factor, this%hamiltonian%hall(:, :, ineigh, k), nb, &
                                   psi_in(:, :, nnmap), nb, cone, psi2(:, :, k), nb)
                        if (this%hamiltonian%ccor_2c) &
                           call zgemm('n', 'n', nb, nrhs, nb, factor, this%hamiltonian%hallcc(:, :, ineigh, k), nb, &
                                      psi_in(:, :, nnmap), nb, cone, psi_out(:, :, k), nb)
                        this%idum(k) = 1
                     end if
                  end if
               end do
            end if
         end do
         !$omp end parallel do
      end if

      ! Bulk Hamiltonian: blocks indexed by atom type.
      !$omp parallel do default(shared) private(k, ih, nr, ineigh, nnmap, locham, distance, factor)
      do k = nlimplus1, this%lattice%kk
         this%idum(k) = this%izero(k)
         ih = this%lattice%iz(k)
         nr = this%lattice%nn(k, 1)
         if (this%izero(k) /= 0) then
            call zgemm('n', 'n', nb, nrhs, nb, cone, this%hamiltonian%ee(:, :, 1, ih), nb, &
                       psi_in(:, :, k), nb, cone, psi1(:, :, k), nb)
         end if
         if (nr >= 2) then
            do ineigh = 2, nr
               nnmap = this%lattice%nn(k, ineigh)
               if (nnmap /= 0) then
                  if (this%izero(nnmap) /= 0) then
                     call zgemm('n', 'n', nb, nrhs, nb, cone, this%hamiltonian%ee(:, :, ineigh, ih), nb, &
                                psi_in(:, :, nnmap), nb, cone, psi1(:, :, k), nb)
                     distance = dot_product(direction, this%transport_bond(:, ineigh, k))
                     factor = cmplx(0.0_rp, -distance, rp)
                     if (weighted) then
                        factor = factor*max(this%hamiltonian%velocity_scale(ih), &
                                            this%hamiltonian%velocity_scale(this%lattice%iz(nnmap)))
                     end if
                     call zgemm('n', 'n', nb, nrhs, nb, factor, this%hamiltonian%ee(:, :, ineigh, ih), nb, &
                                psi_in(:, :, nnmap), nb, cone, psi2(:, :, k), nb)
                     if (this%hamiltonian%ccor_2c) &
                        call zgemm('n', 'n', nb, nrhs, nb, factor, this%hamiltonian%eecc(:, :, ineigh, ih), nb, &
                                   psi_in(:, :, nnmap), nb, cone, psi_out(:, :, k), nb)
                     this%idum(k) = 1
                  end if
               end if
            end do
         end if
      end do
      !$omp end parallel do

      ! Mapping update for both second-hop corrections.
      this%izero(:) = this%idum(:)

      ! Local Hamiltonian: site-specific impurity-region blocks.
      if (this%lattice%nmax /= 0) then
         !$omp parallel do default(shared) private(k, ih, nr, ineigh, nnmap, locham, distance, factor)
         do k = 1, this%lattice%nmax
            this%idum(k) = this%izero(k)
            ih = this%lattice%iz(k)
            nr = this%lattice%nn(k, 1)
            if (this%izero(k) /= 0) then
               call zgemm('n', 'n', nb, nb, nb, cone, this%hamiltonian%hall(:, :, 1, k), nb, &
                          this%hamiltonian%obarm(:, :, this%lattice%iz(k)), nb, czero, locham, nb)
               ! Missing old term: (h*o)*(v*psi), including the on-site h*o block.
               call zgemm('n', 'n', nb, nrhs, nb, cone, locham, nb, &
                          psi2(:, :, k), nb, cone, hohpsi(:, :, k), nb)
            end if
            if (nr >= 2) then
               do ineigh = 2, nr
                  nnmap = this%lattice%nn(k, ineigh)
                  if (nnmap /= 0) then
                     if (this%izero(nnmap) /= 0) then
                        call zgemm('n', 'n', nb, nb, nb, cone, this%hamiltonian%hall(:, :, ineigh, k), nb, &
                                   this%hamiltonian%obarm(:, :, this%lattice%iz(nnmap)), nb, czero, locham, nb)
                        ! Missing old term: (h*o)*(v*psi), including the on-site h*o block.
                        call zgemm('n', 'n', nb, nrhs, nb, cone, locham, nb, &
                                   psi2(:, :, nnmap), nb, cone, hohpsi(:, :, k), nb)
                        ! Original term: (v*o)*(h*psi), with v_ij = factor*h_ij.
                        distance = dot_product(direction, this%transport_bond(:, ineigh, k))
                        factor = cmplx(0.0_rp, -distance, rp)
                        if (weighted) then
                           factor = factor*max(this%hamiltonian%velocity_scale(ih), &
                                               this%hamiltonian%velocity_scale(this%lattice%iz(nnmap)))
                        end if
                        call zgemm('n', 'n', nb, nrhs, nb, factor, locham, nb, &
                                   psi1(:, :, nnmap), nb, cone, hohpsi(:, :, k), nb)
                        this%idum(k) = 1
                     end if
                  end if
               end do
            end if
         end do
         !$omp end parallel do
      end if

      ! Bulk Hamiltonian: blocks indexed by atom type.
      !$omp parallel do default(shared) private(k, ih, nr, ineigh, nnmap, locham, distance, factor)
      do k = nlimplus1, this%lattice%kk
         this%idum(k) = this%izero(k)
         ih = this%lattice%iz(k)
         nr = this%lattice%nn(k, 1)
         if (this%izero(k) /= 0) then
            call zgemm('n', 'n', nb, nb, nb, cone, this%hamiltonian%ee(:, :, 1, ih), nb, &
                       this%hamiltonian%obarm(:, :, this%lattice%iz(k)), nb, czero, locham, nb)
            ! Missing old term: (h*o)*(v*psi), including the on-site h*o block.
            call zgemm('n', 'n', nb, nrhs, nb, cone, locham, nb, &
                       psi2(:, :, k), nb, cone, hohpsi(:, :, k), nb)
         end if
         if (nr >= 2) then
            do ineigh = 2, nr
               nnmap = this%lattice%nn(k, ineigh)
               if (nnmap /= 0) then
                  if (this%izero(nnmap) /= 0) then
                     call zgemm('n', 'n', nb, nb, nb, cone, this%hamiltonian%ee(:, :, ineigh, ih), nb, &
                                this%hamiltonian%obarm(:, :, this%lattice%iz(nnmap)), nb, czero, locham, nb)
                     ! Missing old term: (h*o)*(v*psi), including the on-site h*o block.
                     call zgemm('n', 'n', nb, nrhs, nb, cone, locham, nb, &
                                psi2(:, :, nnmap), nb, cone, hohpsi(:, :, k), nb)
                     ! Original term: (v*o)*(h*psi), with v_ij = factor*h_ij.
                     distance = dot_product(direction, this%transport_bond(:, ineigh, k))
                     factor = cmplx(0.0_rp, -distance, rp)
                     if (weighted) then
                        factor = factor*max(this%hamiltonian%velocity_scale(ih), &
                                            this%hamiltonian%velocity_scale(this%lattice%iz(nnmap)))
                     end if
                     call zgemm('n', 'n', nb, nrhs, nb, factor, locham, nb, &
                                psi1(:, :, nnmap), nb, cone, hohpsi(:, :, k), nb)
                     this%idum(k) = 1
                  end if
               end if
            end do
         end if
      end do
      !$omp end parallel do

      ! Complete velocity: v*psi - v*o*h*psi - h*o*v*psi (+ v_cc*psi with ccor_2c).
      if (this%hamiltonian%ccor_2c) then
         psi_out(:, :, :) = psi_out(:, :, :) + psi2(:, :, :) - hohpsi(:, :, :)
      else
         psi_out(:, :, :) = psi2(:, :, :) - hohpsi(:, :, :)
      end if
      this%izero(:) = input_map(:)
      psi2(:, :, :) = (0.0_rp, 0.0_rp)
   end subroutine velo_hoh_vec_matmul

   !> @brief Apply the scaled Hamiltonian with HOH correction to a block state.
   !> @details Forms ((H-b)/a) psi_in using the two-sweep h - H O H + e_nu + l.s
   !>          representation. Chebyshev stochastic transport uses this as the
   !>          recurrence operator when hamiltonian%hoh is enabled.
   !> @param[inout] this Recursion object; uses HOH scratch arrays and light-cone maps.
   !> @param[in] psi_in Input block state, site-major as (nb,nb,nsite).
   !> @param[out] psi_out Scaled Hamiltonian action in the same layout.
   !> @param[in] a Hamiltonian scaling half-width.
   !> @param[in] b Hamiltonian scaling center.
   !> @param[inout] work Optional scratch planes 1:2 (psi2, hohpsi); defaults to the recursion members.
   !> @param[in] include_soc Optional; false omits H_SOC (default true).
   !> @note Mutates izero/idum to the support reached by the Hamiltonian action.
   module subroutine ham_hoh_vec_matmul(this, psi_in, psi_out, a, b, work, include_soc)
      class(recursion), target, intent(inout) :: this
      complex(rp), dimension(:, :, :), intent(in) :: psi_in
      complex(rp), dimension(:, :, :), intent(out) :: psi_out
      real(rp), intent(in) :: a, b
      complex(rp), target, contiguous, optional, intent(inout) :: work(:, :, :, :)
      logical, optional, intent(in) :: include_soc
      ! Local variables
      integer :: ineigh, ih, k, nr, nrhs, nnmap, nlimplus1
      integer :: input_map(size(psi_in, 3))
      complex(rp), dimension(nb, nb) :: locham
      complex(rp), pointer :: psi2(:, :, :), hohpsi(:, :, :)
      logical :: with_soc

      ! Name existing storage; no allocation or copy is performed here.
      if (present(work)) then
         psi2 => work(:, :, :, 1)
         hohpsi => work(:, :, :, 2)
      else
         psi2 => this%psi2
         hohpsi => this%hohpsi
      end if
      nrhs = size(psi_in, 2)
      nlimplus1 = this%lattice%nmax + 1
      with_soc = .true.
      if (present(include_soc)) with_soc = include_soc
      input_map(:) = this%izero(:)
      psi2(:, :, :) = (0.0_rp, 0.0_rp)
      hohpsi(:, :, :) = (0.0_rp, 0.0_rp)
      psi_out(:, :, :) = (0.0_rp, 0.0_rp)

      ! First pass: h*psi and the on-site E_nu/SOC terms.

      ! Local Hamiltonian: site-specific impurity-region blocks.
      if (this%lattice%nmax /= 0) then
         !$omp parallel do default(shared) private(k, ih, nr, ineigh, nnmap, locham)
         do k = 1, this%lattice%nmax
            this%idum(k) = this%izero(k)
            ih = this%lattice%iz(k)
            nr = this%lattice%nn(k, 1)
            if (this%izero(k) /= 0) then
               call zgemm('n', 'n', nb, nrhs, nb, cone, this%hamiltonian%hall(:, :, 1, k), nb, &
                          psi_in(:, :, k), nb, cone, psi2(:, :, k), nb)
               locham = this%hamiltonian%enim(:, :, ih)
               if (with_soc) locham = locham + this%hamiltonian%lsham(:, :, ih)
               call zgemm('n', 'n', nb, nrhs, nb, cone, locham, nb, &
                          psi_in(:, :, k), nb, cone, psi_out(:, :, k), nb)
               if (this%hamiltonian%ccor_2c) call zgemm('n', 'n', nb, nrhs, nb, cone, this%hamiltonian%hallcc(:, :, 1, k), nb, &
                                                         psi_in(:, :, k), nb, cone, psi_out(:, :, k), nb)
            end if
            if (nr >= 2) then
               do ineigh = 2, nr
                  nnmap = this%lattice%nn(k, ineigh)
                  if (nnmap /= 0) then
                     if (this%izero(nnmap) /= 0) then
                        call zgemm('n', 'n', nb, nrhs, nb, cone, this%hamiltonian%hall(:, :, ineigh, k), nb, &
                                   psi_in(:, :, nnmap), nb, cone, psi2(:, :, k), nb)
                        if (this%hamiltonian%ccor_2c) call zgemm('n', 'n', nb, nrhs, nb, cone, this%hamiltonian%hallcc(:, :, ineigh, k), nb, &
                                   psi_in(:, :, nnmap), nb, cone, psi_out(:, :, k), nb)
                        this%idum(k) = 1
                     end if
                  end if
               end do
            end if
         end do
         !$omp end parallel do
      end if

      ! Bulk Hamiltonian: blocks indexed by atom type.
      !$omp parallel do default(shared) private(k, ih, nr, ineigh, nnmap, locham)
      do k = nlimplus1, this%lattice%kk
         this%idum(k) = this%izero(k)
         ih = this%lattice%iz(k)
         nr = this%lattice%nn(k, 1)
         if (this%izero(k) /= 0) then
            call zgemm('n', 'n', nb, nrhs, nb, cone, this%hamiltonian%ee(:, :, 1, ih), nb, &
                       psi_in(:, :, k), nb, cone, psi2(:, :, k), nb)
            locham = this%hamiltonian%enim(:, :, ih)
            if (with_soc) locham = locham + this%hamiltonian%lsham(:, :, ih)
            call zgemm('n', 'n', nb, nrhs, nb, cone, locham, nb, &
                       psi_in(:, :, k), nb, cone, psi_out(:, :, k), nb)
            if (this%hamiltonian%ccor_2c) call zgemm('n', 'n', nb, nrhs, nb, cone, this%hamiltonian%eecc(:, :, 1, ih), nb, &
                                                      psi_in(:, :, k), nb, cone, psi_out(:, :, k), nb)
         end if
         if (nr >= 2) then
            do ineigh = 2, nr
               nnmap = this%lattice%nn(k, ineigh)
               if (nnmap /= 0) then
                  if (this%izero(nnmap) /= 0) then
                     call zgemm('n', 'n', nb, nrhs, nb, cone, this%hamiltonian%ee(:, :, ineigh, ih), nb, &
                                psi_in(:, :, nnmap), nb, cone, psi2(:, :, k), nb)
                     if (this%hamiltonian%ccor_2c) call zgemm('n', 'n', nb, nrhs, nb, cone, this%hamiltonian%eecc(:, :, ineigh, ih), nb, &
                                psi_in(:, :, nnmap), nb, cone, psi_out(:, :, k), nb)
                     this%idum(k) = 1
                  end if
               end if
            end do
         end if
      end do
      !$omp end parallel do

      ! Mapping update for the second hop in h*o*h.
      this%izero(:) = this%idum(:)

      ! Local Hamiltonian: site-specific impurity-region blocks.
      if (this%lattice%nmax /= 0) then
         !$omp parallel do default(shared) private(k, ih, nr, ineigh, nnmap, locham)
         do k = 1, this%lattice%nmax
            this%idum(k) = this%izero(k)
            ih = this%lattice%iz(k)
            nr = this%lattice%nn(k, 1)
            if (this%izero(k) /= 0) then
               call zgemm('n', 'n', nb, nb, nb, cone, this%hamiltonian%hall(:, :, 1, k), nb, &
                          this%hamiltonian%obarm(:, :, this%lattice%iz(k)), nb, czero, locham, nb)
               call zgemm('n', 'n', nb, nrhs, nb, cone, locham, nb, &
                          psi2(:, :, k), nb, cone, hohpsi(:, :, k), nb)
            end if
            if (nr >= 2) then
               do ineigh = 2, nr
                  nnmap = this%lattice%nn(k, ineigh)
                  if (nnmap /= 0) then
                     if (this%izero(nnmap) /= 0) then
                        call zgemm('n', 'n', nb, nb, nb, cone, this%hamiltonian%hall(:, :, ineigh, k), nb, &
                                   this%hamiltonian%obarm(:, :, this%lattice%iz(nnmap)), nb, czero, locham, nb)
                        call zgemm('n', 'n', nb, nrhs, nb, cone, locham, nb, &
                                   psi2(:, :, nnmap), nb, cone, hohpsi(:, :, k), nb)
                        this%idum(k) = 1
                     end if
                  end if
               end do
            end if
         end do
         !$omp end parallel do
      end if

      ! Bulk Hamiltonian: blocks indexed by atom type.
      !$omp parallel do default(shared) private(k, ih, nr, ineigh, nnmap, locham)
      do k = nlimplus1, this%lattice%kk
         this%idum(k) = this%izero(k)
         ih = this%lattice%iz(k)
         nr = this%lattice%nn(k, 1)
         if (this%izero(k) /= 0) then
            call zgemm('n', 'n', nb, nb, nb, cone, this%hamiltonian%ee(:, :, 1, ih), nb, &
                       this%hamiltonian%obarm(:, :, this%lattice%iz(k)), nb, czero, locham, nb)
            call zgemm('n', 'n', nb, nrhs, nb, cone, locham, nb, &
                       psi2(:, :, k), nb, cone, hohpsi(:, :, k), nb)
         end if
         if (nr >= 2) then
            do ineigh = 2, nr
               nnmap = this%lattice%nn(k, ineigh)
               if (nnmap /= 0) then
                  if (this%izero(nnmap) /= 0) then
                     call zgemm('n', 'n', nb, nb, nb, cone, this%hamiltonian%ee(:, :, ineigh, ih), nb, &
                                this%hamiltonian%obarm(:, :, this%lattice%iz(nnmap)), nb, czero, locham, nb)
                     call zgemm('n', 'n', nb, nrhs, nb, cone, locham, nb, &
                                psi2(:, :, nnmap), nb, cone, hohpsi(:, :, k), nb)
                     this%idum(k) = 1
                  end if
               end if
            end do
         end if
      end do
      !$omp end parallel do

      ! H = h - h*o*h + E_nu + H_SOC.
      psi_out(:, :, :) = psi2(:, :, :) - hohpsi(:, :, :) + psi_out(:, :, :)

      ! Do the scaling and shifting only after assembling the complete H.
      psi_out(:, :, :) = psi_out(:, :, :) - b*psi_in(:, :, :)
      psi_out(:, :, :) = psi_out(:, :, :)/a
      this%izero(:) = input_map(:)
      psi2(:, :, :) = (0.0_rp, 0.0_rp)
   end subroutine ham_hoh_vec_matmul

   !> @brief Apply the scaled no-HOH Hamiltonian to a block state.
   !> @details Forms ((H-b)/a) psi_in over the local and bulk real-space hopping
   !>          blocks. This is the legacy Chebyshev recurrence operator for
   !>          stochastic conductivity and related response moments.
   !> @param[inout] this Recursion object; updates idum to the propagated support.
   !> @param[in] psi_in Input block state, site-major as (nb,nb,nsite).
   !> @param[out] psi_out Scaled Hamiltonian action in the same layout.
   !> @param[in] a Hamiltonian scaling half-width.
   !> @param[in] b Hamiltonian scaling center.
   !> @param[in] include_soc Optional; false omits H_SOC (default true).
   !> @note Includes ccor_2c blocks when hamiltonian%ccor_2c is set.
   module subroutine ham_vec_matmul(this, psi_in, psi_out, a, b, include_soc)
      class(recursion), intent(inout) :: this
      complex(rp), dimension(:, :, :), intent(in) :: psi_in
      complex(rp), dimension(:, :, :), intent(out) :: psi_out
      real(rp), intent(in) :: a, b
      logical, intent(in), optional :: include_soc
      logical :: with_soc
      integer :: nrhs
      ! Local variables
      integer :: ineigh, ih, k, nr, hblocksize, nat, nnmap, nlimplus1
      complex(rp), dimension(nb, nb) :: locham
      hblocksize = nb
      nat = this%lattice%kk
      with_soc = .true.
      if (present(include_soc)) with_soc = include_soc
      nrhs = size(psi_in, 2)

      psi_out(:, :, :) = (0.0d0, 0.0d0)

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
               if (with_soc) locham = locham + this%hamiltonian%lsham(1:nb, 1:nb, ih)
               if (this%hamiltonian%ccor_2c) locham = locham + this%hamiltonian%hallcc(1:nb, 1:nb, 1, k)
               call zgemm('n', 'n', nb, nrhs, nb, cone, locham, nb, psi_in(:, :, k), nb, cone, psi_out(:, :, k), nb)
            end if
            if (nr >= 2) then
               do ineigh = 2, nr ! Loop on the neighbouring
                  nnmap = this%lattice%nn(k, ineigh)
                  if (nnmap /= 0) then
                     if (this%izero(nnmap) /= 0) then
                        if (this%hamiltonian%ccor_2c) then
                           call zgemm('n', 'n', nb, nrhs, nb, cone, this%hamiltonian%hall(:, :, ineigh, k) + this%hamiltonian%hallcc(:, :, ineigh, k), nb, psi_in(:, :, nnmap), nb, cone, psi_out(:, :, k), nb)
                        else
                           call zgemm('n', 'n', nb, nrhs, nb, cone, this%hamiltonian%hall(:, :, ineigh, k), nb, psi_in(:, :, nnmap), nb, cone, psi_out(:, :, k), nb)
                        end if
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
            if (with_soc) locham = locham + this%hamiltonian%lsham(1:nb, 1:nb, ih)
            if (this%hamiltonian%ccor_2c) locham = locham + this%hamiltonian%eecc(1:nb, 1:nb, 1, ih)
            call zgemm('n', 'n', nb, nrhs, nb, cone, locham, nb, psi_in(:, :, k), nb, cone, psi_out(:, :, k), nb)
         end if
         if (nr >= 2) then
            do ineigh = 2, nr ! Loop in the neighbouring
               nnmap = this%lattice%nn(k, ineigh)
               if (nnmap == 0) cycle
               if (this%izero(nnmap) /= 0) then
                  if (this%hamiltonian%ccor_2c) then
                     call zgemm('n', 'n', nb, nrhs, nb, cone, this%hamiltonian%ee(:, :, ineigh, ih) + this%hamiltonian%eecc(:, :, ineigh, ih), nb, psi_in(:, :, nnmap), nb, cone, psi_out(:, :, k), nb)
                  else
                     call zgemm('n', 'n', nb, nrhs, nb, cone, this%hamiltonian%ee(:, :, ineigh, ih), nb, psi_in(:, :, nnmap), nb, cone, psi_out(:, :, k), nb)
                  end if
                  this%idum(k) = 1
               end if
            end do ! End of the loop in the neighbouring
         end if
      end do ! End loop in the clust
      !$omp end parallel do
      ! Do the scaling and shifting
      psi_out(:, :, :) = psi_out(:, :, :) - b*psi_in(:, :, :)
      psi_out(:, :, :) = psi_out(:, :, :)/a 
   end subroutine ham_vec_matmul

   !> @brief Cache the physical bond vectors d_ij of every site and neighbor slot in transport_bond.
   !> @details Periodic systems use the wrapped minimum image (f_wrap_coord_diff); ambiguous images are fatal.
   module subroutine setup_kubo_bonds(this)
      class(recursion), intent(inout) :: this
      real(rp), allocatable :: coord(:, :)
      real(rp) :: bond(3)
      integer :: k, ineigh, j
      logical :: ambiguous

      if (allocated(this%hamiltonian%effective_bond)) then
         this%transport_bond = this%hamiltonian%effective_bond
         return
      end if
      if (allocated(this%transport_bond)) deallocate(this%transport_bond)
      allocate(this%transport_bond(3, size(this%lattice%nn, 2), this%lattice%kk))
      this%transport_bond = 0.0_rp
      if (this%lattice%pbc) then
         allocate(coord(3, this%lattice%kk))
         coord = this%lattice%cr(:, 1:this%lattice%kk)*this%lattice%alat
      end if
      do k = 1, this%lattice%kk
         do ineigh = 2, this%lattice%nn(k, 1)
            j = this%lattice%nn(k, ineigh)
            if (j == 0) cycle
            if (this%lattice%pbc) then
               call this%lattice%f_wrap_coord_diff(this%lattice%kk, coord, k, j, bond, ambiguous)
               if (ambiguous) then
                  call g_logger%fatal('Ambiguous periodic transport bond: enlarge the supercell', __FILE__, __LINE__)
               end if
               this%transport_bond(:, ineigh, k) = -bond
            else
               this%transport_bond(:, ineigh, k) = &
                  (this%lattice%cr(:, k)-this%lattice%cr(:, j))*this%lattice%alat
            end if
         end do
      end do
   end subroutine setup_kubo_bonds

   !> @brief Select the operators of the output (slot a) and input (slot b) of the linear response and their directions.
   module subroutine setup_kubo_operators(this, linear_out, linear_in)
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      class(recursion), intent(inout) :: this
      character(len=*), intent(in) :: linear_out, linear_in
      real(rp) :: norm_a, norm_b
      call this%setup_kubo_bonds()
      norm_a = norm2(this%hamiltonian%v_alpha)
      norm_b = norm2(this%hamiltonian%v_beta)
      if (.not. ieee_is_finite(norm_a) .or. .not. ieee_is_finite(norm_b)) then
         call g_logger%fatal('Transport directions must be finite', __FILE__, __LINE__)
      end if
      if (norm_a <= tiny(1.0_rp) .or. norm_b <= tiny(1.0_rp)) then
         call g_logger%fatal('Transport directions must be nonzero', __FILE__, __LINE__)
      end if
      this%transport_dir_a = this%hamiltonian%v_alpha/norm_a
      this%transport_dir_b = this%hamiltonian%v_beta/norm_b
      call this%set_kubo_operator_slot(linear_in, 'b')
      call this%set_kubo_operator_slot(linear_out, 'a')
      ! All transport intermediates traverse the complete cluster. The legacy
      ! recursion mask is not used by this path and cannot truncate two-hop terms.
      this%idum = 1
   end subroutine setup_kubo_operators

   !> @brief Configure transport_kind_x and transport_q_x of one slot from the operator type and the polarization.
   module subroutine set_kubo_operator_slot(this, op_type, slot)
      class(recursion), intent(inout) :: this
      character(len=*), intent(in) :: op_type, slot
      character(len=10) :: pol
      character(len=16) :: kind
      complex(rp) :: q(nb,nb)
      select case(slot)
      case('a')
         pol = this%hamiltonian%pol_alpha
      case('b')
         pol = this%hamiltonian%pol_beta
      case default
         call g_logger%fatal('Invalid Kubo operator slot: '//trim(slot), __FILE__, __LINE__)
      end select
      q = (0.0_rp, 0.0_rp)
      kind = 'current'
      select case(trim(op_type))
      case('charge')
         kind = 'charge'
      case('spin', 'spin_accumulation', 'spin_torque_onsite', 'spin_torque', 'spin_soc_torque', 'soc_spin_torque')
         call select_spin_operator(pol, q)
      case('orbital', 'orbital_accumulation', 'orbital_torque')
         call select_orbital_operator(pol, q)
      case('quadrupole', 'oap', 'quadrupole_accumulation', 'oap_accumulation')
         call select_quadrupole_operator(pol, q)
      case('octupole', 'octupole_current', 'octupole_accumulation')
         call select_octupole_operator(pol, q)
      case default
         call g_logger%fatal('Unknown linear-response operator type: '//trim(op_type), __FILE__, __LINE__)
      end select
      select case(trim(op_type))
      case('spin_accumulation', 'orbital_accumulation', 'quadrupole_accumulation', &
           'oap_accumulation', 'octupole_accumulation')
         kind = 'local'
      case('spin_torque_onsite')
         if (slot /= 'a') call g_logger%fatal('spin_torque_onsite is an output operator', __FILE__, __LINE__)
         kind = 'onsite_torque'
      case('spin_torque', 'orbital_torque')
         kind = trim(op_type)
      case('spin_soc_torque', 'soc_spin_torque')
         kind = 'soc_torque'
      end select
      select case(slot)
      case('a')
         this%transport_kind_a = kind
         this%transport_q_a = q
      case('b')
         this%transport_kind_b = kind
         this%transport_q_b = q
      end select
   end subroutine set_kubo_operator_slot

   !> @brief Apply the operator of slot a (linear_out) or b (linear_in) to a block state.
   module subroutine apply_kubo_operator(this, slot, psi, out, work)
      class(recursion), intent(inout) :: this
      character(len=*), intent(in) :: slot
      complex(rp), contiguous, intent(in) :: psi(:,:,:)
      complex(rp), contiguous, intent(out) :: out(:,:,:)
      complex(rp), contiguous, intent(inout) :: work(:, :, :, :)
      select case(slot)
      case('a')
         call this%kubo_operator_vec_matmul(this%transport_kind_a, this%transport_q_a, &
              this%transport_dir_a, .false., psi, out, work)
      case('b')
         call this%kubo_operator_vec_matmul(this%transport_kind_b, this%transport_q_b, &
              this%transport_dir_b, .true., psi, out, work)
      case default
         call g_logger%fatal('Invalid Kubo slot', __FILE__, __LINE__)
      end select
   end subroutine apply_kubo_operator

   !> @brief True when every bulk site has the neighbor types and bond vectors of the representative site of its type.
   !> @details The fast kernel stores bond and operator blocks per atom type, built from atlist(type).
   logical function bonds_follow_type(this)
      class(recursion), intent(in) :: this
      integer :: k, m, j, jr, t, ia

      bonds_follow_type = .true.
      do k = 1, this%lattice%kk
         t = this%lattice%iz(k)
         ia = this%lattice%atlist(t)
         if (this%lattice%nn(k, 1) > this%lattice%nn(ia, 1)) bonds_follow_type = .false.
         if (.not. bonds_follow_type) return
         do m = 2, this%lattice%nn(k, 1)
            j = this%lattice%nn(k, m)
            if (j == 0) cycle
            jr = this%lattice%nn(ia, m)
            if (jr == 0) bonds_follow_type = .false.
            if (.not. bonds_follow_type) return
            if (this%lattice%iz(j) /= this%lattice%iz(jr)) bonds_follow_type = .false.
            if (maxval(abs(this%transport_bond(:, m, k) - this%transport_bond(:, m, ia))) > 1.0e-8_rp) bonds_follow_type = .false.
            if (.not. bonds_follow_type) return
         end do
      end do
   end function bonds_follow_type

   !> @brief True for the torques, which the kernel does not apply with hoh (they need the hoh Hamiltonian action).
   logical function needs_hoh_sweeps(kind)
      character(len=*), intent(in) :: kind
      needs_hoh_sweeps = kind == 'spin_torque' .or. kind == 'orbital_torque'
   end function needs_hoh_sweeps

   !> @brief Reason why the fast kernel cannot run the configured transport; blank when it can.
   function fast_kernel_obstacle(this) result(reason)
      class(recursion), intent(in) :: this
      character(len=64) :: reason

      reason = ' '
      if (this%control%response_projection == 'local' .or. this%transport_kind_a == 'onsite_torque') then
         reason = 'observable projection or onsite torque'
         return
      end if
      if (this%hamiltonian%ccor_2c) then
         reason = 'ccor_2c'
      else if (this%lattice%nmax /= 0) then
         reason = 'impurity sites'
      else if (size(this%hamiltonian%ee, 3) /= size(this%lattice%nn, 2)) then
         reason = 'hopping blocks and neighbor map differ in size'
      else if (this%hamiltonian%hoh .and. (needs_hoh_sweeps(this%transport_kind_a) .or. needs_hoh_sweeps(this%transport_kind_b))) then
         reason = 'hoh with torque operators'
      else if (.not. bonds_follow_type(this)) then
         reason = 'bonds differ between sites of one atom type'
      end if
   end function fast_kernel_obstacle

   !> @brief Per-type blocks v (and vo = v*obarm for the hoh velocity) of one Kubo operator, as the fast kernel applies them.
   !> @details Same operators as kubo_operator_vec_matmul, written as sum over neighbor slots of a block times psi:
   !>          charge -i d.dir ee, current (q V + V q)/2, local q, torques -i[q, H_part], soc torque -i[q, lsham] (slot 1 is on-site).
   !>          With hoh a current keeps the velocity blocks of the charge: the kernel applies q around the hoh velocity.
   subroutine kernel_operator_blocks(this, kind, q, direction, weighted, v, vo)
      class(recursion), intent(in) :: this
      character(len=*), intent(in) :: kind
      complex(rp), intent(in) :: q(:, :)
      real(rp), intent(in) :: direction(3)
      logical, intent(in) :: weighted
      complex(rp), intent(out) :: v(:, :, :, :), vo(:, :, :, :)
      complex(rp), parameter :: minus_i = (0.0_rp, -1.0_rp)
      complex(rp) :: vel(nb, nb), blk(nb, nb)
      real(rp) :: scale
      integer :: t, ia, m, j

      v = czero
      vo = czero
      do t = 1, this%lattice%ntype
         ia = this%lattice%atlist(t)
         select case (kind)
         case ('local')
            v(:, :, 1, t) = q
         case ('soc_torque')
            blk = this%hamiltonian%lsham(:, :, t)
            v(:, :, 1, t) = minus_i*(matmul(q, blk) - matmul(blk, q))
         case ('spin_torque', 'orbital_torque')
            do m = 1, this%lattice%nn(ia, 1)
               if (m > 1) then
                  if (this%lattice%nn(ia, m) == 0) cycle
               end if
               blk = this%hamiltonian%ee(:, :, m, t)
               if (m == 1 .and. kind == 'orbital_torque') blk = blk + this%hamiltonian%lsham(:, :, t)
               v(:, :, m, t) = minus_i*(matmul(q, blk) - matmul(blk, q))
            end do
         case ('charge', 'current')
            do m = 2, this%lattice%nn(ia, 1)
               j = this%lattice%nn(ia, m)
               if (j == 0) cycle
               scale = 1.0_rp
               if (weighted) scale = max(this%hamiltonian%velocity_scale(t), this%hamiltonian%velocity_scale(this%lattice%iz(j)))
               vel = cmplx(0.0_rp, -scale*dot_product(direction, this%transport_bond(:, m, ia)), rp)*this%hamiltonian%ee(:, :, m, t)
               if (kind == 'charge' .or. this%hamiltonian%hoh) then
                  v(:, :, m, t) = vel
                  if (this%hamiltonian%hoh) vo(:, :, m, t) = matmul(vel, this%hamiltonian%obarm(:, :, this%lattice%iz(j)))
               else
                  v(:, :, m, t) = 0.5_rp*(matmul(q, vel) + matmul(vel, q))
               end if
            end do
         case default
            call g_logger%fatal('Invalid Kubo response kind: '//trim(kind), __FILE__, __LINE__)
         end select
      end do
   end subroutine kernel_operator_blocks

   ! Each reference column still visits every propagated orbital and site.
   module subroutine transport_moment_diagonal(left, right, diagonal)
      complex(rp), contiguous, intent(in) :: left(:, :, :), right(:, :, :)
      complex(rp), intent(out) :: diagonal(:)
      integer :: site, l

      diagonal = czero
      do site = 1, size(left, 3)
         do l = 1, size(diagonal)
            ! For complex arguments DOT_PRODUCT conjugates the left state.
            diagonal(l) = diagonal(l) + dot_product(left(:, l, site), right(:, l, site))
         end do
      end do
   end subroutine transport_moment_diagonal

   ! Stage 1 takes adjoints of the physical Hamiltonian and input velocity.
   ! Check the directed products before using those identities. Bond weights
   ! are symmetric and setup_kubo_bonds supplies opposite displacements.
   subroutine check_projection_hamiltonian(this)
      class(recursion), intent(in) :: this
      integer :: site, other, slot, reverse, k, t
      complex(rp) :: forward(nb, nb), backward(nb, nb)
      real(rp) :: max_residual
      logical :: used_bond_tol
      used_bond_tol = .false.
      max_residual = 0.0_rp
      do site = 1, this%lattice%kk
         t = this%lattice%iz(site)
         call check_pair(this%hamiltonian%lsham(:, :, t), this%hamiltonian%lsham(:, :, t), site, site, .false.)
         if (this%hamiltonian%hoh) then
            call check_pair(this%hamiltonian%obarm(:, :, t), this%hamiltonian%obarm(:, :, t), site, site, .false.)
            call check_pair(this%hamiltonian%enim(:, :, t), this%hamiltonian%enim(:, :, t), site, site, .false.)
         end if
         do slot = 1, this%lattice%nn(site, 1)
            other = site
            if (slot > 1) other = this%lattice%nn(site, slot)
            if (other == 0) cycle
            ! The representation stores one directed block per neighbor.
            if (slot > 1 .and. count(this%lattice%nn(site, 2:this%lattice%nn(site, 1)) == other) /= 1) &
               call g_logger%fatal('Stage 1 requires unique directed neighbor slots', __FILE__, __LINE__)
            reverse = 1
            if (slot > 1) then
               reverse = 0
               do k = 2, this%lattice%nn(other, 1)
                  if (this%lattice%nn(other, k) == site) reverse = k
               end do
            end if
            call get_block(site, slot, forward)
            backward = czero
            if (reverse > 0) call get_block(other, reverse, backward)
            call check_pair(forward, backward, site, other, slot > 1 .and. reverse > 0)
         end do
      end do
      if (used_bond_tol) call g_logger%warning('Stage 1 accepted offsite nonreciprocity with projection_bond_tol (Ry) = '// &
         fmt('es12.4',this%control%projection_bond_tol), __FILE__, __LINE__)
      call g_logger%info('Stage 1 max directed block adjoint residual (Ry for h) = '// &
                         fmt('es12.4',max_residual), __FILE__, __LINE__)
   contains
      subroutine get_block(i, m, block)
         integer, intent(in) :: i, m
         complex(rp), intent(out) :: block(nb, nb)
         if (i <= this%lattice%nmax) then
            block = this%hamiltonian%hall(:, :, m, i)
         else
            block = this%hamiltonian%ee(:, :, m, this%lattice%iz(i))
         end if
      end subroutine get_block
      subroutine check_pair(x, y, i, j, paired_bond)
         complex(rp), intent(in) :: x(:, :), y(:, :)
         integer, intent(in) :: i, j
         logical, intent(in) :: paired_bond
         real(rp) :: residual
         residual = maxval(abs(x - conjg(transpose(y))))
         max_residual = max(max_residual, residual)
         if (residual <= 1.e-11_rp*max(1.0_rp, maxval(abs(x)), maxval(abs(y)))) return
         if (paired_bond .and. i /= j .and. residual <= this%control%projection_bond_tol) then
            used_bond_tol = .true.
            return
         end if
         call g_logger%fatal('Stage 1 requires Hermitian transport: sites '//int2str(i)//', '//int2str(j)// &
                                ', max block residual = '//fmt('es12.4',residual), __FILE__, __LINE__)
      end subroutine check_pair
   end subroutine check_projection_hamiltonian

   ! Extract one physical onsite block with the same unscaled action used by KPM.
   subroutine site_torque(this, site, seed, image, work, torque)
      class(recursion), intent(inout) :: this
      integer, intent(in) :: site
      complex(rp), contiguous, intent(inout) :: seed(:, :, :), image(:, :, :), work(:, :, :, :)
      complex(rp), intent(out) :: torque(nb, nb)
      complex(rp) :: h(nb, nb)
      real(rp) :: residual
      integer :: l

      seed = czero
      do l = 1, nb
         seed(l, l, site) = cone
      end do
      this%izero = 0
      this%izero(site) = 1
      call this%kubo_ham_vec_matmul(seed, image, work, include_soc=.false.)
      h = image(:, :, site)
      residual = maxval(abs(h - conjg(transpose(h))))
      if (.not. (residual <= 1.0e-11_rp*max(1.0_rp, maxval(abs(h))))) &
         call g_logger%fatal('Non-Hermitian effective onsite block at site '//int2str(site)// &
                             ', max residual = '//fmt('es12.4',residual), __FILE__, __LINE__)
      torque = -i_unit*(matmul(this%transport_q_a, h) - matmul(h, this%transport_q_a))
   end subroutine site_torque

   !> @brief Compute two-index stochastic Chebyshev moments for transport.
   !> @details Builds mu_nm_stochastic = <r|T_m(H) v_a T_n(H) v_b|r> for charge,
   !>          spin, orbital, accumulation, and torque conductivity routes. The
   !>          starting states are either representative atom types or random
   !>          vectors, selected by control%cond_calctype.
   !> @param[inout] this Recursion object; fills compact or full transport moments.
   !> @note control%transport_backend selects the matrix-free loops ('legacy') or the single-precision kernel ('fast_sp'); the
   !>       kernel falls back to the loops, with a warning, for setups it does not cover. 'gpu' is fatal.
   module subroutine compute_moments_stochastic(this)
      use mpi_mod, only: rank, numprocs, ierr
#ifdef USE_MPI
      use mpi
#endif
      class(recursion), intent(inout) :: this
      ! Local variables
      integer :: i, j, k, m, n, hblocksize, nat, loop_over, order
      integer :: seed_size, seed_i, seed_status, seed_ios, random_seed_value, seed_length
      integer, allocatable :: seed_values(:)
      integer(int64) :: matrix_dimension, nnz, host_moment_bytes
      complex(rp), dimension(nb, nb) :: dum
      complex(rp) :: diagonal(nb), vertex(nb, nb)
      complex(rp), dimension(:, :, :), allocatable :: psiref, w0, w1, w2, right_vec, v0, v1, v2, mu_left
      complex(rp), dimension(:, :, :, :), allocatable :: left_vec, work
      complex(rp), dimension(:, :, :, :), allocatable :: kernel_v_a, kernel_v_b, kernel_vo_a, kernel_vo_b
      complex(rp), dimension(:, :, :, :), allocatable :: psi_batch, mu_batch
      complex(rp), dimension(:, :, :), allocatable :: mu_left_batch
      integer, allocatable :: batch_trace(:)
      integer :: nbatch, gpu_prec
      real(rp) :: a, b, rng, emin_win, emax_win
      logical :: deterministic_random_seed, use_fast, use_gpu, compact, owned
      character(len=64) :: obstacle
      character(len=64) :: random_seed_text

      order = this%control%cond_ll
      hblocksize = nb
      nat = this%lattice%kk

      ! General procedures
      call resolve_chebyshev_window(this, emin_win, emax_win)
      ! Same scaling constant as calculate_gamma_nm, so that moments and reconstruction agree.
      a = (emax_win - emin_win)/(2 - 0.3)
      b = (emax_win + emin_win)/2.0_rp

      if (trim(this%control%transport_backend) == 'gpu') &
         call g_logger%fatal('control%transport_backend = gpu is not used; GPU transport moments are selected '// &
                             'with control%gpu_plugin = .true.', __FILE__, __LINE__)

      select case(this%control%cond_calctype)
      case('per_type')
         loop_over = this%lattice%ntype
      case('random_vec')
         ! The estimator averages Tr/kk over all sites, which is the cell trace per atom only
         ! when every site is a bulk site of a periodic supercell.
         if (.not. this%lattice%pbc) call g_logger%fatal('cond_calctype = random_vec needs a periodic '// &
            'supercell (lattice pbc = .true.); in a cluster the surface sites enter the average', __FILE__, __LINE__)
         loop_over = this%control%random_vec_num
      end select

      ! For paired CPU evidence, an optional benchmark environment seed
      ! initializes the intrinsic Fortran generator once per transport request.
      ! Without it, retain the historical random_seed() behavior.
      deterministic_random_seed = .false.
      random_seed_text = ''
      if (trim(this%control%cond_calctype) == 'random_vec') then
         call get_environment_variable('RSLMTO_KPM_RANDOM_SEED', random_seed_text, length=seed_length, status=seed_status)
         seed_length = min(seed_length, len(random_seed_text))
         if (seed_status == 0 .and. seed_length > 0) then
            read(random_seed_text(1:seed_length), *, iostat=seed_ios) random_seed_value
            if (seed_ios == 0) then
               call random_seed(size=seed_size)
               allocate(seed_values(seed_size))
               do seed_i = 1, seed_size
                  seed_values(seed_i) = random_seed_value + 104729*(seed_i - 1)
               end do
               call random_seed(put=seed_values)
               deallocate(seed_values)
               deterministic_random_seed = .true.
               call g_logger%info('KPM random-vector seed='//trim(random_seed_text(1:seed_length)), __FILE__, __LINE__)
            end if
         end if
      end if

      allocate(psiref(hblocksize, hblocksize, this%lattice%kk))
      allocate(w0(hblocksize, hblocksize, this%lattice%kk), &
         w1(hblocksize, hblocksize, this%lattice%kk), right_vec(hblocksize, hblocksize, this%lattice%kk))
      allocate(w2(hblocksize, hblocksize, this%lattice%kk), &
         v0(hblocksize, hblocksize, this%lattice%kk), v1(hblocksize, hblocksize, this%lattice%kk))
      allocate(v2(hblocksize, hblocksize, this%lattice%kk), work(hblocksize, hblocksize, this%lattice%kk, 6))

      matrix_dimension = int(nb, int64)*int(nat, int64)
      if (size(this%lattice%nn, 2) > 1) then
         nnz = int(count(this%lattice%nn(:, 2:) > 0), int64)*int(nb, int64)*int(nb, int64)
      else
         nnz = 0_int64
      end if
      call g_kpm_profile%configure('cpu_legacy', 'fp64', 'cpu_blas', 'fp64', &
         trim(this%control%cond_calctype), matrix_dimension, nnz, this%control%cond_ll, &
         this%control%lld, loop_over)

      call g_kpm_profile%start('P_operator_setup')
      call this%setup_kubo_operators(this%control%linear_out, this%control%linear_in)
      if (this%control%response_projection == 'local' .or. this%transport_kind_a == 'onsite_torque') then
         if (this%hamiltonian%local_axis .or. this%hamiltonian%magnetic_representation /= 'periodic_nc') &
            call g_logger%fatal('Stage 1 supports the global periodic_nc spin frame', __FILE__, __LINE__)
         if (this%hamiltonian%imported_effective .or. this%hamiltonian%ccor_2c) &
            call g_logger%fatal('Stage 1 import and CCOR require independent operator validation', __FILE__, __LINE__)
         call g_logger%info('Stage 1 observable='//trim(this%control%linear_out)//' projection='// &
                            trim(this%control%response_projection)//' global spin frame, legacy FP64 moments', &
                            __FILE__, __LINE__)
         call check_projection_hamiltonian(this)
      end if
      if (allocated(this%torque_onsite)) deallocate(this%torque_onsite)
      if (this%transport_kind_a == 'onsite_torque' .and. this%control%response_projection == 'seed') then
         allocate(this%torque_onsite(nb, nb, nat))
         do k = 1, nat
            call site_torque(this, k, psiref, w1, work, vertex)
            this%torque_onsite(:, :, k) = vertex
         end do
      end if
      ! gpu_plugin takes precedence over transport_backend, as for the other recursion routes. The GPU
      ! engine applies the fast-kernel operator blocks; under hoh it applies the hoh velocity to both slots.
      use_gpu = .false.
      if (gpu_plugin_ready(this, 'compute_moments_stochastic()', allow_hoh=.true.)) then
         obstacle = fast_kernel_obstacle(this)
         if (len_trim(obstacle) == 0 .and. this%hamiltonian%hoh .and. &
             (this%transport_kind_a /= 'charge' .or. this%transport_kind_b /= 'charge')) &
            obstacle = 'hoh with operators other than charge'
         if (len_trim(obstacle) == 0 .and. trim(this%control%cheb_backend) == 'fast' .and. &
             trim(this%control%cpu_reconstruction_precision) == 'fp32') &
            obstacle = 'cpu_reconstruction_precision = fp32'
         use_gpu = len_trim(obstacle) == 0
         if (.not. use_gpu) call g_logger%warning('gpu_plugin transport moments are not available for this setup ('// &
                                                  trim(obstacle)//'); using the CPU route', __FILE__, __LINE__)
      end if
      use_fast = .false.
      if (.not. use_gpu .and. trim(this%control%transport_backend) == 'fast_sp') then
         obstacle = fast_kernel_obstacle(this)
         use_fast = len_trim(obstacle) == 0
         if (.not. use_fast) call g_logger%warning('transport_backend = fast_sp is not available for this setup ('// &
                                                   trim(obstacle)//'); using the legacy loops', __FILE__, __LINE__)
      end if
      if (use_fast .or. use_gpu) then
         allocate(kernel_v_a(nb, nb, size(this%lattice%nn, 2), this%lattice%ntype), kernel_v_b(nb, nb, size(this%lattice%nn, 2), this%lattice%ntype), &
                  kernel_vo_a(nb, nb, size(this%lattice%nn, 2), this%lattice%ntype), kernel_vo_b(nb, nb, size(this%lattice%nn, 2), this%lattice%ntype))
         call kernel_operator_blocks(this, this%transport_kind_a, this%transport_q_a, this%transport_dir_a, .false., kernel_v_a, kernel_vo_a)
         call kernel_operator_blocks(this, this%transport_kind_b, this%transport_q_b, this%transport_dir_b, .true., kernel_v_b, kernel_vo_b)
      end if
      ! The left states of the legacy loops are the largest host buffer; the kernels keep their own.
      allocate(left_vec(hblocksize, hblocksize, this%lattice%kk, merge(0, this%control%cond_ll, use_fast .or. use_gpu)))
      allocate(mu_left(nb, nb, merge(0, this%control%cond_ll, use_fast)))
      if (use_gpu) then
         call this%gpu_plugin_upload_hamiltonian()
         ! fp64 unless gpu_precision is set: fp32 transport is measured, not the default.
         gpu_prec = this%gpu_precision_code()
         if (len_trim(this%control%gpu_precision) == 0) gpu_prec = 1
         call this%gpu_backend%set_precision(gpu_prec)
         call this%gpu_backend%set_velocity(kernel_v_a, kernel_v_b, kernel_vo_a, kernel_vo_b)
         call g_logger%info('GPU transport moments in '//merge('fp64', 'fp32', gpu_prec == 1), __FILE__, __LINE__)
         nbatch = 0
         allocate(psi_batch(nb, nb, nat, this%control%gpu_stochastic_block), &
                  mu_batch(order, order, nb, this%control%gpu_stochastic_block), &
                  mu_left_batch(order, nb, this%control%gpu_stochastic_block), &
                  batch_trace(this%control%gpu_stochastic_block))
         call g_kpm_profile%configure('gpu_cuda', merge('fp64', 'fp32', gpu_prec == 1), 'cpu_blas', 'fp64', &
            trim(this%control%cond_calctype), matrix_dimension, nnz, this%control%cond_ll, &
            this%control%lld, loop_over)
      end if
      if (use_fast) then
         call cheb_fast_reset_cache()
         call g_kpm_profile%configure('cpu_fast', 'fp32', &
            merge('cpu_cblas', 'cpu_blas ', trim(this%control%cpu_reconstruction_precision) == 'fp32'), &
            merge('fp32', 'fp64', trim(this%control%cpu_reconstruction_precision) == 'fp32'), &
            trim(this%control%cond_calctype), matrix_dimension, nnz, this%control%cond_ll, &
            this%control%lld, loop_over)
      end if
      call g_kpm_profile%stop('P_operator_setup')

      ! The fast-SP fallback runs the same FP64 loops as explicit legacy.
      ! A selected fast kernel or an FP32 reconstruction needs full moments.
      compact = .not. use_fast .and. &
         .not. (trim(this%control%cheb_backend) == 'fast' .and. &
                trim(this%control%cpu_reconstruction_precision) == 'fp32')
      if (allocated(this%mu_nm_diag)) deallocate(this%mu_nm_diag)
      if (allocated(this%mu_nm_stochastic)) deallocate(this%mu_nm_stochastic)
      if (compact) then
#ifdef USE_SAFE_ALLOC
         call g_safe_alloc%allocate('recursion.mu_nm_diag', this%mu_nm_diag, [order, order, nb, loop_over])
#else
         allocate(this%mu_nm_diag(order, order, nb, loop_over))
#endif
         this%mu_nm_diag = czero
         host_moment_bytes = size(this%mu_nm_diag, kind=int64)*int(storage_size(this%mu_nm_diag)/8, int64)
         call g_kpm_profile%set_moment_memory(0_int64, 0_int64, host_compact_bytes=host_moment_bytes)
      else
         allocate(this%mu_nm_stochastic(nb, nb, order, order, loop_over))
         this%mu_nm_stochastic = czero
         host_moment_bytes = size(this%mu_nm_stochastic, kind=int64)*int(storage_size(this%mu_nm_stochastic)/8, int64)
         call g_kpm_profile%set_moment_memory(0_int64, host_moment_bytes)
      end if

      do i = 1, loop_over
         ! Traces are independent: rank r computes traces r+1, r+1+numprocs, ... Every rank
         ! still draws each random vector, so the vector of a trace does not depend on numprocs.
         owned = mod(i - 1, numprocs) == rank
         call g_kpm_profile%start('P_trace_setup')
         if (.not. deterministic_random_seed) call random_seed()

         if (this%control%response_projection == 'local') then
            vertex = this%transport_q_a
            if (this%transport_kind_a == 'onsite_torque') &
               call site_torque(this, this%lattice%atlist(i), psiref, w1, work, vertex)
         end if

         ! Initializing wave functions
         v0(:, :, :) = (0.0d0, 0.0d0)
         v1(:, :, :) = (0.0d0, 0.0d0)
         v2(:, :, :) = (0.0d0, 0.0d0)
         psiref(:, :, :) = (0.0d0, 0.0d0)
         w0(:, :, :) = (0.0d0, 0.0d0)
         w1(:, :, :) = (0.0d0, 0.0d0)
         w2(:, :, :) = (0.0d0, 0.0d0)
         right_vec(:, :, :) = (0.0d0, 0.0d0)
         left_vec(:, :, :, :) = (0.0d0, 0.0d0)

         select case(this%control%cond_calctype)
         case('per_type')
            j =  this%lattice%atlist(i)
            if (owned) call g_logger%info('Chebyshev moments being calculated taking atom type '//int2str(j), __FILE__, __LINE__)
            ! Initializing neighbording map
            this%izero(:) = 0
            this%izero(j) = 1
           ! Initializing psi
            do m = 1, nb
               psiref(m, m, j) = (1.0d0, 0.0d0)
            end do
         case('random_vec')
            if (owned) call g_logger%info('Chebyshev moments being calculated for random vector '//int2str(i), __FILE__, __LINE__)
            this%izero(:) = 1
            ! Initialize random vector
            do k = 1, this%lattice%kk
               call random_number(rng)
               do m = 1, nb
                  psiref(m, m, k) =  (exp(2.0_rp * pi * i_unit * (rng)))
               end do
            end do
            ! Normalize the full matrix
            psiref(:, :, :) = psiref(:, :, :) / sqrt(real(this%lattice%kk))
         end select
         call g_kpm_profile%stop('P_trace_setup')
         if (.not. owned) cycle

         call g_kpm_profile%start('P_moments_total')

         if (use_gpu) then
            nbatch = nbatch + 1
            psi_batch(:, :, :, nbatch) = psiref
            batch_trace(nbatch) = i
            ! This rank owns i, i+numprocs, ...: run the block when full or at its last trace.
            if (nbatch == size(batch_trace) .or. i + numprocs > loop_over) then
               call this%gpu_backend%stochastic_moments(psi_batch(:, :, :, 1:nbatch), order, a, b, &
                                                        mu_batch(:, :, :, 1:nbatch), mu_left_batch(:, :, 1:nbatch))
               do k = 1, nbatch
                  this%mu_nm_diag(:, :, :, batch_trace(k)) = mu_batch(:, :, :, k)
                  ! <r_l|T_{m-1}(H~)|r_l> from the device left states, bounded by |r_l|^2.
                  mu_left = czero
                  do m = 1, nb
                     mu_left(m, m, :) = mu_left_batch(:, m, k)
                  end do
                  call check_cheb_moments(mu_left, 'transport trace '//int2str(batch_trace(k))//' (GPU)')
               end do
               call g_kpm_profile%note_trace_batch(nbatch)
               nbatch = 0
            end if
            call g_kpm_profile%stop('P_moments_total')
            cycle
         end if

         if (use_fast) then
            call cheb_moments_stochastic_fast(psiref, this%hamiltonian%ee, this%hamiltonian%hall, this%hamiltonian%lsham, &
               this%lattice%nn, this%lattice%iz, this%lattice%kk, nb, size(this%lattice%nn, 2), this%lattice%ntype, &
               this%lattice%nmax, this%control%cond_ll, a, b, this%mu_nm_stochastic(:, :, :, :, i), this%hamiltonian%hoh, &
               this%hamiltonian%eeo, this%hamiltonian%hallo, this%hamiltonian%enim, &
               kernel_v_a, kernel_v_b, kernel_vo_a, kernel_vo_b, &
               this%transport_kind_a == 'charge' .or. (this%transport_kind_a == 'current' .and. this%hamiltonian%hoh), &
               this%transport_kind_b == 'charge' .or. (this%transport_kind_b == 'current' .and. this%hamiltonian%hoh), &
               this%transport_kind_a == 'current' .and. this%hamiltonian%hoh, &
               this%transport_kind_b == 'current' .and. this%hamiltonian%hoh, &
               this%transport_q_a, this%transport_q_b)
            call g_kpm_profile%note_trace_batch(1)
            call g_kpm_profile%stop('P_moments_total')
            cycle
         end if

         ! Computing the left vector <r|Tm(H)
         do m=1, this%control%cond_ll
            if (m == 1) then
               w1(:, :, :) = psiref(:, :, :)
            else if (m == 2) then
               w0(:, :, :) = w1(:, :, :)
               call this%kubo_ham_vec_matmul(w0, w1, work, a=a, b=b)
               this%izero(:) = this%idum(:)
            else if (m > 2) then
               call this%kubo_ham_vec_matmul(w1, w2, work, a=a, b=b)
               this%izero(:) = this%idum(:)
               w2(:, :, :) = 2 * w2(:, :, :) - w0(:, :, :)
               w0(:, :, :) = w1(:, :, :)
               w1(:, :, :) = w2(:, :, :)
               w2(:, :, :) = (0.0d0, 0.0d0)
            end if
            left_vec(:, :, :, m) = w1(:, :, :)
         end do
         ! <r|T_{m-1}(H~)|r> from the left states, bounded by |r_l| |r_m|.
         do m = 1, order
            mu_left(:, :, m) = czero
            do k = 1, nat
               call zgemm('c', 'n', nb, nb, nb, cone, psiref(:, :, k), nb, left_vec(:, :, k, m), nb, cone, &
                          mu_left(:, :, m), nb)
            end do
         end do
         call check_cheb_moments(mu_left, 'transport trace '//int2str(i))

         if (this%control%response_projection == 'local') then
            ! X_n = T_n Z_i. Mix the reference columns, after applying B over
            ! the cluster. Cyclicity gives a_i X_n^dagger B X_m = C^dagger.
            do n = 1, order
               this%izero = 1
               call this%apply_kubo_operator('b', left_vec(:, :, :, n), v1, work)
               do k = 1, nat
                  right_vec(:, :, k) = matmul(v1(:, :, k), vertex)
               end do
               !$omp parallel do default(shared) private(m, dum, k, diagonal) schedule(dynamic)
               do m = 1, order
                  if (compact) then
                     call transport_moment_diagonal(left_vec(:, :, :, m), right_vec, diagonal)
                     this%mu_nm_diag(n, m, :, i) = conjg(diagonal)
                  else
                     dum = czero
                     do k = 1, nat
                        call zgemm('c', 'n', nb, nb, nb, cone, left_vec(:, :, k, m), nb, &
                                   right_vec(:, :, k), nb, cone, dum, nb)
                     end do
                     this%mu_nm_stochastic(:, :, n, m, i) = conjg(transpose(dum))
                  end if
               end do
               !$omp end parallel do
            end do
            call g_kpm_profile%note_trace_batch(1)
            call g_kpm_profile%stop('P_moments_total')
            cycle
         end if

         ! Redifining neighboring map for the right vector v_a*Tn(H)*v_b|r>
         select case(this%control%cond_calctype)
         case('per_type')
            this%izero(:) = 0
            this%izero(j) = 1
         case('random_vec')
           ! this%izero(:) = 1
         end select

         ! Computing the right vector v_a*Tn(H)*v_b|r>
         ! Multiply with the input operator (slot b)
         call this%apply_kubo_operator('b', psiref, v0, work)
         this%izero(:) = this%idum(:)
         do n=1, this%control%cond_ll
            call show_progress(n, this%control%cond_ll)
            if (n == 1) then
               v1(:, :, :) = v0(:, :, :)
            else if (n == 2) then
               v0(:, :, :) = v1(:, :, :)
               call this%kubo_ham_vec_matmul(v0, v1, work, a=a, b=b)
               this%izero(:) = this%idum(:)
            else if (n > 2) then
               call this%kubo_ham_vec_matmul(v1, v2, work, a=a, b=b)
               this%izero(:) = this%idum(:)
               v2(:, :, :) = 2 * v2(:, :, :) - v0(:, :, :)
               v0(:, :, :) = v1(:, :, :)
               v1(:, :, :) = v2(:, :, :)
               v2(:, :, :) = (0.0d0, 0.0d0)
            end if
            ! Multiply with the output operator (slot a). Its output map belongs to
            ! right_vec; keep izero for the next Chebyshev step of v1.
            call this%apply_kubo_operator('a', v1, right_vec, work)
            !$omp parallel do default(shared) private(m, dum, k, diagonal) schedule(dynamic)
            do m=1, this%control%cond_ll
               if (compact) then
                  call transport_moment_diagonal(left_vec(:, :, :, m), right_vec, diagonal)
                  this%mu_nm_diag(n, m, :, i) = diagonal
               else
                  dum(:, :) = czero
                  do k = 1, nat
                     call zgemm('c', 'n', nb, nb, nb, cone, left_vec(:, :, k, m), nb, right_vec(:, :, k), nb, cone, dum, nb)
                  end do
                  this%mu_nm_stochastic(:, :, n, m, i) = dum
               end if
            end do
            !$omp end parallel do
         end do
         call g_kpm_profile%note_trace_batch(1)
         call g_kpm_profile%stop('P_moments_total')
      end do

      deallocate(psiref, w0, w1, w2, right_vec, v0, v1, v2, left_vec, mu_left, work)
      if (use_fast .or. use_gpu) deallocate(kernel_v_a, kernel_v_b, kernel_vo_a, kernel_vo_b)
      if (use_gpu) deallocate(psi_batch, mu_batch, mu_left_batch, batch_trace)
#ifdef USE_MPI
      ! Each trace slot was filled by one rank and is zero on the others.
      if (numprocs > 1) then
         if (compact) then
            call MPI_ALLREDUCE(MPI_IN_PLACE, this%mu_nm_diag, size(this%mu_nm_diag), MPI_DOUBLE_COMPLEX, &
                               MPI_SUM, MPI_COMM_WORLD, ierr)
         else
            call MPI_ALLREDUCE(MPI_IN_PLACE, this%mu_nm_stochastic, size(this%mu_nm_stochastic), MPI_DOUBLE_COMPLEX, &
                               MPI_SUM, MPI_COMM_WORLD, ierr)
         end if
      end if
#endif

   end subroutine compute_moments_stochastic

   !> @brief Generate block-Lanczos coefficients for intersite atom pairs.
   !> @details Runs four phase-combination recursions per pair so downstream Green
   !>          function code can reconstruct G_ij for exchange and conductivity.
   !>          MPI ranks split lattice%ijpair, storing local results in a_b/b2_b.
   !> @param[inout] this Recursion object; fills pair-local block coefficients.
   !> @note May dispatch to CUDA or haydock_fast before falling back to legacy loops.
   module subroutine recur_b_ij(this)
      use mpi_mod
      class(recursion), intent(inout) :: this

      ! Local variables
      integer :: i, ij, j, l, ll, kk, m, reci
      integer :: llmax ! Recursion steps
      complex(rp) :: asign, bsign

      integer :: ij_loc

      this%b2_b_is_sqrt = .false.

      llmax = this%lattice%control%lld
      if (gpu_plugin_ready(this, 'recur_b_ij()', allow_hoh=.true.)) then
         call gpu_plugin_upload_hamiltonian(this)
         do ij = start_atom, end_atom
            ij_loc = g2l_map(ij)
            i = this%lattice%ijpair(ij, 1)
            j = this%lattice%ijpair(ij, 2)
            call g_logger%info('CUDA block recursion on progress between atoms '// &
               int2str(i)//' and '//int2str(j), __FILE__, __LINE__)
            do reci = 1, 4
               this%psi_b(:, :, :) = (0.0d0, 0.0d0)
               this%atemp_b(:, :, :) = (0.0d0, 0.0d0)
               this%b2temp_b(:, :, :) = (0.0d0, 0.0d0)

               select case (reci)
               case (1)
                  asign = (1.0d0, 0.0d0)*one_over_sqrt_two
                  bsign = (1.0d0, 0.0d0)*one_over_sqrt_two
               case (2)
                  asign = (1.0d0, 0.0d0)*one_over_sqrt_two
                  bsign = (-1.0d0, 0.0d0)*one_over_sqrt_two
               case (3)
                  asign = (1.0d0, 0.0d0)*one_over_sqrt_two
                  bsign = (0.0d0, 1.0d0)*one_over_sqrt_two
               case (4)
                  asign = (1.0d0, 0.0d0)*one_over_sqrt_two
                  bsign = (0.0d0, -1.0d0)*one_over_sqrt_two
               end select

               if ((reci .eq. 1) .and. (i .eq. j)) then
                  asign = (1.0d0, 0.0d0)
                  bsign = (1.0d0, 0.0d0)
               else if (i .eq. j) then
                  cycle
               end if

               do l = 1, nb
                  this%psi_b(l, l, i) = asign
                  this%psi_b(l, l, j) = bsign
               end do

               call this%gpu_backend%block_lanczos(this%psi_b, llmax, &
                  this%atemp_b, this%b2temp_b, &
                  prec=this%gpu_precision_code(block=.true.))

               do ll = 1, llmax
                  do l = 1, nb
                     do m = 1, nb
                        this%a_b(l, m, ll, ij_loc*4 - 4 + reci) = this%atemp_b(l, m, ll)
                        this%b2_b(l, m, ll, ij_loc*4 - 4 + reci) = this%b2temp_b(l, m, ll)
                     end do
                  end do
               end do
            end do
         end do
         return
      end if

      ! Fast CPU block-Lanczos kernels (haydock_fast) for the inter-site (ij)
      ! moments. cheb_backend: 'fast' -> fp32, 'fast_dp' -> fp64.
      if (trim(this%control%cheb_backend) /= 'legacy' .and. .not. this%hamiltonian%local_axis) then
         ! With hoh, ccor_2c is an extra additive term in the kernel; the folded
         ! ee_ccor_work blocks are for the no-hoh route only.
         if (this%hamiltonian%ccor_2c .and. .not. this%hamiltonian%hoh) call ensure_ccor_operator_blocks(this)
         do ij = start_atom, end_atom
            ij_loc = g2l_map(ij)
            i = this%lattice%ijpair(ij, 1)
            j = this%lattice%ijpair(ij, 2)
            call g_logger%info('Fast block recursion on progress between atoms '// &
               int2str(i)//' and '//int2str(j), __FILE__, __LINE__)
            do reci = 1, 4
               this%psi_b(:, :, :) = (0.0d0, 0.0d0)
               this%atemp_b(:, :, :) = (0.0d0, 0.0d0)
               this%b2temp_b(:, :, :) = (0.0d0, 0.0d0)
               select case (reci)
               case (1)
                  asign = (1.0d0, 0.0d0)*one_over_sqrt_two
                  bsign = (1.0d0, 0.0d0)*one_over_sqrt_two
               case (2)
                  asign = (1.0d0, 0.0d0)*one_over_sqrt_two
                  bsign = (-1.0d0, 0.0d0)*one_over_sqrt_two
               case (3)
                  asign = (1.0d0, 0.0d0)*one_over_sqrt_two
                  bsign = (0.0d0, 1.0d0)*one_over_sqrt_two
               case (4)
                  asign = (1.0d0, 0.0d0)*one_over_sqrt_two
                  bsign = (0.0d0, -1.0d0)*one_over_sqrt_two
               end select
               if ((reci .eq. 1) .and. (i .eq. j)) then
                  asign = (1.0d0, 0.0d0)
                  bsign = (1.0d0, 0.0d0)
               else if (i .eq. j) then
                  cycle
               end if
               do l = 1, nb
                  this%psi_b(l, l, i) = asign
                  this%psi_b(l, l, j) = bsign
               end do
               if (this%hamiltonian%hoh .and. this%hamiltonian%ccor_2c) then
                  call block_lanczos_fast(this%psi_b, llmax, this%atemp_b, this%b2temp_b, &
                     this%hamiltonian%ee, this%hamiltonian%hall, this%hamiltonian%lsham, &
                     this%lattice%nn, this%lattice%iz, this%lattice%kk, nb, size(this%lattice%nn, 2), &
                     this%lattice%ntype, this%lattice%nmax, &
                     trim(this%control%cheb_backend) == 'fast', .true., &
                     this%hamiltonian%eeo, this%hamiltonian%hallo, this%hamiltonian%enim, &
                     this%hamiltonian%eecc, this%hamiltonian%hallcc)
               else if (this%hamiltonian%hoh) then
                  call block_lanczos_fast(this%psi_b, llmax, this%atemp_b, this%b2temp_b, &
                     this%hamiltonian%ee, this%hamiltonian%hall, this%hamiltonian%lsham, &
                     this%lattice%nn, this%lattice%iz, this%lattice%kk, nb, size(this%lattice%nn, 2), &
                     this%lattice%ntype, this%lattice%nmax, &
                     trim(this%control%cheb_backend) == 'fast', .true., &
                     this%hamiltonian%eeo, this%hamiltonian%hallo, this%hamiltonian%enim)
               else
                  call block_lanczos_fast_nohoh(this, llmax, this%hamiltonian%ccor_2c)
               end if
               do ll = 1, llmax
                  do l = 1, nb
                     do m = 1, nb
                        this%a_b(l, m, ll, ij_loc*4 - 4 + reci) = this%atemp_b(l, m, ll)
                        this%b2_b(l, m, ll, ij_loc*4 - 4 + reci) = this%b2temp_b(l, m, ll)
                     end do
                  end do
               end do
            end do
         end do
         return
      end if

      !do ij=1, this%lattice%njij ! Loop on the number of pair of atoms
      do ij = start_atom, end_atom
         ij_loc = g2l_map(ij)
         i = this%lattice%ijpair(ij, 1) ! Atom number in the clust file, atom i
         j = this%lattice%ijpair(ij, 2) ! Atom number in the clust file, atom j
         call g_logger%info('Block recursion on progress between atoms '//int2str(i)//' and '//int2str(j), __FILE__, __LINE__)
         do reci = 1, 4
            ! Clear list of atoms in hopping region
            this%izero(:) = 0
            ! Initializing wave functions
            this%psi_b(:, :, :) = (0.0d0, 0.0d0)
            this%pmn_b(:, :, :) = (0.0d0, 0.0d0)

            select case (reci)
            case (1)
               asign = (1.0d0, 0.0d0)*one_over_sqrt_two
               bsign = (1.0d0, 0.0d0)*one_over_sqrt_two
               this%izero(i) = 1
               this%izero(j) = 1
            case (2)
               asign = (1.0d0, 0.0d0)*one_over_sqrt_two
               bsign = (-1.0d0, 0.0d0)*one_over_sqrt_two
               this%izero(i) = 1
               this%izero(j) = 1
            case (3)
               asign = (1.0d0, 0.0d0)*one_over_sqrt_two
               bsign = (0.0d0, 1.0d0)*one_over_sqrt_two
               this%izero(i) = 1
               this%izero(j) = 1
            case (4)
               asign = (1.0d0, 0.0d0)*one_over_sqrt_two
               bsign = (0.0d0, -1.0d0)*one_over_sqrt_two
               this%izero(i) = 1
               this%izero(j) = 1
            end select

            if ((reci .eq. 1) .and. (i .eq. j)) then
               asign = (1.0d0, 0.0d0)
               bsign = (1.0d0, 0.0d0)
            else if (i .eq. j) then
               cycle
            end if

            do l = 1, nb
               this%psi_b(l, l, i) = asign
               this%psi_b(l, l, j) = bsign
               this%atemp_b(l, l, llmax) = (0.0d0, 0.0d0)
               this%b2temp_b(l, l, 1) = (1.0d0, 0.0d0)
            end do

            call this%crecal_b()

            do ll = 1, llmax
               do l = 1, nb
                  do m = 1, nb
                     this%a_b(l, m, ll, ij_loc*4 - 4 + reci) = (this%atemp_b(l, m, ll))
                     this%b2_b(l, m, ll, ij_loc*4 - 4 + reci) = (this%b2temp_b(l, m, ll))
                  end do
               end do
            end do
         end do ! End of the loop on the basis
      end do ! End of the loop on the atom pairs
      ! For debug purposes
      !do i=1, this%lattice%nrec ! Loop on the number of atoms to be treat self-consistently
      !  do l = 1, nb  ! Loop on the orbital l
      !    write(122, *) ´orbital´, l
      !    do ll=1, llmax ! Loop on the recursion steps
      !      write(122, *) this%a(ll, l, i,1), this%b2(ll,l,i,1)
      !    end do
      !  end do
      !end do
   end subroutine recur_b_ij

   !> @brief One-shot block Haydock for intersite pairs: one block-Lanczos recursion per seed site.
   !> @details Block Lanczos from Q_1 = P_i (identity block at the seed site) through crecal_b (legacy FP64 path).
   !>          Per (seed, target) entry it stores S_m(j) = P_j^H Q_m in os_s(:,:,m,entry), m = 1..lld-1, and per seed
   !>          the A_m, B_m^2 (m = 1..lld; A_lld is not computed by crecal_b) in os_a, os_b2. B_m^2 sits at index m:
   !>          os_b2(:,:,m,seed) = B_m^2 couples blocks m-1 and m. The request is kept in this%req.
   !> @param[inout] this Recursion object; MPI ranks use start_atom..end_atom, no communication.
   module subroutine recur_b_ij_oneshot(this)
      use mpi_mod, only: rank, start_atom, end_atom
      class(recursion), intent(inout) :: this
      integer :: s, l, i, ntg, p0, llmax
      logical :: on_gpu

      this%b2_b_is_sqrt = .false.
      llmax = this%lattice%control%lld
      call this%req%build(this%lattice%ijpair, start_atom, end_atom)
      if (this%req%npair == 0) return
      on_gpu = gpu_plugin_ready(this, 'recur_b_ij_oneshot()', allow_hoh=.true.)
      if (on_gpu) call gpu_plugin_upload_hamiltonian(this)
      if (allocated(this%os_s)) deallocate (this%os_s, this%os_a, this%os_b2)
      allocate (this%os_s(nb, nb, llmax - 1, size(this%req%target_site)))
      allocate (this%os_a(nb, nb, llmax, this%req%nseed), this%os_b2(nb, nb, llmax, this%req%nseed))

      do s = 1, this%req%nseed
         i = this%req%seed_site(s)
         p0 = this%req%target_ptr(s)
         ntg = this%req%target_ptr(s + 1) - p0
         call g_logger%info(int2str(rank)//': one-shot block recursion from seed atom '//int2str(i), __FILE__, __LINE__)
         this%izero(:) = 0
         this%izero(i) = 1
         this%psi_b(:, :, :) = (0.0_rp, 0.0_rp)
         this%pmn_b(:, :, :) = (0.0_rp, 0.0_rp)
         this%atemp_b(:, :, :) = (0.0_rp, 0.0_rp)
         this%b2temp_b(:, :, :) = (0.0_rp, 0.0_rp)
         do l = 1, nb
            this%psi_b(l, l, i) = (1.0_rp, 0.0_rp)
            this%b2temp_b(l, l, 1) = (1.0_rp, 0.0_rp)
         end do
         if (on_gpu) then
            call this%gpu_backend%block_lanczos_targets(this%psi_b, llmax, this%req%target_site(p0:p0 + ntg - 1), &
               this%atemp_b, this%b2temp_b, this%os_s(:, :, :, p0:p0 + ntg - 1), this%gpu_precision_code(block=.true.))
         else
            call this%crecal_b(this%req%target_site(p0:p0 + ntg - 1), this%os_s(:, :, :, p0:p0 + ntg - 1))
         end if
         this%os_a(:, :, :, s) = this%atemp_b(:, :, 1:llmax)
         this%os_b2(:, :, :, s) = this%b2temp_b(:, :, 1:llmax)
      end do
   end subroutine recur_b_ij_oneshot

   !> @brief Generate Chebyshev moments for intersite atom pairs.
   !> @details Runs four phase-combination moment recursions per ij pair so
   !>          green%chebyshev_green_ij can reconstruct intersite Green functions
   !>          for exchange and conductivity workflows.
   !> @param[inout] this Recursion object; fills pair-local slices of mu_n.
   !> @note Work is MPI-partitioned and may dispatch to CUDA.
   module subroutine chebyshev_recur_ij(this)
      use mpi_mod
      class(recursion), intent(inout) :: this
      ! Local variables
      real(rp) :: a, b, emin_win, emax_win
      integer :: i, ij, j, l, ll, kk, m, reci
      integer :: llmax ! Recursion steps
      complex(rp) :: asign, bsign

      integer :: ij_loc

      call resolve_chebyshev_window(this, emin_win, emax_win)
      a = (emax_win - emin_win)/(2 - 0.3_rp)
      b = (emax_win + emin_win)/2.0_rp
      call cheb_fast_reset_cache()

      llmax = this%lattice%control%lld
      if (gpu_plugin_ready(this, 'chebyshev_recur_ij()', allow_hoh=.true.)) then
         call gpu_plugin_upload_hamiltonian(this)
         do ij = start_atom, end_atom
            ij_loc = g2l_map(ij)
            i = this%lattice%ijpair(ij, 1)
            j = this%lattice%ijpair(ij, 2)
            call g_logger%info(int2str(rank)//': CUDA Chebyshev recursion on progress between atoms '// &
               int2str(i)//' and '//int2str(j), __FILE__, __LINE__)
            do reci = 1, 4
               this%psi0(:, :, :) = (0.0d0, 0.0d0)
               select case (reci)
               case (1)
                  asign = (1.0d0, 0.0d0)*one_over_sqrt_two
                  bsign = (1.0d0, 0.0d0)*one_over_sqrt_two
               case (2)
                  asign = (1.0d0, 0.0d0)*one_over_sqrt_two
                  bsign = (-1.0d0, 0.0d0)*one_over_sqrt_two
               case (3)
                  asign = (1.0d0, 0.0d0)*one_over_sqrt_two
                  bsign = (0.0d0, 1.0d0)*one_over_sqrt_two
               case (4)
                  asign = (1.0d0, 0.0d0)*one_over_sqrt_two
                  bsign = (0.0d0, -1.0d0)*one_over_sqrt_two
               end select
               ! On-site self-pair (i==j): both writes below target atom i, so a
               ! 1/sqrt2 start would leave norm^2=1/2 and halve G_ii (moments are
               ! quadratic in psi0). Use unit weight for reci=1 and skip the other
               ! phases -- mirrors the block path recur_b_ij.
               if ((reci .eq. 1) .and. (i .eq. j)) then
                  asign = (1.0d0, 0.0d0)
                  bsign = (1.0d0, 0.0d0)
               else if (i .eq. j) then
                  cycle
               end if
               do l = 1, nb
                  this%psi0(l, l, i) = asign
                  this%psi0(l, l, j) = bsign
               end do
               call this%gpu_backend%chebyshev_moments(this%psi0, llmax, a, b, &
                  this%mu_n(:, :, 1:2*llmax + 2, ij_loc*4 - 4 + reci))
               call check_cheb_moments(this%mu_n(:, :, 1:2*llmax + 2, ij_loc*4 - 4 + reci), &
                                       'pair '//int2str(i)//'-'//int2str(j))
            end do
         end do
         call extend_moments()
         return
      end if

      !do ij=1, this%lattice%njij ! Loop on the number of pair of atoms
      do ij = start_atom, end_atom
         ij_loc = g2l_map(ij)
         i = this%lattice%ijpair(ij, 1) ! Atom number in the clust file, atom i
         j = this%lattice%ijpair(ij, 2) ! Atom number in the clust file, atom j
!         call g_logger%info('Chebyshev recursion on progress between atoms '//int2str(i)//' and '//int2str(j), __FILE__, __LINE__)
         call g_logger%info(int2str(rank)//': Chebyshev recursion on progress between atoms '//int2str(i)//' and '//int2str(j), __FILE__, __LINE__)
         do reci = 1, 4
            ! Starting state |phi_0>: the four +/-, +/-i sign combinations on
            ! the two atoms i and j of the pair (RMP 78, 275). The same block
            ! also serves as the projection reference inside the drivers.
            this%psi0(:, :, :) = (0.0d0, 0.0d0)

            select case (reci)
            case (1)
               asign = (1.0d0, 0.0d0)*one_over_sqrt_two
               bsign = (1.0d0, 0.0d0)*one_over_sqrt_two
            case (2)
               asign = (1.0d0, 0.0d0)*one_over_sqrt_two
               bsign = (-1.0d0, 0.0d0)*one_over_sqrt_two
            case (3)
               asign = (1.0d0, 0.0d0)*one_over_sqrt_two
               bsign = (0.0d0, 1.0d0)*one_over_sqrt_two
            case (4)
               asign = (1.0d0, 0.0d0)*one_over_sqrt_two
               bsign = (0.0d0, -1.0d0)*one_over_sqrt_two
            end select

            ! On-site self-pair (i==j): both writes below target atom i, so a
            ! 1/sqrt2 start would leave norm^2=1/2 and halve G_ii (moments are
            ! quadratic in psi0). Use unit weight for reci=1 and skip the other
            ! phases -- mirrors the block path recur_b_ij.
            if ((reci .eq. 1) .and. (i .eq. j)) then
               asign = (1.0d0, 0.0d0)
               bsign = (1.0d0, 0.0d0)
            else if (i .eq. j) then
               cycle
            end if

            do l = 1, nb
               this%psi0(l, l, i) = asign
               this%psi0(l, l, j) = bsign
            end do

            ! Dispatch to the selected CPU backend (fast kernels or, for hoh /
            ! cheb_backend='legacy', the wrapped legacy recursion).
            call cheb_moments_cpu(this, this%psi0, llmax, a, b, &
               this%mu_n(:, :, 1:2*llmax + 2, ij_loc*4 - 4 + reci))

            call check_cheb_moments(this%mu_n(:, :, 1:2*llmax + 2, ij_loc*4 - 4 + reci), &
                                    'pair '//int2str(i)//'-'//int2str(j))
         end do
      end do
      call extend_moments()

   contains

      !> Linear prediction of the moments of every local pair slot (independent blocks, one thread each).
      !> The self pairs (i == j) only fill the first of their four slots.
      subroutine extend_moments()
         integer :: ipair, ia, ib, ph

         if (.not. this%lp%enabled) return
         !$omp parallel do schedule(dynamic) private(ipair, ia, ib, ph)
         do ipair = 0, 4*(end_atom - start_atom + 1) - 1
            ia = start_atom + ipair/4
            ph = mod(ipair, 4) + 1
            if (this%lattice%ijpair(ia, 1) == this%lattice%ijpair(ia, 2) .and. ph > 1) cycle
            ib = g2l_map(ia)*4 - 4 + ph
            call this%lp%apply(this%mu_n(:, :, :, ib), 2*llmax + 2, 'pair '//int2str(this%lattice%ijpair(ia, 1))// &
                               '-'//int2str(this%lattice%ijpair(ia, 2))//' phase '//int2str(ph))
         end do
         !$omp end parallel do
      end subroutine extend_moments

   end subroutine chebyshev_recur_ij

   !> @brief One-shot Chebyshev moments for intersite pairs: one recursion per seed site.
   !> @details For each distinct first atom i of the local pair range, propagates V_m = T_m(Ht) P_i once and
   !>          gathers M_ji(m) = P_j^H T_m P_i at every target j of that seed into os_mu(:,:,m,entry), one block set
   !>          per unique (seed, target) entry. M_ij = M_ji^H is formed by the reconstruction. The request is kept in this%req.
   !> @param[inout] this Recursion object; fills os_mu (FP64; linear prediction on the host when enabled).
   module subroutine chebyshev_recur_ij_oneshot(this)
      use mpi_mod, only: start_atom, end_atom
      class(recursion), intent(inout) :: this
      call this%chebyshev_oneshot_pairs(this%lattice%ijpair, start_atom, end_atom)
   end subroutine chebyshev_recur_ij_oneshot

   !> @brief Core of the one-shot recursion for the pairs(first:last, 1:2), see chebyshev_recur_ij_oneshot.
   module subroutine chebyshev_oneshot_pairs(this, pairs, first, last)
      use mpi_mod, only: rank
      class(recursion), intent(inout) :: this
      integer, intent(in) :: pairs(:, :), first, last
      real(rp) :: a, b, emin_win, emax_win
      real(rp) :: unit_norm(nb)
      integer :: s, k, m, i, nmom, ntot, ntg, p0, kk
      complex(rp), allocatable :: prev(:, :, :), cur(:, :, :), nxt(:, :, :), work(:, :, :, :)
      logical :: on_gpu

      call resolve_chebyshev_window(this, emin_win, emax_win)
      a = (emax_win - emin_win)/(2 - 0.3_rp)
      b = (emax_win + emin_win)/2.0_rp
      nmom = 2*this%lattice%control%lld + 2
      ntot = this%lp%n_total(this%lattice%control%lld)
      kk = this%lattice%kk
      unit_norm(:) = 1.0_rp

      call this%req%build(pairs, first, last)
      if (this%req%npair == 0) return
      on_gpu = gpu_plugin_ready(this, 'chebyshev_recur_ij_oneshot()', allow_hoh=.true.)
      if (on_gpu) then
         call gpu_plugin_upload_hamiltonian(this)
      else
         allocate (prev(nb, nb, kk), cur(nb, nb, kk), nxt(nb, nb, kk), work(nb, nb, kk, 6))
      end if
      if (allocated(this%os_mu)) deallocate (this%os_mu)
      allocate (this%os_mu(nb, nb, ntot, size(this%req%target_site)), source=(0.0_rp, 0.0_rp))
      call g_logger%info('Chebyshev one-shot moments: '//int2str(ntot)//' orders x '//int2str(size(this%os_mu, 4))// &
                         ' entries; os_mu = '//real2str(16.0_rp*real(size(this%os_mu), rp)/1.0e6_rp, '(f10.1)')//' MB', &
                         __FILE__, __LINE__)

      do s = 1, this%req%nseed
         i = this%req%seed_site(s)
         p0 = this%req%target_ptr(s)
         ntg = this%req%target_ptr(s + 1) - p0
         call g_logger%info(int2str(rank)//': one-shot Chebyshev recursion from seed atom '//int2str(i), __FILE__, __LINE__)

         ! V_0 = P_i; the light cone starts at the seed site only.
         if (on_gpu) then
            this%psi0(:, :, :) = (0.0_rp, 0.0_rp)
            do k = 1, nb
               this%psi0(k, k, i) = (1.0_rp, 0.0_rp)
            end do
            call this%gpu_backend%chebyshev_moments_targets(this%psi0, this%req%target_site(p0:p0 + ntg - 1), nmom, a, b, &
                                                            this%os_mu(:, :, 1:nmom, p0:p0 + ntg - 1))
         else
            prev(:, :, :) = (0.0_rp, 0.0_rp)
            do k = 1, nb
               prev(k, k, i) = (1.0_rp, 0.0_rp)
            end do
            this%izero(:) = 0
            this%izero(i) = 1
            call gather(1, prev)
            ! T_0..T_{nmom-1}: nmom-1 Hamiltonian applications (bra and ket differ, no product identity).
            call this%kubo_ham_vec_matmul(prev, cur, work, a=a, b=b)
            this%izero(:) = this%idum(:)
            call gather(2, cur)
            do m = 3, nmom
               call this%kubo_ham_vec_matmul(cur, nxt, work, a=a, b=b)
               this%izero(:) = this%idum(:)
               nxt(:, :, :) = 2*nxt(:, :, :) - prev(:, :, :)
               prev(:, :, :) = cur(:, :, :)
               cur(:, :, :) = nxt(:, :, :)
               call gather(m, cur)
            end do
         end if
         ! Bra (target) and ket (seed) are unit orbital blocks, so every moment is bounded by 1.
         do k = 1, ntg
            call check_cheb_moments(this%os_mu(:, :, 1:nmom, p0 + k - 1), 'one-shot seed '//int2str(i)// &
                                    ' target '//int2str(this%req%target_site(p0 + k - 1)), unit_norm, unit_norm)
         end do

         ! Linear prediction of M_ji only: its real shared coefficients keep Mij = Mji^H exact for the extension.
         if (this%lp%enabled) then
            do k = 1, ntg
               call this%lp%apply(this%os_mu(:, :, :, p0 + k - 1), nmom, 'one-shot seed '//int2str(i)//' target '// &
                                  int2str(this%req%target_site(p0 + k - 1)))
            end do
         end if
      end do

   contains

      !> Store V(:,:,j) of every target j of the current seed as the order-m moment.
      subroutine gather(order, v)
         integer, intent(in) :: order
         complex(rp), intent(in) :: v(:, :, :)
         integer :: t
         do t = 1, ntg
            this%os_mu(:, :, order, p0 + t - 1) = v(:, :, this%req%target_site(p0 + t - 1))
         end do
      end subroutine gather

   end subroutine chebyshev_oneshot_pairs

   !> @brief Compute Chebyshev orbital-moment response data.
   !> @details Builds angular-momentum operator insertions and evaluates
   !>          Chebyshev moment/Green-function contractions for the
   !>          post_processing_orbital_modern workflow. The route is always
   !>          Chebyshev and loops over cluster atoms rather than only nrec atoms.
   !> @param[inout] this Recursion object; allocates temporary orbital moments
   !>                and uses mu_n-style Chebyshev work arrays.
   !> @note MPI ranks split the atom loop; the physically meaningful orbital data
   !>       are accumulated in the orbital-moment arrays built inside this routine.
   module subroutine chebyshev_orbital_mod(this)
      use mpi_mod
      class(recursion), intent(inout) :: this
      ! Local variables
      integer :: atom_neighbor, ih, i, j, k, nr, ll, m, n, l, hblocksize, ntype, nnmap, nlimplus1, llcheb, lmax, nv, ie, random, iz, ia
      complex(rp), dimension(nb, nb) :: dum, dum1, dum2
      complex(rp), dimension(:, :, :, :), allocatable :: hcheb
      complex(rp), dimension(:, :, :), allocatable :: psiref, w0, w1, w2, right_vec, v0, v1, v2, left_vec, left_vec1, left_vec2
      complex(rp), dimension(:, :, :), allocatable :: mu_n_orb, mu_tmp
      complex(rp), dimension(nb, nb, this%en%channels_ldos + 10) :: g0
      complex(rp), dimension(norb, norb) :: mLx, mLy, mLz
      complex(rp), dimension(nb, nb) :: L_op
      complex(rp) :: exp_factor
      real(rp) :: lz
      real(rp), dimension(this%control%lld) :: kernel
      real(rp), dimension(this%en%channels_ldos + 10) :: w, wscale, lzi
      real(rp), dimension(3) :: rij, crossrij
      
      real(rp) :: a, b, emin_win, emax_win
      ! External functions
      complex(rp), external :: zdotc

      integer :: i_loc
      real(rp) :: maxg_tmp
      integer :: ie_tmp

      hblocksize = nb
      nlimplus1 = this%lattice%nmax + 1
      llcheb = (2*this%control%lld) + 2
      lmax = lmax_basis
      nv = this%en%channels_ldos + 10

      call resolve_chebyshev_window(this, emin_win, emax_win)
      a = (emax_win - emin_win)/(2 - 0.3_rp)
      b = (emax_win + emin_win)/2.0_rp

      wscale(:) = (this%en%ene(:) - b)/a

      ! Calculating the Jackson Kernel
      call jackson_kernel((this%control%lld), kernel)

      allocate(psiref(hblocksize, hblocksize, this%lattice%kk), left_vec(hblocksize, hblocksize, this%lattice%kk), mu_n_orb(2*(lmax + 1)**2, 2*(lmax + 1)**2, this%control%lld))
      allocate(mu_tmp(nb, nb, this%control%lld))
      allocate(w0(hblocksize, hblocksize, this%lattice%kk), w1(hblocksize, hblocksize, this%lattice%kk), right_vec(hblocksize, hblocksize, this%lattice%kk))
      allocate(w2(hblocksize, hblocksize, this%lattice%kk), v0(hblocksize, hblocksize, this%lattice%kk), v1(hblocksize, hblocksize, this%lattice%kk))
      allocate(v2(hblocksize, hblocksize, this%lattice%kk), left_vec1(hblocksize, hblocksize, this%lattice%kk), left_vec2(hblocksize, hblocksize, this%lattice%kk))

      mLz(:, :) = 0.0d0; mLy(:, :) = 0.0d0; mLx(:, :) = 0.0d0; L_op(:, :) = 0.0d0
      !  Getting the angular momentum operators from the math_mod that are in cartesian coordinates
      mLx(:, :) = L_x(:, :)
      mLy(:, :) = L_y(:, :)
      mLz(:, :) = L_z(:, :)

      ! Transforming them into the spherical harmonics coordinates
      call hcpx(mLx, 'cart2sph')
      call hcpx(mLy, 'cart2sph')
      call hcpx(mLz, 'cart2sph')

      L_op(1:norb, 1:norb) = mLz(:, :)
      L_op(norb+1:nb, norb+1:nb) = mLz(:, :)

      ll = 1  
      do random = 1, this%lattice%kk
         call random_seed()

         ! Initializing wave functions
         v0(:, :, :) = (0.0d0, 0.0d0)
         v1(:, :, :) = (0.0d0, 0.0d0)
         v2(:, :, :) = (0.0d0, 0.0d0)
         psiref(:, :, :) = (0.0d0, 0.0d0)
         w0(:, :, :) = (0.0d0, 0.0d0)
         w1(:, :, :) = (0.0d0, 0.0d0)
         w2(:, :, :) = (0.0d0, 0.0d0)
         right_vec(:, :, :) = (0.0d0, 0.0d0)
         left_vec(:, :, :) = (0.0d0, 0.0d0)
         left_vec1(:, :, :) = (0.0d0, 0.0d0)
         left_vec2(:, :, :) = (0.0d0, 0.0d0)
         dum(:, :) = (0.0d0, 0.0d0)
         dum1(:, :) = (0.0d0, 0.0d0)
         dum2(:, :) = (0.0d0, 0.0d0)
         !mu_n_orb(:, :, :) = (0.0d0, 0.0d0)
         !L_op(:, :) = (0.0d0, 0.0d0)
        
         this%izero(:) = 1
         !do k = 1, this%lattice%kk
         !   call random_number(rng)
         !   do m = 1, nb
         !      psiref(m, m, k) =  (exp(2.0_rp * pi * i_unit * (rng))) !(2.0d0 * rng - 1.0d0)*sqrt(3.0d0) !(exp(2.0_rp * pi * i_unit * (rng)))
         !   end do
         !end do
         !! Normalize the full matrix 
         !psiref(:, :, :) = psiref(:, :, :) / sqrt(real(this%lattice%kk))
         write(*,*) random
         do m = 1, nb
            psiref(m, m, random) = (1.0d0, 0.0d0)
         end do
!         do k = 1, this%lattice%kk
!            nr = this%lattice%nn(k, 1)     ! Number of neighbors for this atom type
!            ntype = this%lattice%iz(k)
!            call zgemm('n', 'n', nb, nb, 18, cone, L_op(:, :), 18, psiref(:, :, k), 18, cone, left_vec(:, :, k), 18)
!            ! Loop over neighbors
!            do m = 2, nr   ! Start from 2 to exclude the onsite term
!               atom_neighbor = this%lattice%nn(k, m)  ! Neighbor atom number
!               if (atom_neighbor /= 0) then
!                  L_op(:, :) = (0.0d0, 0.0d0)
!                  call zgemm('n', 'n', nb, nb, 18, cone, this%hamiltonian%ee(:, :, m, ntype), 18, psiref(:, :, atom_neighbor), 18, cone, left_vec(:, :, k), 18)
!                  crossrij(:) = cross_product(this%lattice%cr(:, k), this%lattice%cr(:, k) - this%lattice%cr(:, atom_neighbor))
!                  L_op(:, :) = (i_unit * crossrij(3) * this%hamiltonian%ee(:, :, m, ntype))
!                  call zgemm('n', 'n', nb, nb, 18, cone, L_op(:, :), 18, psiref(:, :, atom_neighbor), 18, cone, left_vec(:, :, k), 18)
!                  left_vec(:, :, k) = left_vec(:, :, k) * i_unit * crossrij(3)
!               end if
!            end do
!         end do
         !left_vec(:, :, :) =  left_vec(:, :, :) - b*psiref(:, :, :)
         !left_vec(:, :, :) =  left_vec(:, :, :)/a

         ! X*|r>
         do k = 1, this%lattice%kk
            left_vec1(:, :, k) = this%lattice%cr(1, k) * psiref(:, :, k) * this%lattice%alat
         end do

         ! H*X|r>
         call this%ham_vec_matmul(left_vec1, w0, a, b)
         
         ! Y*H*X|r>
         left_vec1(:, :, :) = (0.0d0, 0.0d0)
         do k = 1, this%lattice%kk
            left_vec1(:, :, k) = this%lattice%cr(2, k) * w0(:, :, k) * this%lattice%alat
         end do


         w0(:, :, :) = (0.0d0, 0.0d0)
         ! Y*|r>
         do k = 1, this%lattice%kk
            left_vec2(:, :, k) = this%lattice%cr(2, k) * psiref(:, :, k) * this%lattice%alat
         end do
         
         ! H*Y|r>
         call this%ham_vec_matmul(left_vec2, w0, a, b)

         ! X*H*Y|r>
         left_vec2(:, :, :) = (0.0d0, 0.0d0)
         do k = 1, this%lattice%kk
            left_vec2(:, :, k) = this%lattice%cr(1, k) * w0(:, :, k) * this%lattice%alat
         end do

         left_vec(:, :, :) = i_unit * (left_vec1(:, :, :) - left_vec2(:, :, :))
         write(*,*) sum(left_vec), sum(psiref), sum(left_vec1), sum(left_vec2)

         ! GPU path: offload the T_n(H~) right recursion + left^H projection.
         ! left_vec (orbital current) is built on the host above, exactly as in
         ! the legacy path; the GPU only evaluates mu_n = sum_k left^H T_n|r>.
         if (gpu_plugin_ready(this, 'chebyshev_orbital_mod()', allow_hoh=.true.)) then
            if (random == 1) call gpu_plugin_upload_hamiltonian(this)
            call this%gpu_backend%orbital_moments(left_vec, psiref, this%control%lld, a, b, mu_tmp)
            mu_n_orb(:, :, :) = mu_n_orb(:, :, :) + mu_tmp(:, :, :)
            cycle
         end if

         ! Fast CPU orbital kernel (single precision, hoh-aware).
         if (trim(this%control%cheb_backend) /= 'legacy' .and. trim(this%control%cheb_backend) /= 'fast_dp') then
            if (this%hamiltonian%hoh .and. this%hamiltonian%ccor_2c) then
               call cheb_moments_orbital_fast(left_vec, psiref, this%hamiltonian%ee, &
                  this%hamiltonian%hall, this%hamiltonian%lsham, this%lattice%nn, &
                  this%lattice%iz, this%lattice%kk, nb, size(this%lattice%nn, 2), &
                  this%lattice%ntype, this%lattice%nmax, this%control%lld, a, b, mu_tmp, &
                  .true., this%hamiltonian%eeo, this%hamiltonian%hallo, this%hamiltonian%enim, &
                  this%hamiltonian%eecc, this%hamiltonian%hallcc)
            else if (this%hamiltonian%hoh) then
               call cheb_moments_orbital_fast(left_vec, psiref, this%hamiltonian%ee, &
                  this%hamiltonian%hall, this%hamiltonian%lsham, this%lattice%nn, &
                  this%lattice%iz, this%lattice%kk, nb, size(this%lattice%nn, 2), &
                  this%lattice%ntype, this%lattice%nmax, this%control%lld, a, b, mu_tmp, &
                  .true., this%hamiltonian%eeo, this%hamiltonian%hallo, this%hamiltonian%enim)
            else if (this%hamiltonian%ccor_2c) then
               call ensure_ccor_operator_blocks(this)
               call cheb_moments_orbital_fast(left_vec, psiref, this%ee_ccor_work, &
                  this%hall_ccor_work, this%hamiltonian%lsham, this%lattice%nn, &
                  this%lattice%iz, this%lattice%kk, nb, size(this%lattice%nn, 2), &
                  this%lattice%ntype, this%lattice%nmax, this%control%lld, a, b, mu_tmp, &
                  .false., this%ee_ccor_work, this%hall_ccor_work, this%hamiltonian%lsham)
            else
               call cheb_moments_orbital_fast(left_vec, psiref, this%hamiltonian%ee, &
                  this%hamiltonian%hall, this%hamiltonian%lsham, this%lattice%nn, &
                  this%lattice%iz, this%lattice%kk, nb, size(this%lattice%nn, 2), &
                  this%lattice%ntype, this%lattice%nmax, this%control%lld, a, b, mu_tmp, &
                  .false., this%hamiltonian%ee, this%hamiltonian%hall, this%hamiltonian%lsham)
            end if
            mu_n_orb(:, :, :) = mu_n_orb(:, :, :) + mu_tmp(:, :, :)
            cycle
         end if

         do n=1, this%control%lld
            call show_progress(n, this%control%lld)
            if (n == 1) then
               v1(:, :, :) = psiref(:, :, :)
            else if (n == 2) then
               v0(:, :, :) = v1(:, :, :)
               if (this%hamiltonian%hoh) then
                  call this%ham_hoh_vec_matmul(v0, v1, a, b)
               else
                  call this%ham_vec_matmul(v0, v1, a, b)
               end if
               this%izero(:) = this%idum(:)
            else if (n > 2) then
               if (this%hamiltonian%hoh) then
                  call this%ham_hoh_vec_matmul(v1, v2, a, b)
               else
                  call this%ham_vec_matmul(v1, v2, a, b)
               end if
               this%izero(:) = this%idum(:)
               v2(:, :, :) = 2 * v2(:, :, :) - v0(:, :, :)
               v0(:, :, :) = v1(:, :, :)
               v1(:, :, :) = v2(:, :, :)
               v2(:, :, :) = (0.0d0, 0.0d0)
            end if
            right_vec(:, :, :) = v1(:, :, :)
            dum(:, :) = (0.0d0, 0.0d0)
            !$omp parallel do default(shared) private(k) reduction(+:dum)  schedule(dynamic)
            do k=1, this%lattice%kk
               call zgemm('c', 'n', nb, nb, nb, cone, left_vec(:, :, k), nb, right_vec(:, :, k), nb, cone, dum(:, :), nb)
            end do
            !$omp end parallel do
            mu_n_orb(:, :, n) = mu_n_orb(:, :, n) + dum(:, :)
         end do
      end do

      mu_n_orb(:, :, :) = mu_n_orb(:, :, :) / real(this%lattice%kk)

      do l = 1, nb
         do m = 1, nb
            mu_n_orb(l, m, :) = mu_n_orb(l, m, :)*kernel(:)
         end do
      end do

      mu_n_orb(:, :, 2:size(kernel)) = mu_n_orb(:, :, 2:size(kernel))*2.0_rp

      g0(:, :, :) = (0.0d0, 0.0d0)
      !$omp parallel do default(shared) private(ie, i, exp_factor, l,m)
      do ie = 1, this%en%channels_ldos + 10
         do i = 1, size(kernel)
            exp_factor = -i_unit*exp(-i_unit*(i - 1)*acos(wscale(ie)))
            do l = 1, nb
               do m = 1, nb
                  g0(l, m, ie) = g0(l, m, ie) + mu_n_orb(l, m, i)*aimag(exp_factor)
               end do
            end do
         end do
         do l = 1, nb
            do m = 1, nb
               g0(l, m, ie) = g0(l, m, ie)/((sqrt((a**2) - ((this%en%ene(ie) - b)**2))))
            end do
         end do
      end do
      !$omp end parallel do
      do ie = 1, this%en%channels_ldos + 10
         lzi(ie) = rtrace(g0(:, :, ie)) 
      end do
      ! Log a quick diagnostic: maximum absolute value in g0
      maxg_tmp = 0.0_rp
      do ie_tmp = 1, this%en%channels_ldos + 10
         maxg_tmp = max(maxg_tmp, maxval(abs(g0(:, :, ie_tmp))))
      end do
      call g_logger%info('chebyshev_orbital_mod: max|g0|='//fmt('e12.5', maxg_tmp), __FILE__, __LINE__)
      do ie = 1, this%en%channels_ldos + 10
         call simpson_f(lz, this%en%ene, this%en%ene(ie), this%en%nv1, lzi, .true., .false., 0.0d0)
         write(50, '(3es16.6)') this%en%ene(ie) - this%en%fermi, -(lz/pi), -(1/pi)*lzi(ie)
      end do
   end subroutine chebyshev_orbital_mod

end submodule recursion_transport
