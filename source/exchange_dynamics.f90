submodule (exchange_mod) exchange_dynamics
   implicit none

contains

   !---------------------------------------------------------------------------
   ! DESCRIPTION:
   !> @brief
   !> Calculation of the Gilbert damping parameters in real-space
   !> based on the LMTO solution, torque-correlation model following
   !> PRB 108, 014433 (2023), Eq. (15), in the T -> 0 limit:
   !>   alpha_ij^{mu nu} = alpha_C Tr[T_i^mu A_ij (T_j^nu)^dagger A_ji] at E_F,
   !> with A_ij = (G_ij - G_ji^dagger)/(2i) built from G - G^dagger (not Im G),
   !> alpha_C = g/(pi m_t) = 2/(pi m_spin) since g = 2(1 + m_orb/m_spin).
   !> E_F is the energy-grid point nearest to en%fermi.
   !> The following calculation works better with hoh.
   !> Implemented by Ivan Miranda on 14.11.2023
   !> Revised by Ivan Miranda on 29.04.2025
   !---------------------------------------------------------------------------
   function damping_ready(this) result(ready)
      class(exchange) :: this
      logical :: ready

      ready = this%control%nsp == 2
      if (.not. ready) then
         call g_logger%warning('calculate_gilbert_damping: needs nsp = 2 (collinear with l.s); skipped.', __FILE__, __LINE__)
         return
      end if
      call this%hamiltonian%torque_operator_collinear()
   end function damping_ready

   !---------------------------------------------------------------------------
   ! DESCRIPTION:
   !> @brief
   !> Pair loop of the exchange consumers (J/D/A, two-index J/D/A, Gilbert damping, moment of inertia, static
   !> transverse chi0 of spin_response_rs).
   !> @details Every enabled consumer runs its per-pair kernel on the Green functions of the pair, then its finalize
   !>          writes the outputs. With stream = .false. the Green functions of all local pairs are already filled
   !>          (k-space routes) and the kernels read slot = local pair index. With stream = .true. (real-space recursion
   !>          route) the Green-function arrays hold one slot: each pair is reconstructed into slot 1 before the kernels.
   !---------------------------------------------------------------------------
   module subroutine calculate_pairwise(this, stream, do_exchange, do_damping, do_inertia, do_chi0, bnf)
      use mpi_mod
      class(exchange) :: this
      logical, intent(in) :: stream, do_exchange, do_damping, do_inertia, do_chi0, bnf
      type(energy_nodes) :: nodes
      integer :: i, j, njij_glob, slot, ief, nenergy, nres, nb
      real(rp) :: step_size
      logical :: damping, inertia, moments
      complex(rp), allocatable :: h(:, :), gij0(:, :), gji0(:, :), gij2(:, :), gji2(:, :)
      real(rp), allocatable :: kernel(:)
      real(rp), allocatable :: xc(:, :), xcso(:, :), xcfo(:, :), xcparts(:, :)
      ! damping: dpair(1:9) Re tensor at E_F, dpair(10:18) Im tensor at E_F, dpair(19) prefactor
      real(rp), allocatable :: dpair(:, :), dtotal(:, :), dcontrib(:, :)
      real(rp), allocatable :: ipair(:, :), ipair_b(:, :, :), itotal(:, :), icontrib(:, :)
      complex(rp), allocatable :: chi0(:), lin(:), lin1(:), chi0j(:), chi0w(:, :)
      real(rp), allocatable :: md(:), mdj(:), j0(:), omega(:)
      integer, allocatable :: kshift(:)
      logical :: juelich, do_j0, dynamic
      real(rp) :: eta_dyn

      damping = do_damping
      if (damping) damping = damping_ready(this)
      inertia = do_inertia
      moments = this%control%exchange_integration == 'moments'
      juelich = .false.
      if (inertia) inertia = inertia_ready(this, step_size, moments, bnf)
      nenergy = size(this%en%ene)
      ief = fermi_index(this%en%ene, this%en%fermi)
      if (do_exchange) then
         ! row = [jij dij aij]; xcparts row = [jcd, jsd, jcc, jsc, dcc(3), dsc(3), isd(9), isc(9)]
         allocate (xc(13, this%lattice%njij), xcso(13, this%lattice%njij), xcfo(13, this%lattice%njij), &
                   xcparts(28, this%lattice%njij), source=0.0_rp)
         nodes = real_mesh_nodes(this)
      end if
      if (do_chi0) then
         allocate (chi0(this%lattice%njij), source=(0.0_rp, 0.0_rp))
         allocate (md(this%lattice%njij), source=0.0_rp)
         ! Juelich vertex: needs the raw moments of each pair (H_ij from mu_1), so the real-space Chebyshev route only
         juelich = stream .and. this%control%recur == 'chebyshev'
         if (juelich) allocate (chi0j(this%lattice%njij), source=(0.0_rp, 0.0_rp))
         if (juelich) allocate (mdj(this%lattice%njij), source=0.0_rp)
         if (.not. do_exchange) nodes = real_mesh_nodes(this)
         dynamic = .false.
         if (moments) then
            call g_logger%info('do_chi0: chi0_dynamic.dat and chi_rs_q.dat need the energy-mesh route; not written with exchange_integration = moments', &
                               __FILE__, __LINE__)
         else
            call chi0_dynamic_setup(this, nodes, kshift, omega, dynamic, eta_dyn)
            if (dynamic) allocate (chi0w(this%lattice%njij, size(omega)), source=(0.0_rp, 0.0_rp))
         end if
      end if
      ! Local J0 sum rule: needs J_ij and the d_matrix vertex (not the onsite delta)
      do_j0 = do_chi0 .and. do_exchange .and. .not. this%use_onsite_delta
      if (do_j0) allocate (j0(this%lattice%njij), source=0.0_rp)
      ! Moment space: the stream slot 1 holds the raw moments of the pair, slot 2 the transformed ones
      if (moments .and. do_j0) then
         call this%green%chebyshev_exchange_weights(h, kernel, lin, lin1)
      else if (moments .and. do_chi0) then
         call this%green%chebyshev_exchange_weights(h, kernel, lin)
      else if (moments .and. do_exchange) then
         call this%green%chebyshev_exchange_weights(h, kernel)
      end if
      ! Energy-resolved arrays: empty in moment space, where the energy-resolved files are not written
      nres = merge(0, nenergy, moments)
      if (damping) allocate (dtotal(9, nres), dcontrib(9, nres), dpair(19, this%lattice%njij), source=0.0_rp)
      if (inertia) allocate (itotal(9, nres), icontrib(9, nres), ipair_b(4, nres, this%lattice%njij), &
                             ipair(18, this%lattice%njij), source=0.0_rp)

      if (moments .and. (damping .or. inertia)) then
         nb = size(this%green%gij, 1)
         allocate (gij0(nb, nb), gji0(nb, nb), gij2(nb, nb), gji2(nb, nb))
      end if
      if (stream) call this%green%prepare_intersite_gf()
      ! Each rank holds the pairs start_atom..end_atom (local index g2l_map)
      do njij_glob = start_atom, end_atom
         i = this%lattice%ijpair(njij_glob, 1) ! Atom number in the clust file, atom i
         j = this%lattice%ijpair(njij_glob, 2) ! Atom number in the clust file, atom j
         slot = g2l_map(njij_glob)
         if (moments) then
            slot = 1
            call this%green%fill_intersite_moments_pair(njij_glob, slot)
         else if (stream) then
            slot = 1
            call this%green%fill_intersite_gf_pair(njij_glob, slot)
            call this%green%fill_intersite_gf_twoindex_pair(slot)
         end if
         ! Before the exchange kernels: in moment space they overwrite slot 2, which chi0_pair fills with the p = 0 transform
         if (do_chi0) then
            if (moments) then
               call chi0_pair_moments(this, h, kernel, lin, i == j, chi0(njij_glob), md(njij_glob))
               if (juelich) call juelich_pair_moments(this, h, kernel, lin, njij_glob, i, j, chi0j(njij_glob), mdj(njij_glob))
            else
               call chi0_pair_mesh(this, nodes, slot, i == j, chi0(njij_glob), md(njij_glob))
               if (dynamic) call chi0_pair_dynamic(this, nodes, slot, kshift, eta_dyn, chi0w(njij_glob, :))
               if (juelich) call juelich_pair_mesh(this, nodes, slot, njij_glob, i, j, chi0j(njij_glob), mdj(njij_glob))
            end if
         end if
         if (do_j0 .and. i == j) then
            if (moments) then
               call j0_local_moments(this, i, lin, lin1, j0(njij_glob))
            else
               call j0_local_mesh(this, nodes, slot, i, j0(njij_glob))
            end if
         end if
         if (do_exchange .and. moments) then
            call moment_exchange_pair(this, h, kernel, i, j, xc(:, njij_glob), xcso(:, njij_glob), xcfo(:, njij_glob), &
                                      xcparts(:, njij_glob))
         else if (do_exchange) then
            call exchange_pair(this, nodes, slot, i, j, xc(:, njij_glob))
            call exchange_twoindex_pair(this, nodes, slot, i, j, xcso(:, njij_glob), xcfo(:, njij_glob), xcparts(:, njij_glob))
         end if
         if (moments .and. (damping .or. inertia)) then
            call this%green%chebyshev_point_pair(njij_glob, gij0, gji0, gij2, gji2)
            if (damping) call damping_point_pair(this, i, j, bnf, gij0, gji0, dpair(:, njij_glob))
            if (inertia) call inertia_point_pair(this, i, j, gij0, gji0, gij2, gji2, ipair(:, njij_glob))
         else
            if (damping) then
               call damping_pair(this, slot, i, j, ief, bnf, dpair(:, njij_glob), dcontrib)
               dtotal = dtotal + dcontrib
            end if
            if (inertia) then
               call inertia_pair(this, slot, i, j, ief, step_size, bnf, ipair(:, njij_glob), ipair_b(:, :, njij_glob), icontrib)
               itotal = itotal + icontrib
            end if
         end if
      end do

      if (do_exchange) then
         call exchange_finalize(this, xc)
         call exchange_twoindex_finalize(this, xcso, xcfo, xcparts)
      end if
      if (do_chi0) then
         if (juelich) then
            call chi0_finalize(this, chi0, md, chi0j, mdj, xc, j0, chi0w, omega)
         else
            call chi0_finalize(this, chi0, md, xc=xc, j0=j0, chi0w=chi0w, omega=omega)
         end if
      end if
      if (damping) call damping_finalize(this, dpair, dtotal, ief, moments, bnf)
      if (inertia) call inertia_finalize(this, ipair, ipair_b, itotal, ief, moments, bnf)
   end subroutine calculate_pairwise

   !> chi0_ij of the pair in Green-function slot `slot` on the real energy mesh (Simpson with the Fermi function), and for a
   !> self pair its d moment md = -(1/pi) Im int f Tr_d[G^upup - G^dndn] dE (0 otherwise).
   subroutine chi0_pair_mesh(this, nodes, slot, self_pair, chi0, md)
      use spin_response_rs_mod, only: chi0_traces, chi0_from_traces, d_moment_trace
      class(exchange) :: this
      type(energy_nodes), intent(in) :: nodes
      integer, intent(in) :: slot
      logical, intent(in) :: self_pair
      complex(rp), intent(out) :: chi0
      real(rp), intent(out) :: md
      complex(rp) :: t(size(nodes%z), 2)
      real(rp) :: re(2), im(2)
      integer :: k, n

      n = size(nodes%z)
      t = chi0_traces(this%green%gij(:, :, 1:n, slot), this%green%gji(:, :, 1:n, slot))
      do k = 1, 2
         call nodes%integrate(real(t(:, k), rp), re(k))
         call nodes%integrate(aimag(t(:, k)), im(k))
      end do
      chi0 = chi0_from_traces(cmplx(re(1), im(1), rp), cmplx(re(2), im(2), rp))
      md = 0.0_rp
      if (self_pair) then
         call nodes%integrate(aimag(d_moment_trace(this%green%gij(:, :, 1:n, slot))), md)
         md = -md/pi
      end if
   end subroutine chi0_pair_mesh

   !> chi0_ij from the raw moments in slot 1 and their p = 0 bilinear transform, written to slot 2:
   !> int f Tr[A(E) B(E)] dE = sum_m Tr[A_m B~_m] (see moment_exchange_pair). For a self pair md is its d moment from the
   !> linear weights lin (chebyshev_exchange_weights), 0 otherwise.
   subroutine chi0_pair_moments(this, h, kernel, lin, self_pair, chi0, md)
      use spin_response_rs_mod, only: chi0_traces, chi0_from_traces, d_moment_trace
      class(exchange) :: this
      complex(rp), intent(in) :: h(0:, 0:), lin(:)
      real(rp), intent(in) :: kernel(:)
      logical, intent(in) :: self_pair
      complex(rp), intent(out) :: chi0
      real(rp), intent(out) :: md
      complex(rp), allocatable :: t(:, :)
      integer :: n

      n = size(kernel)
      md = 0.0_rp
      if (self_pair) md = -aimag(sum(lin*d_moment_trace(this%green%gij(:, :, 1:n, 1))))/pi
      call this%green%transform_intersite_moments(1, 2, h(:, 0), kernel)
      t = chi0_traces(this%green%gij(:, :, 1:n, 1), this%green%gji(:, :, 1:n, 2))
      chi0 = chi0_from_traces(sum(t(:, 1)), sum(t(:, 2)))
   end subroutine chi0_pair_moments

   !> Vertex of cluster atom i: de_k(e) = a_k + b_k e (d_matrix) and r_k = W_dn/W_up of the 9 orbitals with l <= 2.
   subroutine local_vertex(this, i, a, b, r)
      class(exchange) :: this
      integer, intent(in) :: i
      real(rp), intent(out) :: a(9), b(9), r(9)
      complex(rp) :: m0(9, 9), m1(9, 9)
      integer :: l, k

      associate (sa => this%symbolic_atom(this%lattice%iz(i)))
         call sa%d_matrix(m0, 0.0_rp)
         call sa%d_matrix(m1, 1.0_rp)
         r = 1.0_rp
         do l = 0, min(sa%potential%lmax, 2)
            r(l*l + 1:(l + 1)**2) = sa%potential%dele(l, 2)/sa%potential%dele(l, 1)
         end do
      end associate
      do k = 1, 9
         a(k) = real(m0(k, k), rp)
         b(k) = real(m1(k, k), rp) - a(k)
      end do
   end subroutine local_vertex

   !> Local J0 (mRy, normalization of xc(1)) of self pair (i, i) on the real energy mesh from slot `slot`:
   !> (1e3/4 pi) Im int f sum_k de_k [r_k G^dn_kk - G^up_kk/r_k] dE.
   subroutine j0_local_mesh(this, nodes, slot, i, j0)
      use spin_response_rs_mod, only: j0_local_traces
      class(exchange) :: this
      type(energy_nodes), intent(in) :: nodes
      integer, intent(in) :: slot, i
      real(rp), intent(out) :: j0
      complex(rp), allocatable :: t(:, :)
      real(rp) :: a(9), b(9), r(9)
      integer :: n

      n = size(nodes%z)
      call local_vertex(this, i, a, b, r)
      t = j0_local_traces(this%green%gij(:, :, 1:n, slot), a, b, r)
      call nodes%integrate(aimag(t(:, 1) + real(nodes%z, rp)*t(:, 2)), j0)
      j0 = j0*1.0e3_rp/(4.0_rp*pi)
   end subroutine j0_local_mesh

   !> The same in moment space from the raw moments of the self pair in slot 1 and the linear weights lin (E^0), lin1 (E^1).
   subroutine j0_local_moments(this, i, lin, lin1, j0)
      use spin_response_rs_mod, only: j0_local_traces
      class(exchange) :: this
      integer, intent(in) :: i
      complex(rp), intent(in) :: lin(:), lin1(:)
      real(rp), intent(out) :: j0
      complex(rp), allocatable :: t(:, :)
      real(rp) :: a(9), b(9), r(9)

      call local_vertex(this, i, a, b, r)
      t = j0_local_traces(this%green%gij(:, :, 1:size(lin), 1), a, b, r)
      j0 = aimag(sum(lin*t(:, 1)) + sum(lin1*t(:, 2)))*1.0e3_rp/(4.0_rp*pi)
   end subroutine j0_local_moments

   !> Juelich coefficients of cluster atom iat (its type's d channel E_nu and ppar, E_F = en%fermi).
   subroutine site_juelich(this, iat, alpha, beta)
      use spin_response_rs_mod, only: juelich_vectors
      class(exchange) :: this
      integer, intent(in) :: iat
      real(rp), intent(out) :: alpha(:), beta(:)

      associate (pot => this%symbolic_atom(this%lattice%iz(iat))%potential)
         call juelich_vectors(pot%enu(2, 1:2), pot%ppar(2, 1:2), this%en%fermi, alpha, beta)
      end associate
   end subroutine site_juelich

   !> Juelich chi0_ij of global pair ia_glob (atoms i, j) on the real mesh from slot `slot`, with G~ of juelich_green and
   !> H_ij from the raw moments; for a self pair also its Juelich d moment (0 otherwise).
   subroutine juelich_pair_mesh(this, nodes, slot, ia_glob, i, j, chi0, md)
      use spin_response_rs_mod, only: chi0_traces, chi0_from_traces, d_moment_trace, juelich_green
      class(exchange) :: this
      type(energy_nodes), intent(in) :: nodes
      integer, intent(in) :: slot, ia_glob, i, j
      complex(rp), intent(out) :: chi0
      real(rp), intent(out) :: md
      complex(rp), allocatable :: gt_ij(:, :, :), gt_ji(:, :, :), hij(:, :), hji(:, :), t(:, :)
      real(rp), allocatable :: ai(:), bi(:), aj(:), bj(:)
      real(rp) :: a, b, re(2), im(2)
      integer :: n, nb_, k

      n = size(nodes%z)
      nb_ = size(this%green%gij, 1)
      allocate (gt_ij(nb_, nb_, n), gt_ji(nb_, nb_, n), hij(nb_, nb_), hji(nb_, nb_), ai(nb_), bi(nb_), aj(nb_), bj(nb_))
      call this%green%pair_hamiltonian_block(ia_glob, hij, hji, a, b)
      call site_juelich(this, i, ai, bi)
      call site_juelich(this, j, aj, bj)
      call juelich_green(this%green%gij(:, :, 1:n, slot), hij, real(nodes%z), ai, bi, aj, bj, i == j, gt_ij)
      call juelich_green(this%green%gji(:, :, 1:n, slot), hji, real(nodes%z), aj, bj, ai, bi, i == j, gt_ji)
      t = chi0_traces(gt_ij, gt_ji)
      do k = 1, 2
         call nodes%integrate(real(t(:, k), rp), re(k))
         call nodes%integrate(aimag(t(:, k)), im(k))
      end do
      chi0 = chi0_from_traces(cmplx(re(1), im(1), rp), cmplx(re(2), im(2), rp))
      md = 0.0_rp
      if (i == j) then
         call nodes%integrate(aimag(d_moment_trace(gt_ij)), md)
         md = -md/pi
      end if
   end subroutine juelich_pair_mesh

   !> Juelich chi0_ij of global pair ia_glob (atoms i, j) in moment space: the raw moments in slot 1 become mu~ of
   !> juelich_moments (two fewer moments), and int f Tr[A B] dE = sum_m Tr[A~_m B~t_m] with the p = 0 transform of the
   !> j side; for a self pair also its Juelich d moment from the linear weights (0 otherwise).
   subroutine juelich_pair_moments(this, h, kernel, lin, ia_glob, i, j, chi0, md)
      use math_mod, only: cheb_bilinear_transform
      use spin_response_rs_mod, only: chi0_traces, chi0_from_traces, d_moment_trace, juelich_moments
      class(exchange) :: this
      complex(rp), intent(in) :: h(0:, 0:), lin(:)
      real(rp), intent(in) :: kernel(:)
      integer, intent(in) :: ia_glob, i, j
      complex(rp), intent(out) :: chi0
      real(rp), intent(out) :: md
      complex(rp), allocatable :: mt_ij(:, :, :), mt_ji(:, :, :), tt_ji(:, :, :), hij(:, :), hji(:, :), t(:, :)
      real(rp), allocatable :: ai(:), bi(:), aj(:), bj(:)
      real(rp) :: a, b
      integer :: n, nb_

      n = size(kernel) - 2
      nb_ = size(this%green%gij, 1)
      allocate (mt_ij(nb_, nb_, n), mt_ji(nb_, nb_, n), tt_ji(nb_, nb_, n), hij(nb_, nb_), hji(nb_, nb_), &
                ai(nb_), bi(nb_), aj(nb_), bj(nb_))
      call this%green%pair_hamiltonian_block(ia_glob, hij, hji, a, b)
      call site_juelich(this, i, ai, bi)
      call site_juelich(this, j, aj, bj)
      call juelich_moments(this%green%gij(:, :, 1:n + 2, 1), a, b, ai, bi, aj, bj, mt_ij)
      call juelich_moments(this%green%gji(:, :, 1:n + 2, 1), a, b, aj, bj, ai, bi, mt_ji)
      call cheb_bilinear_transform(h(:, 0), kernel(1:n), mt_ji, tt_ji)
      t = chi0_traces(mt_ij, tt_ji)
      chi0 = chi0_from_traces(sum(t(:, 1)), sum(t(:, 2)))
      md = 0.0_rp
      if (i == j) md = -aimag(sum(lin(1:n)*d_moment_trace(mt_ij)))/pi
   end subroutine juelich_pair_moments

   !> Frequency grid of the dynamic chi0_ij(omega): the omega of &spin_response rounded to kshift*dE, dE the step of the
   !> energy mesh, omega = kshift*dE, and its broadening eta (Ry). dynamic = .false. (and a warning) when the mesh is not uniform.
   subroutine chi0_dynamic_setup(this, nodes, kshift, omega, dynamic, eta)
      use spin_response_mod, only: read_omega_grid
      class(exchange) :: this
      type(energy_nodes), intent(in) :: nodes
      integer, allocatable, intent(out) :: kshift(:)
      real(rp), allocatable, intent(out) :: omega(:)
      logical, intent(out) :: dynamic
      real(rp), intent(out) :: eta
      real(rp) :: de
      integer :: n

      n = size(nodes%z)
      de = (real(nodes%z(n), rp) - real(nodes%z(1), rp))/real(n - 1, rp)
      dynamic = n > 2
      if (dynamic) dynamic = maxval(abs(real(nodes%z(2:n), rp) - real(nodes%z(1:n - 1), rp) - de)) <= 1.0e-6_rp*de
      if (.not. dynamic) then
         call g_logger%warning('do_chi0: the energy mesh is not uniform; chi0_dynamic.dat and chi_rs_q.dat not written', &
                               __FILE__, __LINE__)
         return
      end if
      eta = 0.0_rp
      call read_omega_grid(this%lattice%control%fname, omega, eta)
      kshift = nint(omega/de)
      omega = kshift*de
   end subroutine chi0_dynamic_setup

   !> chi0_ij(omega + i eta) of the pair in Green-function slot `slot` for the shifts kshift (chi0_dynamic_traces on the
   !> mesh, Simpson with the Fermi function; for eta > 0 the propagator is dynamic_propagator). The G blocks of the slot
   !> are copied once.
   subroutine chi0_pair_dynamic(this, nodes, slot, kshift, eta, chi0w)
      use spin_response_rs_mod, only: chi0_dynamic_traces, dynamic_propagator
      class(exchange) :: this
      type(energy_nodes), intent(in) :: nodes
      integer, intent(in) :: slot, kshift(:)
      real(rp), intent(in) :: eta
      complex(rp), intent(out) :: chi0w(:)
      complex(rp), allocatable :: gij(:, :, :), gji(:, :, :), gp(:, :, :)
      complex(rp) :: t(size(nodes%z), 2)
      real(rp) :: re, im
      integer :: iw, n

      n = size(nodes%z)
      gij = this%green%gij(:, :, 1:n, slot)
      gji = this%green%gji(:, :, 1:n, slot)
      if (eta > 0.0_rp) gp = dynamic_propagator(gij, (real(nodes%z(n), rp) - real(nodes%z(1), rp))/real(n - 1, rp), eta)
      do iw = 1, size(kshift)
         if (eta > 0.0_rp) then
            t = chi0_dynamic_traces(gij, gji, kshift(iw), gp)
         else
            t = chi0_dynamic_traces(gij, gji, kshift(iw))
         end if
         call nodes%integrate(real(t(:, 1) + t(:, 2), rp), re)
         call nodes%integrate(aimag(t(:, 1) + t(:, 2)), im)
         chi0w(iw) = cmplx(re, im, rp)
      end do
   end subroutine chi0_pair_dynamic

   !> Sum chi0, md (and the Juelich chi0j, mdj when present) over the ranks; on rank 0 write chi0_ij.dat, the type
   !> diagnostics chi0_types.dat, the adiabatic spectrum chi0_adiabatic.dat at the q points of &spin_response, the
   !> cluster spectrum chi0_cluster.dat, with xc and j0 present the local J0 sum rule j0_sum_rule.dat, and with chi0w
   !> present the dynamic chi0_dynamic.dat and chi_rs_q.dat.
   subroutine chi0_finalize(this, chi0, md, chi0j, mdj, xc, j0, chi0w, omega)
      use mpi_mod
      use spin_response_rs_mod, only: write_chi0_pairs, type_sums, write_chi0_types, type_sums_q, write_chi0_adiabatic, &
                                      cluster_sites, write_chi0_cluster, write_j0_sum_rule, write_chi0_dynamic, write_chi_rs_q
      use spin_response_mod, only: read_q_points
      class(exchange) :: this
      complex(rp), intent(inout) :: chi0(:)
      real(rp), intent(inout) :: md(:)
      complex(rp), intent(inout), optional :: chi0j(:)
      real(rp), intent(inout), optional :: mdj(:)
      real(rp), intent(in), optional :: xc(:, :)
      real(rp), intent(inout), optional :: j0(:)
      complex(rp), intent(inout), optional :: chi0w(:, :)
      real(rp), intent(in), optional :: omega(:)
      logical :: written
      integer :: nt, it, p, iq, np
      integer, allocatable :: seed(:), npair(:), pairs(:, :), rep(:)
      complex(rp), allocatable :: chi0f(:), chi0jf(:)
      real(rp), allocatable :: mdf(:), mdjf(:)
      real(rp), allocatable :: m(:), chi0s(:, :), mj(:), chi0sj(:, :), c_up(:), c_dn(:), rdir(:, :), q(:, :), qcart(:, :), &
                               qabs(:)
      real(rp) :: cell_inverse(3, 3)
      integer, allocatable :: site(:)
      complex(rp), allocatable :: chi0c(:, :), chi0cj(:, :)
      real(rp), allocatable :: mc(:), mcj(:)

#ifdef USE_MPI
      call MPI_ALLREDUCE(MPI_IN_PLACE, chi0, size(chi0), MPI_DOUBLE_COMPLEX, MPI_SUM, MPI_COMM_WORLD, ierr)
      call MPI_ALLREDUCE(MPI_IN_PLACE, md, size(md), MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
      if (present(chi0w)) call MPI_ALLREDUCE(MPI_IN_PLACE, chi0w, size(chi0w), MPI_DOUBLE_COMPLEX, MPI_SUM, MPI_COMM_WORLD, ierr)
      if (present(chi0j)) then
         call MPI_ALLREDUCE(MPI_IN_PLACE, chi0j, size(chi0j), MPI_DOUBLE_COMPLEX, MPI_SUM, MPI_COMM_WORLD, ierr)
         call MPI_ALLREDUCE(MPI_IN_PLACE, mdj, size(mdj), MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
      end if
      if (present(j0)) call MPI_ALLREDUCE(MPI_IN_PLACE, j0, size(j0), MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
#endif
      if (rank /= 0) return
      ! pair_unique: every sum below runs over the full stars, each member taking the value of its representative
      np = size(chi0)
      if (allocated(this%lattice%pair_rep)) then
         pairs = this%lattice%pair_full
         rep = this%lattice%pair_rep
      else
         pairs = this%lattice%ijpair(1:np, :)
         rep = [(p, p=1, np)]
      end if
      chi0f = chi0(rep)
      mdf = md(rep)
      if (present(chi0j)) then
         chi0jf = chi0j(rep)
         mdjf = mdj(rep)
      end if
      if (present(j0)) call write_j0_sum_rule('j0_sum_rule.dat', pairs, this%lattice%iz, j0(rep), xc(1, rep))
      nt = this%lattice%ntype
      allocate (seed(nt), npair(nt), m(nt), chi0s(nt, nt), mj(nt), chi0sj(nt, nt), c_up(nt), c_dn(nt))
      call type_sums(pairs, this%lattice%iz, nt, chi0f, mdf, seed, npair, m, chi0s)
      do it = 1, nt
         c_up(it) = this%symbolic_atom(it)%potential%center_band(3, 1)
         c_dn(it) = this%symbolic_atom(it)%potential%center_band(3, 2)
      end do
      if (present(chi0j)) then
         call write_chi0_pairs('chi0_ij.dat', this%lattice%ijpair(1:np, :), this%lattice%iz, this%lattice%cr, chi0, chi0j)
         call type_sums(pairs, this%lattice%iz, nt, chi0jf, mdjf, seed, npair, mj, chi0sj)
         call write_chi0_types('chi0_types.dat', seed, npair, m, chi0s, c_up, c_dn, mj, chi0sj)
      else
         call write_chi0_pairs('chi0_ij.dat', this%lattice%ijpair(1:np, :), this%lattice%iz, this%lattice%cr, chi0)
         call write_chi0_types('chi0_types.dat', seed, npair, m, chi0s, c_up, c_dn)
      end if

      ! Adiabatic spectrum: r_j - r_i in direct coordinates, as site_offset in spin_response; q_cart = C^T q (2 pi/a)
      cell_inverse = merge(this%lattice%a_cart_inv, inverse_3x3(this%lattice%a), this%lattice%a_cart_inv_ready)
      allocate (rdir(3, size(pairs, 1)))
      do p = 1, size(pairs, 1)
         rdir(:, p) = matmul(cell_inverse, this%lattice%cr(:, pairs(p, 2)) - this%lattice%cr(:, pairs(p, 1)))
      end do
      call read_q_points(this%lattice%control%fname, q)
      qcart = matmul(transpose(cell_inverse), q)
      allocate (qabs(size(q, 2)))
      do iq = 1, size(q, 2)
         qabs(iq) = 2.0_rp*pi*norm2(qcart(:, iq))/this%lattice%alat
      end do
      if (present(chi0j)) then
         call write_chi0_adiabatic('chi0_adiabatic.dat', q, qcart, qabs, seed, &
                                   type_sums_q(pairs, this%lattice%iz, seed, chi0f, rdir, q), chi0s, m, &
                                   type_sums_q(pairs, this%lattice%iz, seed, chi0jf, rdir, q), chi0sj, mj)
      else
         call write_chi0_adiabatic('chi0_adiabatic.dat', q, qcart, qabs, seed, &
                                   type_sums_q(pairs, this%lattice%iz, seed, chi0f, rdir, q), chi0s, m)
      end if

      ! Cluster of the atoms with a self pair
      call cluster_sites(pairs, chi0f, mdf, site, chi0c, mc)
      if (present(chi0j)) then
         call cluster_sites(pairs, chi0jf, mdjf, site, chi0cj, mcj)
         call write_chi0_cluster('chi0_cluster.dat', site, this%lattice%iz, mc, chi0c, mcj, chi0cj)
      else
         call write_chi0_cluster('chi0_cluster.dat', site, this%lattice%iz, mc, chi0c)
      end if
      if (present(chi0w)) then
         call write_chi0_dynamic('chi0_dynamic.dat', pairs, omega, chi0w(rep, :))
         call write_chi_rs_q('chi_rs_q.dat', q, pairs, this%lattice%iz, seed, rdir, omega, chi0w(rep, :), &
                             chi0s, m, written)
         if (.not. written) call g_logger%warning('do_chi0: chi_rs_q.dat not written (a type without a self pair or |m| < 1e-6)', &
                                                  __FILE__, __LINE__)
      end if
   end subroutine chi0_finalize

   !> J, D, A of pair (i, j) from the raw moments in Green-function slot 1 (see fill_intersite_moments_pair). With
   !> Delta = alpha + beta E the integral is the sum over the E^p terms (alpha_i, alpha_j; beta_i, alpha_j and alpha_i, beta_j;
   !> beta_i, beta_j) of sum_m Tr[Di X_m Dj Y_m], X the raw moments (slot 1, i side) and Y the p-transformed ones (slot 2, j side).
   !> The sums are contracted as the 12 x 12 family-pair traces T(X, Y); every output is a combination of those.
   subroutine moment_exchange_pair(this, h, kernel, i, j, xc, xcso, xcfo, xcparts)
      class(exchange) :: this
      complex(rp), intent(in) :: h(0:, 0:)
      real(rp), intent(in) :: kernel(:)
      integer, intent(in) :: i, j
      real(rp), intent(out) :: xc(13), xcso(13), xcfo(13), xcparts(28)
      ! Family index: 1 Gnmag, 1 + k Gk (k = x, y, z), 5 g00, 6 g01, 6 + k gk0, 9 + k gk1
      integer, parameter :: c0 = 5, c1 = 6, s0 = 6, s1 = 9
      real(rp), parameter :: f = 1.0e3_rp/(4.0_rp*pi)
      complex(rp) :: alpha(9, 9, 2), beta(9, 9, 2), tt(12, 12)
      complex(rp), allocatable :: xf(:, :, :, :), yf(:, :, :, :), yt(:, :), z(:, :)
      real(rp) :: jcd, jcc, jsd, jsc, dsc, dcc, isd, isc
      integer :: p, ti, tj, nmom, m, q, k, l, idx

      nmom = size(kernel)
      allocate (xf(9, 9, nmom, 12), yf(9, 9, nmom, 12), yt(81*nmom, 12), z(12, 81*nmom))
      beta = (0.0_rp, 0.0_rp)
      if (this%use_onsite_delta) then
         alpha(:, :, 1) = onsite_exchange_delta(this, i)
         alpha(:, :, 2) = onsite_exchange_delta(this, j)
      else
         call this%symbolic_atom(this%lattice%iz(i))%d_matrix(alpha(:, :, 1), 0.0_rp)
         call this%symbolic_atom(this%lattice%iz(j))%d_matrix(alpha(:, :, 2), 0.0_rp)
         call this%symbolic_atom(this%lattice%iz(i))%d_matrix(beta(:, :, 1), 1.0_rp)
         call this%symbolic_atom(this%lattice%iz(j))%d_matrix(beta(:, :, 2), 1.0_rp)
         beta = beta - alpha
      end if
      call stack_families(this, 1, .false., xf)
      tt = (0.0_rp, 0.0_rp)
      do p = 0, merge(0, 2, this%use_onsite_delta)
         call this%green%transform_intersite_moments(1, 2, h(:, p), kernel)
         call stack_families(this, 2, .true., yf)
         ! Tr[A X B Y] = sum_kl (A X B)(k, l) Y(l, k): z is (A X_m B)(k, l), yt is Y_m(l, k), both flattened over (k, l, m)
         do q = 1, 12
            do m = 1, nmom
               yt(81*(m - 1) + 1:81*m, q) = reshape(transpose(yf(:, :, m, q)), [81])
            end do
         end do
         do tj = 0, 1
            ti = p - tj
            if (ti < 0 .or. ti > 1) cycle
            do q = 1, 12
               do m = 1, nmom
                  z(q, 81*(m - 1) + 1:81*m) = reshape(matmul(merge(beta(:, :, 1), alpha(:, :, 1), ti == 1), &
                                                             matmul(xf(:, :, m, q), merge(beta(:, :, 2), alpha(:, :, 2), tj == 1))), [81])
               end do
            end do
            tt = tt + matmul(z, yt)
         end do
      end do

      ! J, D, A
      xc(1) = f*aimag(tt(1, 1) - tt(2, 2) - tt(3, 3) - tt(4, 4))
      do k = 1, 3
         xc(1 + k) = f*real(tt(1, 1 + k) - tt(1 + k, 1))
         do l = 1, 3
            xc(4 + k + 3*(l - 1)) = f*aimag(tt(1 + k, 1 + l) + tt(1 + l, 1 + k))
         end do
      end do
      ! Two-index J (charge/spin density and current parts), D, A
      jcd = aimag(tt(c0, c0)); jcc = aimag(tt(c1, c1))
      jsd = aimag(tt(s0 + 1, s0 + 1) + tt(s0 + 2, s0 + 2) + tt(s0 + 3, s0 + 3))
      jsc = aimag(tt(s1 + 1, s1 + 1) + tt(s1 + 2, s1 + 2) + tt(s1 + 3, s1 + 3))
      xcso(1) = f*(jcd - jsd + jcc - jsc)
      xcfo(1) = f*(jcd + jsd - jcc - jsc)
      xcparts(1:4) = f*[jcd, jsd, jcc, jsc]
      do k = 1, 3
         dsc = real(tt(c0, s1 + k)); dcc = real(tt(c1, s0 + k))
         xcso(1 + k) = f*2.0_rp*(dsc + dcc)
         xcfo(1 + k) = f*2.0_rp*(dsc - dcc)
         xcparts(4 + k) = f*2.0_rp*dcc
         xcparts(7 + k) = f*2.0_rp*dsc
         do l = 1, 3
            idx = k + 3*(l - 1)
            isd = aimag(tt(s0 + k, s0 + l) + tt(s0 + l, s0 + k)); isc = aimag(tt(s1 + k, s1 + l) + tt(s1 + l, s1 + k))
            xcso(4 + idx) = f*(isd + isc)
            xcfo(4 + idx) = f*(isc - isd)
            xcparts(10 + idx) = f*isd
            xcparts(19 + idx) = f*isc
         end do
      end do
   end subroutine moment_exchange_pair

   !> The 12 families of Green-function slot `slot` (i side and "ij", or with j_side the j side and "ji") for moments 1:size(f, 3).
   subroutine stack_families(this, slot, j_side, f)
      class(exchange) :: this
      integer, intent(in) :: slot
      logical, intent(in) :: j_side
      complex(rp), intent(out) :: f(:, :, :, :)
      integer :: n

      n = size(f, 3)
      associate (g => this%green)
         if (j_side) then
            f(:, :, :, 1) = g%gjnmag(1:9, 1:9, 1:n, slot); f(:, :, :, 2) = g%gjx(1:9, 1:9, 1:n, slot)
            f(:, :, :, 3) = g%gjy(1:9, 1:9, 1:n, slot); f(:, :, :, 4) = g%gjz(1:9, 1:9, 1:n, slot)
            f(:, :, :, 5) = g%g00ji(1:9, 1:9, 1:n, slot); f(:, :, :, 6) = g%g01ji(1:9, 1:9, 1:n, slot)
            f(:, :, :, 7) = g%gx0ji(1:9, 1:9, 1:n, slot); f(:, :, :, 8) = g%gy0ji(1:9, 1:9, 1:n, slot)
            f(:, :, :, 9) = g%gz0ji(1:9, 1:9, 1:n, slot); f(:, :, :, 10) = g%gx1ji(1:9, 1:9, 1:n, slot)
            f(:, :, :, 11) = g%gy1ji(1:9, 1:9, 1:n, slot); f(:, :, :, 12) = g%gz1ji(1:9, 1:9, 1:n, slot)
         else
            f(:, :, :, 1) = g%ginmag(1:9, 1:9, 1:n, slot); f(:, :, :, 2) = g%gix(1:9, 1:9, 1:n, slot)
            f(:, :, :, 3) = g%giy(1:9, 1:9, 1:n, slot); f(:, :, :, 4) = g%giz(1:9, 1:9, 1:n, slot)
            f(:, :, :, 5) = g%g00ij(1:9, 1:9, 1:n, slot); f(:, :, :, 6) = g%g01ij(1:9, 1:9, 1:n, slot)
            f(:, :, :, 7) = g%gx0ij(1:9, 1:9, 1:n, slot); f(:, :, :, 8) = g%gy0ij(1:9, 1:9, 1:n, slot)
            f(:, :, :, 9) = g%gz0ij(1:9, 1:9, 1:n, slot); f(:, :, :, 10) = g%gx1ij(1:9, 1:9, 1:n, slot)
            f(:, :, :, 11) = g%gy1ij(1:9, 1:9, 1:n, slot); f(:, :, :, 12) = g%gz1ij(1:9, 1:9, 1:n, slot)
         end if
      end associate
   end subroutine stack_families

   !> Torque-correlation damping tensor of pair (i, j) read from Green-function slot `slot`: pair(1:9) Re and pair(10:18) Im
   !> at energy index ief, pair(19) prefactor; contrib(:, nv) is the pair's energy-resolved contribution.
   !> bnf: vertex (delta(E)/2) sigma of pair_vertices in place of the SOC torque.
   subroutine damping_pair(this, slot, i, j, ief, bnf, pair, contrib)
      class(exchange) :: this
      integer, intent(in) :: slot, i, j, ief
      logical, intent(in) :: bnf
      real(rp), intent(out) :: pair(19), contrib(:, :)
      complex(rp), allocatable :: Aij(:, :), Aji(:, :), ti(:, :, :), tjd(:, :, :)
      complex(rp) :: c(3, 3)
      integer :: k, l, m, nv, nb_ij, nenergy

      nenergy = size(this%en%ene)
      nb_ij = size(this%green%gij, 1)
      allocate (Aij(nb_ij, nb_ij), Aji(nb_ij, nb_ij))
      call damping_setup(this, i, pair(19))
      do nv = 1, nenergy
         call pair_vertices(this, i, j, this%en%ene(nv), bnf, ti, tjd)
         ! Anti-Hermitian parts of the intersite Green functions (times 2i)
         Aij = this%green%gij(:, :, nv, slot) - transpose(conjg(this%green%gji(:, :, nv, slot)))
         Aji = this%green%gji(:, :, nv, slot) - transpose(conjg(this%green%gij(:, :, nv, slot)))
         c = torque_trace(ti, Aij, tjd, Aji)
         m = 0
         do k = 1, 3
            do l = 1, 3
               m = m + 1
               contrib(m, nv) = pair(19)*real(c(k, l), rp)
               if (nv == ief) then
                  pair(m) = real(c(k, l), rp)
                  pair(9 + m) = aimag(c(k, l))
               end if
            end do
         end do
      end do
   end subroutine damping_pair

   !> Torque-correlation damping tensor of pair (i, j) at E_F from the point values of G_ij, G_ji (moment space).
   subroutine damping_point_pair(this, i, j, bnf, gij0, gji0, pair)
      class(exchange) :: this
      integer, intent(in) :: i, j
      logical, intent(in) :: bnf
      complex(rp), intent(in) :: gij0(:, :), gji0(:, :)
      real(rp), intent(out) :: pair(19)
      complex(rp), allocatable :: ti(:, :, :), tjd(:, :, :)
      complex(rp) :: c(3, 3)

      call damping_setup(this, i, pair(19))
      call pair_vertices(this, i, j, this%en%fermi, bnf, ti, tjd)
      c = torque_trace(ti, gij0 - transpose(conjg(gji0)), tjd, gji0 - transpose(conjg(gij0)))
      pair(1:9) = real(reshape(transpose(c), [9]), rp)
      pair(10:18) = aimag(reshape(transpose(c), [9]))
   end subroutine damping_point_pair

   !> The damping prefactor -(1/4) 2/(pi m_spin) of atom i.
   subroutine damping_setup(this, i, prefactor)
      class(exchange) :: this
      integer, intent(in) :: i
      real(rp), intent(out) :: prefactor
      integer :: k
      real(rp) :: spin_i

      ! Spin magnetic moment of atom i
      spin_i = 0.0_rp
      do k = 0, this%symbolic_atom(this%lattice%iz(i))%potential%lmax
         spin_i = spin_i + this%symbolic_atom(this%lattice%iz(i))%potential%ql(1, k, 1) - &
                  this%symbolic_atom(this%lattice%iz(i))%potential%ql(1, k, 2)
      end do
      prefactor = (-0.25_rp)*(2.0_rp/(pi*spin_i))
   end subroutine damping_setup

   !> Vertices of pair (i, j) at energy e: ti = T_i and tjd = (T_j)^dagger, (nb, nb, 3). Default: the SOC torque
   !> T = [sigma, H_so] (tmat, e unused). bnf: T = (delta(e)/2) sigma (Bhattacharjee, Nordstrom, Fransson, PRL 108, 057204
   !> (2012), J -> B_xc = delta/2), which is Hermitian, so tjd = T_j.
   subroutine pair_vertices(this, i, j, e, bnf, ti, tjd)
      class(exchange) :: this
      integer, intent(in) :: i, j
      real(rp), intent(in) :: e
      logical, intent(in) :: bnf
      complex(rp), allocatable, intent(out) :: ti(:, :, :), tjd(:, :, :)
      integer :: l

      if (bnf) then
         ti = exchange_vertex(this, i, e)
         tjd = exchange_vertex(this, j, e)
         return
      end if
      ti = this%hamiltonian%tmat(:, :, :, this%lattice%iz(i))
      allocate (tjd(size(ti, 1), size(ti, 2), 3))
      do l = 1, 3
         tjd(:, :, l) = transpose(conjg(this%hamiltonian%tmat(:, :, l, this%lattice%iz(j))))
      end do
   end subroutine pair_vertices

   !> (delta_i(e)/2) sigma^mu (mu = x, y, z) of cluster atom i in the spin-orbital basis (spin down from nb/2 + 1), with
   !> delta_i the exchange splitting of the J_ij kernels (d_matrix, or onsite_exchange_delta with exchange_delta = 'onsite'),
   !> so delta_i/2 is the exchange field B_xc of H_xc = -B_xc sigma.e.
   function exchange_vertex(this, i, e) result(v)
      class(exchange) :: this
      integer, intent(in) :: i
      real(rp), intent(in) :: e
      complex(rp), allocatable :: v(:, :, :), d(:, :)
      integer :: n

      n = size(this%green%gij, 1)/2
      allocate (v(2*n, 2*n, 3), d(n, n), source=czero)
      if (this%use_onsite_delta) then
         d(1:9, 1:9) = onsite_exchange_delta(this, i)
      else
         call this%symbolic_atom(this%lattice%iz(i))%d_matrix(d, e)
      end if
      d = 0.5_rp*d
      v(1:n, n + 1:, 1) = d; v(n + 1:, 1:n, 1) = d
      v(1:n, n + 1:, 2) = -i_unit*d; v(n + 1:, 1:n, 2) = i_unit*d
      v(1:n, 1:n, 3) = d; v(n + 1:, n + 1:, 3) = -d
   end function exchange_vertex

   subroutine damping_finalize(this, pair, total_damping, ief, moments, bnf)
      use mpi_mod
      class(exchange) :: this
      real(rp), intent(inout) :: pair(:, :), total_damping(:, :)
      integer, intent(in) :: ief
      logical, intent(in) :: moments, bnf
      integer :: i, j, njij_glob, nv, nenergy, unit_e, unit_p
      real(rp) :: factor, distance_alat, alpha(3, 3), mhat(3)

      nenergy = size(this%en%ene)
#ifdef USE_MPI
      call MPI_ALLREDUCE(MPI_IN_PLACE, total_damping, size(total_damping), MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
      call MPI_ALLREDUCE(MPI_IN_PLACE, pair, size(pair), MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
#endif

      if (rank == 0) then
         if (.not. moments) open (newunit=unit_e, FILE='damping-energy.out', STATUS='replace', ACTION='write')
         open (newunit=unit_p, FILE='alldampings.out', STATUS='replace', ACTION='write')
         if (bnf) then
            write (unit_p, '(A)') '#     i      j  alpha: xx xy xz yx yy yz zx zy zz transverse (dimensionless)'// &
               "  dist rij=ri-rj (alat)  damping_model = 'bnf'"
         else
            write (unit_p, '(A)') '#     i      j  alpha: xx xy xz yx yy yz zx zy zz transverse (dimensionless)'// &
               '  dist rij=ri-rj (alat)'
         end if
         if (moments) then
            write (*, *) 'Fermi energy used = ', this%en%fermi
         else
            write (*, *) 'ief = ', this%en%ene(ief), 'fermi = ', this%en%fermi
         end if
         do njij_glob = 1, this%lattice%njij
            i = this%lattice%ijpair(njij_glob, 1)
            j = this%lattice%ijpair(njij_glob, 2)
            distance_alat = norm2(this%lattice%cr(:, i) - this%lattice%cr(:, j))
            factor = pair(19, njij_glob)
            write (*, '(A,I6,A,I6,A)') 'Damping tensor between pair', i, ' and ', j, ' is'
            write (*, '(3ES16.8)') factor*pair(1:9, njij_glob)
            write (*, '(A,I6,A,I6,A)') 'Imaginary part of the tensor between pair', i, ' and ', j, ' is'
            write (*, '(3ES16.8)') factor*pair(10:18, njij_glob)
            write (*, *) '----------------------'
            ! Transverse damping 0.5*(Tr alpha - m.alpha.m), m the moment direction of atom i
            ! (0.5*(xx+yy) for m along z); alpha(l, k) holds component kl, the scalar is unchanged.
            alpha = reshape(factor*pair(1:9, njij_glob), [3, 3])
            mhat = this%symbolic_atom(this%lattice%iz(i))%potential%mom
            write (unit_p, '(2I7,10ES16.8,4F11.6)') i, j, factor*pair(1:9, njij_glob), &
               0.5_rp*(alpha(1, 1) + alpha(2, 2) + alpha(3, 3) - dot_product(mhat, matmul(alpha, mhat))), &
               distance_alat, this%lattice%cr(:, i) - this%lattice%cr(:, j)
         end do

         ! Energy-resolved total: sum over all listed pairs, each with its own prefactor
         if (.not. moments) then
            write (unit_e, '(A)') '# E-Ef (Ry)  alpha: xx xy xz yx yy yz zx zy zz (dimensionless)'
            do nv = 1, nenergy
               write (unit_e, '(F14.9,9ES16.8)') this%en%ene(nv) - this%en%fermi, total_damping(:, nv)
            end do
            close (unit_e)
         end if
         close (unit_p)
      end if

   end subroutine damping_finalize

   !---------------------------------------------------------------------------
   ! DESCRIPTION:
   !> @brief
   !> Calculation of the moment of inertia parameters in real-space
   !> based on the LMTO solution (see, e.g., Sci. Rep. 7, 931 (2017)).
   !> The derivation in real-space is new and experimental by Nov. 2023.
   !> The model is based on the so-called torque-correlation
   !> The following calculation works better with hoh.
   !> Implemented by Ivan Miranda on 22.11.2023
   !---------------------------------------------------------------------------
   function inertia_ready(this, step_size, moments, bnf) result(ready)
      class(exchange) :: this
      real(rp), intent(out) :: step_size
      logical, intent(in) :: moments, bnf
      logical :: ready
      integer :: nenergy

      ! This is the experimental torque-correlation kernel described in
      ! Sci. Rep. 7, 931 (2017).  It is deliberately reported as the raw
      ! production kernel: unlike Gilbert damping above, this routine has no
      ! independently established normalization or production relation.
      ready = .false.
      step_size = 0.0_rp
      if (this%control%nsp /= 2) then
         call g_logger%warning('calculate_moment_of_inertia: needs nsp = 2 (collinear with l.s); skipped.', __FILE__, __LINE__)
         return
      end if
      nenergy = size(this%en%ene)
      if (moments .and. bnf) then
         call g_logger%warning("calculate_moment_of_inertia: damping_model = 'bnf' needs the energy mesh "// &
                               "(exchange_integration /= 'moments'); skipped.", __FILE__, __LINE__)
         return
      end if
      if (moments) then
         call this%hamiltonian%torque_operator_collinear()
         ready = .true.
         return
      end if
      if (nenergy < 3) then
         write (*, *) 'Moment of inertia skipped: at least three energy points are required.'
         return
      end if
      step_size = this%en%ene(2) - this%en%ene(1)
      if (step_size .eq. 0.0_rp) then
         write (*, *) 'Moment of inertia skipped: zero energy step.'
         return
      end if
      call this%hamiltonian%torque_operator_collinear()
      ready = .true.
   end function inertia_ready

   !> Raw inertia kernel c of pair (i, j) read from Green-function slot `slot`: c is purely imaginary (A^dagger_ij = -A_ji,
   !> B''^dagger_ij = B''_ji, T^dagger = -T), so pair(1:9) holds Im c and pair(10:18) Re c (zero up to rounding) at energy
   !> index ief; pair_b the Bij(1, 1) trace and its second derivative, contrib(:, nv) the energy-resolved Im c.
   !> bnf: vertex (delta(E)/2) sigma of pair_vertices and PRL 108, 057204 Eq. (14) with J -> delta/2,
   !> I = (1/2 pi) int f Tr[V a V r'' + V r'' V a] dE = (1/8 pi) int f Im c dE (a = A/2i, r'' = B''/2): pair(1:9) that
   !> integral, pair(10:18) the same integral of Re c (zero up to rounding), contrib(:, nv) the integrand Im c/8 pi.
   subroutine inertia_pair(this, slot, i, j, ief, step_size, bnf, pair, pair_b, contrib)
      class(exchange) :: this
      integer, intent(in) :: slot, i, j, ief
      real(rp), intent(in) :: step_size
      logical, intent(in) :: bnf
      real(rp), intent(out) :: pair(18), pair_b(:, :), contrib(:, :)
      complex(rp), allocatable :: Aij(:, :, :), Aji(:, :, :), Bij(:, :, :), Bji(:, :, :)
      complex(rp), allocatable :: sBij(:, :, :), sBji(:, :, :)
      complex(rp), allocatable :: ti(:, :, :), tjd(:, :, :), ck(:, :)
      type(energy_nodes) :: nodes
      integer :: k, l, nv, nenergy, nb_ij

      nenergy = size(this%en%ene)
      nb_ij = size(this%green%gij, 1)
      allocate (Aij(nb_ij, nb_ij, nenergy), Aji(nb_ij, nb_ij, nenergy), Bij(nb_ij, nb_ij, nenergy), Bji(nb_ij, nb_ij, nenergy))
      allocate (sBij(nb_ij, nb_ij, nenergy), sBji(nb_ij, nb_ij, nenergy), ck(9, nenergy))

      do nv = 1, nenergy
         Aij(:, :, nv) = this%green%gij(:, :, nv, slot) - transpose(conjg(this%green%gji(:, :, nv, slot)))
         Aji(:, :, nv) = this%green%gji(:, :, nv, slot) - transpose(conjg(this%green%gij(:, :, nv, slot)))
         Bij(:, :, nv) = this%green%gij(:, :, nv, slot) + transpose(conjg(this%green%gji(:, :, nv, slot)))
         Bji(:, :, nv) = this%green%gji(:, :, nv, slot) + transpose(conjg(this%green%gij(:, :, nv, slot)))
      end do
      sBij = czero; sBji = czero
      do k = 1, nb_ij
         do l = 1, nb_ij
            sBij(k, l, 2:nenergy - 1) = cmplx(second_derivative(real(Bij(k, l, :)), step_size), &
                                              second_derivative(aimag(Bij(k, l, :)), step_size), kind=rp)
            sBji(k, l, 2:nenergy - 1) = cmplx(second_derivative(real(Bji(k, l, :)), step_size), &
                                              second_derivative(aimag(Bji(k, l, :)), step_size), kind=rp)
         end do
      end do

      pair_b(1, :) = real(Bij(1, 1, :)); pair_b(2, :) = real(sBij(1, 1, :))
      pair_b(3, :) = aimag(Bij(1, 1, :)); pair_b(4, :) = aimag(sBij(1, 1, :))
      ! ck(m, nv) = c(k, l) at energy nv, m = 3 (k - 1) + l
      do nv = 1, nenergy
         call pair_vertices(this, i, j, this%en%ene(nv), bnf, ti, tjd)
         ck(:, nv) = reshape(transpose(torque_trace(ti, Aij(:, :, nv), tjd, sBji(:, :, nv)) + &
                                       torque_trace(ti, sBij(:, :, nv), tjd, Aji(:, :, nv))), [9])
      end do
      if (bnf) then
         nodes = real_mesh_nodes(this)
         contrib = aimag(ck)/(8.0_rp*pi)
         do k = 1, 9
            call nodes%integrate(contrib(k, :), pair(k))
            call nodes%integrate(real(ck(k, :), rp)/(8.0_rp*pi), pair(9 + k))
         end do
      else
         contrib = aimag(ck)
         pair(1:9) = aimag(ck(:, ief))
         pair(10:18) = real(ck(:, ief), rp)
      end if
   end subroutine inertia_pair

   !> Raw inertia kernel of pair (i, j) at E_F from the point values of G and d2G/dE2 (moment space): pair(1:9) Im c,
   !> pair(10:18) Re c (zero up to rounding), as in inertia_pair.
   subroutine inertia_point_pair(this, i, j, gij0, gji0, gij2, gji2, pair)
      class(exchange) :: this
      integer, intent(in) :: i, j
      complex(rp), intent(in) :: gij0(:, :), gji0(:, :), gij2(:, :), gji2(:, :)
      real(rp), intent(out) :: pair(18)
      complex(rp), allocatable :: ti(:, :, :), tjd(:, :, :)
      complex(rp) :: c(3, 3), Aij(size(gij0, 1), size(gij0, 1)), Aji(size(gij0, 1), size(gij0, 1))

      call pair_vertices(this, i, j, this%en%fermi, .false., ti, tjd)
      Aij = gij0 - transpose(conjg(gji0))
      Aji = gji0 - transpose(conjg(gij0))
      c = torque_trace(ti, Aij, tjd, gji2 + transpose(conjg(gij2))) + &
          torque_trace(ti, gij2 + transpose(conjg(gji2)), tjd, Aji)
      pair(1:9) = aimag(reshape(transpose(c), [9]))
      pair(10:18) = real(reshape(transpose(c), [9]), rp)
   end subroutine inertia_point_pair

   subroutine inertia_finalize(this, pair, pair_b, total_inertia, ief, moments, bnf)
      use mpi_mod
      class(exchange) :: this
      real(rp), intent(inout) :: pair(:, :), pair_b(:, :, :), total_inertia(:, :)
      integer, intent(in) :: ief
      logical, intent(in) :: moments, bnf
      integer :: i, j, njij_glob, nv, nenergy, u_re, u_im, u_e, u_p
      real(rp) :: distance_alat

      nenergy = size(this%en%ene)
#ifdef USE_MPI
      call MPI_ALLREDUCE(MPI_IN_PLACE, total_inertia, size(total_inertia), MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
      call MPI_ALLREDUCE(MPI_IN_PLACE, pair_b, size(pair_b), MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
      call MPI_ALLREDUCE(MPI_IN_PLACE, pair, size(pair), MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
#endif

      if (rank == 0) then
         open (newunit=u_p, FILE='allinertias.out', STATUS='replace', ACTION='write')
         if (.not. moments) then
            open (newunit=u_re, FILE='example-real.out', STATUS='replace', ACTION='write')
            open (newunit=u_im, FILE='example-imag.out', STATUS='replace', ACTION='write')
            open (newunit=u_e, FILE='inertia-energy.out', STATUS='replace', ACTION='write')
            write (u_re, '(A)') '# i j E Re(Bij_11) Re(d2Bij_11/dE2)'
            write (u_im, '(A)') '# i j E Im(Bij_11) Im(d2Bij_11/dE2)'
            if (bnf) then
               write (u_e, '(A)') "# E-Ef (Ry)  damping_model = 'bnf' summed integrand Im c/8pi without f: 9 components (Ry^-2)"
            else
               write (u_e, '(A)') '# E-Ef (Ry)  total raw inertia kernel Im c: 9 components'
            end if
         end if
         if (bnf) then
            write (u_p, '(A)') "# i j  damping_model = 'bnf' inertia int f Im c/8pi dE: xx..zz (Ry^-1)"// &
               '  int f Re c/8pi dE: xx..zz (Ry^-1, zero up to rounding)  distance (alat)'
         else
            write (u_p, '(A)') '# i j  raw inertia kernel Im c: xx..zz  Re c: xx..zz (zero up to rounding)  distance (alat)'
         end if
         do njij_glob = 1, this%lattice%njij
            i = this%lattice%ijpair(njij_glob, 1)
            j = this%lattice%ijpair(njij_glob, 2)
            if (.not. moments) then
               do nv = 1, nenergy
                  write (u_re, '(2I7,3ES18.8)') i, j, this%en%ene(nv), pair_b(1, nv, njij_glob), pair_b(2, nv, njij_glob)
                  write (u_im, '(2I7,3ES18.8)') i, j, this%en%ene(nv), pair_b(3, nv, njij_glob), pair_b(4, nv, njij_glob)
               end do
            end if
            distance_alat = norm2(this%lattice%cr(:, i) - this%lattice%cr(:, j))
            write (u_p, '(2I7,18ES18.8,F12.6)') i, j, pair(:, njij_glob), distance_alat
            if (bnf) then
               write (*, '(A,I6,A,I6,A)') 'BNF inertia pair ', i, ' and ', j, ' (Ry^-1)'
            else
               write (*, '(A,I6,A,I6,A,ES14.6)') 'Raw inertia kernel pair ', i, ' and ', j, ' at Ef = ', &
                  merge(this%en%fermi, this%en%ene(ief), moments)
            end if
            write (*, '(3ES14.6)') pair(1:3, njij_glob)
            write (*, '(3ES14.6)') pair(4:6, njij_glob)
            write (*, '(3ES14.6)') pair(7:9, njij_glob)
         end do
         if (.not. moments) then
            do nv = 1, nenergy
               write (u_e, '(10ES18.8)') this%en%ene(nv) - this%en%fermi, total_inertia(:, nv)
            end do
            close (u_re); close (u_im); close (u_e)
         end if
         close (u_p)
      end if
   end subroutine inertia_finalize

   !> Index of the energy-grid point closest to the Fermi level.
   pure integer function fermi_index(ene, fermi) result(ief)
      real(rp), intent(in) :: ene(:), fermi

      ief = minloc(abs(ene - fermi), dim=1)
   end function fermi_index

   !> c(k, l) = Tr[ti(:, :, k) x tjd(:, :, l) y] for k, l = 1..3, using
   !> Tr(P Q) = sum(P * transpose(Q)) so only six matrix products are formed.
   pure function torque_trace(ti, x, tjd, y) result(c)
      complex(rp), intent(in) :: ti(:, :, :), x(:, :), tjd(:, :, :), y(:, :)
      complex(rp) :: c(3, 3)
      complex(rp) :: p(size(x, 1), size(x, 2), 3), q(size(y, 1), size(y, 2), 3)
      integer :: k, l

      do k = 1, 3
         p(:, :, k) = matmul(ti(:, :, k), x)
         q(:, :, k) = transpose(matmul(tjd(:, :, k), y))
      end do
      do l = 1, 3
         do k = 1, 3
            c(k, l) = sum(p(:, :, k)*q(:, :, l))
         end do
      end do
   end function torque_trace

end submodule exchange_dynamics
