! Read the real namelist and build a two-centre operator on a synthetic sheet.
program test_ccor_window
   use precision_mod, only: rp
   use basis_mod, only: basis_init, norb
   use control_mod, only: control
   use lattice_mod, only: lattice
   use charge_mod, only: charge
   use hamiltonian_mod, only: hamiltonian
   use math_mod, only: ang2au, init_math_operators
   use logger_mod, only: g_logger
   implicit none
   type(control), target :: ctrl
   type(lattice), target :: lat
   type(charge), target :: q
   type(hamiltonian) :: h
   character(len=16) :: mode
   integer :: u, i
   logical :: standard
   real(rp) :: factor, expected

   call get_command_argument(1, mode)
   call g_logger%init()
   call basis_init(2)
   call init_math_operators()
   ctrl%fname = 'ccor.nml'
   ctrl%calctype = 'B'
   ctrl%nsp = 2
   ctrl%lmax = 2
   lat%control => ctrl
   q%lattice => lat
   lat%ntype = 2
   lat%nbas = 2
   lat%nrec = 2
   lat%ntot = 2
   lat%kk = 2
   lat%nmax = 0
   lat%ndisp = 0
   lat%nbulk = 0
   lat%n1 = 1
   lat%n2 = 1
   lat%n3 = 1
   lat%pbc = .true.
   lat%b1 = .true.
   lat%b2 = .true.
   lat%b3 = mode == 'bulk' .or. mode == 'periodic' .or. mode == 'open'
   if (mode == 'open') lat%pbc = .false.
   if (mode == 'wire') lat%b1 = .false.
   lat%strux_backend = 'strux_lib'
   lat%strux_want_sdot = .true.
   lat%strux_sdot_ready = mode /= 'import'
   lat%strux_solve_scale = 2.25_rp
   lat%screening = 'fitted'
   lat%wav = 1.0_rp
   lat%r2 = 25.0_rp
   lat%alat = 10.0_rp
   lat%ct = [5.0_rp, 5.0_rp]
   lat%a = 0.0_rp
   do i = 1,3
      lat%a(i,i) = 1.0_rp
   end do
   if (mode == 'alias') lat%a(1,1) = 0.7_rp
   lat%atlist = [1,2]
   lat%iz = [1,2]
   lat%num = [1,2]
   allocate(lat%nn(2,2), lat%cr(3,2), lat%symbolic_atoms(2))
   lat%cr = 0.0_rp
   lat%cr(1,2) = 0.30_rp
   lat%nn(:,1) = 2
   lat%nn(:,2) = [2,1]
   allocate(lat%sdot(norb,norb,2,2),lat%sbar(norb,norb,2,2))
   lat%sbar = 0
   lat%sdot = 0
   lat%sdot(1,1,2,:) = 1
   do i = 1,2
      associate(p => lat%symbolic_atoms(i)%potential)
         allocate(p%hubbard_u(4), p%hubbard_j(4), p%wx0(norb), p%wx1(norb))
         p%hubbard_u = 0
         p%hubbard_j = 0
         p%ws_r = ang2au
         p%vrmax = [0.5_rp,0.0_rp]
         if (mode == 'missing') p%vrmax = 0
         p%mom = [0.0_rp,0.0_rp,1.0_rp]
         p%wx0 = 0
         p%wx0(1) = 1
         p%wx1 = 0
      end associate
   end do

   open(newunit=u,file=ctrl%fname,status='replace')
   standard = any(mode == [character(len=16) :: 'standard', 'wire', 'open', 'periodic', 'off'])
   write(u,'(a,l1,a)') '&hamiltonian ccor_2c=', mode /= 'off', ', ccor_strict=.true.'
   if (.not. standard) write(u,'(a)') "ccor_sum='radial_cosine', ccor_radius=4.0"
   write(u,'(a)') '/'
   close(u)
   h = hamiltonian(q)
   if (mode == 'off') then
      if (h%ccor_2c) error stop 'Unexpected CCOR activation'
      stop
   end if
   if (mode == 'override') h%magnetic_representation = 'gbt_single_q'
   call h%build_ccor_bulk()
   ! Pure s, S=0, Sdot=1. The outer-half cosine gives exactly 1/2 at 3 A.
   factor = merge(1.0_rp,0.5_rp,standard)
   expected = -0.5_rp*ang2au**2*factor
   if (maxval(abs(h%eecc(1,1,2,:)-expected)) > 1.e-13_rp) error stop 'Pair weight, sign or units'
   if (maxval(abs(h%eecc(1,1,1,:)+ang2au**2)) > 1.e-13_rp) error stop 'Onsite term'
   h%ccor_elin = 0.5_rp
   call h%build_ccor_bulk()
   if (any(abs(h%eecc) > 0.0_rp)) error stop 'Zero surface prefactor'
   if (.not. standard .and. mode /= 'taper') error stop 'Missing rejection'
end program test_ccor_window
