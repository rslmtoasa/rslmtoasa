! Run in a private working directory. Catches unweighted neutrality, stale
! geometry, wrong class mapping, wrong Ry/ASA units and repeated vmix.
program test_generalized_bulkpot
   use precision_mod, only: rp
   use charge_mod, only: charge
   use lattice_mod, only: lattice
   use control_mod, only: control
   implicit none
   type(charge) :: c
   type(lattice), target :: lat
   type(control), target :: ctrl
   real(rp), parameter :: w(2) = [2.4_rp, 2.8_rp], initial(2) = [0.12_rp, -0.31_rp]
   integer :: u
   character(len=20) :: mode

   call get_command_argument(1, mode)
   lat%control => ctrl
   ctrl%calctype = 'B'
   ctrl%dipole_electrostatics = mode == 'dipole'
   ctrl%multipole_route = 'q10'
   lat%nbas = 3
   lat%ntot = 3
   lat%nrec = 2
   lat%kk = 12
   lat%nbulk = 0
   lat%ndim = 12
   lat%alat = 4*0.52917721_rp
   lat%wav = 1.2_rp
   lat%a = 0
   lat%a(1, 1) = 1
   lat%a(2, 2) = 1
   lat%a(3, 3) = 1
   lat%izp = [1,2,2]
   lat%iz = lat%izp
   allocate (lat%crd(3, 3), lat%symbolic_atoms(2))
   lat%crd = 0
   lat%crd(1, :) = [0.0_rp, -0.25_rp, 0.25_rp]
   if (mode == 'inequivalent') lat%crd(1, 3) = 0.35_rp
   lat%pbc = .true.
   lat%b1 = .true.
   lat%b2 = .false.
   lat%b3 = .false.
   c%lattice => lat
   c%symbolic_atom => lat%symbolic_atoms
   call c%restore_to_default()
   if (c%madelung_backend /= 'legacy') error stop 'default changed'
   open (newunit=u, file='probe.nml', status='replace')
   if (mode == 'unknown') then
      write (u, '(a)') "&charge madelung_backend='other' /"
   else
      write (u, '(a)') "&charge madelung_backend='generalized', vmix=0.3 /"
   end if
   close (u)
   call c%build_from_file('probe.nml')
   if (c%madelung_backend /= 'generalized') error stop 'keyword lost'
   open (newunit=u,file='formatted.nml',status='replace')
   call c%print_state(unit=u)
   close (u)
   call c%print_state_full(file='full.nml')
   c%madelung_backend = 'legacy'
   c%vmix = 1
   call c%build_from_file('formatted.nml')
   if (c%madelung_backend /= 'generalized' .or. abs(c%vmix - 0.3_rp) > 1.e-14_rp) error stop 'charge roundtrip'
   c%madelung_backend = 'legacy'
   c%vmix = 1
   call c%build_from_file('full.nml')
   if (c%madelung_backend /= 'generalized' .or. abs(c%vmix - 0.3_rp) > 1.e-14_rp) error stop 'charge roundtrip'
   c%symbolic_atom%potential%ws_r = w
   c%symbolic_atom%potential%vmad = initial
   c%dq = [-0.2_rp, 0.1_rp]
   if (mode == 'charged') c%dq = [-0.1_rp, 0.1_rp] ! class sum zero, site sum +0.1
   ! For a wire of period L the harmonic differences G(L/4)-G(0)
   ! and G(L/2)-G(0) are 6 ln(2)/L and 4 ln(2)/L by separating
   ! the harmonic series into odd and even subsequences.
   call check([0.3_rp, -0.2_rp]*log(2.0_rp))
   lat%pbc = .false. ! b1 still true, master switch must win
   call check([0.2_rp, -0.15_rp])
   c%gx = 2.0_rp ! doubled physical separations
   call check([0.1_rp, -0.075_rp])
contains
   subroutine check(bare)
      real(rp), intent(in) :: bare(2)
      real(rp) :: ref(2), err
      ref = 0.7_rp*c%symbolic_atom%potential%vmad + 0.6_rp*(bare + c%dq/w)
      call c%bulkmat()
      call c%bulkpot()
      err = maxval(abs(c%symbolic_atom%potential%vmad - ref))
      print *, 'VMAD error (Ry)', err
      if (.not.(err < 5.e-11_rp)) error stop 'mixed potential mismatch'
   end subroutine
end program
