! Exercise the scalar pencil and the supplied-matrix CPU backend without SCF.
! Binary stream arrays are native double precision, Fortran order.
program frozen_ccor
   use precision_mod, only: rp
   use logger_mod, only: g_logger
   use math_mod, only: ang2au
   use basis_mod, only: basis_init, norb
   use charge_mod, only: charge
   use lattice_mod, only: lattice
   use hamiltonian_mod, only: hamiltonian
   use reciprocal_mod, only: reciprocal, lapack_reciprocal_backend, reciprocal_assembler, &
                             reciprocal_execution_request, reciprocal_execution_result
   implicit none
   type(lattice), target :: lat
   type(charge), target :: q
   type(hamiltonian) :: ham
   character(16) :: task
   integer :: src, dst, n, m
   real(rp) :: w0

   call g_logger%init()
   q%lattice => lat
   ham%charge => q
   open(newunit=src,file='input.bin',access='stream',form='unformatted',status='old')
   open(newunit=dst,file='output.bin',access='stream',form='unformatted',status='replace')
   read(*,*) task, n, m, w0
   lat%wav = w0/ang2au
   select case (task)
   case ('overlap')
      call overlap()
   case ('scalar')
      call scalar()
   case ('mu')
      call chemical_potential()
   case ('solve')
      call solve()
   case default
      error stop 'Unknown frozen operation'
   end select
   close(src)
   close(dst)
contains
   subroutine overlap()
      real(rp) :: width(n), a0(n), a1(n), a2(m)
      complex(rp) :: s(n,n), sd(n,n), left(n,m), right(m,n), k2(n,n), k3(n,n)

      read(src) width, a0, a1, a2, s, sd, left, right
      call ham%build_ccor_overlap(s,sd,width,a0,a1,left,a2,right,k2,k3)
      write(dst) k2,k3
   end subroutine

   subroutine scalar()
      integer :: i, l, j
      real(rp) :: delta
      character(1024) :: path
      complex(rp) :: s(n,n), sd(n,n), hbar(n,n), a(n,n), h0(n,n), o0(n,n), k2(n,n), k3(n,n), h(n,n), o(n,n)
      complex(rp) :: polynomial(n,n)

      call basis_init(m)
      lat%nbas = n/norb
      lat%ntype = lat%nbas
      lat%num = [(i,i=1,lat%nbas)]
      lat%iz = lat%num
      allocate(lat%symbolic_atoms(lat%nbas),lat%alpha_dot(norb,lat%nbas,lat%nbas))
      lat%alpha_dot = 0.0_rp
      ham%ccor_strict = .true.
      ham%ccor_2c = .true.
      ham%ccor_vmt_mode = 'surface_scalar'
      read(src) delta, s, sd
      do i = 1, lat%nbas
         read(*,'(a)') path
         associate(atom => lat%symbolic_atoms(i))
            call atom%restore_to_default()
            associate(p => atom%potential)
               call p%build_from_file(trim(path))
               allocate(p%screening_alpha(0:m))
               read(src) p%screening_alpha, lat%alpha_dot(:,i,i)
               ! Change the energy origin before the native parameter transform.
               p%c = p%c + delta
               p%enu = p%enu + delta
               p%vrmax(1) = p%vrmax(1) + delta
               call atom%predls(w0)
            end associate
         end associate
      end do
      call ham%build_ccor_scalar(1,s,sd,hbar,a,h0,o0,k2,k3,h,o)
      ! Archived polynomial HOH control, without SOC. A-I = obar*hbar.
      polynomial = 2*hbar - matmul(hbar,a)
      do i = 1,lat%nbas
         associate(p => lat%symbolic_atoms(i)%potential)
            do l = 0,m
               do j = (i-1)*norb+l*l+1,(i-1)*norb+(l+1)**2
                  polynomial(j,j) = polynomial(j,j) + p%enu(l,1) + p%vmad
               end do
            end do
         end associate
      end do
      write(dst) ham%ccor_vmt_scalar(), hbar,a,h0,o0,k2,k3,h,o,polynomial
   end subroutine

   ! Single frozen point, target m electrons per scalar channel.
   subroutine chemical_potential()
      type(reciprocal) :: rec
      rec%nk_local = 1
      rec%k_mesh_distributed_active = .false.
      rec%k_workset%nk_global = 1
      rec%k_workset%weights = [1.0_rp]
      rec%temperature = 300.0_rp
      rec%dos_method = 'gaussian'
      allocate(rec%eigenvalues(n,1))
      read(src) rec%eigenvalues
      write(dst) rec%find_fermi_level_from_eigenvalues(real(m,rp))
   end subroutine

   subroutine solve()
      type(lapack_reciprocal_backend) :: cpu
      type(reciprocal_assembler) :: assembler
      type(reciprocal_execution_request) :: req
      type(reciprocal_execution_result) :: res

      call cpu%initialize(assembler)
      req%assemble_hamiltonian = .false.
      req%generalized = .true.
      allocate(req%input_hamiltonian(n,n,m),req%input_overlap(n,n,m))
      read(src) req%input_hamiltonian, req%input_overlap
      call cpu%execute_batch(req,res)
      write(dst) res%eigenvalues, res%eigenvectors
      call cpu%release()
   end subroutine
end program frozen_ccor
