! BdG kernel oracles O1, O1b, O2, O2x, O3, O4 and the DOS kernel (no driver run needed). Argument after the case: oracle directory.
! Each sub-case runs in its own process (subcase_runner.f90); the test fails if any sub-case fails.
program test_bdg_cases
   use subcase_runner_mod, only: subcase_case_name, run_all_subcases
   use test_bdg_mod
   implicit none

   character(len=6), parameter :: cases(17) = [character(len=6) :: 'o1', 'o1b', 'o2', 'o2x', 'o3', 'o4', 'kmat', 'dos', 'part', 'mix', 'ph', 'cheb', 'gpu', 'thermo', 'trip', 'ysr', 'scfmom']
   logical, parameter :: expect_fatal(17) = [.false., .false., .false., .false., .false., .false., .false., .false., .true., .false., .false., .false., .false., .false., .false., .false., .false.]
   character(len=1), parameter :: workdirs(17) = [character(len=1) :: '', '', '', '', '', '', '', '', '', '', '', '', '', '', '', '', '']
   character(len=64) :: which
   character(len=512) :: dir

   which = subcase_case_name()
   if (trim(which) == 'all') then
      call run_all_subcases(cases, expect_fatal, workdirs)
   else
      call get_command_argument(2, dir)
      if (len_trim(dir) == 0) error stop 'usage: UnitBdg <case> <oracle directory>'
      select case (trim(which))
      case ('o1')
         call test_bdg_o1(trim(dir))
      case ('o1b')
         call test_bdg_o1b(trim(dir))
      case ('o2')
         call test_bdg_o2(trim(dir))
      case ('o2x')
         call test_bdg_o2x(trim(dir))
      case ('o3')
         call test_bdg_o3(trim(dir))
      case ('o4')
         call test_bdg_o4(trim(dir))
      case ('kmat')
         call test_bdg_kmat()
      case ('dos')
         call test_bdg_dos(trim(dir))
      case ('part')
         call test_bdg_partner_missing()
      case ('mix')
         call test_bdg_mix(trim(dir))
      case ('ph')
         call test_bdg_ph(trim(dir))
      case ('cheb')
         call test_bdg_cheb()
      case ('gpu')
         call test_bdg_gpu(trim(dir))
      case ('thermo')
         call test_bdg_thermo(trim(dir))
      case ('trip')
         call test_bdg_trip()
      case ('ysr')
         call test_bdg_ysr()
      case ('scfmom')
         call test_bdg_scfmom()
      case default
         write (*, '(a,a)') 'unknown sub-case ', trim(which)
         error stop 2
      end select
   end if
end program test_bdg_cases
