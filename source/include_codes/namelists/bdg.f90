real(rp), allocatable :: lambda(:, :, :), k_orb_scale(:, :)
character(len=256) :: delta_file
character(len=16) :: solver, cheb_kernel
integer :: max_iter, n_dos, anderson_m, fs_refine, cheb_moments, scf_outer_iter
real(rp) :: delta_seed, mix, tol, tol_rel, dos_window, dos_sigma, fs_window, cheb_scale
real(rp) :: tc_min, tc_max, tc_tol
logical :: adjust_mu, write_triplet, find_tc

namelist /bdg/ lambda, k_orb_scale, delta_seed, delta_file, mix, tol, tol_rel, anderson_m, max_iter, dos_window, n_dos, &
   dos_sigma, fs_refine, fs_window, solver, cheb_moments, cheb_kernel, cheb_scale, adjust_mu, write_triplet, find_tc, &
   tc_min, tc_max, tc_tol, scf_outer_iter
