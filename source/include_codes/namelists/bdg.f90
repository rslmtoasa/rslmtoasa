real(rp), allocatable :: lambda(:, :, :)
character(len=256) :: delta_file
integer :: max_iter, n_dos, anderson_m, fs_refine
real(rp) :: delta_seed, mix, tol, tol_rel, dos_window, dos_sigma, fs_window

namelist /bdg/ lambda, delta_seed, delta_file, mix, tol, tol_rel, anderson_m, max_iter, dos_window, n_dos, dos_sigma, &
   fs_refine, fs_window
