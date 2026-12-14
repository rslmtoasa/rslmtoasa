program test_strux_geometry
   use strux_lib
   use strux_pair_table, only: strux_pairs
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   implicit none
   real(8) :: max_abs, max_scaled
   integer :: mode, nl

   max_abs = 0d0
   max_scaled = 0d0
   call exhaustive_keys()
   call analytic_s_blocks()
   do mode = STRUX_LMTO47_IALPHA_SIGMA, STRUX_LMTO47_IALPHA_FITD
      call screening_masks(mode)
      do nl = 1, 4
         call local_order(nl, mode, -1)
         call local_order(nl, mode, min(1, nl-1))
      end do
   end do
   print '(a,2es14.5)', 'S and Sdot maximum absolute and scaled residuals ', max_abs, max_scaled
   print '(a)', 'RESULT: PASS'
contains
   subroutine check(a, b)
      real(8), intent(in) :: a(:,:), b(:,:)
      real(8) :: err
      if (.not. all(ieee_is_finite(a)) .or. .not. all(ieee_is_finite(b))) error stop 'nonfinite block'
      err = norm2(a-b)/max(1d0, norm2(a), norm2(b))
      max_abs = max(max_abs, maxval(abs(a-b)))
      max_scaled = max(max_scaled, err)
      if (err > 1d-10) then
         print *, 'relative error, max absolute error', err, maxval(abs(a-b))
         error stop 'screened block mismatch'
      end if
   end subroutine check

   subroutine reverse_keys(iax)
      integer, intent(in) :: iax(:,:)
      integer :: i, j
      do i = 1, size(iax,2)
         j = iax(6,i)
         if (j < 1 .or. j > size(iax,2)) error stop 'reverse key outside table'
         if (iax(6,j) /= i .or. any(iax(1:2,j) /= iax(2:1:-1,i)) .or. &
             any(iax(3:5,j) /= -iax(3:5,i))) error stop 'wrong reverse key'
      end do
   end subroutine reverse_keys

   subroutine exhaustive_keys()
      ! Independent cube enumeration. In this triangular cell |n3| <= 1,
      ! then |n2| <= 16 and |n1| <= 20 even with the large basis offset.
      real(8), parameter :: cutoff = 4.21d0
      real(8) :: a(3,3), pos(3,2), v(3)
      integer :: axis(3), n(3), m, i, j, k, x, y, z, u, t, nt, ntab(3), total
      integer, allocatable :: iax(:,:)
      logical :: mask(3)

      a(:,1) = [4d0, 0d0, 0d0]
      a(:,2) = [3.9d0, 0.48d0, 0d0]
      a(:,3) = [0.38d0, 0.27d0, 3.7d0]
      pos(:,1) = 0d0
      pos(:,2) = 9*a(:,1) - 6*a(:,2) + [1.13d0, 0.26d0, -0.3d0]
      total = 0
      do i = 1, 3
         do j = 1, 3
            if (i == j) cycle
            axis = [i, j, 6-i-j]
            do m = 0, 7
               mask = btest(m, [0,1,2])
               call strux_pairs(2, 1, 1d0, a(:,axis), pos, cutoff, [1,1], [2], nt, ntab, iax, mask)
               call reverse_keys(iax)
               k = 0
               do u = 1, 2
                  k = k + 1
                  if (ntab(u) /= k-1 .or. any(iax(1:5,k) /= [u,u,0,0,0])) error stop 'onsite pair'
                  do t = 1, 2
                     do x = -20, 20
                        do y = -20, 20
                           do z = -20, 20
                              n = [x,y,z]
                              if (any((.not. mask) .and. n /= 0)) cycle
                              if (u == t .and. all(n == 0)) cycle
                              v = pos(:,t) - pos(:,u) + matmul(a(:,axis), n)
                              if (norm2(v) > cutoff) cycle
                              k = k + 1
                              if (k > nt) error stop 'short table'
                              if (any(iax(1:5,k) /= [u,t,n])) error stop 'wrong periodic image'
                           end do
                        end do
                     end do
                  end do
               end do
               if (nt /= k .or. ntab(3) /= k) error stop 'wrong pair count'
               total = total + nt
            end do
         end do
      end do
      print '(a,i0)', 'Exact skew pair keys across six permutations and eight masks ', total
   end subroutine exhaustive_keys

   subroutine analytic_s_blocks()
      ! In units of w, the s-shell sigma alpha is h/2 with derivative h^3/6.
      ! A two-site inverse has diagonal 1/alpha and off-diagonal 2/d.
      ! With a single atom and a Watson sphere, replace the second diagonal
      ! by r/2 and the coupling by one. No auxiliary pair is returned.
      real(8), parameter :: h = 0.51d0, d = 2.2d0, r = 1.27d0, w = 2.3d0
      real(8), parameter :: alpha = h/2, adot = h**3/6
      real(8) :: a(3,3), pos(3,2), hcr(1,1), b, db, f, df, s, ds
      type(strux_options) :: opt
      type(strux_result) :: out

      a = 0d0
      pos = 0d0
      pos(1,2) = d
      hcr = h*w
      opt%periodic = .false.
      opt%screening_mode = STRUX_LMTO47_IALPHA_SIGMA
      opt%want_sdot = .true.
      opt%solve_cutoff = 3*w
      call strux_compute(opt, 2, 1, 1, w, a, pos, [1,1], [0], w, [r*w], out, hcr=hcr)
      if (out%nttab /= 4) error stop 'finite pair count'
      b = 2/d
      db = -d
      f = 1 - (alpha*b)**2
      df = -2*alpha*b*(adot*b + alpha*db)
      s = -b/f
      ds = -db/f + b*df/f**2
      call check(out%s(:,:,2), reshape([s],[1,1]))
      call check(out%sdot(:,:,2), reshape([ds],[1,1]))
      call strux_compute(opt, 1, 1, 1, w, a, pos(:,1:1), [1], [0], w, [r*w], out, hcr=hcr)
      if (out%nttab /= 1 .or. abs(out%s(1,1,1)) + abs(out%sdot(1,1,1)) > 1d-12) error stop 'isolated atom'
      opt%lmaxw = 0
      call strux_compute(opt, 1, 1, 1, w, a, pos(:,1:1), [1], [0], w, [r*w], out, hcr=hcr)
      if (out%nttab /= 1) error stop 'auxiliary in physical pair table'
      s = 1/(r/2 - alpha)
      ds = -(r**3/6 - adot)*s**2
      call check(out%s(:,:,1), reshape([s],[1,1]))
      call check(out%sdot(:,:,1), reshape([ds],[1,1]))
      print '(a,2es14.5)', 'Analytic s-shell tests maximum absolute and scaled residuals ', max_abs, max_scaled
   end subroutine analytic_s_blocks

   subroutine screening_masks(mode)
      integer, intent(in) :: mode
      real(8) :: a(3,3), pos(3,2), hcr(2,1), delta(2)
      type(strux_options) :: opt
      type(strux_result) :: ref, out
      integer :: k, m, j

      a(:,1) = [3.25d0, 0d0, 0d0]
      a(:,2) = [-0.62d0, 3.48d0, 0d0]
      a(:,3) = [0.18d0, 0.25d0, 4.1d0]
      pos(:,1) = 0d0
      pos(:,2) = [1.4d0, 1.37d0, 0.41d0]
      hcr = 0.55d0
      opt%want_sdot = .true.
      opt%screening_mode = mode
      opt%solve_cutoff = 4.55d0
      opt%pair_cutoff = 2.75d0
      do m = 7, 0, -1
         ! First call omits the mask, then compares against explicit TTT.
         if (m /= 7) opt%periodic = btest(m, [0,1,2])
         call strux_compute(opt, 2, 1, 2, 1d0, a, pos, [1,1], [1], 1d0, [1d0], ref, hcr=hcr)
         call reverse_keys(ref%iax)
         opt%periodic = btest(m, [0,1,2])
         do j = 1, 3
            if (.not. opt%periodic(j)) a(:,j) = 0d0
         end do
         call strux_compute(opt, 2, 1, 2, 1d0, a, pos, [1,1], [1], 1d0, [1d0], out, hcr=hcr)
         if (out%nttab /= ref%nttab) error stop 'unused axis changed pair count'
         if (any(out%iax /= ref%iax)) error stop 'unused axis changed key'
         do k = 1, out%nttab
            call check(out%s(:,:,k), ref%s(:,:,k))
            call check(out%sdot(:,:,k), ref%sdot(:,:,k))
         end do
         a(:,1) = [3.25d0, 0d0, 0d0]
         a(:,2) = [-0.62d0, 3.48d0, 0d0]
         a(:,3) = [0.18d0, 0.25d0, 4.1d0]
         if (m /= 7) cycle
         a(:,3) = 3*a(:,3)
         call strux_compute(opt, 2, 1, 2, 1d0, a, pos, [1,1], [1], 1d0, [1d0], out, hcr=hcr)
         a(:,3) = a(:,3)/3
         delta = [maxval(abs(out%s-ref%s)), maxval(abs(out%sdot-ref%sdot))]
         if (any(delta < 1d-9)) error stop 'active vector ignored'
         print '(a,i0,a,2es14.5)', 'Mode ', mode, ' active a3 changes retained S and Sdot by ', delta
      end do
   end subroutine screening_masks

   subroutine local_order(nl, mode, lmaxw)
      ! A finite inversion-symmetric triangle along x. Probe each source
      ! separately to bypass the existing pair averaging in symstr.
      integer, intent(in) :: nl, mode, lmaxw
      integer, parameter :: p(3) = [1,3,2]
      real(8) :: a(3,3), pos(3,3), hcr(nl,1)
      type(strux_options) :: opt
      type(strux_result) :: first, second, shuffled

      a = 0d0
      pos = 0d0
      pos(:,2) = [2.1d0, 0.65d0, -0.21d0]
      pos(:,3) = [0.4d0, 1.7d0, 1.1d0]
      hcr = 0.63d0
      opt%periodic = .false.
      opt%source_atom = 1
      opt%solve_cutoff = 5d0
      opt%want_sdot = .true.
      opt%lmaxw = lmaxw
      opt%screening_mode = mode
      call strux_compute(opt, 3, 1, nl, 1d0, a, pos, [1,1,1], [nl-1], 1d0, [1.19d0], first, hcr=hcr)
      call strux_compute(opt, 3, 1, nl, 1d0, a, pos(:,p), [1,1,1], [nl-1], 1d0, [1.19d0], shuffled, hcr=hcr)
      call check(first%s(:,:,2), shuffled%s(:,:,3))
      call check(first%sdot(:,:,2), shuffled%sdot(:,:,3))
      call check(first%s(:,:,3), shuffled%s(:,:,2))
      call check(first%sdot(:,:,3), shuffled%sdot(:,:,2))
      if (lmaxw >= 0) return
      opt%source_atom = 2
      call strux_compute(opt, 3, 1, nl, 1d0, a, pos, [1,1,1], [nl-1], 1d0, [1.19d0], second, hcr=hcr)
      call check(first%s(:,:,2), transpose(second%s(:,:,first%iax(6,2))))
      call check(first%sdot(:,:,2), transpose(second%sdot(:,:,first%iax(6,2))))
   end subroutine local_order
end program test_strux_geometry
