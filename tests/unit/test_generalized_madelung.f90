! Catch wrong self and zero terms, a lost factor of two, open-axis wrapping,
! hidden dependence on the unused translations and bad skew-cell cutoffs.
! Distances in bohr. Static direct-sum oracles and convergence checks in
! tests/validation/generalized_madelung_reference.py. No native legacy data.
program test_generalized_madelung
   use precision_mod, only: rp
   use generalized_madelung_mod, only: generalized_matrix
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   implicit none
   real(rp), parameter :: pi = acos(-1.0_rp), gamma_e = 0.57721566490153286_rp
   real(rp), parameter :: eye(3,3) = reshape(real([1,0,0,0,1,0,0,0,1],rp),[3,3])
   logical, parameter :: slab(3) = [.true., .true., .false.], full(3) = .true.
   real(rp) :: worst
   integer :: checks

   checks = 0
   worst = 0
   call crystal_tests()
   call mask_tests()
   call shape_tests()
   call open_boundaries()
   call frozen_layers(2, 3.926495187600_rp, 2.89970874_rp) ! Pt
   call frozen_layers(2, 3.776749118554_rp, 2.6689922945_rp) ! Pt/Cu
   call frozen_layers(4, 3.926495187600_rp, 2.89970874_rp) ! Pt
   print *, 'PASS checks, max absolute error', checks, worst
contains
   subroutine check(label, value, expected)
      character(*), intent(in) :: label
      real(rp), intent(in) :: value, expected
      if (.not. ieee_is_finite(value) .or. abs(value-expected) > 5.e-11_rp) then
         print *, label, value, expected
         error stop 1
      end if
      checks = checks + 1
      worst = max(worst, abs(value-expected))
   end subroutine

   function kernel(x,a,p,scale) result(m)
      real(rp), intent(in) :: x(:,:), a(3,3)
      logical, intent(in) :: p(3)
      real(rp), optional, intent(in) :: scale
      real(rp) :: m(size(x,2),size(x,2))
      integer :: status
      call generalized_matrix(x,a,p,m,status,scale)
      if (status /= 0 .or. .not. all(ieee_is_finite(m))) then
         print *, 'kernel failure', p, status, a
         error stop 2
      end if
      call check('symmetry', maxval(abs(m-transpose(m))), 0.0_rp)
   end function

   subroutine crystal_tests()
      real(rp) :: x(3,2), m(2,2), a(3,3), r, w, q
      integer :: i, status, mode
      logical :: wire(3)
      x = 0
      do i = -2, 2
         r = 10.0_rp**i
         x(1,2) = r
         m = kernel(x,eye,.not.full)
         call check('finite self', m(1,1), 0.0_rp)
         call check('finite pair', m(1,2), 1/r)
         call check('charged pair energy', 2*m(1,2)*0.2_rp*0.3_rp, 0.12_rp/r)
      end do
      x = 0
      call generalized_matrix(x,eye,.not.full,m,status)
      if (status == 0) error stop 'accepted coincidence'
      x(:,2) = eye(:,1)
      call generalized_matrix(x,eye,full,m,status)
      if (status == 0) error stop 'accepted periodic alias'
      call generalized_matrix(x,0.0_rp*eye,slab,m,status)
      if (status == 0) error stop 'accepted singular plane'
      wire = [.true., .false., .false.]
      m = kernel(x,2*eye,wire)
      call check('alternating chain', m(1,2)-m(1,1), 2*log(2.0_rp))
      ! Relative to the symmetric harmonic subtraction (zero diagonal),
      ! match its far field 2*(log(2*L/rho)-gamma)/L to the chosen
      ! (-2*log(rho/L)-gamma)/L. This fixes the diagonal constant.
      call check('wire self', 2*m(1,1), gamma_e-2*log(2.0_rp))
      a = 1-eye
      m = kernel(x,a,full)
      call check('NaCl', m(1,2)-m(1,1), 1.747564594633182_rp)
      x(2,2) = 1
      m = kernel(x,2*eye,slab)
      call check('checkerboard', sqrt(2.0_rp)*(m(1,2)-m(1,1)), 1.615542626712825_rp)
      x(3,2) = 1
      m = kernel(x,2*eye,full)
      call check('CsCl', sqrt(3.0_rp)*(m(1,2)-m(1,1)), 1.762674773070988_rp)
      ! Fe-Fe and Fe-Co have identical geometry. Charges here are imposed.
      r = 2.8612_rp/0.52917721_rp
      do i = 0, 3, 3
         m = kernel(x*r/2,eye*r,full.and.(i == 3))
         call check('Fe self', r*m(1,1), merge(-2.83729747948060_rp,0.0_rp,i == 3))
         do mode = 0, 2
            w = merge(2.65736291_rp,2.6622_rp,mode == 2)
            q = mode*0.09_rp
            call check('Fe ASA', 2*q*(m(1,1)-m(1,2)+1/w), &
                       2*q*(1/w-2*merge(1.762674773070988_rp,1.0_rp,i == 3)/(sqrt(3.0_rp)*r)))
         end do
      end do
   end subroutine

   subroutine mask_tests()
      real(rp), parameter :: cube(0:3) = [-.19245008972988_rp,-.14966131134235_rp,-.10330374293905_rp,-.33922691824210_rp]
      real(rp), parameter :: skew(0:7) = [-.27328117197210_rp,-.22860204399295_rp,-.32826478083009_rp,-.23413775306675_rp, &
                                         -.22968100267199_rp,-.26701905529493_rp,-.39797948235857_rp,-.45854761187455_rp]
      real(rp), parameter :: rot(3,3) = reshape(real([1,2,2,2,1,-2,-2,2,-1],rp),[3,3])/3
      real(rp), parameter :: q(3) = [.31_rp,-.18_rp,-.13_rp], u(3) = [1,-1,0], h = 1.e-4_rp
      real(rp) :: x(3,3), a(3,3), b(3,3), m(3,3), y(3,3), t(3,3), k(6,6), v(3), vv(6), ep, em
      logical :: p(3)
      integer :: i, j
      do i = 0, 7
         p = [(btest(i,j),j=0,2)]
         x(:,1) = 0
         x(:,2) = 3
         x(:,3) = [0.5_rp,1.7_rp,-0.6_rp]
         m = kernel(x,6*eye,p)
         call check('6 bohr cube', m(1,1)-m(1,2), cube(count(p)))
         a = reshape(real([6,1,-1,2,5,1,-1,0,4],rp),[3,3])
         x(:,2) = [1.3_rp,2.1_rp,2.7_rp]
         m = kernel(x,a,p)
         call check('skew direct', m(1,1)-m(1,2), skew(i))
         t = kernel(matmul(rot,x)+2,matmul(rot,a),p,0.65_rp)
         call check('rotation shift alpha', maxval(abs(t-m)),0.0_rp)
         y = x
         b = a
         do j = 1, 3
            if (p(j)) then
               y(:,j) = y(:,j)+3*a(:,j)
            else
               b(:,j) = 0
            end if
         end do
         t = kernel(y(:,3:1:-1),b,p,1.65_rp)
         call check('permutation wrap alpha',maxval(abs(t(3:1:-1,3:1:-1)-m)),0.0_rp)
         v = 2*matmul(m,q)
         call check('gauge',maxval(abs(v-2*matmul(m+4,q))),0.0_rp)
         ep = dot_product(q+h*u,matmul(m,q+h*u))
         em = dot_product(q-h*u,matmul(m,q-h*u))
         call check('neutral derivative',(ep-em)/(2*h),dot_product(u,v))
         if (.not.any(p)) cycle
         j = findloc(p,.true.,dim=1)
         b(:,j) = 2*a(:,j)
         k = kernel(reshape([x,x+spread(a(:,j),2,3)],[3,6]),b,p)
         vv = 2*matmul(k,[q,q])
         call check('supercell',maxval(abs(vv-[v,v])),0.0_rp)
         call check('energy per motif',dot_product(vv,[q,q])/4,dot_product(v,q)/2)
      end do
      ! A unimodular shear leaves the same lattice but stresses image bounds.
      b = a
      b(:,2) = b(:,2)+7*a(:,1)
      t = kernel(x,b,full)
      call check('shear',maxval(abs(t-m)),0.0_rp)
   end subroutine

   subroutine shape_tests()
      real(rp) :: a(3,3), x(3,2), m(2,2), t(2,2)
      integer :: d
      logical :: p(3)

      x = 0
      x(1,2) = 0.5_rp
      do d = 1, 3
         p = [.true.,d >= 2,d == 3]
         a = eye
         a(2,2) = merge(80,24,d == 2)
         m = kernel(x,a,p)
         t = kernel(x,a,p,1.6_rp)
         call check('aspect ratio',maxval(abs(t-m)),0.0_rp)
         ! The chain is neutral and has no k_x=0 mode. Copies separated
         ! by 80 periods produce exponentially small corrections (exp(-160*pi)).
         if (d == 2) call check('separated wires',m(1,2)-m(1,1),4*log(2.0_rp))
         x(3,2) = 1.e-8_rp
         t = kernel(x,a,p)
         call check('near symmetry plane',maxval(abs(t-m)),0.0_rp)
         x(3,2) = 0
      end do
   end subroutine

   subroutine open_boundaries()
      real(rp) :: x(3,36), m(36,36), b(2,2), q(36), v(36), p(6,6), f(6), h(3,6), bulk
      integer :: j
      h = 0
      h(3,:) = [-1,0,1,-2000,2000,2001]
      p = kernel(h,6*eye,slab)
      f = 2*(p(:,3)-p(:,1))
      call check('dipole step',f(5)-f(4),8*pi*2/36)
      call check('external field',f(6)-f(5),0.0_rp)
      f = 2*(p(:,1)-2*p(:,2)+p(:,3))
      call check('zero dipole',f(5)-f(4),0.0_rp)
      p = kernel(h,6*eye,[.true.,.false.,.false.])
      call check('wire far potential',6*p(2,5),-gamma_e-2*log(2000.0_rp/6))
      do j = 1, 36
         x(:,j) = [3*mod(j-1,2),3*mod(j-1,2),3*((j-1)/2)]
         q(j) = (-1)**(j-1)
      end do
      m = kernel(x,6*eye,slab)
      v = 2*matmul(m,q)
      b = kernel(x(:,:2),6*eye*spread(real([2,2,1],rp)/2,1,3),full)
      bulk = 2*(b(1,1)-b(1,2))
      call check('18-layer centre',v(17),bulk)
      if (abs(v(1)-bulk) < 0.1_rp) error stop 'missing surface contrast'
      call check('equivalent surfaces',v(1),v(35))
   end subroutine

   subroutine frozen_layers(n,alat,last_radius)
      integer, intent(in) :: n
      real(rp), intent(in) :: alat, last_radius
      real(rp), parameter :: bohr = 0.52917721_rp
      real(rp), parameter :: plane(0:3) = [-5.51580754671485_rp,-6.34209888306638_rp,-12.56557400604176_rp,-18.84956510032468_rp]
      real(rp), parameter :: two(0:1) = [-3.41981901102500_rp,-1.16504306308877_rp]
      real(rp), parameter :: four(0:3) = [-1.32701712529669_rp,-.58252153154433_rp,-2.09280188572822_rp,-.58252153154433_rp]
      real(rp) :: a(3,3), x(3,n), m(n,n), ref(n,n), q(n), v(n), w(n)
      integer :: i, j, d, mode
      logical :: p(3)
      a = reshape(real([1,1,0,-1,1,0,0,0,n],rp),[3,3])/2
      do i = 1, n
         x(:,i) = real([mod(i-1,2),0,i-1],rp)/2
      end do
      do d = 2, 3
         p = slab
         p(3) = d == 3
         m = kernel(x*alat/bohr,a*alat/bohr,p)
         do i = 1, n
            do j = 1, n
               ref(i,j) = plane(abs(i-j))
               if (d == 3 .and. n == 2) ref(i,j) = two(abs(i-j))
               if (d == 3 .and. n == 4) ref(i,j) = four(abs(i-j))
            end do
         end do
         ref = ref*bohr/alat
         call check('Pt bare',maxval(abs(m-ref)),0.0_rp)
         do mode = 1, 4
            w = 2.89970874_rp
            w(n) = last_radius
            q = [(0.01_rp*(-1)**(i/2),i=1,n)]
            if (mode > 1) then
               ! Deterministic irregular neutral modes and unequal test radii.
               q = [(0.03_rp*mode*sin(real(i*mode,rp)),i=1,n)]
               q = q-sum(q)/n
               w(1) = 1.07_rp*w(1)
            end if
            v = 2*(matmul(m,q)+q/w)
            call check('Pt ASA',maxval(abs(v-2*(matmul(ref,q)+q/w))),0.0_rp)
         end do
      end do
   end subroutine
end program
