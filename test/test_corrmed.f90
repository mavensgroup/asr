!> Correlated medium of rank 1 (asr_corrmed, asr_augcls with cmed) against brute force on a 16-site bcc cell.
!>  (Z) zero correlations: the operator of the correlated medium equals the one of the random medium;
!>  (E) three random sites with three species and an explicit joint probability of their 27 configurations: the reference builds
!>      the rank-1 functions, their metric and every site operator by enumeration of the configurations, and H = E_nu + h - h o h
!>      as dense matrices.  <u|(z - H)^-1|u> of the operator tables (with and without group reduction) must equal it;
!>  (K) the block kernels (asr_augblk) equal the scalar kernels on the correlated operator;
!>  (N) neighbour lists and the pair moment of a binary alloy.
program test_corrmed
  use asr_kinds, only: dp
  use asr_augspace, only: graph_t
  use asr_augcls
  use asr_augblk
  use asr_augorb, only: orb_alloy_t
  use asr_corrmed
  use asr_epi, only: epi_par_t, epi_species, epi_pair_ops
  use asr_lmto_alloy, only: build_lmto_alloy
  use asr_lmto_ham, only: potpar_t
  use asr_symmetry
  use asr_sro, only: sro_conditional
  use asr_testing
  use asr_lapack, only: zgesv
  !$ use omp_lib, only: omp_set_num_threads
  implicit none
  integer, parameter :: lsup = 2, mg = 2 * lsup
  real(dp), parameter :: xc(3) = [0.5_dp, 0.3_dp, 0.2_dp]
  type(potpar_t) :: pp(3)
  type(epi_par_t) :: par(3)
  type(graph_t) :: g
  type(orb_alloy_t) :: m0
  type(class_alloy_t) :: mdl
  type(corr_medium_t) :: cm
  type(augcls_op) :: op, opr, opz
  real(dp) :: alpha(0:2), d1(9, 9, 1), c12(2, 2), c13(2, 2)
  real(dp), allocatable :: d(:, :, :), hu(:, :), hz(:, :), hr(:, :), hd(:, :), u0(:)
  integer, allocatable :: coord(:, :), perm1(:, :), perm(:, :), mats(:, :, :), cls(:)
  logical, allocatable :: fl(:)
  complex(dp) :: z, gref, gu, gr
  integer :: i, l, rs(3), jp

  print '(a)', 'test_corrmed'
  !$ call omp_set_num_threads(2)
  do l = 0, 2
    pp(1)%enu(l) = 0.1_dp * l; pp(1)%c(l) = 0.3_dp - 0.15_dp * l; pp(1)%sqrdel(l) = 0.30_dp - 0.07_dp * l
    pp(1)%p(l) = 0.9_dp - 0.1_dp * l; pp(1)%gamma(l) = 0.25_dp - 0.1_dp * l
    pp(2)%enu(l) = 0.05_dp * l; pp(2)%c(l) = 0.45_dp - 0.1_dp * l; pp(2)%sqrdel(l) = 0.27_dp - 0.06_dp * l
    pp(2)%p(l) = 0.8_dp - 0.1_dp * l; pp(2)%gamma(l) = 0.2_dp - 0.08_dp * l
    pp(3)%enu(l) = 0.02_dp + 0.08_dp * l; pp(3)%c(l) = 0.38_dp - 0.18_dp * l; pp(3)%sqrdel(l) = 0.33_dp - 0.08_dp * l
    pp(3)%p(l) = 0.85_dp - 0.1_dp * l; pp(3)%gamma(l) = 0.22_dp - 0.09_dp * l
  end do
  do i = 1, 3; pp(i)%alpha_rep = pp(i)%gamma; end do
  alpha = [0.3485_dp, 0.05303_dp, 0.010714_dp]
  do i = 1, 3; par(i) = epi_species(pp(i), alpha); end do
  call build_lmto_alloy('bcc', lsup, 1.2_dp, 0.7_dp, pp(1), pp(2), 0.5_dp, g, coord, m0, alpha_in=alpha)
  allocate (perm1(g%n, 1)); perm1(:, 1) = [(i, i=1, g%n)]
  d1 = 0.0_dp; do l = 1, 9; d1(l, l, 1) = 1.0_dp; end do

  ! sites 1 and 2 of rs are exchanged by the mirror x <-> y, site 3 is fixed; jp is a frozen partner with a class of its own
  rs = [site_at([2, 0, 0]), site_at([0, 2, 0]), site_at([0, 0, 2])]; jp = site_at([1, 1, 1])
  allocate (cls(g%n), fl(g%n)); cls = 1; cls(rs) = 2; cls(jp) = 3; fl = .false.; fl(rs) = .true.
  mdl%nl = 9; mdl%nsp = 3; mdl%ncls = 3
  allocate (mdl%nsc(3), mdl%spc(3, 3), mdl%conc(3, 3)); mdl%spc = 0; mdl%conc = 0.0_dp
  mdl%nsc = [1, 3, 1]; mdl%spc(1, 1) = 1; mdl%spc(:, 2) = [1, 2, 3]; mdl%spc(1, 3) = 2
  mdl%conc(1, 1) = 1.0_dp; mdl%conc(:, 2) = xc; mdl%conc(1, 3) = 1.0_dp
  allocate (mdl%c(9, 3), mdl%d(9, 3), mdl%o(9, 3), mdl%e(9, 3))
  do i = 1, 3; mdl%c(:, i) = par(i)%c; mdl%d(:, i) = par(i)%d; mdl%o(:, i) = par(i)%o; mdl%e(:, i) = par(i)%e; end do
  call augcls_set_blocks(mdl, m0%block, m0%block0)
  call epi_pair_ops(coord, mg, cls, perm, mats)
  call orbital_rep(mats, d)
  call check(size(perm, 2) == 2, 'the pair group exchanges two of the three random sites')
  c12 = reshape([0.16_dp, 0.05_dp, 0.05_dp, -0.10_dp], [2, 2])
  c13 = reshape([-0.08_dp, 0.06_dp, 0.03_dp, 0.12_dp], [2, 2])

  call part_zero()
  call part_exact()
  call complex_kernels(op, 'correlated medium'); call complex_kernels(opr, 'correlated medium, group reduced, odd')
  call part_kernels()                                             ! with the odd characters set by part_exact
  call augcls_set_chi(opr, [1.0_dp, 1.0_dp])
  call part_kernels()
  call augcls_free(op); call augcls_free(opr); call augcls_free(opz)
  call part_lists()
  call report()
contains

  integer function site_at(v)
    integer, intent(in) :: v(3)
    integer :: j
    site_at = 0
    do j = 1, g%n
      if (all(modulo(coord(:, j) - v, mg) == 0)) site_at = j
    end do
    if (site_at == 0) error stop 'site_at'
  end function site_at

  !> correlated neighbours: scale s on the moments c12 (pair 1-2) and c13 (pairs 1-3 and 2-3)
  subroutine medium(s)
    real(dp), intent(in) :: s
    integer :: j, ne
    if (allocated(cm%ptr)) deallocate (cm%ptr, cm%nbr, cm%typ, cm%cab)
    allocate (cm%ptr(g%n + 1), cm%nbr(6), cm%typ(6), cm%cab(2, 2, 4))
    cm%cab(:, :, 1) = s * c12; cm%cab(:, :, 2) = s * transpose(c12)
    cm%cab(:, :, 3) = s * c13; cm%cab(:, :, 4) = s * transpose(c13)
    ne = 0
    do j = 1, g%n
      cm%ptr(j) = ne + 1
      if (j == rs(1)) then
        cm%nbr(ne + 1:ne + 2) = [rs(2), rs(3)]; cm%typ(ne + 1:ne + 2) = [1, 3]; ne = ne + 2
      else if (j == rs(2)) then
        cm%nbr(ne + 1:ne + 2) = [rs(1), rs(3)]; cm%typ(ne + 1:ne + 2) = [2, 3]; ne = ne + 2
      else if (j == rs(3)) then
        cm%nbr(ne + 1:ne + 2) = [rs(1), rs(2)]; cm%typ(ne + 1:ne + 2) = [4, 4]; ne = ne + 2
      end if
    end do
    cm%ptr(g%n + 1) = ne + 1
    cm%tol = 1.0e-14_dp
  end subroutine medium

  !> dense matrix of an operator in its normalised coordinates
  subroutine dense(o, h)
    type(augcls_op), intent(in) :: o
    real(dp), allocatable, intent(out) :: h(:, :)
    real(dp), allocatable :: x(:)
    integer :: k
    allocate (h(o%dim(), o%dim()), x(o%dim()))
    do k = 1, o%dim()
      x = 0.0_dp; x(k) = 1.0_dp
      call o%apply(x, h(:, k))
    end do
  end subroutine dense

  !> <u|(z - H)^-1|u>
  function resolvent(h, u, zz) result(gg)
    real(dp), intent(in) :: h(:, :), u(:)
    complex(dp), intent(in) :: zz
    complex(dp) :: gg
    complex(dp), allocatable :: a(:, :), b(:, :)
    integer, allocatable :: ip(:)
    integer :: n, k, info
    n = size(u)
    allocate (a(n, n), b(n, 1), ip(n))
    a = -h; b(:, 1) = u
    do k = 1, n; a(k, k) = a(k, k) + zz; end do
    call zgesv(n, 1, a, n, ip, b, n, info)
    if (info /= 0) error stop 'resolvent: zgesv'
    gg = sum(u * b(:, 1))
  end function resolvent

  subroutine part_zero()
    call medium(0.0_dp)
    call build_augcls_operator(g, mdl, cls, perm1, d1, 1, 8, opz, maxrank=1, flippable=fl)
    call build_augcls_operator(g, mdl, cls, perm1, d1, 1, 8, op, maxrank=1, flippable=fl, cmed=cm)
    call check(opz%nn == 7 * g%n .and. op%nn == opz%nn, 'the rank-1 node set is complete: 16 sites x 7 functions')
    call dense(opz, hz); call dense(op, hu)
    call check_close(maxval(abs(hu - hz)), 0.0_dp, 1.0e-13_dp, 'zero correlations: the operator of the random medium')
    call check_close(max(abs(op%corr_lmin - 1.0_dp), abs(op%corr_lmax - 1.0_dp)), 0.0_dp, 1.0e-13_dp, 'zero correlations: unit metric')
    call augcls_free(op)
    call complex_kernels(opz, 'random medium')
    call build_augcls_operator(g, mdl, cls, perm, d, 1, 8, op, maxrank=1, flippable=fl)
    call augcls_set_chi(op, [1.0_dp, -1.0_dp])
    call complex_kernels(op, 'random medium, group reduced, odd')
    call augcls_free(op)
  end subroutine part_zero

  !> the complex kernels of the chains against the real ones, with both forms of the hopping pass: the species parameters of the
  !> test; D the same for every species and e = 0 (route edc); also o = 0 (route ed3)
  subroutine complex_kernels(o, what)
    type(augcls_op), intent(inout) :: o
    character(len=*), intent(in) :: what
    type(class_alloy_t) :: mk
    real(dp), allocatable :: r(:, :), s1(:), s2(:)
    complex(dp), allocatable :: x(:), y(:)
    real(dp) :: e(2)
    integer :: n, k, ih
    logical :: grp0
    n = o%dim(); allocate (r(n, 2), s1(n), s2(n), x(n), y(n))
    call random_number(r); r = r - 0.5_dp; x = cmplx(r(:, 1), r(:, 2), dp)
    mk = mdl; e = 0.0_dp; grp0 = hop_grouped
    do k = 1, 3
      if (k >= 2) then; mk%d = spread(mdl%d(:, 1), 2, 3); mk%e = 0.0_dp; end if
      if (k == 3) mk%o = 0.0_dp
      call augcls_set_params(o, mk)
      call o%apply(r(:, 1), s1); call o%apply(r(:, 2), s2)
      do ih = 1, 2
        hop_grouped = ih == 2
        call augcls_apply_c(o, x, y); e(ih) = max(e(ih), maxval(abs(y - cmplx(s1, s2, dp))))
        if (k == 3) then; call augcls_hp_c(o, x, y); e(ih) = max(e(ih), maxval(abs(y - cmplx(s1, s2, dp)))); end if
      end do
    end do
    hop_grouped = grp0
    call augcls_set_params(o, mdl)
    call check_close(e(1), 0.0_dp, 1.0e-12_dp, what//': complex kernels, node by node == real kernel')
    call check_close(e(2), 0.0_dp, 1.0e-12_dp, what//': complex kernels, grouped bonds == real kernel')
  end subroutine complex_kernels

  ! ---------------------------------------------------------------- reference by enumeration
  !> dense H = E_nu + h - h o h on (orbital, site, function) with the functions orthonormal under the joint probability pr
  subroutine reference(h, pmin)
    real(dp), allocatable, intent(out) :: h(:, :)
    real(dp), intent(out) :: pmin
    integer, parameter :: nc = 27, nf = 7
    real(dp), allocatable :: phi(:, :), smat(:, :), hh(:, :), dm(:, :), om(:, :), em(:, :)
    real(dp) :: pr(nc), f(nc, nf), t3(2, 2, 2), s2(2, 2, 3, 3), v
    integer :: cfg(3, nc), n, a, b, c, e, q, i1, r, k, r2, n9
    call augn_basis(xc, phi)
    do c = 1, 2; do b = 1, 2; do a = 1, 2
      t3(a, b, c) = sum(xc * phi(a + 1, :) * phi(b + 1, :) * phi(c + 1, :))
    end do; end do; end do
    s2 = 0.0_dp
    s2(:, :, 1, 2) = c12; s2(:, :, 2, 1) = transpose(c12)
    s2(:, :, 1, 3) = c13; s2(:, :, 3, 1) = transpose(c13)
    s2(:, :, 2, 3) = c13; s2(:, :, 3, 2) = transpose(c13)
    do n = 1, nc
      cfg(:, n) = [mod(n - 1, 3) + 1, mod((n - 1) / 3, 3) + 1, (n - 1) / 9 + 1]
      v = 1.0_dp
      do b = 1, 2; do a = 1, 2
        v = v + s2(a, b, 1, 2) * phi(a + 1, cfg(1, n)) * phi(b + 1, cfg(2, n)) + s2(a, b, 1, 3) * phi(a + 1, cfg(1, n)) * phi(b + 1, cfg(3, n)) &
            + s2(a, b, 2, 3) * phi(a + 1, cfg(2, n)) * phi(b + 1, cfg(3, n))
      end do; end do
      do c = 1, 2; do b = 1, 2; do a = 1, 2; do e = 1, 2; do q = 1, 2                 ! tree: site 1, 2 or 3 in the middle
        v = v + phi(a + 1, cfg(1, n)) * phi(b + 1, cfg(2, n)) * phi(c + 1, cfg(3, n)) * ( &
            t3(a, e, q) * s2(e, b, 1, 2) * s2(q, c, 1, 3) + t3(b, e, q) * s2(e, a, 2, 1) * s2(q, c, 2, 3) &
            + t3(c, e, q) * s2(e, a, 3, 1) * s2(q, b, 3, 2))
      end do; end do; end do; end do; end do
      pr(n) = product(xc(cfg(:, n))) * v
    end do
    pmin = minval(pr)
    f(:, 1) = 1.0_dp                                              ! Gram-Schmidt under pr (twice)
    do r = 1, 3; do a = 1, 2; f(:, 2 * r - 2 + a + 1) = [(phi(a + 1, cfg(r, n)), n=1, nc)]; end do; end do
    do a = 1, nf
      do q = 1, 2
        do b = 1, a - 1; f(:, a) = f(:, a) - sum(pr * f(:, a) * f(:, b)) * f(:, b); end do
      end do
      f(:, a) = f(:, a) / sqrt(sum(pr * f(:, a)**2))
    end do
    n9 = 9 * g%n
    allocate (smat(n9, n9)); smat = 0.0_dp
    do r = 1, g%n
      smat(9 * r - 8:9 * r, 9 * r - 8:9 * r) = smat(9 * r - 8:9 * r, 9 * r - 8:9 * r) + m0%block0
      do k = 1, g%nbr_ptr(r + 1) - g%nbr_ptr(r)
        r2 = g%nbr(g%nbr_ptr(r) + k - 1)
        smat(9 * r - 8:9 * r, 9 * r2 - 8:9 * r2) = smat(9 * r - 8:9 * r, 9 * r2 - 8:9 * r2) + m0%block(:, :, k)
      end do
    end do
    allocate (hh(n9 * nf, n9 * nf), dm(n9 * nf, n9 * nf), om(n9 * nf, n9 * nf), em(n9 * nf, n9 * nf))
    hh = 0.0_dp
    do a = 1, nf
      i1 = n9 * (a - 1)
      hh(i1 + 1:i1 + n9, i1 + 1:i1 + n9) = smat
    end do
    call site_op(mdl%d, pr, f, cfg, dm); call site_op(mdl%o, pr, f, cfg, om); call site_op(mdl%e, pr, f, cfg, em)
    hh = matmul(dm, matmul(hh, dm))
    call site_op(mdl%c, pr, f, cfg, dm); hh = hh + dm
    h = em + hh - matmul(hh, matmul(om, hh))
  end subroutine reference

  !> o = <f | X_R | f'> on (orbital, site, function) by enumeration of the configurations cfg with probabilities pr
  subroutine site_op(x, pr, f, cfg, o)
    real(dp), intent(in) :: x(:, :), pr(:), f(:, :)
    integer, intent(in) :: cfg(:, :)
    real(dp), intent(out) :: o(:, :)
    real(dp) :: xn(size(pr))
    integer :: r, ir, l1, l2, m1, m2, n
    o = 0.0_dp
    do r = 1, g%n
      ir = findloc(rs, r, 1)
      do l1 = 1, 9
        l2 = 9 * (r - 1) + l1
        if (ir > 0) then
          xn = [(x(l1, cfg(ir, n)), n=1, size(pr))]
        else
          xn = x(l1, mdl%spc(1, cls(r)))
        end if
        do m2 = 1, size(f, 2); do m1 = 1, size(f, 2)
          o(9 * g%n * (m1 - 1) + l2, 9 * g%n * (m2 - 1) + l2) = sum(pr * f(:, m1) * xn * f(:, m2))
        end do; end do
      end do
    end do
  end subroutine site_op

  subroutine part_exact()
    real(dp) :: pmin
    real(dp), allocatable :: ur(:), uu(:)
    integer :: lo
    call medium(1.0_dp)
    call build_augcls_operator(g, mdl, cls, perm1, d1, 1, 8, op, maxrank=1, flippable=fl, cmed=cm)
    call build_augcls_operator(g, mdl, cls, perm, d, 1, 8, opr, maxrank=1, flippable=fl, cmed=cm)
    print '(a,i0,a,i0,a,2f8.4)', '  nodes: unreduced ', op%nn, ', reduced ', opr%nn, '  metric eigenvalues ', op%corr_lmin, op%corr_lmax
    call check(opr%nn < op%nn, 'the group reduces the node set')
    call check_close(abs(opr%corr_lmin - op%corr_lmin) + abs(opr%corr_lmax - op%corr_lmax), 0.0_dp, 1.0e-12_dp, 'metric: the same with the group')
    call reference(hd, pmin)
    call check(pmin > 0.0_dp, 'the joint probability of the reference is positive')
    call dense(op, hu); call dense(opr, hr)
    call check_close(maxval(abs(hu - transpose(hu))), 0.0_dp, 1.0e-12_dp, 'the operator of the correlated medium is symmetric')
    allocate (u0(size(hd, 1)), uu(size(hu, 1)), ur(size(hr, 1)))
    z = cmplx(0.12_dp, 0.05_dp, dp)
    do i = 1, 2
      lo = merge(1, 9, i == 1)                                    ! s and 3z^2-r^2: even under the mirror
      u0 = 0.0_dp; u0(lo) = 1.0_dp; uu = 0.0_dp; uu(lo) = 1.0_dp; ur = 0.0_dp; ur(lo) = 1.0_dp
      if (abs(d(lo, lo, 2) - 1.0_dp) > 1.0e-12_dp) then; lo = 7; u0 = 0.0_dp; u0(lo) = 1.0_dp; uu = u0; ur = 0.0_dp; ur(lo) = 1.0_dp; end if
      call check_close(d(lo, lo, 2), 1.0_dp, 1.0e-12_dp, 'start orbital is even under the mirror')
      gref = resolvent(hd, u0, z); gu = resolvent(hu, uu, z); gr = resolvent(hr, ur, z)
      print '(a,i0,a,2f14.9,a,2es9.1,a,es9.1)', '  orbital ', lo, '  <G> by enumeration ', gref, '  error (unreduced, reduced) ', abs(gu - gref), &
        abs(gr - gref), '  effect of the correlations ', abs(resolvent(hz, uu, z) - gref)
      call check(abs(resolvent(hz, uu, z) - gref) > 1.0e-4_dp, 'the correlations change <G>')
      call check_close(abs(gu - gref), 0.0_dp, 1.0e-10_dp, 'correlated medium == Galerkin projection by enumeration')
      call check_close(abs(gr - gref), 0.0_dp, 1.0e-10_dp, 'correlated medium, group reduced == enumeration')
    end do
    ! a start orbital that is odd under the mirror (x^2 - y^2): the reduced operator with the character -1, as in the pair chains
    lo = 0
    do i = 1, 9; if (abs(d(i, i, 2) + 1.0_dp) < 1.0e-12_dp) lo = i; end do
    call check(lo > 0, 'one real harmonic is odd under the mirror')
    u0 = 0.0_dp; u0(lo) = 1.0_dp; uu = 0.0_dp; uu(lo) = 1.0_dp; ur = 0.0_dp; ur(lo) = 1.0_dp
    gref = resolvent(hd, u0, z)
    call check(abs(resolvent(hr, ur, z) - gref) > 1.0e-6_dp, 'odd start orbital: the character matters')
    call augcls_set_chi(opr, [1.0_dp, -1.0_dp]); call dense(opr, hr)
    gr = resolvent(hr, ur, z)
    print '(a,i0,a,2f14.9,a,es9.1)', '  orbital ', lo, ' (odd)  <G> by enumeration ', gref, '  error (reduced) ', abs(gr - gref)
    call check_close(abs(resolvent(hu, uu, z) - gref), 0.0_dp, 1.0e-10_dp, 'odd start orbital: correlated medium == enumeration')
    call check_close(abs(gr - gref), 0.0_dp, 1.0e-10_dp, 'odd start orbital: group reduced == enumeration')
  end subroutine part_exact

  subroutine part_kernels()
    integer, parameter :: nb = 3
    type(blk_work_t) :: bw
    complex(dp), allocatable :: x(:, :), y(:, :), w(:), w2(:)
    real(dp), allocatable :: a(:, :), r1(:), r2(:)
    real(dp) :: pa(9, 3), pb(9, 3), e1, e2, e3
    complex(dp) :: zs(nb)
    integer :: n, j
    n = opr%dim()
    allocate (x(nb, n), y(nb, n), w(n), w2(n), a(2 * nb, n), r1(n), r2(n))
    call random_number(a); x = cmplx(a(1:nb, :), a(nb + 1:, :), dp) - (0.5_dp, 0.5_dp)
    call random_number(pa); call random_number(pb)
    zs = [(0.1_dp, 0.2_dp), (-0.3_dp, 0.4_dp), (0.5_dp, 0.01_dp)]
    call blk_work_init(bw, nb, n)
    call blk_hamx(opr, bw, pa, pb, zs, x, y)
    e1 = 0.0_dp; e2 = 0.0_dp; e3 = 0.0_dp
    do j = 1, nb
      call opr%apply(real(x(j, :), dp), r1); call opr%apply(aimag(x(j, :)), r2)
      call augcls_apply_c(opr, x(j, :), w2)
      e3 = max(e3, maxval(abs(w2 - cmplx(r1, r2, dp))))
      call augcls_rand_c(opr, zs(j) * pa + pb, x(j, :), w)
      w = w + cmplx(r1, r2, dp)
      e1 = max(e1, maxval(abs(w - y(j, :))))
    end do
    call check_close(e1, 0.0_dp, 1.0e-12_dp, 'block kernel == scalar kernels (H and the energy-dependent diagonal)')
    call check_close(e3, 0.0_dp, 1.0e-12_dp, 'complex kernel of H == the real kernel on both parts')
    call blk_rand_lin(opr, bw, pa, pb, zs, x, y)
    do j = 1, nb
      call augcls_rand_c(opr, zs(j) * pa + pb, x(j, :), w)
      call augcls_rand(opr, pa, real(x(j, :), dp), r1); call augcls_rand_c(opr, cmplx(pa, 0.0_dp, dp), cmplx(real(x(j, :), dp), 0.0_dp, dp), w2)
      e2 = max(e2, maxval(abs(w - y(j, :))), maxval(abs(w2 - r1)))
    end do
    call check_close(e2, 0.0_dp, 1.0e-12_dp, 'random operators: block, complex and real kernels agree')
  end subroutine part_kernels

  subroutine part_lists()
    real(dp), parameter :: x(2) = [0.55_dp, 0.45_dp], al = 0.12_dp
    real(dp), allocatable :: disp(:, :), phi(:, :), cond(:, :)
    real(dp) :: tab(2, 2)
    type(corr_shell_t) :: sh(2)
    type(corr_medium_t) :: cl
    character(len=:), allocatable :: msg
    integer, allocatable :: c1(:)
    integer :: ix, iy, iz, n, pass, o
    do pass = 1, 2
      n = 0
      do iz = -3, 3; do iy = -3, 3; do ix = -3, 3
        if (modulo(ix + iy + iz, 2) /= 0) cycle
        n = n + 1
        if (pass == 2) then; disp(:, n) = 0.5_dp * [ix, iy, iz]; if (all([ix, iy, iz] == 0)) o = n; end if
      end do; end do; end do
      if (pass == 1) allocate (disp(3, n))
    end do
    allocate (c1(n)); c1 = 1
    call augn_basis(x, phi)
    tab = 0.0_dp; tab(1, 2) = al; tab(2, 1) = al
    call sro_conditional(x, x, tab, .true., cond, msg)
    do ix = 1, 2
      sh(ix)%k1 = 1; sh(ix)%k2 = 1; sh(ix)%cab = corr_pair_moment(x, cond, phi, phi) / ix
    end do
    sh(1)%r = sqrt(0.5_dp); sh(2)%r = 1.0_dp
    call check_close(sh(1)%cab(1, 1), al, 1.0e-13_dp, 'binary alloy: the pair moment is the Warren-Cowley parameter')
    call corr_medium_build(disp, c1, sh, cl)
    call check(cl%ptr(o + 1) - cl%ptr(o) == 18, 'fcc, two shells: 12 + 6 correlated neighbours')
    call check_close(sum([(cl%cab(1, 1, cl%typ(ix)), ix=cl%ptr(o), cl%ptr(o + 1) - 1)]), 12 * al + 3 * al, 1.0e-12_dp, &
                     'fcc, two shells: sum of z_n alpha_n')
  end subroutine part_lists
end program test_corrmed
