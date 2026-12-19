!> Symmetric subspace of the group-reduced class operator (asr_augcls) and the chains on it.
!> A reduced vector is valid only if psi(r) = chi(g) D(g)^T psi(r) for every g in the stabiliser of the node r.  The operator maps
!> this subspace V into itself and is symmetric on it; on the rest of the coordinate space it is another, non-symmetric matrix.
!> Rounding takes a Lanczos vector out of V, and the recurrence amplifies that part (ordered B2 cell: 1e-16 at 12 steps, 1e-11 at
!> 24, 1e-5 at 36, percent at 48).  The chains therefore project every new vector (augcls_project_c, blk_project).
!> Ordered B2 on a bcc supercell (reduced by the site group, 216 coordinates) against a dense solve on the unreduced operator
!> (1152 coordinates, exactly symmetric):
!>  (P) the projector is idempotent and symmetric, the start vectors lie in V, and the operator keeps V;
!>  (C) long chains of edc and ed3 equal the dense solve; without the projection ed3 stalls four or more orders above it;
!>  (B) block chains equal single-energy chains at the same length (the 1e-4 difference of B2 ed3 runs with energy_block);
!>  (X) the exact reference of ed3_blocks (ed_tail = 'exact', a GMRES solve on the reduced operator) equals the dense solve;
!>  (M) q0, q1, q2 do not depend on the metric of the chains (ed3_metric central, sublattice, gamma);
!>  (D) the chain dump leaves the returned blocks unchanged; O' = dK'/dE is positive definite;
!>  (W) the window stopping rule (ed3_chain_tol): node shares within the tolerance of the dense solve, chains stop early, off = same bits;
!>  (S) with SRO the first-shell class repeats the species of its sublattice: the metric scale stays that of the sublattice.
program test_augcls_project
  use asr_kinds, only: dp
  use asr_augspace, only: graph_t
  use asr_augcls
  use asr_augblk
  use asr_edc
  use asr_ed3
  use asr_augorb, only: orb_alloy_t
  use asr_endep, only: ed_depth_tol, ed_tail, ed_project
  use asr_lmto_alloy, only: build_lmto_alloy
  use asr_symmetry
  use asr_lmto_ham, only: potpar_t
  use asr_testing
  use asr_lapack, only: zgesv, zheev
  use asr_chain, only: ed_nchain, ed_nlev
  implicit none
  integer, parameter :: lsup = 4, nlev = 144, iv = 5
  type(potpar_t) :: pp(2)
  real(dp) :: alpha(0:2), d1(9, 9, 1), u1, e_on(2), e_off(2), eb(2), oc, e_ex, q1ex
  type(graph_t) :: g
  type(orb_alloy_t) :: m0
  type(class_alloy_t) :: mdl
  type(augcls_op) :: op, opu
  type(edn_t) :: en
  type(edn_work_t) :: wn
  type(ed3_t) :: e3
  type(ed3_work_t) :: w3, w3u
  type(blk_work_t) :: bw
  integer, allocatable :: coord(:, :), cls(:), perm(:, :), mats(:, :, :), perm1(:, :), ipiv(:)
  real(dp), allocatable :: d(:, :, :), xr(:), yr(:), ur(:), hr(:)
  logical, allocatable :: fl(:)
  complex(dp), allocatable :: km(:, :), ev(:), col(:), rhs(:, :), x(:), y(:), px(:), py(:), ep(:, :)
  complex(dp) :: z, zs(2), gex, q0ex, q2ex, g1, gb(2), bk(0:3), bkb(0:3, 2), et(9, 2), uu(9, 2), qt(9, 2)
  integer :: l, i, nd, ndu, info, iz

  print '(a)', 'test_augcls_project'
  do l = 0, 2
    pp(1)%enu(l) = 0.1_dp * l; pp(1)%c(l) = 0.3_dp - 0.15_dp * l; pp(1)%sqrdel(l) = 0.30_dp - 0.07_dp * l
    pp(1)%p(l) = 0.9_dp - 0.1_dp * l; pp(1)%gamma(l) = 0.25_dp - 0.1_dp * l
    pp(2)%enu(l) = 0.05_dp * l; pp(2)%c(l) = 0.45_dp - 0.1_dp * l; pp(2)%sqrdel(l) = 0.27_dp - 0.06_dp * l
    pp(2)%p(l) = 0.8_dp - 0.1_dp * l; pp(2)%gamma(l) = 0.2_dp - 0.08_dp * l
  end do
  pp(1)%alpha_rep = pp(1)%gamma; pp(2)%alpha_rep = pp(2)%gamma
  alpha = [0.3485_dp, 0.05303_dp, 0.010714_dp]
  call build_lmto_alloy('bcc', lsup, 1.2_dp, 0.7_dp, pp(1), pp(2), 0.5_dp, g, coord, m0, alpha_in=alpha)
  mdl%nl = 9; mdl%nsp = 2; mdl%ncls = 2
  allocate (mdl%nsc(2), mdl%spc(1, 2), mdl%conc(1, 2))
  mdl%nsc = 1; mdl%spc(1, 1) = 1; mdl%spc(1, 2) = 2; mdl%conc = 1.0_dp
  call augcls_set_blocks(mdl, m0%block, m0%block0)
  allocate (fl(g%n), cls(g%n)); fl = .false.
  do i = 1, g%n; cls(i) = 1 + modulo(coord(1, i), 2); end do
  call class_ops(coord, 2 * lsup, cls, perm, mats)
  call orbital_rep(mats, d)
  allocate (perm1(g%n, 1)); perm1(:, 1) = [(i, i=1, g%n)]
  d1 = 0.0_dp; do l = 1, 9; d1(l, l, 1) = 1.0_dp; end do
  allocate (mdl%c(9, 2), mdl%d(9, 2), mdl%o(9, 2), mdl%e(9, 2))
  call ed3_setup(mdl, pp, alpha, 1, e3)
  call build_augcls_operator(g, mdl, cls, perm, d, 1, 6, op, maxrank=1, flippable=fl)
  call build_augcls_operator(g, mdl, cls, perm1, d1, 1, 6, opu, maxrank=1, flippable=fl)
  call augcls_set_start(op, iv, d); call augcls_set_start(opu, iv, d1)
  nd = op%dim(); ndu = opu%dim()
  print '(a,i0,a,i0,a,i0,a,i0)', '  B2: sites ', g%n, ', reduced nodes ', op%nn, ' (', count(op%stab_ptr(2:) - op%stab_ptr(:op%nn) > 1), &
    ' with a stabiliser), group order ', size(perm, 2)
  call check(all(opu%stab_ptr(2:) - opu%stab_ptr(:opu%nn) == 1), 'unreduced operator: every stabiliser is the identity')
  call ed3_work_init(w3, nd); call ed3_work_init(w3u, ndu); call edn_work_init(wn, nd); call blk_work_init(bw, 2, nd)
  ed_depth_tol = 0.0_dp; ed_tail = 'none'; ed_project = .true.

  ! ---- (P) projector
  call augcls_set_params(op, mdl); call augcls_freeze_site(op, 1, 1)
  call augcls_set_params(opu, mdl); call augcls_freeze_site(opu, 1, 1)
  allocate (x(nd), y(nd), xr(nd), yr(nd))
  call lcg(xr); call lcg(yr); x = cmplx(xr, 0.0_dp, dp); call lcg(xr); x = x + cmplx(0.0_dp, xr, dp)
  y = cmplx(yr, 0.0_dp, dp); call lcg(yr); y = y + cmplx(0.0_dp, yr, dp)
  px = x; call augcls_project_c(op, px); py = y; call augcls_project_c(op, py)
  call check(augcls_leak_c(op, x) > 0.1_dp, 'a generic vector is not in the symmetric subspace')
  call check_close(augcls_leak_c(op, px), 0.0_dp, 1.0e-14_dp, 'P is idempotent')
  call check_close(abs(sum(y * px) - sum(py * x)) / abs(sum(py * x)), 0.0_dp, 1.0e-13_dp, 'P is symmetric in the bilinear form')
  z = cmplx(0.15_dp, 0.03_dp, dp)
  call ed3_coefs(e3, z, et, uu, qt)
  call ed3_kmul(op, w3, et, uu, qt, px, y)
  call check_close(augcls_leak_c(op, y), 0.0_dp, 1.0e-13_dp, 'K'' keeps the symmetric subspace')
  call ed3_kmul(op, w3, et, uu, qt, py, x)
  call check_close(abs(sum(py * y) - sum(px * x)) / abs(sum(px * x)), 0.0_dp, 1.0e-12_dp, 'K'' is symmetric on the symmetric subspace')
  call ed3_kmul(op, w3, et, uu, qt, cmplx(xr, yr, dp), y); call ed3_kmul(op, w3, et, uu, qt, cmplx(yr, xr, dp), x)
  u1 = abs(sum(cmplx(yr, xr, dp) * y) - sum(cmplx(xr, yr, dp) * x)) / abs(sum(cmplx(xr, yr, dp) * x))
  print '(a,es9.2)', '  K'' outside the subspace: relative asymmetry of a generic matrix element ', u1
  call check(u1 > 1.0e-3_dp, 'K'' is not symmetric outside the symmetric subspace')
  call ed3_start(op, w3, e3, iv); call ed3_start(opu, w3u, e3, iv)
  call check_close(max(augcls_leak_c(op, w3%av), augcls_leak_c(op, w3%vv)), 0.0_dp, 1.0e-14_dp, 'ed3 start vectors lie in the symmetric subspace')

  ! ---- (C) chains against the dense solve on the unreduced operator, (B) block against single
  allocate (km(ndu, ndu), ev(ndu), col(ndu), rhs(ndu, 2), ipiv(ndu), ep(9, 2), ur(ndu), hr(ndu))
  e_on = 0.0_dp; e_off = 0.0_dp; eb = 0.0_dp; e_ex = 0.0_dp; call ex_reset()
  do iz = 1, 2
    z = cmplx(0.15_dp, merge(0.03_dp, 0.003_dp, iz == 1), dp); zs = [z, z + (0.01_dp, 0.0_dp)]
    ! edc: z - H(z)
    call edc_setup(mdl, pp, alpha, 1, en)
    call augcls_set_params(op, mdl); call augcls_freeze_site(op, 1, 1)
    call augcls_set_params(opu, mdl); call augcls_freeze_site(opu, 1, 1)
    do l = 1, 9; do i = 1, 2; ep(l, i) = z - en%dc(l) * (z - en%enu(l, i)) / en%del(l, i); end do; end do
    do i = 1, ndu
      ev = (0.0_dp, 0.0_dp); ev(i) = (1.0_dp, 0.0_dp)
      ur = 0.0_dp; ur(i) = 1.0_dp
      call opu%apply(ur, hr)
      call augcls_rand_c(opu, ep, ev, col)
      km(:, i) = -cmplx(hr, 0.0_dp, dp) - col; km(i, i) = km(i, i) + z
    end do
    rhs = (0.0_dp, 0.0_dp); rhs(iv, 1) = (1.0_dp, 0.0_dp)
    call zgesv(ndu, 1, km, ndu, ipiv, rhs, ndu, info); gex = rhs(iv, 1)
    ed_project = .true.;  call edc_green(op, wn, en, z, iv, nlev, g1);  e_on(1) = max(e_on(1), abs(g1 - gex) / abs(gex))
    call edc_green_blk(op, bw, en, zs, iv, nlev, gb);                    eb(1) = max(eb(1), abs(gb(1) - g1) / abs(g1))
    ed_project = .false.; call edc_green(op, wn, en, z, iv, nlev, g1);  e_off(1) = max(e_off(1), abs(g1 - gex) / abs(gex))
    ! ed3: K'(z)
    call ed3_setup(mdl, pp, alpha, 1, e3)
    call augcls_set_params(op, mdl); call augcls_freeze_site(op, 1, 1)
    call augcls_set_params(opu, mdl); call augcls_freeze_site(opu, 1, 1)
    call ed3_start(opu, w3u, e3, iv)
    call ed3_coefs(e3, z, et, uu, qt)
    do i = 1, ndu
      ev = (0.0_dp, 0.0_dp); ev(i) = (1.0_dp, 0.0_dp)
      call ed3_kmul(opu, w3u, et, uu, qt, ev, col); km(:, i) = col
    end do
    if (iz == 1) call check_close(maxval(abs(km - transpose(km))) / maxval(abs(km)), 0.0_dp, 1.0e-14_dp, 'unreduced K'' is complex symmetric')
    rhs(:, 1) = w3u%av; rhs(:, 2) = w3u%vv
    call zgesv(ndu, 2, km, ndu, ipiv, rhs, ndu, info)
    q0ex = sum(w3u%av * rhs(:, 1)); q2ex = sum(w3u%vv * rhs(:, 2)); oc = e3%o(iv, 1)
    q1ex = abs(sum(w3u%vv * rhs(:, 1)))
    ed_tail = 'exact'; call ed3_start(op, w3, e3, iv); call ed3_blocks(op, w3, e3, z, iv, nlev, bk); ed_tail = 'none'
    e_ex = max(e_ex, abs(bk(0) + 2.0_dp * oc * bk(1) + oc**2 * bk(2) - q0ex) / abs(q0ex), abs(bk(2) - q2ex) / abs(q2ex), &
               abs(abs(bk(1) + oc * bk(2)) - q1ex) / q1ex, abs(bk(3)) / sqrt(abs(q0ex * q2ex)))
    ed_project = .true.; call ed3_start(op, w3, e3, iv); call ed3_blocks(op, w3, e3, z, iv, nlev, bk)
    e_on(2) = max(e_on(2), abs(bk(0) + 2.0_dp * oc * bk(1) + oc**2 * bk(2) - q0ex) / abs(q0ex), abs(bk(2) - q2ex) / abs(q2ex))
    call ed3_blocks_blk(op, w3, bw, e3, zs, iv, nlev, bkb)
    eb(2) = max(eb(2), maxval(abs(bkb(0:2, 1) - bk(0:2))) / maxval(abs(bk(0:2))))
    ed_project = .false.; call ed3_start(op, w3, e3, iv); call ed3_blocks(op, w3, e3, z, iv, nlev, bk)
    e_off(2) = max(e_off(2), abs(bk(0) + 2.0_dp * oc * bk(1) + oc**2 * bk(2) - q0ex) / abs(q0ex), abs(bk(2) - q2ex) / abs(q2ex))
    ed_project = .true.
  end do
  print '(a,i0,a,2es10.2,a,2es10.2)', '  ', nlev, ' steps, relative error against the dense solve (edc, ed3): projected ', e_on, ', not projected ', e_off
  print '(a,2es10.2)', '  block against single energy (edc, ed3): ', eb
  call check_close(e_on(1), 0.0_dp, 1.0e-11_dp, 'edc chain on the reduced operator == dense solve on the unreduced operator')
  call check_close(e_on(2), 0.0_dp, 1.0e-11_dp, 'ed3 chains (q0, q2) on the reduced operator == dense solve on the unreduced operator')
  call check(e_off(2) > 1.0e4_dp * e_on(2), 'without the projection the ed3 chain stalls far above the projected one')
  print '(a,es10.2,a,i0,a,i0,a,es9.2)', '  exact reference against the dense solve: ', e_ex, ' (', ex_nsolve, ' solves, ', ex_nmv, &
    ' products, largest residual ', ex_resmax
  call check_close(e_ex, 0.0_dp, 1.0e-8_dp, 'exact reference (GMRES on the reduced operator) == dense solve: q0, q1, q2, symmetry')
  call check(ex_nfail == 0, 'every exact solve reached its tolerance')
  call check_close(eb(1), 0.0_dp, 1.0e-11_dp, 'edc_green_blk == edc_green at 144 steps (ordered cell)')
  call check_close(eb(2), 0.0_dp, 1.0e-11_dp, 'ed3_blocks_blk == ed3_blocks at 144 steps (ordered cell)')
  ! ---- (X2) near the real axis (Im z = pi kT at kT = 1 mRy) with a tolerance that only a complete Krylov space reaches: the
  ! solve must end at the breakdown with the exact answer, never with a zero vector normalised into NaN.
  block
    integer :: ie, nnan
    real(dp) :: er, dmax
    complex(dp) :: bk1(0:3)
    call ed3_setup(mdl, pp, alpha, 1, e3); call augcls_set_params(op, mdl); call augcls_freeze_site(op, 1, 1)
    call ex_reset(); nnan = 0; dmax = 0.0_dp
    do ie = 0, 40
      er = -0.6_dp + 0.04_dp * ie
      ed_tail = 'exact'; ex_tol = 1.0e-10_dp
      call ed3_start(op, w3, e3, iv); call ed3_blocks(op, w3, e3, cmplx(er, 0.00314_dp, dp), iv, nlev, bk1)
      ex_tol = 1.0e-15_dp
      call ed3_blocks(op, w3, e3, cmplx(er, 0.00314_dp, dp), iv, nlev, bk)
      if (any(bk /= bk) .or. any(bk1 /= bk1)) nnan = nnan + 1
      dmax = max(dmax, maxval(abs(bk(0:2) - bk1(0:2))) / maxval(abs(bk1(0:2))))
    end do
    ex_tol = 1.0e-10_dp; ed_tail = 'none'
    print '(a,i0,a,i0,a,es9.2)', '  near-axis scan: ', ex_nsolve, ' solves, ', ex_nmv, ' products; tolerance 1e-10 against 1e-15: ', dmax
    call check(nnan == 0, 'near-axis exact solves at an unreachable tolerance end without NaN (breakdown handled)')
    call check_close(dmax, 0.0_dp, 1.0e-8_dp, 'near-axis exact solves: tolerance 1e-10 == the complete Krylov space')
  end block
  ! ---- (M) the metric of the chains (ed3_metric) changes K' by a diagonal congruence and the start vectors with it, so q0, q1, q2
  ! do not change.  'sublattice' gives T = 1 in this ordered cell (the plain alpha pencil); 'gamma' gives T = d^gamma / d^alpha,
  ! with T /= 1 on the start site.  Dense solves on the unreduced operator, then 144-step chains on the reduced one.
  block
    character(len=16), parameter :: mets(3) = [character(len=16) :: 'central', 'sublattice', 'gamma']
    complex(dp) :: qref(3), q(3), bkm(0:3)
    real(dp) :: dq(3), dch(3), tt
    integer :: im
    z = cmplx(0.15_dp, 0.01_dp, dp)
    dq = 0.0_dp; dch = 0.0_dp
    do im = 1, 3
      ed3_metric = mets(im)
      call ed3_setup(mdl, pp, alpha, 1, e3)
      call augcls_set_params(op, mdl); call augcls_freeze_site(op, 1, 1)
      call augcls_set_params(opu, mdl); call augcls_freeze_site(opu, 1, 1)
      call ed3_start(opu, w3u, e3, iv)
      call ed3_coefs(e3, z, et, uu, qt)
      do i = 1, ndu
        ev = (0.0_dp, 0.0_dp); ev(i) = (1.0_dp, 0.0_dp)
        call ed3_kmul(opu, w3u, et, uu, qt, ev, col); km(:, i) = col
      end do
      rhs(:, 1) = w3u%av; rhs(:, 2) = w3u%vv
      call zgesv(ndu, 2, km, ndu, ipiv, rhs, ndu, info)
      q = [sum(w3u%av * rhs(:, 1)), sum(w3u%vv * rhs(:, 1)), sum(w3u%vv * rhs(:, 2))]
      if (im == 1) qref = q
      dq(im) = maxval(abs(q - qref)) / maxval(abs(qref))
      call ed3_start(op, w3, e3, iv); call ed3_blocks(op, w3, e3, z, iv, nlev, bkm)
      oc = e3%o(iv, 1)
      dch(im) = maxval(abs([bkm(0) + 2.0_dp * oc * bkm(1) + oc**2 * bkm(2), bkm(1) + oc * bkm(2), bkm(2)] - qref)) / &
                maxval(abs(qref))
      tt = sqrt(ed3_scale(e3, iv, 1) / e3%del(iv, 1))
      print '(a,a10,a,f8.5,a,es9.2,a,es9.2)', '  metric ', trim(mets(im)), ': T on the start site ', tt, &
        ';  q against central (dense) ', dq(im), ';  144-step chain against central (dense) ', dch(im)
      if (im == 3) call check(abs(tt - 1.0_dp) > 1.0e-2_dp, 'metric gamma: T /= 1 on the start site (the start vectors are scaled)')
    end do
    ed3_metric = 'central'
    call check_close(maxval(dq), 0.0_dp, 1.0e-11_dp, 'q0, q1, q2 do not depend on the metric (dense solve)')
    call check_close(maxval(dch), 0.0_dp, 1.0e-10_dp, 'chains in every metric reach the same q0, q1, q2')
  end block
  ! ---- (D) chain dump (diagnostic): the returned blocks do not change, the chains are written to the dump depth, and the
  ! extreme Ritz values of O' = dK'/dE lie inside the spectrum of the dense O' (positive semidefinite).
  block
    complex(dp) :: bk0(0:3), bkd(0:3), e1(9, 2), u1(9, 2), q1(9, 2), e0(9, 2), u0(9, 2), q0(9, 2)
    complex(dp), allocatable :: om(:, :), wz(:)
    real(dp), allocatable :: ow(:), rw(:)
    real(dp) :: lmin, lmax
    character(len=300) :: line
    integer :: u, nhead, nopr, nlines, ios, lw
    z = cmplx(0.15_dp, 0.01_dp, dp)
    call ed3_setup(mdl, pp, alpha, 1, e3)
    call augcls_set_params(op, mdl); call augcls_freeze_site(op, 1, 1)
    call augcls_set_params(opu, mdl); call augcls_freeze_site(opu, 1, 1)
    call ed3_start(op, w3, e3, iv); call ed3_blocks(op, w3, e3, z, iv, nlev, bk0)
    open (newunit=u, status='scratch', action='readwrite')
    call ed3_dump_begin(u, 0.05_dp, 200); cd_tag = [1, 1, 3]
    call ed3_blocks(op, w3, e3, z, iv, nlev, bkd)
    call ed3_dump_end()
    call check_close(maxval(abs(bkd - bk0)), 0.0_dp, 0.0_dp, 'chain dump: the returned blocks are the same bits')
    rewind (u); nhead = 0; nopr = 0; nlines = 0; lmin = -1.0_dp; lmax = -1.0_dp
    do
      read (u, '(a)', iostat=ios) line
      if (ios /= 0) exit
      if (line(1:8) == '# oprime') then
        nopr = nopr + 1; read (line(9:), *) i, i, i, i, lmin, lmax
      else if (line(1:7) == '# chain') then
        nhead = nhead + 1
      else
        nlines = nlines + 1
      end if
    end do
    close (u)
    call check(nopr == 1 .and. nhead == 2 .and. nlines == 2 * 201, 'chain dump: one O'' line, two chains of 200 steps + 1 norm')
    ! dense O' on the unreduced operator
    call ed3_start(opu, w3u, e3, iv)
    call ed3_coefs(e3, (1.0_dp, 0.0_dp), e1, u1, q1); call ed3_coefs(e3, (0.0_dp, 0.0_dp), e0, u0, q0)
    allocate (om(ndu, ndu), ow(ndu), rw(3 * ndu), wz(1))
    do i = 1, ndu
      ev = (0.0_dp, 0.0_dp); ev(i) = (1.0_dp, 0.0_dp)
      call ed3_kmul(opu, w3u, e1, u1, q1, ev, col); om(:, i) = col
      call ed3_kmul(opu, w3u, e0, u0, q0, ev, col); om(:, i) = om(:, i) - col
    end do
    call check_close(maxval(abs(om - transpose(om))) / maxval(abs(om)), 0.0_dp, 1.0e-14_dp, 'O'' = K''(1) - K''(0) is symmetric')
    call zheev('N', 'U', ndu, om, ndu, ow, wz, -1, rw, info); lw = int(real(wz(1), dp)); deallocate (wz); allocate (wz(lw))
    call zheev('N', 'U', ndu, om, ndu, ow, wz, lw, rw, info)
    print '(a,2es11.3,a,2es11.3)', '  O'' extremes: dense ', ow(1), ow(ndu), ';  dump (Lanczos from |a>) ', lmin, lmax
    call check(ow(1) > 0.0_dp, 'O'' is positive definite (dense)')
    call check(lmin >= ow(1) * (1.0_dp - 1.0e-8_dp) .and. lmax <= ow(ndu) * (1.0_dp + 1.0e-8_dp), &
               'dumped O'' extremes lie inside the dense spectrum')
  end block
  ! ---- (W) window stopping rule.  Near the real axis (Im z = 0.003) the shares of the node in the energy and the charge,
  ! sw1 [q1 + d (q0 + p q2)] and sw1 (q0 + p q2), against the dense solve; the chains must stop before the cap; the rule off
  ! (chain_tol = 0) with weights given must return the same bits as without them; block chains follow the same rule.
  block
    complex(dp) :: sw(4), bk0(0:3), bkw(0:3), bkx(0:3, 2), swb(4, 2), qd(3), zw(2)
    real(dp) :: tol, ee, eq, eeb, eqb, dmean
    integer :: k
    tol = 1.0e-6_dp
    zw = [cmplx(0.15_dp, 0.003_dp, dp), cmplx(0.16_dp, 0.003_dp, dp)]
    sw = [(0.3_dp, 0.1_dp), (0.08_dp, 0.0_dp), (0.05_dp, 0.0_dp), (1.0_dp, 0.0_dp)]
    call ed3_setup(mdl, pp, alpha, 1, e3)
    call augcls_set_params(op, mdl); call augcls_freeze_site(op, 1, 1)
    call augcls_set_params(opu, mdl); call augcls_freeze_site(opu, 1, 1)
    call ed3_start(opu, w3u, e3, iv); call ed3_start(op, w3, e3, iv)
    oc = e3%o(iv, 1)
    ee = 0.0_dp; eq = 0.0_dp; eeb = 0.0_dp; eqb = 0.0_dp
    ed3_chain_tol = 0.0_dp
    call ed3_blocks(op, w3, e3, zw(1), iv, nlev, bk0)
    call ed3_blocks(op, w3, e3, zw(1), iv, nlev, bkw, sw)
    call check_close(maxval(abs(bkw - bk0)), 0.0_dp, 0.0_dp, 'window rule off (chain_tol = 0): weights change no bit')
    ed3_chain_tol = tol; ed3_nwin = 0; ed3_ncap = 0; ed_nchain = 0; ed_nlev = 0
    do k = 1, 2
      call ed3_coefs(e3, zw(k), et, uu, qt)
      do i = 1, ndu
        ev = (0.0_dp, 0.0_dp); ev(i) = (1.0_dp, 0.0_dp)
        call ed3_kmul(opu, w3u, et, uu, qt, ev, col); km(:, i) = col
      end do
      rhs(:, 1) = w3u%av; rhs(:, 2) = w3u%vv
      call zgesv(ndu, 2, km, ndu, ipiv, rhs, ndu, info)
      qd = [sum(w3u%av * rhs(:, 1)), 0.5_dp * (sum(w3u%vv * rhs(:, 1)) + sum(w3u%av * rhs(:, 2))), sum(w3u%vv * rhs(:, 2))]
      call ed3_blocks(op, w3, e3, zw(k), iv, nlev, bkw, sw)
      call shares(bkw, qd, ee, eq)
      swb(:, k) = sw
    end do
    dmean = real(ed_nlev, dp) / real(ed_nchain, dp)
    print '(a,es8.1,a,2es10.2,a,f6.1,a,i0,a,i0,a,i0)', '  window rule, tol ', tol, ': |energy share error|, |charge share error| ', &
      ee, eq, ';  mean depth ', dmean, ' of ', nlev, ';  stopped ', ed3_nwin, ', at the cap ', ed3_ncap
    call check(ee <= tol .and. eq <= tol, 'window rule: the node shares of energy and charge lie within chain_tol of the dense solve')
    call check(ed3_nwin == 4 .and. dmean < real(nlev, dp), 'window rule: all four chains stop before the cap')
    ! block chains: both energies in lock step
    call ed3_blocks_blk(op, w3, bw, e3, zw, iv, nlev, bkx, swb)
    do k = 1, 2
      call ed3_coefs(e3, zw(k), et, uu, qt)
      do i = 1, ndu
        ev = (0.0_dp, 0.0_dp); ev(i) = (1.0_dp, 0.0_dp)
        call ed3_kmul(opu, w3u, et, uu, qt, ev, col); km(:, i) = col
      end do
      rhs(:, 1) = w3u%av; rhs(:, 2) = w3u%vv
      call zgesv(ndu, 2, km, ndu, ipiv, rhs, ndu, info)
      qd = [sum(w3u%av * rhs(:, 1)), 0.5_dp * (sum(w3u%vv * rhs(:, 1)) + sum(w3u%av * rhs(:, 2))), sum(w3u%vv * rhs(:, 2))]
      call shares(bkx(:, k), qd, eeb, eqb)
    end do
    print '(a,2es10.2,a,i0)', '  window rule, block chains: share errors ', eeb, eqb, ';  stopped in total ', ed3_nwin
    call check(eeb <= tol .and. eqb <= tol .and. ed3_nwin == 8, 'window rule, block chains: shares within chain_tol, every member stops')
    ! charge only (e = 0, the thermal DOS): the charge share stays within chain_tol, and no chain runs longer than with the
    ! energy share as well
    block
      real(dp) :: eqc, eqcb, dum, dq
      integer(8) :: n0, l0
      eqc = 0.0_dp; eqcb = 0.0_dp; dum = 0.0_dp
      sw(4) = (0.0_dp, 0.0_dp); swb(4, :) = (0.0_dp, 0.0_dp)
      n0 = ed_nchain; l0 = ed_nlev
      do k = 1, 2
        call ed3_coefs(e3, zw(k), et, uu, qt)
        do i = 1, ndu
          ev = (0.0_dp, 0.0_dp); ev(i) = (1.0_dp, 0.0_dp)
          call ed3_kmul(opu, w3u, et, uu, qt, ev, col); km(:, i) = col
        end do
        rhs(:, 1) = w3u%av; rhs(:, 2) = w3u%vv
        call zgesv(ndu, 2, km, ndu, ipiv, rhs, ndu, info)
        qd = [sum(w3u%av * rhs(:, 1)), 0.5_dp * (sum(w3u%vv * rhs(:, 1)) + sum(w3u%av * rhs(:, 2))), sum(w3u%vv * rhs(:, 2))]
        call ed3_blocks(op, w3, e3, zw(k), iv, nlev, bkw, sw)
        call shares(bkw, qd, dum, eqc)
        call ed3_blocks_blk(op, w3, bw, e3, zw, iv, nlev, bkx, swb)
        call shares(bkx(:, k), qd, dum, eqcb)
      end do
      dq = real(ed_nlev - l0, dp) / real(ed_nchain - n0, dp)
      print '(a,2es10.2,a,f6.1,a,f6.1)', '  window rule, charge only: charge share errors (single, block) ', eqc, eqcb, &
        ';  mean depth ', dq, ', with the energy share ', dmean
      call check(eqc <= tol .and. eqcb <= tol, 'window rule, charge only: the charge share lies within chain_tol of the dense solve')
      call check(dq <= dmean, 'window rule, charge only: no deeper than with the energy share')
    end block
    ed3_chain_tol = 0.0_dp
  end block
  ! ---- (S) metric scale with SRO: the first-shell class repeats the species of its sublattice with conditional concentrations.
  ! Every species keeps the scale of its sublattice (marginal concentrations), the same as without the shell class.
  block
    type(class_alloy_t) :: ms, m1
    type(ed3_t) :: es, e1
    character(len=16), parameter :: mets(2) = [character(len=16) :: 'sublattice', 'gamma']
    real(dp) :: dmax, dsp
    integer :: im, s
    m1%nl = 9; m1%nsp = 2; m1%ncls = 1
    allocate (m1%nsc(1), m1%spc(2, 1), m1%conc(2, 1))
    m1%nsc = 2; m1%spc(:, 1) = [1, 2]; m1%conc(:, 1) = [0.8_dp, 0.2_dp]
    ms%nl = 9; ms%nsp = 2; ms%ncls = 2
    allocate (ms%nsc(2), ms%spc(2, 2), ms%conc(2, 2))
    ms%nsc = 2; ms%spc(:, 1) = [1, 2]; ms%spc(:, 2) = [1, 2]
    ms%conc(:, 1) = [0.8_dp, 0.2_dp]; ms%conc(:, 2) = [0.56_dp, 0.44_dp]
    do im = 1, 2
      ed3_metric = mets(im)
      call ed3_setup(m1, pp, alpha, 1, e1)
      call ed3_setup(ms, pp, alpha, 1, es)
      dmax = 0.0_dp; dsp = 0.0_dp
      do s = 1, 2
        do i = 1, 9
          dmax = max(dmax, abs(ed3_scale(es, i, s) - ed3_scale(e1, i, s)))
          dsp = max(dsp, abs(ed3_scale(es, i, s) - ed3_scale(es, i, 1)))
        end do
      end do
      call check_close(dmax, 0.0_dp, 0.0_dp, 'metric '//trim(mets(im))//' with an SRO shell class: the scale of the sublattice')
      call check_close(dsp, 0.0_dp, 0.0_dp, 'metric '//trim(mets(im))//' with an SRO shell class: one scale for the species of a site')
    end do
    ed3_metric = 'central'
  end block
  call report()

contains

  !> window rule test: largest |share - dense share| / pi of the energy and charge combinations (sw of block (W))
  subroutine shares(bkc, qd, ee, eq)
    complex(dp), intent(in) :: bkc(0:3), qd(3)
    real(dp), intent(inout) :: ee, eq
    complex(dp), parameter :: s1 = (0.3_dp, 0.1_dp)
    real(dp), parameter :: dl = 0.08_dp, pg = 0.05_dp, pi = 3.14159265358979323846_dp
    complex(dp) :: q0, q1, q2
    q2 = bkc(2); q1 = bkc(1) + oc * q2; q0 = bkc(0) + 2.0_dp * oc * q1 - oc**2 * q2
    ee = max(ee, abs(s1 * ((q1 - qd(2)) + dl * ((q0 - qd(1)) + pg * (q2 - qd(3))))) / pi)
    eq = max(eq, abs(s1 * ((q0 - qd(1)) + pg * (q2 - qd(3)))) / pi)
  end subroutine shares

  !> deterministic pseudo-random numbers in (-0.5, 0.5)
  subroutine lcg(v)
    real(dp), intent(out) :: v(:)
    integer(8), save :: s = 20261110_8
    integer :: k
    do k = 1, size(v)
      s = mod(s * 6364136223846793005_8 + 1442695040888963407_8, 9223372036854775807_8)
      v(k) = real(mod(abs(s), 1000003_8), dp) / 1000003.0_dp - 0.5_dp
    end do
  end subroutine lcg
end program test_augcls_project
