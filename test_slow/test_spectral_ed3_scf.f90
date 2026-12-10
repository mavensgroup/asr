!> Bloch spectral function on route ed3 through the production routine class_scf (asr_ed3::ed3_green_proj, spectral_final,
!> ordered_bands3): ordered fcc Cu with ed_metric = "gamma", where the scaling T = (dt / D)^1/2 differs from 1 on every site.
!> The reference is built without the scaled operator: the unscaled h = c + d S d on the same node set (levels 2,
!> nearest-neighbour bonds, about 380 sites, so chains of 1000 steps exhaust it), the secular matrix K(z) = z O - H of the
!> generalised ASA problem by dense algebra, and the sphere-resolved Green function
!>   G = (1 + o h) K^-1 (1 + h o) + (p^gamma)^1/2 h K^-1 h (p^gamma)^1/2,
!> G_{0L, RL} = x_RL + o_L (h x)_RL + p^gamma_L (h y)_RL with K x = (1 + h o) e_0L, K y = h e_0L.  Its diagonal elements on the
!> targets within rmax, unfolded with the Bloch phases and the ball window, must give the A(k, E) of class_scf.  Also: no
!> reciprocity defect, A >= 0 with the ball window.  The bands of H z = E O z and their unfolding weights (ordered_bands3) must
!> give the exact A(k, E) of a periodic cell of 4 cubes (the dense G summed over every site) as weighted Lorentzians, and the
!> weights sum to 9 at every k (one site per cell).
program test_spectral_ed3_scf
  use asr_kinds, only: dp, pi
  use asr_driver, only: run_input_t, read_run_input, class_species
  use asr_class_scf, only: class_scf, class_scf_result_t
  use asr_spectral, only: spectral_unfold, spectral_window
  use asr_augspace, only: graph_t
  use asr_augcls
  use asr_ed3
  use asr_lmto_alloy, only: orb_alloy_t, build_lmto_alloy, structure_blocks
  use asr_lmto_ham, only: potpar_t
  use asr_strconst, only: standard_alpha
  use asr_lapack, only: zgesv
  use asr_crystal, only: structure_t
  use asr_crystal_symmetry, only: symop_t, space_group
  use asr_crystal_graph, only: crystal_graph_t, crystal_graph
  use asr_sublattice, only: decoration_structure
  use asr_testing
  implicit none
  type(run_input_t) :: inp
  type(class_scf_result_t) :: r
  character(len=:), allocatable :: msg
  integer :: u
  character(len=*), parameter :: f = 'build/test_spectral_ed3_scf_tmp.toml'
  character(len=1), parameter :: nl = new_line('a')
  character(len=*), parameter :: cu = '[structure]'//nl//'lattice = "fcc"'//nl//'alat = 3.61'//nl//'centering = "F"'//nl// &
    '[[species]]'//nl//'symbol = "Cu"'//nl//'z = 29'//nl//'nval = 11'//nl//'konfig = [4, 4, 3, 4]'//nl//'occupations = [1.0, 10.0]'//nl// &
    '[[sublattice]]'//nl//'name = "fcc"'//nl//'positions = [[0.0, 0.0, 0.0]]'//nl//'species = ["Cu"]'//nl// &
    '[scf]'//nl//'spin = 1'//nl//'xc = "vbh"'//nl//'mixing = 0.3'//nl//'max_iterations = 3'//nl//'tolerance = 1.0e3'//nl// &
    '[asr]'//nl//'route = "ed3"'//nl//'ed_metric = "gamma"'//nl//'levels = 2'//nl//'recursion_steps = 16'//nl// &
    'cluster_radius = 0.75'//nl//'contour_points = 16'//nl// &
    '[spectral]'//nl//'kpath = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 0.5, 0.0]]'//nl//'labels = ["G", "X", "W"]'//nl// &
    'nk = 2'//nl//'emin = -0.4'//nl//'emax = 0.4'//nl//'npoints = 9'//nl//'eta = 0.03'//nl//'rmax = 1.5'//nl//'steps = 1000'//nl
  integer, parameter :: lcell = 4, lvcell = 4
  type(potpar_t) :: pp(1)
  type(graph_t) :: g
  type(orb_alloy_t) :: m0
  type(class_alloy_t) :: mdl
  type(augcls_op) :: opu
  type(ed3_t) :: e3
  type(structure_t) :: st
  type(symop_t), allocatable :: sops(:)
  type(crystal_graph_t) :: cg
  real(dp), allocatable :: blk(:, :, :, :), blk0(:, :, :), tdisp(:, :), aref(:, :), afull(:, :), dall(:, :)
  integer, allocatable :: typ(:), coord(:, :), cls(:), perm1(:, :), tsite(:), tn(:, :), tg(:, :)
  logical, allocatable :: fl(:)
  real(dp) :: alpha(0:2), d1(9, 9, 1), err, amax, ws
  real(dp) :: tl(9), ol(9), pa(9), pg(9), enu(9)
  integer :: l, i, j, ik, nt, h(3), ne, nkp

  print '(a)', 'test_spectral_ed3_scf'
  open (newunit=u, file=f, status='replace'); write (u, '(a)') cu; close (u)
  call read_run_input(f, inp, msg)
  call check(len(msg) == 0, 'fcc Cu input with route ed3 and [spectral] accepted')
  if (len(msg) > 0) then; print '(a)', msg; call report(); stop; end if
  call class_species(inp)
  inp%ci%ndos = 0
  call class_scf(inp%ci, r, verbose=.true.)
  call check(allocated(r%spec_a), 'class_scf returns the spectral function on route ed3')
  ne = size(r%spec_e); nkp = size(r%spec_dist)
  call check(ne == 9 .and. nkp == 5, 'spectral grid: 9 energies, 5 k points')
  call check_close(r%spec_rdef, 0.0_dp, 1.0e-8_dp, 'ordered: G(0L,RL) = G(0L,-RL) (inversion)')

  ! ---- parameters of the final potential, in the alpha representation of ed3_setup
  do l = 0, 2
    pp(1)%enu(l) = r%comp(1)%pp(l, 1)%enu; pp(1)%c(l) = r%comp(1)%pp(l, 1)%c; pp(1)%sqrdel(l) = r%comp(1)%pp(l, 1)%sqrdel
    pp(1)%p(l) = r%comp(1)%pp(l, 1)%p; pp(1)%gamma(l) = r%comp(1)%pp(l, 1)%gamma
  end do
  pp(1)%alpha_rep = pp(1)%gamma
  alpha = standard_alpha()
  call decoration_structure(inp%ci%dec, st, msg)
  call space_group(st, sops)
  call crystal_graph(st, sops, inp%ci%rcl, inp%ci%nlevels, cg, msg, start=1, rmin=inp%ci%spectral%rmax)
  if (len(msg) > 0) error stop msg
  call structure_blocks(st, cg, max(inp%ci%rcl, inp%ci%rinv), alpha, blk, blk0, typ)
  mdl%nl = 9; mdl%nsp = 1; mdl%ncls = 1
  allocate (mdl%nsc(1), mdl%spc(1, 1), mdl%conc(1, 1)); mdl%nsc = 1; mdl%spc = 1; mdl%conc = 1.0_dp
  mdl%block = blk; mdl%block0 = blk0
  ed3_metric = 'gamma'
  call ed3_setup(mdl, pp, alpha, 1, e3)
  do l = 1, 9
    tl(l) = sqrt(ed3_scale(e3, l, 1) / e3%del(l, 1))
    ol(l) = e3%o(l, 1); pa(l) = e3%p(l, 1); pg(l) = pa(l) - ol(l)**2; enu(l) = e3%enu(l, 1)
  end do
  print '(a,9f8.4)', '  T = (dt / D)^1/2 per orbital (gamma metric): ', tl
  call check(maxval(abs(tl - 1.0_dp)) > 1.0e-2_dp, 'gamma metric: T differs from 1 (the test exercises the scaling)')

  ! (1) the node set of class_scf, unreduced; targets within rmax
  allocate (cls(cg%n), fl(cg%n)); cls = 1; fl = .true.; fl(1) = .false.
  allocate (perm1(cg%n, 1)); perm1(:, 1) = [(i, i=1, cg%n)]
  d1 = 0.0_dp; do l = 1, 9; d1(l, l, 1) = 1.0_dp; end do
  tsite = pack([(i, i=1, cg%n)], [(4.0_dp * sum(cg%disp(:, i)**2) <= 4.0_dp * 1.5_dp**2 + 1.0e-9_dp, i=1, cg%n)])
  nt = size(tsite); tdisp = cg%disp(:, tsite)
  call check(nt == r%spec_nt, 'reference: the same number of target sites')
  call build_augcls_operator(cg%g, mdl, cls, perm1, d1, 1, inp%ci%nlevels, opu, maxrank=inp%ci%maxrank, flippable=fl, &
                             tsite=tsite, tnode=tn, tgop=tg, stype=typ(cg%basis))
  call augcls_set_params(opu, mdl); call augcls_freeze_site(opu, 1, 1)
  print '(a,i0,a,i0)', '  reference on the cluster: unreduced nodes ', opu%nn, ', dimension ', opu%dim()
  allocate (aref(ne, nkp)); aref = 0.0_dp
  call dense_spectral(opu, [(tn(1, i), i=1, nt)], tdisp, .true., aref)
  call augcls_free(opu); deallocate (cls, fl, perm1)

  ! (2) the periodic cell of lcell cubes: the node set is the whole cell, the sum over every site is the exact A of the cell
  call build_lmto_alloy('fcc', lcell, inp%ci%rcl, 0.7_dp, pp(1), pp(1), 0.5_dp, g, coord, m0, max(inp%ci%rcl, inp%ci%rinv), alpha)
  call augcls_set_blocks(mdl, m0%block, m0%block0)
  call ed3_setup(mdl, pp, alpha, 1, e3)
  allocate (cls(g%n), fl(g%n)); cls = 1; fl = .true.; fl(1) = .false.
  allocate (perm1(g%n, 1)); perm1(:, 1) = [(i, i=1, g%n)]
  call build_augcls_operator(g, mdl, cls, perm1, d1, 1, lvcell, opu, maxrank=inp%ci%maxrank, flippable=fl)
  call augcls_set_params(opu, mdl); call augcls_freeze_site(opu, 1, 1)
  call check(opu%nn == g%n, 'periodic cell: the node set is the whole cell')
  allocate (dall(3, opu%nn), afull(ne, nkp)); afull = 0.0_dp
  do i = 1, opu%nn
    h = modulo(coord(:, opu%site(i)) + lcell, 2 * lcell) - lcell; dall(:, i) = 0.5_dp * h
  end do
  call dense_spectral(opu, [(i, i=1, opu%nn)], dall, .false., afull)

  amax = maxval(abs(aref))
  err = maxval(abs(sum(r%spec_a(:, :, :, 1), dim=3) - aref)) / amax
  print '(a,es10.2,a,f8.3)', '  max |A(class_scf) - A(dense, unscaled)| / max A = ', err, ',  max A = ', amax
  call check_close(err, 0.0_dp, 1.0e-6_dp, 'route ed3: A(k, E) of class_scf = dense unscaled G on the node set')
  call check(minval(sum(r%spec_a(:, :, :, 1), dim=3)) > -1.0e-6_dp * amax, 'route ed3, ball window: A(k, E) >= 0')
  print '(a,es10.2)', '  periodic cell, sum over every site: min A / max A = ', minval(afull) / maxval(afull)
  call check(minval(afull) > 0.0_dp, 'periodic cell: exact A of the generalised problem > 0')
  call check(allocated(r%spec_bands) .and. allocated(r%spec_bwgt), 'ordered: class_scf returns the bands of H z = E O z')
  err = 0.0_dp; ws = 0.0_dp
  do ik = 1, nkp
    ws = max(ws, abs(sum(r%spec_bwgt(:, ik, 1)) - 9.0_dp))
    do j = 1, ne
      err = max(err, abs(afull(j, ik) + sum(r%spec_bwgt(:, ik, 1) * &
                aimag(1.0_dp / (cmplx(r%spec_e(j), inp%ci%spectral%eta, dp) - r%spec_bands(:, ik, 1)))) / pi))
    end do
  end do
  print '(a,es10.2,a,es10.2)', '  max |A(bands) - A(full cell)| / max A = ', err / maxval(afull), ';  max |sum W - 9| = ', ws
  call check_close(ws, 0.0_dp, 1.0e-10_dp, 'one site per cell: unfolding weights sum to 9 at every k')
  call check_close(err / maxval(afull), 0.0_dp, 1.0e-8_dp, 'bands of H z = E O z with weights = exact A of the cell')
  call report()
contains

  !> A(k, E) on the energies and path of r from the dense unscaled G of the node set of op (one species, ordered):
  !> h = T^-1 h' T^-1 with h' the operator of ed3_setup; K = eps (1 + o h + h o + h p h) - h - h o h with eps = z - E_nu;
  !> G_{0L, nL} = x_nL + o_L (h x)_nL + p^gamma_L (h y)_nL, K x = (1 + h o) e_0L, K y = h e_0L (asr_ed3::ed3_green_proj).
  !> nodes(:), disp(:, :): the nodes summed and their displacements; win: ball window of rmax 1.5.
  subroutine dense_spectral(op, nodes, disp, win, a)
    type(augcls_op), intent(inout) :: op
    integer, intent(in) :: nodes(:)
    real(dp), intent(in) :: disp(:, :)
    logical, intent(in) :: win
    real(dp), intent(inout) :: a(:, :)
    real(dp), allocatable :: hp(:, :), hh(:, :), m1(:, :), m2(:, :), m3(:, :), xv(:), yv(:), od(:), pd(:), ed(:), pgd(:), v(:)
    complex(dp), allocatable :: km(:, :), rhs(:, :), hx(:, :)
    integer, allocatable :: ipiv(:)
    complex(dp) :: z
    integer :: nd, jj, ii, info, l0, n
    real(dp) :: w
    nd = op%dim()
    allocate (hp(nd, nd), hh(nd, nd), xv(nd), yv(nd), od(nd), pd(nd), ed(nd), pgd(nd))
    do jj = 1, nd                                        ! h' of ed3_setup (o = e = 0 in the operator)
      xv = 0.0_dp; xv(jj) = 1.0_dp
      call op%apply(xv, yv)
      hp(:, jj) = yv
    end do
    call check(maxval(abs(hp - transpose(hp))) < 1.0e-12_dp * maxval(abs(hp)), 'dense h'' is symmetric')
    do jj = 1, nd
      do ii = 1, nd; hh(ii, jj) = hp(ii, jj) / (tl(mod(ii - 1, 9) + 1) * tl(mod(jj - 1, 9) + 1)); end do
      od(jj) = ol(mod(jj - 1, 9) + 1); pd(jj) = pa(mod(jj - 1, 9) + 1); ed(jj) = enu(mod(jj - 1, 9) + 1)
      pgd(jj) = pg(mod(jj - 1, 9) + 1)
    end do
    m1 = matmul(hh, spread(pd, 2, nd) * hh)              ! h p h
    m2 = matmul(hh, spread(pd * ed, 2, nd) * hh)         ! h p E_nu h
    m3 = matmul(hh, spread(od, 2, nd) * hh)              ! h o h
    allocate (km(nd, nd), rhs(nd, 18), hx(nd, 18), ipiv(nd), v(size(nodes)))
    do jj = 1, size(a, 1)
      z = cmplx(r%spec_e(jj), inp%ci%spectral%eta, dp)
      do ii = 1, nd
        km(:, ii) = (z - ed) * od * hh(:, ii) + hh(:, ii) * od(ii) * (z - ed(ii)) - hh(:, ii) - m3(:, ii) + z * m1(:, ii) - m2(:, ii)
        km(ii, ii) = km(ii, ii) + (z - ed(ii))
      end do
      rhs = (0.0_dp, 0.0_dp)
      do l0 = 1, 9                                       ! the origin is node 1
        rhs(:, l0) = hh(:, l0) * od(l0); rhs(l0, l0) = rhs(l0, l0) + 1.0_dp   ! (1 + h o) e_0L
        rhs(:, 9 + l0) = hh(:, l0)                                            ! h e_0L
      end do
      call zgesv(nd, 18, km, nd, ipiv, rhs, nd, info)
      if (info /= 0) error stop 'test_spectral_ed3_scf: zgesv'
      hx = matmul(hh, rhs)
      do l0 = 1, 9
        do n = 1, size(nodes)
          ii = 9 * (nodes(n) - 1) + l0
          w = 1.0_dp; if (win) w = spectral_window('ball', norm2(disp(:, n)), 1.5_dp)
          v(n) = -aimag(rhs(ii, l0) + od(ii) * hx(ii, l0) + pgd(ii) * hx(ii, 9 + l0)) / pi * w
        end do
        do ik = 1, size(a, 2)
          a(jj, ik) = a(jj, ik) + spectral_unfold(disp, v, r%spec_k(:, ik))
        end do
      end do
    end do
  end subroutine dense_spectral
end program test_spectral_ed3_scf
