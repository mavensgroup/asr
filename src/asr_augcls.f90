!> Site-class (sublattice) resolved, point-group reduced augmented space for  H = E_nu + h - h o h,  h = c + d S d  (order 2),
!> in which every site class has its own species set and concentrations: ordered sublattices, partial (sublattice) disorder and
!> multicomponent (high-entropy) alloys in one operator.
!>
!> Site R of class kappa carries an independent random species s_R in {spc(1,kappa) .. spc(nsc(kappa),kappa)} (global species
!> indices) with probabilities conc(k, kappa).  Its local configuration space has the orthonormal basis phi_0 = 1, phi_1 ..
!> phi_{nsc-1} (augn_basis on the class concentrations), and a site-diagonal random parameter X_R becomes
!>     W_lk = sum_k' X_{spc(k',kappa)} x_k' phi_l(k') phi_k(k')        (local state l -> k);
!> an ordered class (nsc = 1) never flips and carries X of its species.  A node is (site, flipped sites with their states
!> 1..nsc-1); a config entry is the integer code  site*nsmax + state.  A site may be non-flippable (average medium, W -> W_00) or
!> frozen to one species (energy-dependent route: central site of species c).
!>
!> Group reduction as in asr_augsym: canonical representatives, psi(g^-1 r) = chi(g) D(g)^T psi(r), normalised coordinates
!> w = sqrt(n_node) psi, links store (representative, operation).  The group is supplied by the caller: every operation must map
!> each site onto a site of the same class and fix the start site (asr_symmetry::class_ops), operation 1 must be the identity,
!> and the start orbital must have chi(g) = D(g)[L0,L0] = +-1.  A group of the identity alone gives the unreduced operator.
!> Bond blocks: one common S for all species (asr_lmto_alloy), tabulated per site type: block(:, :, k, t) = S_{R, R + bvec(k)}
!> and block0(:, :, t) = S_{R, R} for a site R of type t (stype, default 1; asr_lmto_alloy::structure_blocks gives one type per
!> basis site).  Slot k of a site is the k-th entry of its neighbour list.  An entry 0 (a site without that bond) is skipped.
!> An entry -1 is a neighbour outside the site cluster (asr_crystal_graph): the closure stops with an error if it needs one, and
!> a link to it is left out (the node beyond the edge cannot be in the node set).  On a Bravais graph there is one type and every
!> site has every slot.
!>
!> Correlated medium (argument cmed of the builder, rank 1 only): the configuration functions are orthonormal in a measure with
!> pair correlations (asr_corrmed).  A site operator then couples the node (R, k) to (R, l) for flips k, l near R as well.  These
!> couplings replace the flip table in the random operators.  They stay on one site, so they are kept as one dense matrix per
!> representative site and basis function (corr_blocks_t): rows = the nodes on the site, columns = the configurations they couple
!> to.  The kernels gather the amplitudes of the columns once and multiply with dgemm.  The node set is the one of the random
!> medium; a coupling to a node outside it is left out (symmetric).
module asr_augcls
  use, intrinsic :: iso_c_binding, only: c_loc, c_f_pointer
  use asr_kinds, only: dp
  use asr_operator, only: linop
  use asr_augspace, only: graph_t, store_t, store_init, find_or_add, find_state
  !$ use omp_lib, only: omp_get_max_threads
  use asr_chain, only: chain_vec_par
  use asr_lapack, only: dgemm
  use asr_corrmed, only: corr_medium_t, corr_work_t, corr_init, corr_site, corr_fun
  implicit none
  private
  public :: augn_basis, class_alloy_t, augcls_op, build_augcls_operator, augcls_set_start, augcls_set_params, augcls_freeze_site, &
            augcls_set_blocks, &
            augcls_rand, augcls_rand_c, augcls_set_class_conc, augcls_hp_c, augcls_project_c, augcls_leak_c, augcls_amp_c, augcls_free, &
            augcls_freeze_any, augcls_set_chi, augcls_apply_c, hop_grouped

  type :: class_alloy_t
    integer :: nl = 9, nsp = 0, ncls = 0
    integer, allocatable :: nsc(:), spc(:, :)                    !! species per class; global species index spc(k, class)
    real(dp), allocatable :: conc(:, :)                           !! conc(k, class), sum_k = 1
    real(dp), allocatable :: c(:, :), d(:, :), o(:, :), e(:, :)   !! (nl, nsp): c = C - E_nu, d = sqrt(Delta), o, E_nu per species
    real(dp), allocatable :: block(:, :, :, :)                    !! block(l, l', slot, type) = S_{R, R + bvec(slot)}, R of the type
    real(dp), allocatable :: block0(:, :, :)                      !! block0(l, l', type) = S_{R, R} (zero if not allocated)
  end type class_alloy_t

  !> Couplings of the correlated medium.  Site group s has the rows rnode(rptr(s) : rptr(s+1)-1) and the columns
  !> cnode, cgop(cptr(s) : cptr(s+1)-1) (links: representative node and operation).  Its matrices <row| phi_b(R) |column>, b = 2 ..
  !> nb(s) (basis index as in mt), follow each other in val from vptr(s) on.
  type :: corr_blocks_t
    integer :: ng = 0, ncoup = 0, mrow = 0, mcol = 0             !! groups, non-zero couplings, largest group
    integer, allocatable :: rptr(:), cptr(:), rnode(:), cnode(:), cgop(:), nb(:), kcl(:), vptr(:)
    real(dp), allocatable :: val(:)
  end type corr_blocks_t

  !> Bonds sorted by their 9 x 9 block.  The nodes are cut into chunks c (node(c) .. node(c+1)-1).  Chunk c has the groups
  !> grp(c) .. grp(c+1)-1; every bond of group q has the block (type gt, slot gk, operation gg; gk = 0: the on-site block) and goes
  !> from node lr to node li, lnk(q) .. lnk(q+1)-1.  A group holds at most hop_mlink bonds.
  type :: hop_groups_t
    integer :: nch = 0, ng = 0
    integer, allocatable :: node(:), grp(:), gt(:), gk(:), gg(:), lnk(:), li(:), lr(:)
  end type hop_groups_t
  integer, parameter :: hop_mlink = 64, hop_mnode = 2048
  logical :: hop_grouped = .false.                                !! hopping pass of the complex kernels: grouped bonds with dgemm

  type, extends(linop) :: augcls_op
    integer :: nn = 0, nl = 9, nslot = 0, nop = 1, nsmax = 1, ncls = 0, nsp = 0, start_l = 1, ntype = 1
    integer, allocatable :: nsc(:), spc(:, :)
    integer, allocatable :: stype(:)                              !! site type of every graph site (index of block0, btab)
    real(dp), allocatable :: mt(:, :, :, :)                       !! mt(l+1, k+1, k', class) = x_k' phi_l(k') phi_k(k')
    real(dp), allocatable :: c(:, :), d(:, :), o(:, :), e(:, :), block0(:, :, :)
    real(dp), allocatable :: btab(:, :, :, :, :)                  !! btab(l, l2, slot, g, type): S block times D(g)^T
    !> The node tables below never change after build_augcls_operator.  They are pointers, so that a copy of the operator (one
    !> per thread in the chain loops of asr_class_scf) shares them instead of duplicating them; only the small parameter arrays,
    !> frozen and the work space wk are per copy.  augcls_free releases them (on the original, never on a copy).
    integer, pointer, contiguous :: flipr(:, :) => null(), flipg(:, :) => null()   !! (nsmax, node): node with the site's own state set to k-1
    integer, pointer, contiguous :: hopr(:, :) => null(), hopg(:, :) => null(), lst(:) => null(), site(:) => null(), &
                                    ncl(:) => null(), level(:) => null()
    integer, allocatable :: frozen(:)
    real(dp), pointer, contiguous :: norb(:) => null(), sq(:) => null(), isq(:) => null()   !! orbit size, its square root, 1 / sq
    integer, allocatable :: pi(:, :)
    real(dp), allocatable :: sg(:, :), chi(:)
    real(dp), allocatable :: csg(:, :)                            !! csg(l, g) = chi(g) sg(l, g); set chi with augcls_set_chi only
    integer, pointer, contiguous :: stab_ptr(:) => null(), stab(:) => null()   !! stabiliser of node i: stab(stab_ptr(i):stab_ptr(i+1)-1)
    real(dp), pointer :: wk(:, :) => null()
    logical :: corr = .false.                                     !! correlated medium: the couplings cb replace the flip table
    type(corr_blocks_t), pointer :: cb => null()
    type(hop_groups_t), pointer :: hg => null()                   !! bonds grouped by block
    real(dp) :: corr_lmin = 1.0_dp, corr_lmax = 1.0_dp            !! extreme eigenvalues of the metric of the configuration functions
  contains
    procedure :: apply => augcls_apply
    procedure :: dim => augcls_dim
  end type augcls_op

contains

  !> phi(l, s), l = 0..ns-1 (row l+1), s = 1..ns: orthonormal in <f,g> = sum_s x_s f(s) g(s), phi_0 = 1.
  subroutine augn_basis(conc, phi)
    real(dp), intent(in) :: conc(:)
    real(dp), allocatable, intent(out) :: phi(:, :)
    integer :: ns, l, m
    real(dp) :: ip
    ns = size(conc)
    allocate (phi(ns, ns)); phi = 0.0_dp
    phi(1, :) = 1.0_dp
    do l = 2, ns
      phi(l, :) = 0.0_dp; phi(l, l - 1) = 1.0_dp                         ! indicator of species l-1
      do m = 1, l - 1                                                    ! twice: numerical stability
        ip = sum(conc * phi(m, :) * phi(l, :)); phi(l, :) = phi(l, :) - ip * phi(m, :)
      end do
      do m = 1, l - 1
        ip = sum(conc * phi(m, :) * phi(l, :)); phi(l, :) = phi(l, :) - ip * phi(m, :)
      end do
      phi(l, :) = phi(l, :) / sqrt(sum(conc * phi(l, :)**2))
    end do
  end subroutine augn_basis

  pure integer function augcls_dim(self)
    class(augcls_op), intent(in) :: self
    augcls_dim = self%nl * self%nn
  end function augcls_dim

  !> Bond tables of a graph with one site type (asr_lmto_alloy::build_lmto_alloy): block(9, 9, slot), block0(9, 9).
  subroutine augcls_set_blocks(mdl, block, block0)
    type(class_alloy_t), intent(inout) :: mdl
    real(dp), intent(in) :: block(:, :, :), block0(:, :)
    mdl%block = reshape(block, [size(block, 1), size(block, 2), size(block, 3), 1])
    mdl%block0 = reshape(block0, [size(block0, 1), size(block0, 2), 1])
  end subroutine augcls_set_blocks

  !> start orbital l0: chi(g) = D(g)[l0,l0], which must be +-1 for every operation of the group
  subroutine augcls_set_start(op, l0, dmat)
    type(augcls_op), intent(inout) :: op
    integer, intent(in) :: l0
    real(dp), intent(in) :: dmat(:, :, :)
    integer :: g
    op%start_l = l0
    do g = 1, op%nop
      if (abs(abs(dmat(l0, l0, g)) - 1.0_dp) > 1.0e-9_dp) error stop 'augcls_set_start: start orbital is not one-dimensional under the group'
      op%chi(g) = sign(1.0_dp, dmat(l0, l0, g))
      op%csg(:, g) = op%chi(g) * op%sg(:, g)
    end do
  end subroutine augcls_set_start

  !> new species parameters (same classes, species and node set)
  subroutine augcls_set_params(op, mdl)
    type(augcls_op), intent(inout) :: op
    type(class_alloy_t), intent(in) :: mdl
    if (mdl%nsp /= op%nsp) error stop 'augcls_set_params: number of species changed'
    op%c = mdl%c; op%d = mdl%d; op%o = mdl%o; op%e = mdl%e
  end subroutine augcls_set_params

  !> Freeze `site` to the global species `sp` (W -> X_sp).  The site must have been non-flippable when the node set was built.
  subroutine augcls_freeze_site(op, site, sp)
    type(augcls_op), intent(inout) :: op
    integer, intent(in) :: site, sp
    integer :: i
    if (.not. any(op%spc(1:op%nsc(op%ncl(1)), op%ncl(1)) == sp) .and. op%site(1) == site) &
      error stop 'augcls_freeze_site: species not in the class of the frozen site'
    do i = 1, op%nn
      if (op%site(i) == site) then
        if (op%lst(i) /= 0 .or. count(op%flipr(:, i) /= 0) > 1) error stop 'augcls_freeze_site: the frozen site was flippable'
        op%frozen(i) = sp
      end if
    end do
  end subroutine augcls_freeze_site

  !> Freeze `site` to the parameters of the species index sp (1 .. nsp).  The species need not belong to the class of the site:
  !> the frozen partner of a pair, or a start site on a path between two species (asr_epi).  The site must have been
  !> non-flippable when the node set was built.  nfound (optional): number of nodes on that site (0: the site is outside the
  !> node set and the freeze has no effect).
  subroutine augcls_freeze_any(op, site, sp, nfound)
    type(augcls_op), intent(inout) :: op
    integer, intent(in) :: site, sp
    integer, intent(out), optional :: nfound
    integer :: i, n
    if (sp < 1 .or. sp > op%nsp) error stop 'augcls_freeze_any: species index out of range'
    n = 0
    do i = 1, op%nn
      if (op%site(i) == site) then
        if (op%lst(i) /= 0 .or. count(op%flipr(:, i) /= 0) > 1) error stop 'augcls_freeze_any: the frozen site was flippable'
        op%frozen(i) = sp; n = n + 1
      end if
    end do
    if (present(nfound)) nfound = n
  end subroutine augcls_freeze_any

  !> Characters of the start vector under the group (asr_epi: a symmetry-adapted start).  Sets chi and the signed orbital
  !> table csg = chi sg together; writing op%chi alone leaves csg stale.
  subroutine augcls_set_chi(op, chi)
    type(augcls_op), intent(inout) :: op
    real(dp), intent(in) :: chi(:)
    integer :: g
    if (size(chi) /= op%nop) error stop 'augcls_set_chi: one character per group operation'
    op%chi = chi
    do g = 1, op%nop
      op%csg(:, g) = op%chi(g) * op%sg(:, g)
    end do
  end subroutine augcls_set_chi

  !> New concentrations of class kap (same species list and node set): short-range order sets the first-shell class of the frozen
  !> start site to the conditional concentrations of the central species.  Species of zero weight are allowed (see class_mt).
  subroutine augcls_set_class_conc(op, kap, conc)
    type(augcls_op), intent(inout) :: op
    integer, intent(in) :: kap
    real(dp), intent(in) :: conc(:)
    if (op%corr) error stop 'augcls_set_class_conc: not available for a correlated medium'
    if (size(conc) /= op%nsc(kap)) error stop 'augcls_set_class_conc: wrong number of concentrations'
    if (any(conc < 0.0_dp) .or. abs(sum(conc) - 1.0_dp) > 1.0e-8_dp) error stop 'augcls_set_class_conc: concentrations'
    call class_mt(conc, op%mt(:, :, :, kap))
  end subroutine augcls_set_class_conc

  !> mt(l+1, k+1, k') = x_k' phi_l(k') phi_k(k') for one class.  The basis phi_0 .. phi_{n'-1} is built on the n' species of
  !> non-zero weight only (augn_basis is singular otherwise); local states n' .. n-1 then have all mt entries zero, so
  !> they are never coupled to the rest of the node set and drop out of every chain.
  subroutine class_mt(conc, mt)
    real(dp), intent(in) :: conc(:)
    real(dp), intent(out) :: mt(:, :, :)
    real(dp), allocatable :: phi(:, :)
    integer, allocatable :: sup(:)
    integer :: l, k, j, n
    mt = 0.0_dp
    sup = pack([(j, j=1, size(conc))], conc > 0.0_dp)
    n = size(sup)
    call augn_basis(conc(sup), phi)
    do l = 1, n
      do k = 1, n
        do j = 1, n; mt(l, k, sup(j)) = conc(sup(j)) * phi(l, j) * phi(k, j); end do
      end do
    end do
  end subroutine class_mt

  ! ------------------------------------------------------------------ configurations (sorted codes site*nsmax + state)
  pure integer function get_state(cfg, r, nsm)
    integer, intent(in) :: cfg(:), r, nsm
    integer :: i
    get_state = 0
    do i = 1, size(cfg)
      if (cfg(i) / nsm == r) then; get_state = mod(cfg(i), nsm); return; end if
    end do
  end function get_state

  pure function set_state(cfg, r, k, nsm) result(out)
    integer, intent(in) :: cfg(:), r, k, nsm
    integer, allocatable :: out(:)
    integer, allocatable :: t(:)
    integer :: i, n, code
    allocate (t(size(cfg) + 1)); n = 0
    do i = 1, size(cfg)
      if (cfg(i) / nsm /= r) then; n = n + 1; t(n) = cfg(i); end if
    end do
    if (k > 0) then
      code = r * nsm + k; n = n + 1; t(n) = code
      i = n
      do while (i > 1)
        if (t(i - 1) <= t(i)) exit
        code = t(i); t(i) = t(i - 1); t(i - 1) = code; i = i - 1
      end do
    end if
    allocate (out(n)); out = t(1:n)
  end function set_state

  ! ------------------------------------------------------------------ application
  !> psi at the node reached by a link (representative r, operation g), from the amplitude vector v
  pure subroutine at_link(op, v, r, g, out)
    class(augcls_op), intent(in) :: op
    real(dp), intent(in) :: v(:)
    integer, intent(in) :: r, g
    real(dp), intent(out) :: out(9)
    integer :: l
    do l = 1, 9
      out(l) = op%csg(l, g) * v(9 * (r - 1) + op%pi(l, g))
    end do
  end subroutine at_link

  !> Amplitudes (9 orbitals) of the unreduced vector at a node, from the reduced vector v in normalised coordinates.  The node is
  !> given by its link (r, g): r its representative, g the operation that maps it onto r (build_augcls_operator, tnode / tgop).
  !> v holds sqrt(orbit size) times the amplitude at r, so psi(node) = chi(g) D(g)^T v(r) / sqrt(orbit size).  r = 0: zero.
  pure function augcls_amp_c(op, v, r, g) result(amp)
    class(augcls_op), intent(in) :: op
    complex(dp), intent(in) :: v(:)
    integer, intent(in) :: r, g
    complex(dp) :: amp(9)
    if (r <= 0) then; amp = (0.0_dp, 0.0_dp); return; end if
    call at_link_c(op, v, r, g, amp)
    amp = amp / op%sq(r)
  end function augcls_amp_c

  pure subroutine at_link_c(op, v, r, g, out)
    class(augcls_op), intent(in) :: op
    complex(dp), intent(in) :: v(:)
    integer, intent(in) :: r, g
    complex(dp), intent(out) :: out(9)
    integer :: l
    do l = 1, 9
      out(l) = op%csg(l, g) * v(9 * (r - 1) + op%pi(l, g))
    end do
  end subroutine at_link_c

  !> y = H x in normalised coordinates,  H = E_nu + h - h o h
  subroutine augcls_apply(self, x, y)
    class(augcls_op), intent(in) :: self
    real(dp), intent(in) :: x(:)
    real(dp), intent(out) :: y(:)
    integer :: i, l
    if (.not. associated(self%wk)) error stop 'augcls_apply: work space not allocated'
    !$omp parallel do private(l)
    do i = 1, self%nn
      do l = 1, 9; self%wk(9 * (i - 1) + l, 7) = x(9 * (i - 1) + l) / self%sq(i); end do
    end do
    !$omp end parallel do
    call apply_h(self, self%wk(:, 7), self%wk(:, 1), self%wk(:, 4), self%wk(:, 5), self%wk(:, 6))
    call apply_rand(self, self%o, self%wk(:, 1), self%wk(:, 2))
    call apply_h(self, self%wk(:, 2), self%wk(:, 3), self%wk(:, 4), self%wk(:, 5), self%wk(:, 6))
    call apply_rand(self, self%e, self%wk(:, 7), self%wk(:, 8))
    !$omp parallel do private(l)
    do i = 1, self%nn
      do l = 1, 9
        y(9 * (i - 1) + l) = self%sq(i) * (self%wk(9 * (i - 1) + l, 8) + self%wk(9 * (i - 1) + l, 1) - self%wk(9 * (i - 1) + l, 3))
      end do
    end do
    !$omp end parallel do
  end subroutine augcls_apply

  ! Complex kernels of the chains.  They work in normalised coordinates throughout and treat the real and the imaginary part in
  ! one pass over the tables.  The arithmetic is that of the real kernels above up to rounding, with three exact simplifications:
  ! a species parameter that is the same for every species is a diagonal product, because the local basis is orthonormal; D is
  ! then part of the hopping pass; zero parameters are skipped.

  !> y = H x for complex x in normalised coordinates,  H = E_nu + h - h o h  (augcls_apply on both parts)
  subroutine augcls_apply_c(self, x, y)
    class(augcls_op), intent(in) :: self
    complex(dp), intent(in), contiguous :: x(:)
    complex(dp), intent(out), contiguous :: y(:)
    complex(dp), pointer, contiguous :: w(:, :)
    call work_c(self, w)
    call h_c(self, x, y, w(:, 1), w(:, 2))
    if (any(self%o /= 0.0_dp)) then
      call rand_rc(self, self%o, y, w(:, 3))
      call h_c(self, w(:, 3), w(:, 4), w(:, 1), w(:, 2))
      call add_c(-1.0_dp, w(:, 4), y)
    end if
    if (any(self%e /= 0.0_dp)) then
      call rand_rc(self, self%e, x, w(:, 1))
      call add_c(1.0_dp, w(:, 1), y)
    end if
  end subroutine augcls_apply_c

  !> y = h x = (c + D S D) x for complex x in normalised coordinates (route ed3).  The term e of apply is not included.
  subroutine augcls_hp_c(self, x, y)
    class(augcls_op), intent(in) :: self
    complex(dp), intent(in), contiguous :: x(:)
    complex(dp), intent(out), contiguous :: y(:)
    complex(dp), pointer, contiguous :: w(:, :)
    call work_c(self, w)
    call h_c(self, x, y, w(:, 1), w(:, 2))
  end subroutine augcls_hp_c

  !> the eight real work vectors as four complex ones
  subroutine work_c(self, w)
    class(augcls_op), intent(in) :: self
    complex(dp), pointer, contiguous, intent(out) :: w(:, :)
    if (.not. associated(self%wk)) error stop 'asr_augcls: work space not allocated'
    call c_f_pointer(c_loc(self%wk(1, 1)), w, [self%dim(), 4])
  end subroutine work_c

  !> y = y + f x
  subroutine add_c(f, x, y)
    real(dp), intent(in) :: f
    complex(dp), intent(in), contiguous :: x(:)
    complex(dp), intent(inout), contiguous :: y(:)
    integer :: i
    if (chain_vec_par) then
      !$omp parallel do
      do i = 1, size(y); y(i) = y(i) + f * x(i); end do
      !$omp end parallel do
    else
      y = y + f * x
    end if
  end subroutine add_c

  pure logical function uniform(par)
    real(dp), intent(in) :: par(:, :)
    uniform = all(par == spread(par(:, 1), 2, size(par, 2)))
  end function uniform

  !> hx = c x + D S D x; t1, t2 are temporaries
  subroutine h_c(self, x, hx, t1, t2)
    class(augcls_op), intent(in) :: self
    complex(dp), intent(in), contiguous :: x(:)
    complex(dp), intent(out), contiguous :: hx(:), t1(:), t2(:)
    real(dp) :: one(9)
    if (uniform(self%d)) then
      call hop_c(self, self%d(:, 1), x, t2)
      call rand_rc(self, self%c, x, hx)
      call add_c(1.0_dp, t2, hx)
    else
      one = 1.0_dp
      call rand_rc(self, self%d, x, t1)
      call hop_c(self, one, t1, t2)
      call rand_rc(self, self%d, t2, t1)
      call rand_rc(self, self%c, x, hx)
      call add_c(1.0_dp, t1, hx)
    end if
  end subroutine h_c

  !> y = dd S dd x, dd(l) the same on every site
  subroutine hop_c(self, dd, x, y)
    class(augcls_op), intent(in) :: self
    real(dp), intent(in) :: dd(9)
    complex(dp), intent(in), contiguous :: x(:)
    complex(dp), intent(out), contiguous :: y(:)
    real(dp) :: ar(9), ai(9), tr(9), ti(9), f(9)
    integer :: i, k, r, g, t
    if (hop_grouped) then; call hop_group_c(self, dd, x, y); return; end if
    !$omp parallel do private(k, r, g, t, ar, ai, tr, ti, f)
    do i = 1, self%nn
      t = self%stype(self%site(i))
      ar = 0.0_dp; ai = 0.0_dp
      f = dd * self%isq(i)
      tr = f * real(x(9 * i - 8:9 * i), dp); ti = f * aimag(x(9 * i - 8:9 * i))
      call add9(self%block0(:, :, t), tr, ti, ar, ai)
      do k = 1, self%nslot
        r = self%hopr(k, i)
        if (r == 0) cycle
        g = self%hopg(k, i)
        f = dd * (self%chi(g) * self%isq(r))
        tr = f * real(x(9 * r - 8:9 * r), dp); ti = f * aimag(x(9 * r - 8:9 * r))
        call add9(self%btab(:, :, k, g, t), tr, ti, ar, ai)
      end do
      f = dd * self%sq(i)
      y(9 * i - 8:9 * i) = cmplx(f * ar, f * ai, dp)
    end do
    !$omp end parallel do
  end subroutine hop_c

  !> hop_c with the bonds sorted by block: the amplitudes of one group are gathered and multiplied with one dgemm
  subroutine hop_group_c(self, dd, x, y)
    class(augcls_op), intent(in) :: self
    real(dp), intent(in) :: dd(9)
    complex(dp), intent(in), contiguous :: x(:)
    complex(dp), intent(out), contiguous :: y(:)
    real(dp) :: p(9, 2, hop_mlink), q(9, 2, hop_mlink), f(9)
    integer :: c, i, j, m, r, n, l0
    associate (hg => self%hg)
      !$omp parallel do private(i, j, m, r, n, l0, p, q, f) schedule(dynamic)
      do c = 1, hg%nch
        y(9 * hg%node(c) - 8:9 * hg%node(c + 1) - 9) = (0.0_dp, 0.0_dp)
        do j = hg%grp(c), hg%grp(c + 1) - 1
          l0 = hg%lnk(j) - 1; n = hg%lnk(j + 1) - hg%lnk(j)
          do m = 1, n
            r = hg%lr(l0 + m); f = dd * self%isq(r)
            p(:, 1, m) = f * real(x(9 * r - 8:9 * r), dp); p(:, 2, m) = f * aimag(x(9 * r - 8:9 * r))
          end do
          if (hg%gk(j) == 0) then
            call dgemm('N', 'N', 9, 2 * n, 9, 1.0_dp, self%block0(1, 1, hg%gt(j)), 9, p, 9, 0.0_dp, q, 9)
          else
            call dgemm('N', 'N', 9, 2 * n, 9, self%chi(hg%gg(j)), self%btab(1, 1, hg%gk(j), hg%gg(j), hg%gt(j)), 9, p, 9, 0.0_dp, q, 9)
          end if
          do m = 1, n
            i = hg%li(l0 + m)
            y(9 * i - 8:9 * i) = y(9 * i - 8:9 * i) + cmplx(q(:, 1, m), q(:, 2, m), dp)
          end do
        end do
        do i = hg%node(c), hg%node(c + 1) - 1
          y(9 * i - 8:9 * i) = (dd * self%sq(i)) * y(9 * i - 8:9 * i)
        end do
      end do
      !$omp end parallel do
    end associate
  end subroutine hop_group_c

  !> the groups of hop_groups_t from the bond tables hopr, hopg
  subroutine hop_tables(op)
    type(augcls_op), intent(inout) :: op
    integer, allocatable :: cnt(:, :, :), pos(:, :, :)
    integer :: c, i, k, g, t, r, pass, ng, nl, n, i1, i2
    character(len=8) :: ev
    call get_environment_variable('ASR_HOP', ev)                        ! temporary, for the timing of the two forms
    if (ev == 'grouped') hop_grouped = .true.
    allocate (op%hg)
    associate (hg => op%hg)
      hg%nch = (op%nn + hop_mnode - 1) / hop_mnode
      allocate (hg%node(hg%nch + 1), hg%grp(hg%nch + 1))
      hg%node = [(min((c - 1) * hop_mnode, op%nn) + 1, c=1, hg%nch + 1)]
      allocate (cnt(0:op%nslot, op%nop, op%ntype), pos(0:op%nslot, op%nop, op%ntype))
      nl = op%nn + count(op%hopr /= 0)
      allocate (hg%li(nl), hg%lr(nl))
      do pass = 1, 2                                                    ! 1: number of groups; 2: the tables
        ng = 0; nl = 0
        do c = 1, hg%nch
          i1 = hg%node(c); i2 = hg%node(c + 1) - 1
          hg%grp(c) = ng + 1; cnt = 0
          do i = i1, i2
            t = op%stype(op%site(i)); cnt(0, 1, t) = cnt(0, 1, t) + 1
            do k = 1, op%nslot
              if (op%hopr(k, i) /= 0) cnt(k, op%hopg(k, i), t) = cnt(k, op%hopg(k, i), t) + 1
            end do
          end do
          do t = 1, op%ntype; do g = 1, op%nop; do k = 0, op%nslot
            pos(k, g, t) = nl; n = cnt(k, g, t)
            do while (n > 0)
              ng = ng + 1
              if (pass == 2) then; hg%gt(ng) = t; hg%gk(ng) = k; hg%gg(ng) = g; hg%lnk(ng) = nl + 1; end if
              nl = nl + min(n, hop_mlink); n = n - hop_mlink
            end do
          end do; end do; end do
          if (pass == 1) cycle
          do i = i1, i2
            t = op%stype(op%site(i))
            do k = 0, op%nslot
              if (k == 0) then; r = i; g = 1; else; r = op%hopr(k, i); g = op%hopg(k, i); end if
              if (r == 0) cycle
              pos(k, g, t) = pos(k, g, t) + 1
              hg%li(pos(k, g, t)) = i; hg%lr(pos(k, g, t)) = r
            end do
          end do
        end do
        hg%grp(hg%nch + 1) = ng + 1
        if (pass == 1) allocate (hg%gt(ng), hg%gk(ng), hg%gg(ng), hg%lnk(ng + 1))
      end do
      hg%lnk(ng + 1) = nl + 1; hg%ng = ng
    end associate
  end subroutine hop_tables

  !> ar = ar + b tr, ai = ai + b ti
  pure subroutine add9(b, tr, ti, ar, ai)
    real(dp), intent(in) :: b(9, 9), tr(9), ti(9)
    real(dp), intent(inout) :: ar(9), ai(9)
    integer :: l
    !$omp simd
    do l = 1, 9
      ar(l) = ar(l) + b(l, 1) * tr(1) + b(l, 2) * tr(2) + b(l, 3) * tr(3) + b(l, 4) * tr(4) + b(l, 5) * tr(5) &
              + b(l, 6) * tr(6) + b(l, 7) * tr(7) + b(l, 8) * tr(8) + b(l, 9) * tr(9)
      ai(l) = ai(l) + b(l, 1) * ti(1) + b(l, 2) * ti(2) + b(l, 3) * ti(3) + b(l, 4) * ti(4) + b(l, 5) * ti(5) &
              + b(l, 6) * ti(6) + b(l, 7) * ti(7) + b(l, 8) * ti(8) + b(l, 9) * ti(9)
    end do
  end subroutine add9

  !> w = X x for complex x and real parameters par(l, species), normalised coordinates
  subroutine rand_rc(self, par, x, w)
    class(augcls_op), intent(in) :: self
    real(dp), intent(in) :: par(:, :)
    complex(dp), intent(in), contiguous :: x(:)
    complex(dp), intent(out), contiguous :: w(:)
    real(dp) :: wt(9, self%nsmax, self%nsmax, self%ncls), zero(9, self%nsmax, self%nsmax, self%ncls)
    complex(dp) :: tf(9), acc(9)
    integer :: i, k, kap, l0, r
    if (uniform(par)) then
      !$omp parallel do
      do i = 1, self%nn; w(9 * i - 8:9 * i) = par(1:9, 1) * x(9 * i - 8:9 * i); end do
      !$omp end parallel do
      return
    end if
    call local_weights(self, par, wt)
    !$omp parallel do private(k, kap, l0, r, tf, acc)
    do i = 1, self%nn
      if (self%frozen(i) > 0) then
        w(9 * i - 8:9 * i) = par(1:9, self%frozen(i)) * x(9 * i - 8:9 * i)
        cycle
      end if
      kap = self%ncl(i); l0 = self%lst(i) + 1
      if (self%corr) then                                  ! xi_0 here, the couplings below
        w(9 * i - 8:9 * i) = wt(:, 1, 1, kap) * x(9 * i - 8:9 * i)
        cycle
      end if
      acc = wt(:, l0, l0, kap) * x(9 * i - 8:9 * i)
      do k = 1, self%nsc(kap)
        r = self%flipr(k, i)
        if (k == l0 .or. r == 0) cycle
        call at_link_c(self, x, r, self%flipg(k, i), tf)
        acc = acc + (self%sq(i) * self%isq(r) * wt(:, l0, k, kap)) * tf
      end do
      w(9 * i - 8:9 * i) = acc
    end do
    !$omp end parallel do
    if (self%corr) then
      zero = 0.0_dp
      !$omp parallel do schedule(dynamic, 8)
      do i = 1, self%cb%ng; call corr_group_c(self, i, wt, zero, x, w); end do
      !$omp end parallel do
    end if
  end subroutine rand_rc

  !> Projection of x (normalised coordinates, in place) onto the symmetric subspace V of the reduced operator.  A representative
  !> node r with stabiliser S_r = {g: g r = r} must satisfy psi(r) = chi(g) D(g)^T psi(r) for every g in S_r, so
  !>     (P psi)(r) = 1/|S_r| sum_{g in S_r} chi(g) D(g)^T psi(r).
  !> P is a real symmetric projector.  The operator maps V into V and is symmetric on V only.  Outside V it is some other,
  !> non-symmetric matrix.  A Lanczos chain started in V leaves it by rounding, and the recurrence amplifies that part by
  !> orders of magnitude within tens of steps.  So every chain projects its new vector (asr_edc, asr_ed3).  Nodes with the
  !> trivial stabiliser are not touched; the cost is far below one operator application.
  subroutine augcls_project_c(self, x)
    class(augcls_op), intent(in) :: self
    complex(dp), intent(inout) :: x(:)
    complex(dp) :: acc(9)
    integer :: i, j, l, g, ns
    !$omp parallel do private(j, l, g, ns, acc)
    do i = 1, self%nn
      ns = self%stab_ptr(i + 1) - self%stab_ptr(i)
      if (ns <= 1) cycle
      acc = (0.0_dp, 0.0_dp)
      do j = self%stab_ptr(i), self%stab_ptr(i + 1) - 1
        g = self%stab(j)
        do l = 1, 9
          acc(l) = acc(l) + self%csg(l, g) * x(9 * (i - 1) + self%pi(l, g))
        end do
      end do
      x(9 * (i - 1) + 1:9 * i) = acc / real(ns, dp)
    end do
    !$omp end parallel do
  end subroutine augcls_project_c

  !> |x - P x| / |x|: the part of x outside the symmetric subspace (diagnostic, tests)
  function augcls_leak_c(self, x) result(leak)
    class(augcls_op), intent(in) :: self
    complex(dp), intent(in) :: x(:)
    real(dp) :: leak
    complex(dp), allocatable :: y(:)
    y = x
    call augcls_project_c(self, y)
    leak = sqrt(sum(abs(x - y)**2) / max(sum(abs(x)**2), tiny(1.0_dp)))
  end function augcls_leak_c

  !> local weights wt(l, k, k', class) = sum_s par(l, spc(s)) mt(k, k', s, class)
  pure subroutine local_weights(self, par, wt)
    class(augcls_op), intent(in) :: self
    real(dp), intent(in) :: par(:, :)
    real(dp), intent(out) :: wt(:, :, :, :)
    integer :: lam, k, kk, s, kap
    wt = 0.0_dp
    do kap = 1, self%ncls
      do kk = 1, self%nsc(kap); do k = 1, self%nsc(kap)
        do s = 1, self%nsc(kap)
          do lam = 1, 9
            wt(lam, k, kk, kap) = wt(lam, k, kk, kap) + par(lam, self%spc(s, kap)) * self%mt(k, kk, s, kap)
          end do
        end do
      end do; end do
    end do
  end subroutine local_weights

  !> w = X x (amplitude coordinates), par(l, species)
  subroutine apply_rand(self, par, x, w)
    class(augcls_op), intent(in) :: self
    real(dp), intent(in) :: par(:, :), x(:)
    real(dp), intent(out) :: w(:)
    real(dp) :: wt(9, self%nsmax, self%nsmax, self%ncls), tf(9), acc(9)
    integer :: i, k, kap, l0
    call local_weights(self, par, wt)
    !$omp parallel do private(k, kap, l0, tf, acc)
    do i = 1, self%nn
      if (self%frozen(i) > 0) then
        w(9 * (i - 1) + 1:9 * i) = par(1:9, self%frozen(i)) * x(9 * (i - 1) + 1:9 * i)
        cycle
      end if
      kap = self%ncl(i); l0 = self%lst(i) + 1
      if (self%corr) then                                  ! xi_0 here, the couplings below
        w(9 * (i - 1) + 1:9 * i) = wt(:, 1, 1, kap) * x(9 * (i - 1) + 1:9 * i)
        cycle
      end if
      acc = wt(:, l0, l0, kap) * x(9 * (i - 1) + 1:9 * i)
      do k = 1, self%nsc(kap)
        if (k == l0 .or. self%flipr(k, i) == 0) cycle
        call at_link(self, x, self%flipr(k, i), self%flipg(k, i), tf)
        acc = acc + wt(:, l0, k, kap) * tf
      end do
      w(9 * (i - 1) + 1:9 * i) = acc
    end do
    !$omp end parallel do
    if (self%corr) then
      !$omp parallel do schedule(dynamic, 8)
      do i = 1, self%cb%ng; call corr_group(self, i, wt, x, w); end do
      !$omp end parallel do
    end if
  end subroutine apply_rand

  !> w = w + sum_b xi_b phi_b(R) x for the nodes of site group s, xi_b = wt(:, 1, b, class) (amplitude coordinates)
  subroutine corr_group(op, s, wt, x, w)
    class(augcls_op), intent(in) :: op
    integer, intent(in) :: s
    real(dp), intent(in) :: wt(:, :, :, :), x(:)
    real(dp), intent(inout) :: w(:)
    real(dp) :: y(9, op%cb%mcol), z(9, op%cb%mrow)
    integer :: k, b, j0, nr, nc, v
    associate (cb => op%cb)
      nr = cb%rptr(s + 1) - cb%rptr(s); nc = cb%cptr(s + 1) - cb%cptr(s); v = cb%vptr(s)
      if (nc == 0) return
      do k = 1, nc; call at_link(op, x, cb%cnode(cb%cptr(s) + k - 1), cb%cgop(cb%cptr(s) + k - 1), y(:, k)); end do
      do b = 2, cb%nb(s)
        call dgemm('N', 'T', 9, nr, nc, 1.0_dp, y, 9, cb%val(v), nr, 0.0_dp, z, 9); v = v + nr * nc
        do k = 1, nr
          j0 = 9 * (cb%rnode(cb%rptr(s) + k - 1) - 1)
          w(j0 + 1:j0 + 9) = w(j0 + 1:j0 + 9) + wt(:, 1, b, cb%kcl(s)) * z(:, k)
        end do
      end do
    end associate
  end subroutine corr_group

  !> as corr_group for complex vectors in normalised coordinates, xi_b = wr + i wi
  subroutine corr_group_c(op, s, wr, wi, x, w)
    class(augcls_op), intent(in) :: op
    integer, intent(in) :: s
    real(dp), intent(in) :: wr(:, :, :, :), wi(:, :, :, :)
    complex(dp), intent(in) :: x(:)
    complex(dp), intent(inout) :: w(:)
    real(dp) :: y(9, 2, op%cb%mcol), z(9, 2, op%cb%mrow)
    complex(dp) :: t(9)
    integer :: k, b, j0, nr, nc, v, i
    associate (cb => op%cb)
      nr = cb%rptr(s + 1) - cb%rptr(s); nc = cb%cptr(s + 1) - cb%cptr(s); v = cb%vptr(s)
      if (nc == 0) return
      do k = 1, nc
        i = cb%cnode(cb%cptr(s) + k - 1)
        call at_link_c(op, x, i, cb%cgop(cb%cptr(s) + k - 1), t)
        y(:, 1, k) = real(t, dp) / op%sq(i); y(:, 2, k) = aimag(t) / op%sq(i)
      end do
      do b = 2, cb%nb(s)
        call dgemm('N', 'T', 18, nr, nc, 1.0_dp, y, 18, cb%val(v), nr, 0.0_dp, z, 18); v = v + nr * nc
        do k = 1, nr
          i = cb%rnode(cb%rptr(s) + k - 1); j0 = 9 * (i - 1)
          w(j0 + 1:j0 + 9) = w(j0 + 1:j0 + 9) &
            + op%sq(i) * cmplx(wr(:, 1, b, cb%kcl(s)), wi(:, 1, b, cb%kcl(s)), dp) * cmplx(z(:, 1, k), z(:, 2, k), dp)
        end do
      end do
    end associate
  end subroutine corr_group_c

  !> w = X x in normalised coordinates, real parameters par(l, species) (public)
  subroutine augcls_rand(self, par, x, w)
    class(augcls_op), intent(in) :: self
    real(dp), intent(in) :: par(:, :), x(:)
    real(dp), intent(out) :: w(:)
    integer :: i
    real(dp), allocatable :: t(:), u(:)
    allocate (t(size(x)), u(size(x)))
    do i = 1, self%nn; t(9 * (i - 1) + 1:9 * i) = x(9 * (i - 1) + 1:9 * i) / self%sq(i); end do
    call apply_rand(self, par, t, u)
    do i = 1, self%nn; w(9 * (i - 1) + 1:9 * i) = self%sq(i) * u(9 * (i - 1) + 1:9 * i); end do
  end subroutine augcls_rand

  !> complex parameters and vectors (energy-dependent diagonal e_s(E)), normalised coordinates: w = X x
  subroutine augcls_rand_c(self, par, x, w)
    class(augcls_op), intent(in) :: self
    complex(dp), intent(in) :: par(:, :), x(:)
    complex(dp), intent(out) :: w(:)
    real(dp) :: wr(9, self%nsmax, self%nsmax, self%ncls), wi(9, self%nsmax, self%nsmax, self%ncls)
    complex(dp) :: tf(9), acc(9), xi(9)
    integer :: i, k, kap, l0
    call local_weights(self, real(par), wr)
    call local_weights(self, aimag(par), wi)
    !$omp parallel do private(k, kap, l0, tf, acc, xi)
    do i = 1, self%nn
      xi = x(9 * (i - 1) + 1:9 * i) / self%sq(i)
      if (self%frozen(i) > 0) then
        w(9 * (i - 1) + 1:9 * i) = par(1:9, self%frozen(i)) * x(9 * (i - 1) + 1:9 * i)
        cycle
      end if
      kap = self%ncl(i); l0 = self%lst(i) + 1
      if (self%corr) then
        w(9 * (i - 1) + 1:9 * i) = cmplx(wr(:, 1, 1, kap), wi(:, 1, 1, kap), dp) * x(9 * (i - 1) + 1:9 * i)
        cycle
      end if
      acc = cmplx(wr(:, l0, l0, kap), wi(:, l0, l0, kap), dp) * xi
      do k = 1, self%nsc(kap)
        if (k == l0 .or. self%flipr(k, i) == 0) cycle
        call at_link_c(self, x, self%flipr(k, i), self%flipg(k, i), tf)
        tf = tf / self%sq(self%flipr(k, i))
        acc = acc + cmplx(wr(:, l0, k, kap), wi(:, l0, k, kap), dp) * tf
      end do
      w(9 * (i - 1) + 1:9 * i) = self%sq(i) * acc
    end do
    !$omp end parallel do
    if (self%corr) then
      !$omp parallel do schedule(dynamic, 8)
      do i = 1, self%cb%ng; call corr_group_c(self, i, wr, wi, x, w); end do
      !$omp end parallel do
    end if
  end subroutine augcls_rand_c

  !> hx = c x + D S D x   (amplitude coordinates)
  subroutine apply_h(self, x, hx, t1, t2, t3)
    class(augcls_op), intent(in) :: self
    real(dp), intent(in) :: x(:)
    real(dp), intent(out) :: hx(:), t1(:), t2(:), t3(:)
    integer :: i, k, l, l2, g, r, t
    real(dp) :: acc(9), tl
    call apply_rand(self, self%d, x, t1)                               ! t1 = D x
    ! t2 = S t1.  The inner loop runs over the contiguous first index of block0 and btab.  Each acc(l) still sums its terms in
    ! the order l2, then slot, and chi(g) = +-1 multiplies t1 exactly, so the result has the same bits as the l-outer form.
    !$omp parallel do private(k, l, l2, g, r, t, acc, tl)
    do i = 1, self%nn
      t = self%stype(self%site(i))
      acc = 0.0_dp
      do l2 = 1, 9
        tl = t1(9 * (i - 1) + l2)
        do l = 1, 9; acc(l) = acc(l) + self%block0(l, l2, t) * tl; end do
      end do
      do k = 1, self%nslot
        r = self%hopr(k, i)
        if (r == 0) cycle
        g = self%hopg(k, i)
        do l2 = 1, 9
          tl = self%chi(g) * t1(9 * (r - 1) + l2)
          do l = 1, 9; acc(l) = acc(l) + self%btab(l, l2, k, g, t) * tl; end do
        end do
      end do
      t2(9 * (i - 1) + 1:9 * i) = acc
    end do
    !$omp end parallel do
    call apply_rand(self, self%d, t2, t3)                              ! t3 = D S D x
    call apply_rand(self, self%c, x, hx)                               ! hx = c x
    if (chain_vec_par) then
      !$omp parallel do
      do i = 1, size(hx)
        hx(i) = hx(i) + t3(i)
      end do
      !$omp end parallel do
    else
      hx = hx + t3
    end if
  end subroutine apply_h

  ! ------------------------------------------------------------------ canonical nodes
  !> g*(site, cfg) = canonical representative (csite, ccfg) over the nop operations of perm; returns that operation and the
  !> orbit size.  Config codes site*nsm + state map to perm(site)*nsm + state.
  subroutine canon_node(perm, nop, nsm, site, cfg, csite, ccfg, osize, gbest)
    integer, intent(in) :: perm(:, :), nop, nsm, site, cfg(:)
    integer, intent(out) :: csite, osize, gbest
    integer, allocatable, intent(out) :: ccfg(:)
    integer :: iop, k, n, s2, ntie
    integer, allocatable :: c2(:)
    logical :: better, equal
    n = size(cfg)
    allocate (c2(n), ccfg(n))
    csite = huge(1); ccfg = huge(1); ntie = 0; gbest = 1
    do iop = 1, nop
      s2 = perm(site, iop)
      do k = 1, n; c2(k) = perm(cfg(k) / nsm, iop) * nsm + mod(cfg(k), nsm); end do
      call sort_small(c2)
      better = .false.; equal = .false.
      if (s2 < csite) then
        better = .true.
      else if (s2 == csite) then
        equal = .true.
        do k = 1, n
          if (c2(k) < ccfg(k)) then; better = .true.; equal = .false.; exit
          else if (c2(k) > ccfg(k)) then; equal = .false.; exit
          end if
        end do
      end if
      if (better) then
        csite = s2; ccfg = c2; ntie = 1; gbest = iop
      else if (equal) then
        ntie = ntie + 1
      end if
    end do
    osize = nop / ntie
  end subroutine canon_node

  pure subroutine sort_small(a)
    integer, intent(inout) :: a(:)
    integer :: i, j, t
    do i = 2, size(a)
      t = a(i); j = i - 1
      do while (j >= 1)
        if (a(j) <= t) exit
        a(j + 1) = a(j); j = j - 1
      end do
      a(j + 1) = t
    end do
  end subroutine sort_small

  pure subroutine uniq3(a, b, c, s, n)
    integer, intent(in) :: a, b, c
    integer, allocatable, intent(out) :: s(:)
    integer, intent(out) :: n
    integer :: t(3)
    n = 1; t(1) = a
    if (b /= a) then; n = n + 1; t(n) = b; end if
    if (c /= a .and. c /= b) then; n = n + 1; t(n) = c; end if
    allocate (s(n)); s = t(1:n)
  end subroutine uniq3

  !> append the record rec to the buffer d (nrec entries used), growing it as needed
  pure subroutine cand_push(d, nrec, rec)
    integer, allocatable, intent(inout) :: d(:)
    integer, intent(inout) :: nrec
    integer, intent(in) :: rec(:)
    integer, allocatable :: t(:)
    if (nrec + size(rec) > size(d)) then
      allocate (t(max(2 * size(d), nrec + size(rec))))
      t(1:nrec) = d(1:nrec)
      call move_alloc(t, d)
    end if
    d(nrec + 1:nrec + size(rec)) = rec
    nrec = nrec + size(rec)
  end subroutine cand_push

  !> release the shared node tables and the work space of an operator from build_augcls_operator.  Call it on the original
  !> only: the copies share the tables (their own wk is released by whoever allocated it).
  subroutine augcls_free(op)
    type(augcls_op), intent(inout) :: op
    if (associated(op%flipr)) deallocate (op%flipr)
    if (associated(op%flipg)) deallocate (op%flipg)
    if (associated(op%hopr)) deallocate (op%hopr)
    if (associated(op%hopg)) deallocate (op%hopg)
    if (associated(op%lst)) deallocate (op%lst)
    if (associated(op%site)) deallocate (op%site)
    if (associated(op%ncl)) deallocate (op%ncl)
    if (associated(op%level)) deallocate (op%level)
    if (associated(op%norb)) deallocate (op%norb)
    if (associated(op%sq)) deallocate (op%sq)
    if (associated(op%isq)) deallocate (op%isq)
    if (associated(op%stab_ptr)) deallocate (op%stab_ptr)
    if (associated(op%stab)) deallocate (op%stab)
    if (associated(op%wk)) deallocate (op%wk)
    if (associated(op%cb)) deallocate (op%cb)
    if (associated(op%hg)) deallocate (op%hg)
    op%nn = 0
  end subroutine augcls_free

  ! ------------------------------------------------------------------ builder
  !> Node set = closure of the support of H (paths R -> R1 -> R2, every visited site in any of its allowed states), rank-limited,
  !> on canonical representatives.  cls(site) = class of every graph site; perm(:, 1:nop), dmat(9, 9, nop): the group.
  !> tsite (optional): target graph sites.  For each target and local state k = 0 .. nsc - 1 (the site alone in state k, every
  !> other site in its reference state) tnode(k + 1, t) returns the representative node and tgop(k + 1, t) the operation that
  !> maps the node onto it (augcls_amp_c).  tnode = 0: the node is not in the node set (or the site cannot flip).  The node store
  !> exists only inside this routine, so the lookup is done here (asr_spectral).
  !> stype (optional): site type of every graph site, the last index of mdl%block and mdl%block0 (default: one type).  The
  !> operations may permute the types (a site operation of a cation site can exchange two anion sites).
  !> cmed (optional): pair correlations of the flippable sites, invariant under the group; needs maxrank = 1 (module header).
  subroutine build_augcls_operator(g, mdl, cls, perm, dmat, start, maxlevel, op, maxrank, flippable, tsite, tnode, tgop, stype, cmed)
    type(graph_t), intent(in) :: g
    type(class_alloy_t), intent(in) :: mdl
    integer, intent(in) :: cls(:), perm(:, :), start, maxlevel
    real(dp), intent(in) :: dmat(:, :, :)
    type(augcls_op), intent(out) :: op
    integer, intent(in), optional :: maxrank
    logical, intent(in), optional :: flippable(:)
    integer, intent(in), optional :: tsite(:)
    integer, allocatable, intent(out), optional :: tnode(:, :), tgop(:, :)
    integer, intent(in), optional :: stype(:)
    type(corr_medium_t), intent(in), optional :: cmed
    type(store_t) :: st
    logical, allocatable :: canflip(:)
    integer, allocatable :: c0(:), cfg0(:), sites(:), cc(:), tmp(:), ccf(:), nst(:), c2(:), nstbn(:)
    integer :: nstb, nthr, i2, ii, nrec
    type :: cand_t                                       !! candidates of one node: records (site, orbit size, n, cfg(1:n))
      integer :: n = 0
      integer, allocatable :: d(:)
    end type cand_t
    type(cand_t), allocatable :: cb(:)
    integer :: nop, nsm, i, lev, r, r1, r2, k1, k2, nsit, f, j, idx, rkmax, cs, osz, gb, ns, k, l, gg, jj, kap, ncomb, q, dgt
    integer :: t, nty
    logical :: isnew

    nop = size(perm, 2)
    if (size(dmat, 3) < nop) error stop 'build_augcls_operator: dmat has fewer operations than perm'
    if (any(perm(:, 1) /= [(i, i=1, g%n)])) error stop 'build_augcls_operator: operation 1 must be the identity'
    do gg = 1, nop
      if (perm(start, gg) /= start) error stop 'build_augcls_operator: the group does not fix the start site'
      if (any(cls(perm(:, gg)) /= cls)) error stop 'build_augcls_operator: an operation does not preserve the site classes'
    end do
    allocate (op%stype(g%n)); op%stype = 1
    if (present(stype)) then
      if (size(stype) /= g%n) error stop 'build_augcls_operator: stype needs one entry per graph site'
      op%stype = stype
    end if
    nty = maxval(op%stype)
    if (minval(op%stype) < 1 .or. nty > size(mdl%block, 4)) error stop 'build_augcls_operator: site type without a bond table'
    if (allocated(mdl%block0)) then
      if (nty > size(mdl%block0, 3)) error stop 'build_augcls_operator: site type without an on-site block'
    end if
    op%ntype = nty
    nsm = maxval(mdl%nsc)
    rkmax = huge(1); if (present(maxrank)) rkmax = maxrank
    if (present(cmed) .and. rkmax /= 1) error stop 'build_augcls_operator: the correlated medium needs maxrank = 1'
    allocate (canflip(g%n)); canflip = .true.
    if (present(flippable)) canflip = flippable
    allocate (nst(g%n))
    do r = 1, g%n                                                      ! allowed local states per site
      nst(r) = 1; if (canflip(r)) nst(r) = mdl%nsc(cls(r))
    end do
    call store_init(st, 4096)
    allocate (cfg0(0))
    call canon_node(perm, nop, nsm, start, cfg0, cs, ccf, osz, gb)
    if (osz /= 1) error stop 'build_augcls_operator: start site is not invariant under the group'
    idx = find_or_add(st, cs, ccf, 0, isnew); st%orb(idx) = 1
    ! Breadth-first closure, in chunks of nodes that exist already.  The candidates of a chunk (canonical form of every reachable
    ! configuration) are computed in parallel: canon_node does not depend on the store.  They are then inserted serially in the
    ! order (node, k1, k2, f) of the plain serial loop, so every node gets the same index as there, for any number of threads.
    nthr = 1
    !$ nthr = omp_get_max_threads()
    allocate (cb(max(16, 4 * nthr)))
    i = 1
    do while (i <= st%n)
      i2 = min(st%n, i + size(cb) - 1)
      !$omp parallel do schedule(dynamic) private(lev, r, c0, k1, k2, r1, r2, sites, nsit, ncomb, f, cc, q, j, dgt, tmp, cs, ccf, &
      !$omp&                                       osz, gb, nrec)
      do ii = i, i2
        nrec = 0
        if (.not. allocated(cb(ii - i + 1)%d)) allocate (cb(ii - i + 1)%d(1024))
        lev = st%level(ii)
        if (lev < maxlevel) then
          r = st%site(ii)
          c0 = st%data(st%start(ii):st%start(ii) + st%len(ii) - 1)
          do k1 = 0, g%nbr_ptr(r + 1) - g%nbr_ptr(r)
            if (k1 == 0) then; r1 = r; else; r1 = g%nbr(g%nbr_ptr(r) + k1 - 1); end if
            if (r1 == 0) cycle                                         ! a slot that this site does not have
            if (r1 < 0) error stop 'build_augcls_operator: the closure reaches the edge of the site cluster'
            do k2 = 0, g%nbr_ptr(r1 + 1) - g%nbr_ptr(r1)
              if (k2 == 0) then; r2 = r1; else; r2 = g%nbr(g%nbr_ptr(r1) + k2 - 1); end if
              if (r2 == 0) cycle
              if (r2 < 0) error stop 'build_augcls_operator: the closure reaches the edge of the site cluster'
              call uniq3(r, r1, r2, sites, nsit)
              ncomb = product(nst(sites))
              do f = 0, ncomb - 1
                cc = c0; q = f
                do j = 1, nsit
                  if (nst(sites(j)) == 1) cycle
                  dgt = mod(q, nst(sites(j))); q = q / nst(sites(j))
                  tmp = set_state(cc, sites(j), dgt, nsm); cc = tmp
                end do
                if (size(cc) > rkmax) cycle
                call canon_node(perm, nop, nsm, r2, cc, cs, ccf, osz, gb)
                call cand_push(cb(ii - i + 1)%d, nrec, [cs, osz, size(ccf), ccf])
              end do
            end do
          end do
        end if
        cb(ii - i + 1)%n = nrec
      end do
      !$omp end parallel do
      do ii = i, i2                                                      ! serial insertion, in the order of the serial loop
        lev = st%level(ii); k = 0
        do while (k < cb(ii - i + 1)%n)
          cs = cb(ii - i + 1)%d(k + 1); osz = cb(ii - i + 1)%d(k + 2); nsit = cb(ii - i + 1)%d(k + 3)
          idx = find_or_add(st, cs, cb(ii - i + 1)%d(k + 4:k + 3 + nsit), lev + 1, isnew)
          if (isnew) st%orb(idx) = osz
          k = k + 3 + nsit
        end do
      end do
      i = i2 + 1
    end do

    ! ---- tables
    op%nn = st%n; op%nl = 9; op%nop = nop; op%nsmax = nsm; op%ncls = mdl%ncls; op%nsp = mdl%nsp
    op%nsc = mdl%nsc; op%spc = mdl%spc
    allocate (op%mt(nsm, nsm, nsm, mdl%ncls)); op%mt = 0.0_dp
    do kap = 1, mdl%ncls
      call class_mt(mdl%conc(1:mdl%nsc(kap), kap), op%mt(:, :, :, kap))
    end do
    ns = maxval(g%nbr_ptr(2:g%n + 1) - g%nbr_ptr(1:g%n)); op%nslot = ns
    allocate (op%flipr(nsm, st%n), op%flipg(nsm, st%n), op%hopr(ns, st%n), op%hopg(ns, st%n), op%lst(st%n), op%site(st%n), &
              op%ncl(st%n), op%frozen(st%n), op%level(st%n), op%norb(st%n), op%sq(st%n), op%isq(st%n))
    op%flipr = 0; op%flipg = 1; op%hopr = 0; op%hopg = 1; op%frozen = 0
    ! species parameters: copied only if present (callers may set them later with augcls_set_params).  Assigning an unallocated
    ! array is undefined behaviour; ifx leaves the target unallocated, gfortran 14 crashes (test_augcls_blk, ring_case).
    if (allocated(mdl%c)) op%c = mdl%c
    if (allocated(mdl%d)) op%d = mdl%d
    if (allocated(mdl%o)) op%o = mdl%o
    if (allocated(mdl%e)) op%e = mdl%e
    allocate (op%block0(9, 9, nty)); op%block0 = 0.0_dp
    if (allocated(mdl%block0)) op%block0 = mdl%block0(:, :, 1:nty)
    allocate (op%pi(9, nop), op%sg(9, nop), op%chi(nop), op%csg(9, nop))
    do gg = 1, nop                                                     ! orbital operation tables: D[pi(l),l] = sg(l)
      do l = 1, 9
        op%pi(l, gg) = 0; op%sg(l, gg) = 0.0_dp
        do jj = 1, 9
          if (abs(dmat(jj, l, gg)) > 0.5_dp) then; op%pi(l, gg) = jj; op%sg(l, gg) = dmat(jj, l, gg); end if
        end do
        if (op%pi(l, gg) == 0) error stop 'build_augcls_operator: orbital operation is not monomial'
      end do
    end do
    if (size(mdl%block, 3) < ns) error stop 'build_augcls_operator: fewer bond blocks than neighbour slots'
    ! btab(l, l2, slot, g, t) = sum_l' B_t[l,l'] sg(l',g) delta(l2, pi(l',g))
    allocate (op%btab(9, 9, ns, nop, nty)); op%btab = 0.0_dp
    do t = 1, nty
      do gg = 1, nop
        do k = 1, ns
          do l = 1, 9
            do jj = 1, 9
              op%btab(l, op%pi(jj, gg), k, gg, t) = op%btab(l, op%pi(jj, gg), k, gg, t) + mdl%block(l, jj, k, t) * op%sg(jj, gg)
            end do
          end do
        end do
      end do
    end do
    op%chi = 1.0_dp
    op%csg = op%sg
    ! node tables: stabilisers counted in a first parallel pass (their offsets need a prefix sum), then every column i of the
    ! tables filled in parallel; the store is read only (find_state), so the result does not depend on the threads
    allocate (op%stab_ptr(st%n + 1), nstbn(st%n))
    !$omp parallel do schedule(dynamic, 64) private(r, c0, gg, c2)
    do i = 1, st%n
      r = st%site(i)
      c0 = st%data(st%start(i):st%start(i) + st%len(i) - 1)
      nstbn(i) = 0
      do gg = 1, nop
        if (perm(r, gg) /= r) cycle
        c2 = [(perm(c0(k) / nsm, gg) * nsm + mod(c0(k), nsm), k=1, size(c0))]
        call sort_small(c2)
        if (all(c2 == c0)) nstbn(i) = nstbn(i) + 1
      end do
      if (nstbn(i) * st%orb(i) /= nop) error stop 'build_augcls_operator: stabiliser size /= group order / orbit size'
    end do
    !$omp end parallel do
    op%stab_ptr(1) = 1
    do i = 1, st%n
      op%stab_ptr(i + 1) = op%stab_ptr(i) + nstbn(i)
    end do
    nstb = op%stab_ptr(st%n + 1) - 1
    allocate (op%stab(nstb))
    !$omp parallel do schedule(dynamic, 64) private(r, c0, gg, c2, j, k, tmp, cs, ccf, osz, gb)
    do i = 1, st%n
      r = st%site(i)
      c0 = st%data(st%start(i):st%start(i) + st%len(i) - 1)
      j = op%stab_ptr(i)                                               ! stabiliser: g maps the site and the configuration onto themselves
      do gg = 1, nop
        if (perm(r, gg) /= r) cycle
        c2 = [(perm(c0(k) / nsm, gg) * nsm + mod(c0(k), nsm), k=1, size(c0))]
        call sort_small(c2)
        if (all(c2 == c0)) then; op%stab(j) = gg; j = j + 1; end if
      end do
      op%level(i) = st%level(i); op%norb(i) = real(st%orb(i), dp); op%sq(i) = sqrt(op%norb(i)); op%isq(i) = 1.0_dp / op%sq(i); op%site(i) = r
      op%ncl(i) = cls(r)
      op%lst(i) = get_state(c0, r, nsm)
      do k = 0, mdl%nsc(cls(r)) - 1
        if (k == op%lst(i)) then
          op%flipr(k + 1, i) = i; op%flipg(k + 1, i) = 1
        else if (k == 0 .or. canflip(r)) then
          tmp = set_state(c0, r, k, nsm)
          call canon_node(perm, nop, nsm, r, tmp, cs, ccf, osz, gb)
          j = find_state(st, cs, ccf)
          if (j > 0) then; op%flipr(k + 1, i) = j; op%flipg(k + 1, i) = gb; end if
        end if
      end do
      do k = 1, g%nbr_ptr(r + 1) - g%nbr_ptr(r)
        if (g%nbr(g%nbr_ptr(r) + k - 1) <= 0) cycle                    ! no neighbour, or beyond the cluster: hopr stays 0
        call canon_node(perm, nop, nsm, g%nbr(g%nbr_ptr(r) + k - 1), c0, cs, ccf, osz, gb)
        j = find_state(st, cs, ccf)
        if (j > 0) then; op%hopr(k, i) = j; op%hopg(k, i) = gb; end if
      end do
    end do
    !$omp end parallel do
    if (present(tsite)) then                                           ! target nodes (see the header)
      if (.not. (present(tnode) .and. present(tgop))) error stop 'build_augcls_operator: tsite needs tnode and tgop'
      allocate (tnode(nsm, size(tsite)), tgop(nsm, size(tsite))); tnode = 0; tgop = 1
      do i = 1, size(tsite)
        r = tsite(i)
        do k = 0, mdl%nsc(cls(r)) - 1
          if (k > 0 .and. (r == start .or. .not. canflip(r))) cycle
          tmp = set_state(cfg0, r, k, nsm)
          call canon_node(perm, nop, nsm, r, tmp, cs, ccf, osz, gb)
          tnode(k + 1, i) = find_state(st, cs, ccf); tgop(k + 1, i) = gb
        end do
      end do
    end if
    if (present(cmed)) call corr_tables()
    call hop_tables(op)
    allocate (op%wk(9 * st%n, 8))
    call augcls_set_start(op, 1, dmat)
  contains
    !> Couplings of the correlated medium (asr_corrmed): one group per representative site, its nodes are the rows.  The columns
    !> are looked up as the flip links are.  Couplings below cmed%tol are zero, columns without a coupling are left out.
    subroutine corr_tables()
      type :: grp_t
        integer, allocatable :: rn(:), cn(:), cg(:)
        real(dp), allocatable :: v(:, :, :)
      end type grp_t
      type(grp_t), allocatable :: gr(:)
      type(corr_work_t) :: cw
      real(dp), allocatable :: phi(:, :, :), ph(:, :), gam(:, :, :)
      integer, allocatable :: fs(:), rs(:), kf(:), first(:), next(:), cfg(:), cn(:), fsite_of(:), fst_of(:), inv(:), kr(:)
      logical, allocatable :: mark(:), seen(:)
      integer :: i, k, l, a, r, ia, j, n, nr, nc, cs, osz, gb, ng
      allocate (phi(nsm, nsm, mdl%ncls)); phi = 0.0_dp
      do k = 1, mdl%ncls
        if (any(mdl%conc(1:mdl%nsc(k), k) <= 0.0_dp)) error stop 'build_augcls_operator: correlated medium with a zero concentration'
        call augn_basis(mdl%conc(1:mdl%nsc(k), k), ph)
        phi(1:mdl%nsc(k), 1:mdl%nsc(k), k) = ph
      end do
      allocate (mark(g%n), seen(g%n), first(g%n), next(st%n)); mark = .false.; seen = .false.; first = 0; next = 0
      do i = st%n, 1, -1                                                ! flipped sites of the unreduced set; nodes per site
        r = st%site(i); next(i) = first(r); first(r) = i; seen(r) = .true.
        if (st%len(i) > 0) mark(perm(st%data(st%start(i)) / nsm, :)) = .true.
      end do
      fs = pack([(i, i=1, g%n)], mark)
      call corr_init(cmed, cls, mdl%nsc, mdl%conc, phi, fs, cw)
      op%corr_lmin = cw%lmin; op%corr_lmax = cw%lmax
      allocate (fsite_of(cw%nfun), fst_of(cw%nfun))
      do i = 1, size(fs); do a = 1, cw%nst(i)
        fsite_of(cw%off(i) + a) = fs(i); fst_of(cw%off(i) + a) = a
      end do; end do
      rs = pack([(i, i=1, g%n)], seen .and. mark)                       ! sites outside mark do not flip: X_R is not random there
      ng = size(rs)
      allocate (gr(ng))
      !$omp parallel do schedule(dynamic) private(r, kf, gam, inv, cn, cs, cfg, osz, gb, i, k, l, j, n, nr, nc, kr)
      do ia = 1, ng
        r = rs(ia)
        call corr_site(cmed, cw, r, kf, gam)
        where (abs(gam) <= cmed%tol) gam = 0.0_dp
        n = size(kf)
        allocate (inv(0:cw%nfun)); inv = -1; inv(0) = 0
        do l = 1, n; inv(kf(l)) = l; end do
        nr = 0; i = first(r)
        do while (i > 0); nr = nr + 1; i = next(i); end do
        allocate (gr(ia)%rn(nr), kr(nr)); nr = 0; i = first(r)           ! rows: nodes with a function that couples at all
        do while (i > 0)
          k = 0
          if (st%len(i) > 0) k = corr_fun(cw, st%data(st%start(i)) / nsm, mod(st%data(st%start(i)), nsm))
          k = inv(k)
          if (k >= 0) then; nr = nr + 1; gr(ia)%rn(nr) = i; kr(nr) = k; end if
          i = next(i)
        end do
        gr(ia)%rn = gr(ia)%rn(1:nr); kr = kr(1:nr)
        allocate (gr(ia)%cn(n + 1), gr(ia)%cg(n + 1), gr(ia)%v(nr, n + 1, size(gam, 3))); nc = 0
        do l = 0, n
          if (all(gam(kr, l, :) == 0.0_dp)) cycle
          if (l == 0) then
            cfg = [integer ::]
          else
            cfg = [fsite_of(kf(l)) * nsm + fst_of(kf(l))]
          end if
          call canon_node(perm, nop, nsm, r, cfg, cs, cn, osz, gb)
          j = find_state(st, cs, cn)
          if (j <= 0) cycle
          nc = nc + 1; gr(ia)%cn(nc) = j; gr(ia)%cg(nc) = gb; gr(ia)%v(:, nc, :) = gam(kr, l, :)
        end do
        gr(ia)%cn = gr(ia)%cn(1:nc); gr(ia)%cg = gr(ia)%cg(1:nc); gr(ia)%v = gr(ia)%v(:, 1:nc, :)
        deallocate (inv, kr)
      end do
      !$omp end parallel do
      allocate (op%cb)
      associate (cb => op%cb)
        cb%ng = ng
        allocate (cb%rptr(ng + 1), cb%cptr(ng + 1), cb%vptr(ng + 1), cb%nb(ng), cb%kcl(ng)); cb%rptr(1) = 1; cb%cptr(1) = 1; cb%vptr(1) = 1
        do ia = 1, ng
          nr = size(gr(ia)%rn); nc = size(gr(ia)%cn)
          cb%rptr(ia + 1) = cb%rptr(ia) + nr; cb%cptr(ia + 1) = cb%cptr(ia) + nc; cb%vptr(ia + 1) = cb%vptr(ia) + size(gr(ia)%v)
          cb%nb(ia) = size(gr(ia)%v, 3) + 1; cb%kcl(ia) = cls(rs(ia)); cb%mrow = max(cb%mrow, nr); cb%mcol = max(cb%mcol, nc)
          cb%ncoup = cb%ncoup + count(gr(ia)%v /= 0.0_dp)
        end do
        allocate (cb%rnode(cb%rptr(ng + 1) - 1), cb%cnode(cb%cptr(ng + 1) - 1), cb%cgop(cb%cptr(ng + 1) - 1), cb%val(cb%vptr(ng + 1) - 1))
        do ia = 1, ng
          cb%rnode(cb%rptr(ia):cb%rptr(ia + 1) - 1) = gr(ia)%rn
          cb%cnode(cb%cptr(ia):cb%cptr(ia + 1) - 1) = gr(ia)%cn; cb%cgop(cb%cptr(ia):cb%cptr(ia + 1) - 1) = gr(ia)%cg
          cb%val(cb%vptr(ia):cb%vptr(ia + 1) - 1) = reshape(gr(ia)%v, [size(gr(ia)%v)])
        end do
      end associate
      op%corr = .true.
    end subroutine corr_tables
  end subroutine build_augcls_operator
end module asr_augcls
