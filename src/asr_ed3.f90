!> Full-ASA energy-dependent recursion (route `ed3`; derivation in manual/src/theory/energy_dependent.md) on the site-class operator asr_augcls.  For a central
!> species c (start site frozen to c, one recursion per (class, species) and start orbital) the secular matrix of the generalised
!> ASA problem, K(E) = E O - H, scaled with T_R = (D_c / D_s)^1/2 is (written for ed3_metric 'central'; the other metrics replace
!> D_c by the scale dt_s of each species, see ed3_metric)
!>   K'(E) = T K T = et - h' + u h' + h' u - h' Qt h',   h' = g + S',   S' = D_c^1/2 S D_c^1/2,
!>   et_s = (D_c / D_s) eps_s,  u_s = o_s eps_s,  Qt_s = (D_s / D_c) (o_s - p_s eps_s),  eps_s = E - E_nu,s,  g_s = (D_c / D_s) c_s,
!> with o, p in the representation alpha (p = p^gamma + o^2).  Every coefficient is linear in E, so K' has no poles.  With
!> |u> = |1 L>, |v> = h' |u> and |a> = |u> + o_c |v>, T = 1 on the centre gives the gamma-representation moments directly:
!>   q0 = <a|K'^-1|a>,  q1 = <v|K'^-1|a>,  q2 = <v|K'^-1|v>.
!> Both vectors lie in the reference sector and in the same reduced basis, since h' |u> = g_c |u> + S' |u> is not random.  One
!> complex-symmetric Lanczos chain from each gives q0 and q2 as diagonal elements (error second order in the residual) and q1
!> twice by projection (first order); the mean of the two is used and their difference measures the tail.  So the sphere charge
!> q0 + p^gamma q2 needs no cross term.  The manual section on ed3 compares this with chains from |u>, S'|u>.
module asr_ed3
  use asr_kinds, only: dp
  use asr_augcls, only: class_alloy_t, augcls_op, augcls_hp_c, augcls_rand_c, augcls_project_c, augcls_leak_c, augcls_amp_c
  use asr_lmto_ham, only: potpar_t, to_alpha, o_alpha
  use asr_chain, only: ed_depth_tol, ed_nchain, ed_nlev, cf_species, ed_project, chain_vec_par, ed_tail, chain_rho_record
  use asr_augblk, only: blk_work_t, blk_kmul3, blk_project
  use asr_lapack, only: dsterf
  implicit none
  private
  public :: ed3_t, ed3_work_t, ed3_work_init, ed3_setup, ed3_start, ed3_blocks, ed3_kmul, ed3_coefs, ed3_blocks_blk
  public :: ex_nsolve, ex_nmv, ex_nfail, ex_resmax, ex_leakmax, ex_asymmax, ex_tol, ex_reset
  public :: ed3_metric, ed3_scale, ed3_dump_begin, ed3_dump_end, cd_tag, cd_unit
  public :: ed3_chain_tol, ed3_nwin, ed3_ncap, galerkin_gf, ed3_green_proj

  !> Chain dump (diagnostic; asr_class_scf opens it with ASR_CHAIN_DUMP).  While cd_unit /= 0, every ed3_blocks call at a node
  !> with Im z < cd_imz runs both chains to cd_steps (the value returned still uses nlev steps) and writes, per chain, a header
  !>   # chain  spin comp orbital  iv  kind(a|v)  nlev  steps  Re z  Im z  norm  o_c
  !> then one line per step k: a_k, b_k, c_k (complex) and ||u_k||_2, and a last line with ||u_{steps+1}||_2.  Before the chains
  !> one line '# oprime spin comp orbital iv lmin lmax' gives the extreme Ritz values of O' = dK'/dE (Hermitian Lanczos from |a>,
  !> on the symmetric subspace).  cd_tag = (spin, component, orbital group) is set by the caller (one per thread).
  integer :: cd_unit = 0, cd_steps = 0
  real(dp) :: cd_imz = 0.0_dp
  integer :: cd_tag(3) = 0
  !$omp threadprivate(cd_tag)

  !> Exact reference (ed_terminator = 'exact', diagnostic): no chain.  ed3_blocks solves K'(z) x = |a> and K'(z) y = |v> on the
  !> same cluster operator by restarted GMRES until the true residual is below ex_tol |rhs|.  The blocks are then those of the
  !> infinitely deep chain on this cluster: any difference from the chain result is the chain and tail error.  The Krylov
  !> vectors are projected onto the symmetric subspace as in the chains, but the residual is that of the full operator, so a
  !> part of K' x outside the subspace would show as a failed solve.  Statistics: solves, matrix-vector products, solves that missed ex_tol, the
  !> largest relative residual, the largest part of a solution outside the symmetric subspace (ex_leakmax), and the largest
  !> |<v|x> - <a|y>| / sqrt(|q0| |q2|) (ex_asymmax), which vanishes when K' is complex symmetric in the reduced basis.
  real(dp) :: ex_tol = 1.0e-10_dp
  integer, parameter :: ex_m = 300, ex_maxmv = 60000
  integer(8) :: ex_nsolve = 0, ex_nmv = 0, ex_nfail = 0
  real(dp) :: ex_resmax = 0.0_dp, ex_leakmax = 0.0_dp, ex_asymmax = 0.0_dp

  integer, parameter :: orb_l(9) = [0, 1, 1, 1, 2, 2, 2, 2, 2]

  !> Metric of the chains (key [asr] ed_metric): the scale dt_s = T_s^2 D_s of each species, T the diagonal scaling of the
  !> header.  'central': dt_s = D_c for every species (T_R = (D_c / D_s)^1/2).  'sublattice': dt_s = the concentration mean
  !> of D^alpha over the class of s (T = 1 in an ordered crystal: the plain alpha pencil).  'gamma': the class mean of
  !> Delta^gamma (T = d^gamma / d^alpha, the diagonal of X^-1 with K' = X^T K^gamma X).  q0, q1, q2 do not depend on the
  !> metric; the convergence of the chains does.  With 'central' the states near E_F on chains centred on a species with a
  !> small D (empty spheres) have a small weight o_k = psi^T dK'/dE psi and sit at eta o_k from the axis instead of eta.
  character(len=16) :: ed3_metric = 'central'

  !> Window stopping rule (key [asr] chain_tol; 0: off, every chain runs nlev steps as before).  ed3_blocks gets the weight of
  !> its node in the energy and in the charges, sw = (W w_j, E_nu - E_F, p^gamma, e) with W = component weight x spin factor x
  !> orbital weight, w_j the contour weight and e = 1 (energy and charge) or 0 (charge only: a node that enters a sum of
  !> sphere charges alone, as the thermal DOS).  Each chain then follows its own share of the node's contributions,
  !>   energy  -Im{e W w_j [q1 + (E_nu - E_F)(q0 + p^gamma q2)]} / pi,   charge  -Im{W w_j (q0 + p^gamma q2)} / pi,
  !> from its Galerkin value (no tail) at every win_step steps, and stops at the first depth m >= win_m0 where both shares
  !> stayed within chain_tol / 2 over the last win_len steps.  The change over the window is exact algebra: with Galerkin
  !> solutions x_m, r_m = a - K' x_m, q_{m+d} - q_m = r_m^T (x_{m+d} - x_m), the error q - q_m along the next d Krylov
  !> directions; the part left out, r_{m+d}^T K'^-1 r_{m+d}, falls with ||r_{m+d}||^2 (Strakos and Tichy, SIAM J. Sci.
  !> Comput. 33 (2011)).  nlev is the cap.  The value returned is the tail value at the stopping depth, as without the rule.
  !> Nodes without a weight (the DOS probe) keep nlev steps.  ed3_nwin counts chains stopped by the rule, ed3_ncap chains
  !> that reached the cap with the rule on.
  real(dp) :: ed3_chain_tol = 0.0_dp
  integer, parameter :: win_m0 = 24, win_step = 4, win_len = 16, win_n = win_len / win_step + 1
  integer(8) :: ed3_nwin = 0, ed3_ncap = 0

  type :: ed3_t
    integer :: ns = 0, central = 0
    real(dp), allocatable :: dc(:), del(:, :), enu(:, :)   !! D_c (9); D_s, E_nu,s (9, ns)
    real(dp), allocatable :: dt(:, :)                      !! scale dt_s (9, ns) of ed3_metric; absent: dt_s = D_c (epi3_setup)
    real(dp), allocatable :: o(:, :), p(:, :), g(:, :)     !! o_s, p_s (alpha representation), g_s (9, ns)
  end type ed3_t

  type :: ed3_work_t
    complex(dp), allocatable :: u(:), up(:), w(:), t1(:), t2(:), t3(:), t4(:)
    complex(dp), allocatable :: tv(:)                      !! projection vector of the running chain
    complex(dp), allocatable :: s0(:), av(:), vv(:)        !! |u>, |a> = |u> + o |v>, |v> of the current start orbital
    real(dp) :: na = 0.0_dp, nv = 0.0_dp                   !! norms of |a>, |v>
  end type ed3_work_t

contains

  subroutine ed3_work_init(wk, n)
    type(ed3_work_t), intent(out) :: wk
    integer, intent(in) :: n
    allocate (wk%u(n), wk%up(n), wk%w(n), wk%t1(n), wk%t2(n), wk%t3(n), wk%t4(n), wk%tv(n), wk%s0(n), wk%av(n), wk%vv(n))
  end subroutine ed3_work_init

  !> Operator parameters of `mdl` for the central species `central`: c = g_s, d = D_c^1/2, o = e = 0, so that augcls_hp_c is h'.
  !> pp(1:nsp) are the gamma-representation parameters, alpha the screening.
  subroutine ed3_setup(mdl, pp, alpha, central, ed, alsp)
    type(class_alloy_t), intent(inout) :: mdl
    type(potpar_t), intent(in) :: pp(:)
    real(dp), intent(in) :: alpha(0:2)
    integer, intent(in) :: central
    type(ed3_t), intent(out) :: ed
    real(dp), intent(in), optional :: alsp(0:, :)   !! screening set of each species (its sublattice); replaces alpha
    type(potpar_t), allocatable :: q(:)
    real(dp), allocatable :: al(:, :), dsc(:, :)
    real(dp) :: o(0:2), dc, ds
    integer :: ns, s, i, ll
    ns = size(pp)
    if (ns /= mdl%nsp) error stop 'ed3_setup: number of species parameters /= mdl%nsp'
    allocate (q(ns)); ed%ns = ns; ed%central = central
    allocate (ed%dc(9), ed%del(9, ns), ed%enu(9, ns), ed%o(9, ns), ed%p(9, ns), ed%g(9, ns))
    if (allocated(mdl%c)) deallocate (mdl%c, mdl%d, mdl%o, mdl%e)
    allocate (mdl%c(9, ns), mdl%d(9, ns), mdl%o(9, ns), mdl%e(9, ns))
    allocate (al(0:2, ns))
    if (present(alsp)) then
      if (size(alsp, 2) /= ns) error stop 'ed3_setup: alsp needs one set per species'
      al = alsp(0:2, :)
    else
      al = spread(alpha, 2, ns)
    end if
    do s = 1, ns; q(s) = to_alpha(pp(s), al(:, s)); end do
    call metric_scale(dsc)
    allocate (ed%dt(9, ns))
    do i = 1, 9
      ll = orb_l(i)
      dc = q(central)%sqrdel(ll)**2
      ed%dc(i) = dc
      do s = 1, ns
        o = o_alpha(q(s), al(:, s))
        ds = q(s)%sqrdel(ll)**2
        ed%dt(i, s) = dsc(ll, s)
        ed%del(i, s) = ds; ed%enu(i, s) = q(s)%enu(ll); ed%o(i, s) = o(ll); ed%p(i, s) = q(s)%p(ll)
        ed%g(i, s) = ed%dt(i, s) / ds * (q(s)%c(ll) - q(s)%enu(ll))
        mdl%c(i, s) = ed%g(i, s)
        mdl%d(i, s) = sqrt(ed%dt(i, s))
        mdl%o(i, s) = 0.0_dp
        mdl%e(i, s) = 0.0_dp
      end do
    end do
  contains
    !> dsc(l, s): the scale dt_s of ed3_metric for each l and species
    subroutine metric_scale(dsc)
      real(dp), allocatable, intent(out) :: dsc(:, :)
      real(dp), allocatable :: dsp(:, :)
      type(potpar_t) :: qg
      integer :: k, j, t, cls(ns)
      allocate (dsc(0:2, ns), dsp(0:2, ns))
      select case (trim(ed3_metric))
      case ('central')
        do s = 1, ns; dsc(:, s) = q(central)%sqrdel**2; end do
        return
      case ('sublattice')
        do s = 1, ns; dsp(:, s) = q(s)%sqrdel**2; end do
      case ('gamma')
        do s = 1, ns; qg = to_alpha(pp(s), pp(s)%gamma); dsp(:, s) = qg%sqrdel**2; end do
      case default
        error stop 'ed3_setup: ed3_metric must be central, sublattice or gamma'
      end select
      ! The class of each species: the first class that holds it, which is its sublattice (marginal concentrations).  With SRO
      ! the first-shell classes ncls + k repeat the species list of sublattice k with conditional concentrations; every species
      ! keeps the scale of its sublattice there, so all species of a site share one scale in every class.  A species in two
      ! classes with different species lists has no common scale.  A species without a class keeps its own scale.
      cls = 0
      do k = 1, mdl%ncls
        do j = 1, mdl%nsc(k)
          t = mdl%spc(j, k)
          if (cls(t) == 0) then
            cls(t) = k
          else if (cls(t) /= k) then
            if (mdl%nsc(k) /= mdl%nsc(cls(t))) error stop 'ed3_setup: a species belongs to two classes with different species'
            if (any(mdl%spc(1:mdl%nsc(k), k) /= mdl%spc(1:mdl%nsc(k), cls(t)))) &
              error stop 'ed3_setup: a species belongs to two classes with different species'
          end if
        end do
      end do
      do s = 1, ns
        if (cls(s) == 0) then; dsc(:, s) = dsp(:, s); cycle; end if
        k = cls(s); dsc(:, s) = 0.0_dp
        do j = 1, mdl%nsc(k); dsc(:, s) = dsc(:, s) + mdl%conc(j, k) * dsp(:, mdl%spc(j, k)); end do
      end do
    end subroutine metric_scale
  end subroutine ed3_setup

  !> the scale dt_s of the metric for orbital l and species s (D_c when the setup gave none)
  pure real(dp) function ed3_scale(ed, l, s) result(dt)
    type(ed3_t), intent(in) :: ed
    integer, intent(in) :: l, s
    if (allocated(ed%dt)) then
      dt = ed%dt(l, s)
    else
      dt = ed%dc(l)
    end if
  end function ed3_scale

  subroutine ed3_dump_begin(u, imz, steps)
    integer, intent(in) :: u, steps
    real(dp), intent(in) :: imz
    cd_unit = u; cd_imz = imz; cd_steps = steps
  end subroutine ed3_dump_begin

  subroutine ed3_dump_end()
    cd_unit = 0
  end subroutine ed3_dump_end

  !> extreme Ritz values of O' = K'(1) - K'(0) (K' is linear in E) after nst Hermitian Lanczos steps from |a>, with the projection
  !> onto the symmetric subspace; no reorthogonalisation (the extremes converge first)
  subroutine oprime_extremes(op, wk, ed, nst, lmin, lmax)
    type(augcls_op), intent(in) :: op
    type(ed3_work_t), intent(inout) :: wk
    type(ed3_t), intent(in) :: ed
    integer, intent(in) :: nst
    real(dp), intent(out) :: lmin, lmax
    complex(dp) :: e1(9, ed%ns), u1(9, ed%ns), q1(9, ed%ns), e0(9, ed%ns), u0(9, ed%ns), q0(9, ed%ns)
    complex(dp), allocatable :: q(:), qp(:), w(:), w0(:)
    real(dp) :: al(nst), be(nst), bet, hn
    integer :: k, n, info
    call ed3_coefs(ed, (1.0_dp, 0.0_dp), e1, u1, q1); call ed3_coefs(ed, (0.0_dp, 0.0_dp), e0, u0, q0)
    allocate (q(size(wk%av)), qp(size(wk%av)), w(size(wk%av)), w0(size(wk%av)))
    q = wk%av / sqrt(sum(abs(wk%av)**2)); qp = (0.0_dp, 0.0_dp); bet = 0.0_dp; n = 0
    do k = 1, nst
      call ed3_kmul(op, wk, e1, u1, q1, q, w); call ed3_kmul(op, wk, e0, u0, q0, q, w0)
      w = w - w0
      hn = sqrt(sum(abs(w)**2))
      al(k) = real(dot_product(q, w), dp); n = k
      w = w - al(k) * q - bet * qp
      if (ed_project) call augcls_project_c(op, w)   ! after the recurrence, as in chain: rounding outside V grows there
      bet = sqrt(sum(abs(w)**2)); be(k) = bet
      if (bet <= 1.0e-8_dp * hn) exit          ! the Krylov space is complete: going on would build on rounding noise
      qp = q; q = w / bet
    end do
    call dsterf(n, al, be, info)
    lmin = al(1); lmax = al(n)
    if (info /= 0) then; lmin = -1.0_dp; lmax = -1.0_dp; end if
  end subroutine oprime_extremes

  !> species coefficients of K'(z)
  pure subroutine ed3_coefs(ed, z, et, uu, qt)
    type(ed3_t), intent(in) :: ed
    complex(dp), intent(in) :: z
    complex(dp), intent(out) :: et(:, :), uu(:, :), qt(:, :)
    complex(dp) :: eps
    integer :: l, s
    do s = 1, ed%ns
      do l = 1, 9
        eps = z - ed%enu(l, s)
        et(l, s) = ed3_scale(ed, l, s) / ed%del(l, s) * eps
        uu(l, s) = ed%o(l, s) * eps
        qt(l, s) = ed%del(l, s) / ed3_scale(ed, l, s) * (ed%o(l, s) - ed%p(l, s) * eps)
      end do
    end do
  end subroutine ed3_coefs

  !> y = K' x = et x - h'x + u h'x + h'(u x - Qt h'x); two applications of S'.  x and y must differ from wk%t1 .. wk%t4.
  subroutine ed3_kmul(op, wk, et, uu, qt, x, y)
    type(augcls_op), intent(in) :: op
    type(ed3_work_t), intent(inout) :: wk
    complex(dp), intent(in) :: et(:, :), uu(:, :), qt(:, :), x(:)
    complex(dp), intent(out) :: y(:)
    integer :: i
    call augcls_hp_c(op, x, wk%t1)
    call augcls_rand_c(op, qt, wk%t1, wk%t2)
    call augcls_rand_c(op, uu, x, wk%t3)
    if (chain_vec_par) then               ! element-wise loops: parallel inside a thread team (asr_chain::chain_vec_par)
      !$omp parallel do
      do i = 1, size(y)
        wk%t3(i) = wk%t3(i) - wk%t2(i)
      end do
      !$omp end parallel do
    else
      wk%t3 = wk%t3 - wk%t2
    end if
    call augcls_hp_c(op, wk%t3, wk%t4)
    call augcls_rand_c(op, et, x, y)
    call augcls_rand_c(op, uu, wk%t1, wk%t2)
    if (chain_vec_par) then
      !$omp parallel do
      do i = 1, size(y)
        y(i) = y(i) - wk%t1(i) + wk%t2(i) + wk%t4(i)
      end do
      !$omp end parallel do
    else
      y = y - wk%t1 + wk%t2 + wk%t4
    end if
  end subroutine ed3_kmul

  !> start vectors of the orbital iv = 9 (node - 1) + l0 (node 1 is the start node): |u>, |v> = h'|u> / t, |a> = t |u> + o_c |v>,
  !> with t = |T| on the start site (t = 1 for ed3_metric 'central').  These are T h|u> and T (1 + o h)|u> of the unscaled
  !> problem, so q0, q1, q2 do not depend on the metric.  The operator builds |v>, so it is in the normalised orbit coordinates
  !> of the reduced basis.
  subroutine ed3_start(op, wk, ed, iv)
    type(augcls_op), intent(in) :: op
    type(ed3_work_t), intent(inout) :: wk
    type(ed3_t), intent(in) :: ed
    integer, intent(in) :: iv
    real(dp) :: t
    t = sqrt(ed3_scale(ed, iv, ed%central) / ed%del(iv, ed%central))   ! |T| on the start site (1 for ed3_metric 'central')
    wk%s0 = (0.0_dp, 0.0_dp); wk%s0(iv) = (1.0_dp, 0.0_dp)
    call augcls_hp_c(op, wk%s0, wk%vv)
    if (ed_project) call augcls_project_c(op, wk%vv)
    wk%vv = wk%vv / t                                       ! T h e = h' e / t and T (1 + o h) e = t e + o h' e / t
    wk%av = t * wk%s0 + ed%o(iv, ed%central) * wk%vv
    wk%nv = sqrt(real(sum(wk%vv * wk%vv), dp)); wk%na = sqrt(real(sum(wk%av * wk%av), dp))
    if (wk%nv < 1.0e-14_dp .or. wk%na < 1.0e-14_dp) error stop 'ed3_start: zero start vector'
  end subroutine ed3_start

  !> One complex-symmetric Lanczos chain on H_eff = z - K' from wk%u (wk%u^T wk%u = 1): g = <start| (z - H_eff)^-1 |start> and
  !> f = <tv| (z - H_eff)^-1 |start>, with the tail of cf_species.  tnorm = |tv| sets the scale of the depth test on f.
  subroutine chain(op, wk, et, uu, qt, z, nlev, tnorm, g, f, m, dump, cw)
    type(augcls_op), intent(in) :: op
    type(ed3_work_t), intent(inout) :: wk
    complex(dp), intent(in) :: et(:, :), uu(:, :), qt(:, :), z
    integer, intent(in) :: nlev
    real(dp), intent(in) :: tnorm
    complex(dp), intent(out) :: g, f
    integer, intent(out) :: m
    character(len=*), intent(in), optional :: dump     !! chain dump: run to cd_steps, write with this header (see cd_unit)
    complex(dp), intent(in), optional :: cw(3)         !! window rule: energy share cw(1) g + cw(2) f, charge share cw(3) g
    complex(dp), allocatable :: a(:), b(:), c(:)
    complex(dp) :: gtry, ftry, gprev, fprev, ak, bk, he(win_n), hq(win_n)
    real(dp), allocatable :: un(:)
    integer :: k, i, kc, nh
    logical :: closed, dmp, win, wstop
    dmp = present(dump)
    win = .false.
    if (present(cw)) win = ed3_chain_tol > 0.0_dp .and. .not. dmp
    nh = 0; wstop = .false.
    kc = nlev
    if (dmp) then; kc = max(nlev, cd_steps); allocate (un(kc + 1)); end if   ! full depth, no stop
    allocate (a(kc), b(kc), c(kc))
    a = (0.0_dp, 0.0_dp); b = (0.0_dp, 0.0_dp); c = (0.0_dp, 0.0_dp)
    gprev = (0.0_dp, 0.0_dp); fprev = (0.0_dp, 0.0_dp)
    wk%up = (0.0_dp, 0.0_dp); m = 0; closed = .false.
    do k = 1, kc
      c(k) = sum(wk%tv * wk%u)
      if (dmp) un(k) = sqrt(sum(abs(wk%u)**2))
      call ed3_kmul(op, wk, et, uu, qt, wk%u, wk%w)
      if (chain_vec_par) then
        !$omp parallel do
        do i = 1, size(wk%w)
          wk%w(i) = z * wk%u(i) - wk%w(i)
        end do
        !$omp end parallel do
      else
        wk%w = z * wk%u - wk%w
      end if
      a(k) = sum(wk%u * wk%w)
      m = k
      if (k == kc .and. .not. dmp) exit                    ! a dump finishes the last step: it writes ||u_kc+1||
      if (win) then
        if (k >= win_m0 - win_len .and. mod(k, win_step) == 0) then
          call galerkin_gf(a, b, c, k, z, gtry, ftry)
          call window_push(he, hq, nh, cw(1) * gtry + cw(2) * ftry, cw(3) * gtry)
          if (k >= win_m0 .and. window_ok(he, hq, nh)) then; wstop = .true.; exit; end if
        end if
      else if (ed_depth_tol > 0.0_dp .and. k >= 8 .and. mod(k, 4) == 0 .and. .not. dmp) then
        call cf_species(a, b, c, k, z, gtry, ftry)
        if (k > 8) then
          if (abs(gtry - gprev) <= ed_depth_tol * abs(gtry) .and. &
              abs(ftry - fprev) <= ed_depth_tol * max(abs(ftry), tnorm * abs(gtry))) exit
        end if
        gprev = gtry; fprev = ftry
      end if
      ak = a(k); bk = (0.0_dp, 0.0_dp); if (k > 1) bk = b(k - 1)
      if (chain_vec_par) then
        !$omp parallel do
        do i = 1, size(wk%w)              ! the same operations per element as w = w - a u, then w = w - b up
          wk%w(i) = wk%w(i) - ak * wk%u(i)
          if (k > 1) wk%w(i) = wk%w(i) - bk * wk%up(i)
        end do
        !$omp end parallel do
      else
        wk%w = wk%w - ak * wk%u
        if (k > 1) wk%w = wk%w - bk * wk%up
      end if
      if (ed_project) call augcls_project_c(op, wk%w)        ! rounding leaves the symmetric subspace and is amplified there
      b(k) = sqrt(sum(wk%w * wk%w))
      if (abs(b(k)) < 1.0e-12_dp) then; closed = .true.; exit; end if
      bk = b(k)
      if (chain_vec_par) then
        !$omp parallel do
        do i = 1, size(wk%w)
          wk%up(i) = wk%u(i)
          wk%u(i) = wk%w(i) / bk
        end do
        !$omp end parallel do
      else
        wk%up = wk%u
        wk%u = wk%w / bk
      end if
    end do
    if (dmp) then
      if (.not. closed) un(m + 1) = sqrt(sum(abs(wk%u)**2))
      !$omp critical (ed3_chain_dump)
      write (cd_unit, '(a)') trim(dump)
      do k = 1, m
        write (cd_unit, '(i5,6es24.15,es16.8)') k, a(k), b(k), c(k), un(k)
      end do
      if (.not. closed) write (cd_unit, '(i5,es16.8)') m + 1, un(m + 1)
      !$omp end critical (ed3_chain_dump)
      if (m > nlev) then; m = nlev; closed = .false.; end if    ! the value at the normal depth (a full-depth chain)
    end if
    !$omp atomic
    ed_nchain = ed_nchain + 1
    !$omp atomic
    ed_nlev = ed_nlev + m
    if (wstop) then
      !$omp atomic
      ed3_nwin = ed3_nwin + 1
    else if (win .and. .not. closed) then
      !$omp atomic
      ed3_ncap = ed3_ncap + 1
    end if
    if (closed) then
      call cf_closed(a, b, c, m, z, g, f)
    else
      call cf_species(a, b, c, m, z, g, f)
      call chain_rho_record()
    end if
  end subroutine chain

  !> Off-site elements of the physical Green function for the Bloch spectral function (asr_spectral, route ed3; derivation in
  !> manual/src/theory/spectral.md).  The sphere-resolved Green function of the generalised problem is
  !>   G = (1 + o h) K^-1 (1 + h o) + (p^gamma)^1/2 h K^-1 h (p^gamma)^1/2,
  !> whose on-site diagonal is the sphere density q0 + p^gamma q2 of ed3_blocks.  With K^-1 = T K'^-1 T and T h = h' T^-1:
  !>   G_{0L, R L'} = <a| K'^-1 |A_R> + (p^gamma_c)^1/2 <v| K'^-1 |V_R>,
  !>   A_R = [T_R] |R L'> + h' [o_R / T_R] |R L'>,   V_R = h' [(p^gamma_R)^1/2 / T_R] |R L'>,
  !> with |a>, |v> of ed3_start and [f] the dressing of a species factor f on the target site in augmented space (twa, twb, twg:
  !> asr_spectral::spectral_dressing_f).  K'^-1 |a> and K'^-1 |v> come from the two chains of ed3_blocks: one complex-symmetric
  !> Lanczos chain from each start, x = |start| sum_k pv_k u_k (cf_species).  The projections need u_k and h' u_k on the target
  !> nodes; ed3_kmul forms h' u_k anyway (wk%t1).  iv: the start orbital (node 1).  gp(L', t): the element per target t;
  !> gp4: the same with the chains cut four steps earlier.  No stopping rule: every chain runs nlev steps.
  subroutine ed3_green_proj(op, wk, ed, z, iv, nlev, tnode, tgop, twa, twb, twg, gp, gp4)
    type(augcls_op), intent(in) :: op
    type(ed3_work_t), intent(inout) :: wk
    type(ed3_t), intent(in) :: ed
    complex(dp), intent(in) :: z
    integer, intent(in) :: iv, nlev, tnode(:, :), tgop(:, :)
    real(dp), intent(in) :: twa(:, :, :), twb(:, :, :), twg(:, :, :)   !! (9, local states, targets)
    complex(dp), intent(out) :: gp(:, :), gp4(:, :)
    complex(dp) :: et(9, ed%ns), uu(9, ed%ns), qt(9, ed%ns)
    complex(dp), allocatable :: gv(:, :), gv4(:, :)
    real(dp) :: pg
    integer :: c
    c = ed%central
    call ed3_coefs(ed, z, et, uu, qt)
    call ed3_start(op, wk, ed, iv)
    pg = sqrt(max(ed%p(iv, c) - ed%o(iv, c)**2, 0.0_dp))      ! (p^gamma_c)^1/2 of the start orbital
    allocate (gv(size(gp, 1), size(gp, 2)), gv4(size(gp, 1), size(gp, 2)))
    wk%u = wk%av / wk%na
    call proj_chain(wk%na, .true., gp, gp4)
    wk%u = wk%vv / wk%nv
    call proj_chain(wk%nv, .false., gv, gv4)
    gp = gp + pg * gv; gp4 = gp4 + pg * gv4
  contains
    !> one chain from wk%u (norm nrm of the unnormalised start); with_u: project u_k with twa and h' u_k with twb (chain from
    !> |a>), else h' u_k with twg (chain from |v>)
    subroutine proj_chain(nrm, with_u, g, g4)
      real(dp), intent(in) :: nrm
      logical, intent(in) :: with_u
      complex(dp), intent(out) :: g(:, :), g4(:, :)
      complex(dp), allocatable :: cpr(:, :, :)
      complex(dp) :: a(nlev), b(nlev), cz(nlev), pv(nlev), gg, ff, amp(9)
      integer :: k, l, t, ks, m, m4, nt
      logical :: closed
      nt = size(tnode, 2)
      allocate (cpr(nlev, 9, nt)); cpr = (0.0_dp, 0.0_dp)
      a = 0.0_dp; b = 0.0_dp; cz = 0.0_dp; m = 0; closed = .false.
      wk%up = (0.0_dp, 0.0_dp)
      do k = 1, nlev
        call ed3_kmul(op, wk, et, uu, qt, wk%u, wk%w)       ! wk%t1 = h' u_k
        do t = 1, nt
          do ks = 1, size(tnode, 1)
            if (tnode(ks, t) == 0) cycle
            if (with_u) then
              amp = augcls_amp_c(op, wk%u, tnode(ks, t), tgop(ks, t))
              cpr(k, :, t) = cpr(k, :, t) + twa(:, ks, t) * amp
              amp = augcls_amp_c(op, wk%t1, tnode(ks, t), tgop(ks, t))
              cpr(k, :, t) = cpr(k, :, t) + twb(:, ks, t) * amp
            else
              amp = augcls_amp_c(op, wk%t1, tnode(ks, t), tgop(ks, t))
              cpr(k, :, t) = cpr(k, :, t) + twg(:, ks, t) * amp
            end if
          end do
        end do
        wk%w = z * wk%u - wk%w
        a(k) = sum(wk%u * wk%w)
        m = k
        if (k == nlev) exit
        wk%w = wk%w - a(k) * wk%u
        if (k > 1) wk%w = wk%w - b(k - 1) * wk%up
        if (ed_project) call augcls_project_c(op, wk%w)
        b(k) = sqrt(sum(wk%w * wk%w))
        if (abs(b(k)) < 1.0e-12_dp) then; closed = .true.; exit; end if
        wk%up = wk%u
        wk%u = wk%w / b(k)
      end do
      !$omp atomic
      ed_nchain = ed_nchain + 1
      !$omp atomic
      ed_nlev = ed_nlev + m
      if (closed) then
        call cf_species(a, b, cz, m, z, gg, ff, tail_in='none', pv=pv)
      else
        call cf_species(a, b, cz, m, z, gg, ff, pv=pv)
      end if
      do t = 1, nt
        do l = 1, 9; g(l, t) = nrm * sum(cpr(1:m, l, t) * pv(1:m)); end do
      end do
      m4 = max(1, m - 4)
      call cf_species(a, b, cz, m4, z, gg, ff, pv=pv)
      do t = 1, nt
        do l = 1, 9; g4(l, t) = nrm * sum(cpr(1:m4, l, t) * pv(1:m4)); end do
      end do
    end subroutine proj_chain
  end subroutine ed3_green_proj

  !> Galerkin values of a chain at depth m, without a tail: y = (z - T_m)^-1 e_1 with T_m the tridiagonal a(1:m), b(1:m-1);
  !> g = y_1, f = sum_k c_k y_k (Thomas algorithm, O(m))
  pure subroutine galerkin_gf(a, b, c, m, z, g, f)
    complex(dp), intent(in) :: a(:), b(:), c(:), z
    integer, intent(in) :: m
    complex(dp), intent(out) :: g, f
    complex(dp) :: cq(m), rq(m), y(m), den
    integer :: i
    den = z - a(1)
    cq(1) = (0.0_dp, 0.0_dp); if (m > 1) cq(1) = -b(1) / den
    rq(1) = 1.0_dp / den
    do i = 2, m
      den = (z - a(i)) + b(i - 1) * cq(i - 1)
      cq(i) = (0.0_dp, 0.0_dp); if (i < m) cq(i) = -b(i) / den
      rq(i) = b(i - 1) * rq(i - 1) / den
    end do
    y(m) = rq(m)
    do i = m - 1, 1, -1
      y(i) = rq(i) - cq(i) * y(i + 1)
    end do
    g = y(1); f = sum(c(1:m) * y)
  end subroutine galerkin_gf

  !> window rule: append the energy and charge shares of the newest check (the oldest drops out after win_n)
  pure subroutine window_push(he, hq, nh, xe, xq)
    complex(dp), intent(inout) :: he(win_n), hq(win_n)
    integer, intent(inout) :: nh
    complex(dp), intent(in) :: xe, xq
    if (nh == win_n) then
      he(1:win_n - 1) = he(2:win_n); hq(1:win_n - 1) = hq(2:win_n)
    else
      nh = nh + 1
    end if
    he(nh) = xe; hq(nh) = xq
  end subroutine window_push

  !> window rule: every share of the window lies within chain_tol / 2 of the newest (|.| / pi bounds the change of -Im(.) / pi)
  pure logical function window_ok(he, hq, nh)
    complex(dp), intent(in) :: he(win_n), hq(win_n)
    integer, intent(in) :: nh
    real(dp), parameter :: pi = 3.14159265358979323846_dp
    window_ok = .false.
    if (nh < win_n) return
    window_ok = maxval(abs(he(1:win_n - 1) - he(win_n))) / pi <= 0.5_dp * ed3_chain_tol .and. &
                maxval(abs(hq(1:win_n - 1) - hq(win_n))) / pi <= 0.5_dp * ed3_chain_tol
  end function window_ok

  !> the chain closed (the Krylov space is exhausted): the fraction is exact, no tail
  pure subroutine cf_closed(a, b, c, m, z, g, f)
    complex(dp), intent(in) :: a(:), b(:), c(:), z
    integer, intent(in) :: m
    complex(dp), intent(out) :: g, f
    complex(dp) :: gt(m), prod
    integer :: j, k
    gt(m) = 1.0_dp / (z - a(m))
    do j = m - 1, 1, -1
      gt(j) = 1.0_dp / (z - a(j) - b(j)**2 * gt(j + 1))
    end do
    g = gt(1)
    f = (0.0_dp, 0.0_dp); prod = gt(1)
    do k = 1, m
      f = f + c(k) * prod
      if (k < m) prod = prod * b(k) * gt(k + 1)
    end do
  end subroutine cf_closed

  !> The central blocks at z for the start vectors of ed3_start, from nlev steps of each chain, in the form of bands_core:
  !>   bk(0) = G_11,  bk(1) = (hG)_11,  bk(2) = (hGh)_11,  bk(3) = q1 from the |a> chain - q1 from the |v> chain (0 when exact),
  !> so that q0 = bk(0) + 2 o bk(1) + o^2 bk(2), q1 = bk(1) + o bk(2), q2 = bk(2).  iv is the start component, op carries
  !> ed3_setup's parameters with the start site frozen to the central species.
  subroutine ed3_blocks(op, wk, ed, z, iv, nlev, bk, sw)
    type(augcls_op), intent(in) :: op
    type(ed3_work_t), intent(inout) :: wk
    type(ed3_t), intent(in) :: ed
    complex(dp), intent(in) :: z
    integer, intent(in) :: iv, nlev
    complex(dp), intent(out) :: bk(0:3)
    complex(dp), intent(in), optional :: sw(4)       !! window rule: (W w_j, E_nu - E_F, p^gamma, e) of the node (see ed3_chain_tol)
    complex(dp) :: et(9, ed%ns), uu(9, ed%ns), qt(9, ed%ns), gt, fm, q0, q1a, q1b, q2, cwa(3), cwv(3)
    real(dp) :: oc, lmin, lmax
    integer :: m
    character(len=200) :: hd
    oc = ed%o(iv, ed%central)
    call ed3_coefs(ed, z, et, uu, qt)
    if (trim(ed_tail) == 'exact') then
      call exact_blocks()
      return
    end if
    if (cd_unit /= 0 .and. aimag(z) < cd_imz) then              ! chain dump (diagnostic)
      call oprime_extremes(op, wk, ed, 150, lmin, lmax)
      !$omp critical (ed3_chain_dump)
      write (cd_unit, '(a,4i5,2es16.8)') '# oprime', cd_tag, iv, lmin, lmax
      !$omp end critical (ed3_chain_dump)
      write (hd, '(a,4i5,a,2i5,2es24.15,2es24.15)') '# chain', cd_tag, iv, '  a', nlev, max(nlev, cd_steps), z, wk%na, oc
      wk%u = wk%av / wk%na; wk%tv = wk%vv
      call chain(op, wk, et, uu, qt, z, nlev, wk%nv, gt, fm, m, dump=hd)
      q0 = wk%na**2 * gt; q1a = wk%na * fm
      write (hd, '(a,4i5,a,2i5,2es24.15,2es24.15)') '# chain', cd_tag, iv, '  v', nlev, max(nlev, cd_steps), z, wk%nv, oc
      wk%u = wk%vv / wk%nv; wk%tv = wk%av
      call chain(op, wk, et, uu, qt, z, nlev, wk%na, gt, fm, m, dump=hd)
    else if (present(sw) .and. ed3_chain_tol > 0.0_dp) then
      ! the a chain carries q0 and half of q1, the v chain q2 and the other half
      cwa = [sw(4) * sw(1) * sw(2) * wk%na**2, 0.5_dp * sw(4) * sw(1) * wk%na, sw(1) * wk%na**2]
      cwv = [sw(4) * sw(1) * sw(2) * sw(3) * wk%nv**2, 0.5_dp * sw(4) * sw(1) * wk%nv, sw(1) * sw(3) * wk%nv**2]
      wk%u = wk%av / wk%na; wk%tv = wk%vv
      call chain(op, wk, et, uu, qt, z, nlev, wk%nv, gt, fm, m, cw=cwa)
      q0 = wk%na**2 * gt; q1a = wk%na * fm
      wk%u = wk%vv / wk%nv; wk%tv = wk%av
      call chain(op, wk, et, uu, qt, z, nlev, wk%na, gt, fm, m, cw=cwv)
    else
      wk%u = wk%av / wk%na; wk%tv = wk%vv
      call chain(op, wk, et, uu, qt, z, nlev, wk%nv, gt, fm, m)
      q0 = wk%na**2 * gt; q1a = wk%na * fm
      wk%u = wk%vv / wk%nv; wk%tv = wk%av
      call chain(op, wk, et, uu, qt, z, nlev, wk%na, gt, fm, m)
    end if
    q2 = wk%nv**2 * gt; q1b = wk%nv * fm
    fm = 0.5_dp * (q1a + q1b)
    bk(2) = q2
    bk(1) = fm - oc * q2
    bk(0) = q0 - 2.0_dp * oc * fm + oc**2 * q2
    bk(3) = q1a - q1b
  contains
    subroutine exact_blocks()
      complex(dp), allocatable :: x(:), y(:)
      real(dp) :: r1, r2, as
      allocate (x(size(wk%av)), y(size(wk%av)))
      call gmres_solve(op, wk, et, uu, qt, wk%av, x, r1)
      call gmres_solve(op, wk, et, uu, qt, wk%vv, y, r2)
      q0 = sum(wk%av * x); q1a = sum(wk%vv * x); q1b = sum(wk%av * y); q2 = sum(wk%vv * y)
      fm = 0.5_dp * (q1a + q1b)
      bk(2) = q2
      bk(1) = fm - oc * q2
      bk(0) = q0 - 2.0_dp * oc * fm + oc**2 * q2
      bk(3) = q1a - q1b
      as = abs(bk(3)) / max(sqrt(abs(q0) * abs(q2)), tiny(1.0_dp))
      !$omp critical (ed3_exact_stats)
      ex_asymmax = max(ex_asymmax, as)
      ex_leakmax = max(ex_leakmax, augcls_leak_c(op, x), augcls_leak_c(op, y))
      !$omp end critical (ed3_exact_stats)
    end subroutine exact_blocks
  end subroutine ed3_blocks

  subroutine ex_reset()
    ex_nsolve = 0; ex_nmv = 0; ex_nfail = 0; ex_resmax = 0.0_dp; ex_leakmax = 0.0_dp; ex_asymmax = 0.0_dp
  end subroutine ex_reset

  !> x = K'^-1 rhs by GMRES(ex_m) (restart 300: near the real axis a restart of 100 stalls on B2 CuZn) with modified Gram-Schmidt (two passes) and complex Givens rotations.  Each restart
  !> recomputes the true residual; the solve stops when it is below ex_tol |rhs| or after ex_maxmv products.  rel: the final
  !> true relative residual.
  subroutine gmres_solve(op, wk, et, uu, qt, rhs, x, rel)
    type(augcls_op), intent(in) :: op
    type(ed3_work_t), intent(inout) :: wk
    complex(dp), intent(in) :: et(:, :), uu(:, :), qt(:, :), rhs(:)
    complex(dp), intent(out) :: x(:)
    real(dp), intent(out) :: rel
    complex(dp), allocatable :: v(:, :), r(:), w(:), h(:, :), sn(:), g(:), yk(:)
    complex(dp) :: t, hc
    real(dp), allocatable :: c(:)
    real(dp) :: bnorm, beta, den, hk0, hn, beta_old
    logical :: brk
    integer :: n, j, i, k, nmv, pass
    n = size(rhs)
    allocate (v(n, ex_m + 1), r(n), w(n), h(ex_m + 1, ex_m), sn(ex_m), g(ex_m + 1), yk(ex_m), c(ex_m))
    x = (0.0_dp, 0.0_dp); r = rhs; nmv = 0
    bnorm = sqrt(sum(abs(rhs)**2)); beta = bnorm
    c = 0.0_dp; sn = (0.0_dp, 0.0_dp)
    do while (beta > ex_tol * bnorm .and. nmv < ex_maxmv)
      v(:, 1) = r / beta; g = (0.0_dp, 0.0_dp); g(1) = beta; h = (0.0_dp, 0.0_dp)
      k = 0
      do j = 1, ex_m
        call ed3_kmul(op, wk, et, uu, qt, v(:, j), w); nmv = nmv + 1
        hk0 = sqrt(sum(abs(w)**2))
        do pass = 1, 2
          do i = 1, j
            t = dot_product(v(:, i), w)
            h(i, j) = h(i, j) + t
            w = w - t * v(:, i)
          end do
        end do
        if (ed_project) call augcls_project_c(op, w)          ! K' keeps the symmetric subspace; rounding does not
        hn = sqrt(sum(abs(w)**2))
        brk = hn <= 1.0e-13_dp * hk0                           ! the Krylov space is complete: the solution lies in it
        h(j + 1, j) = merge(0.0_dp, hn, brk)
        do i = 1, j - 1                                      ! previous rotations on column j
          hc = c(i) * h(i, j) + sn(i) * h(i + 1, j)
          h(i + 1, j) = -conjg(sn(i)) * h(i, j) + c(i) * h(i + 1, j)
          h(i, j) = hc
        end do
        den = sqrt(abs(h(j, j))**2 + abs(h(j + 1, j))**2)
        if (den == 0.0_dp) exit                              ! singular projected matrix: keep the first j - 1 columns
        if (abs(h(j, j)) == 0.0_dp) then
          c(j) = 0.0_dp; sn(j) = (1.0_dp, 0.0_dp)
        else
          c(j) = abs(h(j, j)) / den; sn(j) = h(j, j) / abs(h(j, j)) * conjg(h(j + 1, j)) / den
        end if
        h(j, j) = c(j) * h(j, j) + sn(j) * h(j + 1, j); h(j + 1, j) = (0.0_dp, 0.0_dp)
        g(j + 1) = -conjg(sn(j)) * g(j); g(j) = c(j) * g(j)
        k = j
        if (brk .or. abs(g(j + 1)) <= 0.5_dp * ex_tol * bnorm .or. nmv >= ex_maxmv) exit
        v(:, j + 1) = w / hn
      end do
      if (k == 0) exit                                       ! no progress possible
      do i = k, 1, -1                                        ! back substitution
        yk(i) = (g(i) - sum(h(i, i + 1:k) * yk(i + 1:k))) / h(i, i)
      end do
      do i = 1, k
        x = x + yk(i) * v(:, i)
      end do
      call ed3_kmul(op, wk, et, uu, qt, x, w); nmv = nmv + 1
      r = rhs - w
      beta_old = beta
      beta = sqrt(sum(abs(r)**2))
      if (beta /= beta .or. beta >= beta_old) exit           ! NaN or no progress over a whole cycle: report it as failed
    end do
    rel = beta / bnorm
    if (rel /= rel) rel = huge(1.0_dp)
    !$omp atomic
    ex_nsolve = ex_nsolve + 1
    !$omp atomic
    ex_nmv = ex_nmv + nmv
    !$omp critical (ed3_exact_stats)
    ex_resmax = max(ex_resmax, rel)
    if (rel > ex_tol) ex_nfail = ex_nfail + 1
    !$omp end critical (ed3_exact_stats)
  end subroutine gmres_solve

  !> ed3_blocks for a block of energies zs(1:nb) in lock step (asr_augblk).  ws holds the start vectors of ed3_start, bw the block
  !> work space (bw%nb >= nb); bk(0:3, j) as ed3_blocks at zs(j).
  subroutine ed3_blocks_blk(op, ws, bw, ed, zs, iv, nlev, bk, sw)
    type(augcls_op), intent(in) :: op
    type(ed3_work_t), intent(in) :: ws
    type(blk_work_t), intent(inout) :: bw
    type(ed3_t), intent(in) :: ed
    complex(dp), intent(in) :: zs(:)
    integer, intent(in) :: iv, nlev
    complex(dp), intent(out) :: bk(0:, :)
    complex(dp), intent(in), optional :: sw(:, :)    !! window rule: sw(1:4, j) of energy zs(j) as in ed3_blocks
    real(dp) :: cf(9, ed%ns, 6), oc
    complex(dp), allocatable :: cwa(:, :), cwv(:, :)
    complex(dp) :: gt(size(zs)), fm(size(zs)), q0(size(zs)), q1a(size(zs)), q1b(size(zs)), q2(size(zs))
    integer :: l, s, nb
    nb = size(zs)
    if (bw%nb < nb) error stop 'ed3_blocks_blk: block work space too small'
    oc = ed%o(iv, ed%central)
    do s = 1, ed%ns                                   ! et = z ea + eb, u = z ua + ub, Qt = z qa + qb (ed3_coefs)
      do l = 1, 9
        cf(l, s, 1) = ed3_scale(ed, l, s) / ed%del(l, s); cf(l, s, 2) = -cf(l, s, 1) * ed%enu(l, s)
        cf(l, s, 3) = ed%o(l, s);              cf(l, s, 4) = -ed%o(l, s) * ed%enu(l, s)
        cf(l, s, 5) = -ed%del(l, s) / ed3_scale(ed, l, s) * ed%p(l, s)
        cf(l, s, 6) = ed%del(l, s) / ed3_scale(ed, l, s) * (ed%o(l, s) + ed%p(l, s) * ed%enu(l, s))
      end do
    end do
    if (present(sw) .and. ed3_chain_tol > 0.0_dp) then
      allocate (cwa(3, nb), cwv(3, nb))
      cwa(1, :) = sw(4, 1:nb) * sw(1, 1:nb) * sw(2, 1:nb) * ws%na**2; cwa(2, :) = 0.5_dp * sw(4, 1:nb) * sw(1, 1:nb) * ws%na
      cwa(3, :) = sw(1, 1:nb) * ws%na**2
      cwv(1, :) = sw(4, 1:nb) * sw(1, 1:nb) * sw(2, 1:nb) * sw(3, 1:nb) * ws%nv**2
      cwv(2, :) = 0.5_dp * sw(4, 1:nb) * sw(1, 1:nb) * ws%nv
      cwv(3, :) = sw(1, 1:nb) * sw(3, 1:nb) * ws%nv**2
      call chain_blk(op, bw, cf, zs, nlev, ws%av / ws%na, ws%vv, ws%nv, gt, fm, cwa)
      q0 = ws%na**2 * gt; q1a = ws%na * fm
      call chain_blk(op, bw, cf, zs, nlev, ws%vv / ws%nv, ws%av, ws%na, gt, fm, cwv)
    else
      call chain_blk(op, bw, cf, zs, nlev, ws%av / ws%na, ws%vv, ws%nv, gt, fm)
      q0 = ws%na**2 * gt; q1a = ws%na * fm
      call chain_blk(op, bw, cf, zs, nlev, ws%vv / ws%nv, ws%av, ws%na, gt, fm)
    end if
    q2 = ws%nv**2 * gt; q1b = ws%nv * fm
    fm = 0.5_dp * (q1a + q1b)
    bk(2, 1:nb) = q2
    bk(1, 1:nb) = fm - oc * q2
    bk(0, 1:nb) = q0 - 2.0_dp * oc * fm + oc**2 * q2
    bk(3, 1:nb) = q1a - q1b
  end subroutine ed3_blocks_blk

  !> chain for a block of energies: every member starts from s0 (s0^T s0 = 1); g_j = <s0|(z_j - H_eff)^-1|s0>,
  !> f_j = <tv|(z_j - H_eff)^-1|s0>, depth test and closure as in chain
  subroutine chain_blk(op, bw, cf, zs, nlev, s0, tv, tnorm, g, f, cw)
    type(augcls_op), intent(in) :: op
    type(blk_work_t), intent(inout) :: bw
    real(dp), intent(in) :: cf(:, :, :), tnorm
    complex(dp), intent(in) :: zs(:), s0(:), tv(:)
    integer, intent(in) :: nlev
    complex(dp), intent(out) :: g(:), f(:)
    complex(dp), intent(in), optional :: cw(:, :)      !! window rule: cw(1:3, j) of member j (see chain)
    complex(dp) :: a(nlev, bw%nb), b(nlev, bw%nb), c(nlev, bw%nb), gtry, ftry, gprev(bw%nb), fprev(bw%nb), acc(bw%nb), zp(bw%nb)
    complex(dp) :: he(win_n, bw%nb), hq(win_n, bw%nb)
    real(dp) :: keep(bw%nb)
    integer :: k, nb, j, i, m(bw%nb), nh(bw%nb)
    logical :: act(bw%nb), closed(bw%nb), win, wstop(bw%nb)
    nb = size(zs)
    win = .false.
    if (present(cw)) win = ed3_chain_tol > 0.0_dp
    nh = 0; wstop = .false.
    zp(1:nb) = zs; zp(nb + 1:) = zs(nb)                       ! idle members pad a short block (zero rows throughout)
    a = (0.0_dp, 0.0_dp); b = (0.0_dp, 0.0_dp); c = (0.0_dp, 0.0_dp)
    gprev = (0.0_dp, 0.0_dp); fprev = (0.0_dp, 0.0_dp)
    m = nlev; closed = .false.; act = .false.; act(1:nb) = .true.
    associate (u => bw%u, up => bw%up, w => bw%w)
      do i = 1, size(u, 2); u(1:nb, i) = s0(i); u(nb + 1:, i) = (0.0_dp, 0.0_dp); end do
      up = (0.0_dp, 0.0_dp)
      do k = 1, nlev
        acc = (0.0_dp, 0.0_dp)
        do i = 1, size(u, 2); acc = acc + tv(i) * u(:, i); end do
        do j = 1, nb
          if (act(j)) c(k, j) = acc(j)
        end do
        call blk_kmul3(op, bw, cf(:, :, 1), cf(:, :, 2), cf(:, :, 3), cf(:, :, 4), cf(:, :, 5), cf(:, :, 6), zp, u, w)
        acc = (0.0_dp, 0.0_dp)
        do i = 1, size(u, 2)
          w(:, i) = zp * u(:, i) - w(:, i)
          acc = acc + u(:, i) * w(:, i)
        end do
        do j = 1, nb
          if (act(j)) then; a(k, j) = acc(j); m(j) = k; end if
        end do
        if (k == nlev) exit
        if (win) then
          if (k >= win_m0 - win_len .and. mod(k, win_step) == 0) then
            do j = 1, nb
              if (.not. act(j)) cycle
              call galerkin_gf(a(:, j), b(:, j), c(:, j), k, zs(j), gtry, ftry)
              call window_push(he(:, j), hq(:, j), nh(j), cw(1, j) * gtry + cw(2, j) * ftry, cw(3, j) * gtry)
              if (k >= win_m0 .and. window_ok(he(:, j), hq(:, j), nh(j))) then; act(j) = .false.; wstop(j) = .true.; end if
            end do
          end if
        else if (ed_depth_tol > 0.0_dp .and. k >= 8 .and. mod(k, 4) == 0) then
          do j = 1, nb
            if (.not. act(j)) cycle
            call cf_species(a(:, j), b(:, j), c(:, j), k, zs(j), gtry, ftry)
            if (k > 8) then
              if (abs(gtry - gprev(j)) <= ed_depth_tol * abs(gtry) .and. &
                  abs(ftry - fprev(j)) <= ed_depth_tol * max(abs(ftry), tnorm * abs(gtry))) act(j) = .false.
            end if
            gprev(j) = gtry; fprev(j) = ftry
          end do
        end if
        do i = 1, size(u, 2)
          w(:, i) = w(:, i) - a(k, :) * u(:, i)
          if (k > 1) w(:, i) = w(:, i) - b(k - 1, :) * up(:, i)
        end do
        if (ed_project) call blk_project(op, w)
        acc = (0.0_dp, 0.0_dp)
        do i = 1, size(w, 2); acc = acc + w(:, i) * w(:, i); end do
        do j = 1, bw%nb
          if (.not. act(j)) cycle
          b(k, j) = sqrt(acc(j))
          if (abs(b(k, j)) < 1.0e-12_dp) then; act(j) = .false.; closed(j) = .true.; end if
        end do
        if (.not. any(act)) exit
        do j = 1, bw%nb
          if (act(j)) then
            acc(j) = 1.0_dp / b(k, j); keep(j) = 1.0_dp
          else
            acc(j) = (0.0_dp, 0.0_dp); keep(j) = 0.0_dp
          end if
        end do
        do i = 1, size(u, 2)
          up(:, i) = keep * u(:, i)
          u(:, i) = acc * w(:, i)
        end do
      end do
    end associate
    do j = 1, nb
      if (closed(j)) then
        call cf_closed(a(:, j), b(:, j), c(:, j), m(j), zs(j), g(j), f(j))
      else
        call cf_species(a(:, j), b(:, j), c(:, j), m(j), zs(j), g(j), f(j))
        call chain_rho_record()
      end if
    end do
    !$omp atomic
    ed_nchain = ed_nchain + nb
    !$omp atomic
    ed_nlev = ed_nlev + sum(m(1:nb))
    if (win) then
      !$omp atomic
      ed3_nwin = ed3_nwin + count(wstop(1:nb))
      !$omp atomic
      ed3_ncap = ed3_ncap + count(.not. wstop(1:nb) .and. .not. closed(1:nb))
    end if
  end subroutine chain_blk
end module asr_ed3
