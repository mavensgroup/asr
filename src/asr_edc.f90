!> Energy-dependent ASR (AMscf form, see asr_ed) on the site-class operator asr_augcls: ordered sublattices, partial disorder
!> and multicomponent alloys.  For a central species c (start site frozen to c, one recursion per (class, species) and orbital)
!>   H(E) = [e_R(E)] + h' - h' q h',  h' = g + S',  S' = D_c^1/2 S D_c^1/2,
!>   g_s = (D_c/D_s)(C_s - E_nu,s),  q_s = o_s D_s/D_c,  e_s(E) = E - D_c (E - E_nu,s)/D_s   (s = species at R, any class),
!> and G_c(E) = <1|(E - H(E))^-1|1>.  T_R = (D_c/D_s)^1/2 is site diagonal for any species layout, so E - H(E) = T (E - H^(2)) T
!> with T = 1 on the central site holds exactly as for the binary.  The chain is the complex-symmetric Lanczos of asr_edn.
module asr_edc
  use asr_kinds, only: dp
  use asr_augcls, only: class_alloy_t, augcls_op, augcls_rand_c, augcls_project_c, augcls_amp_c
  use asr_lmto_ham, only: potpar_t, to_alpha, o_alpha
  use asr_chain, only: ed_depth_tol, ed_nchain, ed_nlev, cf_species, ed_project, chain_vec_par, ed_nres, ed_mmax, resolve_cap, &
                       resolve_next
  use asr_augblk, only: blk_work_t, blk_hamx, blk_project
  implicit none
  private
  public :: edc_setup, edc_green, edc_green_blk, edc_green_proj, edn_t, edn_work_t, edn_work_init

  integer, parameter :: orb_l(9) = [0, 1, 1, 1, 2, 2, 2, 2, 2]

  !> parameters of the central species and the chain work space (the names come from the n-species route asr_edn)
  type :: edn_t
    integer :: ns = 2, central = 1
    real(dp), allocatable :: dc(:), del(:, :), enu(:, :)    !! D_c (9); D_s, E_nu,s (9, ns)
  end type edn_t

  type :: edn_work_t
    real(dp), allocatable :: re(:), im(:), sre(:), sim(:)
    complex(dp), allocatable :: u(:), up(:), w(:), dg(:)
  end type edn_work_t

contains

  subroutine edn_work_init(wk, n)
    type(edn_work_t), intent(out) :: wk
    integer, intent(in) :: n
    allocate (wk%re(n), wk%im(n), wk%sre(n), wk%sim(n), wk%u(n), wk%up(n), wk%w(n), wk%dg(n))
  end subroutine edn_work_init

  !> Species parameters of `mdl` (9 orbitals, nsp global species; classes, concentrations and blocks already present) for the
  !> central species `central` from the gamma-representation parameters pp(1:nsp) and the screening alpha.  mdl%e = 0: the E_nu
  !> term is applied separately (complex, per energy).
  subroutine edc_setup(mdl, pp, alpha, central, ed, alsp)
    type(class_alloy_t), intent(inout) :: mdl
    type(potpar_t), intent(in) :: pp(:)
    real(dp), intent(in) :: alpha(0:2)
    integer, intent(in) :: central
    type(edn_t), intent(out) :: ed
    real(dp), intent(in), optional :: alsp(0:, :)   !! screening set of each species (its sublattice); replaces alpha
    type(potpar_t), allocatable :: q(:)
    real(dp), allocatable :: al(:, :)
    real(dp) :: o(0:2), dc, ds
    integer :: ns, s, i, ll
    ns = size(pp)
    if (ns /= mdl%nsp) error stop 'edc_setup: number of species parameters /= mdl%nsp'
    allocate (q(ns)); ed%ns = ns; ed%central = central
    allocate (ed%dc(9), ed%del(9, ns), ed%enu(9, ns))
    if (allocated(mdl%c)) deallocate (mdl%c, mdl%d, mdl%o, mdl%e)
    allocate (mdl%c(9, ns), mdl%d(9, ns), mdl%o(9, ns), mdl%e(9, ns))
    allocate (al(0:2, ns))
    if (present(alsp)) then
      if (size(alsp, 2) /= ns) error stop 'edc_setup: alsp needs one set per species'
      al = alsp(0:2, :)
    else
      al = spread(alpha, 2, ns)
    end if
    do s = 1, ns; q(s) = to_alpha(pp(s), al(:, s)); end do
    do i = 1, 9
      ll = orb_l(i)
      dc = q(central)%sqrdel(ll)**2
      ed%dc(i) = dc
      do s = 1, ns
        o = o_alpha(q(s), al(:, s))
        ds = q(s)%sqrdel(ll)**2
        mdl%c(i, s) = dc / ds * (q(s)%c(ll) - q(s)%enu(ll))
        mdl%d(i, s) = abs(q(central)%sqrdel(ll))
        mdl%o(i, s) = o(ll) * ds / dc
        mdl%e(i, s) = 0.0_dp
        ed%del(i, s) = ds; ed%enu(i, s) = q(s)%enu(ll)
      end do
    end do
  end subroutine edc_setup

  !> G_c(E) for the start component iv (9 (node-1) + l0; the start node is node 1); op carries edc_setup's parameters with the
  !> start site frozen to the central species and the start orbital set (augcls_set_start).  Optionally the chain coefficients.
  subroutine edc_green(op, wk, ed, z, iv, nlev, g, acoef, bcoef, mused)
    type(augcls_op), intent(in) :: op
    type(edn_work_t), intent(inout) :: wk
    type(edn_t), intent(in) :: ed
    complex(dp), intent(in) :: z
    integer, intent(in) :: iv, nlev
    complex(dp), intent(out) :: g
    complex(dp), intent(out), optional :: acoef(:), bcoef(:)
    integer, intent(out), optional :: mused
    complex(dp), allocatable :: a(:), b(:), cc(:)
    complex(dp) :: ep(9, ed%ns), gtry, gprev, ftmp, fa, ak, bk
    integer :: k, l, m, s, i, kt, kc
    do s = 1, ed%ns
      do l = 1, 9
        ep(l, s) = z - ed%dc(l) * (z - ed%enu(l, s)) / ed%del(l, s)
      end do
    end do
    gprev = (0.0_dp, 0.0_dp)
    wk%u = (0.0_dp, 0.0_dp); wk%up = (0.0_dp, 0.0_dp)
    wk%u(iv) = (1.0_dp, 0.0_dp)
    kc = resolve_cap(nlev); kt = nlev                       ! target depth (resolution depth: asr_chain::resolve_next)
    if (present(acoef)) kc = nlev                           ! the ef_scan dump keeps nlev coefficients
    allocate (a(kc), b(kc), cc(kc))
    a = 0.0_dp; b = 0.0_dp; cc = 0.0_dp; m = 0
    do k = 1, kc
      ! element-wise loops: parallel inside a thread team (asr_chain::chain_vec_par), the same operations per element
      if (chain_vec_par) then
        !$omp parallel do
        do i = 1, size(wk%u)
          wk%re(i) = real(wk%u(i)); wk%im(i) = aimag(wk%u(i))
        end do
        !$omp end parallel do
      else
        wk%re = real(wk%u); wk%im = aimag(wk%u)
      end if
      call op%apply(wk%re, wk%sre)
      call op%apply(wk%im, wk%sim)
      call augcls_rand_c(op, ep, wk%u, wk%dg)
      if (chain_vec_par) then
        !$omp parallel do
        do i = 1, size(wk%w)
          wk%w(i) = cmplx(wk%sre(i), wk%sim(i), dp) + wk%dg(i)
        end do
        !$omp end parallel do
      else
        wk%w = cmplx(wk%sre, wk%sim, dp) + wk%dg
      end if
      a(k) = sum(wk%u * wk%w)
      m = k
      if (k == kt) then
        kt = k; if (k < kc) kt = resolve_next(a, b, k, z, nlev)
        if (kt == k) exit
      end if
      if (ed_depth_tol > 0.0_dp .and. k >= 8 .and. mod(k, 4) == 0 .and. k < nlev) then
        call cf_species(a, b, cc, k, z, gtry, ftmp)
        if (k > 8) then
          if (abs(gtry - gprev) <= ed_depth_tol * abs(gtry)) exit
        end if
        gprev = gtry
      end if
      ak = a(k); bk = (0.0_dp, 0.0_dp); if (k > 1) bk = b(k - 1)
      if (chain_vec_par) then
        !$omp parallel do
        do i = 1, size(wk%w)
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
      if (abs(b(k)) < 1.0e-12_dp) exit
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
    !$omp atomic
    ed_nchain = ed_nchain + 1
    !$omp atomic
    ed_nlev = ed_nlev + m
    if (m > nlev) then
      !$omp atomic
      ed_nres = ed_nres + 1
      !$omp atomic
      ed_mmax = max(ed_mmax, m)
    end if
    call cf_species(a, b, cc, m, z, g, fa)
    if (present(acoef)) acoef(1:m) = a(1:m)
    if (present(bcoef)) bcoef(1:m) = b(1:m)
    if (present(mused)) mused = m
  end subroutine edc_green

  !> G_c(E) of the start component iv as edc_green, and its projections on target vectors (asr_spectral; manual/src/theory/spectral.md,
  !> single frozen centre).  With x = (E - H(E))^-1 |iv> from the chain and its tail,
  !>     gp(l, t) = sum_k tw(l, k, t) psi_x(node k of t, l),
  !> where node k of target t is (site of t in local state k - 1, all other sites in the reference state), psi_x its amplitude in the
  !> unreduced space (augcls_amp_c, links tnode / tgop of build_augcls_operator) and tw(l, k, t) the dressing weight of the state:
  !> sum_s x_s T_s(l) phi_{k-1}(s) with the scaling T_s(l) = (D_c / D_s)^1/2 of the target site.  Then sum_c x_c gp is the average
  !> off-site element <G^(2)_{0 iv, t l}>.  The projections are first order in the chain residual, the on-site element g second
  !> order.  The chain runs all nlev steps (no early exit by depth_tol).  gp4: the same with the chain cut four steps earlier.
  subroutine edc_green_proj(op, wk, ed, z, iv, nlev, tnode, tgop, tw, g, gp, gp4)
    type(augcls_op), intent(in) :: op
    type(edn_work_t), intent(inout) :: wk
    type(edn_t), intent(in) :: ed
    complex(dp), intent(in) :: z
    integer, intent(in) :: iv, nlev, tnode(:, :), tgop(:, :)
    real(dp), intent(in) :: tw(:, :, :)
    complex(dp), intent(out) :: g, gp(:, :), gp4(:, :)
    complex(dp), allocatable :: cpr(:, :, :)
    complex(dp) :: ep(9, ed%ns), a(nlev), b(nlev), cc(nlev), pv(nlev), fa, g4, amp(9)
    integer :: k, l, m, s, t, ks, nt, m4
    nt = size(tnode, 2)
    allocate (cpr(nlev, 9, nt)); cpr = (0.0_dp, 0.0_dp)
    do s = 1, ed%ns
      do l = 1, 9
        ep(l, s) = z - ed%dc(l) * (z - ed%enu(l, s)) / ed%del(l, s)
      end do
    end do
    wk%u = (0.0_dp, 0.0_dp); wk%up = (0.0_dp, 0.0_dp)
    wk%u(iv) = (1.0_dp, 0.0_dp)
    a = 0.0_dp; b = 0.0_dp; cc = 0.0_dp; m = 0
    do k = 1, nlev
      do t = 1, nt                                          ! projections of u_k on the target states
        do ks = 1, size(tnode, 1)
          if (tnode(ks, t) == 0) cycle
          amp = augcls_amp_c(op, wk%u, tnode(ks, t), tgop(ks, t))
          cpr(k, :, t) = cpr(k, :, t) + tw(:, ks, t) * amp
        end do
      end do
      wk%re = real(wk%u); wk%im = aimag(wk%u)
      call op%apply(wk%re, wk%sre)
      call op%apply(wk%im, wk%sim)
      call augcls_rand_c(op, ep, wk%u, wk%dg)
      wk%w = cmplx(wk%sre, wk%sim, dp) + wk%dg
      a(k) = sum(wk%u * wk%w)
      m = k
      if (k == nlev) exit
      wk%w = wk%w - a(k) * wk%u
      if (k > 1) wk%w = wk%w - b(k - 1) * wk%up
      if (ed_project) call augcls_project_c(op, wk%w)
      b(k) = sqrt(sum(wk%w * wk%w))
      if (abs(b(k)) < 1.0e-12_dp) exit
      wk%up = wk%u
      wk%u = wk%w / b(k)
    end do
    !$omp atomic
    ed_nchain = ed_nchain + 1
    !$omp atomic
    ed_nlev = ed_nlev + m
    call cf_species(a, b, cc, m, z, g, fa, pv=pv)
    do t = 1, nt
      do l = 1, 9; gp(l, t) = sum(cpr(1:m, l, t) * pv(1:m)); end do
    end do
    m4 = max(1, m - 4)
    call cf_species(a, b, cc, m4, z, g4, fa, pv=pv)
    do t = 1, nt
      do l = 1, 9; gp4(l, t) = sum(cpr(1:m4, l, t) * pv(1:m4)); end do
    end do
  end subroutine edc_green_proj

  !> edc_green for a block of energies zs(1:nb) in lock step (asr_augblk): the same chains, one pass over the operator per step for
  !> all members.  A member leaves the block at its own depth (the test of edc_green); its rows are then zeroed and stay zero, so
  !> its fraction is that of edc_green; mused(j) is its depth.  wk%nb >= nb.
  subroutine edc_green_blk(op, wk, ed, zs, iv, nlev, g, mused)
    type(augcls_op), intent(in) :: op
    type(blk_work_t), intent(inout) :: wk
    type(edn_t), intent(in) :: ed
    complex(dp), intent(in) :: zs(:)
    integer, intent(in) :: iv, nlev
    complex(dp), intent(out) :: g(:)
    integer, intent(out), optional :: mused(:)
    real(dp) :: pa(9, ed%ns), pb(9, ed%ns)
    complex(dp), allocatable :: a(:, :), b(:, :), cc(:)
    complex(dp) :: gtry(wk%nb), gprev(wk%nb), ftmp, fa, acc(wk%nb), zp(wk%nb)
    real(dp) :: keep(wk%nb)
    integer :: k, l, s, nb, j, i, m(wk%nb), kt(wk%nb), kc
    logical :: act(wk%nb)
    kc = resolve_cap(nlev); kt = nlev                        ! target depth per member (asr_chain::resolve_next)
    allocate (a(kc, wk%nb), b(kc, wk%nb), cc(kc))
    nb = size(zs)
    if (wk%nb < nb) error stop 'edc_green_blk: block work space too small'
    zp(1:nb) = zs; zp(nb + 1:) = zs(nb)                       ! idle members pad a short block (zero rows throughout)
    do s = 1, ed%ns
      do l = 1, 9
        pa(l, s) = 1.0_dp - ed%dc(l) / ed%del(l, s)          ! e_s(z) = z - D_c (z - E_nu,s) / D_s = z pa + pb
        pb(l, s) = ed%dc(l) * ed%enu(l, s) / ed%del(l, s)
      end do
    end do
    associate (u => wk%u, up => wk%up, w => wk%w)
      u = (0.0_dp, 0.0_dp); up = (0.0_dp, 0.0_dp)
      u(1:nb, iv) = (1.0_dp, 0.0_dp)
      a = 0.0_dp; b = 0.0_dp; cc = 0.0_dp; m = nlev; gprev = (0.0_dp, 0.0_dp)
      act = .false.; act(1:nb) = .true.
      do k = 1, kc
        call blk_hamx(op, wk, pa, pb, zp, u, w)
        acc = (0.0_dp, 0.0_dp)
        do i = 1, size(u, 2); acc = acc + u(:, i) * w(:, i); end do
        do j = 1, wk%nb
          if (act(j)) then; a(k, j) = acc(j); m(j) = k; end if
        end do
        do j = 1, nb
          if (act(j) .and. k == kt(j)) then
            kt(j) = resolve_next(a(:, j), b(:, j), k, zs(j), nlev)
            if (kt(j) == k) act(j) = .false.
          end if
        end do
        if (.not. any(act)) exit
        if (ed_depth_tol > 0.0_dp .and. k >= 8 .and. mod(k, 4) == 0 .and. k < nlev) then
          do j = 1, nb
            if (.not. act(j)) cycle
            call cf_species(a(:, j), b(:, j), cc, k, zs(j), gtry(j), ftmp)
            if (k > 8) then
              if (abs(gtry(j) - gprev(j)) <= ed_depth_tol * abs(gtry(j))) act(j) = .false.
            end if
            gprev(j) = gtry(j)
          end do
        end if
        do i = 1, size(u, 2)
          w(:, i) = w(:, i) - a(k, :) * u(:, i)
          if (k > 1) w(:, i) = w(:, i) - b(k - 1, :) * up(:, i)
        end do
        if (ed_project) call blk_project(op, w)
        acc = (0.0_dp, 0.0_dp)
        do i = 1, size(w, 2); acc = acc + w(:, i) * w(:, i); end do
        do j = 1, wk%nb
          if (.not. act(j)) cycle
          b(k, j) = sqrt(acc(j))
          if (abs(b(k, j)) < 1.0e-12_dp) act(j) = .false.
        end do
        if (.not. any(act)) exit
        do j = 1, wk%nb                                       ! members that left: zero rows, they stay zero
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
      call cf_species(a(:, j), b(:, j), cc, m(j), zs(j), g(j), fa)
    end do
    !$omp atomic
    ed_nchain = ed_nchain + nb
    !$omp atomic
    ed_nlev = ed_nlev + sum(m(1:nb))
    if (any(m(1:nb) > nlev)) then
      !$omp atomic
      ed_nres = ed_nres + count(m(1:nb) > nlev)
      !$omp atomic
      ed_mmax = max(ed_mmax, maxval(m(1:nb)))
    end if
    if (present(mused)) mused(1:nb) = m
  end subroutine edc_green_blk
end module asr_edc
