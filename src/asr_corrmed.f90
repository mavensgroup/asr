!> Correlated medium of rank 1: the on-site random operators of an alloy with short-range order in a configuration basis that is
!> orthonormal in the correlated measure.
!>
!> Random alloy.  The augmented space of rank 1 has the configuration functions 1 and phi_a(k) (site k, local state a >= 1,
!> asr_augcls::augn_basis).  They are orthonormal in the product measure.  Here the measure has pair correlations
!>     S(ka, lb) = <phi_a(k) phi_b(l)>,     S(ka, kb) = delta_ab,     S(ka, lb) = C_ab(k, l)  for k /= l,
!> and <phi_a(k)> = 0, because the concentrations do not change.  The functions
!>     phit_i = sum_j (S^-1/2)_ij phi_j
!> are orthonormal again and orthogonal to 1.  They are the same functions for every lattice site R.  So the hopping stays
!> diagonal in the configuration, and the start vector (the function 1) does not change.  Only the random site operators do:
!>     X_R = xi_0 + sum_b xi_b phi_b(R),    xi_b = sum_s x_s X_s phi_b(s),
!>     <1 | phi_b(R) | phit_l> = (S^1/2)(Rb, l),
!>     <phit_k | phi_b(R) | phit_l> = [S^-1/2 M^Rb S^-1/2](k, l),    M^Rb(i, j) = <phi_i phi_b(R) phi_j>.
!> This is the Galerkin projection of the average over the correlated measure on the rank-1 functions.  For C = 0 it is the
!> rank-1 augmented space of the random alloy.
!>
!> Three-point moments.  With t_abc = <phi_a phi_b phi_c> on one site, every moment with two coinciding sites is exact:
!>     <phi_a(k) phi_c(k) phi_b(R)> = sum_d t_acd S(kd, Rb).
!> For three distinct sites i, j, k the leading order of a measure with pair interactions is used (tree closure):
!>     <phi_a(i) phi_b(j) phi_c(k)> = sum_de [ S(ia, jd) t_dbe S(je, kc)  +  the same with i and with k in the middle ].
!> It needs the pair correlations only; the error is of third order in C.
!>
!> The set F of the functions is finite: the sites that flip somewhere in the node set.  The metric is positive definite if the
!> structure factor S(q) of the given correlations is positive.  Its extreme eigenvalues measure the size of the correlations.
module asr_corrmed
  use asr_kinds, only: dp
  use asr_lapack, only: dsyev
  implicit none
  private
  public :: corr_shell_t, corr_medium_t, corr_work_t, corr_medium_build, corr_pair_moment, corr_init, corr_site, corr_fun

  !> correlation of the pairs at one distance: cab(a, b) = <phi_a(site of class k1) phi_b(site of class k2)>
  type :: corr_shell_t
    integer :: k1 = 0, k2 = 0
    real(dp) :: r = 0.0_dp
    real(dp), allocatable :: cab(:, :)
  end type corr_shell_t

  !> correlated neighbours of every graph site: nbr(e), e = ptr(i) .. ptr(i+1)-1, with the moments cab(:, :, typ(e))
  type :: corr_medium_t
    real(dp) :: tol = 1.0e-6_dp                          !! couplings below tol are dropped
    integer, allocatable :: ptr(:), nbr(:), typ(:)
    real(dp), allocatable :: cab(:, :, :)                !! cab(a, b, t): a on the site, b on the neighbour
  end type corr_medium_t

  type :: corr_work_t
    integer :: nfun = 0
    integer, allocatable :: fsite(:), pos(:), off(:)     !! sites of F; index of a graph site in fsite (0: none); first function - 1
    integer, allocatable :: nst(:), kcl(:)               !! states 1 .. nst and class of fsite(i)
    real(dp), allocatable :: sm(:, :), sh(:, :)          !! S^-1/2, S^1/2
    real(dp), allocatable :: t3(:, :, :, :)              !! t3(a, b, c, class) = <phi_a phi_b phi_c>
    real(dp) :: lmin = 1.0_dp, lmax = 1.0_dp             !! extreme eigenvalues of S
  end type corr_work_t

contains

  !> cab(a, b) = sum_cs P(c, s) phi_a(c) phi_b(s), a, b >= 1, from the conditional probabilities cond(c, s) = P(s | c)
  !> (asr_sro::sro_conditional), the concentrations x of the first class, and the local bases phi(l + 1, species)
  pure function corr_pair_moment(x, cond, phi1, phi2) result(cab)
    real(dp), intent(in) :: x(:), cond(:, :), phi1(:, :), phi2(:, :)
    real(dp) :: cab(size(phi1, 1) - 1, size(phi2, 1) - 1)
    integer :: a, b, c, s
    cab = 0.0_dp
    do b = 1, size(cab, 2); do a = 1, size(cab, 1)
      do s = 1, size(cond, 2); do c = 1, size(cond, 1)
        cab(a, b) = cab(a, b) + x(c) * cond(c, s) * phi1(a + 1, c) * phi2(b + 1, s)
      end do; end do
    end do; end do
  end function corr_pair_moment

  !> Neighbour lists of a site cluster from the Cartesian positions disp(3, site), the site classes, and the correlated shells
  !> (each unordered class pair and distance once; the transposed moments are added here)
  subroutine corr_medium_build(disp, cls, sh, cm)
    real(dp), intent(in) :: disp(:, :)
    integer, intent(in) :: cls(:)
    type(corr_shell_t), intent(in) :: sh(:)
    type(corr_medium_t), intent(inout) :: cm
    real(dp), parameter :: rtol = 1.0e-5_dp
    integer :: n, i, j, t, nb, pass, ne
    real(dp) :: r
    n = size(cls); nb = 1
    do t = 1, size(sh); nb = max(nb, size(sh(t)%cab, 1), size(sh(t)%cab, 2)); end do
    if (allocated(cm%ptr)) deallocate (cm%ptr, cm%nbr, cm%typ, cm%cab)
    allocate (cm%cab(nb, nb, 2 * size(sh)), cm%ptr(n + 1)); cm%cab = 0.0_dp
    do t = 1, size(sh)
      cm%cab(1:size(sh(t)%cab, 1), 1:size(sh(t)%cab, 2), 2 * t - 1) = sh(t)%cab
      cm%cab(1:size(sh(t)%cab, 2), 1:size(sh(t)%cab, 1), 2 * t) = transpose(sh(t)%cab)
    end do
    do pass = 1, 2
      ne = 0
      do i = 1, n
        cm%ptr(i) = ne + 1
        if (.not. any(sh%k1 == cls(i) .or. sh%k2 == cls(i))) cycle
        do j = 1, n
          if (j == i) cycle
          r = norm2(disp(:, j) - disp(:, i))
          do t = 1, size(sh)
            if (abs(r - sh(t)%r) > rtol * sh(t)%r) cycle
            if (sh(t)%k1 == cls(i) .and. sh(t)%k2 == cls(j)) then
              ne = ne + 1
              if (pass == 2) then; cm%nbr(ne) = j; cm%typ(ne) = 2 * t - 1; end if
            else if (sh(t)%k2 == cls(i) .and. sh(t)%k1 == cls(j)) then
              ne = ne + 1
              if (pass == 2) then; cm%nbr(ne) = j; cm%typ(ne) = 2 * t; end if
            end if
          end do
        end do
      end do
      cm%ptr(n + 1) = ne + 1
      if (pass == 1) allocate (cm%nbr(ne), cm%typ(ne))
    end do
  end subroutine corr_medium_build

  !> index of the function (site, state) in F (0: not in F)
  pure integer function corr_fun(cw, site, state) result(k)
    type(corr_work_t), intent(in) :: cw
    integer, intent(in) :: site, state
    k = 0
    if (cw%pos(site) > 0) k = cw%off(cw%pos(site)) + state
  end function corr_fun

  !> Metric of the functions of the sites fsite and its powers -1/2 and 1/2.  nsc(class), phi(l + 1, s, class), conc(s, class).
  subroutine corr_init(cm, cls, nsc, conc, phi, fsite, cw)
    type(corr_medium_t), intent(in) :: cm
    integer, intent(in) :: cls(:), nsc(:), fsite(:)
    real(dp), intent(in) :: conc(:, :), phi(:, :, :)
    type(corr_work_t), intent(out) :: cw
    real(dp), allocatable :: s(:, :), ev(:), work(:), v(:, :)
    real(dp) :: wq(1)
    integer :: n, i, j, e, a, b, c, k, nb, info, nf
    nf = size(fsite); nb = maxval(nsc) - 1
    cw%fsite = fsite
    allocate (cw%pos(size(cls)), cw%off(nf), cw%nst(nf), cw%kcl(nf)); cw%pos = 0
    n = 0
    do i = 1, nf
      cw%pos(fsite(i)) = i; cw%off(i) = n; cw%kcl(i) = cls(fsite(i)); cw%nst(i) = nsc(cw%kcl(i)) - 1; n = n + cw%nst(i)
    end do
    cw%nfun = n
    allocate (cw%t3(nb, nb, nb, size(nsc))); cw%t3 = 0.0_dp
    do k = 1, size(nsc)
      do c = 1, nsc(k) - 1; do b = 1, nsc(k) - 1; do a = 1, nsc(k) - 1
        cw%t3(a, b, c, k) = sum(conc(1:nsc(k), k) * phi(a + 1, 1:nsc(k), k) * phi(b + 1, 1:nsc(k), k) * phi(c + 1, 1:nsc(k), k))
      end do; end do; end do
    end do
    allocate (s(n, n), ev(n)); s = 0.0_dp
    do i = 1, n; s(i, i) = 1.0_dp; end do
    do i = 1, nf
      do e = cm%ptr(fsite(i)), cm%ptr(fsite(i) + 1) - 1
        j = cw%pos(cm%nbr(e)); if (j == 0) cycle
        s(cw%off(i) + 1:cw%off(i) + cw%nst(i), cw%off(j) + 1:cw%off(j) + cw%nst(j)) = cm%cab(1:cw%nst(i), 1:cw%nst(j), cm%typ(e))
      end do
    end do
    if (maxval(abs(s - transpose(s))) > 1.0e-12_dp) error stop 'corr_init: the pair moments are not symmetric'
    call dsyev('V', 'U', n, s, n, ev, wq, -1, info)
    allocate (work(int(wq(1))))
    call dsyev('V', 'U', n, s, n, ev, work, size(work), info)
    if (info /= 0) error stop 'corr_init: dsyev failed'
    cw%lmin = ev(1); cw%lmax = ev(n)
    if (ev(1) < 1.0e-6_dp) error stop &
      'correlated medium: the pair correlations are not those of any alloy (the structure factor S(q) is not positive)'
    allocate (v(n, n), cw%sm(n, n), cw%sh(n, n))
    do i = 1, n; v(:, i) = s(:, i) * ev(i)**(-0.25_dp); end do
    cw%sm = matmul(v, transpose(v))
    do i = 1, n; v(:, i) = s(:, i) * ev(i)**0.25_dp; end do
    cw%sh = matmul(v, transpose(v))
  end subroutine corr_init

  !> Couplings of the site operators phi_b(R), b = 1 .. nsc - 1, in the orthonormal functions: kf lists the functions with a
  !> coupling above tol, gam(i, j, b) = <f_i | phi_b(R) | f_j> with f_0 = 1 and f_i = phit_kf(i)
  subroutine corr_site(cm, cw, r, kf, gam)
    type(corr_medium_t), intent(in) :: cm
    type(corr_work_t), intent(in) :: cw
    integer, intent(in) :: r
    integer, allocatable, intent(out) :: kf(:)
    real(dp), allocatable, intent(out) :: gam(:, :, :)
    integer, allocatable :: bl(:), ib(:), bo(:), bf(:)
    real(dp), allocatable :: s(:, :), p(:, :), q(:, :), m(:, :), smk(:, :)
    integer :: nf, nbs, na, ir, kr, i, j, e, a, b, c, d, mb, nr, n, k, oi, oj, ki
    nf = size(cw%fsite)
    ir = cw%pos(r); if (ir == 0) error stop 'corr_site: the site is not in the function set'
    kr = cw%kcl(ir); nr = cw%nst(ir)
    ! sites of the three-point moments: R, its correlated neighbours (1 .. na), and their neighbours
    allocate (bl(nf), ib(nf)); ib = 0
    nbs = 1; bl(1) = ir; ib(ir) = 1
    call add(ir); na = nbs
    do i = 2, na; call add(bl(i)); end do
    allocate (bo(nbs)); mb = 0
    do i = 1, nbs; bo(i) = mb; mb = mb + cw%nst(bl(i)); end do
    allocate (bf(mb), s(mb, mb), p(nr, mb), q(mb, mb), m(mb, mb)); s = 0.0_dp
    do i = 1, nbs
      do a = 1, cw%nst(bl(i)); bf(bo(i) + a) = cw%off(bl(i)) + a; s(bo(i) + a, bo(i) + a) = 1.0_dp; end do
      do e = cm%ptr(cw%fsite(bl(i))), cm%ptr(cw%fsite(bl(i)) + 1) - 1
        j = cw%pos(cm%nbr(e)); if (j == 0) cycle
        if (ib(j) == 0) cycle
        s(bo(i) + 1:bo(i) + cw%nst(bl(i)), bo(ib(j)) + 1:bo(ib(j)) + cw%nst(j)) = cm%cab(1:cw%nst(bl(i)), 1:cw%nst(j), cm%typ(e))
      end do
    end do
    p = s(1:nr, :)
    n = 0
    allocate (kf(cw%nfun))
    do k = 1, cw%nfun
      if (maxval(abs(cw%sm(bf, k))) > cm%tol .or. maxval(abs(cw%sh(cw%off(ir) + 1:cw%off(ir) + nr, k))) > cm%tol) then
        n = n + 1; kf(n) = k
      end if
    end do
    kf = kf(1:n)
    smk = cw%sm(bf, kf)
    allocate (gam(0:n, 0:n, nr)); gam = 0.0_dp
    do b = 1, nr
      q = 0.0_dp                                          ! block diagonal: q(ia, ie) = sum_d S(Rb, id) t_dae = <phi_a(i) phi_b(R) phi_e(i)>
      do i = 1, na
        ki = cw%kcl(bl(i)); oi = bo(i)
        do c = 1, cw%nst(bl(i)); do a = 1, cw%nst(bl(i)); do d = 1, cw%nst(bl(i))
          q(oi + a, oi + c) = q(oi + a, oi + c) + p(b, oi + d) * cw%t3(d, a, c, ki)
        end do; end do; end do
      end do
      m = matmul(q, s)                                    ! tree closure: i or j in the middle, then R in the middle
      m = m + transpose(m) + matmul(transpose(p), matmul(cw%t3(1:nr, b, 1:nr, kr), p))
      do i = 1, nbs                                       ! coinciding sites: exact
        oi = bo(i); oj = oi + cw%nst(bl(i))
        m(oi + 1:oj, oi + 1:oj) = q(oi + 1:oj, oi + 1:oj)
      end do
      m(1:nr, :) = matmul(cw%t3(1:nr, b, 1:nr, kr), p)
      m(:, 1:nr) = transpose(m(1:nr, :))
      gam(1:n, 1:n, b) = matmul(transpose(smk), matmul(m, smk))
      gam(0, 1:n, b) = cw%sh(cw%off(ir) + b, kf); gam(1:n, 0, b) = gam(0, 1:n, b)
    end do
  contains
    subroutine add(i0)
      integer, intent(in) :: i0
      integer :: e0, j0
      do e0 = cm%ptr(cw%fsite(i0)), cm%ptr(cw%fsite(i0) + 1) - 1
        j0 = cw%pos(cm%nbr(e0)); if (j0 == 0) cycle
        if (ib(j0) == 0) then; nbs = nbs + 1; bl(nbs) = j0; ib(j0) = nbs; end if
      end do
    end subroutine add
  end subroutine corr_site
end module asr_corrmed
