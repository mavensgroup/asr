!> The two-band 'gap' tail of asr_chain::cf_species on gapped 1D chains with exact answers.
!>
!> Diatomic chains: on-site e_A, e_B, A-B hopping t (both bonds of B), A-A hopping s.  E_F = 0 lies in the gap.
!>  1: e = -/+0.5, t = 0.25, s = 0.    Bands [-0.7071, -0.5], [0.5, 0.7071]: gap 1 Ry.
!>  2: as 1 with s = 0.1 (unequal band widths): bands [-0.7, -0.5403], [0.5, 0.7403].
!>  3: e = -/+0.06, t = 0.25, s = 0:    gap 0.12 Ry, 15 kT at kT = 8 mRy (the Fermi tails reach the band edges).
!>  4: as 3 with s = 0.05.
!> Exact lower-band A weight and band energy of models 1 and 2 (k integrals, checked independently): 0.917313420837 /
!> -0.554001680856 and 0.907215045927 / -0.562843752117.  Reference for all models: the same contour sums with the exact
!> G_AA(z) (k average, g_exact), so the comparison isolates the error of the chain and its tail.
!>
!> The A-site chain comes from a real Lanczos run on a finite chain of 2 x 4001 sites, started in its middle: it is exact
!> to the depths used here.  N_A, E_A come from the Fermi contour of the class SCF (asr_contour::contour_nodes_fermi),
!> D_T(0) from its thermal DOS contour.  A metal (one band through E_F) must keep the hull tail exactly.
program test_gap_tail
  use asr_kinds, only: dp, pi
  use asr_chain, only: cf_species, ed_ef_ref, gap_weight
  use asr_contour, only: contour_nodes_fermi, fermi_npole, fermi_nodes_count, contour_nodes_fermi_dos, fermi_dos_nodes_count
  use asr_testing, only: check, report
  implicit none
  real(dp), parameter :: kt = 0.008_dp
  real(dp), parameter :: na_ex(2) = [0.917313420837_dp, 0.907215045927_dp], ea_ex(2) = [-0.554001680856_dp, -0.562843752117_dp]
  integer, parameter :: ms(4) = [24, 36, 48, 72], ncw(4) = [9, 17, 33, 65]
  integer :: im, mdl
  real(dp) :: na, ea, dt, nr(4), er(4), dr(4), err_h(4, 4), err_g(4, 4), dt_h(4, 4), dt_g(4, 4)
  complex(dp) :: ca(80), cb(80)

  do mdl = 1, 4
    call ab_chain(mdl, 80, ca, cb)
    call integrals(ca, cb, 0, 'hull', nr(mdl), er(mdl), dr(mdl), mdl)
    print '(a,i0,a,3f16.10)', '  model ', mdl, '  exact G on the contour: N_A, E_A, D_T(0) =', nr(mdl), er(mdl), dr(mdl)
    do im = 1, size(ms)
      call integrals(ca, cb, ms(im), 'hull', na, ea, dt)
      err_h(mdl, im) = max(abs(na - nr(mdl)), abs(ea - er(mdl))); dt_h(mdl, im) = abs(dt - dr(mdl))
      call integrals(ca, cb, ms(im), 'gap ', na, ea, dt)
      err_g(mdl, im) = max(abs(na - nr(mdl)), abs(ea - er(mdl))); dt_g(mdl, im) = abs(dt - dr(mdl))
      print '(a,i0,a,i3,a,2es10.2,a,2es10.2)', '  model ', mdl, '  m =', ms(im), '  |dN|,|dE| max: hull / gap', &
        err_h(mdl, im), err_g(mdl, im), '   |dD_T(0)| hull / gap', dt_h(mdl, im), dt_g(mdl, im)
    end do
  end do
  call check(maxval(abs(nr(1:2) - na_ex)) < 5.0e-5_dp .and. maxval(abs(er(1:2) - ea_ex)) < 5.0e-5_dp, &
             'exact G on the Fermi contour reproduces the k integrals of models 1 and 2 to 5e-5 (contour quadrature)')
  ! hard wall: the chain of a finite cluster (ncell cells about the start site) instead of the infinite chain
  do mdl = 3, 4
    do im = 1, 4
      call ab_chain(mdl, 80, ca, cb, ncell=ncw(im))
      call integrals(ca, cb, 72, 'hull', na, ea, dt)
      print '(a,i0,a,i3,a,3es10.2)', '  model ', mdl, '  wall at', ncw(im) / 2, ' cells, m = 72: |dN|, |dE|, |dD_T| =', &
        abs(na - nr(mdl)), abs(ea - er(mdl)), abs(dt - dr(mdl))
    end do
  end do
  call check(maxval(err_h(:, 4)) < 1.0e-9_dp .and. maxval(err_g(:, 4)) < 1.0e-9_dp, &
             'both tails: N_A and E_A within 1e-9 of the exact-G sums at m = 72 (exponential convergence in a gap)')
  call check(all(dt_g(3:4, 1:2) < dt_h(3:4, 1:2)), 'gap tail: D_T(0) closer to exact than the hull tail in the narrow gaps, m <= 36')
  call metal()
  call weights()
  call report()

contains

  !> Lanczos chain of the A site of model mdl on a finite chain (exact for depth n << 4000)
  subroutine ab_chain(mdl, n, ca, cb, ncell)
    integer, intent(in) :: mdl, n
    complex(dp), intent(out) :: ca(n), cb(n)
    integer, intent(in), optional :: ncell          !! finite chain of ncell cells (hard wall); default 4001 (exact)
    real(dp), allocatable :: u(:), up(:), w(:)
    integer :: j, nc
    nc = 4001; if (present(ncell)) nc = ncell
    allocate (u(2 * nc), up(2 * nc), w(2 * nc))
    u = 0.0_dp; up = 0.0_dp; u(2 * (nc / 2) + 1) = 1.0_dp          ! A site of the middle cell (A = odd index)
    do j = 1, n
      call hmul(u, w, mdl)
      ca(j) = dot_product(u, w)
      w = w - real(ca(j), dp) * u
      if (j > 1) w = w - real(cb(j - 1), dp) * up
      cb(j) = norm2(w)
      if (abs(cb(j)) < 1.0e-12_dp) then; cb(j:) = (1.0e-12_dp, 0.0_dp); ca(j + 1:) = ca(j); exit; end if
      up = u; u = w / real(cb(j), dp)
    end do
  end subroutine ab_chain

  !> parameters of model mdl: on-site e_A, e_B, A-B hopping t, A-A hopping s
  subroutine model(mdl, ea_, eb_, t, s)
    integer, intent(in) :: mdl
    real(dp), intent(out) :: ea_, eb_, t, s
    real(dp), parameter :: p(4, 4) = reshape([-0.5_dp, 0.5_dp, 0.25_dp, 0.0_dp, -0.5_dp, 0.5_dp, 0.25_dp, 0.1_dp, &
                                               -0.06_dp, 0.06_dp, 0.25_dp, 0.0_dp, -0.06_dp, 0.06_dp, 0.25_dp, 0.05_dp], [4, 4])
    ea_ = p(1, mdl); eb_ = p(2, mdl); t = p(3, mdl); s = p(4, mdl)
  end subroutine model

  !> w = H u: sites 2i-1 = A_i, 2i = B_i; A_i - B_i and B_i - A_i+1 hop t; A_i - A_i+1 hop s
  subroutine hmul(u, w, mdl)
    real(dp), intent(in) :: u(:)
    integer, intent(in) :: mdl
    real(dp), intent(out) :: w(:)
    real(dp) :: ea_, eb_, t, s
    integer :: i, n
    call model(mdl, ea_, eb_, t, s)
    n = size(u) / 2
    do i = 1, n
      w(2 * i - 1) = ea_ * u(2 * i - 1) + t * u(2 * i)
      w(2 * i) = eb_ * u(2 * i) + t * u(2 * i - 1)
      if (i > 1) then
        w(2 * i - 1) = w(2 * i - 1) + t * u(2 * i - 2) + s * u(2 * i - 3)
      end if
      if (i < n) then
        w(2 * i) = w(2 * i) + t * u(2 * i + 1)
        w(2 * i - 1) = w(2 * i - 1) + s * u(2 * i + 1)
      end if
    end do
  end subroutine hmul

  !> exact G_AA(z) of model mdl: k average of (z - H(k))^-1_AA = (z - e_B) / det, trapezoid on nk points (periodic: exponential)
  complex(dp) function g_exact(mdl, z) result(g)
    integer, intent(in) :: mdl
    complex(dp), intent(in) :: z
    integer, parameter :: nk = 40000
    real(dp) :: ea_, eb_, t, s, k, haa, h2
    integer :: j
    call model(mdl, ea_, eb_, t, s)
    g = (0.0_dp, 0.0_dp)
    do j = 0, nk - 1
      k = 2.0_dp * pi * real(j, dp) / real(nk, dp)
      haa = ea_ + 2.0_dp * s * cos(k); h2 = 2.0_dp * t * t * (1.0_dp + cos(k))
      g = g + (z - eb_) / ((z - haa) * (z - eb_) - h2)
    end do
    g = g / real(nk, dp)
  end function g_exact

  !> N_A = int f n_A, E_A = int f E n_A (Fermi contour, mu = 0) and D_T(0) of the chain (ca, cb) cut at m with tail tl
  subroutine integrals(ca, cb, m, tl, na, ea, dt, mexact)
    complex(dp), intent(in) :: ca(:), cb(:)
    integer, intent(in) :: m
    character(len=*), intent(in) :: tl
    real(dp), intent(out) :: na, ea, dt
    integer, intent(in), optional :: mexact          !! use the exact G_AA of this model instead of the chain
    complex(dp), allocatable :: z(:), w(:)
    complex(dp) :: g, f, cc(size(ca))
    integer :: np, nq, j
    cc = (0.0_dp, 0.0_dp); cc(1) = (1.0_dp, 0.0_dp)
    ed_ef_ref = 0.0_dp
    np = fermi_npole(kt); nq = fermi_nodes_count(np, 32, 16)
    allocate (z(nq), w(nq))
    call contour_nodes_fermi(-1.5_dp, 0.0_dp, kt, np, 32, 16, z, w)
    na = 0.0_dp; ea = 0.0_dp
    do j = 1, nq
      if (present(mexact)) then; g = g_exact(mexact, z(j)); else; call cf_species(ca, cb, cc, m, z(j), g, f, tail_in=tl); end if
      na = na - aimag(w(j) * g) / pi; ea = ea - aimag(w(j) * z(j) * g) / pi
    end do
    deallocate (z, w)
    nq = fermi_dos_nodes_count(np, 48); allocate (z(nq), w(nq))
    call contour_nodes_fermi_dos(0.0_dp, kt, np, 48, z, w)
    dt = 0.0_dp
    do j = 1, nq
      if (present(mexact)) then; g = g_exact(mexact, z(j)); else; call cf_species(ca, cb, cc, m, z(j), g, f, tail_in=tl); end if
      dt = dt - aimag(w(j) * g) / pi
    end do
    ed_ef_ref = huge(1.0_dp)
  end subroutine integrals

  !> A metal keeps the hull tail: simple chain (e = 0, hopping 0.5, band [-1, 1]) with E_F = 0.1 in the band
  subroutine metal()
    complex(dp) :: a(40), b(40), cc(40), z, g1, g2, f
    integer :: j
    logical :: same
    a = (0.0_dp, 0.0_dp); b = (0.5_dp, 0.0_dp); cc = (0.0_dp, 0.0_dp); cc(1) = (1.0_dp, 0.0_dp)
    b(1) = cmplx(sqrt(2.0_dp) * 0.5_dp, 0.0_dp, dp)    ! site chain of the infinite line: b_1 = sqrt(2) t
    ed_ef_ref = 0.1_dp
    same = .true.
    do j = 1, 20
      z = cmplx(-1.2_dp + 0.12_dp * j, 0.025_dp, dp)
      call cf_species(a, b, cc, 36, z, g1, f, tail_in='hull')
      call cf_species(a, b, cc, 36, z, g2, f, tail_in='gap')
      same = same .and. g1 == g2
    end do
    ed_ef_ref = huge(1.0_dp)
    call check(same, 'gap tail: a metal (E_F inside the band) keeps the hull tail exactly')
  end subroutine metal

  !> gap_weight: 0 at the chain ends and for an even spacing; 1 for a clear gap
  subroutine weights()
    real(dp) :: x(12), xi(12)
    integer :: j
    xi = 0.0_dp
    x = [(real(j, dp), j=1, 12)]
    call check(gap_weight(x, xi, 6) == 0.0_dp, 'gap_weight: even spacing -> 0 (hull)')
    call check(gap_weight(x, xi, 2) == 0.0_dp .and. gap_weight(x, xi, 10) == 0.0_dp, 'gap_weight: E_ref near the chain end -> 0')
    x(7:12) = x(7:12) + 10.0_dp
    call check(gap_weight(x, xi, 6) == 1.0_dp, 'gap_weight: a gap ten times the spacing -> 1')
    xi(6) = 6.0_dp
    call check(gap_weight(x, xi, 6) == 0.0_dp, 'gap_weight: edge Ritz values far from the real axis -> 0')
  end subroutine weights

end program test_gap_tail
