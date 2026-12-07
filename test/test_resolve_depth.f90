!> The resolution depth of asr_chain (resolve_depth, resolve_next) on a chain whose tail is not exact: the centre site of the
!> 2D square lattice, hopping 1, band [-4, 4] with a logarithmic van Hove peak at 0.  Its exact Green function is
!>   G(z) = (1 / pi) int_0^pi dk G1(z - 2 cos k),   G1(w) = 1 / (sqrt(w - 2) sqrt(w + 2))  (principal roots),
!> a smooth integral for Im z > 0.  The chain comes from Lanczos on a (2 mmax + 3)^2 square, exact to depth mmax.
!> The energies sit at distances d from the axis with d / W from 0.01 to 0.04 (W = 8): the lowest Matsubara node of an
!> ed3 chain at kT = 8 mRy has d / W about 0.009.  The chain runs as in production: target recursion_steps = 24, then
!> resolve_next until the target stays.  Checks: the error of the terminated fraction at the final depth is within 2 eps,
!> the depth grows as the node approaches the axis, and the rule is off when ed_resolve = 0.
program test_resolve_depth
  use asr_kinds, only: dp, pi
  use asr_chain, only: cf_species, ed_resolve, ed_maxlev, resolve_next, resolve_cap
  use asr_testing, only: check, report
  implicit none
  integer, parameter :: mmax = 420, nlev = 24
  real(dp), parameter :: es(3) = [0.0_dp, 1.5_dp, 3.2_dp], ds(3) = [0.08_dp, 0.16_dp, 0.32_dp], eps(3) = [1.0e-2_dp, 1.0e-3_dp, 1.0e-4_dp]
  complex(dp) :: ca(mmax), cb(mmax), cc(mmax), z, gx, g, f
  real(dp) :: err, worst(3), half
  integer :: ie, id, ip, m, mdep(3, 3, 3)
  logical :: mono

  print '(a)', 'test_resolve_depth'
  call square_chain(ca, cb)
  cc = (0.0_dp, 0.0_dp)
  call cf_species(ca, cb, cc, mmax, (0.5_dp, 1.0_dp), g, f, tail_in='hull')
  call check(abs(g - g_exact((0.5_dp, 1.0_dp))) < 1.0e-12_dp * abs(g), 'chain and k integral agree far from the axis (Im z = 1)')
  ed_maxlev = 400
  worst = 0.0_dp
  do ip = 1, 3
    ed_resolve = log(1.0_dp / eps(ip))
    do id = 1, 3
      do ie = 1, 3
        z = cmplx(es(ie), ds(id), dp); gx = g_exact(z)
        m = depth(z)
        mdep(ie, id, ip) = m
        call cf_species(ca, cb, cc, m, z, g, f, tail_in='hull')
        err = abs(g - gx) / abs(gx)
        call cf_species(ca, cb, cc, max(nlev, m / 2), z, g, f, tail_in='hull')
        half = abs(g - gx) / abs(gx)
        worst(ip) = max(worst(ip), err / eps(ip))
        print '(a,es8.1,a,f5.2,a,f5.2,a,i4,a,es9.2,a,es9.2)', '  eps ', eps(ip), '  E ', es(ie), '  d ', ds(id), '  depth ', m, &
          '  rel error ', err, '  (at half depth ', half
      end do
    end do
  end do
  print '(a,3f8.3)', '  largest error / eps for eps = 1e-2, 1e-3, 1e-4:', worst
  call check(all(worst <= 2.0_dp), 'the terminated fraction at the resolution depth is within 2 eps of the exact G(z)')
  mono = all(mdep(:, 1, :) >= mdep(:, 2, :)) .and. all(mdep(:, 2, :) >= mdep(:, 3, :)) .and. &
         all(mdep(:, :, 3) >= mdep(:, :, 2)) .and. all(mdep(:, :, 2) >= mdep(:, :, 1))
  call check(mono, 'the depth grows as the node nears the axis and as eps falls')
  call check(maxval(mdep(:, 1, 3)) > 2 * nlev .and. minval(mdep(:, 3, 1)) <= 2 * nlev, &
             'deep chains only near the axis: the far, loose cases stay within 2 recursion_steps')
  ed_resolve = 0.0_dp
  call check(resolve_next(ca, cb, nlev, (0.0_dp, 0.08_dp), nlev) == nlev .and. resolve_cap(nlev) == nlev, &
             'resolve_eps = 0: the chain stops at recursion_steps')
  call report()

contains

  !> the production sequence of targets: recursion_steps, then resolve_next until it stays
  integer function depth(z) result(k)
    complex(dp), intent(in) :: z
    integer :: kt
    k = nlev
    do
      kt = resolve_next(ca, cb, k, z, nlev)
      if (kt == k) exit
      k = kt
    end do
  end function depth

  !> Lanczos chain of the centre site of a (2 mmax + 3)^2 square lattice, hopping 1
  subroutine square_chain(a, b)
    complex(dp), intent(out) :: a(:), b(:)
    integer, parameter :: n = 2 * mmax + 3
    real(dp), allocatable :: u(:, :), up(:, :), w(:, :)
    integer :: k, c
    allocate (u(n, n), up(n, n), w(n, n))
    c = mmax + 2
    u = 0.0_dp; up = 0.0_dp; u(c, c) = 1.0_dp
    do k = 1, mmax
      w = 0.0_dp
      w(2:n, :) = w(2:n, :) + u(1:n - 1, :); w(1:n - 1, :) = w(1:n - 1, :) + u(2:n, :)
      w(:, 2:n) = w(:, 2:n) + u(:, 1:n - 1); w(:, 1:n - 1) = w(:, 1:n - 1) + u(:, 2:n)
      a(k) = sum(u * w)
      w = w - real(a(k), dp) * u
      if (k > 1) w = w - real(b(k - 1), dp) * up
      b(k) = sqrt(sum(w * w))
      up = u; u = w / real(b(k), dp)
    end do
  end subroutine square_chain

  !> exact G of the square lattice centre: composite 8-point Gauss-Legendre over k in [0, pi], 6000 panels
  complex(dp) function g_exact(z) result(g)
    complex(dp), intent(in) :: z
    real(dp), parameter :: xg(4) = [0.1834346424956498_dp, 0.5255324099163290_dp, 0.7966664774136267_dp, 0.9602898564975363_dp], &
                           wg(4) = [0.3626837833783620_dp, 0.3137066458778873_dp, 0.2223810344533745_dp, 0.1012285362903763_dp]
    integer, parameter :: np = 6000
    real(dp) :: h, kc, k
    complex(dp) :: w
    integer :: ip_, j, sgn
    h = pi / np; g = (0.0_dp, 0.0_dp)
    do ip_ = 1, np
      kc = (ip_ - 0.5_dp) * h
      do j = 1, 4
        do sgn = -1, 1, 2
          k = kc + sgn * 0.5_dp * h * xg(j)
          w = z - 2.0_dp * cos(k)
          g = g + 0.5_dp * h * wg(j) / (sqrt(w - 2.0_dp) * sqrt(w + 2.0_dp))
        end do
      end do
    end do
    g = g / pi
  end function g_exact
end program test_resolve_depth
