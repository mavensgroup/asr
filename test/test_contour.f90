!> Contour moments from a terminated continued fraction vs the tetrahedron method (independent), for the
!> ordered sc tight-binding band:  M0 = occupied states, M1 = int E N dE up to E_F.
!> Fermi-smeared contour: a single level h = 1/(z - eps) is occupied by f(eps); the smeared M0 of the sc band equals the
!> tetrahedron weights convolved with f (Fermi-Dirac occupation of the k-mesh levels).
program test_contour
  use asr_kinds, only: dp, pi
  use asr_operator, only: csr_op
  use asr_lattice_toy, only: cubic_cluster
  use asr_recursion, only: lanczos
  use asr_greens, only: cf_green, sqrt_tail, tail_params_avg2
  use asr_contour
  use asr_tetra, only: tetra_weights
  use asr_testing
  implicit none
  integer, parameter :: nmax = 60, nk = 40, nz = 80
  type(csr_op) :: op
  real(dp) :: a(nmax), b(nmax), ainf, binf, ef, m0, m1, t0, t1
  real(dp), allocatable :: v(:), e(:, :), w(:, :)
  complex(dp) :: zc(nz), wc(nz), g(nz)
  integer :: centre, m, ix, iy, iz, ik, j, ie
  real(dp), parameter :: pi2 = 2.0_dp * pi
  real(dp) :: efs(3) = [-3.0_dp, -1.0_dp, 0.0_dp]
  print '(a)', 'test_contour'
  call cubic_cluster('sc', 2 * nmax + 6, 1.0_dp, op, centre)
  allocate (v(op%n)); v = 0.0_dp; v(centre) = 1.0_dp
  call lanczos(op, v, nmax, a, b, m)
  call tail_params_avg2(a, b, nmax, ainf, binf)
  allocate (e(1, nk**3), w(1, nk**3))
  do iz = 0, nk - 1; do iy = 0, nk - 1; do ix = 0, nk - 1
        ik = 1 + ix + nk * (iy + nk * iz)
        e(1, ik) = -2.0_dp * (cos(pi2 * ix / nk) + cos(pi2 * iy / nk) + cos(pi2 * iz / nk))
  end do; end do; end do
  do ie = 1, 3
    ef = efs(ie)
    call contour_nodes(-7.5_dp, ef, nz, zc, wc)
    do j = 1, nz
      g(j) = cf_green(a, b, nmax, zc(j), sqrt_tail(zc(j), ainf, binf))
    end do
    m0 = contour_moment(zc, wc, g, 0.0_dp, 0)
    m1 = contour_moment(zc, wc, g, 0.0_dp, 1)
    ! tetrahedron reference: occupied fraction and sum of w*E
    call tetra_weights(nk, e, ef, w)
    t0 = sum(w); t1 = sum(w(1, :) * e(1, :))
    print '(a,f6.2,a,2f10.5,a,2f10.5)', '    E_F=', ef, '   contour M0,M1 =', m0, m1, '   tetra =', t0, t1
    call check_close(m0, t0, 4.0e-3_dp, 'M0 (occupied states) contour vs tetra')
    call check_close(m1, t1, 6.0e-3_dp, 'M1 (energy moment) contour vs tetra')
  end do
  ! Fermi-smeared contour
  block
    real(dp) :: kt, mu, eps, occ, f0, t0f
    complex(dp), allocatable :: zf(:), wf(:), gf(:)
    integer :: np, nf, k2
    kt = 0.003_dp; mu = 0.0_dp
    np = fermi_npole(kt); nf = fermi_nodes_count(np, 40, 24)
    allocate (zf(nf), wf(nf), gf(nf))
    call contour_nodes_fermi(-1.5_dp, mu, kt, np, 40, 24, zf, wf)
    print '(a,i0,a,i0)', '    Fermi contour: Matsubara poles ', np, ', nodes ', nf
    do k2 = -3, 3
      eps = mu + 2.0_dp * kt * k2
      occ = -aimag(sum(wf / (zf - eps))) / pi
      f0 = 1.0_dp / (exp((eps - mu) / kt) + 1.0_dp)
      call check_close(occ, f0, 1.0e-6_dp, 'single level occupied by f(eps)')
    end do
    deallocate (zf, wf, gf)
    do ie = 1, 3
      mu = efs(ie)
      np = fermi_npole(kt); nf = fermi_nodes_count(np, 80, 24)
      allocate (zf(nf), wf(nf), gf(nf))
      call contour_nodes_fermi(-7.5_dp, mu, kt, np, 80, 24, zf, wf)
      do j = 1, nf
        gf(j) = cf_green(a, b, nmax, zf(j), sqrt_tail(zf(j), ainf, binf))
      end do
      m0 = contour_moment(zf, wf, gf, 0.0_dp, 0)
      call tetra_weights(nk, e, mu, w); t0 = sum(w)
      t0f = sum(1.0_dp / (exp(max(-600.0_dp, min(600.0_dp, (e(1, :) - mu) / kt))) + 1.0_dp)) / real(nk**3, dp)
      print '(a,f6.2,a,f10.5,a,2f10.5)', '    mu=', mu, '   Fermi-contour M0 =', m0, '   tetra (T=0), k-mesh Fermi-Dirac =', t0, t0f
      call check_close(m0, t0, 4.0e-3_dp, 'smeared M0 vs tetra (kT = 3 mRy)')
      deallocate (zf, wf, gf)
    end do
  end block
  call thermal_dos_levels()
  call sommerfeld_semicircle()
  call depth_check()
  call report()

contains

  !> D_T(mu) = int (-df/dE) n(E) dE of discrete levels h = sum_k w_k / (z - e_k) is sum_k w_k f (1 - f) / kT at e_k: exact.
  subroutine thermal_dos_levels()
    real(dp), parameter :: el(5) = [-0.031_dp, -0.004_dp, 0.0_dp, 0.0027_dp, 0.012_dp], wl(5) = [0.5_dp, 1.0_dp, 0.3_dp, 2.0_dp, 0.7_dp]
    real(dp) :: kt, mu, dt, ref, fk
    complex(dp), allocatable :: z(:), w(:)
    integer :: np, nn, k, ikt
    do ikt = 1, 2
      kt = merge(0.001_dp, 0.008_dp, ikt == 1); mu = 0.0005_dp
      np = fermi_npole(kt); nn = fermi_dos_nodes_count(np, 48)
      allocate (z(nn), w(nn))
      call contour_nodes_fermi_dos(mu, kt, np, 48, z, w)
      dt = 0.0_dp; ref = 0.0_dp
      do k = 1, 5
        dt = dt - wl(k) * aimag(sum(w / (z - el(k)))) / pi
        fk = 1.0_dp / (exp((el(k) - mu) / kt) + 1.0_dp)
        ref = ref + wl(k) * fk * (1.0_dp - fk) / kt
      end do
      print '(a,f6.3,a,i0,a,2es16.8)', '    thermal DOS, kT =', 1000 * kt, ' mRy, poles ', np, ': contour, exact =', dt, ref
      call check_close(dt, ref, 1.0e-5_dp * ref, 'thermal DOS of discrete levels')
      deallocate (z, w)
    end do
  end subroutine thermal_dos_levels

  !> Semicircular band, n(E) = (2/pi) sqrt(1 - E^2), filled with 0.3 electrons.  E(T) = int E f n dE at the mu(T) that keeps
  !> the count (Fermi contour); E_0 in closed form.  The error of E(T) is O(T^2); after sommerfeld_t0 it is O(T^4), so
  !> halving kT divides it by about 16. The remainder equals pi^4 kT^4 (11/360 D'' - 1/72 D'^2 / D) (manual: recursion).
  subroutine sommerfeld_semicircle()
    real(dp), parameter :: nel = 0.3_dp
    real(dp) :: mu0, e0, kt, mu, lo, hi, nmu, et, dt, err0(2), err1(2), d0, d1, d2, c4
    complex(dp), allocatable :: z(:), w(:)
    integer :: np, nn, it, ikt
    lo = -1.0_dp; hi = 1.0_dp
    do it = 1, 200
      mu0 = 0.5_dp * (lo + hi)
      if (0.5_dp + (mu0 * sqrt(1.0_dp - mu0**2) + asin(mu0)) / pi < nel) then; lo = mu0; else; hi = mu0; end if
    end do
    e0 = -2.0_dp / (3.0_dp * pi) * (1.0_dp - mu0**2)**1.5_dp
    d0 = 2.0_dp / pi * sqrt(1.0_dp - mu0**2)
    d1 = -2.0_dp / pi * mu0 / sqrt(1.0_dp - mu0**2); d2 = -2.0_dp / pi / (1.0_dp - mu0**2)**1.5_dp
    ! exact T^4 remainder after the correction with D_T: pi^4 kT^4 (11/360 D'' - 1/72 D'^2 / D)
    c4 = pi**4 * (11.0_dp / 360.0_dp * d2 - d1**2 / (72.0_dp * d0))
    do ikt = 1, 2
      kt = 0.04_dp / 2**ikt
      np = fermi_npole(kt); nn = fermi_nodes_count(np, 400, 64)
      allocate (z(nn), w(nn))
      lo = mu0 - 0.1_dp; hi = mu0 + 0.1_dp
      do it = 1, 60
        mu = 0.5_dp * (lo + hi)
        call contour_nodes_fermi(-1.5_dp, mu, kt, np, 400, 64, z, w)
        nmu = -aimag(sum(w * semi(z))) / pi
        if (nmu < nel) then; lo = mu; else; hi = mu; end if
      end do
      call contour_nodes_fermi(-1.5_dp, mu, kt, np, 400, 64, z, w)
      et = -aimag(sum(w * z * semi(z))) / pi
      deallocate (z, w)
      nn = fermi_dos_nodes_count(np, 48); allocate (z(nn), w(nn))
      call contour_nodes_fermi_dos(mu, kt, np, 48, z, w)
      dt = -aimag(sum(w * semi(z))) / pi
      deallocate (z, w)
      err0(ikt) = et - e0; err1(ikt) = sommerfeld_t0(et, kt, dt) - e0
      print '(a,f6.3,a,es11.3,a,es11.3,a,es11.3,a,f8.5,a,f8.5)', '    semicircle kT =', kt, ': E(T) - E_0 =', err0(ikt), &
        '  (pi^2/6) kT^2 D =', pi**2 / 6 * kt**2 * d0, '  corrected - E_0 =', err1(ikt), '  D_T, D =', dt, ' ', d0
    end do
    call check_close(err0(2), pi**2 / 6 * (0.01_dp)**2 * d0, 0.02_dp * abs(err0(2)), 'E(T) - E_0 = (pi^2/6) kT^2 D to 2 %')
    call check(abs(err1(2)) < 0.02_dp * abs(err0(2)), 'Sommerfeld-corrected energy 50x closer than E(T)')
    call check(abs(err1(2)) < abs(err1(1)) / 12.0_dp, 'corrected error falls by more than 12 when kT halves (O(T^4))')
    print '(a,2es11.3)', '    T^4 remainder pi^4 kT^4 (11/360 D'''' - 1/72 D''^2/D) at kT 0.01, measured: ', c4 * 0.01_dp**4, err1(2)
    call check_close(err1(2), c4 * 0.01_dp**4, 0.02_dp * abs(c4) * 0.01_dp**4, 'corrected error = exact T^4 remainder to 2 %')
  end subroutine sommerfeld_semicircle

  !> asr_contour::thermal_dos_check: spread, uncertainty of E_0 and the reliability flag (values of fcc Pd at kT 8 and 1 mRy).
  subroutine depth_check()
    real(dp) :: dt, sp, de, kt
    logical :: ok
    integer :: i
    kt = 0.008_dp
    call thermal_dos_check([30.0_dp, 30.6_dp, 29.9_dp], kt, dt, sp, de, ok)
    call check_close(dt, 30.0_dp, 1.0e-14_dp, 'depth check: D_T is the full-depth value')
    call check_close(sp, 0.7_dp, 1.0e-12_dp, 'depth check: spread = max - min')
    call check_close(de, pi**2 / 6 * kt**2 * 0.7_dp, 1.0e-16_dp, 'depth check: E_0 uncertainty (pi^2/6) kT^2 spread')
    call check(ok, 'depth check: 2.3 % spread is reliable')
    call thermal_dos_check([22.2_dp, 27.8_dp, 25.0_dp], kt, dt, sp, de, ok)
    call check(.not. ok, 'depth check: 25 % spread is not reliable')
    call thermal_dos_check([481.7_dp, 1141.3_dp, 1555.8_dp], 0.001_dp, dt, sp, de, ok)
    call check(.not. ok, 'depth check: unresolved D_T (Pd, kT 1 mRy) is not reliable')
    call thermal_dos_check([16.6_dp, -3.4_dp, 15.4_dp], kt, dt, sp, de, ok)
    call check(.not. ok, 'depth check: a negative D_T at any depth is not reliable')
    call check(all([(depth_probe(48, i), i=1, 3)] == [48, 44, 40]), 'depth probes of 48 steps: 48, 44, 40')
    call check(all([(depth_probe(16, i), i=1, 3)] == [16, 12, 8]), 'depth probes of 16 steps: 16, 12, 8')
    call check(all([(depth_probe(8, i), i=1, 3)] == [8, 12, 16]), 'depth probes of 8 steps: three different lengths')
    call check(all([(depth_probe(4, i), i=1, 3)] == [4, 8, 12]), 'depth probes of 4 steps: three different lengths')
  end subroutine depth_check

  elemental complex(dp) function semi(zz)
    complex(dp), intent(in) :: zz
    semi = 2.0_dp * (zz - sqrt(zz - 1.0_dp) * sqrt(zz + 1.0_dp))
  end function semi
end program test_contour
