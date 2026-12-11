!> atomic_start: the spin split of the start (zeta0) polarises the valence density only.  A heavy atom (Te, Z = 52) with
!> zeta0 = 0.3: the spin splitting of the start potential at the nucleus stays small (a polarised core gave -25 Ry there and
!> about 80 SCF iterations); the valence region keeps the splitting of the sign spin_sign; zeta0 = 0 gives equal spins and the
!> unpolarised start; a class without a core list keeps the old start (the whole density polarised).
program test_atomic_start
  use asr_kinds, only: dp
  use asr_testing
  use asr_radial
  use asr_atom, only: shell_t
  use asr_asa, only: asa_input_t, atomic_start, core_shells_for
  use asr_xc, only: xc_lda_t, xc_init, xc_finalize
  implicit none
  type(asa_input_t) :: ai
  type(radmesh_t) :: m
  type(xc_lda_t) :: xf
  real(dp), allocatable :: v(:, :), v1(:, :), vold(:, :)
  real(dp) :: enu(0:2, 2), enu1(0:2, 1), s, d0, dval, dold
  integer :: k0, kv
  print '(a)', 'test_atomic_start'
  s = 2.91_dp
  call make_radmesh(52.0_dp, s, 0.012_dp, m, c_ry)
  allocate (v(m%n, 2), v1(m%n, 1), vold(m%n, 2))
  call xc_init(xf, 'vbh')
  allocate (ai%cls(1))
  ai%cls(1)%z = 52.0_dp; ai%cls(1)%sws = s; ai%cls(1)%nvl = [5, 5, 5]
  ai%cls(1)%atom_shells = [shell_t(1, 0, 2.0_dp), shell_t(2, 0, 2.0_dp), shell_t(2, 1, 6.0_dp), shell_t(3, 0, 2.0_dp), &
                           shell_t(3, 1, 6.0_dp), shell_t(3, 2, 10.0_dp), shell_t(4, 0, 2.0_dp), shell_t(4, 1, 6.0_dp), &
                           shell_t(4, 2, 10.0_dp), shell_t(5, 0, 2.0_dp), shell_t(5, 1, 4.0_dp)]
  ai%cls(1)%core = core_shells_for([5, 5, 5, 4])
  ai%xc = 'vbh'; ai%relativistic = .true.; ai%nspin = 2; ai%zeta0 = 0.3_dp
  call atomic_start(ai, 1, m, c_ry, xf, 2, v, enu)
  k0 = 2; kv = minloc(abs(m%r - 2.0_dp), 1)
  d0 = v(k0, 1) - v(k0, 2); dval = v(kv, 1) - v(kv, 2)
  print '(a,es10.2,a,f8.5,a,es10.2,a)', '    zeta0 0.3, valence only: v_up - v_down at r =', m%r(k0), ':', d0, ' Ry;  at r =', &
    m%r(kv), ':'
  print '(a,f10.5,a)', '      ', dval, ' Ry'
  call check(abs(d0) < 0.05_dp, 'spin splitting of the start at the nucleus below 0.05 Ry (core unpolarised)')
  call check(dval < 0.0_dp, 'valence region: spin up lower for spin_sign = +1')
  ! the old start (no core list: the whole density polarised)
  deallocate (ai%cls(1)%core); allocate (ai%cls(1)%core(0))
  call atomic_start(ai, 1, m, c_ry, xf, 2, vold, enu)
  dold = vold(k0, 1) - vold(k0, 2)
  print '(a,f10.4,a)', '    without a core list (whole density polarised): v_up - v_down at the nucleus', dold, ' Ry'
  call check(dold < -5.0_dp, 'the old start splits the nucleus region by Ry (the defect this test guards)')
  ai%cls(1)%core = core_shells_for([5, 5, 5, 4])
  ! spin_sign = 0: this class starts unpolarised at any zeta0
  ai%cls(1)%spin_sign = 0.0_dp
  call atomic_start(ai, 1, m, c_ry, xf, 2, v, enu)
  call check_close(maxval(abs(v(:, 1) - v(:, 2))), 0.0_dp, 1.0e-12_dp, 'spin_sign = 0: equal spins at zeta0 = 0.3')
  ai%cls(1)%spin_sign = 1.0_dp
  ! zeta0 = 0: both spins equal the unpolarised start
  ai%zeta0 = 0.0_dp
  call atomic_start(ai, 1, m, c_ry, xf, 2, v, enu)
  ai%nspin = 1
  call atomic_start(ai, 1, m, c_ry, xf, 1, v1, enu1)
  call check_close(maxval(abs(v(:, 1) - v(:, 2))), 0.0_dp, 1.0e-12_dp, 'zeta0 = 0: equal spins')
  call check_close(maxval(abs(v(2:, 1) - v1(2:, 1)) * m%r(2:) / (1.0_dp + m%r(2:))), 0.0_dp, 1.0e-10_dp, &
                   'zeta0 = 0: equal to the unpolarised start')
  call xc_finalize(xf)
  call report()
end program test_atomic_start
