!> +U on the d shell (asr_hubbard; manual/src/theory/hubbard.md).
!>  (F) The functional: V_sigma = dE_U / dN_sigma (central differences), U_eff = 0 gives nothing, and the limits: a full shell
!>      (5, 5) shifts both spins by -U_eff/2; an empty one by +U_eff/2; a half-filled high-spin shell (5, 0) by -U_eff/2 and
!>      +U_eff/2, so the exchange splitting grows by U_eff; in general V_up - V_down = -U_eff (N_up - N_down) / 5.  E_U >= 0 on
!>      [0, 5] and zero at both ends.  The eV to Ry conversion of the input.
!>  (S) The exact shift delta: the radial solver on V + delta at e_nu + delta gives the parameters of V at e_nu with E_nu and C
!>      moved by delta (hubbard_shift) and the same radial functions, for l = 0, 1, 2, scalar-relativistic and non-relativistic.
!>      The alpha representation: C^alpha moves by delta; C^alpha - E_nu, the width sqrt(Delta^alpha), o^alpha and p^alpha stay.
!>      The potential function: P^alpha(z) of the two parameters and the exact P^alpha(z) of the radial equation (asr_pfun) of
!>      V + delta equal those of V at z - delta.
!>  (K) k-space ASA (bands_moments), bcc Fe, full ASA and second_order: a shift of every channel moves every eigenvalue by delta
!>      (E_F + delta, band energy + N delta, moments unchanged); the band energy obeys dE_band / ddelta_sigma = N_sigma, the d
!>      sphere charge of the route (Hellmann-Feynman of H + delta O_d at fixed N); and the +U part of the total energy,
!>      E_band - V_in N + E_U[N], is stationary in V_in at the fixed point V_in = V[N].
!>  (C) asa_scf with +U: the final parameters of l = 0, 1 are those of V at E_nu, the d channel those of V at E_nu - V_sigma
!>      shifted; the energy terms sum to E_tot; the shift lies in [-U_eff/2, U_eff/2].
!>  (I) Input: the keys, their errors, the resolved input, and the copy to the class SCF and to the k-space species.
program test_hubbard
  use asr_kinds, only: dp, pi, ry_to_ev
  use asr_hubbard
  use asr_radial
  use asr_xc
  use asr_potpar, only: potpar_l_t, potpar_at_enu
  use asr_lmto_ham, only: potpar_t, to_alpha, o_alpha
  use asr_asa
  use asr_atom, only: shell_t
  use asr_lmto_cell, only: cell_t, cluster_t, build_cluster, setup_cell
  use asr_strconst, only: standard_alpha
  use asr_runstats, only: et_hubbard, et_dc
  use asr_pfun, only: pfun_exact
  use asr_driver, only: run_input_t, read_run_input, class_species
  use asr_testing
  implicit none

  print '(a)', 'test_hubbard'
  call functional()
  call exact_shift()
  call kspace_identities()
  call kspace_scf()
  call input_keys()
  call report()

contains

  subroutine functional()
    real(dp), parameter :: u = 0.3_dp, h = 1.0e-5_dp
    real(dp) :: n, fd, err
    integer :: i
    err = 0.0_dp
    do i = 0, 20
      n = 0.25_dp * i
      fd = (hubbard_energy(u, n + h) - hubbard_energy(u, n - h)) / (2.0_dp * h)
      err = max(err, abs(fd - hubbard_potential(u, n)))
    end do
    call check_close(err, 0.0_dp, 1.0e-9_dp, '(F) dE_U/dN_sigma = V_sigma on N = 0 .. 5 (central differences)')
    call check(hubbard_potential(0.0_dp, 3.7_dp) == 0.0_dp .and. hubbard_energy(0.0_dp, 3.7_dp) == 0.0_dp, &
               '(F) U_eff = 0: no shift, no energy')
    call check_close(hubbard_potential(u, 5.0_dp), -0.5_dp * u, 1.0e-15_dp, '(F) full channel: shift -U_eff/2')
    call check_close(hubbard_potential(u, 0.0_dp), 0.5_dp * u, 1.0e-15_dp, '(F) empty channel: shift +U_eff/2')
    call check_close(hubbard_potential(u, 0.0_dp) - hubbard_potential(u, 5.0_dp), u, 1.0e-15_dp, &
                     '(F) half-filled high spin (5, 0): the exchange splitting grows by U_eff')
    call check_close((hubbard_potential(u, 4.2_dp) - hubbard_potential(u, 1.1_dp)), -u * (4.2_dp - 1.1_dp) / 5.0_dp, 1.0e-15_dp, &
                     '(F) V_up - V_down = -U_eff (N_up - N_down) / 5')
    call check(hubbard_energy(u, 0.0_dp) == 0.0_dp .and. abs(hubbard_energy(u, 5.0_dp)) < 1.0e-15_dp .and. &
               all([(hubbard_energy(u, 0.1_dp * i) >= 0.0_dp, i=0, 50)]), '(F) E_U >= 0 on [0, 5], zero at both ends')
    call check_close(hubbard_energy(u, 2.5_dp), u * 0.625_dp, 1.0e-15_dp, '(F) half filling: E_U = U_eff 5/8 per spin')
    call check_close(hubbard_ueff_ry(4.0_dp, 1.0_dp), 3.0_dp / 13.605693123_dp, 1.0e-15_dp, '(F) U_eff = (U - J) / 13.6057 Ry')
  end subroutine functional

  !> a free-atom potential of Mn (spin polarised) on a sphere of 2.7 Bohr
  subroutine mn_potential(c, a, m, v, enu, nsp)
    real(dp), intent(in) :: c, a
    type(radmesh_t), intent(out) :: m
    real(dp), allocatable, intent(out) :: v(:, :)
    real(dp), intent(out) :: enu(0:2, 2)
    integer, intent(in) :: nsp
    type(asa_input_t) :: ai
    type(xc_lda_t) :: xf
    allocate (ai%cls(1))
    ai%cls(1)%z = 25.0_dp; ai%cls(1)%nval = 7; ai%cls(1)%nvl = [4, 4, 3]
    ai%cls(1)%core = core_shells_for([4, 4, 3, 4])
    ai%cls(1)%atom_shells = [ai%cls(1)%core, shell_t(4, 0, 2.0_dp), shell_t(3, 2, 5.0_dp)]
    ai%xc = 'vbh'; ai%nspin = nsp; ai%zeta0 = 0.4_dp; ai%relativistic = c < 1.0e5_dp
    call make_radmesh(25.0_dp, 2.7_dp, a, m, c)
    allocate (v(m%n, nsp))
    call xc_init(xf, 'vbh')
    call atomic_start(ai, 1, m, c, xf, nsp, v, enu(:, 1:nsp))
    call xc_finalize(xf)
    if (nsp == 1) enu(:, 2) = enu(:, 1)
  end subroutine mn_potential

  !> The solver on V + delta differs from the shifted parameters of V by its own discretisation error: it interpolates r V at the
  !> midpoints of its RK4 steps, and r delta is not a cubic in the mesh index.  So the difference must fall with the fourth power
  !> of the mesh step (a / 2: a factor 16); the shift itself is exact.
  subroutine exact_shift()
    type(radmesh_t) :: m
    real(dp), allocatable :: v(:, :), vs(:), y0(:, :, :), y1(:, :, :)
    real(dp) :: enu(0:2, 2), c, dpar(2), dy(2), alpha(0:2), errp(2), erra, w, ep2
    real(dp), parameter :: delta = 0.137_dp, amesh(2) = [0.012_dp, 0.006_dp]
    type(potpar_l_t) :: p0, p1
    type(potpar_t) :: q0, q1, a0, a1
    complex(dp) :: z, pf0, pf1, mu0, mu1, la0, la1
    integer :: l, ir, im
    character(len=16) :: tag
    alpha = standard_alpha(); w = 2.65_dp
    do ir = 1, 2
      c = merge(c_ry, c_nonrel, ir == 1)
      tag = merge('rel    ', 'non-rel', ir == 1)
      dpar = 0.0_dp; dy = 0.0_dp; errp = 0.0_dp
      do im = 2, 1, -1                                    ! the coarse mesh last: its parameters feed the checks below
        call mn_potential(c, amesh(im), m, v, enu, 1)
        if (allocated(vs)) deallocate (vs, y0, y1)
        allocate (vs(m%n), y0(2, 0:2, m%n), y1(2, 0:2, m%n))
        vs = v(:, 1) + delta
        do l = 0, 2
          call potpar_at_enu(m, v(:, 1), l, enu(l, 1), 25.0_dp, c, w, p0, y0)
          call hubbard_shift(p0, delta)
          call potpar_at_enu(m, vs, l, enu(l, 1) + delta, 25.0_dp, c, w, p1, y1)
          dpar(im) = max(dpar(im), abs(p1%enu - p0%enu), abs(p1%c - p0%c), abs(p1%sqrdel - p0%sqrdel), abs(p1%p - p0%p), &
                         abs(p1%gamma - p0%gamma), abs(p1%phi - p0%phi) / abs(p0%phi), &
                         abs(p1%phidot - p0%phidot) / abs(p0%phidot), abs(p1%dphi - p0%dphi), abs(p1%dphidot - p0%dphidot))
          dy(im) = max(dy(im), maxval(abs(y1 - y0)) / maxval(abs(y0)))
          q0%enu(l) = p0%enu; q0%c(l) = p0%c; q0%sqrdel(l) = p0%sqrdel; q0%p(l) = p0%p; q0%gamma(l) = p0%gamma
          q1%enu(l) = p0%enu - delta; q1%c(l) = p0%c - delta; q1%sqrdel(l) = p0%sqrdel; q1%p(l) = p0%p; q1%gamma(l) = p0%gamma
          ! exact potential function at a complex energy: P(z; V + delta) = P(z - delta; V)
          z = cmplx(enu(l, 1) + 0.05_dp, 0.03_dp, dp)
          call pfun_exact(m, vs, l, z, 25.0_dp, c, w, alpha(l), pf1, mu1, la1)
          call pfun_exact(m, v(:, 1), l, z - delta, 25.0_dp, c, w, alpha(l), pf0, mu0, la0)
          errp(im) = max(errp(im), abs(pf1 - pf0) / abs(pf0), abs(mu1 - mu0) / abs(mu0), abs(la1 - la0) / abs(la0))
        end do
      end do
      print '(a,a,a,6es10.2)', '    exact shift (', trim(tag), '): parameters, radial functions, exact P(z) at a = 0.012, 0.006: ', &
        dpar, dy, errp
      call check(dpar(1) < 1.0e-8_dp .and. dpar(2) < dpar(1) / 10.0_dp, '(S) '//trim(tag)// &
                 ': parameters of V + delta at e_nu + delta = shifted parameters of V (l = 0, 1, 2; difference O(a^4))')
      call check(dy(1) < 1.0e-8_dp .and. dy(2) < dy(1) / 10.0_dp, '(S) '//trim(tag)// &
                 ': the same radial functions phi, phidot, phiddot (difference O(a^4))')
      call check(errp(1) < 1.0e-8_dp .and. errp(2) < errp(1) / 10.0_dp, '(S) '//trim(tag)// &
                 ': exact P^alpha, dP/dz and lambda of V + delta at z = those of V at z - delta (difference O(a^4))')
      ! alpha representation and the two-parameter potential function (coarse mesh)
      q0%alpha_rep = q0%gamma; q1%alpha_rep = q1%gamma
      a0 = to_alpha(q0, alpha); a1 = to_alpha(q1, alpha)
      erra = max(maxval(abs((a0%c - a0%enu) - (a1%c - a1%enu))), maxval(abs(a0%c - a1%c - delta)), &
                 maxval(abs(a0%sqrdel - a1%sqrdel)), maxval(abs(a0%p - a1%p)), maxval(abs(o_alpha(a0, alpha) - o_alpha(a1, alpha))))
      call check(erra < 1.0e-13_dp, '(S) '//trim(tag)//': C^alpha moves by delta; C^alpha - E_nu, sqrt(Delta^alpha), p^alpha, o^alpha stay')
      ep2 = 0.0_dp
      do l = 0, 2
        z = cmplx(-0.3_dp, 0.02_dp, dp)
        ep2 = max(ep2, abs(ptwo(a0, l, z) - ptwo(a1, l, z - delta)))
      end do
      call check(ep2 < 1.0e-12_dp, '(S) '//trim(tag)//': two-parameter P^alpha(z) of the shift = P^alpha(z - delta)')
    end do
  end subroutine exact_shift

  complex(dp) function ptwo(q, l, z)
    type(potpar_t), intent(in) :: q
    integer, intent(in) :: l
    complex(dp), intent(in) :: z
    real(dp) :: al(0:2)
    al = standard_alpha()
    ptwo = (z - q%c(l)) / (q%sqrdel(l)**2 + (q%gamma(l) - al(l)) * (z - q%c(l)))
  end function ptwo

  !> bcc Fe at a free-atom potential: k-space parameters (spin 2), cell and cluster
  subroutine fe_setup(cell, cls, pps, alpha_sp, nelec)
    type(cell_t), intent(out) :: cell
    type(cluster_t), allocatable, intent(out) :: cls(:)
    type(potpar_t), intent(out) :: pps(1, 2)
    real(dp), intent(out) :: alpha_sp(0:2, 1), nelec
    type(asa_input_t) :: ai
    type(xc_lda_t) :: xf
    type(radmesh_t) :: m
    type(potpar_l_t) :: pl
    real(dp), allocatable :: v(:, :)
    real(dp) :: enu(0:2, 2), alat
    integer :: s, l
    alat = 2.8665_dp / 0.529177_dp
    cell%nat = 1; cell%avec = reshape([-0.5_dp, 0.5_dp, 0.5_dp, 0.5_dp, -0.5_dp, 0.5_dp, 0.5_dp, 0.5_dp, -0.5_dp], [3, 3])
    allocate (cell%tau(3, 1), cell%isp(1)); cell%tau = 0.0_dp; cell%isp = 1
    call setup_cell(cell)
    allocate (ai%cls(1))
    ai%cls(1)%z = 26.0_dp; ai%cls(1)%nval = 8; ai%cls(1)%nvl = [4, 4, 3]
    ai%cls(1)%core = core_shells_for([4, 4, 3, 4])
    ai%cls(1)%atom_shells = [ai%cls(1)%core, shell_t(4, 0, 2.0_dp), shell_t(3, 2, 6.0_dp)]
    ai%xc = 'vbh'; ai%nspin = 2; ai%zeta0 = 0.4_dp
    call make_radmesh(26.0_dp, cell%w * alat, 0.012_dp, m, c_ry)
    allocate (v(m%n, 2))
    call xc_init(xf, 'vbh')
    call atomic_start(ai, 1, m, c_ry, xf, 2, v, enu)
    call xc_finalize(xf)
    do s = 1, 2
      do l = 0, 2
        call potpar_at_enu(m, v(:, s), l, enu(l, s), 26.0_dp, c_ry, cell%w * alat, pl)
        pps(1, s)%enu(l) = pl%enu; pps(1, s)%c(l) = pl%c; pps(1, s)%sqrdel(l) = pl%sqrdel
        pps(1, s)%p(l) = pl%p; pps(1, s)%gamma(l) = pl%gamma; pps(1, s)%alpha_rep(l) = pl%gamma
      end do
    end do
    alpha_sp(:, 1) = standard_alpha()
    allocate (cls(1)); call build_cluster(cell, 1, 4.0_dp * cell%w, alpha_sp, cls(1))
    nelec = 8.0_dp
  end subroutine fe_setup

  !> E_F, band energy and the d sphere charge per spin of the parameters q with the d channel of spin s shifted by dl(s)
  subroutine bands_d(cell, cls, q, alpha_sp, nelec, h2, dl, ef, eband, nd, qat)
    type(cell_t), intent(in) :: cell
    type(cluster_t), intent(in) :: cls(:)
    type(potpar_t), intent(in) :: q(1, 2)
    real(dp), intent(in) :: alpha_sp(0:2, 1), nelec, dl(2)
    logical, intent(in) :: h2
    real(dp), intent(out) :: ef, eband, nd(2), qat(0:2, 0:2, 1, 2)
    type(potpar_t) :: qs(1, 2)
    integer :: s
    qs = q
    do s = 1, 2
      qs(1, s)%enu(2) = q(1, s)%enu(2) + dl(s); qs(1, s)%c(2) = q(1, s)%c(2) + dl(s)
    end do
    call bands_moments(cell, cls, qs, alpha_sp, 8, 2, nelec, 0.01_dp, 'tetra', ef, qat, h2, eband)
    do s = 1, 2
      nd(s) = qat(0, 2, 1, s)
      if (.not. h2) nd(s) = nd(s) + qs(1, s)%p(2) * qat(2, 2, 1, s)
    end do
  end subroutine bands_d

  subroutine kspace_identities()
    type(cell_t) :: cell
    type(cluster_t), allocatable :: cls(:)
    type(potpar_t) :: pps(1, 2), qa(1, 2)
    real(dp) :: alpha_sp(0:2, 1), nelec, ef0, eb0, nd0(2), q0(0:2, 0:2, 1, 2), ef1, eb1, nd1(2), q1(0:2, 0:2, 1, 2)
    real(dp) :: efp, ebp, ndp(2), efm, ebm, ndm(2), fd(2), dshift(2), dn(2), g(-1:1), ueff
    real(dp), parameter :: delta = 0.05_dp, h = 2.0e-4_dp
    integer :: ih, s, it, jf
    logical :: h2
    character(len=12) :: tag
    call fe_setup(cell, cls, pps, alpha_sp, nelec)
    do ih = 1, 2
      h2 = ih == 2
      tag = merge('second_order', 'full ASA    ', h2)
      ! every channel shifted: eigenvalues + delta
      call bands_d(cell, cls, pps, alpha_sp, nelec, h2, [0.0_dp, 0.0_dp], ef0, eb0, nd0, q0)
      qa = pps
      do s = 1, 2; qa(1, s)%enu = pps(1, s)%enu + delta; qa(1, s)%c = pps(1, s)%c + delta; end do
      call bands_d(cell, cls, qa, alpha_sp, nelec, h2, [0.0_dp, 0.0_dp], ef1, eb1, nd1, q1)
      call check(abs(ef1 - ef0 - delta) < 1.0e-10_dp .and. abs(eb1 - eb0 - nelec * delta) < 1.0e-9_dp .and. &
                 maxval(abs(q1(0, :, :, :) - q0(0, :, :, :))) < 1.0e-9_dp, &
                 '(K) '//trim(tag)//': a shift of every channel moves E_F by delta, the band energy by N delta')
      ! Hellmann-Feynman at fixed N: dE_band / ddelta_sigma = N_sigma (d sphere charge of the route)
      do s = 1, 2
        dshift = 0.0_dp; dshift(s) = h
        call bands_d(cell, cls, pps, alpha_sp, nelec, h2, dshift, efp, ebp, ndp, q1)
        call bands_d(cell, cls, pps, alpha_sp, nelec, h2, -dshift, efm, ebm, ndm, q1)
        fd(s) = (ebp - ebm) / (2.0_dp * h)
      end do
      print '(a,a,a,2f12.7,a,2f12.7)', '    ', tag, ': dE_band/ddelta per spin', fd, '   N_d per spin', nd0
      call check(maxval(abs(fd - nd0)) < 2.0e-5_dp, '(K) '//trim(tag)//': dE_band/ddelta_sigma = N_sigma (Hellmann-Feynman)')
      ! the fixed point V_in = V[N] at this potential (U_eff = 3 eV), then E_band - V_in N + E_U[N] is stationary in V_in
      ueff = hubbard_ueff_ry(3.0_dp, 0.0_dp)
      dshift = 0.0_dp
      do it = 1, 200
        call bands_d(cell, cls, pps, alpha_sp, nelec, h2, dshift, ef1, eb1, nd1, q1)
        dn = hubbard_potential(ueff, nd1) - dshift
        if (maxval(abs(dn)) < 1.0e-11_dp) exit
        dshift = dshift + 0.5_dp * dn
      end do
      call check(maxval(abs(dn)) < 1.0e-11_dp, '(K) '//trim(tag)//': the d shift reaches V_in = V[N] at this potential')
      do jf = -1, 1
        call bands_d(cell, cls, pps, alpha_sp, nelec, h2, dshift + jf * 1.0e-3_dp, ef1, eb1, nd1, q1)
        g(jf) = eb1 - sum((dshift + jf * 1.0e-3_dp) * nd1) + sum(hubbard_energy(ueff, nd1))
        if (jf == 1) ebp = eb1
        if (jf == -1) ebm = eb1
      end do
      print '(a,a,a,es10.2,a,es10.2)', '    ', tag, ': first difference of E_band - V N + E_U ', (g(1) - g(-1)) / 2.0e-3_dp, &
        ', of E_band alone ', (ebp - ebm) / 2.0e-3_dp
      call check(abs(g(1) - g(-1)) < 1.0e-4_dp * abs(ebp - ebm), &
                 '(K) '//trim(tag)//': E_band - V_in N + E_U[N] stationary in V_in at the fixed point (first order < 1e-4 of E_band)')
    end do
  end subroutine kspace_identities

  !> asa_scf with +U on bcc Fe, to self-consistency (nk 6: cheap, not a converged k mesh), and the same without +U
  subroutine kspace_scf()
    type(asa_input_t) :: inp
    type(asa_result_t) :: res, r0
    type(cell_t) :: cell
    type(potpar_l_t) :: pl
    real(dp) :: dmax, ueff, nd(2)
    integer :: s, l
    ueff = hubbard_ueff_ry(2.0_dp, 0.0_dp)
    allocate (inp%cls(1))
    inp%cls(1)%z = 26.0_dp; inp%cls(1)%nval = 8; inp%cls(1)%nvl = [4, 4, 3]
    inp%cls(1)%core = core_shells_for([4, 4, 3, 4])
    inp%cls(1)%atom_shells = [inp%cls(1)%core, shell_t(4, 0, 2.0_dp), shell_t(3, 2, 6.0_dp)]
    inp%alat = 2.8665_dp / 0.529177_dp; inp%nspin = 2; inp%zeta0 = 0.4_dp; inp%nk = 6; inp%maxit = 120; inp%beta = 0.3_dp
    inp%tol = 1.0e-7_dp
    cell%nat = 1; cell%avec = reshape([-0.5_dp, 0.5_dp, 0.5_dp, 0.5_dp, -0.5_dp, 0.5_dp, 0.5_dp, 0.5_dp, -0.5_dp], [3, 3])
    allocate (cell%tau(3, 1), cell%isp(1)); cell%tau = 0.0_dp; cell%isp = 1
    call setup_cell(cell); inp%cls(1)%sws = cell%w * inp%alat
    call asa_scf(inp, cell, r0)
    inp%cls(1)%hub_u = ueff
    call asa_scf(inp, cell, res)
    do s = 1, 2
      nd(s) = res%cls(1)%q(0, 2, s) + res%cls(1)%pp(2, s)%p * res%cls(1)%q(2, 2, s)
    end do
    print '(a,l2,i4,a,2f10.6,a,2f9.5,a,f10.6,a,2f8.4)', '    asa_scf +U 2 eV: converged, iterations', res%converged, res%iter, &
      '  shift', res%cls(1)%hub_v, '  N_d', nd, '  E_U', res%eterm(et_hubbard), '  moment (U = 0, U)', r0%cls(1)%moment, &
      res%cls(1)%moment
    call check(r0%converged .and. res%converged, '(C) asa_scf: U = 0 and U_eff = 2 eV converge (dV < 1e-7 Ry)')
    call check(maxval(abs(res%cls(1)%hub_v - hubbard_potential(ueff, nd))) < 1.0e-5_dp, &
               '(C) asa_scf: at the fixed point the shift is V_sigma of the output d charges')
    call check(all(abs(res%cls(1)%hub_v) <= 0.5_dp * ueff), '(C) asa_scf: the shift lies in [-U_eff/2, U_eff/2]')
    dmax = 0.0_dp
    do s = 1, 2
      do l = 0, 2
        if (l < 2) then
          call potpar_at_enu(res%cls(1)%mesh, res%cls(1)%v(:, s), l, res%cls(1)%enu(l, s), 26.0_dp, c_ry, cell%w * inp%alat, pl)
        else
          call potpar_at_enu(res%cls(1)%mesh, res%cls(1)%v(:, s), l, res%cls(1)%enu(l, s) - res%cls(1)%hub_v(s), 26.0_dp, c_ry, &
                             cell%w * inp%alat, pl)
          call hubbard_shift(pl, res%cls(1)%hub_v(s))
        end if
        dmax = max(dmax, abs(pl%enu - res%cls(1)%pp(l, s)%enu), abs(pl%c - res%cls(1)%pp(l, s)%c), &
                   abs(pl%sqrdel - res%cls(1)%pp(l, s)%sqrdel), abs(pl%p - res%cls(1)%pp(l, s)%p))
      end do
    end do
    call check(dmax < 1.0e-14_dp, '(C) asa_scf: s, p parameters of V at E_nu; d of V at E_nu - V_sigma, shifted (l = 0, 1 untouched)')
    call check_close(sum(res%eterm), res%etot, 1.0e-8_dp, '(C) asa_scf: the energy terms (with et_hubbard) sum to E_tot')
    call check_close(res%eterm(et_hubbard), sum(hubbard_energy(ueff, nd)), 1.0e-6_dp, &
                     '(C) asa_scf: et_hubbard = E_U of the d sphere charges')
    call check(r0%eterm(et_hubbard) == 0.0_dp, '(C) asa_scf without +U: et_hubbard = 0')
    call check(abs(res%cls(1)%moment) > abs(r0%cls(1)%moment) + 0.05_dp, &
               '(C) asa_scf: +U enlarges the moment of bcc Fe (exchange splitting grows by U_eff m_d / 5)')
    ! [scf] mixing options change the path, not the fixed point: the valence metric with the step limit in the norm, and the
    ! stop on the E_nu residual as well, reach the same state (+U on, so the +U entries of the metric are exercised)
    block
      type(asa_result_t) :: rm, re
      inp%mix_metric = 'valence'; inp%step_limit = 'norm'
      call asa_scf(inp, cell, rm)
      inp%mix_metric = 'radial'; inp%step_limit = 'point'; inp%converge_enu = .true.
      call asa_scf(inp, cell, re)
      inp%converge_enu = .false.
      print '(a,3i4,a,2es10.2,a,2es10.2,a,es9.2,a,es9.2)', '    mixing options: iterations (default, valence+norm, E_nu stop)', &
        res%iter, rm%iter, re%iter, '  dE', rm%etot - res%etot, re%etot - res%etot, '  dm', &
        rm%cls(1)%moment - res%cls(1)%moment, re%cls(1)%moment - res%cls(1)%moment, &
        '  E_nu residual (default, E_nu stop)', res%hist_denu(res%iter), ' ', re%hist_denu(re%iter)
      call check(rm%converged .and. re%converged, '(M) asa_scf: valence metric + norm step limit, and the E_nu stop, converge')
      call check(abs(rm%etot - res%etot) < 1.0e-6_dp .and. abs(rm%cls(1)%moment - res%cls(1)%moment) < 1.0e-5_dp, &
                 '(M) valence metric + norm step limit: the same fixed point (E 1e-6 Ry, m 1e-5)')
      call check(abs(re%etot - res%etot) < 1.0e-6_dp .and. abs(re%cls(1)%moment - res%cls(1)%moment) < 1.0e-5_dp, &
                 '(M) E_nu stop: the same fixed point (E 1e-6 Ry, m 1e-5)')
      call check(re%hist_denu(re%iter) < inp%tol, '(M) E_nu stop: the last E_nu residual is below the tolerance')
    end block
  end subroutine kspace_scf

  subroutine input_keys()
    type(run_input_t) :: inp
    character(len=:), allocatable :: msg
    character(len=*), parameter :: f = 'build/test_hubbard_tmp.toml'
    character(len=1), parameter :: nl = new_line('a')
    character(len=*), parameter :: head = '[structure]'//nl//'lattice = "bcc"'//nl//'alat = 2.87'//nl//'centering = "I"'//nl// &
      '[[sublattice]]'//nl//'name = "bcc"'//nl//'positions = [[0.0, 0.0, 0.0]]'//nl//'species = ["Fe"]'//nl// &
      '[scf]'//nl//'spin = 2'//nl
    character(len=*), parameter :: sp0 = '[[species]]'//nl//'symbol = "Fe"'//nl//'z = 26'//nl//'nval = 8'//nl// &
      'konfig = [4, 4, 3, 4]'//nl//'occupations = [2.0, 6.0]'//nl
    call put(head//sp0//'hubbard_u = 4'//nl//'hubbard_j = 0.9'//nl)
    call read_run_input(f, inp, msg)
    call check(len(msg) == 0, '(I) hubbard_u, hubbard_j accepted')
    if (len(msg) > 0) print '(4x,a)', msg
    call check(abs(inp%species(1)%hub_ueff - 3.1_dp / ry_to_ev) < 1.0e-14_dp .and. inp%species(1)%hub_l == 2, &
               '(I) U_eff = (U - J) / Ry in eV, hubbard_l defaults to 2')
    call class_species(inp)
    call check(abs(inp%ci%spec(1)%hub_u - 3.1_dp / ry_to_ev) < 1.0e-14_dp, '(I) U_eff copied to the class SCF species')
    call check(index(inp%resolved, 'hubbard_u = 4') > 0 .and. index(inp%resolved, 'hubbard_j = 0.9') > 0 .and. &
               index(inp%resolved, 'hubbard_l = 2') > 0, '(I) resolved input: hubbard_u, hubbard_j and the default hubbard_l')
    call put(head//sp0)
    call read_run_input(f, inp, msg)
    call check(len(msg) == 0 .and. inp%species(1)%hub_ueff == 0.0_dp .and. index(inp%resolved, 'hubbard') == 0, &
               '(I) without hubbard_u: no +U and no hubbard key in the resolved input')
    call put(head//sp0//'hubbard_u = -1.0'//nl)
    call read_run_input(f, inp, msg)
    call check(index(msg, 'hubbard_u') > 0, '(I) negative hubbard_u rejected')
    call put(head//sp0//'hubbard_u = 2.0'//nl//'hubbard_j = 3.0'//nl)
    call read_run_input(f, inp, msg)
    call check(index(msg, 'hubbard_j') > 0, '(I) hubbard_j > hubbard_u rejected')
    call put(head//sp0//'hubbard_j = 1.0'//nl)
    call read_run_input(f, inp, msg)
    call check(index(msg, 'need hubbard_u') > 0, '(I) hubbard_j without hubbard_u rejected')
    call put(head//sp0//'hubbard_u = 4.0'//nl//'hubbard_l = 3'//nl)
    call read_run_input(f, inp, msg)
    call check(index(msg, 'only 2') > 0, '(I) hubbard_l = 3 rejected')
    call put(head//sp0//'hubbard_x = 4.0'//nl)
    call read_run_input(f, inp, msg)
    call check(index(msg, 'unknown key') > 0, '(I) unknown species key rejected')
    call put('[calculation]'//nl//'method = "kspace"'//nl//head//sp0//'hubbard_u = 5.0'//nl//'hubbard_j = 1.0'//nl)
    call read_run_input(f, inp, msg)
    call check(len(msg) == 0, '(I) method = kspace with +U accepted')
    if (len(msg) == 0) call check(abs(inp%li%species(1)%hub_ueff - 4.0_dp / ry_to_ev) < 1.0e-14_dp, &
                                  '(I) U_eff copied to the k-space species')
  end subroutine input_keys

  subroutine put(text)
    character(len=*), intent(in) :: text
    integer :: u
    open (newunit=u, file='build/test_hubbard_tmp.toml', status='replace'); write (u, '(a)') text; close (u)
  end subroutine put
end program test_hubbard
