!> Self-consistent TB-LMTO-ASA for ordered cells: any number of atoms, any number of inequivalent
!> classes (own sphere radius, Z, core, valence), collinear spin polarisation.  Own radial solver,
!> relaxed core in the sphere (Hankel tail at S), neutral-sphere Hartree (+ optional Madelung shift),
!> libxc, first-order ASA bands, moments -> charge, E_nu to band centre, potential mixing.
!> Every parameter is generated here; nothing tabulated.
!> +U (asr_hubbard; manual/src/theory/hubbard.md): the same model as asr_class_scf.  A class whose species sets U_eff > 0 gets
!> the shift V_sigma = U_eff (1/2 - N_sigma / 5) on its d channel, N_sigma the d sphere charge (q0 + p^gamma q2; q0 with
!> second_order).  E_nu and C of that channel move by V_sigma at the radial functions of V at e_nu (exact); V_sigma,in is mixed
!> with the potentials; et_dc gains -sum V_sigma,in N_sigma and et_hubbard holds E_U of the output charges.
module asr_asa
  use asr_lapack, only: zheev, zhegv
  use asr_kinds, only: dp, pi
  use asr_radial
  use asr_xc
  use asr_atom, only: cumint, poisson_hartree, shell_t, solve_atom, atom_result_t
  use asr_potpar, only: potpar_l_t, potpar_at_enu, clamp_enu
  use asr_hubbard, only: hubbard_l, hubbard_potential, hubbard_energy, hubbard_shift
  use asr_lmto_ham, only: potpar_t, to_alpha, o_alpha
  use asr_lmto_cell
  use asr_ewald, only: madelung_phi
  use asr_mixing, only: anderson_t, anderson_init, anderson_step, mix_to_come, mix_drift_limit
  use asr_tetra, only: tetra_weights, tetra_fermi
  use asr_strconst, only: sphere_alpha
  use asr_runstats
  implicit none
  private
  public :: asa_class_t, asa_input_t, asa_class_result_t, asa_result_t, asa_scf, core_shells_for, asa_dos, atomic_start, bands_moments
  public :: class_alpha

  type :: asa_class_t
    real(dp) :: z = 0.0_dp
    real(dp) :: sws = 0.0_dp                !! sphere radius (Bohr)
    integer :: nval = 0                     !! valence electrons per atom of this class
    integer :: nvl(0:2) = [4, 4, 3]         !! valence principal quantum numbers (s,p,d)
    type(shell_t), allocatable :: core(:)
    type(shell_t), allocatable :: atom_shells(:)   !! neutral free atom, all shells (starting potential)
    real(dp) :: spin_sign = 1.0_dp          !! sign of the starting spin polarisation (zeta0) of this class
    real(dp) :: hub_u = 0.0_dp              !! +U on the d shell (asr_hubbard): U_eff = U - J (Ry); 0 = no +U
  end type asa_class_t

  type :: asa_input_t
    type(asa_class_t), allocatable :: cls(:)
    real(dp) :: alat = 0.0_dp               !! lattice constant (Bohr)
    character(len=8) :: xc = 'vbh'
    real(dp) :: sigma = 0.7_dp              !! hard-core screening
    real(dp) :: alpha_scale = 1.0_dp        !! diagnostic: screening constants times this factor
    logical :: std_alpha = .false.          !! diagnostic: the recursion's set (standard, scaled to each sphere) instead of sigma's
    integer :: nspin = 1
    integer :: nk = 12
    character(len=8) :: bz = 'tetra'        !! BZ integration: 'tetra' (linear tetrahedra) | 'gauss'
    real(dp) :: smear = 0.01_dp             !! Gaussian smearing (Ry), used when bz = 'gauss'
    real(dp) :: beta = 0.3_dp               !! potential mixing
    integer :: maxit = 100
    real(dp) :: tol = 1.0e-6_dp
    logical :: relativistic = .true.
    real(dp) :: zeta0 = 0.0_dp              !! initial spin polarisation of the atomic start (nspin = 2)
    integer :: mix_history = 8              !! Anderson mixing history
    real(dp) :: dvmax = 0.15_dp             !! safety clamp: max change of the potential per iteration, per point (Ry)
    real(dp) :: denumax = 0.08_dp           !! safety clamp: max change of E_nu per iteration (Ry)
    character(len=8) :: mix_metric = 'radial'   !! Anderson metric: 'radial' | 'valence' (as asr_class_scf)
    character(len=8) :: step_limit = 'point'    !! step limit dvmax: 'point' (per mesh point) | 'norm' (one scale of the step)
    logical :: converge_enu = .false.           !! stop on max(dV, max |E_nu,out - E_nu,in|)
    logical :: second_order = .false.       !! diagnostic: orthogonal H = E_nu + h - h o h instead of the generalised problem; it depends on
                                            !! alpha, so it is the recursion Hamiltonian only with std_alpha
    logical :: trace = .false.              !! print per iteration, class and spin: E_nu, C, sqrt(Delta)_d, q0, V(S), Madelung shift
  end type asa_input_t

  type :: asa_class_result_t
    type(radmesh_t) :: mesh
    real(dp), allocatable :: v(:, :)        !! (n, spin) true potential
    real(dp), allocatable :: nrad(:, :)     !! (n, spin) radial charge 4 pi r^2 rho
    type(potpar_l_t) :: pp(0:2, 2)          !! gamma-rep parameters at converged E_nu, (l, spin)
    real(dp) :: q(0:2, 0:2, 2) = 0.0_dp     !! gamma-rep moments (k, l, spin) per atom
    real(dp) :: enu(0:2, 2) = 0.0_dp
    real(dp) :: moment = 0.0_dp             !! spin moment inside the sphere (mu_B per atom)
    real(dp) :: qnet = 0.0_dp               !! electrons in sphere - Z
    real(dp) :: hub_v(2) = 0.0_dp           !! +U: shift V_sigma of the d channel per spin (Ry), the one in pp and enu
  end type asa_class_result_t

  type :: asa_result_t
    type(asa_class_result_t), allocatable :: cls(:)
    real(dp) :: ef = 0.0_dp, dv = 0.0_dp
    real(dp) :: moment_cell = 0.0_dp
    real(dp) :: etot = 0.0_dp               !! total energy per atom of the cell (Ry; Kohn-Sham form as asr_class_scf)
    !> last iteration, per cell (Ry): the valence band energy used in etot (from the moments), and the occupied eigenvalue sum
    !> of the bands themselves (the same weights).  They must be equal.
    real(dp) :: eband = 0.0_dp, sumev = 0.0_dp
    integer :: iter = 0
    logical :: converged = .false.
    !> E_nu channels held at the top margin of their band window (clamp_enu) in the last iteration / in the whole run.
    !> nclamp > 0: the result depends on the window margin and is reported as not converged.
    integer :: nclamp = 0, nclamp_run = 0
    !> E_nu channels held at the floor of their window (D_l = l) in the last iteration.  The E_nu target is clamped to the same
    !> window, so such a channel is a true fixed point (a convention, as Questaal's floor on pnu).
    integer :: nfloor = 0
    !! SCF history, rows 1:iter (dV in Ry; moment in mu_B and qnet in electrons per class; total energy per atom in Ry)
    real(dp), allocatable :: hist_dv(:), hist_ef(:), hist_moment(:, :), hist_qnet(:, :), hist_etot(:)
    real(dp), allocatable :: hist_denu(:)            !! max |E_nu,out - E_nu,in| per iteration (Ry)
    real(dp), allocatable :: hist_drift(:)           !! charge or moment change still to come (asr_mixing::mix_to_come), per iteration
    !> report data, last iteration.  eterm(n_et): the terms of etot per atom (asr_runstats et_*; their sum is etot to rounding;
    !> et_sim is 0: no alloy); ecomp(n_et, class): the same per atom of the class (eterm = sum_c natc_c ecomp(:, c) / nat).
    real(dp) :: eterm(n_et) = 0.0_dp
    real(dp), allocatable :: ecomp(:, :)
    real(dp), allocatable :: hist_wall(:)   !! wall seconds per iteration
    type(run_timer_t) :: timer              !! wall / CPU time per part of the run (asr_runstats)
  end type asa_result_t

contains

  !> Screening constants (s, p, d) of class ic in units of w^(2l+1), w = avw the average WS radius (Bohr), times alpha_scale.
  !> Default: hard spheres of radius sigma S_ic, alpha_l = (sigma S_ic / w)^(2l+1) / (2 (2l+1)) (alpha_from_sigma).  This set
  !> follows the sphere of the class.  std_alpha: the recursion's set, the standard set scaled to the sphere of the class,
  !> standard_alpha (S_ic / w)^(2l+1) (asr_strconst::sphere_alpha; equal spheres: the standard set).  With
  !> second_order it gives the H^(2) of route edc, also for unequal spheres.  The full ASA problem (second_order = false) does
  !> not depend on the choice, apart from the cluster truncation of S^alpha (manual, TB-LMTO-ASA, unequal spheres).
  pure function class_alpha(inp, ic, avw) result(al)
    type(asa_input_t), intent(in) :: inp
    integer, intent(in) :: ic
    real(dp), intent(in) :: avw
    real(dp) :: al(0:2)
    if (inp%std_alpha) then
      al = inp%alpha_scale * sphere_alpha(inp%cls(ic)%sws / avw)
    else
      al = inp%alpha_scale * alpha_from_sigma(inp%sigma, inp%cls(ic)%sws / avw)
    end if
  end function class_alpha

  function core_shells_for(nvl) result(sh)
    integer, intent(in) :: nvl(0:3)
    type(shell_t), allocatable :: sh(:)
    type(shell_t) :: tmp(40)
    integer :: l, n, k
    k = 0
    do l = 0, 3
      do n = l + 1, nvl(l) - 1
        k = k + 1; tmp(k) = shell_t(n, l, real(2 * (2 * l + 1), dp))
      end do
    end do
    allocate (sh(k)); sh = tmp(1:k)
  end function core_shells_for

  subroutine asa_scf(inp, cell, res, verbose)
    type(asa_input_t), intent(in) :: inp
    type(cell_t), intent(in) :: cell
    type(asa_result_t), intent(out) :: res
    logical, intent(in), optional :: verbose

    type(xc_lda_t) :: xf
    type(cluster_t), allocatable :: cls(:)
    type(potpar_t), allocatable :: pps(:, :)          ! (class, spin)
    type(potpar_l_t) :: ppl
    real(dp), allocatable :: alpha_sp(:, :), vnew(:, :), exc(:), vxc(:, :), rho(:, :), vh(:), ntot(:), tmp(:), cum(:)
    real(dp), allocatable :: y(:, :, :, :, :), yc(:, :, :), qat(:, :, :, :), qcl(:, :, :, :), enu(:, :, :), vmad(:)
    real(dp), allocatable :: nval(:, :, :), ncore(:, :, :), vold(:, :, :)
    integer, allocatable :: natc(:)
    real(dp), allocatable :: phimad(:, :), qatom(:), vmad_at(:), xin(:), xout(:), xnext(:), wmix(:)
    integer, allocatable :: offx(:)
    integer :: nx, ii
    type(anderson_t) :: mixer
    real(dp) :: c, avw, ef, nelec, dv, dvc, e, ratio, qcore_s, qval_s, etot, sumev, eband
    real(dp), allocatable :: esum(:)
    integer :: ncl, nsp, it, ic, s, l, is, k, n, ia, nod, cside
    real(dp) :: etgt
    logical :: lmv
    logical :: vb, core_ok
    type(asa_class_result_t), allocatable :: cr(:)
    real(dp) :: tw0, tc0, tw_it
    real(dp), allocatable :: ecl(:, :)
    logical, allocatable :: hub_on(:)                  ! +U: classes with U_eff > 0
    real(dp), allocatable :: hubv(:, :), hubo(:, :)    ! +U: shift V_sigma (Ry) of the d channel, input (mixed) and output
    integer :: offh, nhub
    real(dp) :: eh, qd, denu, astep, smax, sw
    real(dp), allocatable :: wval(:)                  ! valence metric of the potentials (mix_metric = 'valence')
    integer :: nptclamp

    tw0 = wall_seconds(); tc0 = cpu_seconds()
    call timer_start(res%timer, tb_setup)
    vb = .false.; if (present(verbose)) vb = verbose
    ncl = size(inp%cls); nsp = inp%nspin
    c = c_nonrel; if (inp%relativistic) c = c_ry
    avw = cell%w * inp%alat
    allocate (cr(ncl), alpha_sp(0:2, ncl), pps(ncl, nsp), natc(ncl), enu(0:2, nsp, ncl), vmad(ncl))
    natc = 0
    do ia = 1, cell%nat; natc(cell%isp(ia)) = natc(cell%isp(ia)) + 1; end do
    nelec = 0.0_dp
    do ia = 1, cell%nat; nelec = nelec + real(inp%cls(cell%isp(ia))%nval, dp); end do
    call xc_init(xf, inp%xc)
    allocate (res%hist_dv(inp%maxit), res%hist_ef(inp%maxit), res%hist_moment(inp%maxit, ncl), res%hist_qnet(inp%maxit, ncl), &
              res%hist_etot(inp%maxit), esum(ncl))
    res%hist_dv = 0.0_dp; res%hist_ef = 0.0_dp; res%hist_moment = 0.0_dp; res%hist_qnet = 0.0_dp; res%hist_etot = 0.0_dp
    allocate (res%hist_denu(inp%maxit), res%hist_drift(inp%maxit)); res%hist_denu = 0.0_dp; res%hist_drift = huge(1.0_dp)
    allocate (res%hist_wall(inp%maxit), ecl(n_et, ncl)); res%hist_wall = 0.0_dp; ecl = 0.0_dp
    vmad = 0.0_dp
    allocate (phimad(cell%nat, cell%nat), qatom(cell%nat), vmad_at(cell%nat))
    call madelung_phi(cell%avec, cell%tau, inp%alat, phimad)

    do ic = 1, ncl
      call make_radmesh(inp%cls(ic)%z, inp%cls(ic)%sws, 0.012_dp, cr(ic)%mesh, c)
      n = cr(ic)%mesh%n
      allocate (cr(ic)%v(n, nsp), cr(ic)%nrad(n, nsp))
      alpha_sp(:, ic) = class_alpha(inp, ic, avw)
    end do
    allocate (cls(cell%nat))
    do ia = 1, cell%nat
      call build_cluster(cell, ia, 4.0_dp * cell%w, alpha_sp, cls(ia))
    end do
    allocate (offx(ncl + 1)); offx(1) = 0
    do ic = 1, ncl; offx(ic + 1) = offx(ic) + cr(ic)%mesh%n * nsp + 3 * nsp; end do
    nx = offx(ncl + 1)
    ! +U: the shift of every +U class and spin follows in the mixing vector; it starts at zero (the free-atom start has none).
    ! The E_nu entries are e_nu of the radial equation in V; the Hamiltonian's E_nu of a +U d channel is e_nu + V_sigma.
    allocate (hub_on(ncl), hubv(2, ncl), hubo(2, ncl)); hubv = 0.0_dp; hubo = 0.0_dp
    hub_on = [(inp%cls(ic)%hub_u > 0.0_dp, ic=1, ncl)]
    offh = nx; nhub = count(hub_on) * nsp; nx = nx + nhub
    allocate (xin(nx), xout(nx), xnext(nx))
    call anderson_init(mixer, nx, inp%mix_history)

    ! ---- starting potentials: superposed free atoms, spin-split by zeta0
    do ic = 1, ncl
      n = cr(ic)%mesh%n
      allocate (rho(n, 2), exc(n), vxc(n, 2))
      call timer_stop(res%timer, tb_setup); call timer_start(res%timer, tb_atom)
      call atomic_start(inp, ic, cr(ic)%mesh, c, xf, nsp, cr(ic)%v, enu(:, :, ic))
      call timer_stop(res%timer, tb_atom); call timer_start(res%timer, tb_setup)
      deallocate (rho, exc, vxc)
    end do
    call timer_stop(res%timer, tb_setup)

    do it = 1, inp%maxit
      tw_it = wall_seconds()
      do ic = 1, ncl
        n = cr(ic)%mesh%n
        do s = 1, nsp
          xin(offx(ic) + (s - 1) * n + 2:offx(ic) + s * n) = cr(ic)%v(2:n, s) + 2.0_dp * inp%cls(ic)%z / cr(ic)%mesh%r(2:n)
          xin(offx(ic) + (s - 1) * n + 1) = xin(offx(ic) + (s - 1) * n + 2)
          xin(offx(ic) + n * nsp + 3 * (s - 1) + 1:offx(ic) + n * nsp + 3 * s) = enu(:, s, ic)
        end do
      end do
      ii = offh
      do ic = 1, ncl
        if (.not. hub_on(ic)) cycle
        do s = 1, nsp; ii = ii + 1; xin(ii) = hubv(s, ic); end do
      end do
      ! (1) potential parameters at E_nu, per class / spin / l
      call timer_start(res%timer, tb_params)
      do ic = 1, ncl
        n = cr(ic)%mesh%n
        if (.not. allocated(y)) allocate (y(2, 0:2, maxval(cr(:)%mesh%n), 0:2, 2 * ncl))
        do s = 1, nsp
          do l = 0, 2
            call potpar_at_enu(cr(ic)%mesh, cr(ic)%v(:, s), l, enu(l, s, ic), inp%cls(ic)%z, c, avw, ppl, &
                               y(:, :, 1:n, l, 2 * (ic - 1) + s))
            ! +U: the d channel of V + V_sigma; the radial functions y stay those of V at e_nu (asr_hubbard, exact)
            if (l == hubbard_l .and. hub_on(ic)) call hubbard_shift(ppl, hubv(s, ic))
            cr(ic)%pp(l, s) = ppl
            pps(ic, s)%enu(l) = ppl%enu; pps(ic, s)%c(l) = ppl%c; pps(ic, s)%sqrdel(l) = ppl%sqrdel
            pps(ic, s)%p(l) = ppl%p; pps(ic, s)%gamma(l) = ppl%gamma; pps(ic, s)%alpha_rep(l) = ppl%gamma
          end do
        end do
      end do
      call timer_stop(res%timer, tb_params)
      ! (2) bands, common Fermi level, moments per atom -> per class
      call timer_start(res%timer, tb_bands)
      if (allocated(qat)) deallocate (qat)
      allocate (qat(0:2, 0:2, cell%nat, nsp))
      call bands_moments(cell, cls, pps, alpha_sp, inp%nk, nsp, nelec, inp%smear, inp%bz, ef, qat, inp%second_order, sumev)
      call timer_stop(res%timer, tb_bands)
      call timer_start(res%timer, tb_density)
      do ic = 1, ncl
        cr(ic)%q = 0.0_dp
        do ia = 1, cell%nat
          if (cell%isp(ia) == ic) cr(ic)%q(:, :, 1:nsp) = cr(ic)%q(:, :, 1:nsp) + qat(:, :, ia, 1:nsp) / real(natc(ic), dp)
        end do
      end do
      ! (3) charge densities per class / spin (valence from moments, core relaxed in V_s)
      if (.not. allocated(vnew)) allocate (vnew(maxval(cr(:)%mesh%n), nsp))
      dv = 0.0_dp; denu = 0.0_dp
      do ic = 1, ncl
        n = cr(ic)%mesh%n
        allocate (nval(n, nsp, 1), ncore(n, nsp, 1), tmp(n), cum(n), yc(2, 0:0, n))
        nval = 0.0_dp; ncore = 0.0_dp; esum(ic) = 0.0_dp; ecl(:, ic) = 0.0_dp
        if (ic == 1) eband = 0.0_dp
        do s = 1, nsp
          do l = 0, 2
            k = 2 * (ic - 1) + s
            ! band energy of the channel.  Generalised problem: e z^T O z = z^T H z = sum_RL [q1 + E_nu (q0 + p^gamma q2)], E_nu
            ! times the sphere charge.  second_order: the q_k are energy moments and the sphere charge is q0.  E_nu is the
            ! Hamiltonian's (pps: with the +U shift of a d channel)
            e = cr(ic)%q(1, l, s) + pps(ic, s)%enu(l) * cr(ic)%q(0, l, s)
            if (.not. inp%second_order) e = e + pps(ic, s)%enu(l) * cr(ic)%pp(l, s)%p * cr(ic)%q(2, l, s)
            esum(ic) = esum(ic) + e; eband = eband + natc(ic) * e; ecl(et_band, ic) = ecl(et_band, ic) + e
            nval(:, s, 1) = nval(:, s, 1) &
              + cr(ic)%q(0, l, s) * (y(1, 0, 1:n, l, k)**2 + y(2, 0, 1:n, l, k)**2 / c**2) &
              + 2.0_dp * cr(ic)%q(1, l, s) * (y(1, 0, 1:n, l, k) * y(1, 1, 1:n, l, k) + y(2, 0, 1:n, l, k) * y(2, 1, 1:n, l, k) / c**2) &
              + cr(ic)%q(2, l, s) * (y(1, 1, 1:n, l, k)**2 + y(2, 1, 1:n, l, k)**2 / c**2)
            ! second_order: the recursion's form M2 (phidot^2 + phi phiddot) (int = 0), so the sphere charge is M0, not M0 + p M2
            if (inp%second_order) nval(:, s, 1) = nval(:, s, 1) &
              + cr(ic)%q(2, l, s) * (y(1, 0, 1:n, l, k) * y(1, 2, 1:n, l, k) + y(2, 0, 1:n, l, k) * y(2, 2, 1:n, l, k) / c**2)
          end do
          do is = 1, size(inp%cls(ic)%core)
            nod = inp%cls(ic)%core(is)%n - inp%cls(ic)%core(is)%l - 1
            call bound_state(cr(ic)%mesh, cr(ic)%v(:, s), inp%cls(ic)%core(is)%l, nod, inp%cls(ic)%z, c, n, &
                             -1.6_dp * inp%cls(ic)%z**2 - 20.0_dp, cr(ic)%v(n, s) - 1.0e-6_dp, e, yc, core_ok)
            if (.not. core_ok .and. vb) print '(a,i0,a,i0)', '    warning: core state not bracketed (n,l)=', inp%cls(ic)%core(is)%n, ',', inp%cls(ic)%core(is)%l
            ncore(:, s, 1) = ncore(:, s, 1) + inp%cls(ic)%core(is)%occ / real(nsp, dp) * (yc(1, 0, :)**2 + yc(2, 0, :)**2 / c**2)
            esum(ic) = esum(ic) + inp%cls(ic)%core(is)%occ / real(nsp, dp) * e
            ecl(et_core, ic) = ecl(et_core, ic) + inp%cls(ic)%core(is)%occ / real(nsp, dp) * e
          end do
        end do
        cr(ic)%nrad = nval(:, :, 1) + ncore(:, :, 1)
        if (trim(inp%mix_metric) == 'valence' .and. .not. allocated(wmix)) then   ! the valence metric, from the first iteration
          if (.not. allocated(wval)) allocate (wval(nx))
          do s = 1, nsp
            wval(offx(ic) + (s - 1) * n + 1:offx(ic) + s * n) = natc(ic) * max(nval(1:n, s, 1), 0.0_dp) * cr(ic)%mesh%drdt(1:n)
          end do
        end if
        do s = 1, nsp
          tmp(1) = 0.0_dp
          tmp(2:n) = cr(ic)%nrad(2:n, s) * (cr(ic)%v(2:n, s) + 2.0_dp * inp%cls(ic)%z / cr(ic)%mesh%r(2:n))
          call cumint(cr(ic)%mesh, tmp, cum); esum(ic) = esum(ic) - cum(n); ecl(et_dc, ic) = ecl(et_dc, ic) - cum(n)
        end do
        ! +U: double counting of the input shift, E_U of the output d charges, and the output shift (as asr_class_scf)
        if (hub_on(ic)) then
          do s = 1, nsp
            qd = cr(ic)%q(0, hubbard_l, s)
            if (.not. inp%second_order) qd = qd + cr(ic)%pp(hubbard_l, s)%p * cr(ic)%q(2, hubbard_l, s)
            hubo(s, ic) = hubbard_potential(inp%cls(ic)%hub_u, qd / (2.0_dp / real(nsp, dp)))
            eh = hubv(s, ic) * qd
            esum(ic) = esum(ic) - eh; ecl(et_dc, ic) = ecl(et_dc, ic) - eh
            eh = (2.0_dp / real(nsp, dp)) * hubbard_energy(inp%cls(ic)%hub_u, qd / (2.0_dp / real(nsp, dp)))
            esum(ic) = esum(ic) + eh; ecl(et_hubbard, ic) = ecl(et_hubbard, ic) + eh
          end do
        end if
        tmp = sum(cr(ic)%nrad, dim=2); call cumint(cr(ic)%mesh, tmp, cum)
        cr(ic)%qnet = cum(n) - inp%cls(ic)%z
        if (nsp == 2) then
          tmp = cr(ic)%nrad(:, 1); call cumint(cr(ic)%mesh, tmp, cum); qval_s = cum(n)
          tmp = cr(ic)%nrad(:, 2); call cumint(cr(ic)%mesh, tmp, cum); qcore_s = cum(n)
          cr(ic)%moment = qval_s - qcore_s
        end if
        deallocate (nval, ncore, tmp, cum, yc)
      end do
      ! (4) Madelung shifts from the net sphere charges (electrons minus Z): V_i = 2 sum_j Phi_ij qnet_j (Ry)
      do ia = 1, cell%nat; qatom(ia) = cr(cell%isp(ia))%qnet; end do
      vmad_at = 2.0_dp * matmul(phimad, qatom)
      vmad = 0.0_dp
      do ia = 1, cell%nat; vmad(cell%isp(ia)) = vmad(cell%isp(ia)) + vmad_at(ia) / real(natc(cell%isp(ia)), dp); end do
      ! (5) Hartree (neutral-sphere form) + Madelung shift + xc -> new potential; mix; E_nu update.
      ! Total energy per atom (Kohn-Sham form, output density in the input potential, as asr_class_scf): sum over atoms of
      ! esum + int n (V_H/2 + eps_xc) of its class, plus the Madelung energy 1/2 sum_i q_i V_i of the output charges
      etot = 0.5_dp * dot_product(qatom, vmad_at)
      do ic = 1, ncl
        n = cr(ic)%mesh%n
        allocate (ntot(n), vh(n), exc(n), vxc(n, 2), rho(n, 2))
        ntot = sum(cr(ic)%nrad, dim=2)
        call poisson_hartree(cr(ic)%mesh, ntot, vh)
        do k = 2, n; rho(k, :) = cr(ic)%nrad(k, :) / (4.0_dp * pi * cr(ic)%mesh%r(k)**2); end do
        rho(1, :) = rho(2, :)
        if (nsp == 1) then
          call xc_eval(xf, rho(:, 1), exc, vxc(:, 1), cr(ic)%mesh%r); vxc(:, 2) = vxc(:, 1)
        else
          call xc_eval_pol(xf, rho(:, 1), rho(:, 2), exc, vxc(:, 1), vxc(:, 2), cr(ic)%mesh%r)
        end if
        allocate (tmp(n), cum(n))
        tmp = ntot * (0.5_dp * vh + exc); tmp(1) = 0.0_dp
        call cumint(cr(ic)%mesh, tmp, cum)
        etot = etot + natc(ic) * (esum(ic) + cum(n))
        tmp = 0.5_dp * ntot * vh; tmp(1) = 0.0_dp
        call cumint(cr(ic)%mesh, tmp, cum); ecl(et_hartree, ic) = cum(n)
        tmp = ntot * exc; tmp(1) = 0.0_dp
        call cumint(cr(ic)%mesh, tmp, cum); ecl(et_xc, ic) = cum(n)
        ecl(et_mad, ic) = 0.5_dp * cr(ic)%qnet * vmad(ic)      ! sum_c natc_c of this = 1/2 sum_i q_i V_i
        deallocate (tmp, cum)
        do s = 1, nsp
          vnew(2:n, s) = -2.0_dp * inp%cls(ic)%z / cr(ic)%mesh%r(2:n) + vh(2:n) + vxc(2:n, s) + vmad(ic)
          vnew(1, s) = vnew(2, s)
          dvc = maxval(abs(vnew(2:n, s) - cr(ic)%v(2:n, s)) * cr(ic)%mesh%r(2:n) / (1.0_dp + cr(ic)%mesh%r(2:n)))
          dv = max(dv, dvc)
          if (inp%trace) print '(a,i4,i3,i2,a,2f10.5,a,f10.5,a,i0)', 'trace_v', it, ic, s, ' V_in(S) V_out(S)', cr(ic)%v(n, s), vnew(n, s), &
            '  max |dV|', dvc, ' at i ', maxloc(abs(vnew(2:n, s) - cr(ic)%v(2:n, s)) * cr(ic)%mesh%r(2:n) / (1.0_dp + cr(ic)%mesh%r(2:n)), 1) + 1
          xout(offx(ic) + (s - 1) * n + 2:offx(ic) + s * n) = vnew(2:n, s) + 2.0_dp * inp%cls(ic)%z / cr(ic)%mesh%r(2:n)
          xout(offx(ic) + (s - 1) * n + 1) = xout(offx(ic) + (s - 1) * n + 2)
          do l = 0, 2
            ratio = cr(ic)%q(1, l, s) / max(cr(ic)%q(0, l, s), 1.0e-6_dp)
            ! the E_nu target is held in the window of this potential, as E_nu itself is below: a target under the floor then
            ! leaves a vanishing residual at the floor (a fixed point), not a residual that never closes
            etgt = enu(l, s, ic) + 0.7_dp * ratio
            lmv = clamp_enu(cr(ic)%mesh, cr(ic)%v(:, s), l, inp%cls(ic)%nvl(l) - l - 1, inp%cls(ic)%z, c, etgt)
            xout(offx(ic) + n * nsp + 3 * (s - 1) + l + 1) = etgt
            denu = max(denu, abs(etgt - xin(offx(ic) + n * nsp + 3 * (s - 1) + l + 1)))
          end do
        end do
        deallocate (ntot, vh, exc, vxc, rho)
      end do
      ! +U: the shift is part of the potential; its residual (Ry) enters dV
      ii = offh
      do ic = 1, ncl
        if (.not. hub_on(ic)) cycle
        do s = 1, nsp
          ii = ii + 1; xout(ii) = hubo(s, ic)
          dv = max(dv, abs(hubo(s, ic) - hubv(s, ic)))
        end do
      end do
      if (inp%trace) then
        do ic = 1, ncl
          do s = 1, nsp
            print '(a,i4,i3,i2,a,f9.5,a,3f9.5,a,3f9.5,a,f8.5,a,3f8.4,a,f9.5,a,f9.5)', 'trace', it, ic, s, ' EF', ef, &
              ' Enu', pps(ic, s)%enu, ' C', pps(ic, s)%c, ' sqD_d', pps(ic, s)%sqrdel(2), ' q0', cr(ic)%q(0, :, s), &
              ' V(S)', cr(ic)%v(cr(ic)%mesh%n, s), ' vmad', vmad(ic)
          end do
        end do
      end if
      call timer_stop(res%timer, tb_density)
      ! (6) Anderson step on the full state (potentials and E_nu), with safety clamps
      call timer_start(res%timer, tb_mix)
      ! Anderson metric = the dV measure (r/(1+r))^2 on the potentials, 1 on E_nu: unweighted, the log mesh's many points near the
      ! nucleus dominated the fit and the step near S went against its residual (bcc Fe: E_F to +1.5 Ry in the first iterations)
      if (.not. allocated(wmix)) then
        allocate (wmix(nx)); wmix = 1.0_dp
        do ic = 1, ncl
          n = cr(ic)%mesh%n
          do s = 1, nsp
            wmix(offx(ic) + (s - 1) * n + 1:offx(ic) + s * n) = (cr(ic)%mesh%r(1:n) / (1.0_dp + cr(ic)%mesh%r(1:n)))**2
          end do
        end do
        ! +U shift: weighed as a constant potential of its size on the sphere mesh, so that the fit of the Anderson step sees its
        ! residual (with weight 1 it took the step of the potentials and ran away; asr_class_scf has the same metric)
        ii = offh
        do ic = 1, ncl
          if (.not. hub_on(ic)) cycle
          n = cr(ic)%mesh%n
          do s = 1, nsp; ii = ii + 1; wmix(ii) = sum((cr(ic)%mesh%r(1:n) / (1.0_dp + cr(ic)%mesh%r(1:n)))**2); end do
        end do
        ! mix_metric = 'valence': each entry weighed by the valence charge it acts on (electrons Ry^2 in every term): potential
        ! points natc n_val dr (wval), E_nu natc times the channel charge, +U shift natc N_d (as asr_class_scf)
        if (trim(inp%mix_metric) == 'valence') then
          ii = offh
          do ic = 1, ncl
            n = cr(ic)%mesh%n
            wmix(offx(ic) + 1:offx(ic) + n * nsp) = wval(offx(ic) + 1:offx(ic) + n * nsp)
            do s = 1, nsp
              do l = 0, 2
                qd = cr(ic)%q(0, l, s); if (.not. inp%second_order) qd = qd + cr(ic)%pp(l, s)%p * cr(ic)%q(2, l, s)
                wmix(offx(ic) + n * nsp + 3 * (s - 1) + l + 1) = natc(ic) * max(qd, 0.0_dp)
              end do
            end do
            if (.not. hub_on(ic)) cycle
            do s = 1, nsp
              ii = ii + 1
              qd = cr(ic)%q(0, hubbard_l, s); if (.not. inp%second_order) qd = qd + cr(ic)%pp(hubbard_l, s)%p * cr(ic)%q(2, hubbard_l, s)
              wmix(ii) = natc(ic) * max(qd, 0.0_dp)
            end do
          end do
          if (vb) print '(a)', '  Anderson metric: valence charge of each entry (mix_metric = "valence")'
        end if
      end if
      call scf_dump_k()
      call anderson_step(mixer, xin, xout, inp%beta, xnext, wmix)
      ! step limit: 'norm' scales the whole step so that the RMS step of every sphere and spin in the metric and every +U shift
      ! are at most dvmax (the step keeps its shape); 'point' holds each mesh point at dvmax (below) and counts the held points
      astep = 1.0_dp; nptclamp = 0
      if (trim(inp%step_limit) == 'norm') then
        smax = 0.0_dp
        do ic = 1, ncl
          n = cr(ic)%mesh%n
          do s = 1, nsp
            ii = offx(ic) + (s - 1) * n
            sw = sum(wmix(ii + 1:ii + n))
            if (sw > 0.0_dp) smax = max(smax, sqrt(sum(wmix(ii + 1:ii + n) * (xnext(ii + 1:ii + n) - xin(ii + 1:ii + n))**2) / sw))
          end do
        end do
        if (nhub > 0) smax = max(smax, maxval(abs(xnext(offh + 1:offh + nhub) - xin(offh + 1:offh + nhub))))
        if (smax > inp%dvmax) astep = inp%dvmax / smax
        xnext = xin + astep * (xnext - xin)
      else
        do ic = 1, ncl
          n = cr(ic)%mesh%n
          nptclamp = nptclamp + count(abs(xnext(offx(ic) + 1:offx(ic) + n * nsp) - xin(offx(ic) + 1:offx(ic) + n * nsp)) > inp%dvmax)
        end do
      end if
      ii = offh                                    ! +U shift: the step limit of the potentials
      do ic = 1, ncl
        if (.not. hub_on(ic)) cycle
        do s = 1, nsp
          ii = ii + 1; hubv(s, ic) = xin(ii) + max(-inp%dvmax, min(inp%dvmax, xnext(ii) - xin(ii)))
        end do
        if (nsp == 1) hubv(2, ic) = hubv(1, ic)
      end do
      res%nclamp = 0; res%nfloor = 0
      do ic = 1, ncl
        n = cr(ic)%mesh%n
        do s = 1, nsp
          if (trim(inp%step_limit) /= 'norm') then
            do ii = 1, n
              xnext(offx(ic) + (s - 1) * n + ii) = xin(offx(ic) + (s - 1) * n + ii) &
                + max(-inp%dvmax, min(inp%dvmax, xnext(offx(ic) + (s - 1) * n + ii) - xin(offx(ic) + (s - 1) * n + ii)))
            end do
          end if
          cr(ic)%v(2:n, s) = xnext(offx(ic) + (s - 1) * n + 2:offx(ic) + s * n) - 2.0_dp * inp%cls(ic)%z / cr(ic)%mesh%r(2:n)
          cr(ic)%v(1, s) = cr(ic)%v(2, s)
          do l = 0, 2
            ii = offx(ic) + n * nsp + 3 * (s - 1) + l + 1
            enu(l, s, ic) = xin(ii) + max(-inp%denumax, min(inp%denumax, xnext(ii) - xin(ii)))
            if (clamp_enu(cr(ic)%mesh, cr(ic)%v(:, s), l, inp%cls(ic)%nvl(l) - l - 1, inp%cls(ic)%z, c, enu(l, s, ic), cside)) then
              if (cside > 0) then
                res%nclamp = res%nclamp + 1; res%nclamp_run = res%nclamp_run + 1
                if (vb) print '(a,i0,a,i0,a,i0,a,f9.5)', '    E_nu above its band window: class ', ic, ' spin ', s, ' l ', l, ' -> ', enu(l, s, ic)
              else
                res%nfloor = res%nfloor + 1
              end if
            end if
          end do
        end do
      end do
      call timer_stop(res%timer, tb_mix)
      etot = etot / real(cell%nat, dp)
      res%ecomp = ecl; res%eterm = matmul(ecl, real(natc, dp)) / real(cell%nat, dp)
      res%hist_wall(it) = wall_seconds() - tw_it
      res%iter = it; res%dv = dv; res%ef = ef; res%etot = etot; res%eband = eband; res%sumev = sumev
      res%hist_dv(it) = dv; res%hist_ef(it) = ef; res%hist_etot(it) = etot; res%hist_denu(it) = denu
      do ic = 1, ncl; res%hist_moment(it, ic) = cr(ic)%moment; res%hist_qnet(it, ic) = cr(ic)%qnet; end do
      if (it > 1) res%hist_drift(it) = mix_to_come(mixer, max(maxval(abs(res%hist_moment(it, :) - res%hist_moment(it - 1, :))), &
                                                               maxval(abs(res%hist_qnet(it, :) - res%hist_qnet(it - 1, :)))))
      if (vb) then
        write (*, '(a,i4,a,es10.3,a,f10.6)', advance='no') 'it', it, '  dV=', dv, '  EF=', ef
        write (*, '(a)', advance='no') '  m='
        do ic = 1, ncl; write (*, '(f9.4)', advance='no') cr(ic)%moment; end do
        write (*, '(a)', advance='no') '  qnet='
        do ic = 1, ncl; write (*, '(f9.5)', advance='no') cr(ic)%qnet; end do
        write (*, *)
        if (trim(inp%step_limit) == 'norm') then
          print '(a,f8.5,a,es10.3)', '      step limit (norm): scale of the Anderson step ', astep, '  max dE_nu=', denu
        else
          print '(a,i0,a,es10.3)', '      step limit (point): mesh points held at dvmax ', nptclamp, '  max dE_nu=', denu
        end if
        do ic = 1, ncl
          if (hub_on(ic)) print '(a,i0,a,*(f9.5))', '      +U class ', ic, ': per spin shift out, next shift in (Ry)', &
            hubo(1:nsp, ic), hubv(1:nsp, ic)
        end do
      end if
      if (merge(max(dv, denu), dv, inp%converge_enu) < inp%tol .and. res%hist_drift(it) < mix_drift_limit * inp%tol .and. it > 3) then
        res%converged = (res%nclamp == 0); exit
      end if
    end do
    if (res%nclamp > 0 .and. vb) print '(a,i0,a)', '  WARNING: E_nu held at the top of its band window in the last iteration (', res%nclamp, &
      ' channels): not a fixed point, the result depends on the window margin'
    if (res%nfloor > 0 .and. vb) print '(a,i0,a)', '  note: E_nu held at the floor of its band window, D_l = l (', res%nfloor, &
      ' channels in the last iteration; a fixed point by convention)'
    call xc_finalize(xf)
    ! final parameters at converged potential and E_nu
    do ic = 1, ncl
      n = cr(ic)%mesh%n
      do s = 1, nsp
        do l = 0, 2
          call potpar_at_enu(cr(ic)%mesh, cr(ic)%v(:, s), l, enu(l, s, ic), inp%cls(ic)%z, c, avw, cr(ic)%pp(l, s))
          if (l == hubbard_l .and. hub_on(ic)) call hubbard_shift(cr(ic)%pp(l, s), hubv(s, ic))
        end do
        cr(ic)%enu(:, s) = cr(ic)%pp(:, s)%enu                 ! the Hamiltonian's E_nu (with the +U shift)
        if (hub_on(ic)) cr(ic)%hub_v(s) = hubv(s, ic)
      end do
    end do
    res%cls = cr
    res%moment_cell = 0.0_dp
    do ia = 1, cell%nat; res%moment_cell = res%moment_cell + cr(cell%isp(ia))%moment; end do
    res%timer%wall_total = wall_seconds() - tw0; res%timer%cpu_total = cpu_seconds() - tc0
  contains

    !> Diagnostic (environment ASR_SCF_DUMP = file), as asr_class_scf::scf_dump: per iteration and class and spin the radial
    !> mesh with r, x_in, x_out - x_in and the Anderson weight (x = V + 2Z/r, Ry), then E_nu in and out.
    subroutine scf_dump_k()
      character(len=256), save :: fn = ''
      integer, save :: ud = -1
      integer :: ln_, st_, iq, kq, nq, sq, i0, ie
      if (ud == -1) then
        call get_environment_variable('ASR_SCF_DUMP', fn, ln_, st_)
        ud = 0
        if (st_ == 0 .and. ln_ > 0) open (newunit=ud, file=trim(fn), status='replace', action='write')
      end if
      if (ud == 0) return
      do iq = 1, ncl
        nq = cr(iq)%mesh%n
        do sq = 1, nsp
          i0 = offx(iq) + (sq - 1) * nq; ie = offx(iq) + nq * nsp + 3 * (sq - 1)
          write (ud, '(a,3i5,a,i6,3(a,3es16.8))') '# it comp spin', it, iq, sq, '  n', nq, '  enu_in', xin(ie + 1:ie + 3), &
            '  enu_out', xout(ie + 1:ie + 3), '  enu_w', wmix(ie + 1:ie + 3)
          do kq = 1, nq
            write (ud, '(4es16.8)') cr(iq)%mesh%r(kq), xin(i0 + kq), xout(i0 + kq) - xin(i0 + kq), wmix(i0 + kq)
          end do
        end do
      end do
      flush (ud)
    end subroutine scf_dump_k
  end subroutine asa_scf

  !> Free-atom (all electrons) potential interpolated onto the class sphere mesh; spin-split with zeta0;
  !> E_nu from the atomic valence eigenvalues.
  !> The spin split polarises the valence density only: rho_up,down = rho_core / 2 + (1 +- s zeta0) rho_val / 2 (s = spin_sign;
  !> the core shells are those of the class, inp%cls(ic)%core).  The self-consistent core is unpolarised to within its small
  !> exchange polarisation, so a polarised core puts a spin splitting into the start that is not in the solution.  Near a heavy
  !> nucleus it is large: zeta0 = 0.3 on the whole density of Te gave -25 Ry at the nucleus, which the step limit of 0.15 Ry per
  !> point and iteration removed in about 80 iterations (the slow SCF tail of NiAs compounds).  zeta0 = 0, one spin: unchanged.
  !> Without free-atom shells the start is the screened nucleus -2Z/r exp(-r Z^(1/3) / 2) - 0.5 Ry, with E_nu = -0.4 Ry.  An empty
  !> sphere (z = 0) has an empty shell list: it has no electrons of its own and no free atom.  Its start is the constant -0.5 Ry,
  !> without spin splitting.  The neighbours fill the sphere in the first iteration.
  subroutine atomic_start(inp, ic, m, c, xf, nsp, v, enu)
    type(asa_input_t), intent(in) :: inp
    integer, intent(in) :: ic, nsp
    type(radmesh_t), intent(in) :: m
    real(dp), intent(in) :: c
    type(xc_lda_t), intent(in) :: xf
    real(dp), intent(out) :: v(:, :), enu(0:, :)
    type(atom_result_t) :: at
    real(dp), allocatable :: rho(:), rhc(:), e0(:), v0(:), eu(:), vu(:), vd(:)
    integer :: k, n, ish, s
    logical :: no_atom
    n = m%n
    enu = -0.4_dp
    no_atom = .not. allocated(inp%cls(ic)%atom_shells)
    if (.not. no_atom) no_atom = size(inp%cls(ic)%atom_shells) == 0
    if (no_atom) then
      do k = 2, n
        v(k, 1) = -2.0_dp * inp%cls(ic)%z / m%r(k) * exp(-m%r(k) * inp%cls(ic)%z**(1.0_dp / 3.0_dp) / 2.0_dp) - 0.5_dp
      end do
      v(1, 1) = v(2, 1)
      if (size(v, 2) >= 2) v(:, 2) = v(:, 1)
      return
    end if
    block
      logical :: iscore(size(inp%cls(ic)%atom_shells))
      ! the core list is required (the SCF needs it too); an explicit empty list means no core
      if (.not. allocated(inp%cls(ic)%core)) error stop 'atomic_start: the class has no core shell list (allocate it, size 0 for none)'
      do ish = 1, size(iscore)
        iscore(ish) = any(inp%cls(ic)%core(:)%n == inp%cls(ic)%atom_shells(ish)%n .and. &
                          inp%cls(ic)%core(:)%l == inp%cls(ic)%atom_shells(ish)%l)
      end do
      call solve_atom(inp%cls(ic)%z, inp%cls(ic)%atom_shells, inp%xc, 30.0_dp, 0.01_dp, inp%relativistic, at, core=iscore)
    end block
    allocate (rho(n), rhc(n), e0(n), v0(n), eu(n), vu(n), vd(n))
    block
      real(dp), allocatable :: usm(:)
      allocate (usm(at%mesh%n))
      usm(2:) = at%v(2:) + 2.0_dp * inp%cls(ic)%z / at%mesh%r(2:); usm(1) = usm(2)
      do k = 2, n
        v(k, 1) = interp_cubic(at%mesh%r, usm, m%r(k)) - 2.0_dp * inp%cls(ic)%z / m%r(k)
        rho(k) = max(0.0_dp, interp_cubic(at%mesh%r, at%rho, m%r(k)))     ! 0 <= rho_core <= rho also where the cubic undershoots
        rhc(k) = min(rho(k), max(0.0_dp, interp_cubic(at%mesh%r, at%rhoc, m%r(k))))
      end do
    end block
    v(1, 1) = v(2, 1); rho(1) = rho(2); rhc(1) = rhc(2)
    if (nsp == 2 .and. size(v, 2) >= 2) then
      call xc_eval(xf, rho, e0, v0, m%r)
      call xc_eval_pol(xf, 0.5_dp * rhc + 0.5_dp * (1.0_dp + inp%cls(ic)%spin_sign * inp%zeta0) * (rho - rhc), &
                       0.5_dp * rhc + 0.5_dp * (1.0_dp - inp%cls(ic)%spin_sign * inp%zeta0) * (rho - rhc), eu, vu, vd, m%r)
      v(:, 2) = v(:, 1) - v0 + vd
      v(:, 1) = v(:, 1) - v0 + vu
    else if (size(v, 2) >= 2) then
      v(:, 2) = v(:, 1)
    end if
    do ish = 1, size(inp%cls(ic)%atom_shells)
      if (inp%cls(ic)%atom_shells(ish)%l <= 2 .and. inp%cls(ic)%atom_shells(ish)%occ > 0.0_dp) then
        if (inp%cls(ic)%atom_shells(ish)%n == inp%cls(ic)%nvl(inp%cls(ic)%atom_shells(ish)%l)) then
          do s = 1, size(enu, 2); enu(inp%cls(ic)%atom_shells(ish)%l, s) = at%eps(ish); end do
        end if
      end if
    end do
  end subroutine atomic_start

  pure function interp_cubic(r, f, r0) result(y)
    real(dp), intent(in) :: r(:), f(:), r0
    real(dp) :: y, w
    integer :: i, j, k, lo, n
    n = size(r)
    lo = 1; i = n
    do while (i - lo > 1)
      k = (lo + i) / 2
      if (r(k) > r0) then; i = k; else; lo = k; end if
    end do
    lo = max(1, min(lo - 1, n - 3))
    y = 0.0_dp
    do j = lo, lo + 3
      w = 1.0_dp
      do k = lo, lo + 3
        if (k /= j) w = w * (r0 - r(k)) / (r(j) - r(k))
      end do
      y = y + w * f(j)
    end do
  end function interp_cubic

  pure integer function orb_l_of(i)
    integer, intent(in) :: i
    if (i == 1) then; orb_l_of = 0
    else if (i <= 4) then; orb_l_of = 1
    else; orb_l_of = 2
    end if
  end function orb_l_of

  !> First-order ASA generalised eigenproblem on the k-mesh, for every spin.
  !>   O = 1 + (o_i+o_j) h + h p h ;  H = diag(E_nu) + (w5_i+w5_j) h + h w6 h ;  H z = e O z
  !> eb(state, spin), state = nd*ik + ib (ik 0-based);  xm(0:2, 0:2, (state-1)*nat + atom, spin) holds
  !> per-(atom,l) sums of |z|^2, Re z*(hz), |hz|^2.
  subroutine bands_core(c, cls, pps, alpha_sp, nk, nsp, eb, xm, h2)
    type(cell_t), intent(in) :: c
    type(cluster_t), intent(in) :: cls(:)
    type(potpar_t), intent(in) :: pps(:, :)
    real(dp), intent(in) :: alpha_sp(0:, :)
    integer, intent(in) :: nk, nsp
    real(dp), allocatable, intent(out) :: eb(:, :), xm(:, :, :, :)
    logical, intent(in), optional :: h2           !! orthogonal second-order H; xm then holds |z|^2 (e-E_nu)^k
    real(dp), allocatable :: ov(:), pv(:), en(:), rwork(:)
    logical :: so
    complex(dp), allocatable :: hh(:, :), hm(:, :), om(:, :), cw(:), zc(:), cc(:)
    real(dp) :: bv(3, 3), k(3)
    integer :: ix, iy, iz, ik, ib, i, j, l, a, nst, nd, info, s, js
    so = .false.; if (present(h2)) so = h2
    nd = 9 * c%nat
    bv = recip_vectors(c%avec)
    nst = nk**3 * nd
    allocate (eb(nst, nsp), xm(0:2, 0:2, nst * c%nat, nsp))
    xm = 0.0_dp
    do s = 1, nsp
      !$omp parallel private(hh, hm, om, ov, pv, en, rwork, cw, zc, cc, ix, iy, iz, ik, k, i, j, l, a, ib, info, js)
      allocate (hh(nd, nd), hm(nd, nd), om(nd, nd), ov(nd), pv(nd), en(nd), rwork(3 * nd), cw(4 * nd), zc(nd), cc(nd))
      !$omp do collapse(2)
      do iz = 0, nk - 1
        do iy = 0, nk - 1
          do ix = 0, nk - 1
            ik = ix + nk * (iy + nk * iz)
            k = (ix + 0.5_dp) / nk * bv(:, 1) + (iy + 0.5_dp) / nk * bv(:, 2) + (iz + 0.5_dp) / nk * bv(:, 3)
            call hsmall_k(c, cls, pps(:, s), alpha_sp, k, hh, ov, pv, en)
            if (so) then                          ! H = E_nu + h - h o h, orthonormal basis
              do j = 1, nd
                do i = 1, nd
                  hm(i, j) = hh(i, j) - sum(hh(i, :) * ov * hh(:, j))
                end do
                hm(j, j) = hm(j, j) + en(j)
              end do
              hm = 0.5_dp * (hm + conjg(transpose(hm)))
              call zheev('V', 'U', nd, hm, nd, eb(nd * ik + 1:nd * ik + nd, s), cw, 4 * nd, rwork, info)
              if (info /= 0) error stop 'bands_core: zheev failed'
              do ib = 1, nd
                do i = 1, nd
                  a = (i - 1) / 9 + 1
                  l = orb_l_of(mod(i - 1, 9) + 1)
                  js = (nd * ik + ib - 1) * c%nat + a
                  xm(0, l, js, s) = xm(0, l, js, s) + abs(hm(i, ib))**2
                  xm(1, l, js, s) = xm(1, l, js, s) + (eb(nd * ik + ib, s) - en(i)) * abs(hm(i, ib))**2
                  xm(2, l, js, s) = xm(2, l, js, s) + (eb(nd * ik + ib, s) - en(i))**2 * abs(hm(i, ib))**2
                end do
              end do
              cycle
            end if
            do j = 1, nd
              do i = 1, nd
                om(i, j) = (ov(i) + ov(j)) * hh(i, j) + sum(hh(i, :) * pv * hh(:, j))
                hm(i, j) = (0.5_dp + en(i) * ov(i) + 0.5_dp + en(j) * ov(j)) * hh(i, j) &
                           + sum(hh(i, :) * (ov + pv * en) * hh(:, j))
              end do
              om(j, j) = om(j, j) + 1.0_dp
              hm(j, j) = hm(j, j) + en(j)
            end do
            call zhegv(1, 'V', 'U', nd, hm, nd, om, nd, eb(nd * ik + 1:nd * ik + nd, s), cw, 4 * nd, rwork, info)
            if (info /= 0) error stop 'bands_core: zhegv failed'
            do ib = 1, nd
              zc = hm(:, ib)
              cc = matmul(hh, zc)
              do i = 1, nd
                a = (i - 1) / 9 + 1
                l = orb_l_of(mod(i - 1, 9) + 1)
                js = (nd * ik + ib - 1) * c%nat + a
                xm(0, l, js, s) = xm(0, l, js, s) + abs(zc(i))**2
                xm(1, l, js, s) = xm(1, l, js, s) + real(conjg(zc(i)) * cc(i), dp)
                xm(2, l, js, s) = xm(2, l, js, s) + abs(cc(i))**2
              end do
            end do
          end do
        end do
      end do
      !$omp end do
      deallocate (hh, hm, om, ov, pv, en, rwork, cw, zc, cc)
      !$omp end parallel
    end do
  end subroutine bands_core

  !> Fermi level and per-atom gamma-representation moments qat(k, l, atom, spin).
  subroutine bands_moments(c, cls, pps, alpha_sp, nk, nsp, nelec, sigma, bz, ef, qat, h2, sumev)
    type(cell_t), intent(in) :: c
    type(cluster_t), intent(in) :: cls(:)
    type(potpar_t), intent(in) :: pps(:, :)
    real(dp), intent(in) :: alpha_sp(0:, :), nelec, sigma
    character(len=*), intent(in) :: bz
    integer, intent(in) :: nk, nsp
    real(dp), intent(out) :: ef, qat(0:2, 0:2, c%nat, nsp)
    logical, intent(in), optional :: h2           !! orthogonal second-order H: moments taken directly (no o transformation)
    real(dp), intent(out), optional :: sumev      !! occupied eigenvalue sum per cell, with the weights of the moments
    real(dp), allocatable :: eb(:, :), xm(:, :, :, :), eall(:, :), wall(:, :)
    real(dp) :: wk, f, lo, hi, nn, ol(0:2), fs
    integer :: i, l, a, nst, nd, it, s, ic, js
    type(potpar_t) :: q
    nd = 9 * c%nat
    nst = nk**3 * nd
    call bands_core(c, cls, pps, alpha_sp, nk, nsp, eb, xm, h2)
    wk = 1.0_dp / real(nk**3, dp)
    fs = 2.0_dp / real(nsp, dp)                    ! spin degeneracy per state
    if (trim(bz) == 'tetra') then
      allocate (eall(nd * nsp, nk**3), wall(nd * nsp, nk**3))
      do s = 1, nsp
        eall((s - 1) * nd + 1:s * nd, :) = reshape(eb(:, s), [nd, nk**3])
      end do
      call tetra_fermi(nk, eall, nelec, fs, ef)
      call tetra_weights(nk, eall, ef, wall)
    else
      lo = minval(eb) - 1.0_dp; hi = maxval(eb) + 1.0_dp
      do it = 1, 200
        ef = 0.5_dp * (lo + hi)
        nn = 0.0_dp
        do s = 1, nsp
          do i = 1, nst
            nn = nn + fs * wk * 0.5_dp * erfc((eb(i, s) - ef) / sigma)
          end do
        end do
        if (nn > nelec) then; hi = ef; else; lo = ef; end if
        if (hi - lo < 1.0e-12_dp) exit
      end do
      ef = 0.5_dp * (lo + hi)
    end if
    qat = 0.0_dp
    if (present(sumev)) sumev = 0.0_dp
    do s = 1, nsp
      do i = 1, nst
        if (trim(bz) == 'tetra') then
          f = fs * wall((s - 1) * nd + 1 + modulo(i - 1, nd), 1 + (i - 1) / nd)
        else
          f = fs * wk * 0.5_dp * erfc((eb(i, s) - ef) / sigma)
        end if
        if (present(sumev)) sumev = sumev + f * eb(i, s)
        do a = 1, c%nat
          ic = c%isp(a)
          q = to_alpha(pps(ic, s), alpha_sp(:, ic)); ol = o_alpha(q, alpha_sp(:, ic))
          if (present(h2)) then; if (h2) ol = 0.0_dp; end if
          js = (i - 1) * c%nat + a
          do l = 0, 2
            qat(0, l, a, s) = qat(0, l, a, s) + f * (xm(0, l, js, s) + 2.0_dp * ol(l) * xm(1, l, js, s) + ol(l)**2 * xm(2, l, js, s))
            qat(1, l, a, s) = qat(1, l, a, s) + f * (xm(1, l, js, s) + ol(l) * xm(2, l, js, s))
            qat(2, l, a, s) = qat(2, l, a, s) + f * xm(2, l, js, s)
          end do
        end do
      end do
    end do
  end subroutine bands_moments

  !> (class-averaged ... per atom) l-resolved DOS (states/Ry/atom/spin) of a converged result on
  !> a Gaussian-broadened k-mesh.  State weight per (atom,l) is the normalised ASA weight
  !> (xm0 + 2 o xm1 + p^alpha xm2)/norm, so each state carries unit weight in total.
  subroutine asa_dos(inp, cell, res, nk, egrid, sigma, dos)
    type(asa_input_t), intent(in) :: inp
    type(cell_t), intent(in) :: cell
    type(asa_result_t), intent(in) :: res
    integer, intent(in) :: nk
    real(dp), intent(in) :: egrid(:), sigma
    real(dp), intent(out) :: dos(size(egrid), 0:2, cell%nat, inp%nspin)
    type(cluster_t), allocatable :: cls(:)
    type(potpar_t), allocatable :: pps(:, :)
    real(dp), allocatable :: alpha_sp(:, :), eb(:, :), xm(:, :, :, :), olc(:, :, :), pa(:, :, :)
    real(dp) :: avw, wk, tot, w(0:2), x, g, fs
    integer :: ncl, nsp, ic, s, l, ia, i, nd, nst, js, ie
    type(potpar_t) :: q
    ncl = size(inp%cls); nsp = inp%nspin; avw = cell%w * inp%alat
    allocate (alpha_sp(0:2, ncl), pps(ncl, nsp), olc(0:2, ncl, nsp), pa(0:2, ncl, nsp))
    do ic = 1, ncl
      alpha_sp(:, ic) = class_alpha(inp, ic, avw)
      do s = 1, nsp
        do l = 0, 2
          pps(ic, s)%enu(l) = res%cls(ic)%pp(l, s)%enu; pps(ic, s)%c(l) = res%cls(ic)%pp(l, s)%c
          pps(ic, s)%sqrdel(l) = res%cls(ic)%pp(l, s)%sqrdel; pps(ic, s)%p(l) = res%cls(ic)%pp(l, s)%p
          pps(ic, s)%gamma(l) = res%cls(ic)%pp(l, s)%gamma; pps(ic, s)%alpha_rep(l) = res%cls(ic)%pp(l, s)%gamma
        end do
        q = to_alpha(pps(ic, s), alpha_sp(:, ic))
        olc(:, ic, s) = o_alpha(q, alpha_sp(:, ic)); pa(:, ic, s) = q%p
        if (inp%second_order) then; olc(:, ic, s) = 0.0_dp; pa(:, ic, s) = 0.0_dp; end if   ! weights |z|^2 of H^(2)
      end do
    end do
    allocate (cls(cell%nat))
    do ia = 1, cell%nat; call build_cluster(cell, ia, 4.0_dp * cell%w, alpha_sp, cls(ia)); end do
    call bands_core(cell, cls, pps, alpha_sp, nk, nsp, eb, xm, inp%second_order)
    nd = 9 * cell%nat; nst = nk**3 * nd; wk = 1.0_dp / real(nk**3, dp)
    fs = 1.0_dp                                    ! per spin channel
    dos = 0.0_dp
    do s = 1, nsp
      do i = 1, nst
        tot = 0.0_dp
        do ia = 1, cell%nat
          ic = cell%isp(ia); js = (i - 1) * cell%nat + ia
          do l = 0, 2
            tot = tot + xm(0, l, js, s) + 2.0_dp * olc(l, ic, s) * xm(1, l, js, s) + pa(l, ic, s) * xm(2, l, js, s)
          end do
        end do
        do ia = 1, cell%nat
          ic = cell%isp(ia); js = (i - 1) * cell%nat + ia
          do l = 0, 2
            w(l) = (xm(0, l, js, s) + 2.0_dp * olc(l, ic, s) * xm(1, l, js, s) + pa(l, ic, s) * xm(2, l, js, s)) / tot
          end do
          do ie = 1, size(egrid)
            x = (egrid(ie) - eb(i, s)) / sigma
            if (abs(x) > 6.0_dp) cycle
            g = wk * exp(-0.5_dp * x * x) / (sigma * sqrt(2.0_dp * pi))
            dos(ie, :, ia, s) = dos(ie, :, ia, s) + g * w
          end do
        end do
      end do
    end do
  end subroutine asa_dos
end module asr_asa
