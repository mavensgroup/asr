!> Guards of the class SCF: a result is valid only if (1) E_nu is not held at its band window
!> in the last iteration (clamp_enu, asr_potpar::enu_window_margin) and (2) no valence weight lies below the bottom of the
!> occupation contour (class_scf_result_t%wbelow).  Small fcc Cu runs through the production routine class_scf.
program test_scf_guards
  use asr_kinds, only: dp
  use asr_driver, only: run_input_t, read_run_input, class_species
  use asr_class_scf, only: class_scf, class_scf_result_t, wbelow_tol, chain_alpha_min, energy_depth_tol
  use asr_potpar, only: enu_window_margin
  use asr_testing
  use asr_runstats, only: tb_chains
  implicit none
  type(run_input_t) :: inp
  type(class_scf_result_t) :: r0, r1, r2, r3, r4
  character(len=:), allocatable :: msg
  integer :: u
  character(len=*), parameter :: f = 'build/test_scf_guards_tmp.toml'
  character(len=1), parameter :: nl = new_line('a')
  character(len=*), parameter :: cu = '[structure]'//nl//'lattice = "fcc"'//nl//'alat = 3.61'//nl//'centering = "F"'//nl// &
    '[[species]]'//nl//'symbol = "Cu"'//nl//'z = 29'//nl//'nval = 11'//nl//'konfig = [4, 4, 3, 4]'//nl//'occupations = [1.0, 10.0]'//nl// &
    '[[sublattice]]'//nl//'name = "fcc"'//nl//'positions = [[0.0, 0.0, 0.0]]'//nl//'species = ["Cu"]'//nl// &
    '[scf]'//nl//'spin = 1'//nl//'xc = "vbh"'//nl//'mixing = 0.3'//nl//'max_iterations = 5'//nl//'tolerance = 1.0e3'//nl// &
    '[asr]'//nl//'levels = 2'//nl//'recursion_steps = 8'//nl//'contour_points = 16'//nl

  print '(a)', 'test_scf_guards'
  open (newunit=u, file=f, status='replace'); write (u, '(a)') cu; close (u)
  call read_run_input(f, inp, msg)
  call check(len(msg) == 0, 'fcc Cu input accepted')
  if (len(msg) > 0) then; print '(a)', msg; call report(); stop; end if
  call class_species(inp)
  inp%ci%ndos = 0

  ! (0) production settings: the tolerance is huge, so the run stops at iteration 4 on dV alone
  call class_scf(inp%ci, r0)
  print '(a,i0,a,i0,a,i0,a,2es10.2)', '    default: iterations ', r0%iter, '  clamp last/run ', r0%nclamp, ' / ', r0%nclamp_run, &
    '  weight below (first, final) ', r0%wbelow1, r0%wbelow
  call check(r0%iter == 4 .and. r0%converged, 'default margin: stops at iteration 4, reported converged')
  call check(r0%nclamp == 0 .and. r0%nclamp_run == 0, 'default margin: the E_nu clamp never fires')
  ! one species: T = 1 on every site, so the chain has real Lanczos vectors and the Green function is causal at every node
  call check(r0%nnode > 0 .and. r0%nnoncausal == 0, 'one species: all contour node values are causal (-Im G > 0)')
  call check(r0%below_ok .and. abs(r0%wbelow) < 1.0e-5_dp .and. abs(r0%wbelow1) < 1.0e-5_dp, &
             'no valence weight below the contour bottom (< 1e-5 e, first and final potential)')
  ! report data: energy terms add up to etot (per site and per component), the timers lie inside the total, the DOS at E_F is positive
  print '(a,*(f16.8))', '    energy terms (Ry/site): ', r0%eterm
  call check_close(sum(r0%eterm), r0%etot, 1.0e-8_dp, 'energy terms sum to etot')
  call check_close(sum(matmul(r0%ecomp, r0%comp_w)), r0%etot, 1.0e-8_dp, 'component energy terms sum to etot')
  call check(r0%timer%wall_total > 0.0_dp .and. sum(r0%timer%wall) <= r0%timer%wall_total * (1.0_dp + 1.0e-9_dp) + 1.0e-6_dp, &
             'timer buckets lie inside the total wall time')
  call check(r0%timer%work(tb_chains) > 0 .and. all(r0%hist_npass(1:r0%iter) >= 1), 'chains counted, E_F passes recorded')
  call check(all(r0%dosef >= 0.0_dp) .and. sum(r0%dosef) > 0.0_dp, 'DOS at E_F recorded and positive')

  ! resolution and depth checks: 8 steps at kT 1 mRy resolve nothing; the three depths of the check differ (8 steps: 8, 12, 16)
  print '(a,f8.4,a,3i4,a,2es10.2)', '    chain resolution ', r0%chain_alpha, '  depths ', r0%depth_steps, '  spread of E and charge ', &
    r0%etot_depth_spread, r0%qnet_depth_spread
  call check(r0%chain_alpha > 0.0_dp .and. r0%chain_alpha < 0.1_dp * chain_alpha_min, 'short chains: the lowest Matsubara node is not resolved')
  call check(r0%depth_checked .and. all(r0%depth_steps == [8, 12, 16]), 'depth check of 8 steps: 8, 12 and 16 steps')
  call check(r0%etot_depth_spread > energy_depth_tol .and. .not. r0%etot_depth_ok, 'depth check of 8 steps finds the unresolved energy')
  ! one iteration below the tolerance is not convergence: a tolerance that only the last iteration meets
  call check(r0%hist_dv(4) < minval(r0%hist_dv(1:3)), 'test premise: dV is smallest at iteration 4')
  inp%ci%maxit = 4; inp%ci%tol = 0.5_dp * (r0%hist_dv(4) + minval(r0%hist_dv(1:3)))
  call class_scf(inp%ci, r4)
  call check(r4%iter == 4 .and. r4%dv < inp%ci%tol .and. .not. r4%converged, 'one iteration below the tolerance: not reported as converged')
  inp%ci%maxit = 5; inp%ci%tol = 1.0e3_dp

  ! (1) the margin is inert while the clamp does not fire: a looser margin (silent a fortiori) gives the same bits
  enu_window_margin = 0.01_dp
  call class_scf(inp%ci, r1)
  call check(r1%nclamp_run == 0 .and. r1%ef == r0%ef .and. r1%etot == r0%etot .and. r1%comp(1)%qnet == r0%comp(1)%qnet, &
             'margin 0.01, clamp silent: E_F, total energy and charge bit-identical to margin 0.05')

  ! (2) a margin that pushes E_nu out of its fixed point: the same dV test must not report convergence
  enu_window_margin = 0.999_dp
  call class_scf(inp%ci, r2)
  print '(a,i0,a,i0,a,l1,a,es10.2)', '    margin 0.999: clamp last/run ', r2%nclamp, ' / ', r2%nclamp_run, '  converged ', r2%converged, &
    '  E_F shift ', r2%ef - r0%ef
  call check(r2%nclamp > 0, 'margin 0.999: the clamp is active in the last iteration')
  call check(.not. r2%converged, 'active clamp in the last iteration: not reported as converged')
  call check(abs(r2%ef - r0%ef) > 1.0e-4_dp, 'test sensitivity: the clamped run has a different E_F')
  enu_window_margin = 0.05_dp

  ! (3) a contour that starts inside the band: the missing weight is measured and flagged
  inp%ci%ebot_offset = 0.05_dp
  call class_scf(inp%ci, r3)
  print '(a,2es10.2)', '    contour bottom 0.05 Ry below the lowest E_nu: weight below (first, final) ', r3%wbelow1, r3%wbelow
  call check(abs(r3%wbelow) > wbelow_tol .and. .not. r3%below_ok, 'contour bottom inside the band: missing weight found and flagged')
  call report()
end program test_scf_guards
