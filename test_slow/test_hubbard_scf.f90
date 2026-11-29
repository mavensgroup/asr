!> +U through the production class SCF (asr_class_scf), ordered bcc Fe, spin 2, U_eff = 2 eV on the d shell.
!>  (1) The SCF with +U converges, and at the fixed point the shift is V_sigma = U_eff (1/2 - N_sigma / 5) of the output d
!>      charges.  The energy terms (with et_hubbard) sum to E_tot, and et_hubbard is E_U of the reported d charges.  The restart
!>      file holds the shift of the next iteration (round trip to es25.16).
!>  (2) Recursion against k space at one fixed potential (the restart file of (1); one iteration with mixing = 0, so the
!>      parameters that class_scf returns are those of the iteration).  The k-space reference uses the same structure constants
!>      (screened cluster of radius cluster_radius) and the same parameters: H^(2) for route edc, the full ASA problem for
!>      route ed3.  Checked: E_F and the d charges per spin, and the changes that the shift causes (the same potential without
!>      +U): Delta N_sigma and Delta E_band.  They differ by the length of the chains and the k mesh only.  Delta E_F is printed,
!>      not checked: in this metal the two spins move E_F by about 2 mRy only, inside the E_F error of the chains (0.5 to 2.6 mRy
!>      here, and it changes with the potential).
!>  (3) hubbard_u = 0 given is the run without +U, bit for bit.
!>  (4) The spectral function sees the shift: at Gamma the d states of H^(2)(k) (ordered_bands) do not mix with s and p in bcc,
!>      so with the same potential the five d eigenvalues move by exactly V_sigma and the s, p eigenvalues stay.
!>  (5) The total energy is stationary in the input shift at the fixed point of (1): one iteration (mixing 0, the operator of
!>      (1)) from the restart file with the shift moved by +-2 mRy on both spins.  The first difference of E must be far below
!>      that of the band energy (which is about N_up + N_down).  In the recursion this holds to the error of the chains.
program test_hubbard_scf
  use asr_kinds, only: dp
  use asr_driver, only: run_input_t, read_run_input, class_species
  use asr_class_scf, only: class_scf, class_scf_result_t
  use asr_hubbard, only: hubbard_potential, hubbard_energy, hubbard_ueff_ry
  use asr_runstats, only: et_hubbard, et_band
  use asr_asa, only: bands_moments
  use asr_lmto_cell, only: cell_t, cluster_t, build_cluster, setup_cell
  use asr_lmto_ham, only: potpar_t
  use asr_strconst, only: standard_alpha
  use asr_testing
  implicit none
  character(len=1), parameter :: nl = new_line('a')
  character(len=*), parameter :: fpot = 'build/test_hubbard_scf_pot.dat'
  character(len=*), parameter :: spfe = '[[species]]'//nl//'symbol = "Fe"'//nl//'z = 26'//nl//'nval = 8'//nl// &
    'konfig = [4, 4, 3, 4]'//nl//'occupations = [2.0, 6.0]'//nl
  character(len=*), parameter :: struct = '[structure]'//nl//'lattice = "bcc"'//nl//'alat = 2.8665'//nl//'centering = "I"'//nl// &
    '[[sublattice]]'//nl//'name = "bcc"'//nl//'positions = [[0.0, 0.0, 0.0]]'//nl//'species = ["Fe"]'//nl
  character(len=*), parameter :: asr3 = '[asr]'//nl//'levels = 3'//nl//'recursion_steps = 20'//nl//'contour_points = 24'//nl
  character(len=*), parameter :: asr4 = '[asr]'//nl//'levels = 4'//nl//'recursion_steps = 32'//nl//'contour_points = 32'//nl
  character(len=*), parameter :: hub = 'hubbard_u = 2.0'//nl
  real(dp) :: ueff
  type(class_scf_result_t) :: ra, r1, r0, r3, r30, r00, rs1, rs0

  print '(a)', 'test_hubbard_scf'
  ueff = hubbard_ueff_ry(2.0_dp, 0.0_dp)
  ! (1) SCF with +U
  call run(struct//spfe//hub//'[scf]'//nl//'spin = 2'//nl//'xc = "vbh"'//nl//'mixing = 0.3'//nl//'zeta0 = 0.3'//nl// &
           'max_iterations = 60'//nl//'tolerance = 1.0e-5'//nl//'save_potential = "'//fpot//'"'//nl//asr3, ra)
  call scf_checks()
  ! (2) one iteration at the potential of the restart file, mixing 0 (the returned parameters are those of the iteration)
  call run(struct//spfe//hub//fixed()//asr4, r1)
  call run(struct//spfe//fixed()//asr4, r0)
  call run(struct//spfe//hub//fixed()//asr4//'route = "ed3"'//nl, r3)
  call run(struct//spfe//fixed()//asr4//'route = "ed3"'//nl, r30)
  call against_kspace('edc / H^(2)', r1, r0, .true.)
  call against_kspace('ed3 / full ASA', r3, r30, .false.)
  ! (3) hubbard_u = 0
  call run(struct//spfe//'hubbard_u = 0.0'//nl//fixed()//asr4, r00)
  call check(r00%etot == r0%etot .and. r00%ef == r0%ef .and. all(r00%qch == r0%qch) .and. r00%iter == r0%iter, &
             '(3) hubbard_u = 0 is the run without +U, bit for bit (E_tot, E_F, channel charges)')
  ! (4) the spectral bands at Gamma
  call run(struct//spfe//hub//fixed()//asr3//spectral(), rs1)
  call run(struct//spfe//fixed()//asr3//spectral(), rs0)
  call gamma_check()
  ! (5) stationarity of E in the input shift
  call stationarity()
  call report()

contains

  function fixed() result(t)
    character(len=:), allocatable :: t
    t = '[scf]'//nl//'spin = 2'//nl//'xc = "vbh"'//nl//'mixing = 0.0'//nl//'max_iterations = 1'//nl//'tolerance = 1.0e3'//nl// &
        'start_potential = "'//fpot//'"'//nl
  end function fixed

  function spectral() result(t)
    character(len=:), allocatable :: t
    t = '[spectral]'//nl//'kpath = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]]'//nl//'labels = ["G", "H"]'//nl//'nk = 1'//nl// &
        'npoints = 3'//nl//'rmax = 1.0'//nl//'steps = 12'//nl
  end function spectral

  subroutine run(txt, r)
    character(len=*), intent(in) :: txt
    type(class_scf_result_t), intent(out) :: r
    type(run_input_t) :: inp
    character(len=:), allocatable :: msg
    character(len=*), parameter :: f = 'build/test_hubbard_scf_tmp.toml'
    integer :: u
    open (newunit=u, file=f, status='replace'); write (u, '(a)') txt; close (u)
    call read_run_input(f, inp, msg)
    if (len(msg) > 0) then; print '(2x,a)', msg; error stop 'test_hubbard_scf: input rejected'; end if
    call class_species(inp)
    inp%ci%ndos = 0
    call class_scf(inp%ci, r)
  end subroutine run

  subroutine scf_checks()
    real(dp) :: nd(2), vf(2), eu
    integer :: u, ios
    character(len=256) :: line
    nd = ra%qch(1, 1:2, 2)
    eu = sum(hubbard_energy(ueff, nd))
    print '(a,l2,i4,a,2f10.6,a,2f9.5,a,f9.5)', '  (1) SCF: converged, iterations', ra%converged, ra%iter, '  shift', &
      ra%comp(1)%hub_v, '  N_d', nd, '  moment', ra%comp(1)%moment
    call check(ra%converged, '(1) the class SCF with +U converges (dV < 1e-5 Ry)')
    call check(maxval(abs(ra%comp(1)%hub_v - hubbard_potential(ueff, nd))) < 2.0e-5_dp, &
               '(1) at the fixed point the shift is V_sigma of the output d charges')
    call check(all(abs(ra%comp(1)%hub_v) <= 0.5_dp * ueff), '(1) the shift lies in [-U_eff/2, U_eff/2]')
    call check_close(sum(ra%eterm), ra%etot, 1.0e-9_dp, '(1) the energy terms (with et_hubbard) sum to E_tot')
    call check_close(ra%eterm(et_hubbard), eu, 1.0e-12_dp, '(1) et_hubbard = E_U of the reported d charges')
    call check(abs(ra%comp(1)%enu(2, 1) - ra%comp(1)%pp(2, 1)%enu) < 1.0e-15_dp .and. &
               ra%comp(1)%pp(2, 1)%enu - ra%comp(1)%pp(0, 1)%enu < 5.0_dp, '(1) the reported E_nu is that of the parameters')
    open (newunit=u, file=fpot, status='old', action='read')
    vf = huge(1.0_dp)
    do
      read (u, '(a)', iostat=ios) line
      if (ios /= 0) exit
      if (index(line, '# hubbard:') == 1) then; read (u, *) vf; exit; end if
    end do
    close (u)
    call check(maxval(abs(vf - ra%comp(1)%hub_v)) <= 1.0e-15_dp * maxval(abs(vf)), &
               '(1) the restart file holds the shift of the next iteration')
  end subroutine scf_checks

  !> k-space reference at the parameters of r (with +U) and r0 (without), the structure constants of the recursion
  subroutine against_kspace(tag, r, r0, h2)
    character(len=*), intent(in) :: tag
    type(class_scf_result_t), intent(in) :: r, r0
    logical, intent(in) :: h2
    real(dp) :: efk, efk0, ebk, ebk0, ndk(2), ndk0(2), ndr(2), ndr0(2), dk(2), dr(2)
    call kspace(r, h2, efk, ebk, ndk)
    call kspace(r0, h2, efk0, ebk0, ndk0)
    ndr = r%qch(1, 1:2, 2); ndr0 = r0%qch(1, 1:2, 2)
    print '(2x,3a,4f10.5)', '(2) ', tag, ': E_F recursion, k space; with and without +U', r%ef, efk, r0%ef, efk0
    print '(2x,3a,4f10.5)', '(2) ', tag, ': N_d up, down recursion; k space (with +U)  ', ndr, ndk
    dr = ndr - ndr0; dk = ndk - ndk0
    print '(2x,3a,4f10.5)', '(2) ', tag, ': Delta N_d up, down recursion; k space     ', dr, dk
    print '(2x,3a,2f10.5,a,2f10.6)', '(2) ', tag, ': Delta E_F recursion, k space', r%ef - r0%ef, efk - efk0, &
      ';  Delta E_band', r%eterm(et_band) - r0%eterm(et_band), ebk - ebk0
    call check(abs(r%ef - efk) < 0.01_dp .and. maxval(abs(ndr - ndk)) < 0.03_dp, &
               '(2) '//tag//': recursion E_F within 10 mRy and N_d within 0.03 of k space at the same potential with +U')
    call check(maxval(abs(dr - dk)) < 0.1_dp * maxval(abs(dk)) + 0.005_dp, &
               '(2) '//tag//': the shift changes N_d per spin as in k space (10 %)')
    call check(abs((r%eterm(et_band) - r0%eterm(et_band)) - (ebk - ebk0)) < 0.1_dp * abs(ebk - ebk0) + 0.002_dp, &
               '(2) '//tag//': the shift changes the band energy as in k space (moments about the shifted E_nu)')
  end subroutine against_kspace

  !> E_F, band energy and d charge per spin of the k-space ASA (tetrahedra, nk 24) at the parameters of r, on the screened
  !> cluster of the recursion (cluster_radius 1.2 alat, standard alpha)
  subroutine kspace(r, h2, ef, eband, nd)
    type(class_scf_result_t), intent(in) :: r
    logical, intent(in) :: h2
    real(dp), intent(out) :: ef, eband, nd(2)
    type(cell_t) :: cell
    type(cluster_t), allocatable :: cls(:)
    type(potpar_t) :: pps(1, 2)
    real(dp) :: alpha_sp(0:2, 1), qat(0:2, 0:2, 1, 2)
    integer :: s, l
    cell%nat = 1; cell%avec = reshape([-0.5_dp, 0.5_dp, 0.5_dp, 0.5_dp, -0.5_dp, 0.5_dp, 0.5_dp, 0.5_dp, -0.5_dp], [3, 3])
    allocate (cell%tau(3, 1), cell%isp(1)); cell%tau = 0.0_dp; cell%isp = 1
    call setup_cell(cell)
    alpha_sp(:, 1) = standard_alpha()
    allocate (cls(1)); call build_cluster(cell, 1, 1.2_dp, alpha_sp, cls(1))
    do s = 1, 2
      do l = 0, 2
        pps(1, s)%enu(l) = r%comp(1)%pp(l, s)%enu; pps(1, s)%c(l) = r%comp(1)%pp(l, s)%c
        pps(1, s)%sqrdel(l) = r%comp(1)%pp(l, s)%sqrdel; pps(1, s)%p(l) = r%comp(1)%pp(l, s)%p
        pps(1, s)%gamma(l) = r%comp(1)%pp(l, s)%gamma; pps(1, s)%alpha_rep(l) = r%comp(1)%pp(l, s)%gamma
      end do
    end do
    call bands_moments(cell, cls, pps, alpha_sp, 24, 2, 8.0_dp, 0.01_dp, 'tetra', ef, qat, h2, eband)
    do s = 1, 2
      nd(s) = qat(0, 2, 1, s)
      if (.not. h2) nd(s) = nd(s) + pps(1, s)%p(2) * qat(2, 2, 1, s)
    end do
  end subroutine kspace

  subroutine gamma_check()
    integer :: s, i, j, nsame, nshift
    real(dp) :: e1, dmin0, dmin1
    call check(allocated(rs1%spec_bands) .and. allocated(rs0%spec_bands), '(4) ordered_bands computed with and without +U')
    if (.not. (allocated(rs1%spec_bands) .and. allocated(rs0%spec_bands))) return
    do s = 1, 2
      nsame = 0; nshift = 0
      do i = 1, size(rs1%spec_bands, 1)
        e1 = rs1%spec_bands(i, 1, s)
        dmin0 = huge(1.0_dp); dmin1 = huge(1.0_dp)
        do j = 1, size(rs0%spec_bands, 1)
          dmin0 = min(dmin0, abs(e1 - rs0%spec_bands(j, 1, s)))
          dmin1 = min(dmin1, abs(e1 - rs0%spec_bands(j, 1, s) - rs1%comp(1)%hub_v(s)))
        end do
        if (dmin0 < 1.0e-9_dp) nsame = nsame + 1
        if (dmin1 < 1.0e-9_dp) nshift = nshift + 1
      end do
      print '(a,i1,a,9f9.5)', '  (4) Gamma, spin ', s, ': H^(2) eigenvalues with +U ', rs1%spec_bands(:, 1, s)
      print '(a,i1,a,9f9.5)', '  (4) Gamma, spin ', s, ':                 without  ', rs0%spec_bands(:, 1, s)
      call check(nsame == 4 .and. nshift == 5, '(4) Gamma: s, p eigenvalues stay, the five d eigenvalues move by V_sigma')
    end do
  end subroutine gamma_check
  !> (5) E at the fixed point of (1) (the same operator: asr3) with the input shift moved by +-delta on both spins
  subroutine stationarity()
    real(dp), parameter :: dl = 2.0e-3_dp
    type(class_scf_result_t) :: rp, rm
    real(dp) :: de, deb
    call shifted_file(fpot, 'build/test_hubbard_scf_pot_p.dat', dl)
    call shifted_file(fpot, 'build/test_hubbard_scf_pot_m.dat', -dl)
    call run(struct//spfe//hub//fixed_from('build/test_hubbard_scf_pot_p.dat')//asr3, rp)
    call run(struct//spfe//hub//fixed_from('build/test_hubbard_scf_pot_m.dat')//asr3, rm)
    de = (rp%etot - rm%etot) / (2.0_dp * dl)
    deb = (rp%eterm(et_band) - rm%eterm(et_band)) / (2.0_dp * dl)
    print '(a,es10.2,a,f10.5,a,f10.5)', '  (5) dE/dV_in at the fixed point (both spins)', de, ';  dE_band/dV_in', deb, &
      ';  N_up + N_down', sum(ra%qch(1, 1:2, 2))
    call check(abs(de) < 0.01_dp * abs(deb), '(5) recursion: E is stationary in the input shift (first order < 1 % of the band term)')
  end subroutine stationarity

  function fixed_from(f) result(t)
    character(len=*), intent(in) :: f
    character(len=:), allocatable :: t
    t = '[scf]'//nl//'spin = 2'//nl//'xc = "vbh"'//nl//'mixing = 0.0'//nl//'max_iterations = 1'//nl//'tolerance = 1.0e3'//nl// &
        'start_potential = "'//f//'"'//nl
  end function fixed_from

  !> a copy of the restart file fin with the +U shift moved by dl
  subroutine shifted_file(fin, fout, dl)
    character(len=*), intent(in) :: fin, fout
    real(dp), intent(in) :: dl
    character(len=512) :: line
    integer :: u, v, ios
    real(dp) :: x(2)
    logical :: next
    open (newunit=u, file=fin, status='old', action='read')
    open (newunit=v, file=fout, status='replace', action='write')
    next = .false.
    do
      read (u, '(a)', iostat=ios) line
      if (ios /= 0) exit
      if (next) then
        read (line, *) x; write (v, '(2es25.16)') x + dl; next = .false.
      else
        write (v, '(a)') trim(line)
        next = index(line, '# hubbard:') == 1
      end if
    end do
    close (u); close (v)
  end subroutine shifted_file
end program test_hubbard_scf
