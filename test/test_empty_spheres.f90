!> Empty spheres and vacancies (species with z = 0).
!>  (A) input: z = 0 with nval = 0 is accepted, with the defaults konfig [1, 2, 3, 4] (no core) and occupations [0, 0]; the
!>      inconsistent combinations are rejected; the atomic start of an empty sphere is the finite fallback (constant -0.5 Ry,
!>      E_nu = -0.4 Ry); on a flat potential (z = 0) the radial solver, the band window and the log derivative are those of
!>      free spherical waves.
program test_empty_spheres
  use asr_kinds, only: dp, pi
  use asr_driver, only: run_input_t, read_run_input, class_species
  use asr_asa, only: asa_input_t, atomic_start
  use asr_atom, only: shell_t
  use asr_radial, only: radmesh_t, make_radmesh, c_ry, c_nonrel
  use asr_potpar, only: potpar_l_t, potpar_at_enu, band_window, clamp_enu
  use asr_xc, only: xc_lda_t, xc_init, xc_finalize
  use asr_testing
  implicit none
  character(len=*), parameter :: f = 'build/test_empty_spheres_tmp.toml'
  character(len=1), parameter :: nl = new_line('a')
  character(len=*), parameter :: fe = '[[species]]'//nl//'symbol = "Fe"'//nl//'z = 26'//nl//'nval = 8'//nl// &
                                      'occupations = [2.0, 6.0]'//nl
  character(len=*), parameter :: es = '[[species]]'//nl//'symbol = "E"'//nl//'z = 0'//nl//'nval = 0'//nl
  !> CsCl-type cell on the bcc graph: Fe at the corner, an empty sphere at the centre
  character(len=*), parameter :: fe_e = '[structure]'//nl//'lattice = "bcc"'//nl//'alat = 2.87'//nl// &
    '[[sublattice]]'//nl//'name = "a"'//nl//'positions = [[0.0, 0.0, 0.0]]'//nl//'species = ["Fe"]'//nl// &
    '[[sublattice]]'//nl//'name = "e"'//nl//'positions = [[0.5, 0.5, 0.5]]'//nl//'species = ["E"]'//nl
  character(len=*), parameter :: kspace = '[calculation]'//nl//'method = "kspace"'//nl

  print '(a)', 'test_empty_spheres'
  call input_z0()
  call atomic_start_z0()
  call flat_potential()
  call report()

contains

  !> (A) the [[species]] keys of an empty sphere
  subroutine input_z0()
    type(run_input_t) :: inp
    character(len=:), allocatable :: msg
    call put(fe_e//fe//es)
    call read_run_input(f, inp, msg)
    call check(len(msg) == 0, '(A) z = 0, nval = 0 accepted (empty sphere)')
    if (len(msg) > 0) then; print '(4x,a)', msg; return; end if
    call check(inp%species(2)%z == 0.0_dp .and. inp%species(2)%nval == 0, '(A) z and nval of the empty sphere')
    call check(all(inp%species(2)%konfig == [1, 2, 3, 4]), '(A) default konfig of z = 0 is [1, 2, 3, 4]')
    call check(inp%species(2)%occ_s == 0.0_dp .and. inp%species(2)%occ_d == 0.0_dp, '(A) default occupations of z = 0 are [0, 0]')
    call check(all(inp%species(1)%konfig == [4, 4, 3, 4]), '(A) default konfig of an atom unchanged')
    call check(index(inp%resolved, 'konfig = [1, 2, 3, 4]') > 0 .and. index(inp%resolved, 'occupations = [0.0, 0.0]') > 0, &
               '(A) resolved input lists the empty-sphere defaults')
    call class_species(inp)
    call check(size(inp%ci%spec(2)%core) == 0, '(A) no core states for z = 0')
    call check(allocated(inp%ci%spec(2)%atom_shells), '(A) free-atom shell list allocated for z = 0')
    if (allocated(inp%ci%spec(2)%atom_shells)) call check(size(inp%ci%spec(2)%atom_shells) == 0, '(A) ... and empty')
    call check(all(inp%ci%spec(2)%nvl == [1, 2, 3]), '(A) valence branches without nodes (s, p, d)')
    call check(size(inp%ci%spec(1)%core) == 5, '(A) the atom keeps its core (1s 2s 2p 3s 3p)')
    call put(kspace//fe_e//fe//es)
    call read_run_input(f, inp, msg)
    call check(len(msg) == 0, '(A) empty sphere with method = kspace accepted')
    if (len(msg) == 0) call check(size(inp%li%species) == 2 .and. inp%li%species(2)%z == 0.0_dp, '(A) k-space class of z = 0')

    ! inconsistent combinations
    call put(fe_e//fe//'[[species]]'//nl//'symbol = "E"'//nl//'nval = 0'//nl)
    call read_run_input(f, inp, msg)
    call check(index(msg, 'needs z and nval') > 0, '(A) missing z rejected (it does not default to an empty sphere)')
    call put(fe_e//fe//'[[species]]'//nl//'symbol = "E"'//nl//'z = 0'//nl//'nval = 1'//nl)
    call read_run_input(f, inp, msg)
    call check(index(msg, 'nval must be 0') > 0, '(A) z = 0 with nval > 0 rejected')
    call put(fe_e//fe//'[[species]]'//nl//'symbol = "E"'//nl//'z = 3'//nl//'nval = 0'//nl)
    call read_run_input(f, inp, msg)
    call check(index(msg, 'needs nval >= 1') > 0, '(A) z > 0 with nval = 0 rejected')
    call put(fe_e//fe//'[[species]]'//nl//'symbol = "E"'//nl//'z = -1'//nl//'nval = 0'//nl)
    call read_run_input(f, inp, msg)
    call check(index(msg, '>= 0') > 0, '(A) negative z rejected')
    call put(fe_e//fe//'[[species]]'//nl//'symbol = "E"'//nl//'z = 2'//nl//'nval = 3'//nl)
    call read_run_input(f, inp, msg)
    call check(index(msg, 'must not exceed z') > 0, '(A) nval > z rejected')
    call put(fe_e//fe//es//'konfig = [2, 2, 3, 4]'//nl)
    call read_run_input(f, inp, msg)
    call check(index(msg, 'has no core') > 0, '(A) z = 0 with a konfig that implies a core rejected')
    call put(fe_e//fe//es//'konfig = [1, 2, 3, 4]'//nl)
    call read_run_input(f, inp, msg)
    call check(len(msg) == 0, '(A) z = 0 with konfig [1, 2, 3, 4] given explicitly accepted')
    call put(fe_e//fe//es//'occupations = [1.0, 0.0]'//nl)
    call read_run_input(f, inp, msg)
    call check(index(msg, 'occupations') > 0, '(A) z = 0 with occupations rejected')
    call put(fe_e//fe//es//'hubbard_u = 4.0'//nl)
    call read_run_input(f, inp, msg)
    call check(index(msg, 'hubbard_u needs an atom') > 0, '(A) hubbard_u on z = 0 rejected')
    call put(fe_e(1:index(fe_e, 'species = ["Fe"]') - 1)//'species = ["E"]'//fe_e(index(fe_e, 'species = ["Fe"]') + 16:)//fe//es)
    call read_run_input(f, inp, msg)
    call check(index(msg, 'holds no atom') > 0, '(A) a structure of empty spheres only rejected')
  end subroutine input_z0

  !> (A) atomic start of z = 0: the finite fallback, also with spin
  subroutine atomic_start_z0()
    type(asa_input_t) :: ai
    type(radmesh_t) :: m
    type(xc_lda_t) :: xf
    real(dp), allocatable :: v(:, :)
    real(dp) :: enu(0:2, 2)
    allocate (ai%cls(1))
    ai%cls(1)%z = 0.0_dp; ai%cls(1)%nval = 0; ai%cls(1)%nvl = [1, 2, 3]
    allocate (ai%cls(1)%core(0), ai%cls(1)%atom_shells(0))
    ai%nspin = 2; ai%zeta0 = 0.4_dp; ai%xc = 'vbh'
    call make_radmesh(0.0_dp, 2.2_dp, 0.012_dp, m, c_ry)
    call check(m%n > 1 .and. abs(m%r(m%n) - 2.2_dp) < 1.0e-12_dp .and. m%r(2) > 0.0_dp, '(A) radial mesh of z = 0 ends at S')
    allocate (v(m%n, 2))
    call xc_init(xf, 'vbh')
    call atomic_start(ai, 1, m, c_ry, xf, 2, v, enu)
    call xc_finalize(xf)
    call check(all(abs(v + 0.5_dp) < 1.0e-14_dp), '(A) atomic start of z = 0: constant -0.5 Ry, unpolarised')
    call check(all(enu == -0.4_dp), '(A) atomic start of z = 0: E_nu = -0.4 Ry')
  end subroutine atomic_start_z0

  !> (A) z = 0 on a flat potential V0 (non-relativistic): phi_l = j_l(k r), k^2 = E - V0.  Band window: D_l = l at E = V0 (bottom),
  !> phi_l(S) = 0 at the first zero x_l of j_l (top); log derivative D_l = x j_l'(x) / j_l(x).  The relativistic solver at z = 0 is
  !> finite and close to it.
  subroutine flat_potential()
    real(dp), parameter :: v0 = -0.5_dp, s = 2.2_dp, x0(0:2) = [pi, 4.493409457909064_dp, 5.763459196894550_dp]
    type(radmesh_t) :: m
    type(potpar_l_t) :: pp, pr
    real(dp), allocatable :: v(:)
    real(dp) :: eb, et, x, e, d_ex, err_b, err_t, err_d, err_r, en
    integer :: l
    logical :: moved
    call make_radmesh(0.0_dp, s, 0.012_dp, m, c_nonrel)
    allocate (v(m%n)); v = v0
    err_b = 0.0_dp; err_t = 0.0_dp; err_d = 0.0_dp; err_r = 0.0_dp
    do l = 0, 2
      call band_window(m, v, l, 0, 0.0_dp, c_nonrel, eb, et)
      err_b = max(err_b, abs(eb - v0))
      err_t = max(err_t, abs(et - (v0 + (x0(l) / s)**2)) / (x0(l) / s)**2)
      e = v0 + 0.3_dp; x = sqrt(e - v0) * s
      call potpar_at_enu(m, v, l, e, 0.0_dp, c_nonrel, s, pp)
      d_ex = dlog_free(l, x)
      err_d = max(err_d, abs(pp%dphi - d_ex))
      call potpar_at_enu(m, v, l, e, 0.0_dp, c_ry, s, pr)
      err_r = max(err_r, abs(pr%dphi - pp%dphi))
      en = -0.4_dp
      moved = clamp_enu(m, v, l, 0, 0.0_dp, c_nonrel, en)
      call check(.not. moved .and. en == -0.4_dp, '(A) flat potential: the start E_nu = -0.4 Ry lies in the window')
    end do
    print '(4x,a,4es10.2)', 'flat potential errors: bottom, top (rel.), D_l, relativistic - nonrel. D_l:', err_b, err_t, err_d, err_r
    call check(err_b < 1.0e-7_dp, '(A) flat potential: band bottom (D_l = l) at E = V0 (mesh error about 2e-8)')
    call check(err_t < 1.0e-7_dp, '(A) flat potential: band top at the first zero of j_l')
    call check(err_d < 1.0e-7_dp, '(A) flat potential: log derivative of j_l (mesh error about 1e-8)')
    call check(err_r < 1.0e-4_dp .and. err_r == err_r, '(A) flat potential: relativistic solver at z = 0 finite and close')
  end subroutine flat_potential

  !> x j_l'(x) / j_l(x) for l = 0, 1, 2 (j_l' = j_(l-1) - (l + 1) j_l / x; j_0' = -j_1)
  real(dp) function dlog_free(l, x) result(d)
    integer, intent(in) :: l
    real(dp), intent(in) :: x
    real(dp) :: j0, j1, j2
    j0 = sin(x) / x
    j1 = sin(x) / x**2 - cos(x) / x
    j2 = (3.0_dp / x**2 - 1.0_dp) * sin(x) / x - 3.0_dp * cos(x) / x**2
    select case (l)
    case (0); d = -x * j1 / j0
    case (1); d = x * j0 / j1 - 2.0_dp
    case default; d = x * j1 / j2 - 3.0_dp
    end select
  end function dlog_free

  subroutine put(text)
    character(len=*), intent(in) :: text
    integer :: u
    open (newunit=u, file=f, status='replace'); write (u, '(a)') text; close (u)
  end subroutine put
end program test_empty_spheres
