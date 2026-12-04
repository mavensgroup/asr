!> Empty spheres and vacancies (species with z = 0).
!>  (A) input: z = 0 with nval = 0 is accepted, with the defaults konfig [1, 2, 3, 4] (no core) and occupations [0, 0]; the
!>      inconsistent combinations are rejected; the atomic start of an empty sphere is the finite fallback (constant -0.5 Ry,
!>      E_nu = -0.4 Ry); on a flat potential (z = 0) the radial solver, the band window and the log derivative are those of
!>      free spherical waves.
!>  (B) unequal spheres: radius on every [[sublattice]] (Bohr) or on none; the default leaves equal spheres; the radius of a
!>      sublattice reaches every one of its sites (with its multiplicity) and the k-space cell; [[site]] radius; sphere_ratio and
!>      radius exclude each other; the potential parameters of a sphere scale with (S/w)^(2l+1) at fixed S.
!>  (E) the sphere volumes must fill the cell to 0.1 %; accepted radii are scaled to fill it exactly, the others are rejected.
!>  (C) screening constants with unequal spheres: k space with std_alpha has the recursion's set, the standard set scaled to
!>      each sphere (the recursion = k space cross-check); the default hard-core set follows the sphere too; both (S/w)^(2l+1).
!>  (P) the NiAs prototype with and without its optional interstitial sites 2d: sites, positions and neighbours, the default
!>      unchanged; inputs with empty spheres on 2d (by label, by positions, k space); a sublattice with zero charge leaves the
!>      Madelung potentials of the others unchanged (exact: the Ewald pairs do not depend on other sites).
program test_empty_spheres
  use asr_kinds, only: dp, pi
  use asr_driver, only: run_input_t, read_run_input, class_species
  use asr_asa, only: asa_input_t, atomic_start, class_alpha
  use asr_strconst, only: standard_alpha, sphere_alpha
  use asr_atom, only: shell_t
  use asr_radial, only: radmesh_t, make_radmesh, c_ry, c_nonrel
  use asr_potpar, only: potpar_l_t, potpar_at_enu, band_window, clamp_enu
  use asr_xc, only: xc_lda_t, xc_init, xc_finalize
  use asr_crystal, only: structure_t, fill_spheres, cell_volume, sphere_fill_tol
  use asr_prototypes, only: prototype_structure
  use asr_sublattice, only: structure_madelung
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
  real(dp), parameter :: bohr_per_angstrom = 1.0_dp / 0.529177210903_dp

  print '(a)', 'test_empty_spheres'
  call input_z0()
  call atomic_start_z0()
  call flat_potential()
  call fill_unit()
  call radius_input()
  call site_radius_input()
  call potpar_scaling()
  call screening_sets()
  call nias_interstitial()
  call nias_inputs()
  call enu_weights()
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
    integer :: l, side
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
      ! side of the clamp; and the floor as a fixed point: E_nu at the floor and a target under it give a zero residual
      en = eb - 0.2_dp
      moved = clamp_enu(m, v, l, 0, 0.0_dp, c_nonrel, en, side)
      call check(moved .and. side == -1 .and. en == eb, '(A) clamp_enu: an E_nu under the floor goes to the floor, side -1')
      e = eb - 0.15_dp                                ! the SCF target: E_nu + 0.7 (centre of gravity - E_nu), under the floor
      moved = clamp_enu(m, v, l, 0, 0.0_dp, c_nonrel, e, side)
      call check(e - en == 0.0_dp, '(A) clamped target and clamped E_nu agree at the floor: the E_nu residual vanishes')
      en = et
      moved = clamp_enu(m, v, l, 0, 0.0_dp, c_nonrel, en, side)
      call check(moved .and. side == 1 .and. en < et, '(A) clamp_enu: an E_nu at the band top goes below the margin, side +1')
      en = 0.5_dp * (eb + et) - 0.1_dp * (et - eb)
      x = en
      moved = clamp_enu(m, v, l, 0, 0.0_dp, c_nonrel, en, side)
      call check(.not. moved .and. side == 0 .and. en == x, '(A) clamp_enu: an E_nu inside the window is unchanged bit for bit')
    end do
    print '(4x,a,4es10.2)', 'flat potential errors: bottom, top (rel.), D_l, relativistic - nonrel. D_l:', err_b, err_t, err_d, err_r
    call check(err_b < 1.0e-7_dp, '(A) flat potential: band bottom (D_l = l) at E = V0 (mesh error about 2e-8)')
    call check(err_t < 1.0e-7_dp, '(A) flat potential: band top at the first zero of j_l')
    call check(err_d < 1.0e-7_dp, '(A) flat potential: log derivative of j_l (mesh error about 1e-8)')
    call check(err_r < 1.0e-4_dp .and. err_r == err_r, '(A) flat potential: relativistic solver at z = 0 finite and close')
  end subroutine flat_potential

  !> (E) fill_spheres: exact radii stay, radii within the tolerance are scaled to fill exactly, the rest is rejected
  subroutine fill_unit()
    real(dp), parameter :: vol = 100.0_dp
    real(dp) :: r0(3), r(3), q
    character(len=:), allocatable :: msg
    q = (vol / (4.0_dp * pi / 3.0_dp * (1.0_dp + 1.2_dp**3 + 0.6_dp**3)))**(1.0_dp / 3.0_dp)
    r0 = q * [1.0_dp, 1.2_dp, 0.6_dp]
    r = r0; call fill_spheres(vol, r, msg)
    call check(len(msg) == 0 .and. maxval(abs(r - r0) / r0) < 1.0e-15_dp, '(E) radii that fill the cell are kept')
    r = r0 * (1.0_dp + 0.3_dp * sphere_fill_tol); call fill_spheres(vol, r, msg)
    call check(len(msg) == 0 .and. maxval(abs(r - r0) / r0) < 1.0e-14_dp, '(E) radii within 0.1 % in volume: scaled to fill exactly')
    call check(abs(sum(4.0_dp * pi / 3.0_dp * r**3) - vol) < 1.0e-13_dp * vol, '(E) ... the sphere volumes then add up to the cell')
    r = r0 * (1.0_dp + 0.4_dp * sphere_fill_tol); call fill_spheres(vol, r, msg)
    call check(index(msg, 'fill the cell') > 0, '(E) radii off by more than 0.1 % in volume rejected')
    if (len(msg) > 0) print '(4x,a)', msg
    r = r0; r(3) = 0.0_dp; call fill_spheres(vol, r, msg)
    call check(index(msg, '> 0') > 0, '(E) a radius of zero rejected')
  end subroutine fill_unit

  !> (B, E) radius on [[sublattice]]
  subroutine radius_input()
    type(run_input_t) :: inp
    character(len=:), allocatable :: msg
    real(dp) :: ab, vol, w, rfe, re, rco, ral, rfe3, err
    integer :: b
    ab = 2.87_dp * bohr_per_angstrom; vol = ab**3
    rfe = (vol / (4.0_dp * pi / 3.0_dp * (1.0_dp + 0.75_dp**3)))**(1.0_dp / 3.0_dp); re = 0.75_dp * rfe
    call put(fe_e//fe//es)
    call read_run_input(f, inp, msg)
    call check(len(msg) == 0 .and. .not. allocated(inp%ci%srad) .and. index(inp%resolved, nl//'radius') == 0, &
               '(B) default: equal spheres (no radius, nothing added to the resolved input)')
    call put(with_radii(fe_e, rfe, re)//fe//es)
    call read_run_input(f, inp, msg)
    call check(len(msg) == 0, '(B) radius on every sublattice accepted')
    if (len(msg) > 0) then; print '(4x,a)', msg; return; end if
    call check(allocated(inp%ci%srad), '(B) sphere radii per sublattice set')
    if (.not. allocated(inp%ci%srad)) return
    call check(size(inp%ci%srad) == 2 .and. abs(inp%ci%srad(1) - rfe) < 1.0e-7_dp .and. abs(inp%ci%srad(2) - re) < 1.0e-7_dp, &
               '(B) radii of the sublattices (Bohr)')
    call check(abs(4.0_dp * pi / 3.0_dp * sum(inp%ci%srad(inp%ci%st%label)**3) - vol) < 1.0e-13_dp * vol, &
               '(E) the accepted spheres fill the cell exactly')
    call check(index(inp%resolved, nl//'radius = ') > 0, '(B) radius listed in the resolved input')
    ! k space: one class per sublattice, the radius of its sublattice on every site
    call put(kspace//with_radii(fe_e, rfe, re)//fe//es)
    call read_run_input(f, inp, msg)
    call check(len(msg) == 0, '(B) radius with method = kspace accepted')
    if (len(msg) == 0) then
      call check(allocated(inp%li%site_rad), '(B) k space: radius per site set')
      if (allocated(inp%li%site_rad)) call check(size(inp%li%site_rad) == 2 .and. &
        all(abs(inp%li%site_rad - inp%ci%srad(inp%li%site_sp)) == 0.0_dp) .and. inp%li%lattice == 'cell', &
        '(B) k space: every site has the sphere of its sublattice')
    end if
    call put(kspace//with_radii(fe_e, rfe, re)//fe//es//'[kspace]'//nl//'sphere_ratio = 1.2'//nl)
    call read_run_input(f, inp, msg)
    call check(index(msg, 'exclude each other') > 0, '(B) sphere_ratio together with radius rejected')
    ! equal radii given by hand: the default spheres to rounding
    w = (3.0_dp * vol / (4.0_dp * pi * 2.0_dp))**(1.0_dp / 3.0_dp)
    call put(with_radii(fe_e, w, w)//fe//es)
    call read_run_input(f, inp, msg)
    if (len(msg) == 0) call check(maxval(abs(inp%ci%srad - w)) < 1.0e-12_dp * w, &
                                  '(B) radius = w on every sublattice gives the default equal spheres (to rounding)')
    ! rejections
    call put(fe_e(1:index(fe_e, 'species = ["E"]') - 1)//'radius = 2.0'//nl//fe_e(index(fe_e, 'species = ["E"]'):)//fe//es)
    call read_run_input(f, inp, msg)
    call check(index(msg, 'on every sublattice or on none') > 0, '(B) radius on some sublattices only rejected')
    call put(with_radii(fe_e, rfe, -re)//fe//es)
    call read_run_input(f, inp, msg)
    call check(index(msg, '> 0') > 0, '(E) negative radius rejected')
    call put(with_radii(fe_e, 1.01_dp * rfe, re)//fe//es)
    call read_run_input(f, inp, msg)
    call check(index(msg, 'fill the cell') > 0, '(E) radii that do not fill the cell rejected')
    ! sublattices of different multiplicity: L2_1 (8 Co, 4 Al, 4 Fe sites in the period-2 cell)
    ab = 2.8635_dp * bohr_per_angstrom
    w = (3.0_dp / (8.0_dp * pi))**(1.0_dp / 3.0_dp) * ab
    ral = 1.1_dp * w; rfe3 = 1.0_dp * w; rco = w * ((16.0_dp - 4.0_dp * 1.1_dp**3 - 4.0_dp) / 8.0_dp)**(1.0_dp / 3.0_dp)
    call put('[structure]'//nl//'lattice = "bcc"'//nl//'alat = 2.8635'//nl//'period = 2'//nl//'centering = "F"'//nl// &
             fe//'[[species]]'//nl//'symbol = "Co"'//nl//'z = 27'//nl//'nval = 9'//nl// &
             '[[species]]'//nl//'symbol = "Al"'//nl//'z = 13'//nl//'nval = 3'//nl//'konfig = [3, 3, 3, 4]'//nl// &
             '[[sublattice]]'//nl//'name = "8c"'//nl//'positions = [[0.25, 0.25, 0.25], [0.75, 0.75, 0.75]]'//nl// &
             'species = ["Co"]'//nl//'radius = '//rtoa(rco)//nl// &
             '[[sublattice]]'//nl//'name = "4a"'//nl//'positions = [[0.0, 0.0, 0.0]]'//nl//'species = ["Al"]'//nl// &
             'radius = '//rtoa(ral)//nl// &
             '[[sublattice]]'//nl//'name = "4b"'//nl//'positions = [[0.5, 0.5, 0.5]]'//nl//'species = ["Fe"]'//nl// &
             'radius = '//rtoa(rfe3)//nl)
    call read_run_input(f, inp, msg)
    call check(len(msg) == 0, '(B) radii on sublattices of different multiplicity accepted')
    if (len(msg) > 0) then; print '(4x,a)', msg; return; end if
    vol = cell_volume(inp%ci%st) * inp%ci%alat**3
    err = abs(4.0_dp * pi / 3.0_dp * sum([(inp%ci%srad(inp%ci%st%label(b))**3, b=1, inp%ci%st%nb)]) - vol) / vol
    call check(inp%ci%st%nb == 16 .and. count(inp%ci%st%label == 1) == 8 .and. err < 1.0e-13_dp, &
               '(E) the fill counts every site of a sublattice (8 + 4 + 4)')
    call check(abs(inp%ci%srad(1) - rco) < 1.0e-7_dp .and. abs(inp%ci%srad(2) - ral) < 1.0e-7_dp, '(B) L2_1 radii kept')
  end subroutine radius_input

  !> (B, E) radius on [[site]] (lattice = "cell", k space): one radius per class
  subroutine site_radius_input()
    type(run_input_t) :: inp
    character(len=:), allocatable :: msg
    character(len=:), allocatable :: head
    real(dp) :: ab, r1, r2
    ab = 2.87_dp * bohr_per_angstrom
    r1 = (ab**3 / (4.0_dp * pi / 3.0_dp * (1.0_dp + 0.8_dp**3)))**(1.0_dp / 3.0_dp); r2 = 0.8_dp * r1
    head = kspace//'[structure]'//nl//'lattice = "cell"'//nl//'alat = 2.87'//nl//'vectors = [[1,0,0],[0,1,0],[0,0,1]]'//nl
    call put(head//fe//es//'[[site]]'//nl//'position = [0.0, 0.0, 0.0]'//nl//'species = "Fe"'//nl//'radius = '//rtoa(r1)//nl// &
             '[[site]]'//nl//'position = [0.5, 0.5, 0.5]'//nl//'species = "E"'//nl//'radius = '//rtoa(r2)//nl)
    call read_run_input(f, inp, msg)
    call check(len(msg) == 0, '(B) [[site]] radius accepted')
    if (len(msg) > 0) print '(4x,a)', msg
    if (len(msg) == 0) call check(allocated(inp%li%site_rad), '(B) [[site]] radius per site set')
    if (allocated(inp%li%site_rad)) call check(abs(inp%li%site_rad(1) - r1) < 1.0e-7_dp .and. &
                                               abs(inp%li%site_rad(2) - r2) < 1.0e-7_dp, '(B) [[site]] radii kept')
    ! two Fe sites (one class) with different radii: rejected unless every site is its own class
    call put(head//fe//'[[site]]'//nl//'position = [0.0, 0.0, 0.0]'//nl//'species = "Fe"'//nl//'radius = '//rtoa(r1)//nl// &
             '[[site]]'//nl//'position = [0.5, 0.5, 0.5]'//nl//'species = "Fe"'//nl//'radius = '//rtoa(r2)//nl)
    call read_run_input(f, inp, msg)
    call check(index(msg, 'one species share one potential') > 0, '(B) two radii in one class rejected')
    call put(head(1:index(head, 'vectors') - 1)//'site_classes = true'//nl//head(index(head, 'vectors'):)//fe// &
             '[[site]]'//nl//'position = [0.0, 0.0, 0.0]'//nl//'species = "Fe"'//nl//'radius = '//rtoa(r1)//nl// &
             '[[site]]'//nl//'position = [0.5, 0.5, 0.5]'//nl//'species = "Fe"'//nl//'radius = '//rtoa(r2)//nl)
    call read_run_input(f, inp, msg)
    call check(len(msg) == 0, '(B) two radii for one species with site_classes = true accepted')
    call put(head//fe//es//'[[site]]'//nl//'position = [0.0, 0.0, 0.0]'//nl//'species = "Fe"'//nl//'radius = '//rtoa(r1)//nl// &
             '[[site]]'//nl//'position = [0.5, 0.5, 0.5]'//nl//'species = "E"'//nl)
    call read_run_input(f, inp, msg)
    call check(index(msg, 'every site or on none') > 0, '(B) [[site]] radius on some sites only rejected')
  end subroutine site_radius_input

  !> (B) potential parameters of one sphere (radius S, mesh ending at S) in units of the average WS radius w: at fixed S,
  !> gamma and Delta scale with (S/w)^(2l+1), C and p do not change (manual, TB-LMTO-ASA)
  subroutine potpar_scaling()
    real(dp), parameter :: s = 2.4_dp, w = 2.9_dp
    type(radmesh_t) :: m
    type(potpar_l_t) :: pw, ps
    real(dp), allocatable :: v(:)
    real(dp) :: err, fac
    integer :: i, l
    call make_radmesh(26.0_dp, s, 0.012_dp, m, c_ry)
    allocate (v(m%n))
    do i = 2, m%n; v(i) = -2.0_dp * 26.0_dp / m%r(i) * exp(-1.4_dp * m%r(i)) - 0.6_dp; end do
    v(1) = v(2)
    err = 0.0_dp
    do l = 0, 2
      call potpar_at_enu(m, v, l, -0.3_dp, 26.0_dp, c_ry, w, pw)
      call potpar_at_enu(m, v, l, -0.3_dp, 26.0_dp, c_ry, s, ps)
      fac = (s / w)**(2 * l + 1)
      err = max(err, abs(pw%gamma - fac * ps%gamma) / abs(ps%gamma), abs(pw%sqrdel**2 - fac * ps%sqrdel**2) / ps%sqrdel**2, &
                abs(pw%c - ps%c), abs(pw%p - ps%p))
    end do
    call check(err < 1.0e-13_dp, '(B) potential parameters of a sphere S scale with (S/w)^(2l+1) (gamma, Delta); C, p unchanged')
  end subroutine potpar_scaling

  !> (C) the screening constants of k-space classes with unequal spheres
  subroutine screening_sets()
    real(dp), parameter :: w = 2.9_dp, ratio(3) = [1.15_dp, 1.0_dp, 0.75_dp]
    type(asa_input_t) :: ai
    real(dp) :: al(0:2, 3), err
    integer :: ic, l
    allocate (ai%cls(3))
    do ic = 1, 3; ai%cls(ic)%sws = ratio(ic) * w; end do
    ai%std_alpha = .true.; ai%alpha_scale = 1.0_dp
    do ic = 1, 3; al(:, ic) = class_alpha(ai, ic, w); end do
    call check(all(al(:, 2) == standard_alpha()), '(C) std_alpha: the standard set on a sphere of radius w')
    err = 0.0_dp
    do ic = 1, 3
      do l = 0, 2
        err = max(err, abs(al(l, ic) / al(l, 2) - ratio(ic)**(2 * l + 1)))
      end do
    end do
    call check(err < 1.0e-14_dp, '(C) std_alpha: the standard set scaled to each sphere, (S/w)^(2l+1)')
    ai%alpha_scale = 1.1_dp
    call check(all(class_alpha(ai, 3, w) == 1.1_dp * sphere_alpha(ratio(3))), '(C) std_alpha with alpha_scale')
    ai%std_alpha = .false.; ai%alpha_scale = 1.0_dp; ai%sigma = 0.7_dp
    do ic = 1, 3; al(:, ic) = class_alpha(ai, ic, w); end do
    err = 0.0_dp
    do ic = 1, 3
      do l = 0, 2
        err = max(err, abs(al(l, ic) / al(l, 2) - ratio(ic)**(2 * l + 1)))
        err = max(err, abs(al(l, ic) - (0.7_dp * ratio(ic))**(2 * l + 1) / (2.0_dp * (2 * l + 1))))
      end do
    end do
    call check(err < 1.0e-14_dp, '(C) default: hard spheres sigma S, alpha_l scales with (S/w)^(2l+1)')
  end subroutine screening_sets

  !> (P) the NiAs prototype with its optional interstitial sites
  subroutine nias_interstitial()
    real(dp), parameter :: ca = 1.618_dp, alat = 7.84_dp
    type(structure_t) :: s4, s6, sh
    logical, allocatable :: opt(:)
    real(dp), allocatable :: phi4(:, :), phi6(:, :)
    character(len=:), allocatable :: msg
    real(dp) :: d, dan, dcat, v(3), q(3)
    integer :: b, i1, i2, i3, nan, ncat
    call prototype_structure('nias', s4, msg, c_over_a=ca)
    call check(len(msg) == 0 .and. s4%nb == 4 .and. s4%nlabel == 2 .and. all(s4%label == [1, 1, 2, 2]), &
               '(P) nias default: 2a cations and 2c anions (unchanged)')
    call prototype_structure('nias', s6, msg, c_over_a=ca, optional_sites=opt)
    call check(len(msg) == 0 .and. s6%nb == 6 .and. s6%nlabel == 3 .and. all(s6%label == [1, 1, 2, 2, 3, 3]), &
               '(P) nias with optional sites: 2d interstitials as the third sublattice')
    if (s6%nb /= 6) return
    call check(all(opt .eqv. [.false., .false., .false., .false., .true., .true.]), '(P) only the 2d sites are optional')
    call check(all(s6%frac(:, 1:4) == s4%frac) .and. all(s6%avec == s4%avec), '(P) the default sites come first, unchanged')
    call check(maxval(abs(s6%frac(:, 5) - [1.0_dp / 3.0_dp, 2.0_dp / 3.0_dp, 0.75_dp])) < 1.0e-15_dp .and. &
               maxval(abs(s6%frac(:, 6) - [2.0_dp / 3.0_dp, 1.0_dp / 3.0_dp, 0.25_dp])) < 1.0e-15_dp, &
               '(P) 2d positions (1/3, 2/3, 3/4), (2/3, 1/3, 1/4)')
    ! neighbours of the 2d site: 3 anions in its plane at a / sqrt(3), 6 cations at sqrt(a^2 / 3 + c^2 / 16)
    dan = huge(1.0_dp); dcat = huge(1.0_dp)
    do b = 1, 4
      do i1 = -2, 2; do i2 = -2, 2; do i3 = -2, 2
        v = matmul(s6%avec, s6%frac(:, b) + [i1, i2, i3]) - s6%tau(:, 5); d = norm2(v)
        if (s6%label(b) == 2) dan = min(dan, d)
        if (s6%label(b) == 1) dcat = min(dcat, d)
      end do; end do; end do
    end do
    nan = 0; ncat = 0
    do b = 1, 4
      do i1 = -2, 2; do i2 = -2, 2; do i3 = -2, 2
        v = matmul(s6%avec, s6%frac(:, b) + [i1, i2, i3]) - s6%tau(:, 5); d = norm2(v)
        if (s6%label(b) == 2 .and. abs(d - dan) < 1.0e-9_dp) nan = nan + 1
        if (s6%label(b) == 1 .and. abs(d - dcat) < 1.0e-9_dp) ncat = ncat + 1
      end do; end do; end do
    end do
    call check(abs(dan - 1.0_dp / sqrt(3.0_dp)) < 1.0e-12_dp .and. nan == 3, '(P) 2d site: 3 anions at a / sqrt(3)')
    call check(abs(dcat - sqrt(1.0_dp / 3.0_dp + ca**2 / 16.0_dp)) < 1.0e-12_dp .and. ncat == 6, &
               '(P) 2d site: 6 cations at sqrt(a^2 / 3 + c^2 / 16)')
    call prototype_structure('hcp', sh, msg, optional_sites=opt)
    call check(len(msg) == 0 .and. sh%nb == 2 .and. size(opt) == 2 .and. .not. any(opt), '(P) hcp has no optional sites')
    ! an empty sublattice with zero charge: the Madelung potentials of the others do not change
    call structure_madelung(s4, alat, phi4)
    call structure_madelung(s6, alat, phi6)
    call check(all(phi6(1:2, 1:2) == phi4), '(P) Madelung matrix of the atom sublattices unchanged by the 2d sites (exact)')
    q = [0.3_dp, -0.3_dp, 0.0_dp]
    call check(all(matmul(phi6(1:2, :), q) == matmul(phi4, q(1:2))), '(P) zero charge on 2d: the Madelung shifts are unchanged')
  end subroutine nias_interstitial

  !> (P) inputs with empty spheres on the NiAs 2d sites
  subroutine nias_inputs()
    type(run_input_t) :: inp
    character(len=:), allocatable :: msg, head, cat, an
    character(len=*), parameter :: co = '[[species]]'//nl//'symbol = "Co"'//nl//'z = 27'//nl//'nval = 9'//nl// &
                                        'occupations = [2.0, 7.0]'//nl
    character(len=*), parameter :: al = '[[species]]'//nl//'symbol = "Al"'//nl//'z = 13'//nl//'nval = 3'//nl// &
                                        'konfig = [3, 3, 3, 4]'//nl
    real(dp) :: ab, vol, lam, r(3)
    ab = 4.14_dp * bohr_per_angstrom
    vol = sqrt(3.0_dp) / 2.0_dp * ab**3 * 1.62_dp
    lam = (vol / (2.0_dp * 4.0_dp * pi / 3.0_dp * (1.0_dp + 1.1_dp**3 + 0.8_dp**3)))**(1.0_dp / 3.0_dp)
    r = lam * [1.0_dp, 1.1_dp, 0.8_dp]
    head = '[structure]'//nl//'lattice = "nias"'//nl//'alat = 4.14'//nl//'c_over_a = 1.62'//nl//co//al//es
    cat = '[[sublattice]]'//nl//'name = "cat"'//nl//'species = ["Co"]'//nl
    an = '[[sublattice]]'//nl//'name = "an"'//nl//'species = ["Al"]'//nl
    ! by label: the third sublattice takes the 2d sites
    call put(head//cat//'radius = '//rtoa(r(1))//nl//an//'radius = '//rtoa(r(2))//nl// &
             '[[sublattice]]'//nl//'name = "E"'//nl//'species = ["E"]'//nl//'radius = '//rtoa(r(3))//nl)
    call read_run_input(f, inp, msg)
    call check(len(msg) == 0, '(P) ordered NiAs type with empty spheres on 2d accepted (default sim_beta)')
    if (len(msg) > 0) print '(4x,a)', msg
    if (len(msg) == 0) then
      call check(inp%ci%st%nb == 6 .and. inp%ci%st%nlabel == 3 .and. all(inp%ci%st%label == [1, 1, 2, 2, 3, 3]), &
                 '(P) three sublattices without positions: the 2d sites are the third')
      call check(allocated(inp%ci%srad), '(P) radii set')
      if (allocated(inp%ci%srad)) call check(maxval(abs(inp%ci%srad - r)) < 1.0e-7_dp, '(P) radii of cation, anion, 2d')
    end if
    call put('[calculation]'//nl//'method = "kspace"'//nl//head//cat//'radius = '//rtoa(r(1))//nl//an//'radius = '// &
             rtoa(r(2))//nl//'[[sublattice]]'//nl//'name = "E"'//nl//'species = ["E"]'//nl//'radius = '//rtoa(r(3))//nl// &
             '[kspace]'//nl//'second_order = true'//nl//'std_alpha = true'//nl)
    call read_run_input(f, inp, msg)
    call check(len(msg) == 0, '(P) the same with method = kspace, second_order, std_alpha accepted')
    if (len(msg) > 0) print '(4x,a)', msg
    if (len(msg) == 0) then
      call check(size(inp%li%site_sp) == 6 .and. size(inp%li%species) == 3 .and. inp%li%species(3)%z == 0.0_dp, &
                 '(P) k space: six sites, three classes, the 2d class is the empty sphere')
      if (allocated(inp%li%site_rad)) then
        call check(maxval(abs(inp%li%site_rad - r(inp%li%site_sp))) < 1.0e-7_dp, '(P) k space: the radii per site')
      else
        call check(.false., '(P) k space: the radii per site')
      end if
    end if
    ! by positions: two cation sublattices (antiferromagnet), anions, empty spheres on 2d
    call put(head//'[[sublattice]]'//nl//'name = "c1"'//nl//'positions = [[0.0, 0.0, 0.0]]'//nl//'species = ["Co"]'//nl// &
             '[[sublattice]]'//nl//'name = "c2"'//nl//'positions = [[0.0, 0.0, 0.5]]'//nl//'species = ["Co"]'//nl// &
             an//'positions = [[0.333333333333, 0.666666666667, 0.25], [0.666666666667, 0.333333333333, 0.75]]'//nl// &
             '[[sublattice]]'//nl//'name = "E"'//nl//'species = ["E"]'//nl// &
             'positions = [[0.333333333333, 0.666666666667, 0.75], [0.666666666667, 0.333333333333, 0.25]]'//nl)
    call read_run_input(f, inp, msg)
    call check(len(msg) == 0 .and. inp%ci%st%nb == 6 .and. inp%ci%st%nlabel == 4, &
               '(P) positions naming the 2d sites: four sublattices on six sites')
    if (len(msg) > 0) print '(4x,a)', msg
    ! positions without the 2d sites: the default NiAs structure
    call put(head//'[[sublattice]]'//nl//'name = "cat"'//nl//'positions = [[0.0, 0.0, 0.0], [0.0, 0.0, 0.5]]'//nl// &
             'species = ["Co"]'//nl//an//'positions = [[0.333333333333, 0.666666666667, 0.25], '// &
             '[0.666666666667, 0.333333333333, 0.75]]'//nl)
    call read_run_input(f, inp, msg)
    call check(len(msg) == 0 .and. inp%ci%st%nb == 4 .and. inp%ci%st%nlabel == 2, &
               '(P) positions without the 2d sites: the default four sites')
    ! a split that matches neither
    call put(head//cat//an//'[[sublattice]]'//nl//'name = "E"'//nl//'species = ["E"]'//nl// &
             '[[sublattice]]'//nl//'name = "x"'//nl//'species = ["E"]'//nl// &
             '[[sublattice]]'//nl//'name = "y"'//nl//'species = ["E"]'//nl)
    call read_run_input(f, inp, msg)
    call check(index(msg, 'with its optional sites') > 0, '(P) five sublattices without positions rejected, optional sites named')
  end subroutine nias_inputs

  !> the CsCl-type text with radius r1 on sublattice "a" and r2 on "e"
  function with_radii(text, r1, r2) result(t)
    character(len=*), intent(in) :: text
    real(dp), intent(in) :: r1, r2
    character(len=:), allocatable :: t
    integer :: k1, k2
    k1 = index(text, 'species = ["Fe"]') + 16
    k2 = index(text, 'species = ["E"]') + 15
    t = text(1:k1)//'radius = '//rtoa(r1)//nl//text(k1 + 1:k2)//'radius = '//rtoa(r2)//nl//text(k2 + 1:)
  end function with_radii

  function rtoa(x) result(t)
    real(dp), intent(in) :: x
    character(len=:), allocatable :: t
    character(len=32) :: b
    write (b, '(f14.8)') x
    t = trim(adjustl(b))
  end function rtoa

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
  !> (W) E_nu mixing weight of nearly empty channels: 1 at and above enu_q0, (q0 / enu_q0)^2 below, 0 at q0 <= 0, continuous
  subroutine enu_weights()
    use asr_class_scf, only: enu_weight, enu_q0
    call check(enu_weight(1.0_dp) == 1.0_dp .and. enu_weight(enu_q0) == 1.0_dp, '(W) E_nu weight 1 for q0 >= enu_q0')
    call check(abs(enu_weight(0.2_dp * enu_q0) - 0.04_dp) < 1.0e-15_dp, '(W) E_nu weight (q0 / enu_q0)^2 below enu_q0')
    call check(enu_weight(0.0_dp) == 0.0_dp .and. enu_weight(-1.0e-3_dp) == 0.0_dp, '(W) E_nu weight 0 for an empty channel')
    call check(abs(enu_weight(enu_q0 * (1.0_dp - 1.0e-9_dp)) - 1.0_dp) < 1.0e-8_dp, '(W) E_nu weight continuous at enu_q0')
  end subroutine enu_weights

end program test_empty_spheres
