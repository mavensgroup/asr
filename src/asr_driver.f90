!> The one input format and driver of `asr <input.toml>`: a structure + species, run self-consistently by
!>   method = "asr"    (default) energy-dependent augmented-space recursion (asr_class_scf, asr_ed form): any decorated structure,
!>                     ordered or with disordered sublattices (pure metal, B2, Heusler, partial disorder, binary .. HEA alloys);
!>   method = "kspace" TB-LMTO-ASA in k-space (asr_lmto_driver), ordered structures only: the exact reference of the same model.
!>
!>   [calculation]  name, method = "asr" | "kspace"
!>   [structure]    lattice = "sc"|"bcc"|"fcc" (the graph lattice: every site of it belongs to one sublattice), alat (Angstrom, of the
!>                  graph lattice), period (decoration cell = period^3 conventional cubes; default 1), centering = "P"|"I"|"F"
!>                  (translations of the decoration cell applied to every position; default "P")
!>                  or lattice = "cell" (method = "kspace" only; e.g. SQS supercells, tools/sqs.py): alat, vectors = [[a1], [a2], [a3]]
!>                  (alat units), site_classes = true|false (one potential per site instead of per species; default false)
!>                  or a named prototype (asr_prototypes: b2, hex, hcp, nias; c_over_a or c for the hexagonal ones).  Without
!>                  positions the sublattices take the prototype's labels, or one site each; with the prototype's optional sites
!>                  (nias: the interstitial 2d sites as a third sublattice) when their number asks for them
!>   [[species]]    symbol, z, nval, konfig = [ns, np, nd, nf] (valence principal quantum numbers), occupations = [n_s, n_d]
!>                  (neutral-atom start), spin_sign = 1 | -1 | 0 (sign of this species' start polarisation; 0 unpolarised); z = 0 with nval = 0 is
!>                  an empty sphere or the vacancy of a partly filled site (konfig [1, 2, 3, 4]: no core; occupations [0, 0]),
!>                  hubbard_u, hubbard_j (eV; +U on the d shell with U_eff = U - J, asr_hubbard), hubbard_l (2 only)
!>   [[sublattice]] name, positions = [[x, y, z], ...] (fractional coordinates of the decoration cell), species = ["A", ...],
!>                  concentrations = [x_A, ...] (sum 1; may be omitted for one species), radius (Bohr: the ASA sphere of the
!>                  sublattice's sites, shared by all its species; on every sublattice or on none = equal spheres; the sphere
!>                  volumes must fill the cell to 0.1 %, and are then scaled to fill it exactly, asr_crystal::fill_spheres)
!>   [[site]]       (lattice = "cell") position = [x, y, z] (Cartesian, alat units), species = "<symbol>", radius (Bohr, as above;
!>                  the sites of one class share one radius)
!>   [[sro]]        (method = "asr") first-shell Warren-Cowley short-range order: sublattices = ["A", "B"] (optional with one
!>                  sublattice), shell = 1, pairs = [["Fe", "Ni", alpha], ...] (one sublattice: unlike pairs, symmetric, diagonal
!>                  derived; alpha > 0 = the pair avoids contact, 1 = never neighbours); see asr_sro
!>   [scf]          spin, xc, mixing, tolerance, max_iterations, zeta0, relativistic; method = "asr" also: sim_beta,
!>                  start ("endpoints": converged end members, default with a disordered sublattice | "atoms": free atoms),
!>                  save_potential (written every iteration) / start_potential, mixing_restart (linear step after an Anderson
!>                  restart; default = mixing; smaller for stiff charge-transfer maps)
!>                  sim_beta (0 <= beta < lattice maximum, about 1.39 on bcc) fixes the hardness of the charge-excess screening
!>                  model; with [[sro]] it also sets the screened potential of the correlated first shell (asr_screening)
!>   [asr]          (method = "asr") levels, recursion_steps, rank, flip_radius, contour_points,
!>                  cluster_radius, inversion_radius, ed_terminator (hull (default) | bp | avg2 | gap | exact; exact is a diagnostic
!>                  reference with route ed3: a converged linear solve on the cluster in place of the chain; bp can put a pole of the
!>                  terminated fraction next to the contour on complex chains, see manual/src/theory/recursion.md), fermi_kt, fermi_poles, depth_tol,
!>                  ef_scan, ef_scan_step, ef_scan_center, ef_scan_dump (diagnostic: N(E) at the start potential, then stop),
!>                  route = "edc" (default: H^(2), asr_edc) | "ed3" (full generalised ASA problem, asr_ed3),
!>                  alpha_scale (diagnostic: screening constants times this factor; default 1),
!>                  common_alpha (diagnostic: one standard screening set on every sphere instead of the set scaled to each
!>                  sublattice's sphere; equal spheres: no difference),
!>                  energy_block (contour energies per chain block, capped by memory; default 0 = one energy per chain with the
!>                  real kernels; 8 was 1.35x faster for CoCrFeNi at about 6x the memory; the 1e-4 block difference in B2 ed3 is
!>                  rounding scatter inside the length error of the chain; the chains of [epi] use
!>                  the same blocks), ef_linear_max (Ry; E_F
!>                  steps up to this size are taken to first order without a new contour, exact at self-consistency;
!>                  default 0 = off)
!>   [epi]          (method = "asr") effective pair interactions after the SCF (asr_epi): shells (coordination shells
!>                  per sublattice; default 0 = off), lambda_points (Gauss-Legendre nodes of the species path; default 4; 2 are
!>                  enough for neighbours in a transition series; 1 = midpoint rule, a survey only), symmetric (default false; true: on one sublattice only
!>                  U(c, s) with s >= c is computed and U(s, c) = U(c, s): fewer chains, no error measure),
!>                  file (default "epi.toml": the pair tables)
!>   [kspace]       (method = "kspace") nk, bz = "tetra"|"gauss", smear, sigma, trace, dos_nk, sphere_ratio (r_A / r_B of a B2
!>                  structure; default 1 = equal spheres; the older form of radius on the two sublattices, which it excludes),
!>                  alpha_scale (diagnostic: screening constants times this factor),
!>                  std_alpha (diagnostic: the recursion's alpha, the standard set scaled to each sphere, instead of the
!>                  hard-core alpha of sigma),
!>                  second_order (diagnostic, default false: the orthogonal second-order
!>                  H^(2) = E_nu + h - h o h of the recursion route, no h p h overlap, density M0 phi^2 + 2 M1 phi phidot +
!>                  M2 (phidot^2 + phi phiddot), so the sphere charge is M0 as in the recursion.  H^(2) depends on the
!>                  screening constants at third order: it is the recursion's H^(2) only with std_alpha = true)
!>   [dos]          emin, emax, npoints, eta (recursion: imaginary part; k-space: smearing)
!>   [output]       dos_file, out_file, params_file (method = "kspace")
!> Examples: pure bcc Fe = lattice "bcc", centering "I", one sublattice [[0,0,0]] with species ["Fe"]; B2 FeCo = "bcc", period 1,
!> centering "P", Fe (0,0,0) and Co (1/2,1/2,1/2); L2_1 Co2Fe0.4Cr0.6Al on the bcc graph (a_bcc = a/2): period = 2, centering = "F";
!> Al (0,0,0); Fe/Cr (1/2,1/2,1/2); Co (1/4,1/4,1/4) and (3/4,3/4,3/4).  Unknown sections/keys are errors.
module asr_driver
  use, intrinsic :: iso_fortran_env, only: output_unit
  use asr_kinds, only: dp
  use tomlf, only: toml_table, toml_array, toml_error, toml_load, get_value, set_value, len
  use asr_inputdump, only: resolved_input
  use asr_tomlutil, only: section, check_keys
  use asr_input_lmto, only: lmto_species_t, lmto_input_t
  use asr_asa, only: core_shells_for, asa_class_result_t
  use asr_lmto_driver, only: run_lmto, atom_shells
  use asr_crystal, only: structure_t, structure_init, ws_radius, cell_volume, det3, fill_spheres
  use asr_prototypes, only: prototype_structure, prototype_names
  use asr_sublattice, only: decoration_t, decoration_build, decoration_structure
  use asr_sro, only: sro_conditional
  use asr_screening, only: screen_t, screen_structure, mode_f
  use asr_class_scf
  use asr_report
  use asr_mpi, only: par_root, par_size, par_sum_i
  !$ use omp_lib, only: omp_get_max_threads
  implicit none
  private
  public :: run_input_t, read_run_input, run_input, kspace_cell, class_species, rep_from_class_scf, join_endpoint_potentials

  type :: run_input_t
    character(len=:), allocatable :: name, method, dos_file, out_file, workdir, infile
    character(len=:), allocatable :: spec_file          !! [spectral] file (method = "asr")
    character(len=:), allocatable :: resolved           !! every input key with the value used (asr_inputdump); for the report
    type(class_scf_input_t) :: ci                      !! method = "asr"
    type(lmto_input_t) :: li                           !! method = "kspace"
    type(lmto_species_t), allocatable :: species(:)
    character(len=16), allocatable :: subname(:)
    character(len=:), allocatable :: epi_file          !! [epi] file
    !> [scf] start (method = "asr"): "endpoints" = start the alloy from the converged end members, one ordered SCF per species of
    !> every disordered sublattice (endpoint_start); "atoms" = superposed free atoms; "file" = start_potential.  Default:
    !> "endpoints" when a sublattice holds more than one species, else "atoms".
    character(len=:), allocatable :: start
    real(dp) :: emin = -1.0_dp, emax = 1.0_dp, eta = 0.02_dp
    integer :: npoints = 801
  end type run_input_t

  !> contents of one restart file (endpoint_start)
  type :: pot_file_t
    real(dp), allocatable :: z(:), r(:), enu(:, :, :), v(:, :, :), hubv(:, :)
    integer, allocatable :: n(:)
    logical :: hub = .false.
  end type pot_file_t

  real(dp), parameter :: bohr_per_angstrom = 1.0_dp / 0.529177210903_dp

contains

  subroutine read_run_input(filename, inp, msg)
    character(len=*), intent(in) :: filename
    type(run_input_t), intent(out) :: inp
    character(len=:), allocatable, intent(out) :: msg
    type(toml_table), allocatable :: table
    type(toml_table), pointer :: child, sp
    type(toml_array), pointer :: arr, ka, kb
    type(toml_error), allocatable :: perr
    integer :: i, j, k, slash, nsp, nsub, npos, nsc, period, nmax
    real(dp) :: x, alat, ratio, coa, c_ang, vec3(3, 3)
    real(dp), allocatable :: pos(:, :), tpos(:, :), rin(:), rs(:)
    integer, allocatable :: owner(:), towner(:)
    logical, allocatable :: hrad(:)
    character(len=:), allocatable :: lat, xcs, edt, cen, str
    logical :: kspace, cell, decor, has_coa, has_pos, has_vec, is_cubic_dec, empty, ordered
    type(structure_t) :: proto_st, proto_full
    logical, allocatable :: popt(:)

    msg = ''
    call toml_load(table, filename, error=perr)
    if (allocated(perr)) then; msg = "cannot read '"//filename//"': "//perr%message; return; end if
    inp%infile = filename
    slash = index(filename, '/', back=.true.)
    if (slash > 0) then; inp%workdir = filename(1:slash); else; inp%workdir = ''; end if
    call check_keys(table, ['calculation', 'structure  ', 'species    ', 'sublattice ', 'site       ', 'scf        ', 'asr        ', &
                            'kspace     ', 'dos        ', 'output     ', 'sro        ', 'spectral   ', 'epi        '], 'top level', msg)
    if (len(msg) > 0) return

    call section(table, 'calculation', child)
    if (child%has_key('kind')) then
      msg = '[calculation] kind is no longer read: every system uses one input format, run by method = "asr" (default) or, '// &
            'for an ordered structure, method = "kspace" (see example/)'
      return
    end if
    call check_keys(child, ['name  ', 'method'], '[calculation]', msg); if (len(msg) > 0) return
    call get_value(child, 'name', inp%name, 'asr')
    call get_value(child, 'method', str, 'asr'); inp%method = str
    if (inp%method /= 'asr' .and. inp%method /= 'kspace') then; msg = '[calculation] method must be "asr" or "kspace"'; return; end if
    kspace = inp%method == 'kspace'

    call section(table, 'structure', child)
    call check_keys(child, ['lattice     ', 'alat        ', 'c           ', 'c_over_a    ', 'coa         ', 'period      ', &
                            'centering   ', 'vectors     ', 'site_classes'], '[structure]', msg)
    if (len(msg) > 0) return
    decor = child%has_key('period') .or. child%has_key('centering')      ! (get_value with a default adds the key)
    has_coa = child%has_key('c') .or. child%has_key('c_over_a') .or. child%has_key('coa')
    has_vec = child%has_key('vectors')
    call get_value(child, 'lattice', lat, 'bcc')
    call get_value(child, 'alat', alat, 0.0_dp)
    if (alat <= 0.0_dp) then; msg = '[structure] alat (Angstrom) must be > 0'; return; end if
    coa = 0.0_dp
    if (child%has_key('c_over_a')) then
      call get_value(child, 'c_over_a', coa, 0.0_dp)
      if (coa <= 0.0_dp) then; msg = '[structure] c_over_a must be > 0'; return; end if
    else if (child%has_key('coa')) then
      call get_value(child, 'coa', coa, 0.0_dp)
      if (coa <= 0.0_dp) then; msg = '[structure] coa must be > 0'; return; end if
    else if (child%has_key('c')) then
      call get_value(child, 'c', c_ang, 0.0_dp)
      if (c_ang <= 0.0_dp) then; msg = '[structure] c (Angstrom) must be > 0'; return; end if
      coa = c_ang / alat
    end if
    cell = lat == 'cell' .and. table%has_key('site')
    is_cubic_dec = (lat == 'sc' .or. lat == 'bcc' .or. lat == 'fcc') .and. .not. has_vec
    if (is_cubic_dec .or. decor) then
      call get_value(child, 'period', period, 1)
      call get_value(child, 'centering', cen, 'P')
    else
      period = 1; cen = 'P'
    end if
    if (period < 1) then; msg = '[structure] period must be >= 1'; return; end if
    if (has_vec) then
      if (decor) then
        msg = '[structure] period / centering belong to a decorated lattice, not to explicit vectors'; return
      end if
      nullify (arr)
      call get_value(child, 'vectors', arr, requested=.false.)
      if (.not. associated(arr)) then; msg = '[structure] vectors must be [[a1], [a2], [a3]]'; return; end if
      if (len(arr) /= 3) then; msg = '[structure] vectors needs three vectors'; return; end if
      do i = 1, 3
        nullify (ka); call get_value(arr, i, ka)
        if (.not. associated(ka)) then; msg = '[structure] vectors: each vector is an array of 3 numbers'; return; end if
        if (len(ka) /= 3) then; msg = '[structure] vectors: each vector is an array of 3 numbers'; return; end if
        do j = 1, 3; call get_value(ka, j, x); vec3(j, i) = x; end do
      end do
      inp%li%cell_vec = vec3
    end if
    if (cell) then
      if (.not. kspace) then
        msg = 'lattice = "cell" with [[site]] entries runs with [calculation] method = "kspace" only: the recursion takes '// &
              '[[sublattice]] entries'
        return
      end if
      if (.not. has_vec) then; msg = 'lattice "cell" needs [structure] vectors = [[a1], [a2], [a3]]'; return; end if
      call get_value(child, 'site_classes', inp%li%site_classes, .false.)
    else
      if (child%has_key('site_classes')) then
        msg = '[structure] site_classes needs lattice = "cell" with [[site]] entries'; return
      end if
      if (lat == 'cell' .and. .not. has_vec) then
        msg = 'lattice "cell" needs [structure] vectors = [[a1], [a2], [a3]]'; return
      end if
      if (.not. is_cubic_dec .and. lat /= 'cell') then
        if (decor) then
          msg = '[structure] period / centering belong to a decorated sc|bcc|fcc lattice'; return
        end if
        if (has_coa) then
          call prototype_structure(lat, proto_st, msg, c_over_a=coa)
        else
          call prototype_structure(lat, proto_st, msg)
        end if
        if (len(msg) > 0) then; msg = '[structure] '//msg; return; end if
        ! the prototype with its optional sites (NiAs: the interstitial 2d sites), used when the sublattices ask for them
        if (has_coa) then
          call prototype_structure(lat, proto_full, msg, c_over_a=coa, optional_sites=popt)
        else
          call prototype_structure(lat, proto_full, msg, optional_sites=popt)
        end if
        if (len(msg) > 0) then; msg = '[structure] '//msg; return; end if
      else if (is_cubic_dec .and. has_coa) then
        msg = '[structure] c / c_over_a belongs to a hexagonal prototype, not to '//lat; return
      end if
    end if
    inp%ci%lattice = lat; inp%ci%alat = alat * bohr_per_angstrom

    nullify (arr)
    call get_value(table, 'species', arr, requested=.false.)
    if (.not. associated(arr)) then; msg = 'no [[species]] given'; return; end if
    nsp = len(arr)
    allocate (inp%species(nsp))
    do i = 1, nsp
      call get_value(arr, i, sp)
      call check_keys(sp, ['symbol     ', 'z          ', 'nval       ', 'konfig     ', 'occupations', 'spin_sign  ', &
                           'hubbard_u  ', 'hubbard_j  ', 'hubbard_l  '], '[[species]]', msg)
      if (len(msg) > 0) return
      call get_value(sp, 'symbol', inp%species(i)%symbol, 'X')
      if (.not. (sp%has_key('z') .and. sp%has_key('nval'))) then; msg = '[[species]] needs z and nval'; return; end if
      call get_value(sp, 'z', inp%species(i)%z, 0.0_dp)
      call get_value(sp, 'nval', inp%species(i)%nval, 0)
      call check_species_charge(inp%species(i), msg); if (len(msg) > 0) return
      empty = inp%species(i)%z == 0.0_dp
      if (empty) then                                  ! empty sphere: no core, no electrons of its own
        inp%species(i)%konfig = [1, 2, 3, 4]; inp%species(i)%occ_s = 0.0_dp; inp%species(i)%occ_d = 0.0_dp
      end if
      call get_value(sp, 'spin_sign', x, 1.0_dp); inp%species(i)%spin_sign = sign(1.0_dp, x)
      if (x == 0.0_dp) inp%species(i)%spin_sign = 0.0_dp            ! 0: this species starts unpolarised
      nullify (ka)
      call get_value(sp, 'konfig', ka, requested=.false.)
      if (associated(ka)) then
        if (len(ka) /= 4) then; msg = '[[species]] konfig needs 4 integers (s,p,d,f)'; return; end if
        do j = 1, 4; call get_value(ka, j, inp%species(i)%konfig(j - 1)); end do
        if (empty .and. size(core_shells_for(inp%species(i)%konfig)) > 0) then
          msg = '[[species]] '//inp%species(i)%symbol//': z = 0 (empty sphere) has no core: konfig must be [1, 2, 3, 4] '// &
                '(or omitted)'
          return
        end if
      else                                             ! the default, written into the table for the resolved input
        call get_value(sp, 'konfig', ka); call set_value(ka, inp%species(i)%konfig)
      end if
      nullify (ka)
      call get_value(sp, 'occupations', ka, requested=.false.)
      if (associated(ka)) then
        if (len(ka) /= 2) then; msg = '[[species]] occupations needs 2 numbers (s,d)'; return; end if
        call get_value(ka, 1, x); inp%species(i)%occ_s = x
        call get_value(ka, 2, x); inp%species(i)%occ_d = x
        if (empty .and. (inp%species(i)%occ_s /= 0.0_dp .or. inp%species(i)%occ_d /= 0.0_dp)) then
          msg = '[[species]] '//inp%species(i)%symbol//': z = 0 (empty sphere) has no electrons of its own: occupations '// &
                'must be [0, 0] (or omitted)'
          return
        end if
      else
        call get_value(sp, 'occupations', ka); call set_value(ka, [inp%species(i)%occ_s, inp%species(i)%occ_d])
      end if
      call read_hubbard(sp, inp%species(i), msg); if (len(msg) > 0) return
      do j = 1, i - 1
        if (inp%species(j)%symbol == inp%species(i)%symbol) then; msg = 'duplicate [[species]] symbol '//inp%species(i)%symbol; return; end if
      end do
    end do

    if (cell) then
      if (table%has_key('sublattice')) then; msg = 'lattice = "cell" with [[site]] entries cannot also have [[sublattice]]'; return; end if
      nullify (arr)
      call get_value(table, 'site', arr, requested=.false.)
      if (.not. associated(arr)) then; msg = 'lattice "cell" needs [[site]] entries'; return; end if
      allocate (inp%li%site_pos(3, len(arr)), inp%li%site_sp(len(arr)), rin(len(arr)), hrad(len(arr)))
      rin = 0.0_dp
      do i = 1, len(arr)
        call get_value(arr, i, sp)
        call check_keys(sp, ['position', 'species ', 'radius  '], '[[site]]', msg); if (len(msg) > 0) return
        hrad(i) = sp%has_key('radius')
        if (hrad(i)) call get_value(sp, 'radius', rin(i), 0.0_dp)
        nullify (ka); call get_value(sp, 'position', ka, requested=.false.)
        if (.not. associated(ka)) then; msg = '[[site]] needs position = [x, y, z]'; return; end if
        if (len(ka) /= 3) then; msg = '[[site]] position needs 3 numbers'; return; end if
        do j = 1, 3; call get_value(ka, j, x); inp%li%site_pos(j, i) = x; end do
        call get_value(sp, 'species', str, '')
        inp%li%site_sp(i) = 0
        do k = 1, nsp
          if (inp%species(k)%symbol == str) inp%li%site_sp(i) = k
        end do
        if (inp%li%site_sp(i) == 0) then; msg = '[[site]] species "'//str//'" is not a [[species]] symbol'; return; end if
      end do
      ! sphere radii (Bohr): on every site or on none (equal spheres); one class (species, unless site_classes) has one sphere
      if (any(hrad)) then
        if (.not. all(hrad)) then; msg = '[[site]] radius must be given on every site or on none (equal spheres)'; return; end if
        if (.not. inp%li%site_classes) then
          do i = 1, size(rin)
            do j = 1, i - 1
              if (inp%li%site_sp(j) == inp%li%site_sp(i) .and. rin(j) /= rin(i)) then
                msg = '[[site]] radius: the sites of one species share one potential and so one sphere; give them one radius, '// &
                      'or set site_classes = true'
                return
              end if
            end do
          end do
        end if
        call fill_spheres(abs(det3(inp%li%cell_vec)) * inp%ci%alat**3, rin, msg)
        if (len(msg) > 0) then; msg = '[[site]] radius (Bohr): '//msg; return; end if
        inp%li%site_rad = rin
      end if
    else
      if (table%has_key('site')) then; msg = '[[site]] entries need lattice = "cell"; a structure with sublattices takes [[sublattice]]'; return; end if
      nullify (arr)
      call get_value(table, 'sublattice', arr, requested=.false.)
      if (.not. associated(arr)) then; msg = 'no [[sublattice]] given'; return; end if
      nsub = len(arr)
      allocate (inp%subname(nsub), inp%ci%nsc(nsub), inp%ci%spc(nsp, nsub), inp%ci%conc(nsp, nsub), pos(3, 0), owner(0))
      allocate (rin(nsub), hrad(nsub)); rin = 0.0_dp
      inp%ci%spc = 0; inp%ci%conc = 0.0_dp
      do i = 1, nsub
        call get_value(arr, i, sp)
        call check_keys(sp, ['name          ', 'positions     ', 'species       ', 'concentrations', 'radius        '], &
                        '[[sublattice]]', msg)
        if (len(msg) > 0) return
        hrad(i) = sp%has_key('radius')
        if (hrad(i)) call get_value(sp, 'radius', rin(i), 0.0_dp)
        call get_value(sp, 'name', str, 'S'); inp%subname(i) = str
        nullify (ka)
        call get_value(sp, 'positions', ka, requested=.false.)
        has_pos = associated(ka)
        if (i == 1 .and. (is_cubic_dec .or. has_vec) .and. .not. has_pos) then
          msg = '[[sublattice]] needs positions'; return
        end if
        if (i > 1 .and. (has_pos .neqv. (size(pos, 2) > 0))) then
          msg = '[[sublattice]] positions must be given on every sublattice or on none (prototype default)'; return
        end if
        if (has_pos) then
          npos = len(ka)
          if (npos < 1) then; msg = '[[sublattice]] positions must not be empty'; return; end if
          do j = 1, npos
            nullify (kb)
            call get_value(ka, j, kb)
            if (.not. associated(kb)) then; msg = '[[sublattice]] positions must be [[x, y, z], ...]'; return; end if
            if (len(kb) /= 3) then; msg = '[[sublattice]] positions must be [[x, y, z], ...]'; return; end if
            allocate (tpos(3, size(pos, 2) + 1), towner(size(owner) + 1))
            tpos(:, 1:size(pos, 2)) = pos; towner(1:size(owner)) = owner
            do k = 1, 3; call get_value(kb, k, x); tpos(k, size(tpos, 2)) = x; end do
            towner(size(towner)) = i
            call move_alloc(tpos, pos); call move_alloc(towner, owner)
          end do
        end if
        nullify (ka)
        call get_value(sp, 'species', ka, requested=.false.)
        if (.not. associated(ka)) then; msg = '[[sublattice]] needs species'; return; end if
        nsc = len(ka)
        if (nsc < 1 .or. nsc > nsp) then; msg = '[[sublattice]] species: 1 .. number of [[species]] entries'; return; end if
        inp%ci%nsc(i) = nsc
        do j = 1, nsc
          call get_value(ka, j, str)
          do k = 1, nsp
            if (inp%species(k)%symbol == str) inp%ci%spc(j, i) = k
          end do
          if (inp%ci%spc(j, i) == 0) then; msg = '[[sublattice]] species '//str//' is not a [[species]] symbol'; return; end if
          if (any(inp%ci%spc(1:j - 1, i) == inp%ci%spc(j, i))) then; msg = '[[sublattice]] lists a species twice'; return; end if
        end do
        nullify (ka)
        call get_value(sp, 'concentrations', ka, requested=.false.)
        if (associated(ka)) then
          if (len(ka) /= nsc) then; msg = '[[sublattice]] concentrations must match species'; return; end if
          do j = 1, nsc; call get_value(ka, j, x); inp%ci%conc(j, i) = x; end do
        else
          if (nsc /= 1) then; msg = '[[sublattice]] with several species needs concentrations'; return; end if
          inp%ci%conc(1, i) = 1.0_dp
          call get_value(sp, 'concentrations', ka); call set_value(ka, [1.0_dp])
        end if
        if (any(inp%ci%conc(1:nsc, i) <= 0.0_dp) .or. abs(sum(inp%ci%conc(1:nsc, i)) - 1.0_dp) > 1.0e-8_dp) then
          msg = '[[sublattice]] concentrations must be > 0 and sum to 1'; return
        end if
      end do
      nmax = maxval(inp%ci%nsc)
      inp%ci%spc = inp%ci%spc(1:nmax, :); inp%ci%conc = inp%ci%conc(1:nmax, :)
      if (is_cubic_dec) then
        call decoration_build(lat, period, cen, pos, owner, nsub, inp%ci%dec, msg)
        if (len(msg) > 0) then; msg = '[[sublattice]]: '//msg; return; end if
        call decoration_structure(inp%ci%dec, inp%ci%st, msg)
        if (len(msg) > 0) then; msg = '[[sublattice]]: '//msg; return; end if
      else if (has_vec) then
        call structure_init(inp%ci%st, vec3, pos, owner, msg)
        if (len(msg) > 0) then; msg = '[[sublattice]]: '//msg; return; end if
      else
        if (size(pos, 2) == 0) then
          ! the default sites by prototype label or one per sublattice; else the same with the optional sites
          if (nsub == proto_st%nlabel) then
            inp%ci%st = proto_st
          else if (nsub == proto_st%nb) then
            call structure_init(inp%ci%st, proto_st%avec, proto_st%frac, [(i, i=1, nsub)], msg)
            if (len(msg) > 0) return
          else if (any(popt) .and. nsub == proto_full%nlabel) then
            inp%ci%st = proto_full
          else if (any(popt) .and. nsub == proto_full%nb) then
            call structure_init(inp%ci%st, proto_full%avec, proto_full%frac, [(i, i=1, nsub)], msg)
            if (len(msg) > 0) return
          else
            msg = '[[sublattice]]: prototype '//trim(lat)//' has '//trim(itoa_d(proto_st%nlabel))//' sublattice(s) ('// &
                  trim(itoa_d(proto_st%nb))//' basis sites)'
            if (any(popt)) msg = msg//', or '//trim(itoa_d(proto_full%nlabel))//' with its optional sites ('// &
                                 trim(itoa_d(proto_full%nb))//' basis sites)'
            msg = msg//'; give positions explicitly to define another split'
            return
          end if
        else
          call match_prototype_positions(proto_full, popt, pos, owner, nsub, inp%ci%st, msg)
          if (len(msg) > 0) then; msg = '[[sublattice]]: '//msg; return; end if
        end if
      end if
      if (kspace .and. nmax > 1) then
        msg = 'method = "kspace" needs an ordered structure (one species per sublattice); disorder runs with method = "asr"'; return
      end if
      ! sphere radii (Bohr): one per sublattice, shared by its sites and by all species on it; on every sublattice or on none
      ! (equal spheres of the average WS radius)
      if (any(hrad)) then
        if (.not. all(hrad)) then; msg = '[[sublattice]] radius must be given on every sublattice or on none (equal spheres)'; return; end if
        rs = rin(inp%ci%st%label)
        call fill_spheres(cell_volume(inp%ci%st) * inp%ci%alat**3, rs, msg)
        if (len(msg) > 0) then; msg = '[[sublattice]] radius (Bohr): '//msg; return; end if
        allocate (inp%ci%srad(nsub))
        do k = 1, nsub; inp%ci%srad(k) = rs(findloc(inp%ci%st%label, k, 1)); end do
      end if
    end if
    ! the electrons of the cell come from the atoms: a structure of empty spheres (z = 0) only has none
    if (cell) then
      empty = all([(inp%species(inp%li%site_sp(i))%nval == 0, i=1, size(inp%li%site_sp))])
    else
      empty = all([((inp%species(inp%ci%spc(j, k))%nval == 0, j=1, inp%ci%nsc(k)), k=1, nsub)])
    end if
    if (empty) then; msg = 'the structure holds no atom (z > 0): empty spheres alone have no electrons'; return; end if
    if (table%has_key('sro')) then
      if (kspace .or. cell) then; msg = '[[sro]] needs method = "asr" on a structure with [[sublattice]]'; return; end if
      call read_sro(table, inp, msg); if (len(msg) > 0) return
    end if

    call section(table, 'scf', child)
    call check_keys(child, ['spin           ', 'xc             ', 'sim_beta       ', 'mixing         ', 'tolerance      ', &
                            'max_iterations ', 'zeta0          ', 'relativistic   ', 'start_potential', 'save_potential ', &
                            'mixing_restart ', 'mix_metric     ', 'step_limit     ', 'converge_enu   ', 'start          '], '[scf]', msg)
    if (len(msg) > 0) return
    if (kspace .and. (child%has_key('sim_beta') .or. child%has_key('start_potential') .or. child%has_key('save_potential') &
                      .or. child%has_key('mixing_restart') .or. child%has_key('start'))) then
      msg = '[scf] sim_beta / start / start_potential / save_potential / mixing_restart are read with method = "asr" only'; return
    end if
    call get_value(child, 'spin', inp%ci%nspin, 1)
    call get_value(child, 'xc', xcs, 'vbh'); inp%ci%xc = xcs
    call get_value(child, 'sim_beta', inp%ci%sim_beta, 1.0_dp)
    if (.not. kspace) then                         ! sim_beta fixes the hardness of the screening model; it has a lattice maximum
      block
        type(screen_t) :: scr
        call screen_structure(inp%ci%st, inp%ci%alat, inp%ci%sim_beta, scr, msg, closure=.false.)
        if (len(msg) > 0) then; msg = '[scf] sim_beta: '//msg; return; end if
      end block
    end if
    call get_value(child, 'mixing', inp%ci%beta, 0.3_dp)
    call get_value(child, 'mixing_restart', inp%ci%beta_restart, 0.0_dp)
    call get_value(child, 'tolerance', inp%ci%tol, merge(1.0e-6_dp, 1.0e-5_dp, kspace))
    call get_value(child, 'max_iterations', inp%ci%maxit, merge(100, 60, kspace))
    call get_value(child, 'zeta0', inp%ci%zeta0, merge(0.4_dp, 0.1_dp, kspace))
    if (abs(inp%ci%zeta0) > 1.0_dp) then; msg = '[scf] zeta0 (start spin polarisation of the valence) must be in [-1, 1]'; return; end if
    call get_value(child, 'relativistic', inp%ci%relativistic, .true.)
    call get_value(child, 'mix_metric', xcs, 'radial'); inp%ci%mix_metric = xcs
    if (xcs /= 'radial' .and. xcs /= 'valence') then; msg = '[scf] mix_metric must be "radial" or "valence"'; return; end if
    call get_value(child, 'step_limit', xcs, 'point'); inp%ci%step_limit = xcs
    if (xcs /= 'point' .and. xcs /= 'norm') then; msg = '[scf] step_limit must be "point" or "norm"'; return; end if
    call get_value(child, 'converge_enu', inp%ci%converge_enu, .false.)
    call get_value(child, 'start_potential', xcs, ''); inp%ci%pot_in = xcs
    call get_value(child, 'start', xcs, '')
    if (len(xcs) > 0 .and. xcs /= 'atoms' .and. xcs /= 'endpoints') then
      msg = '[scf] start must be "atoms" or "endpoints" (or give start_potential)'; return
    end if
    if (len(xcs) > 0 .and. len_trim(inp%ci%pot_in) > 0) then
      msg = '[scf] give either start or start_potential, not both'; return
    end if
    if (len_trim(inp%ci%pot_in) > 0) then
      inp%start = 'file'
    else if (len(xcs) > 0) then
      inp%start = xcs
    else if (.not. kspace .and. allocated(inp%ci%nsc)) then
      inp%start = merge('endpoints', 'atoms    ', any(inp%ci%nsc > 1)); inp%start = trim(inp%start)
    else
      inp%start = 'atoms'
    end if
    call get_value(child, 'save_potential', xcs, ''); inp%ci%pot_out = xcs

    if (kspace .and. table%has_key('asr')) then; msg = '[asr] is read with method = "asr" only'; return; end if
    if (.not. kspace .and. table%has_key('kspace')) then; msg = '[kspace] is read with method = "kspace" only'; return; end if
    call section(table, 'asr', child)
    call check_keys(child, ['levels          ', 'recursion_steps ', 'rank            ', 'supercell       ', 'flip_radius     ', &
                            'contour_points  ', 'cluster_radius  ', 'inversion_radius', 'ed_terminator   ', 'fermi_kt        ', &
                            'fermi_poles     ', 'depth_tol       ', 'ef_scan         ', 'ef_scan_step    ', 'ef_scan_center  ', &
                            'ef_scan_dump    ', 'route           ', 'alpha_scale     ', 'energy_block    ', 'ef_linear_max   ', &
                            'common_alpha    ', 'depth_check     ', 'ed_metric       ', 'chain_tol       ', &
                            'sum_rule_check  '], &
                   '[asr]', msg)
    if (len(msg) > 0) return
    call get_value(child, 'levels', inp%ci%nlevels, 4)
    call get_value(child, 'rank', inp%ci%maxrank, 1)
    if (child%has_key('supercell')) print '(a)', '  note: [asr] supercell is no longer used: the recursion runs on a cluster of '// &
      'sites about the start site, sized by levels'
    call get_value(child, 'flip_radius', inp%ci%flip_radius, 99)
    call get_value(child, 'contour_points', inp%ci%ncont, 32)
    call get_value(child, 'cluster_radius', inp%ci%rcl, inp%ci%rcl)
    call get_value(child, 'inversion_radius', inp%ci%rinv, inp%ci%rinv)
    call get_value(child, 'common_alpha', inp%ci%common_alpha, .false.)
    call get_value(child, 'ed_terminator', edt, 'hull'); inp%ci%ed_tail = edt
    call get_value(child, 'fermi_kt', inp%ci%fermi_kt, 0.001_dp)
    call get_value(child, 'fermi_poles', inp%ci%fermi_poles, 0)
    call get_value(child, 'depth_tol', inp%ci%depth_tol, inp%ci%depth_tol)
    call get_value(child, 'depth_check', inp%ci%energy_depth_check, .true.)
    ! one extra contour pass at the start: cheap on an ordered compound, many hours on a disordered sublattice (large
    ! augmented space), so it runs by default only when every sublattice holds one species
    ordered = .true.
    if (allocated(inp%ci%nsc)) ordered = all(inp%ci%nsc == 1)
    call get_value(child, 'sum_rule_check', inp%ci%sum_rule_check, ordered)
    call get_value(child, 'ed_metric', xcs, 'gamma'); inp%ci%ed_metric = xcs
    if (xcs /= 'central' .and. xcs /= 'sublattice' .and. xcs /= 'gamma') then
      msg = "[asr] ed_metric must be 'central', 'sublattice' or 'gamma'"; return
    end if
    call get_value(child, 'chain_tol', inp%ci%chain_tol, 0.0_dp)
    if (inp%ci%chain_tol < 0.0_dp) then; msg = '[asr] chain_tol must be >= 0 (0: off)'; return; end if
    call get_value(child, 'ef_scan', inp%ci%ef_scan, 0)
    call get_value(child, 'ef_scan_step', inp%ci%ef_scan_step, inp%ci%ef_scan_step)
    call get_value(child, 'ef_scan_center', inp%ci%ef_scan_center, inp%ci%ef_scan_center)
    call get_value(child, 'ef_scan_dump', xcs, ''); inp%ci%ef_scan_dump = xcs
    call get_value(child, 'route', xcs, 'edc'); inp%ci%route = xcs
    if (xcs /= 'edc' .and. xcs /= 'ed3') then; msg = "[asr] route must be 'edc' or 'ed3'"; return; end if
    ! route ed3: 200 steps, enough for a few mRy of fermi_kt; route edc: 0 = levels
    call get_value(child, 'recursion_steps', inp%ci%nrec, merge(max(200, inp%ci%nlevels), 0, xcs == 'ed3'))
    if (inp%ci%chain_tol > 0.0_dp .and. xcs /= 'ed3') then; msg = '[asr] chain_tol needs route = "ed3"'; return; end if
    call get_value(child, 'alpha_scale', inp%ci%alpha_scale, 1.0_dp)
    if (inp%ci%alpha_scale <= 0.0_dp) then; msg = '[asr] alpha_scale must be positive'; return; end if
    call get_value(child, 'energy_block', inp%ci%eblock, 0)
    if (inp%ci%eblock < 0) then; msg = '[asr] energy_block must be >= 0'; return; end if
    call get_value(child, 'ef_linear_max', inp%ci%ef_linear_max, 0.0_dp)
    if (inp%ci%ef_linear_max < 0.0_dp) then; msg = '[asr] ef_linear_max must be >= 0'; return; end if

    if (kspace .and. table%has_key('epi')) then; msg = '[epi] is read with method = "asr" only'; return; end if
    call section(table, 'epi', child)
    call check_keys(child, ['shells       ', 'lambda_points', 'file         ', 'symmetric    ', 'mu_derivative', 'medium       ', &
                            'sro          ', 'medium_tol   ', 'energy_block '], '[epi]', msg)
    if (len(msg) > 0) return
    call get_value(child, 'symmetric', inp%ci%epi_sym, .false.)
    call get_value(child, 'mu_derivative', inp%ci%epi_dmu, .false.)
    call get_value(child, 'shells', inp%ci%epi_shells, 0)
    call get_value(child, 'lambda_points', inp%ci%epi_nlam, 4)
    call get_value(child, 'file', inp%epi_file, 'epi.toml')
    call get_value(child, 'energy_block', inp%ci%epi_eblock, inp%ci%eblock)
    if (inp%ci%epi_eblock < 0) then; msg = '[epi] energy_block must be >= 0'; return; end if
    if (inp%ci%epi_shells < 0 .or. inp%ci%epi_shells > 20) then; msg = '[epi] shells must be 0 (off) .. 20'; return; end if
    if (inp%ci%epi_nlam < 1 .or. inp%ci%epi_nlam > 32) then; msg = '[epi] lambda_points must be 1 .. 32'; return; end if
    if (inp%ci%epi_dmu .and. inp%ci%fermi_kt <= 0.0_dp) then
      msg = '[epi] mu_derivative needs [asr] fermi_kt > 0 (thermal window and thermal DOS)'; return
    end if
    call read_epi_medium(child, inp, msg); if (len(msg) > 0) return

    call section(table, 'kspace', child)
    call check_keys(child, ['nk          ', 'bz          ', 'smear       ', 'sigma       ', 'trace       ', 'dos_nk      ', &
                            'sphere_ratio', 'second_order', 'alpha_scale ', 'std_alpha   '], '[kspace]', msg)
    if (len(msg) > 0) return
    call get_value(child, 'nk', inp%li%nk, 12)
    call get_value(child, 'bz', str, 'tetra'); inp%li%bz = str
    call get_value(child, 'smear', inp%li%smear, 0.01_dp)
    call get_value(child, 'sigma', inp%li%sigma, 0.7_dp)
    call get_value(child, 'trace', inp%li%trace, .false.)
    call get_value(child, 'dos_nk', inp%li%dos_nk, 24)
    call get_value(child, 'second_order', inp%li%second_order, .false.)
    call get_value(child, 'alpha_scale', inp%li%alpha_scale, 1.0_dp)
    call get_value(child, 'std_alpha', inp%li%std_alpha, .false.)
    if (inp%li%alpha_scale <= 0.0_dp) then; msg = '[kspace] alpha_scale must be positive'; return; end if
    call get_value(child, 'sphere_ratio', ratio, 1.0_dp)

    call section(table, 'dos', child)
    call check_keys(child, ['emin   ', 'emax   ', 'npoints', 'eta    '], '[dos]', msg); if (len(msg) > 0) return
    call get_value(child, 'emin', inp%emin, -1.0_dp)
    call get_value(child, 'emax', inp%emax, 1.0_dp)
    call get_value(child, 'npoints', inp%npoints, merge(801, 401, kspace))
    call get_value(child, 'eta', inp%eta, merge(0.01_dp, 0.02_dp, kspace))

    call section(table, 'output', child)
    call check_keys(child, ['dos_file   ', 'out_file   ', 'params_file'], '[output]', msg); if (len(msg) > 0) return
    if (.not. kspace .and. child%has_key('params_file')) then; msg = '[output] params_file is written by method = "kspace" only'; return; end if
    call get_value(child, 'dos_file', inp%dos_file, 'dos.dat')
    call get_value(child, 'out_file', inp%out_file, 'asr.out')
    call get_value(child, 'params_file', inp%li%params_file, 'params.dat')

    if (table%has_key('spectral')) then                ! Bloch spectral function after the SCF (asr_spectral)
      if (kspace) then; msg = '[spectral] is read with method = "asr" only'; return; end if
      call section(table, 'spectral', child)
      call check_keys(child, ['kpath  ', 'labels ', 'nk     ', 'emin   ', 'emax   ', 'npoints', 'eta    ', 'rmax   ', 'steps  ', &
                              'file   ', 'window '], '[spectral]', msg)
      if (len(msg) > 0) return
      nullify (arr); call get_value(child, 'kpath', arr, requested=.false.)
      if (.not. associated(arr)) then; msg = '[spectral] needs kpath = [[kx, ky, kz], ...] (Cartesian, units 2 pi / a)'; return; end if
      if (len(arr) < 2) then; msg = '[spectral] kpath needs at least two points'; return; end if
      allocate (inp%ci%spectral%kpts(3, len(arr)), inp%ci%spectral%labels(len(arr))); inp%ci%spectral%labels = ''
      do i = 1, len(arr)
        nullify (ka); call get_value(arr, i, ka)
        if (.not. associated(ka)) then; msg = '[spectral] kpath: each point is an array of 3 numbers'; return; end if
        if (len(ka) /= 3) then; msg = '[spectral] kpath: each point is an array of 3 numbers'; return; end if
        do j = 1, 3; call get_value(ka, j, x); inp%ci%spectral%kpts(j, i) = x; end do
      end do
      nullify (arr); call get_value(child, 'labels', arr, requested=.false.)
      if (associated(arr)) then
        if (len(arr) /= size(inp%ci%spectral%kpts, 2)) then; msg = '[spectral] labels needs one label per kpath point'; return; end if
        do i = 1, len(arr); call get_value(arr, i, str); inp%ci%spectral%labels(i) = str; end do
      end if
      call get_value(child, 'nk', inp%ci%spectral%nk, 30)
      call get_value(child, 'emin', inp%ci%spectral%emin, inp%emin)
      call get_value(child, 'emax', inp%ci%spectral%emax, inp%emax)
      call get_value(child, 'npoints', inp%ci%spectral%ne, 201)
      call get_value(child, 'eta', inp%ci%spectral%eta, 0.01_dp)
      call get_value(child, 'rmax', inp%ci%spectral%rmax, 2.0_dp)
      call get_value(child, 'window', str, 'ball')
      if (str /= 'ball' .and. str /= 'sharp') then; msg = '[spectral] window must be "ball" or "sharp"'; return; end if
      inp%ci%spectral%window = str
      call get_value(child, 'steps', inp%ci%spectral%nsteps, 0)
      call get_value(child, 'file', inp%spec_file, 'spectral.dat')
      if (inp%ci%spectral%nk < 1) then; msg = '[spectral] nk must be >= 1'; return; end if
      if (inp%ci%spectral%ne < 2) then; msg = '[spectral] npoints must be >= 2'; return; end if
      if (inp%ci%spectral%eta <= 0.0_dp) then; msg = '[spectral] eta must be > 0'; return; end if
      if (inp%ci%spectral%rmax <= 0.0_dp) then; msg = '[spectral] rmax must be > 0'; return; end if
      if (inp%ci%spectral%emax <= inp%ci%spectral%emin) then; msg = '[spectral] emax must be above emin'; return; end if
      if (inp%ci%spectral%nsteps < 0) then; msg = '[spectral] steps must be >= 0'; return; end if
      inp%ci%spectral%on = .true.
    end if

    ! ---- validation
    if (inp%ci%nspin /= 1 .and. inp%ci%nspin /= 2) msg = '[scf] spin must be 1 or 2'
    if (inp%ci%nlevels < 2) msg = '[asr] levels must be >= 2'
    if (inp%ci%nrec /= 0 .and. inp%ci%nrec < inp%ci%nlevels) msg = '[asr] recursion_steps must be 0 or >= levels'
    if (inp%ci%maxrank < 0) msg = '[asr] rank must be >= 0'
    if (inp%ci%fermi_poles < 0 .or. inp%ci%fermi_poles > 200) msg = '[asr] fermi_poles must be 0 (automatic) .. 200'
    if (edt /= 'hull' .and. edt /= 'bp' .and. edt /= 'avg2' .and. edt /= 'gap' .and. edt /= 'exact') &
      msg = "[asr] ed_terminator must be 'hull', 'bp', 'avg2', 'gap' or 'exact'"
    if (edt == 'exact' .and. (inp%ci%route /= 'ed3' .or. inp%ci%eblock /= 0)) &
      msg = "[asr] ed_terminator = 'exact' (diagnostic) needs route = 'ed3' and energy_block = 0"
    if (inp%li%bz /= 'tetra' .and. inp%li%bz /= 'gauss') msg = "[kspace] bz must be 'tetra' or 'gauss'"
    if (inp%li%nk < 4) msg = '[kspace] nk must be >= 4'
    if (ratio <= 0.0_dp) msg = '[kspace] sphere_ratio must be > 0'
    if (inp%emax <= inp%emin) msg = '[dos] emax must exceed emin'
    if (len(msg) > 0) return
    call resolved_input(table, filename, inp%method, inp%resolved)

    if (kspace) then
      ! the k-space input of the same structure
      inp%li%resolved = inp%resolved
      inp%li%name = inp%name; inp%li%infile = inp%infile; inp%li%workdir = inp%workdir
      inp%li%dos_file = inp%dos_file; inp%li%out_file = inp%out_file
      inp%li%alat_angstrom = alat; inp%li%xc = trim(inp%ci%xc); inp%li%spin = inp%ci%nspin
      inp%li%mixing = inp%ci%beta; inp%li%tolerance = inp%ci%tol; inp%li%maxit = inp%ci%maxit; inp%li%zeta0 = inp%ci%zeta0
      inp%li%relativistic = inp%ci%relativistic
      inp%li%mix_metric = inp%ci%mix_metric; inp%li%step_limit = inp%ci%step_limit; inp%li%converge_enu = inp%ci%converge_enu
      inp%li%emin = inp%emin; inp%li%emax = inp%emax; inp%li%npoints = inp%npoints; inp%li%dos_smear = inp%eta
      if (abs(ratio - 1.0_dp) > 1.0e-12_dp .and. (allocated(inp%ci%srad) .or. allocated(inp%li%site_rad))) then
        msg = '[kspace] sphere_ratio and radius exclude each other: give radius on every [[sublattice]] instead'; return
      end if
      if (cell) then
        if (abs(ratio - 1.0_dp) > 1.0e-12_dp) then; msg = '[kspace] sphere_ratio needs a decorated B2 structure'; return; end if
        inp%li%lattice = 'cell'; inp%li%species = inp%species
      else if (is_cubic_dec) then
        call kspace_cell(inp%ci%dec, inp%species, inp%ci%spc(1, :), inp%subname, ratio, inp%li, msg)
      else
        call kspace_structure_cell(inp%ci%st, inp%species, inp%ci%spc(1, :), inp%subname, ratio, inp%li, msg)
      end if
      if (len(msg) > 0) return
      ! one class per sublattice (site_sp): the sphere of the sublattice
      if (allocated(inp%ci%srad)) inp%li%site_rad = inp%ci%srad(inp%li%site_sp)
    end if
  end subroutine read_run_input

  !> Nuclear charge and valence of one [[species]] entry.  An atom has z > 0 and 1 <= nval <= z.  z = 0 is an empty sphere, or
  !> the vacancy component of a partly filled site.  It has no nucleus, no core and no electrons of its own (nval = 0).  It still
  !> has its own potential, valence charge (from the neighbours) and potential parameters.  Every other combination is an
  !> input error.
  subroutine check_species_charge(spec, msg)
    type(lmto_species_t), intent(in) :: spec
    character(len=:), allocatable, intent(inout) :: msg
    if (spec%z < 0.0_dp .or. spec%nval < 0) then
      msg = '[[species]] '//spec%symbol//': z and nval must be >= 0'
    else if (spec%z == 0.0_dp .and. spec%nval /= 0) then
      msg = '[[species]] '//spec%symbol//': z = 0 is an empty sphere (or a vacancy) and has no electrons of its own: nval must be 0'
    else if (spec%z > 0.0_dp .and. spec%nval == 0) then
      msg = '[[species]] '//spec%symbol//': an atom (z > 0) needs nval >= 1; z = 0 with nval = 0 is an empty sphere'
    else if (real(spec%nval, dp) > spec%z) then
      msg = '[[species]] '//spec%symbol//': nval must not exceed z'
    end if
  end subroutine check_species_charge

  !> +U keys of one [[species]] entry (asr_hubbard): hubbard_u and hubbard_j in eV (U >= 0, 0 <= J <= U), hubbard_l = 2 (the d
  !> shell, the only one supported).  hubbard_j and hubbard_l need hubbard_u.  U_eff = U - J is converted to Ry here, the one
  !> place of the conversion.  With hubbard_u given, the defaults of hubbard_j and hubbard_l are written into the table for the
  !> resolved input.  A species without hubbard_u adds no key: it has no +U, and the resolved input of such runs is unchanged.
  !> Only an atom (z > 0) takes hubbard_u: an empty sphere has no d shell of its own.
  subroutine read_hubbard(sp, spec, msg)
    use asr_hubbard, only: hubbard_ueff_ry, hubbard_l
    type(toml_table), intent(inout) :: sp
    type(lmto_species_t), intent(inout) :: spec
    character(len=:), allocatable, intent(inout) :: msg
    if (.not. sp%has_key('hubbard_u')) then
      if (sp%has_key('hubbard_j') .or. sp%has_key('hubbard_l')) msg = '[[species]] hubbard_j / hubbard_l need hubbard_u'
      return
    end if
    if (spec%z == 0.0_dp) then
      msg = '[[species]] '//spec%symbol//': hubbard_u needs an atom (z > 0); an empty sphere (z = 0) has no d shell of its own'
      return
    end if
    call get_value(sp, 'hubbard_u', spec%hub_u_ev, 0.0_dp)
    call get_value(sp, 'hubbard_j', spec%hub_j_ev, 0.0_dp)
    call get_value(sp, 'hubbard_l', spec%hub_l, hubbard_l)
    if (.not. (spec%hub_u_ev >= 0.0_dp .and. spec%hub_u_ev < 1.0e3_dp)) then
      msg = '[[species]] hubbard_u (eV) must be >= 0 (and below 1000)'; return
    end if
    if (.not. (spec%hub_j_ev >= 0.0_dp .and. spec%hub_j_ev <= spec%hub_u_ev)) then
      msg = '[[species]] hubbard_j (eV) must satisfy 0 <= hubbard_j <= hubbard_u'; return
    end if
    if (spec%hub_l /= hubbard_l) then
      msg = '[[species]] hubbard_l: only 2 (the d shell) is supported'; return
    end if
    spec%hub_ueff = hubbard_ueff_ry(spec%hub_u_ev, spec%hub_j_ev)
  end subroutine read_hubbard

  !> [[sro]] entries (read_sro_list): first-shell short-range order of the SCF.  One sublattice: symmetric off-diagonal
  !> Warren-Cowley parameters, the diagonal is derived.  Two sublattices: both marginals must vanish (asr_sro).  Fills
  !> inp%ci%sro_cond for every sublattice pair (alpha = 0 where no entry).
  subroutine read_sro(table, inp, msg)
    type(toml_table), intent(inout) :: table
    type(run_input_t), intent(inout) :: inp
    character(len=:), allocatable, intent(out) :: msg
    type(toml_array), pointer :: arr
    logical, allocatable :: given(:, :, :)
    real(dp), allocatable :: cond(:, :, :, :, :)
    msg = ''
    call get_value(table, 'sro', arr, requested=.false.)
    if (.not. associated(arr)) then; msg = '[[sro]] must be an array of tables'; return; end if
    call read_sro_list(arr, '[[sro]]', 1, inp, cond, given, msg); if (len(msg) > 0) return
    inp%ci%sro = .true.
    inp%ci%sro_cond = cond(:, :, :, :, 1)
  end subroutine read_sro

  !> [epi] medium = "random" | "correlated": the configurations of the sites around the pair.  "correlated" takes the
  !> Warren-Cowley parameters of [[epi.sro]] (any shell), or of [[sro]] if there are none, and needs [asr] rank = 1.
  subroutine read_epi_medium(child, inp, msg)
    type(toml_table), intent(inout) :: child
    type(run_input_t), intent(inout) :: inp
    character(len=:), allocatable, intent(out) :: msg
    type(toml_array), pointer :: arr
    character(len=:), allocatable :: str
    msg = ''
    call get_value(child, 'medium', str, 'random')
    if (str /= 'random' .and. str /= 'correlated') then; msg = '[epi] medium must be "random" or "correlated"'; return; end if
    inp%ci%epi_corr = str == 'correlated'
    call get_value(child, 'medium_tol', inp%ci%epi_corr_tol, inp%ci%epi_corr_tol)
    if (inp%ci%epi_corr_tol < 0.0_dp .or. inp%ci%epi_corr_tol > 0.1_dp) then; msg = '[epi] medium_tol must be 0 .. 0.1'; return; end if
    if (.not. inp%ci%epi_corr) then
      if (child%has_key('sro')) msg = '[[epi.sro]] needs [epi] medium = "correlated"'
      return
    end if
    if (inp%ci%maxrank /= 1) then; msg = '[epi] medium = "correlated" needs [asr] rank = 1'; return; end if
    if (child%has_key('sro')) then
      nullify (arr); call get_value(child, 'sro', arr, requested=.false.)
      if (.not. associated(arr)) then; msg = '[[epi.sro]] must be an array of tables'; return; end if
      call read_sro_list(arr, '[[epi.sro]]', 20, inp, inp%ci%epi_cond, inp%ci%epi_given, msg)
    else if (inp%ci%sro) then
      inp%ci%epi_cond = reshape(inp%ci%sro_cond, [shape(inp%ci%sro_cond), 1])
      allocate (inp%ci%epi_given(size(inp%ci%nsc), size(inp%ci%nsc), 1)); inp%ci%epi_given = .true.
    else
      msg = '[epi] medium = "correlated" needs [[epi.sro]] or [[sro]]'
    end if
  end subroutine read_epi_medium

  !> Entries of [[sro]] or [[epi.sro]] (label): sublattices = ["A", "B"] (optional with one sublattice), shell = 1 .. maxsh,
  !> pairs = [["Fe", "Ni", alpha], ...].  One sublattice: unlike pairs, symmetric; two sublattices: pair [a, b, alpha] is
  !> species a on the first, b on the second, and unset pairs are 0.  cond(k, k', kappa, kappa', shell): the conditional
  !> probabilities of asr_sro (the concentrations where no entry is given); given(kappa, kappa', shell): entries, as written.
  subroutine read_sro_list(arr, label, maxsh, inp, cond, given, msg)
    type(toml_array), intent(inout) :: arr
    character(len=*), intent(in) :: label
    integer, intent(in) :: maxsh
    type(run_input_t), intent(in) :: inp
    real(dp), allocatable, intent(out) :: cond(:, :, :, :, :)
    logical, allocatable, intent(out) :: given(:, :, :)
    character(len=:), allocatable, intent(out) :: msg
    type(toml_array), pointer :: ka, kb
    type(toml_table), pointer :: sp
    real(dp), allocatable :: alpha(:, :, :, :, :), cnd(:, :)
    logical, allocatable :: seen(:, :, :, :, :)
    character(len=:), allocatable :: str
    integer :: nsub, nmax, i, j, k, ish, ks(2), kk(2), n1, n2
    real(dp) :: x
    msg = ''
    nsub = size(inp%ci%nsc); nmax = maxval(inp%ci%nsc)
    allocate (alpha(nmax, nmax, nsub, nsub, maxsh), given(nsub, nsub, maxsh), seen(nmax, nmax, nsub, nsub, maxsh), &
              cond(nmax, nmax, nsub, nsub, maxsh))
    alpha = 0.0_dp; given = .false.; seen = .false.; cond = 0.0_dp
    do i = 1, len(arr)
      call get_value(arr, i, sp)
      if (.not. associated(sp)) then; msg = label//' must be an array of tables'; return; end if
      call check_keys(sp, ['sublattices', 'shell      ', 'pairs      '], label, msg); if (len(msg) > 0) return
      call get_value(sp, 'shell', ish, 1)
      if (maxsh == 1 .and. ish /= 1) then; msg = label//' shell: only the first shell (1) is implemented'; return; end if
      if (ish < 1 .or. ish > maxsh) then; msg = label//' shell is outside the allowed range'; return; end if
      nullify (ka); call get_value(sp, 'sublattices', ka, requested=.false.)
      if (associated(ka)) then
        if (len(ka) /= 2) then; msg = label//' sublattices = ["A", "B"] (two names, may be equal)'; return; end if
        do j = 1, 2
          call get_value(ka, j, str); ks(j) = 0
          do k = 1, nsub
            if (trim(inp%subname(k)) == str) ks(j) = k
          end do
          if (ks(j) == 0) then; msg = label//' sublattices: '//str//' is not a [[sublattice]] name'; return; end if
        end do
      else
        if (nsub /= 1) then; msg = label//' needs sublattices = ["A", "B"] when there are several sublattices'; return; end if
        ks = 1
      end if
      if (given(ks(1), ks(2), ish) .or. given(ks(2), ks(1), ish)) then; msg = label//' sublattice pair given twice'; return; end if
      given(ks(1), ks(2), ish) = .true.
      nullify (ka); call get_value(sp, 'pairs', ka, requested=.false.)
      if (.not. associated(ka)) then; msg = label//' needs pairs = [["A", "B", alpha], ...]'; return; end if
      do j = 1, len(ka)
        nullify (kb); call get_value(ka, j, kb)
        if (.not. associated(kb)) then; msg = label//' pairs must be [["A", "B", alpha], ...]'; return; end if
        if (len(kb) /= 3) then; msg = label//' pairs must be [["A", "B", alpha], ...]'; return; end if
        do k = 1, 2
          call get_value(kb, k, str); kk(k) = 0
          if (.not. allocated(str)) then; msg = label//' pairs must be [["A", "B", alpha], ...]'; return; end if
          do n1 = 1, inp%ci%nsc(ks(k))
            if (inp%species(inp%ci%spc(n1, ks(k)))%symbol == str) kk(k) = n1
          end do
          if (kk(k) == 0) then; msg = label//' pair species '//str//' is not on sublattice '//trim(inp%subname(ks(k))); return; end if
        end do
        call get_value(kb, 3, x)
        if (ks(1) == ks(2) .and. kk(1) == kk(2)) then
          msg = label//' alpha of a species with itself is derived (one sublattice); give the unlike pairs only'; return
        end if
        if (seen(kk(1), kk(2), ks(1), ks(2), ish)) then; msg = label//' pair given twice'; return; end if
        alpha(kk(1), kk(2), ks(1), ks(2), ish) = x; alpha(kk(2), kk(1), ks(2), ks(1), ish) = x
        seen(kk(1), kk(2), ks(1), ks(2), ish) = .true.; seen(kk(2), kk(1), ks(2), ks(1), ish) = .true.
      end do
    end do
    if (maxsh == 1) then                                   ! [[sro]]: the restrictions of the SCF model
      if (count([(given(k, k, 1), k=1, nsub)]) > 1) then
        msg = '[[sro]] same-sublattice SRO on more than one sublattice is not supported (screening uses one SRO shell)'; return
      end if
      if (count([(given(k, k, 1), k=1, nsub)]) == 1 .and. count(given) > 1) then
        msg = '[[sro]] combining same-sublattice and inter-sublattice SRO is not supported (screening uses one SRO shell)'; return
      end if
    end if
    do ish = 1, maxsh
      do i = 1, nsub
        do j = 1, nsub
          n1 = inp%ci%nsc(i); n2 = inp%ci%nsc(j)
          call sro_conditional(inp%ci%conc(1:n1, i), inp%ci%conc(1:n2, j), alpha(1:n1, 1:n2, i, j, ish), i == j, cnd, msg)
          if (len(msg) > 0) then
            msg = label//' '//trim(inp%subname(i))//' - '//trim(inp%subname(j))//': '//msg; return
          end if
          cond(1:n1, 1:n2, i, j, ish) = cnd
        end do
      end do
    end do
  end subroutine read_sro_list

  !> The ordered decorated structure as a k-space cell (li%lattice, cell_vec, site_pos, site_sp, species): the decoration cell is
  !> reduced to its primitive cell by the centering translations (I or F) that map every sublattice onto itself; one ASA class per
  !> sublattice (a species on several sublattices is labelled species@sublattice).  sphere_ratio /= 1: unequal spheres, B2 only
  !> (two sublattices, one site each, in the cubic cell; the sublattice at the origin is A).
  subroutine kspace_cell(dec, species, spc1, subname, ratio, li, msg)
    type(decoration_t), intent(in) :: dec
    type(lmto_species_t), intent(in) :: species(:)
    integer, intent(in) :: spc1(:)
    character(len=*), intent(in) :: subname(:)
    real(dp), intent(in) :: ratio
    type(lmto_input_t), intent(inout) :: li
    character(len=:), allocatable, intent(inout) :: msg
    integer :: tr(3, 4), ntr, i, j, t, k, p, nkeep, h(3)
    integer, allocatable :: keep(:)
    logical :: dup
    p = dec%period
    ! centering translations (half-lattice units) that are symmetries of the decoration
    tr(:, 1) = 0; ntr = 1
    if (invariant([0, p, p]) .and. invariant([p, 0, p]) .and. invariant([p, p, 0])) then
      tr(:, 2) = [0, p, p]; tr(:, 3) = [p, 0, p]; tr(:, 4) = [p, p, 0]; ntr = 4
      li%cell_vec = 0.5_dp * real(p, dp) * reshape([0.0_dp, 1.0_dp, 1.0_dp, 1.0_dp, 0.0_dp, 1.0_dp, 1.0_dp, 1.0_dp, 0.0_dp], [3, 3])
    else if (invariant([p, p, p])) then
      tr(:, 2) = [p, p, p]; ntr = 2
      li%cell_vec = 0.5_dp * real(p, dp) * reshape([-1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp, -1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp, -1.0_dp], [3, 3])
    else
      li%cell_vec = 0.0_dp
      do k = 1, 3; li%cell_vec(k, k) = real(p, dp); end do
    end if
    allocate (keep(dec%nsite)); nkeep = 0
    do i = 1, dec%nsite
      dup = .false.
      do j = 1, nkeep
        do t = 1, ntr
          if (all(modulo(dec%pts(:, i) - dec%pts(:, keep(j)) - tr(:, t), dec%m) == 0)) dup = .true.
        end do
      end do
      if (.not. dup) then; nkeep = nkeep + 1; keep(nkeep) = i; end if
    end do
    li%site_pos = 0.5_dp * real(dec%pts(:, keep(1:nkeep)), dp)
    li%site_sp = dec%pcls(keep(1:nkeep))
    li%site_classes = .false.
    allocate (li%species(dec%ncls))
    do k = 1, dec%ncls
      li%species(k) = species(spc1(k))
      if (count(spc1 == spc1(k)) > 1) li%species(k)%symbol = trim(species(spc1(k))%symbol)//'@'//trim(subname(k))
    end do
    li%lattice = 'cell'
    if (abs(ratio - 1.0_dp) > 1.0e-12_dp) then
      if (dec%ncls /= 2 .or. nkeep /= 2 .or. ntr /= 1 .or. p /= 1) then
        msg = '[kspace] sphere_ratio is implemented for B2 (two sublattices on the simple-cubic cell of the bcc graph) only'; return
      end if
      ! asr_lmto_driver's B2: species 1 at the origin, species 2 at the cube centre, r_1 / r_2 = ratio
      li%lattice = 'b2'; li%ratio = ratio
      li%species = [li%species(li%site_sp(1)), li%species(li%site_sp(2))]
    end if
  contains
    logical function invariant(v)
      integer, intent(in) :: v(3)
      integer :: n
      invariant = .true.
      do n = 1, dec%nsite
        h = modulo(dec%pts(:, n) + v, dec%m)
        if (dec%tab(h(1), h(2), h(3)) /= dec%pcls(n)) invariant = .false.
      end do
    end function invariant
  end subroutine kspace_cell

  !> An ordered structure st (prototype or explicit vectors with [[sublattice]]) as a k-space cell.
  subroutine kspace_structure_cell(st, species, spc1, subname, ratio, li, msg)
    type(structure_t), intent(in) :: st
    type(lmto_species_t), intent(in) :: species(:)
    integer, intent(in) :: spc1(:)
    character(len=*), intent(in) :: subname(:)
    real(dp), intent(in) :: ratio
    type(lmto_input_t), intent(inout) :: li
    character(len=:), allocatable, intent(inout) :: msg
    integer :: k
    if (abs(ratio - 1.0_dp) > 1.0e-12_dp) then
      if (st%nlabel /= 2 .or. st%nb /= 2 .or. maxval(abs(st%avec - reshape([1, 0, 0, 0, 1, 0, 0, 0, 1], [3, 3]) * 1.0_dp)) > 1.0e-9_dp) then
        msg = '[kspace] sphere_ratio is implemented for B2 (two sublattices on the simple-cubic cell of the bcc graph) only'; return
      end if
      li%lattice = 'b2'; li%ratio = ratio
    else
      li%lattice = 'cell'
    end if
    li%cell_vec = st%avec
    li%site_pos = st%tau
    li%site_sp = st%label
    li%site_classes = .false.
    allocate (li%species(st%nlabel))
    do k = 1, st%nlabel
      li%species(k) = species(spc1(k))
      if (count(spc1 == spc1(k)) > 1) li%species(k)%symbol = trim(species(spc1(k))%symbol)//'@'//trim(subname(k))
    end do
    if (li%lattice == 'b2') li%species = [li%species(li%site_sp(1)), li%species(li%site_sp(2))]
  end subroutine kspace_structure_cell

  !> Match explicit fractional positions pos(3, n) with sublattice labels owner(1:n) against a prototype structure p with the
  !> optional sites opt(b).  Every other site must belong to one sublattice.  An optional site without a position is left out.
  !> Without optional sites in pos the structure is the default one, with the sites in the prototype's order.
  subroutine match_prototype_positions(p, opt, pos, owner, nsub, s, msg)
    use asr_crystal, only: same_frac
    type(structure_t), intent(in) :: p
    logical, intent(in) :: opt(:)
    real(dp), intent(in) :: pos(:, :)
    integer, intent(in) :: owner(:), nsub
    type(structure_t), intent(out) :: s
    character(len=:), allocatable, intent(out) :: msg
    integer :: lab(p%nb), i, b
    integer, allocatable :: keep(:)
    logical :: hit
    msg = ''; lab = 0
    do i = 1, size(pos, 2)
      hit = .false.
      do b = 1, p%nb
        if (same_frac(pos(:, i), p%frac(:, b))) then
          if (lab(b) /= 0 .and. lab(b) /= owner(i)) then; msg = 'two sublattices share a site'; return; end if
          lab(b) = owner(i); hit = .true.; exit
        end if
      end do
      if (.not. hit) then; msg = 'a sublattice position is not a basis site of the prototype'; return; end if
    end do
    if (any(lab == 0 .and. .not. opt)) then; msg = 'a site of the prototype belongs to no sublattice'; return; end if
    do i = 1, nsub
      if (.not. any(lab == i)) then; msg = 'a sublattice has no site'; return; end if
    end do
    keep = pack([(b, b=1, p%nb)], lab > 0)
    call structure_init(s, p%avec, p%frac(:, keep), lab(keep), msg)
  end subroutine match_prototype_positions

  function itoa_d(i) result(t)
    integer, intent(in) :: i
    character(len=12) :: t
    write (t, '(i0)') i
  end function itoa_d

  subroutine run_input(inp, ok, res_out)
    type(run_input_t), intent(inout) :: inp
    logical, intent(out) :: ok
    type(class_scf_result_t), intent(out), optional :: res_out     !! method = "asr": the result of the class SCF (tests)
    if (inp%method == 'kspace') then
      ! k space has no MPI split: rank 0 runs it, the other ranks wait at the end
      ok = .true.
      if (par_size() > 1) print '(a,i0,a)', '  kspace: no MPI split, rank 0 of ', par_size(), ' runs the calculation'
      if (par_root()) call run_lmto(inp%li, ok)
    else
      call run_asr(inp, ok, res_out)
    end if
  end subroutine run_input

  !> the species of the class SCF input inp%ci (valence, core shells, atomic start) from the [[species]] of the input file
  subroutine class_species(inp)
    type(run_input_t), intent(inout) :: inp
    integer :: i, nsp
    nsp = size(inp%species)
    if (allocated(inp%ci%spec)) deallocate (inp%ci%spec)
    allocate (inp%ci%spec(nsp))
    do i = 1, nsp
      inp%ci%spec(i)%z = inp%species(i)%z; inp%ci%spec(i)%nval = inp%species(i)%nval; inp%ci%spec(i)%spin_sign = inp%species(i)%spin_sign
      inp%ci%spec(i)%hub_u = inp%species(i)%hub_ueff
      inp%ci%spec(i)%nvl = inp%species(i)%konfig(0:2)
      inp%ci%spec(i)%core = core_shells_for(inp%species(i)%konfig)
      inp%ci%spec(i)%atom_shells = atom_shells(inp%species(i))
    end do
  end subroutine class_species

  !> Start of a disordered run from its end members ([scf] start = "endpoints").  For every species s of every disordered
  !> sublattice kappa one ordered SCF runs on the same structure, lattice constant and spheres: kappa holds s alone, every other
  !> disordered sublattice holds its majority species, ordered sublattices are unchanged.  Short-range order, pair interactions,
  !> spectral function and DOS are off; tolerance max(tolerance, 1e-4).  The start potential of component (kappa, s) is the
  !> converged potential of kappa in its end-member run, with its E_nu and +U shift.  A component of an ordered sublattice gets
  !> the mean over the end-member runs, weighted by the concentration of the species each run puts in place.  The joined
  !> file (start_endpoints.pot, next to the input) becomes start_potential; the end-member potentials stay as
  !> start_<sublattice>_<species>.pot.  Free atoms remain the start of each end-member run.
  subroutine endpoint_start(inp)
    type(run_input_t), intent(inout) :: inp
    type(class_scf_input_t) :: ep
    type(class_scf_result_t) :: er
    integer :: nsub, kap, k, kk, j, nrun, irun, nsp, ib(1)
    integer, allocatable :: rsub(:), rk(:)
    character(len=256), allocatable :: rfile(:)
    real(dp), allocatable :: rw(:), ef(:)
    character(len=:), allocatable :: jfile
    nsub = size(inp%ci%nsc); nsp = inp%ci%nspin
    nrun = sum(inp%ci%nsc, mask=inp%ci%nsc > 1)
    allocate (rsub(nrun), rk(nrun), rfile(nrun), rw(nrun), ef(nrun))
    irun = 0
    do kap = 1, nsub
      if (inp%ci%nsc(kap) < 2) cycle
      do k = 1, inp%ci%nsc(kap)
        irun = irun + 1; rsub(irun) = kap; rk(irun) = k; rw(irun) = inp%ci%conc(k, kap)
        rfile(irun) = inp%workdir//'start_'//trim(inp%subname(kap))//'_'// &
                      trim(inp%species(inp%ci%spc(k, kap))%symbol)//'.pot'
      end do
    end do
    if (par_root()) print '(a,i0,a)', '  start from the end members: ', nrun, ' ordered SCF runs (one per species of each '// &
      'disordered sublattice)'
    do irun = 1, nrun
      ep = inp%ci
      do kk = 1, nsub
        if (inp%ci%nsc(kk) < 2) cycle
        if (kk == rsub(irun)) then
          j = rk(irun)
        else
          j = maxloc(inp%ci%conc(1:inp%ci%nsc(kk), kk), 1)
        end if
        ep%nsc(kk) = 1; ep%spc(:, kk) = 0; ep%spc(1, kk) = inp%ci%spc(j, kk); ep%conc(:, kk) = 0.0_dp; ep%conc(1, kk) = 1.0_dp
      end do
      ep%sro = .false.; if (allocated(ep%sro_cond)) deallocate (ep%sro_cond)
      ep%epi_shells = 0; ep%spectral%on = .false.; ep%ndos = 0; ep%ef_scan = 0; ep%energy_depth_check = .false.
      ep%pot_in = ''; ep%pot_out = rfile(irun); ep%tol = max(inp%ci%tol, 1.0e-4_dp); ep%maxit = max(inp%ci%maxit, 80)
      call class_scf(ep, er, verbose=.false.)
      ef(irun) = er%ef
      if (par_root()) print '(a,a8,a,a4,a,l1,a,i0,a,f10.6,a,es9.2)', '    end member ', inp%subname(rsub(irun)), ' = ', &
        inp%species(inp%ci%spc(rk(irun), rsub(irun)))%symbol, '  converged=', er%converged, '  iterations=', er%iter, &
        '  E_F=', er%ef, '  dV=', er%dv
      if (par_root() .and. nsp == 2) print '(a,*(f9.4))', '      moment per component (muB): ', er%comp(:)%moment
      if (par_root() .and. .not. er%converged) print '(a)', '    WARNING: end member not converged; its last potential is used'
    end do
    jfile = inp%workdir//'start_endpoints.pot'
    if (par_root()) then
      call join_endpoint_potentials(inp%ci%nsc, nsp, rsub, rk, rw, ef, rfile, jfile)
      print '(3a)', '  joined start potential: ', jfile, '  (alloy SCF starts here)'
    end if
    ib = 0; call par_sum_i(ib, 1)                 ! all ranks wait for the joined file
    inp%ci%pot_in = jfile
  end subroutine endpoint_start

  !> Join end-member restart files into one start potential of the disordered input (endpoint_start).  nsc: species per sublattice
  !> of the alloy; run irun put species rk(irun) alone on sublattice rsub(irun) (concentration rw(irun), Fermi level ef(irun)) and
  !> wrote rfile(irun), whose component kappa is sublattice kappa.  Component (kappa, k) of a disordered sublattice takes the run
  !> (kappa, k); a component of an ordered sublattice takes the rw-weighted mean over all runs (potential, E_nu, +U shift).
  !> E_F in the header: the rw-weighted mean.
  subroutine join_endpoint_potentials(nsc, nsp, rsub, rk, rw, ef, rfile, jfile)
    integer, intent(in) :: nsc(:), nsp, rsub(:), rk(:)
    real(dp), intent(in) :: rw(:), ef(:)
    character(len=*), intent(in) :: rfile(:), jfile
    type(pot_file_t), allocatable :: pf(:)
    integer :: nsub, ncomp, nrun, kap, k, j, p, u, sg, i, irun
    integer, allocatable :: off(:)
    real(dp) :: wsum, efs
    nsub = size(nsc); ncomp = sum(nsc); nrun = size(rsub)
    allocate (pf(nrun), off(nsub))
    off(1) = 0
    do kap = 2, nsub; off(kap) = off(kap - 1) + nsc(kap - 1); end do
    do irun = 1, nrun; call read_pot_file(rfile(irun), pf(irun)); end do
    wsum = sum(rw); efs = sum(rw * ef) / wsum
    open (newunit=u, file=jfile, status='replace', action='write')
    write (u, '(a,es25.16)') '# asr sublattice component potentials (Ry): nspin ncomp; per component: z n r(n); E_nu(0:2) per spin; &
                           &v(r_k, spin);  E_F= ', efs
    write (u, '(2i5)') nsp, ncomp
    do kap = 1, nsub
      do k = 1, nsc(kap)
        p = off(kap) + k
        if (nsc(kap) > 1) then           ! the end-member run of (kappa, k): kappa is its component kappa
          irun = findloc(rsub == kap .and. rk == k, .true., 1)
          write (u, '(f8.2,i8,es25.16)') pf(irun)%z(kap), pf(irun)%n(kap), pf(irun)%r(kap)
          do sg = 1, nsp; write (u, '(3es25.16)') pf(irun)%enu(:, sg, kap); end do
          do i = 1, pf(irun)%n(kap); write (u, '(2es25.16)') pf(irun)%v(i, 1:nsp, kap); end do
        else                                    ! ordered sublattice: weighted mean over the runs
          write (u, '(f8.2,i8,es25.16)') pf(1)%z(kap), pf(1)%n(kap), pf(1)%r(kap)
          do sg = 1, nsp; write (u, '(3es25.16)') [(sum([(rw(irun) * pf(irun)%enu(j, sg, kap), irun=1, nrun)]) / wsum, &
                                                    j=0, 2)]; end do
          do i = 1, pf(1)%n(kap)
            write (u, '(2es25.16)') [(sum([(rw(irun) * pf(irun)%v(i, sg, kap), irun=1, nrun)]) / wsum, sg=1, nsp)]
          end do
        end if
      end do
    end do
    if (any([(pf(irun)%hub, irun=1, nrun)])) then
      write (u, '(a)') '# hubbard: +U shift V_sigma of the d channel (Ry), one line per component, one value per spin'
      do kap = 1, nsub
        do k = 1, nsc(kap)
          if (nsc(kap) > 1) then
            irun = findloc(rsub == kap .and. rk == k, .true., 1)
            write (u, '(2es25.16)') pf(irun)%hubv(1:nsp, kap)
          else
            write (u, '(2es25.16)') [(sum([(rw(irun) * pf(irun)%hubv(sg, kap), irun=1, nrun)]) / wsum, sg=1, nsp)]
          end if
        end do
      end do
    end if
    close (u)
  end subroutine join_endpoint_potentials

  !> One restart file of asr_class_scf (write_potentials): every component's mesh size, radius, E_nu and potential, and the
  !> optional +U block.  The SRO block is not needed (end members have no SRO).
  subroutine read_pot_file(fn, pf)
    character(len=*), intent(in) :: fn
    type(pot_file_t), intent(out) :: pf
    integer :: u, ios, nc, ns, p, i, sg, nmax
    character(len=512) :: line
    real(dp) :: zz, rr, vv(2)
    integer :: nn
    integer, allocatable :: nlist(:)
    real(dp), allocatable :: tmpv(:, :, :)
    open (newunit=u, file=fn, status='old', action='read', iostat=ios)
    if (ios /= 0) error stop 'endpoint_start: cannot open an end-member potential'
    read (u, '(a)') line
    read (u, *) ns, nc
    allocate (pf%z(nc), pf%n(nc), pf%r(nc), pf%enu(0:2, ns, nc), pf%hubv(ns, nc), nlist(nc))
    pf%hubv = 0.0_dp; pf%hub = .false.
    allocate (tmpv(4000, ns, nc)); nmax = 0
    do p = 1, nc
      read (u, *) zz, nn, rr
      if (nn > size(tmpv, 1)) error stop 'endpoint_start: radial mesh too long'
      pf%z(p) = zz; pf%n(p) = nn; pf%r(p) = rr; nmax = max(nmax, nn)
      do sg = 1, ns; read (u, *) pf%enu(:, sg, p); end do
      do i = 1, nn
        read (u, *) vv(1:ns); tmpv(i, 1:ns, p) = vv(1:ns)
      end do
    end do
    allocate (pf%v(nmax, ns, nc)); pf%v = tmpv(1:nmax, :, :)
    do
      read (u, '(a)', iostat=ios) line
      if (ios /= 0) exit
      if (index(line, '# hubbard:') == 1) then
        do p = 1, nc
          read (u, *, iostat=ios) vv(1:ns)
          if (ios /= 0) exit
          pf%hubv(:, p) = vv(1:ns)
        end do
        pf%hub = (ios == 0)
        exit
      end if
    end do
    close (u)
  end subroutine read_pot_file

  subroutine run_asr(inp, ok, res_out)
    type(run_input_t), intent(inout) :: inp
    logical, intent(out) :: ok
    type(class_scf_result_t), intent(out), optional :: res_out
    type(class_scf_result_t) :: res
    type(rep_run_t) :: rep
    character(len=10) :: start_d, start_t
    integer :: ie, l, p, sg, u, nsp, ncomp, nthr
    character(len=:), allocatable :: dfile
    character(len=16), allocatable :: labels(:)
    real(dp), allocatable :: tsp(:)
    real(dp) :: t0, t_scf, avw, tot, qcell, mcell, fsp

    ok = .false.
    call date_and_time(start_d, start_t)
    t0 = rep_wall()
    nsp = size(inp%species)
    call class_species(inp)
    nthr = 1
    !$ nthr = omp_get_max_threads()
    ! provenance first: the run log and a RUNNING report identify the run (build, host, threads, input) before any long step
    if (par_root()) then
      call rep_provenance(inp, rep, nthr, start_d, start_t)
      call rep_banner(output_unit, rep)
      rep%max_iter = inp%ci%maxit; rep%tol = inp%ci%tol; rep%running = .true.
      call rep_write_running(rep, inp%workdir//inp%out_file)
      call rep_write_json_running(rep, inp%workdir//rep%json_file)
      flush (output_unit)
    end if
    print '(a,a)', 'asr (augmented-space recursion)  ', inp%name
    if (inp%ci%dec%nsite > 0) then
      print '(a,a,a,f9.5,a,i0,a,i0,a,i0)', '  graph lattice ', trim(inp%ci%lattice), '  a(Bohr)=', inp%ci%alat, &
        '  period=', inp%ci%dec%period, '  sites per decoration cell=', inp%ci%st%nb, '  spin=', inp%ci%nspin
    else
      print '(a,a,a,f9.5,a,i0,a,i0)', '  structure ', trim(inp%ci%lattice), '  a(Bohr)=', inp%ci%alat, &
        '  sites per cell=', inp%ci%st%nb, '  spin=', inp%ci%nspin
    end if
    do p = 1, inp%ci%st%nlabel
      print '(a,a8,a,f7.4,a,*(a))', '  sublattice ', inp%subname(p), '  site fraction=', &
        real(count(inp%ci%st%label == p), dp) / real(inp%ci%st%nb, dp), '  species: ', &
        (trim(inp%species(inp%ci%spc(ie, p))%symbol)//' ', ie=1, inp%ci%nsc(p))
    end do
    if (allocated(inp%ci%srad)) print '(a,*(a,f8.5))', '  sphere radius S(Bohr) per sublattice (space filling):', &
      (' '//trim(inp%subname(p))//' ', inp%ci%srad(p), p=1, inp%ci%st%nlabel)
    inp%ci%ndos = inp%npoints; inp%ci%dos_emin = inp%emin; inp%ci%dos_emax = inp%emax; inp%ci%dos_eta = inp%eta
    t_scf = rep_wall()
    if (.not. allocated(inp%start)) inp%start = merge('file ', 'atoms', len_trim(inp%ci%pot_in) > 0)
    inp%start = trim(inp%start)
    if (inp%start == 'endpoints') then
      if (any(inp%ci%nsc > 1)) then
        call endpoint_start(inp)
      else
        inp%start = 'atoms'
      end if
    end if
    call class_scf(inp%ci, res, verbose=.true., iter_hook=iter_report)
    t_scf = rep_wall() - t_scf
    if (present(res_out)) res_out = res
    ncomp = res%ncomp
    allocate (labels(ncomp), tsp(res%nspin))
    avw = ws_radius(inp%ci%st) * inp%ci%alat
    qcell = 0.0_dp; mcell = 0.0_dp
    do p = 1, ncomp
      labels(p) = trim(inp%species(res%comp_spec(p))%symbol)//'@'//trim(inp%subname(res%comp_cls(p)))
      qcell = qcell + res%comp_w(p) * res%comp(p)%qnet * inp%ci%st%nb
      mcell = mcell + res%comp_w(p) * res%comp(p)%moment * inp%ci%st%nb
    end do
    print '(a,l1,a,i0,a,f10.6,a)', '  SCF converged=', res%converged, '  iterations=', res%iter, '  E_F=', res%ef, ' Ry'
    print '(a,f18.8,a)', '  total energy =', res%etot, ' Ry per site'
    if (.not. res%converged) print '(a)', '  WARNING: SCF did not converge'
    do p = 1, ncomp
      print '(a,a16,a,f7.4,a,f9.5,a,f9.5)', '  component ', labels(p), '  x=', res%comp_x(p), '  qnet=', res%comp(p)%qnet, '  moment=', res%comp(p)%moment
    end do
    if (inp%ci%dec%nsite > 0) then
      print '(a,i0,a,f9.5,a,es10.2)', '  per decoration cell (', inp%ci%st%nb, ' sites): moment=', mcell, '  net charge=', qcell
    else
      print '(a,i0,a,f9.5,a,es10.2)', '  per cell (', inp%ci%st%nb, ' sites): moment=', mcell, '  net charge=', qcell
    end if

    ! every rank holds the full result (asr_class_scf); rank 0 alone writes the files
    if (.not. par_root()) then
      ok = res%converged; return
    end if

    call rep_from_class_scf(inp, res, rep, t0, nthr, start_d, start_t)

    dfile = inp%workdir//inp%dos_file
    open (newunit=u, file=dfile, status='replace', action='write')
    call rep_write_dos_header(u, rep, inp%npoints, inp%emin, inp%emax)
    fsp = 2.0_dp / real(res%nspin, dp)                 ! res%edos is per spin channel; spin = 1 holds both spins in one
    do ie = 1, inp%npoints
      tsp = 0.0_dp
      do sg = 1, res%nspin
        tsp(sg) = fsp * sum([(res%comp_w(p) * sum(res%edos(ie, :, p, sg)), p=1, ncomp)])
      end do
      tot = sum(tsp)
      if (res%nspin == 2) then
        write (u, '(f12.6,*(es14.6))') res%edos_e(ie), tot, ((fsp * sum(res%edos(ie, l, p, :)), l=0, 2), p=1, ncomp), tsp, &
          (((res%edos(ie, l, p, sg), l=0, 2), sg=1, 2), p=1, ncomp)
      else
        write (u, '(f12.6,*(es14.6))') res%edos_e(ie), tot, ((fsp * sum(res%edos(ie, l, p, :)), l=0, 2), p=1, ncomp)
      end if
    end do
    close (u)
    print '(a,a)', '  wrote ', dfile
    if (allocated(res%epi)) then
      if (size(res%epi) > 0) then
        call write_epi(inp, res, inp%workdir//inp%epi_file)
        print '(a,a)', '  wrote ', inp%workdir//inp%epi_file
      end if
    end if
    if (allocated(res%spec_a)) call write_spectral()

    call rep_write_report(rep, inp%workdir//inp%out_file)
    print '(a,a)', '  wrote ', inp%workdir//inp%out_file

    call rep_write_json(rep, inp%workdir//rep%json_file)
    print '(a,a)', '  wrote ', inp%workdir//rep%json_file

    ok = res%converged
  contains
    !> class_scf iter_hook: rank 0 rewrites asr.out and asr.json with the SCF history so far (status RUNNING)
    subroutine iter_report(r)
      use asr_runstats, only: memory_gb
      type(class_scf_result_t), intent(in) :: r
      integer :: q
      if (.not. par_root()) return
      rep%iter = r%iter; rep%converged = .false.; rep%nspin = r%nspin
      rep%hist_etot = r%hist_etot; rep%hist_dv = r%hist_dv; rep%hist_denu = r%hist_denu; rep%hist_ef = r%hist_ef
      rep%hist_drift = r%hist_drift
      rep%hist_npass = r%hist_npass; rep%hist_wall = r%hist_wall; rep%hist_moment = r%hist_moment; rep%hist_qnet = r%hist_qnet
      if (rep%ncomp /= r%ncomp) then
        rep%ncomp = r%ncomp
        if (allocated(rep%comp)) deallocate (rep%comp)
        allocate (rep%comp(r%ncomp))
        do q = 1, r%ncomp
          rep%comp(q)%label = trim(inp%species(r%comp_spec(q))%symbol)//'@'//trim(inp%subname(r%comp_cls(q)))
          rep%comp(q)%weight_per_site = r%comp_w(q)
        end do
      end if
      rep%wall_total = rep_wall() - t0
      call memory_gb(rep%mem_rss_gb, rep%mem_peak_gb)
      call rep_write_running(rep, inp%workdir//inp%out_file)
      call rep_write_json_running(rep, inp%workdir//rep%json_file)
    end subroutine iter_report

    real(dp) function avg_ws(kind)
      use asr_strconst, only: avg_ws_radius, standard_alpha
      character(len=*), intent(in) :: kind
      avg_ws = avg_ws_radius(kind)
    end function avg_ws

    !> [spectral] file: one block per k point (blank line between blocks), columns path distance, k (2 pi / a), E (Ry), A summed
    !> over spin, A_s A_p A_d, per spin channel (spin 2), per origin sublattice (states/Ry per graph site)
    subroutine write_spectral()
      character(len=:), allocatable :: sfile
      integer :: us, ik, je, kp, nkp, gs, ns, nl, i0, ie
      real(dp) :: fs_
      character(len=13), allocatable :: lab(:)
      integer, allocatable :: wid(:)
      sfile = inp%workdir//inp%spec_file
      fs_ = 2.0_dp / real(res%nspin, dp)
      nkp = size(res%spec_dist)
      open (newunit=us, file=sfile, status='replace', action='write')
      call spectral_header(us, 'Bloch spectral function A(k, E)', .false.)
      write (us, '(a)') '# blocks     : one block of energies per k point, blocks separated by one blank line (gnuplot index)'
      write (us, '(a)') '# columns    : A summed over spins and over s p d unless the label says;  A <sublattice>: part of each'
      write (us, '(a)') '#              origin sublattice (the parts add up to A)'
      ns = size(res%spec_ac, 3)
      nl = 9 + ns + merge(2, 0, res%nspin == 2)
      allocate (lab(nl), wid(nl))
      lab(1:9) = [character(len=13) :: 'dist', 'kx', 'ky', 'kz', 'E [Ry]', 'A', 'A s', 'A p', 'A d']
      wid(1:9) = [10, 9, 9, 9, 11, 13, 13, 13, 13]
      i0 = 9
      if (res%nspin == 2) then
        lab(10:11) = [character(len=13) :: 'A up', 'A down']; wid(10:11) = 13; i0 = 11
      end if
      do kp = 1, ns
        lab(i0 + kp) = 'A ' // trim(inp%subname(kp)); wid(i0 + kp) = 13
      end do
      call rep_label_rows(us, lab, wid)
      do ik = 1, nkp
        do je = 1, size(res%spec_e)
          if (res%nspin == 2) then
            write (us, '(f10.5,3f9.5,f11.6,*(es13.5))') res%spec_dist(ik), res%spec_k(:, ik), res%spec_e(je), &
              fs_ * sum(res%spec_a(je, ik, :, :)), (fs_ * sum(res%spec_a(je, ik, kp, :)), kp=0, 2), &
              (sum(res%spec_a(je, ik, :, gs)), gs=1, 2), (fs_ * sum(res%spec_ac(je, ik, kp, :)), kp=1, size(res%spec_ac, 3))
          else
            write (us, '(f10.5,3f9.5,f11.6,*(es13.5))') res%spec_dist(ik), res%spec_k(:, ik), res%spec_e(je), &
              fs_ * sum(res%spec_a(je, ik, :, :)), (fs_ * sum(res%spec_a(je, ik, kp, :)), kp=0, 2), &
              (fs_ * sum(res%spec_ac(je, ik, kp, :)), kp=1, size(res%spec_ac, 3))
          end if
        end do
        write (us, '(a)') ''
      end do
      close (us)
      print '(a,a)', '  wrote ', sfile
      if (allocated(res%spec_bands)) then              ! ordered, one species per sublattice: the exact bands of H^(2)(k)
        open (newunit=us, file=sfile//'.bands', status='replace', action='write')
        if (trim(inp%ci%route) == 'ed3') then
          call spectral_header(us, 'eigenvalues of H z = E O z (generalised ASA problem), from the structure constant blocks and &
                               &parameters of the recursion', .true.)
        else
          call spectral_header(us, 'eigenvalues of H^(2)(k), from the structure constant blocks and parameters of the recursion', .true.)
        end if
        write (us, '(a,i0,a)') '# columns    : ', size(res%spec_bands, 1), ' eigenvalues per spin channel, ascending (Ry)'
        nl = 4 + size(res%spec_bands, 1) * size(res%spec_bands, 3)
        deallocate (lab, wid); allocate (lab(nl), wid(nl))
        lab(1:4) = [character(len=13) :: 'dist', 'kx', 'ky', 'kz']; wid(1:4) = [10, 9, 9, 9]
        do gs = 1, size(res%spec_bands, 3)
          do ie = 1, size(res%spec_bands, 1)
            lab(4 + (gs - 1) * size(res%spec_bands, 1) + ie) = 'e' // trim(adjustl(itoa_(ie)))
            if (size(res%spec_bands, 3) == 2) then
              lab(4 + (gs - 1) * size(res%spec_bands, 1) + ie) = &
                trim(lab(4 + (gs - 1) * size(res%spec_bands, 1) + ie)) // merge(' up  ', ' down', gs == 1)
            end if
            wid(4 + (gs - 1) * size(res%spec_bands, 1) + ie) = 11
          end do
        end do
        call rep_label_rows(us, lab, wid)
        do ik = 1, nkp
          write (us, '(f10.5,3f9.5,*(f11.6))') res%spec_dist(ik), res%spec_k(:, ik), res%spec_bands(:, ik, :)
        end do
        close (us)
        print '(a,a)', '  wrote ', sfile//'.bands'
      end if
    end subroutine write_spectral

    !> common header of the spectral files: run, route, E_F, path corners, units
    subroutine spectral_header(us, what, bands)
      integer, intent(in) :: us
      character(len=*), intent(in) :: what
      logical, intent(in) :: bands                    !! the .bands file: no energy mesh, no A
      integer :: ic
      write (us, '(a)') '# ASR ' // what
      write (us, '(a)') '# run        : ' // trim(rep%title) // '   (' // trim(rep%infile) // ', git ' // trim(rep%git_rev) // ')'
      write (us, '(a,i0,a,f8.5,a,i0,a,f6.3,a)') '# route      : recursion ' // trim(inp%ci%route) // ', levels ', inp%ci%nlevels, &
        ';  eta ', inp%ci%spectral%eta, &
        ' Ry;  chain steps ', res%spec_nsteps, ';  rmax ', inp%ci%spectral%rmax, ' alat;  window ' // trim(inp%ci%spectral%window)
      write (us, '(a,f12.8,a)') '# E_F        : ', res%ef, ' Ry'
      if (bands) then
        write (us, '(a,i0,a)') '# mesh       : ', size(res%spec_dist), ' k points'
        write (us, '(a)') '# units      : k Cartesian in 2 pi / a; dist along the path in 2 pi / a; eigenvalues in Ry'
      else
        write (us, '(a,i0,a,i0,a)') '# mesh       : ', size(res%spec_dist), ' k points x ', size(res%spec_e), ' energies'
        write (us, '(a)') '# units      : k Cartesian in 2 pi / a; dist along the path in 2 pi / a; E in Ry; A in states/Ry per graph site'
      end if
      write (us, '(a)') '# corners    :  label   block   dist        kx       ky       kz'
      do ic = 1, size(res%spec_icorner)
        write (us, '(a,a8,i6,f10.5,3f9.5)') '#              ', inp%ci%spectral%labels(ic), res%spec_icorner(ic), &
          res%spec_dist(res%spec_icorner(ic)), inp%ci%spectral%kpts(:, ic)
      end do
    end subroutine spectral_header

    function itoa_(i) result(t)
      integer, intent(in) :: i
      character(len=12) :: t
      write (t, '(i0)') i
    end function itoa_
  end subroutine run_asr

  !> The pair tables as a TOML file: one [[pair]] per pair type, energies in Ry.
  subroutine write_epi(inp, res, fname)
    type(run_input_t), intent(in) :: inp
    type(class_scf_result_t), intent(in) :: res
    character(len=*), intent(in) :: fname
    integer :: u, i, c, s, n1, n2, kap, k, ns
    open (newunit=u, file=fname, status='replace', action='write')
    write (u, '(a)') '# effective pair interactions from asr (asr_epi), Ry.  u_band + u_es = U(c, s): species c of the first sublattice on'
    write (u, '(a)') '# the origin, s of the second on the partner; mixed second difference against the first species of each sublattice.'
    write (u, '(a)') '# Pair model: E = sum over pairs (i < j) of U(s_i, s_j).  vector in units of alat / 2, distance and alat in Bohr.'
    write (u, '(a)') '# vectors: partner - origin for every site of the pair type.  sites: the sites of the sublattice in the decoration'
    write (u, '(a)') '# cell (edge 2 period, units of alat / 2).'
    write (u, '(a,a,a)') 'name = "', inp%name, '"'
    write (u, '(a,a,a)') 'lattice = "', trim(inp%ci%lattice), '"'
    write (u, '(a,es22.14)') 'alat = ', inp%ci%alat
    if (inp%ci%dec%nsite > 0) then
      write (u, '(a,i0)') 'period = ', inp%ci%dec%period
    else
      write (u, '(a)', advance='no') 'vectors_alat = ['
      do k = 1, 3
        write (u, '(a,es22.14,a,es22.14,a,es22.14,a,a)', advance='no') '[', inp%ci%st%avec(1, k), ', ', &
          inp%ci%st%avec(2, k), ', ', inp%ci%st%avec(3, k), ']', trim(merge(', ', '  ', k < 3))
      end do
      write (u, '(a)') ']'
    end if
    write (u, '(a,es22.14)') 'fermi_energy = ', res%ef
    write (u, '(a,a)') 'converged = ', trim(merge('true ', 'false', res%converged))
    write (u, '(a,i0)') 'lambda_points = ', inp%ci%epi_nlam
    write (u, '(a,a)') 'symmetric = ', trim(merge('true ', 'false', inp%ci%epi_sym))
    write (u, '(a,a)') 'medium = ', trim(merge('"correlated"', '"random"    ', inp%ci%epi_corr))
    write (u, '(a,es22.14)') 'fermi_kt = ', inp%ci%fermi_kt
    write (u, '(a,es22.14)') 'thermal_dos = ', res%dos_thermal
    do kap = 1, inp%ci%st%nlabel
      write (u, '(/,a)') '[[sublattice]]'
      write (u, '(a,a,a)') 'name = "', trim(inp%subname(kap)), '"'
      write (u, '(a,es22.14)') 'site_fraction = ', real(count(inp%ci%st%label == kap), dp) / real(inp%ci%st%nb, dp)
      write (u, '(a,*(a))') 'species = [', ('"'//trim(inp%species(inp%ci%spc(c, kap))%symbol)//'"'//merge(', ', '  ', c < inp%ci%nsc(kap)), c=1, inp%ci%nsc(kap)), ']'
      write (u, '(a,*(es22.14,a))') 'concentrations = [', (inp%ci%conc(c, kap), merge(', ', ' ]', c < inp%ci%nsc(kap)), c=1, inp%ci%nsc(kap))
      ns = count(inp%ci%st%label == kap); k = 0
      if (inp%ci%dec%nsite > 0) then
        write (u, '(a)', advance='no') 'sites = ['
        do i = 1, size(inp%ci%dec%pcls)
          if (inp%ci%dec%pcls(i) /= kap) cycle
          k = k + 1
          write (u, '(a,i0,a,i0,a,i0,a,a)', advance='no') '[', inp%ci%dec%pts(1, i), ', ', inp%ci%dec%pts(2, i), ', ', &
            inp%ci%dec%pts(3, i), ']', trim(merge(', ', '  ', k < ns))
        end do
        write (u, '(a)') ']'
      else
        write (u, '(a)', advance='no') 'sites_alat = ['
        do i = 1, inp%ci%st%nb
          if (inp%ci%st%label(i) /= kap) cycle
          k = k + 1
          write (u, '(a,es22.14,a,es22.14,a,es22.14,a,a)', advance='no') '[', inp%ci%st%tau(1, i), ', ', &
            inp%ci%st%tau(2, i), ', ', inp%ci%st%tau(3, i), ']', trim(merge(', ', '  ', k < ns))
        end do
        write (u, '(a)') ']'
      end if
    end do
    do i = 1, size(res%epi)
      associate (t => res%epi(i))
        n1 = size(t%uband, 1); n2 = size(t%uband, 2)
        write (u, '(/,a)') '[[pair]]'
        write (u, '(a,a,a,a,a)') 'sublattices = ["', trim(inp%subname(t%kap)), '", "', trim(inp%subname(t%kap2)), '"]'
        write (u, '(a,i0)') 'shell = ', t%shell
        if (maxval(abs(2.0_dp * t%rvec - real(t%vec, dp))) < 1.0e-6_dp) then
          write (u, '(a,i0,a,i0,a,i0,a)') 'vector = [', t%vec(1), ', ', t%vec(2), ', ', t%vec(3), ']'
        else
          write (u, '(a,es22.14,a,es22.14,a,es22.14,a)') 'vector_alat = [', t%rvec(1), ', ', t%rvec(2), ', ', t%rvec(3), ']'
        end if
        write (u, '(a,es22.14)') 'distance = ', t%dist
        write (u, '(a,i0)') 'multiplicity = ', t%mult
        write (u, '(a,es22.14)') 'kernel = ', t%wr
        if (maxval(abs(2.0_dp * t%rvec - real(t%vec, dp))) < 1.0e-6_dp) then
          write (u, '(a)', advance='no') 'vectors = ['
          do k = 1, size(t%orbit, 2)
            write (u, '(a,i0,a,i0,a,i0,a,a)', advance='no') '[', t%orbit(1, k), ', ', t%orbit(2, k), ', ', t%orbit(3, k), ']', &
              trim(merge(', ', '  ', k < size(t%orbit, 2)))
          end do
          write (u, '(a)') ']'
        else
          write (u, '(a)', advance='no') 'vectors_alat = ['
          do k = 1, size(t%rorbit, 2)
            write (u, '(a,es22.14,a,es22.14,a,es22.14,a,a)', advance='no') &
              '[', t%rorbit(1, k), ', ', t%rorbit(2, k), ', ', t%rorbit(3, k), ']', &
              trim(merge(', ', '  ', k < size(t%rorbit, 2)))
          end do
          write (u, '(a)') ']'
        end if
        write (u, '(a)') 'u_band = ['
        do c = 1, n1
          write (u, '(a,*(es22.14,a))') '  [', (t%uband(c, s), merge(', ', '],', s < n2), s=1, n2)
        end do
        write (u, '(a)') ']'
        write (u, '(a)') 'u_es = ['
        do c = 1, n1
          write (u, '(a,*(es22.14,a))') '  [', (t%ues(c, s), merge(', ', '],', s < n2), s=1, n2)
        end do
        write (u, '(a)') ']'
        if (allocated(t%dudmu)) then
          write (u, '(a)') 'du_band_dmu = ['
          do c = 1, n1
            write (u, '(a,*(es22.14,a))') '  [', (t%dudmu(c, s), merge(', ', '],', s < n2), s=1, n2)
          end do
          write (u, '(a)') ']'
        end if
      end associate
    end do
    close (u)
  end subroutine write_epi


  !> The provenance part of the report (program, build, host, start, parallel set-up, input, files): known before the SCF, so
  !> the run log and the RUNNING report show it at the start
  subroutine rep_provenance(inp, rep, nthr, start_d, start_t)
    use iso_fortran_env, only: compiler_version, compiler_options
    use asr_build_info, only: git_rev, git_dirty
    use asr_mpi, only: par_size
    type(run_input_t), intent(in) :: inp
    type(rep_run_t), intent(inout) :: rep
    integer, intent(in) :: nthr
    character(len=10), intent(in) :: start_d, start_t
    integer :: dot
    rep%prog_name = 'asr'
    rep%prog_version = '1.0.1'
    rep%git_rev = git_rev
    rep%git_dirty = git_dirty
    rep%compiler_ver = compiler_version()
    rep%compiler_opts = compiler_options()
    rep%host = get_host()
    rep%pid = get_pid()
    rep%start_date = start_d
    rep%start_time = start_t
    rep%mpi_ranks = par_size()
    rep%omp_threads = nthr
    rep%infile = inp%infile
    rep%fingerprint = fnv1a64_file(inp%infile)
    rep%workdir = inp%workdir
    rep%out_file = inp%out_file
    dot = index(inp%out_file, '.', back=.true.)
    if (dot > 0) then
      rep%json_file = inp%out_file(1:dot - 1)//'.json'
    else
      rep%json_file = trim(inp%out_file)//'.json'
    end if
    rep%dos_file = inp%dos_file
    if (len_trim(inp%ci%pot_out) > 0) rep%pot_file = inp%ci%pot_out
    rep%title = inp%name
    if (allocated(inp%resolved)) rep%resolved = inp%resolved
  end subroutine rep_provenance

  !> Fill rep_run_t from recursion class_scf_result_t
  subroutine rep_from_class_scf(inp, res, rep, t0, nthr, start_d, start_t)
    use asr_kinds, only: dp, pi
    use asr_mpi, only: par_size
    use asr_strconst, only: avg_ws_radius, standard_alpha
    use asr_contour, only: fermi_npole, fermi_nodes_count
    use asr_runstats, only: cpu_seconds, memory_gb
    type(run_input_t), intent(in) :: inp
    type(class_scf_result_t), intent(in) :: res
    type(rep_run_t), intent(out) :: rep
    real(dp), intent(in) :: t0
    integer, intent(in) :: nthr
    character(len=10), intent(in) :: start_d, start_t
    real(dp) :: fsp, avw, rss_gb
    integer :: p, sg, l, kap, k, i, j, n1, n2, nmax

    call rep_provenance(inp, rep, nthr, start_d, start_t)
    call date_and_time(rep%finish_date, rep%finish_time)
    rep%wall_total = rep_wall() - t0
    call memory_gb(rss_gb, rep%mem_peak_gb)

    ! Method
    rep%method = 'asr'
    rep%route = trim(inp%ci%route)
    rep%ed_metric = trim(inp%ci%ed_metric)
    rep%xc = trim(inp%ci%xc)
    rep%relativistic = inp%ci%relativistic
    rep%nspin = inp%ci%nspin
    rep%ncomp = res%ncomp
    rep%nlevels = inp%ci%nlevels
    rep%nrec = merge(inp%ci%nrec, inp%ci%nlevels, inp%ci%nrec > 0)
    rep%maxrank = inp%ci%maxrank
    rep%cluster_radius = res%cluster_radius
    if (allocated(res%nodes)) rep%nodes = res%nodes
    allocate (rep%subname(inp%ci%st%nlabel))
    rep%subname = inp%subname
    rep%s_range = inp%ci%rcl
    rep%inv_radius = max(inp%ci%rcl, inp%ci%rinv)            ! rinv = 0: the inversion cluster is the kept range
    rep%alpha = standard_alpha() * inp%ci%alpha_scale
    if (allocated(res%alpha_sub)) rep%alpha_sub = res%alpha_sub
    rep%alpha_scale = inp%ci%alpha_scale
    rep%terminator = inp%ci%ed_tail
    rep%depth_tol = inp%ci%depth_tol; rep%chain_tol = inp%ci%chain_tol
    ! occupation contour as asr_class_scf builds it (contour): Fermi function with poles, or a closed contour without smearing
    rep%contour_main = inp%ci%ncont
    if (inp%ci%fermi_kt > 0.0_dp) then
      rep%contour_poles = fermi_npole(inp%ci%fermi_kt)
      if (inp%ci%fermi_poles > 0) rep%contour_poles = inp%ci%fermi_poles
      rep%contour_nodes = fermi_nodes_count(rep%contour_poles, inp%ci%ncont, 16)
    else
      rep%contour_poles = 0
      rep%contour_nodes = inp%ci%ncont + 8
    end if
    rep%fermi_kt = inp%ci%fermi_kt
    rep%fermi_poles = inp%ci%fermi_poles
    rep%ebot_offset = inp%ci%ebot_offset
    rep%eta = inp%eta
    rep%ed_eta = inp%ci%ed_eta
    rep%sim_beta = inp%ci%sim_beta
    rep%has_screen = .true.
    rep%unscreened = res%screen%unscreened
    if (.not. res%screen%unscreened) then
      rep%screen_a = res%screen%a
      rep%screen_g00 = res%screen%g00
      rep%screen_g1 = res%screen%g1
      rep%screen_w00_g00 = res%screen%w00 / res%screen%g00
      rep%screen_lambda = res%screen%lambda
      rep%screen_beta_max = res%screen%beta_max
    end if

    ! SRO
    rep%sro%has_sro = inp%ci%sro
    if (inp%ci%sro) then
      if (inp%ci%st%nlabel == 1) then
        rep%sro%sub_centre = inp%subname(1)
        rep%sro%sub_neigh = inp%subname(1)
        rep%sro%coord_num = res%screen%z
        nmax = inp%ci%nsc(1)
        rep%sro%nspec = nmax
        allocate (rep%sro%species(nmax), rep%sro%cond_p(nmax, nmax), rep%sro%alpha(nmax, nmax))
        do i = 1, nmax
          rep%sro%species(i) = inp%species(inp%ci%spc(i, 1))%symbol
          do j = 1, nmax
            rep%sro%cond_p(i, j) = inp%ci%sro_cond(i, j, 1, 1)
            rep%sro%alpha(i, j) = 1.0_dp - inp%ci%sro_cond(i, j, 1, 1) / max(1.0e-12_dp, inp%ci%conc(j, 1))
          end do
        end do
      else
        find_pair: do kap = 1, inp%ci%st%nlabel
          do k = 1, inp%ci%st%nlabel
            if (any(abs(inp%ci%sro_cond(1:inp%ci%nsc(kap), 1:inp%ci%nsc(k), kap, k) - &
                        spread(inp%ci%conc(1:inp%ci%nsc(k), k), 1, inp%ci%nsc(kap))) > 1.0e-12_dp)) then
              rep%sro%sub_centre = inp%subname(kap)
              rep%sro%sub_neigh = inp%subname(k)
              rep%sro%coord_num = res%screen%z
              n1 = inp%ci%nsc(kap); n2 = inp%ci%nsc(k)
              rep%sro%nspec = n1
              allocate (rep%sro%species(n1), rep%sro%cond_p(n1, n2), rep%sro%alpha(n1, n2))
              do i = 1, n1
                rep%sro%species(i) = inp%species(inp%ci%spc(i, kap))%symbol
                do j = 1, n2
                  rep%sro%cond_p(i, j) = inp%ci%sro_cond(i, j, kap, k)
                  rep%sro%alpha(i, j) = 1.0_dp - inp%ci%sro_cond(i, j, kap, k) / max(1.0e-12_dp, inp%ci%conc(j, k))
                end do
              end do
              exit find_pair
            end if
          end do
        end do find_pair
      end if
      if (allocated(res%mode_lam)) then
        rep%sro%nmodes = size(res%mode_lam)
        allocate (rep%sro%mode_lam(rep%sro%nmodes), rep%sro%mode_gam(rep%sro%nmodes), &
                  rep%sro%mode_gform(rep%sro%nmodes), rep%sro%mode_f(rep%sro%nmodes), &
                  rep%sro%mode_inf(rep%sro%nmodes))
        rep%sro%mode_lam = res%mode_lam
        rep%sro%mode_gam = res%mode_gam
        rep%sro%mode_gform = res%screen%g00 + res%screen%g1 * res%mode_lam
        do i = 1, rep%sro%nmodes
          rep%sro%mode_inf(i) = (res%mode_gam(i) <= 1.0e-9_dp * res%screen%g00)
          if (.not. rep%sro%mode_inf(i)) then
            rep%sro%mode_f(i) = mode_f(res%screen, res%mode_lam(i), res%mode_gam(i))
          else
            rep%sro%mode_f(i) = 0.0_dp
          end if
        end do
      end if
      rep%sro%uform = res%uform
      if (allocated(res%udrive)) rep%sro%udrive = res%udrive
    end if

    ! Mixing
    rep%mix_type = 'Anderson'
    rep%mix_beta = inp%ci%beta
    if (allocated(inp%start)) rep%start = inp%start
    rep%mix_history = inp%ci%mix_history
    rep%mix_restart = inp%ci%beta_restart
    rep%dvmax = 0.15_dp
    rep%denumax = 0.08_dp
    rep%tol = inp%ci%tol
    rep%mix_metric = inp%ci%mix_metric; rep%step_limit = inp%ci%step_limit; rep%converge_enu = inp%ci%converge_enu

    ! Structure
    rep%lattice = trim(inp%ci%lattice)
    rep%alat = inp%ci%alat
    rep%avec = inp%ci%st%avec
    rep%period = merge(inp%ci%dec%period, 0, inp%ci%dec%nsite > 0)
    rep%nsite = inp%ci%st%nb
    avw = ws_radius(inp%ci%st) * inp%ci%alat
    rep%sws_avg = avw
    rep%cell_vol = cell_volume(inp%ci%st) * inp%ci%alat**3
    rep%nsub = inp%ci%st%nlabel
    allocate (rep%sub(rep%nsub))
    do kap = 1, rep%nsub
      rep%sub(kap)%name = inp%subname(kap)
      rep%sub(kap)%frac = real(count(inp%ci%st%label == kap), dp) / real(inp%ci%st%nb, dp)
      rep%sub(kap)%sws = avw
      if (allocated(inp%ci%srad)) rep%sub(kap)%sws = inp%ci%srad(kap)
      rep%sub(kap)%nspec = inp%ci%nsc(kap)
      allocate (rep%sub(kap)%species(rep%sub(kap)%nspec), rep%sub(kap)%conc(rep%sub(kap)%nspec))
      do i = 1, rep%sub(kap)%nspec
        rep%sub(kap)%species(i) = inp%species(inp%ci%spc(i, kap))%symbol
        rep%sub(kap)%conc(i) = inp%ci%conc(i, kap)
      end do
    end do

    rep%equal_spheres = all(abs(rep%sub(:)%sws - avw) <= 1.0e-12_dp * avw)

    ! Components
    allocate (rep%comp(res%ncomp))
    fsp = 2.0_dp / real(res%nspin, dp)
    do p = 1, res%ncomp
      rep%comp(p)%label = trim(inp%species(res%comp_spec(p))%symbol)//'@'//trim(inp%subname(res%comp_cls(p)))
      rep%comp(p)%species = inp%species(res%comp_spec(p))%symbol
      rep%comp(p)%subname = inp%subname(res%comp_cls(p))
      rep%comp(p)%z = inp%species(res%comp_spec(p))%z
      rep%comp(p)%valence = inp%species(res%comp_spec(p))%nval
      rep%comp(p)%concentration = res%comp_x(p)
      rep%comp(p)%weight_per_site = res%comp_w(p)
      rep%comp(p)%sws = rep%sub(res%comp_cls(p))%sws
      rep%comp(p)%qnet = res%comp(p)%qnet
      rep%comp(p)%moment = res%comp(p)%moment
      rep%comp(p)%enu = res%comp(p)%enu
      do sg = 1, res%nspin
        do l = 0, 2
          rep%comp(p)%c(l, sg) = res%comp(p)%pp(l, sg)%c
          rep%comp(p)%sqrdel(l, sg) = res%comp(p)%pp(l, sg)%sqrdel
          rep%comp(p)%p(l, sg) = res%comp(p)%pp(l, sg)%p
          rep%comp(p)%gamma(l, sg) = res%comp(p)%pp(l, sg)%gamma
        end do
      end do
      rep%comp(p)%q = fsp * res%comp(p)%q
      do sg = 1, res%nspin
        do l = 0, 2
          if (allocated(res%qch)) then
            rep%comp(p)%qch(l, sg) = fsp * res%qch(p, sg, l)
          else
            rep%comp(p)%qch(l, sg) = rep%comp(p)%q(0, l, sg)
          end if
          if (allocated(res%dosef)) then
            rep%comp(p)%dosef(l, sg) = fsp * res%dosef(p, sg, l)
          end if
        end do
      end do
      if (allocated(res%ecomp)) then
        rep%comp(p)%ecomp = res%ecomp(:, p)
      end if
      rep%comp(p)%hub_ueff = inp%species(res%comp_spec(p))%hub_ueff
      rep%comp(p)%hub_v = res%comp(p)%hub_v
      if (rep%comp(p)%hub_ueff > 0.0_dp) rep%hubbard = .true.
    end do

    ! SCF history and observables
    rep%iter = res%iter
    rep%converged = res%converged
    rep%ef = res%ef
    rep%etot = res%etot
    rep%thermal_on = inp%ci%fermi_kt > 0.0_dp; rep%etot_t0 = res%etot_t0; rep%dos_thermal = res%dos_thermal
    rep%dos_thermal_spread = res%dos_thermal_spread; rep%etot_t0_err = res%etot_t0_err; rep%t0_ok = res%t0_ok
    rep%depth_checked = res%depth_checked; rep%etot_depth = res%etot_depth; rep%etot_depth_spread = res%etot_depth_spread
    rep%etot_depth_ok = res%etot_depth_ok
    rep%depth_steps = res%depth_steps; rep%qnet_depth_spread = res%qnet_depth_spread
    rep%moment_depth_spread = res%moment_depth_spread; rep%charge_depth_ok = res%charge_depth_ok
    rep%chain_alpha = res%chain_alpha; rep%nchain_cap = res%nchain_cap; rep%nchain = res%nchain
    rep%atom_nn = res%atom_nn; rep%range_ok = res%range_ok
    rep%eterm = res%eterm
    if (allocated(res%ecomp)) rep%ecomp = res%ecomp
    if (allocated(res%hist_etot)) rep%hist_etot = res%hist_etot
    if (allocated(res%hist_dv)) rep%hist_dv = res%hist_dv
    if (allocated(res%hist_denu)) rep%hist_denu = res%hist_denu
    if (allocated(res%hist_drift)) rep%hist_drift = res%hist_drift
    if (allocated(res%hist_ef)) rep%hist_ef = res%hist_ef
    if (allocated(res%hist_npass)) rep%hist_npass = res%hist_npass
    if (allocated(res%hist_wall)) rep%hist_wall = res%hist_wall
    if (allocated(res%hist_moment)) rep%hist_moment = res%hist_moment
    if (allocated(res%hist_qnet)) rep%hist_qnet = res%hist_qnet
    rep%qcell = res%qcell
    rep%moment_site = res%moment_site
    rep%dosef_site = sum([(res%comp_w(p) * sum(rep%comp(p)%dosef), p=1, res%ncomp)])

    ! Diagnostics
    rep%nclamp = res%nclamp
    rep%nclamp_run = res%nclamp_run
    rep%nfloor = res%nfloor
    rep%nnoncausal = res%nnoncausal
    rep%nnode = res%nnode
    rep%wbelow1 = res%wbelow1
    rep%wbelow = res%wbelow
    rep%below_ok = res%below_ok
    rep%depth_mean = res%depth_mean
    rep%nfall = res%nfall
    rep%mix_nrestart = res%mix_nrestart
    rep%mix_nh = res%mix_nh

    ! Bloch spectral function
    if (allocated(res%spec_a)) then
      rep%spec%on = .true.
      rep%spec%file = inp%spec_file
      rep%spec%has_bands = allocated(res%spec_bands)
      rep%spec%ed3 = trim(inp%ci%route) == 'ed3'
      rep%spec%nk = size(res%spec_dist); rep%spec%ne = size(res%spec_e)
      rep%spec%emin = res%spec_e(1); rep%spec%emax = res%spec_e(size(res%spec_e))
      rep%spec%eta = inp%ci%spectral%eta; rep%spec%rmax = inp%ci%spectral%rmax; rep%spec%window = inp%ci%spectral%window
      rep%spec%nsteps = res%spec_nsteps; rep%spec%nt = res%spec_nt
      rep%spec%maxhop = res%spec_maxhop; rep%spec%hoplim = res%spec_hoplim; rep%spec%nneg = res%spec_nneg
      rep%spec%rdef = res%spec_rdef; rep%spec%spread = res%spec_spread; rep%spec%spread0 = res%spec_spread0
      rep%spec%amin = res%spec_amin
      if (allocated(res%spec_nodes)) rep%spec%nodes = res%spec_nodes
      if (allocated(res%spec_rsh)) rep%spec%rsh = res%spec_rsh
      if (allocated(res%spec_decay)) rep%spec%decay = res%spec_decay
      if (allocated(res%spec_sum)) rep%spec%sumrule = transpose(res%spec_sum)
      rep%spec%clabel = inp%ci%spectral%labels
      rep%spec%cdist = res%spec_dist(res%spec_icorner)
      rep%spec%ck = inp%ci%spectral%kpts
    end if

    ! Effective pair interactions
    if (allocated(res%epi)) then
      rep%epi%on = .true.
      rep%epi%file = ''
      if (size(res%epi) > 0) rep%epi%file = inp%epi_file
      rep%epi%nlam = inp%ci%epi_nlam; rep%epi%eblock = merge(inp%ci%epi_eblock, inp%ci%eblock, inp%ci%epi_eblock >= 0); rep%epi%sym = inp%ci%epi_sym
      rep%epi%wbelow = res%epi_wbelow; rep%epi%below_ok = res%epi_wbelow < wbelow_tol
      rep%epi%corr = inp%ci%epi_corr; rep%epi%corr_lmin = res%epi_corr_lmin; rep%epi%corr_lmax = res%epi_corr_lmax
      rep%epi%dmu = inp%ci%epi_dmu; rep%epi%dos_t = res%dos_thermal
      allocate (rep%epi%pair(size(res%epi)))
      do i = 1, size(res%epi)
        associate (t => res%epi(i), q => rep%epi%pair(i))
          q%sub1 = inp%subname(t%kap); q%sub2 = inp%subname(t%kap2)
          q%shell = t%shell; q%mult = t%mult; q%nop = t%nop; q%nodes = t%nodes; q%vec = t%vec; q%rvec = t%rvec
          q%dist = t%dist; q%wr = t%wr; q%tail = t%tail
          q%uband = t%uband; q%ues = t%ues
          if (allocated(t%dudmu)) q%dudmu = t%dudmu
          allocate (q%spec1(size(t%uband, 1)), q%spec2(size(t%uband, 2)))
          do j = 1, size(q%spec1); q%spec1(j) = inp%species(inp%ci%spc(j, t%kap))%symbol; end do
          do j = 1, size(q%spec2); q%spec2(j) = inp%species(inp%ci%spc(j, t%kap2))%symbol; end do
        end associate
      end do
    end if

    ! Timing: the parts from the SCF; the total is the whole run so far (input, SCF, DOS), as the end-of-run line
    rep%timer = res%timer
    rep%timer%wall_total = rep%wall_total
    rep%timer%cpu_total = cpu_seconds()
    if (allocated(res%chain_rank_wall)) rep%chain_rank_wall = res%chain_rank_wall
    rep%chain_split = res%chain_split
  end subroutine rep_from_class_scf
end module asr_driver
