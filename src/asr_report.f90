!> Human-readable run report (asr.out) and machine-readable summary (asr.json).
!> Output layout as documented in manual/src/output.md:
!>   - Single canonical unit system (Ry, Bohr, e, mu_B, states/Ry), units in every header
!>   - Maximum 90 columns width, guaranteed no number collisions or wrapping
!>   - Fixed greppable section headers ("=== name ===")
!>   - Unified SCF history table, converged energetics decomposition, component tables
!>   - Fermi level card with Sommerfeld gamma_e and Pauli chi_P
!>   - Health checks table with status tags (OK, WARN, FAIL, info)
!>   - Hierarchical timing profile
!>   - Plain JSON summary (<out>.json)
!>   - Standardized self-describing DOS file headers
module asr_report
  use asr_kinds, only: dp, i8, pi, ry_to_ev
  use asr_mixing, only: mix_drift_limit
  use asr_runstats, only: run_timer_t, n_tb, tb_name, tb_setup, tb_params, tb_chains, tb_below, tb_dos, &
                          tb_bands, tb_density, tb_mix, tb_io, n_et, et_name, et_band, et_core, et_dc, &
                          et_hartree, et_xc, et_mad, et_sim, et_hubbard, wall_seconds
  use asr_build_info, only: git_rev, git_dirty
  use, intrinsic :: iso_fortran_env, only: compiler_version, compiler_options
  use, intrinsic :: iso_c_binding, only: c_int, c_char, c_null_char
  implicit none
  private

  public :: rep_run_t, rep_component_t, rep_sublattice_t, rep_sro_t, rep_site_t, rep_spectral_t, rep_label_rows, rep_spectral, &
            rep_epi_t, rep_epi_pair_t, rep_epi
  public :: rep_write_report, rep_write_running, rep_write_json_running, rep_write_json, rep_write_dos_header, rep_wall, fnv1a64_file
  public :: rep_banner, rep_echo_input, rep_input, rep_method, rep_structure, rep_sro, rep_scf_history
  public :: rep_energy, rep_components, rep_fermi, rep_checks, rep_timing, rep_warnings, rep_files, rep_close
  public :: ry_to_ev, bohr_to_ang, gamma_e_const, chi_p_const, get_host, get_pid, collect_warnings, clean_flags, fmt_dt

  character(len=*), parameter :: program_version = 'asr 1.0.1'
  real(dp), parameter :: bohr_to_ang = 0.529177211_dp
  real(dp), parameter :: gamma_e_const = 0.173247_dp      !! mJ/(mol K^2) per (state/Ry, both spins)
  real(dp), parameter :: chi_p_const   = 2.37605e-6_dp    !! emu/mol per (state/Ry, both spins)

  interface
    function c_getpid() bind(c, name='getpid') result(res)
      import :: c_int
      integer(c_int) :: res
    end function c_getpid
    function c_rename(old, new) bind(c, name='rename') result(res)
      import :: c_int, c_char
      character(kind=c_char), intent(in) :: old(*), new(*)
      integer(c_int) :: res
    end function c_rename
  end interface

  type :: rep_component_t
    character(len=16) :: label = ''        !! e.g. 'Cu:A' or 'Ag'
    character(len=8)  :: species = ''      !! e.g. 'Cu'
    character(len=8)  :: subname = ''      !! e.g. 'A'
    real(dp) :: z = 0.0_dp
    integer  :: valence = 0
    real(dp) :: concentration = 1.0_dp
    real(dp) :: weight_per_site = 1.0_dp
    real(dp) :: sws = 0.0_dp               !! sphere radius in Bohr
    real(dp) :: qnet = 0.0_dp              !! electrons in sphere - Z
    real(dp) :: moment = 0.0_dp            !! spin moment in sphere (mu_B)
    real(dp) :: enu(0:2, 2) = 0.0_dp       !! linearisation energies (Ry)
    real(dp) :: c(0:2, 2) = 0.0_dp         !! potential parameters (Ry)
    real(dp) :: sqrdel(0:2, 2) = 0.0_dp
    real(dp) :: p(0:2, 2) = 0.0_dp
    real(dp) :: gamma(0:2, 2) = 0.0_dp
    real(dp) :: q(0:2, 0:2, 2) = 0.0_dp    !! moments q0, q1, q2 (both-spin electrons)
    real(dp) :: qch(0:2, 2) = 0.0_dp       !! channel sphere charge Q_l (both-spin electrons)
    real(dp) :: dosef(0:2, 2) = 0.0_dp     !! DOS at E_F (states/Ry, both spins)
    real(dp) :: ecomp(n_et) = 0.0_dp       !! component energy terms (Ry/atom)
    real(dp) :: hub_ueff = 0.0_dp          !! +U on the d shell: U_eff = U - J (Ry); 0 = no +U
    real(dp) :: hub_v(2) = 0.0_dp          !! +U: shift V_sigma of the d channel per spin (Ry)
  end type rep_component_t

  type :: rep_sublattice_t
    character(len=16) :: name = ''
    real(dp) :: frac = 1.0_dp
    real(dp) :: sws = 0.0_dp               !! ASA sphere radius of its sites (Bohr)
    integer :: nspec = 0
    character(len=8), allocatable :: species(:)
    real(dp), allocatable :: conc(:)
  end type rep_sublattice_t

  type :: rep_site_t
    integer :: ia = 0
    character(len=8) :: species = ''
    integer :: iclass = 0
    real(dp) :: pos(3) = 0.0_dp
    real(dp) :: sws = 0.0_dp
  end type rep_site_t

  type :: rep_sro_t
    logical :: has_sro = .false.
    character(len=16) :: sub_centre = '', sub_neigh = ''
    integer :: coord_num = 0               !! e.g. 8 for bcc, 12 for fcc
    integer :: nspec = 0
    character(len=8), allocatable :: species(:)
    real(dp), allocatable :: cond_p(:, :)  !! P(j|i)
    real(dp), allocatable :: alpha(:, :)   !! alpha_ij = 1 - P(j|i)/c_j
    integer :: nmodes = 0
    real(dp), allocatable :: mode_lam(:)   !! eigenvalue of Ahat
    real(dp), allocatable :: mode_gam(:)   !! Gamma = dq/db
    real(dp), allocatable :: mode_gform(:) !! G00 + G1 lambda
    real(dp), allocatable :: mode_f(:)     !! F (Ry/e)
    logical, allocatable :: mode_inf(:)    !! infinite flag (Gamma = 0)
    logical :: uform = .false.
    real(dp), allocatable :: udrive(:)     !! drive u per component (e)
  end type rep_sro_t

  !> Bloch spectral function A(k, E) (asr_spectral, [spectral]): what the run used and its built-in checks
  type :: rep_spectral_t
    logical :: on = .false.
    character(len=256) :: file = ''
    logical :: has_bands = .false.         !! exact H^(2)(k) bands written beside (ordered, one species)
    logical :: ed3 = .false.               !! route ed3: the bands are those of H z = E O z
    integer :: nk = 0, ne = 0              !! k points on the path, energies per k
    real(dp) :: emin = 0.0_dp, emax = 0.0_dp, eta = 0.0_dp, rmax = 0.0_dp
    character(len=8) :: window = ''        !! Fourier window: 'ball' or 'sharp'
    integer :: nsteps = 0, nt = 0, maxhop = 0, hoplim = 0, nneg = 0
    real(dp) :: rdef = 0.0_dp, spread = 0.0_dp, spread0 = 0.0_dp, amin = 0.0_dp
    integer, allocatable :: nodes(:)       !! D2h-reduced nodes per origin class
    real(dp), allocatable :: rsh(:), decay(:)   !! shell radius (alat), max |Im G| / on-site value
    real(dp), allocatable :: sumrule(:, :)      !! energy integral of A per spin at the first and the last k
    character(len=8), allocatable :: clabel(:)  !! path corners: label, path distance, k (2 pi / a)
    real(dp), allocatable :: cdist(:), ck(:, :)
  end type rep_spectral_t

  !> one pair type of the effective pair interactions (asr_epi, [epi]): U(c, s) of species c on the origin (sublattice sub1)
  !> and s on the partner (sublattice sub2), mixed second difference against the first species of each sublattice
  type :: rep_epi_pair_t
    character(len=8) :: sub1 = '', sub2 = ''
    integer :: shell = 0, mult = 0, nop = 0, nodes = 0, vec(3) = 0   !! vec: partner - origin, units of alat / 2
    real(dp) :: rvec(3) = 0.0_dp                                     !! rvec: partner - origin, units of alat (Cartesian)
    real(dp) :: dist = 0.0_dp, wr = 0.0_dp, tail = 0.0_dp            !! Bohr; W(R) Ry/e^2; X1 mismatch of the two chains
    character(len=8), allocatable :: spec1(:), spec2(:)
    real(dp), allocatable :: uband(:, :), ues(:, :)                  !! Ry
    real(dp), allocatable :: dudmu(:, :)                             !! dU_band/dmu ([epi] mu_derivative)
  end type rep_epi_pair_t

  !> effective pair interactions after the SCF (asr_epi, [epi])
  type :: rep_epi_t
    logical :: on = .false.
    character(len=256) :: file = ''
    integer :: nlam = 0, eblock = 0
    logical :: sym = .false., below_ok = .true.
    real(dp) :: wbelow = 0.0_dp                  !! largest weight of a path site below the contour bottom (e)
    logical :: dmu = .false.                     !! dU_band/dmu computed (mu_derivative)
    real(dp) :: dos_t = 0.0_dp                   !! thermal DOS D_T(E_F) per site (states/Ry), the denominator of the Fermi shift
    logical :: corr = .false.                                         !! medium with short-range order ([epi] medium)
    real(dp) :: corr_lmin = 1.0_dp, corr_lmax = 1.0_dp                !! extreme eigenvalues of its metric
    type(rep_epi_pair_t), allocatable :: pair(:)
  end type rep_epi_t

  type :: rep_run_t
    ! Provenance and execution metadata
    character(len=64) :: prog_name = 'asr'
    character(len=32) :: prog_version = '1.0.1'
    character(len=64) :: git_rev = 'unknown'
    logical :: git_dirty = .false.
    character(len=128) :: compiler_ver = ''
    character(len=4096) :: compiler_opts = ''
    character(len=64) :: host = ''
    integer :: pid = 0
    character(len=10) :: start_date = '', start_time = ''
    character(len=10) :: finish_date = '', finish_time = ''
    real(dp) :: wall_total = 0.0_dp
    real(dp) :: mem_peak_gb = -1.0_dp             !! highest resident memory of rank 0 (GB, VmHWM); -1: not available
    real(dp) :: mem_rss_gb = -1.0_dp              !! resident memory of rank 0 when a RUNNING report was written (GB)
    integer :: max_iter = 0                       !! SCF iteration limit (RUNNING report)
    logical :: running = .false.                  !! RUNNING report: the SCF history is not finished
    integer :: mpi_ranks = 1
    real(dp), allocatable :: chain_rank_wall(:)   !! wall time of each rank's own chains (s); recursion only
    integer :: chain_split(2) = [0, 1]           !! teams x threads per team of the last chain pass
    integer :: omp_threads = 1
    character(len=256) :: infile = ''
    character(len=16) :: fingerprint = '0000000000000000'
    character(len=256) :: workdir = ''
    character(len=256) :: out_file = 'asr.out'
    character(len=256) :: json_file = 'asr.json'
    character(len=256) :: dos_file = ''
    character(len=256) :: pot_file = ''
    character(len=256) :: params_file = ''
    character(len=128) :: title = ''
    character(len=:), allocatable :: resolved    !! every input key with the value used (asr_inputdump), lines split by new_line

    ! Method and model
    character(len=16) :: method = 'asr'       !! 'asr' or 'kspace'
    character(len=16) :: route = 'edc'        !! 'edc', 'ed3', or 'kspace'
    character(len=16) :: ed_metric = 'central' !! metric of the ed3 chains (asr_ed3::ed3_metric)
    character(len=16) :: xc = 'vbh'
    logical :: relativistic = .true.
    integer :: nspin = 1
    integer :: ncomp = 0
    type(rep_component_t), allocatable :: comp(:)

    ! Recursion route specific knobs
    integer :: nlevels = 0
    integer :: nrec = 0
    integer :: maxrank = 0
    real(dp) :: cluster_radius = 0.0_dp      !! radius of the site cluster of the recursion (alat units)
    integer, allocatable :: nodes(:)
    character(len=16), allocatable :: subname(:)
    real(dp) :: s_range = 1.2_dp, inv_radius = 1.2_dp
    real(dp) :: alpha(0:2) = 0.0_dp
    real(dp), allocatable :: alpha_sub(:, :)      !! (0:2, sublattice): screening constants scaled to each sphere
    real(dp) :: alpha_scale = 1.0_dp
    character(len=16) :: terminator = 'hull'
    real(dp) :: depth_tol = 1.0e-5_dp
    real(dp) :: chain_tol = 0.0_dp          !! window stopping rule of the ed3 chains (asr_ed3::ed3_chain_tol); 0: off
    integer :: contour_nodes = 0            !! all nodes of the occupation contour
    integer :: contour_main = 0             !! nodes on the main line
    integer :: contour_poles = 0            !! Matsubara poles (0: closed contour without Fermi smearing)
    real(dp) :: fermi_kt = 0.0_dp
    integer :: fermi_poles = 0
    real(dp) :: ebot_offset = 1.2_dp
    real(dp) :: eta = 0.02_dp               !! [dos] eta: broadening of the DOS curve
    real(dp) :: ed_eta = 0.01_dp            !! Im z of the E_F probe: broadening of N(E_F)
    real(dp) :: sim_beta = 0.7_dp
    logical :: has_screen = .false.
    logical :: unscreened = .false.
    real(dp) :: screen_a = 0.0_dp, screen_g00 = 0.0_dp, screen_g1 = 0.0_dp
    real(dp) :: screen_w00_g00 = 0.0_dp, screen_lambda = 0.0_dp, screen_beta_max = 0.0_dp
    type(rep_sro_t) :: sro

    ! k-space route specific knobs
    integer :: k_nk = 0
    character(len=16) :: k_bz = 'tetra'
    real(dp) :: k_smear = 0.01_dp
    integer :: k_dos_nk = 0
    real(dp) :: k_sigma = 0.7_dp

    ! Mixing and convergence criteria
    character(len=16) :: mix_type = 'Anderson'
    real(dp) :: mix_beta = 0.3_dp
    integer :: mix_history = 6
    real(dp) :: mix_restart = 0.3_dp
    real(dp) :: dvmax = 0.15_dp
    real(dp) :: denumax = 0.08_dp
    real(dp) :: tol = 1.0e-5_dp
    character(len=8) :: mix_metric = 'radial', step_limit = 'point'
    character(len=16) :: start = ''                    !! start potential: atoms, endpoints, file ('' = not reported)
    logical :: converge_enu = .false.

    ! Structure
    character(len=16) :: lattice = ''
    real(dp) :: alat = 0.0_dp             !! in Bohr
    real(dp) :: avec(3, 3) = 0.0_dp
    real(dp) :: cell_vol = 0.0_dp         !! Bohr^3
    integer :: period = 1
    integer :: nsite = 1
    real(dp) :: sws_avg = 0.0_dp          !! average WS radius w (Bohr): cell volume per site
    logical :: is_space_filling = .true.
    logical :: equal_spheres = .true.     !! recursion: every sphere has the radius w; otherwise one radius per sublattice (sub%sws)
    integer :: nsub = 0
    type(rep_sublattice_t), allocatable :: sub(:)
    integer :: nat = 0
    type(rep_site_t), allocatable :: sites(:)

    ! SCF history
    integer :: iter = 0
    logical :: converged = .false.
    real(dp), allocatable :: hist_etot(:)
    real(dp), allocatable :: hist_dv(:)
    real(dp), allocatable :: hist_denu(:)
    real(dp), allocatable :: hist_drift(:)      !! charge or moment change still to come (asr_mixing::mix_to_come)
    real(dp), allocatable :: hist_ef(:)
    integer, allocatable :: hist_npass(:)
    real(dp), allocatable :: hist_wall(:)
    real(dp), allocatable :: hist_moment(:, :)   !! (iter, ncomp)
    real(dp), allocatable :: hist_qnet(:, :)     !! (iter, ncomp)

    ! Energy breakdown (hubbard: some component has +U; then the et_hubbard term is reported)
    logical :: hubbard = .false.
    real(dp) :: etot = 0.0_dp
    !> Fermi contour (recursion, fermi_kt > 0): etot_t0 = etot - (pi^2/6) (kT)^2 D_T(E_F), the energy at T = 0 to O(T^4);
    !> dos_thermal = D_T(E_F) per site (states/Ry).  thermal_on: both were computed.  dos_thermal_spread, etot_t0_err, t0_ok:
    !> the depth check of D_T (asr_contour::thermal_dos_check); t0_ok false: E_0 is unreliable.
    logical :: thermal_on = .false., t0_ok = .true.
    !> recursion: atom_nn = largest distance from an atom site to its nearest atom site (alat); range_ok = s_range reaches it
    real(dp) :: atom_nn = 0.0_dp
    logical :: range_ok = .true.
    real(dp) :: etot_t0 = 0.0_dp, dos_thermal = 0.0_dp, dos_thermal_spread = 0.0_dp, etot_t0_err = 0.0_dp
    !> recursion, energy depth check ([asr] depth_check): E_tot at the input potential of the last iteration with the chains at
    !> full depth and cut by 4 and 8 steps; spread = max - min; ok = spread <= asr_class_scf::energy_depth_tol
    logical :: depth_checked = .false., etot_depth_ok = .true.
    !> chain lengths of these evaluations, largest spread of a net charge (e) and of a moment (muB) over them, and their check
    integer :: depth_steps(3) = 0
    real(dp) :: qnet_depth_spread = 0.0_dp, moment_depth_spread = 0.0_dp
    logical :: charge_depth_ok = .true.
    !> resolution of the chains at the lowest Matsubara node, 2 m ln rho (asr_class_scf; negative: not evaluated), and the chains
    !> that reached recursion_steps without meeting chain_tol, of all chains of the last iteration
    real(dp) :: chain_alpha = -1.0_dp
    integer(i8) :: nchain_cap = 0, nchain = 0
    real(dp) :: etot_depth(3) = 0.0_dp, etot_depth_spread = 0.0_dp
    real(dp) :: eterm(n_et) = 0.0_dp
    real(dp), allocatable :: ecomp(:, :)        !! (n_et, ncomp)

    ! Converged observables
    real(dp) :: ef = 0.0_dp
    real(dp) :: qcell = 0.0_dp
    real(dp) :: moment_site = 0.0_dp
    real(dp) :: dosef_site = 0.0_dp

    ! Diagnostics
    integer :: nclamp = 0, nclamp_run = 0
    integer :: nfloor = 0                  !! E_nu channels held at the floor D_l = l (a fixed point by convention)
    integer :: nnoncausal = 0, nnode = 0
    real(dp) :: wbelow1 = 0.0_dp, wbelow = 0.0_dp, wbelow_lim = 1.0e-3_dp
    logical :: below_ok = .true.
    real(dp) :: depth_mean = 0.0_dp
    integer :: nfall = 0
    integer :: mix_nrestart = 0, mix_nh = 0
    real(dp) :: eband = 0.0_dp, sumev = 0.0_dp   !! k-space band energy check

    ! Bloch spectral function
    type(rep_spectral_t) :: spec

    ! Effective pair interactions
    type(rep_epi_t) :: epi

    ! Timing
    type(run_timer_t) :: timer

    ! Collected warnings
    character(len=128), allocatable :: warnings(:)
  end type rep_run_t

contains

  !> Wall-clock seconds since arbitrary origin (differences only).
  function rep_wall() result(t)
    real(dp) :: t
    t = wall_seconds()
  end function rep_wall

  !> Read host name from /proc/sys/kernel/hostname or environment
  function get_host() result(h)
    character(len=64) :: h
    integer :: u, ios
    h = ''
    open (newunit=u, file='/proc/sys/kernel/hostname', status='old', action='read', iostat=ios)
    if (ios == 0) then
      read (u, '(a)', iostat=ios) h
      close (u)
    end if
    if (len_trim(h) == 0) call get_environment_variable('HOSTNAME', h)
    if (len_trim(h) == 0) h = 'localhost'
    h = trim(adjustl(h))
  end function get_host

  !> Process ID via POSIX C getpid()
  function get_pid() result(p)
    integer :: p
    p = int(c_getpid())
  end function get_pid

  !> 64-bit FNV-1a hash of a file as a 16-character lowercase hex string.
  function fnv1a64_file(path) result(hex)
    character(len=*), intent(in) :: path
    character(len=16) :: hex
    integer(i8), parameter :: fnv_offset = -3750763034362895579_i8  !! z'CBF29CE484222325'
    integer(i8), parameter :: fnv_prime  = 1099511628211_i8          !! z'00000100000001B3'
    integer(i8) :: h
    integer :: u, ios, i
    character(len=1) :: b
    h = fnv_offset
    open (newunit=u, file=path, status='old', access='stream', form='unformatted', action='read', iostat=ios)
    if (ios /= 0) then
      hex = '0000000000000000'
      return
    end if
    do
      read (u, iostat=ios) b
      if (ios /= 0) exit
      h = ieor(h, int(iachar(b), i8))
      h = h * fnv_prime
    end do
    close (u)
    write (hex, '(z16.16)') h
    do i = 1, 16
      if (hex(i:i) >= 'A' .and. hex(i:i) <= 'Z') hex(i:i) = char(iachar(hex(i:i)) + 32)
    end do
  end function fnv1a64_file

  !> Write a line, trimmed.  Lines are laid out to at most 90 columns (test_report checks it); a longer line is written
  !> whole, never cut, because a cut number reads as a different number.
  subroutine wline(u, text)
    integer, intent(in) :: u
    character(len=*), intent(in) :: text
    write (u, '(a)') trim(text)
  end subroutine wline

  !> Write fixed section header with width exactly 90.
  subroutine rep_section(u, name)
    integer, intent(in) :: u
    character(len=*), intent(in) :: name
    character(len=90) :: s
    integer :: n
    s = '=== ' // trim(name) // ' ==='
    n = len_trim(s)
    if (n < 90) s(n+1:90) = repeat('=', 90 - n)
    call wline(u, '')
    call wline(u, s)
  end subroutine rep_section

  !> Wrap tokens to fit within 90 columns with a given indentation.
  subroutine write_wrapped(u, prefix, text, indent)
    integer, intent(in) :: u
    character(len=*), intent(in) :: prefix, text, indent
    character(len=512) :: line, token
    integer :: p, q, n, cut, s, hl
    line = trim(prefix)
    n = len_trim(text)
    if (n == 0) then
      call wline(u, trim(line) // ' (none)')
      return
    end if
    p = 1
    do while (p <= n)
      do while (p <= n .and. text(p:p) == ' '); p = p + 1; end do
      if (p > n) exit
      q = p
      do while (q <= n .and. text(q:q) /= ' '); q = q + 1; end do
      token = text(p:q-1)
      p = q
      ! A token longer than a line (a long path) is split, preferably after a '/', so that no line exceeds 90 columns.
      if (len_trim(token) > 90 - len(indent)) then
        hl = len_trim(line) + 1
        if (90 - hl < 20) then
          call wline(u, line)
          line = indent
          hl = len(indent)
        end if
        do while (len_trim(token) > 90 - hl)
          cut = 90 - hl
          s = index(token(1:cut), '/', back=.true.)
          if (s > cut / 2) cut = s
          call wline(u, line(1:hl) // token(1:cut))
          token = token(cut+1:)
          line = indent
          hl = len(indent)
        end do
        line = line(1:hl) // trim(token)
        cycle
      end if
      if (len_trim(line) > len_trim(prefix) .and. len_trim(line) + 1 + len_trim(token) > 90) then
        call wline(u, line)
        line = indent // trim(token)
      else
        if (len_trim(line) > 0) then
          line = trim(line) // ' ' // trim(token)
        else
          line = trim(token)
        end if
      end if
    end do
    if (len_trim(line) > 0) call wline(u, line)
  end subroutine write_wrapped


  !> Section 4.1: Banner and provenance
  subroutine rep_banner(u, r)
    integer, intent(in) :: u
    type(rep_run_t), intent(in) :: r
    character(len=256) :: line
    character(len=32) :: git_status
    character(len=22), parameter :: ind = '                      '

    if (r%git_dirty) then; git_status = '(working tree dirty)'; else; git_status = '(working tree clean)'; end if
    call wline(u, repeat('=', 90))
    call wline(u, ' ASR  augmented-space recursion for disordered alloys  *  TB-LMTO-ASA')
    call wline(u, repeat('=', 90))
    call write_wrapped(u, ' program            : ', trim(program_version) // '   git ' // trim(r%git_rev) // '   ' // &
                       trim(git_status), ind)
    call write_wrapped(u, ' compiler           : ', trim(r%compiler_ver), ind)
    call write_wrapped(u, ' flags              : ', trim(clean_flags(r%compiler_opts)), ind)
    call write_wrapped(u, ' started            : ', trim(fmt_dt(r%start_date, r%start_time)) // '   host ' // trim(r%host) // &
                       '   pid ' // trim(itoa(r%pid)), ind)
    write (line, '(a,i0,a,i0,a)') ' parallel           : MPI ranks ', r%mpi_ranks, ', OpenMP threads ', r%omp_threads, ' per rank'
    call wline(u, line)
    call write_wrapped(u, ' input              : ', trim(r%infile) // '   fingerprint ' // trim(r%fingerprint), ind)
    call write_wrapped(u, ' working directory  : ', trim(abs_dir(r%workdir)), ind)
    call wline(u, ' units              : energy Ry, length Bohr, charge e, moment mu_B, DOS states/Ry')
    call wline(u, ' conversions        : 1 Ry = 13.605693123 eV = 0.5 Ha;  1 Bohr = 0.529177211 Angstrom')
    call wline(u, repeat('=', 90))
  end subroutine rep_banner

  !> Section 4.2: the resolved input: every key the run used, with its value; '# default' marks keys not in the input file.
  !> Without the resolved text (a driver that does not set it): the input file verbatim.
  subroutine rep_input(u, r)
    integer, intent(in) :: u
    type(rep_run_t), intent(in) :: r
    integer :: p, q, n
    if (.not. allocated(r%resolved)) then
      call rep_echo_input(u, r%infile); return
    end if
    if (len(r%resolved) == 0) then
      call rep_echo_input(u, r%infile); return
    end if
    call rep_section(u, 'input (every key used; # default = not in the input file)')
    n = len(r%resolved); p = 1
    do while (p <= n)
      q = index(r%resolved(p:), new_line('a'))
      if (q == 0) then
        q = n + 1
      else
        q = p + q - 1
      end if
      call wline(u, '   ' // r%resolved(p:q - 1))
      p = q + 1
    end do
  end subroutine rep_input

  !> Section 4.2 (fallback): Echo of verbatim input lines with prefix '   | '
  subroutine rep_echo_input(u, infile)
    integer, intent(in) :: u
    character(len=*), intent(in) :: infile
    character(len=512) :: line
    integer :: v, ios
    call rep_section(u, 'input (verbatim)')
    open (newunit=v, file=infile, status='old', action='read', iostat=ios)
    if (ios /= 0) then
      call wline(u, '   | (input file not readable)')
      return
    end if
    do
      read (v, '(a)', iostat=ios) line
      if (ios /= 0) exit
      call wline(u, '   | '//trim(line))
    end do
    close (v)
  end subroutine rep_echo_input


  !> Section 4.3: Method specifications
  subroutine rep_method(u, r)
    integer, intent(in) :: u
    type(rep_run_t), intent(in) :: r
    character(len=256) :: line
    integer :: i

    call rep_section(u, 'method')
    if (trim(r%method) == 'kspace') then
      call wline(u, ' Hamiltonian        : TB-LMTO-ASA, k-space route (internal check)')
      call wline(u, ' basis              : s p d, scalar relativistic; parameters in the gamma representation')
      write (line, '(a,a,a,a)') ' XC functional      : ', trim(r%xc), ' (libxc), LDA;  spin polarised: ', merge('yes', 'no ', r%nspin == 2)
      call wline(u, line)
      write (line, '(a,f6.3)') ' screening sigma    : ', r%k_sigma
      call wline(u, line)
      write (line, '(a,a,a,i0,a,f7.4,a,i0)') ' BZ integration     : ', trim(r%k_bz), ', nk ', r%k_nk, ', smearing ', r%k_smear, &
        ' Ry, DOS nk ', r%k_dos_nk
      call wline(u, line)
    else
      if (trim(r%route) == 'ed3') then
        if (trim(r%ed_metric) == 'central') then
          call wline(u, ' Hamiltonian        : TB-LMTO-ASA, full generalised ASA problem (route ed3)')
        else
          call wline(u, ' Hamiltonian        : TB-LMTO-ASA, full generalised ASA problem (route ed3, metric '// &
                     trim(r%ed_metric)//')')
        end if
      else
        call wline(u, ' Hamiltonian        : TB-LMTO-ASA, energy-dependent ASR, route edc (H^(2) form)')
      end if
      call wline(u, ' basis              : s p d, scalar relativistic; parameters in the gamma representation')
      write (line, '(a,a,a,a)') ' XC functional      : ', trim(r%xc), ' (libxc), LDA;  spin polarised: ', merge('yes', 'no ', r%nspin == 2)
      call wline(u, line)
      write (line, '(a,i0,a)') ' components         : ', r%ncomp, ' (sublattice, species) pairs, one potential each'
      call wline(u, line)
      write (line, '(a,i0,a,i0,a,i0,a,f0.2)') ' augmented space    : levels ', r%nlevels, ', recursion steps ', r%nrec, &
        ', max rank ', r%maxrank, ', cluster radius ', r%cluster_radius
      call wline(u, line)
      if (allocated(r%nodes) .and. allocated(r%subname)) then
        line = ' nodes / sublattice :'
        do i = 1, size(r%nodes)
          line = trim(line) // ' ' // trim(r%subname(i)) // ' ' // trim(itoa(r%nodes(i)))
          if (i < size(r%nodes)) line = trim(line) // ','
        end do
        call wline(u, line)
      end if
      write (line, '(a,a,a,a,a)') ' S^alpha            : kept range ', trim(ftoa(r%s_range, 3)), ' alat, inversion radius ', &
        trim(ftoa(r%inv_radius, 3)), ' alat'
      call wline(u, line)
      if (allocated(r%alpha_sub) .and. allocated(r%subname)) then
        if (any(r%alpha_sub /= spread(r%alpha_sub(:, 1), 2, size(r%alpha_sub, 2)))) then
          call wline(u, ' screening alpha    : the standard set scaled to each sphere, (S / w)^(2l+1)')
          do i = 1, size(r%alpha_sub, 2)
            write (line, '(a,a,a,f8.5,a,f8.5,a,f8.5)') '   ', lj(r%subname(i), 16), ' s', r%alpha_sub(0, i), '   p', &
              r%alpha_sub(1, i), '   d', r%alpha_sub(2, i)
            call wline(u, line)
          end do
        else
          write (line, '(a,f8.5,a,f8.5,a,f8.5)') ' screening alpha    : s', r%alpha_sub(0, 1), '   p', r%alpha_sub(1, 1), &
            '   d', r%alpha_sub(2, 1)
          call wline(u, line)
        end if
      else
        write (line, '(a,f8.5,a,f8.5,a,f8.5)') ' screening alpha    : s', r%alpha(0), '   p', r%alpha(1), '   d', r%alpha(2)
        call wline(u, line)
      end if
      if (r%chain_tol > 0.0_dp) then
        write (line, '(a,a,a,a,a,i0,a)') ' terminator         : ', trim(r%terminator), ';  window stop, chain_tol ', &
          trim(esf(r%chain_tol, 1)), ' per node (cap ', r%nrec, ' steps)'
      else
        write (line, '(a,a,a,a,a)') ' terminator         : ', trim(r%terminator), ';  depth tolerance ', trim(esf(r%depth_tol, 1)), &
          ' (relative)'
      end if
      call wline(u, line)
      if (r%contour_poles > 0) then
        write (line, '(a,i0,a,i0,a,i0,a,a,a)') ' occupation contour : ', r%contour_nodes, ' nodes: main line ', r%contour_main, &
          ', Matsubara poles ', r%contour_poles, ' (kT ', trim(ftoa(r%fermi_kt * 1000.0_dp, 3)), ' mRy)'
      else
        write (line, '(a,i0,a,i0,a)') ' occupation contour : ', r%contour_nodes, ' nodes: closed contour, main line ', &
          r%contour_main, ' (no Fermi smearing)'
      end if
      call wline(u, line)
      write (line, '(a,a,a,a,a)') '                      bottom ', trim(ftoa(r%ebot_offset, 3)), &
        ' Ry below the lowest E_nu;  E_F probe eta ', trim(ftoa(r%ed_eta, 3)), ' Ry'
      call wline(u, line)
      if (r%period > 0) then
        call wline(u, ' electrostatics     : Madelung of the sublattice averages (Ewald, decoration cell)')
      else
        call wline(u, ' electrostatics     : Madelung of the sublattice averages (Ewald, primitive cell)')
      end if
      if (r%unscreened) then
        call wline(u, '                      screening: none (sim_beta = 0; bare point charges)')
      else
        write (line, '(a,a,a)') '                      + screened charge deviations (SIM, sim_beta ', trim(ftoa(r%sim_beta, 3)), ')'
        call wline(u, line)
        write (line, '(a,a,a,a,a,a,a,a)') ' screening model    : hardness a ', trim(ftoa(r%screen_a, 4)), ' Ry/e   G00 ', &
          trim(ftoa(r%screen_g00, 4)), '   G1 ', trim(ftoa(r%screen_g1, 4)), '   W00/G00 ', trim(ftoa(r%screen_w00_g00, 4))
        call wline(u, line)
      end if
    end if
    select case (trim(r%start))
    case ('endpoints')
      call wline(u, ' start potential    : end members (one ordered SCF per species, disordered sublattices)')
    case ('atoms')
      call wline(u, ' start potential    : superposed free atoms')
    case ('file')
      call wline(u, ' start potential    : start_potential file')
    end select
    write (line, '(a,a,a,i0)') ' mixing             : Anderson, beta ', trim(ftoa(r%mix_beta, 3)), ', history ', r%mix_history
    call wline(u, line)
    write (line, '(a,a,a,a,a)') '                      step limits ', trim(ftoa(r%dvmax, 2)), ' Ry (V), ', trim(ftoa(r%denumax, 2)), &
      ' Ry (E_nu)'
    call wline(u, line)
    if (trim(r%mix_metric) == 'valence') then
      call wline(u, '                      metric: valence charge of each entry (mix_metric = "valence")')
    else
      call wline(u, '                      metric: (r/(1+r))^2 per mesh point, 1 per E_nu')
    end if
    if (trim(r%step_limit) == 'norm') then
      call wline(u, '                      step limit on the RMS step of each sphere and spin, one scale (step_limit = "norm")')
    else
      call wline(u, '                      step limit per mesh point')
    end if
    write (line, '(a,a,a)') ' convergence        : max over r of r/(1+r) |V_out - V_in| < ', trim(esf(r%tol, 1)), ' Ry'
    call wline(u, line)
    if (r%converge_enu) call wline(u, '                      and max |E_nu,out - E_nu,in| below the same tolerance')
    if (r%sro%uform) then
      call wline(u, '                      and a |u_out - u_in| of the SRO drive;  E_nu inside its band window')
    else
      call wline(u, '                      and E_nu inside its band window')
    end if
  end subroutine rep_method


  !> Section 4.4: Structure
  subroutine rep_structure(u, r)
    integer, intent(in) :: u
    type(rep_run_t), intent(in) :: r
    character(len=256) :: line
    character(len=64) :: item
    integer :: k, i
    real(dp) :: vsite, vsph

    call rep_section(u, 'structure')
    if (trim(r%method) == 'kspace' .or. r%period == 0) then
      if (trim(r%lattice) == 'cell') then
        call kv(u, 'lattice', 'explicit cell (primitive vectors below)')
      else
        call kv(u, 'lattice', trim(r%lattice))
      end if
    else
      call kv(u, 'graph lattice', trim(r%lattice))
    end if
    call kv(u, 'lattice constant', trim(ftoa(r%alat, 6)) // ' Bohr  (' // trim(ftoa(r%alat * bohr_to_ang, 6)) // ' Angstrom)')
    if (trim(r%method) == 'kspace') then
      call kv(u, 'primitive vectors', '(alat units)')
      do k = 1, 3
        write (line, '(a,i1,a,3f11.6)') '   a', k, '                : ', r%avec(:, k)
        call wline(u, line)
      end do
      vsite = r%cell_vol / real(max(1, r%nat), dp)
      call kv(u, 'atoms per cell', trim(itoa(r%nat)))
      call kv(u, 'volume per atom', trim(ftoa(vsite, 5)) // ' Bohr^3  (' // trim(ftoa(vsite * bohr_to_ang**3, 5)) // ' Angstrom^3)')
      vsph = 0.0_dp
      if (allocated(r%sites)) vsph = sum([(4.0_dp * pi / 3.0_dp * r%sites(i)%sws**3, i=1, r%nat)])
      call kv(u, 'sphere / cell vol.', trim(ftoa(vsph / max(r%cell_vol, tiny(1.0_dp)), 5)))
    else if (r%period == 0) then
      call kv(u, 'primitive vectors', '(alat units)')
      do k = 1, 3
        write (line, '(a,i1,a,3f11.6)') '   a', k, '                : ', r%avec(:, k)
        call wline(u, line)
      end do
      call kv(u, 'sites per cell', trim(itoa(r%nsite)))
      call sphere_kv()
      vsite = r%cell_vol / real(max(1, r%nsite), dp)
      call kv(u, 'volume per site', trim(ftoa(vsite, 5)) // ' Bohr^3  (' // trim(ftoa(vsite * bohr_to_ang**3, 5)) // ' Angstrom^3)')
    else
      call kv(u, 'decoration cell', trim(itoa(r%period)) // '^3 conventional cubes;  sites ' // trim(itoa(r%nsite)))
      call sphere_kv()
      vsite = r%cell_vol / real(max(1, r%nsite), dp)
      call kv(u, 'volume per site', trim(ftoa(vsite, 5)) // ' Bohr^3  (' // trim(ftoa(vsite * bohr_to_ang**3, 5)) // ' Angstrom^3)')
    end if

    if (allocated(r%sub)) then
      call wline(u, '')
      call wline(u, ' sublattice  site fraction  species and concentrations')
      call wline(u, ' ' // repeat('-', 69))
      do k = 1, size(r%sub)
        line = ' ' // lj(r%sub(k)%name, 10) // rj(ftoa(r%sub(k)%frac, 4), 15) // ' '
        if (allocated(r%sub(k)%species) .and. allocated(r%sub(k)%conc)) then
          do i = 1, r%sub(k)%nspec
            item = trim(r%sub(k)%species(i)) // ' ' // trim(ftoa(r%sub(k)%conc(i), 4))
            if (len_trim(line) + len_trim(item) + 3 > 88) then
              call wline(u, line)
              line = repeat(' ', 29) // trim(item)
            else
              line = line(1:max(27, len_trim(line))) // '  ' // trim(item)
            end if
          end do
        end if
        call wline(u, line)
      end do
      if (.not. r%equal_spheres) then
        call wline(u, '')
        call wline(u, ' sublattice      S [Bohr]       S / w    sphere volume / cell volume')
        call wline(u, ' ' // repeat('-', 69))
        vsph = 0.0_dp
        do k = 1, size(r%sub)
          vsph = vsph + r%sub(k)%frac * (r%sub(k)%sws / r%sws_avg)**3
          write (line, '(1x,a10,f14.5,f12.5,f18.5)') r%sub(k)%name, r%sub(k)%sws, r%sub(k)%sws / r%sws_avg, &
            r%sub(k)%frac * (r%sub(k)%sws / r%sws_avg)**3
          call wline(u, line)
        end do
        write (line, '(1x,a10,26x,f18.5)') 'sum       ', vsph
        call wline(u, line)
      end if
    end if

    if (allocated(r%sites) .and. r%nat > 0) then
      call wline(u, '')
      call wline(u, ' site  species  class      x (alat)    y (alat)    z (alat)      S [Bohr]')
      call wline(u, ' ' // repeat('-', 75))
      do i = 1, r%nat
        write (line, '(i5,2x,a8,i6,1x,3f12.6,f14.5)') r%sites(i)%ia, r%sites(i)%species, r%sites(i)%iclass, &
          r%sites(i)%pos, r%sites(i)%sws
        call wline(u, line)
      end do
    end if
  contains
    !> the sphere radius line of the recursion: one radius, or one per sublattice (table below the sublattices)
    subroutine sphere_kv()
      if (r%equal_spheres) then
        call kv(u, 'sphere radius S', trim(ftoa(r%sws_avg, 6)) // ' Bohr  (equal spheres, space filling)')
      else
        call kv(u, 'sphere radius S', 'per sublattice (below), space filling;  average w ' // &
                trim(ftoa(r%sws_avg, 6)) // ' Bohr')
      end if
    end subroutine sphere_kv
  end subroutine rep_structure

  !> Section 4.5: Short-range order (only with [[sro]]): P(j|i) and Warren-Cowley alpha in blocks of 7 species, then the
  !> screening modes and the drive u
  subroutine rep_sro(u, r)
    integer, intent(in) :: u
    type(rep_run_t), intent(in) :: r
    character(len=256) :: line
    character(len=32) :: buf
    character(len=2048) :: ustr
    integer :: i, j, j0, j1, n

    if (.not. r%sro%has_sro) return
    call rep_section(u, 'short-range order')
    call wline(u, ' first shell: centre on ' // trim(r%sro%sub_centre) // ', neighbours on ' // trim(r%sro%sub_neigh) // ', ' // &
               trim(itoa(r%sro%coord_num)) // ' sites')
    if (allocated(r%sro%species) .and. allocated(r%sro%cond_p)) then
      n = r%sro%nspec
      call wline(u, '')
      call wline(u, ' conditional probability P(j|i) of species j on a first-shell site, centre species i')
      call table(r%sro%cond_p, 'P(')
      if (allocated(r%sro%alpha)) then
        call wline(u, '')
        call wline(u, ' Warren-Cowley alpha_ij = 1 - P(j|i) / c_j;  i /= j: alpha > 0 fewer unlike neighbours')
        call wline(u, ' (clustering), alpha < 0 more (ordering)')
        call table(r%sro%alpha, 'a(')
      end if
    end if

    if (allocated(r%sro%mode_lam) .and. r%sro%nmodes > 0) then
      call wline(u, '')
      call wline(u, ' screening modes of the SRO closure')
      call wline(u, '   mode' // rj('lambda(Ahat)', 14) // rj('Gamma = dq/db', 15) // rj('G00 + G1 lambda', 17) // rj('F [Ry/e]', 12))
      call wline(u, '   ' // repeat('-', 62))
      do i = 1, r%sro%nmodes
        write (line, '(3x,i4,f14.4,f15.5,f17.5)') i, nz(r%sro%mode_lam(i), 4), nz(r%sro%mode_gam(i), 5), nz(r%sro%mode_gform(i), 5)
        if (r%sro%mode_inf(i)) then
          line = trim(line) // rj('infinite', 12)
        else
          write (buf, '(f12.4)') r%sro%mode_f(i); line = trim(line) // buf(1:12)
        end if
        call wline(u, line)
      end do
      if (any(r%sro%mode_inf)) call wline(u, ' F infinite: Gamma = 0, full clustering on that mode; its charge deviation vanishes')
    end if

    if (allocated(r%sro%udrive) .and. allocated(r%comp)) then
      ustr = ''
      do i = 1, min(size(r%sro%udrive), size(r%comp))
        ustr = trim(ustr) // '   ' // trim(r%comp(i)%label) // ' ' // trim(ftoa(nz(r%sro%udrive(i), 5), 5))
      end do
      call wline(u, '')
      call write_wrapped(u, ' drive u [e], last iteration:', trim(ustr), '   ')
    end if
  contains
    subroutine table(a, tag)
      real(dp), intent(in) :: a(:, :)
      character(len=*), intent(in) :: tag
      j0 = 1
      do while (j0 <= n)
        j1 = min(n, j0 + 6)
        line = '   centre'
        do j = j0, j1
          if (tag == 'P(') then
            line = line(1:len_trim(line)) // rj('P(' // trim(r%sro%species(j)) // '|i)', 11)
          else
            line = line(1:len_trim(line)) // rj('alpha(' // trim(r%sro%species(j)) // ')', 11)
          end if
        end do
        call wline(u, line)
        call wline(u, '   ' // repeat('-', len_trim(line) - 3))
        do i = 1, n
          line = '   ' // lj(r%sro%species(i), 6)
          do j = j0, j1
            write (buf, '(f11.4)') nz(a(i, j), 4); line = line(1:9 + (j - j0) * 11) // buf(1:11)
          end do
          call wline(u, line)
        end do
        j0 = j1 + 1
      end do
    end subroutine table
  end subroutine rep_sro


  !> Section 4.6: SCF history (main table and per-component blocks)
  subroutine rep_scf_history(u, r)
    integer, intent(in) :: u
    type(rep_run_t), intent(in) :: r
    character(len=256) :: line
    character(len=32) :: buf
    integer :: it, p, pstart, pend, bsize
    real(dp) :: sitem

    call rep_section(u, 'SCF history')
    call wline(u, ' iter' // rj('E_tot [Ry]', 17) // rj('dE [Ry]', 12) // rj('dV [Ry]', 12) // rj('dE_nu [Ry]', 12) // &
                  rj('E_F [Ry]', 14) // rj('pass', 6) // rj('wall [s]', 10))
    call wline(u, ' ' // repeat('-', 87))
    do it = 1, r%iter
      write (line, '(i5,f17.8)') it, r%hist_etot(it)
      if (it == 1) then
        line = line(1:22) // rj('---', 12)
      else
        write (buf, '(es12.3)') r%hist_etot(it) - r%hist_etot(it - 1)
        line = line(1:22) // buf(1:12)
      end if
      write (buf, '(es12.3)') r%hist_dv(it); line = line(1:34) // buf(1:12)
      if (allocated(r%hist_denu)) then
        write (buf, '(es12.3)') r%hist_denu(it)
      else
        buf = rj('---', 12)
      end if
      line = line(1:46) // buf(1:12)
      write (buf, '(f14.8)') r%hist_ef(it); line = line(1:58) // buf(1:14)
      if (allocated(r%hist_npass)) then
        write (buf, '(i6)') r%hist_npass(it)
      else
        buf = rj('---', 6)
      end if
      line = line(1:72) // buf(1:6)
      if (allocated(r%hist_wall)) then
        write (buf, '(f10.2)') r%hist_wall(it)
      else
        buf = rj('---', 10)
      end if
      line = line(1:78) // buf(1:10)
      call wline(u, line)
    end do
    call wline(u, ' ' // repeat('-', 87))
    if (r%running) then
      call wline(u, ' run in progress: ' // trim(itoa(r%iter)) // ' iterations done (dV < ' // trim(esf(r%tol, 1)) // ' Ry to stop)')
    else if (r%converged) then
      call wline(u, ' converged after ' // trim(itoa(r%iter)) // ' iterations (dV < ' // trim(esf(r%tol, 1)) // &
                 ' Ry, no E_nu held at its window)')
    else
      call wline(u, ' WARNING: not converged after ' // trim(itoa(r%iter)) // ' iterations (dV < ' // trim(esf(r%tol, 1)) // ' Ry)')
    end if
    call wline(u, '')

    if (.not. (allocated(r%hist_moment) .and. allocated(r%hist_qnet) .and. r%ncomp > 0)) return
    if (r%nspin == 2) then
      call wline(u, ' per component:  m [mu_B per atom]  qnet [e per atom];  site m = sum_p w_p m_p')
      bsize = 3
    else
      call wline(u, ' per component:  qnet [e per atom]')
      bsize = 6
    end if
    pstart = 1
    do while (pstart <= r%ncomp)
      pend = min(r%ncomp, pstart + bsize - 1)
      line = ' iter'
      do p = pstart, pend
        if (r%nspin == 2) line = line(1:len_trim(line)) // rj(trim(r%comp(p)%label) // ' m', 11)
        line = line(1:len_trim(line)) // rj(trim(r%comp(p)%label) // ' qnet', 13)
      end do
      if (r%nspin == 2 .and. pstart == 1) line = line(1:len_trim(line)) // rj('site m', 10)
      call wline(u, line)
      call wline(u, ' ' // repeat('-', len_trim(line) - 1))
      do it = 1, r%iter
        write (line, '(i5)') it
        do p = pstart, pend
          if (r%nspin == 2) then
            write (buf, '(f11.5)') nz(r%hist_moment(it, p), 5); line = line(1:len_trim(line)) // buf(1:11)
          end if
          write (buf, '(f13.5)') nz(r%hist_qnet(it, p), 5); line = line(1:len_trim(line)) // buf(1:13)
        end do
        if (r%nspin == 2 .and. pstart == 1) then
          sitem = sum(r%hist_moment(it, 1:r%ncomp) * r%comp(1:r%ncomp)%weight_per_site)
          write (buf, '(f10.5)') nz(sitem, 5); line = line(1:len_trim(line)) // buf(1:10)
        end if
        call wline(u, line)
      end do
      call wline(u, '')
      pstart = pend + 1
    end do
  end subroutine rep_scf_history


  !> Section 4.7: Total energy decomposition
  subroutine rep_energy(u, r)
    integer, intent(in) :: u
    type(rep_run_t), intent(in) :: r
    character(len=256) :: line
    character(len=32) :: buf
    character(len=22), parameter :: tname(n_et) = [character(len=22) :: 'valence band energy', 'core eigenvalue sum', &
      'double counting', 'sphere Hartree', 'exchange-correlation', 'Madelung', 'screened deviations', '+U energy (d shell)']
    character(len=24), parameter :: tform(n_et) = [character(len=24) :: 'sum_l (q1 + E_nu Q_l)', '', '-int n (v_in + 2Z/r)', &
      '1/2 int n V_H', 'int n eps_xc', '1/2 q V_M', '1/2 q V_F', 'U/2 sum (N - N^2/5)']
    character(len=16) :: unit
    integer :: k, p, pstart, pend, bsize

    unit = 'per site [Ry]'; if (trim(r%method) == 'kspace') unit = 'per atom [Ry]'
    call rep_section(u, 'total energy')
    call wline(u, ' Kohn-Sham form: output density in the input potential; no Fermi smearing entropy')
    call wline(u, ' ' // lj('term', 46) // rj(unit, 22))
    call wline(u, ' ' // repeat('-', 67))
    do k = 1, n_et
      if (k == et_hubbard .and. .not. r%hubbard) cycle
      write (buf, '(f22.8)') nz(r%eterm(k), 8)
      call wline(u, ' ' // tname(k) // tform(k) // buf(1:22))
    end do
    if (r%hubbard) call wline(u, ' with +U the double counting holds -sum_sigma V_sigma N_sigma of the d shift as well')
    call wline(u, ' ' // repeat('-', 67))
    write (buf, '(f22.8)') r%etot
    call wline(u, ' ' // lj('total energy E_tot', 46) // buf(1:22))
    if (r%thermal_on) then
      write (buf, '(f22.8)') r%etot_t0
      call wline(u, ' ' // lj('E_tot at T = 0: E_tot - (pi^2/6) (kT)^2 D_T', 46) // buf(1:22))
      call wline(u, ' Fermi smearing kT ' // trim(ftoa(r%fermi_kt * 1000.0_dp, 3)) // ' mRy; thermal DOS D_T(E_F) ' // &
                 trim(ftoa(r%dos_thermal, 4)) // ' states/site/Ry')
      call wline(u, ' (Sommerfeld correction, error O(T^4))')
      call wline(u, ' D_T spread over three chain depths, 4 steps apart: ' // trim(ftoa(r%dos_thermal_spread, 4)) // ' states/site/Ry')
      call wline(u, ' depth uncertainty of the Sommerfeld term: ' // trim(esf(r%etot_t0_err, 2)) // ' Ry/site')
      if (.not. r%t0_ok) call wline(u, ' E_tot at T = 0 is unreliable: D_T depends on the depth (raise fermi_kt or the steps)')
      if (r%depth_checked) then
        call wline(u, ' E_tot with the chains at depths ' // depth_text(r) // ' (input potential of the last iteration):')
        call wline(u, '  ' // trim(ftoa(r%etot_depth(1), 8)) // '  ' // trim(ftoa(r%etot_depth(2), 8)) // '  ' // &
                   trim(ftoa(r%etot_depth(3), 8)) // ';  spread ' // trim(esf(r%etot_depth_spread, 2)) // ' Ry/site')
        if (.not. r%etot_depth_ok) call wline(u, ' E_tot depends on the chain depth (> 0.25 mRy/site): '// &
                                              'raise recursion_steps or fermi_kt')
      end if
    end if

    if (.not. (allocated(r%ecomp) .and. r%ncomp > 1)) return
    call wline(u, '')
    if (trim(r%method) == 'kspace') then
      call wline(u, ' per class [Ry per atom of the class]; last column per atom of the cell')
    else
      call wline(u, ' per component [Ry per atom of the component]; last column per site = sum_p w_p E_p')
    end if
    bsize = 3
    pstart = 1
    do while (pstart <= r%ncomp)
      pend = min(r%ncomp, pstart + bsize - 1)
      line = ' ' // lj('term', 22)
      do p = pstart, pend
        line = line(1:23 + (p - pstart) * 16) // rj(r%comp(p)%label, 16)
      end do
      if (pend == r%ncomp) line = line(1:23 + (pend - pstart + 1) * 16) // rj('per site', 16)
      call wline(u, line)
      call wline(u, ' ' // repeat('-', len_trim(line) - 1))
      do k = 1, n_et
        if (k == et_hubbard .and. .not. r%hubbard) cycle
        line = ' ' // tname(k)
        do p = pstart, pend
          write (buf, '(f16.8)') nz(r%ecomp(k, p), 8); line = line(1:23 + (p - pstart) * 16) // buf(1:16)
        end do
        if (pend == r%ncomp) then
          write (buf, '(f16.8)') nz(r%eterm(k), 8); line = line(1:23 + (pend - pstart + 1) * 16) // buf(1:16)
        end if
        call wline(u, line)
      end do
      line = ' ' // lj('total energy', 22)
      do p = pstart, pend
        write (buf, '(f16.8)') sum(r%ecomp(:, p)); line = line(1:23 + (p - pstart) * 16) // buf(1:16)
      end do
      if (pend == r%ncomp) then
        write (buf, '(f16.8)') r%etot; line = line(1:23 + (pend - pstart + 1) * 16) // buf(1:16)
      end if
      call wline(u, ' ' // repeat('-', len_trim(line) - 1))
      call wline(u, line)
      call wline(u, '')
      pstart = pend + 1
    end do
  end subroutine rep_energy


  !> Section 4.8: Converged results per component
  subroutine rep_components(u, r)
    integer, intent(in) :: u
    type(rep_run_t), intent(in) :: r
    character(len=256) :: line
    character(len=1), parameter :: lname(0:2) = ['s', 'p', 'd']
    integer :: p, s, l
    real(dp) :: qtot, ntot

    call rep_section(u, 'converged results')
    call kv(u, 'E_F', trim(ftoa(r%ef, 8)) // ' Ry')
    call kv(u, 'charge residual', trim(esf(r%qcell, 2)) // ' e per site  (sum_p w_p qnet_p; 0 = neutral)')
    if (r%nspin == 2) then
      call kv(u, 'spin moment / site', trim(ftoa(nz(r%moment_site, 5), 5)) // ' mu_B')
    end if

    do p = 1, r%ncomp
      call wline(u, '')
      write (line, '(a,a,a,f5.1,a,i0,a,f7.4,a,f7.4)') ' component ', trim(r%comp(p)%label), &
        '   Z ', r%comp(p)%z, '   valence ', r%comp(p)%valence, '   c ', r%comp(p)%concentration, &
        '   weight per site ', r%comp(p)%weight_per_site
      call wline(u, line)
      write (line, '(a,f7.5,a,f9.5,a,f9.5,a,f9.5,a)') '   S ', r%comp(p)%sws, ' Bohr   electrons ', &
        r%comp(p)%z + r%comp(p)%qnet, ' e   qnet ', nz(r%comp(p)%qnet, 5), ' e   moment ', nz(r%comp(p)%moment, 5), ' mu_B'
      call wline(u, line)
      call wline(u, '')

      call wline(u, '   potential parameters, gamma representation [Ry]')
      call wline(u, '   spin  l' // rj('E_nu', 13) // rj('C', 13) // rj('sqrt(Delta)', 13) // rj('p', 13) // rj('gamma', 13))
      call wline(u, '   ' // repeat('-', 72))
      do s = 1, r%nspin
        do l = 0, 2
          write (line, '(3x,i4,2x,a1,5f13.6)') s, lname(l), r%comp(p)%enu(l, s), r%comp(p)%c(l, s), &
            r%comp(p)%sqrdel(l, s), r%comp(p)%p(l, s), r%comp(p)%gamma(l, s)
          call wline(u, line)
        end do
      end do
      if (r%comp(p)%hub_ueff > 0.0_dp) then
        write (line, '(a,f8.4,a,f9.6,a)') '   +U on d: U_eff ', r%comp(p)%hub_ueff * ry_to_ev, ' eV (', r%comp(p)%hub_ueff, &
          ' Ry); E_nu and C of d include the shift'
        call wline(u, line)
        do s = 1, r%nspin
          write (line, '(a,i1,a,f10.6,a,f9.5,a)') '   spin ', s, ': shift V_sigma ', r%comp(p)%hub_v(s), ' Ry   N_d ', &
            r%comp(p)%qch(2, s) / merge(2.0_dp, 1.0_dp, r%nspin == 1), ' e per spin'
          call wline(u, line)
        end do
      end if
      call wline(u, '')

      if (r%nspin == 2) then
        call wline(u, '   moments and DOS at E_F, per spin channel (row 1-2: spin 1 minus spin 2)')
      else
        call wline(u, '   moments and DOS at E_F, both spins')
      end if
      call wline(u, '   spin  l' // rj('q0 [e]', 12) // rj('q1 [e Ry]', 12) // rj('q2 [e Ry^2]', 13) // rj('Q_l [e]', 12) // &
                    rj('N_l(E_F) [1/Ry]', 18))
      call wline(u, '   ' // repeat('-', 74))
      do s = 1, r%nspin
        do l = 0, 2
          write (line, '(3x,i4,2x,a1,2f12.5,f13.5,f12.5,f18.4)') s, lname(l), nz(r%comp(p)%q(0, l, s), 5), &
            nz(r%comp(p)%q(1, l, s), 5), nz(r%comp(p)%q(2, l, s), 5), nz(r%comp(p)%qch(l, s), 5), nz(r%comp(p)%dosef(l, s), 4)
          call wline(u, line)
        end do
      end do
      if (r%nspin == 2) then
        do l = 0, 2
          write (line, '(3x,a4,2x,a1,2f12.5,f13.5,f12.5,f18.4)') ' 1-2', lname(l), &
            nz(r%comp(p)%q(0, l, 1) - r%comp(p)%q(0, l, 2), 5), nz(r%comp(p)%q(1, l, 1) - r%comp(p)%q(1, l, 2), 5), &
            nz(r%comp(p)%q(2, l, 1) - r%comp(p)%q(2, l, 2), 5), nz(r%comp(p)%qch(l, 1) - r%comp(p)%qch(l, 2), 5), &
            nz(r%comp(p)%dosef(l, 1) - r%comp(p)%dosef(l, 2), 4)
          call wline(u, line)
        end do
      end if
      qtot = sum(r%comp(p)%qch(:, 1:r%nspin))
      ntot = sum(r%comp(p)%dosef(:, 1:r%nspin))
      call wline(u, '   ' // repeat('-', 74))
      write (line, '(3x,a,f12.5,f18.4)') lj('sum (valence electrons in the sphere)', 44), qtot, ntot
      call wline(u, line)
    end do
  end subroutine rep_components


  !> Section 4.9: Fermi level card
  subroutine rep_fermi(u, r)
    integer, intent(in) :: u
    type(rep_run_t), intent(in) :: r
    character(len=256) :: line
    real(dp) :: nef, nef_ev, ge, chi
    integer :: p

    nef = r%dosef_site
    nef_ev = nef / ry_to_ev
    ge = gamma_e_const * nef
    chi = chi_p_const * nef

    call rep_section(u, 'Fermi level')
    call kv(u, 'E_F', trim(ftoa(r%ef, 8)) // ' Ry')
    call kv(u, 'N(E_F) per site', trim(ftoa(nef, 4)) // ' states/Ry  (' // trim(ftoa(nef_ev, 5)) // ' states/eV), both spins')
    if (trim(r%method) == 'kspace') then
      call kv(u, 'N(E_F) smearing', trim(ftoa(r%k_smear, 4)) // ' Ry  (k-space BZ integration)')
    else
      call kv(u, 'N(E_F) broadening', trim(ftoa(r%ed_eta, 4)) // ' Ry  (G at E_F + i eta)')
    end if
    call kv(u, 'Sommerfeld gamma_e', trim(ftoa(ge, 4)) // ' mJ/(mol K^2)  (bare band)')
    call kv(u, 'Pauli chi_P', trim(esf(chi, 3)) // ' emu/mol  (bare, no Stoner enhancement)')
    call wline(u, ' gamma_e = (pi^2/3) k_B^2 N(E_F) = 0.173247 mJ/(mol K^2) per state/Ry')
    call wline(u, ' chi_P = mu_B^2 N(E_F) = 2.37605E-06 emu/mol per state/Ry;  mol = mole of sites')
    call wline(u, '')

    call wline(u, ' ' // lj('component', 12) // rj('s [1/Ry]', 11) // rj('p [1/Ry]', 11) // rj('d [1/Ry]', 11) // &
                  rj('total [1/Ry]', 15) // rj('weight', 9))
    call wline(u, ' ' // repeat('-', 68))
    do p = 1, r%ncomp
      write (line, '(1x,a12,3f11.4,f15.4,f9.4)') r%comp(p)%label, sum(r%comp(p)%dosef(0, 1:r%nspin)), &
        sum(r%comp(p)%dosef(1, 1:r%nspin)), sum(r%comp(p)%dosef(2, 1:r%nspin)), sum(r%comp(p)%dosef(:, 1:r%nspin)), &
        r%comp(p)%weight_per_site
      call wline(u, line)
    end do
    call wline(u, ' ' // repeat('-', 68))
    write (line, '(1x,a45,f15.4)') lj('per site (sum_p w_p N_p)', 45), nef
    call wline(u, line)
  end subroutine rep_fermi


  !> Section 4.10: Health checks
  subroutine rep_checks(u, r)
    integer, intent(in) :: u
    type(rep_run_t), intent(in) :: r
    character(len=8) :: st

    call rep_section(u, 'health checks')
    call wline(u, ' ' // lj('check', 44) // '  ' // lj('value', 20) // '  ' // lj('limit', 12) // '  status')
    call wline(u, ' ' // repeat('-', 87))

    if (r%converged) then; st = 'OK'; else; st = 'FAIL'; end if
    call wcheck(u, 'SCF converged (dV)', trim(esf(r%hist_dv(max(1, r%iter)), 1)) // ' Ry', trim(esf(r%tol, 1)) // ' Ry', st)

    if (allocated(r%hist_drift)) then
      if (r%hist_drift(max(1, r%iter)) < mix_drift_limit * r%tol) then; st = 'OK'; else; st = 'FAIL'; end if
      call wcheck(u, 'charge / moment change still to come', trim(esf(min(r%hist_drift(max(1, r%iter)), 9.9e99_dp), 1)), &
                  trim(esf(mix_drift_limit * r%tol, 1)), st)
    end if
    if (allocated(r%hist_denu)) then
      if (r%converge_enu) then
        if (r%hist_denu(max(1, r%iter)) < r%tol) then; st = 'OK'; else; st = 'FAIL'; end if
        call wcheck(u, 'E_nu residual, last iteration', trim(esf(r%hist_denu(max(1, r%iter)), 1)) // ' Ry', &
                    trim(esf(r%tol, 1)) // ' Ry', st)
      else
        call wcheck(u, 'E_nu residual, last iteration', trim(esf(r%hist_denu(max(1, r%iter)), 1)) // ' Ry', 'info', 'OK')
      end if
    end if
    if (r%nclamp == 0) then; st = 'OK'; else; st = 'FAIL'; end if
    call wcheck(u, 'E_nu held at its window, last / whole run', trim(itoa(r%nclamp)) // ' / ' // trim(itoa(r%nclamp_run)), '0', st)
    if (r%nfloor > 0) call wcheck(u, 'E_nu at the floor D_l = l, last iteration', trim(itoa(r%nfloor)), 'info', 'OK')

    if (trim(r%method) == 'kspace') then
      if (abs(r%eband - r%sumev) <= 1.0e-5_dp) then; st = 'OK'; else; st = 'WARN'; end if
      call wcheck(u, 'band energy check |eband - sumev|', trim(esf(abs(r%eband - r%sumev), 1)) // ' Ry', '1.0E-05 Ry', st)
    else
      if (r%nnoncausal == 0) then; st = 'OK'; else; st = 'WARN'; end if
      call wcheck(u, 'non-causal contour values (-Im G <= 0)', trim(itoa(r%nnoncausal)) // ' of ' // trim(itoa(r%nnode)), '0', st)
      if (r%below_ok) then; st = 'OK'; else; st = 'WARN'; end if
      call wcheck(u, 'valence weight below contour, first / final', trim(esf(r%wbelow1, 1)) // ' / ' // trim(esf(r%wbelow, 1)), &
                  trim(esf(r%wbelow_lim, 1)) // ' e', st)
      if (abs(r%qcell) <= 1.0e-3_dp) then; st = 'OK'; else; st = 'WARN'; end if
      call wcheck(u, 'cell charge residual', trim(esf(r%qcell, 1)) // ' e', '1.0E-03 e', st)
      if (r%range_ok) then; st = 'OK'; else; st = 'WARN'; end if
      call wcheck(u, 'kept S^alpha range / nearest atom-atom bond', trim(ftoa(r%s_range, 3)) // ' / ' // &
                  trim(ftoa(r%atom_nn, 3)) // ' alat', '>= bond', st)
      if (r%thermal_on) then
        if (r%t0_ok) then; st = 'OK'; else; st = 'WARN'; end if
        call wcheck(u, 'thermal DOS spread over depths / D_T', trim(esf(r%dos_thermal_spread / max(abs(r%dos_thermal), &
                    tiny(1.0_dp)), 1)), '5.0E-02', st)
      end if
      if (r%depth_checked) then
        if (r%etot_depth_ok) then; st = 'OK'; else; st = 'WARN'; end if
        call wcheck(u, 'E_tot spread over depths ' // depth_text(r), trim(esf(r%etot_depth_spread, 1)) // ' Ry', '2.5E-04 Ry', st)
        if (r%charge_depth_ok) then; st = 'OK'; else; st = 'WARN'; end if
        call wcheck(u, 'net charge / moment spread over these depths', trim(esf(r%qnet_depth_spread, 1)) // ' / ' // &
                    trim(esf(r%moment_depth_spread, 1)), '1.0E-03', st)
      end if
      if (r%chain_alpha >= 0.0_dp) then
        if (r%chain_alpha >= 4.5_dp) then; st = 'OK'; else; st = 'WARN'; end if
        call wcheck(u, 'chain resolution at mu + i pi kT', trim(ftoa(r%chain_alpha, 2)), '>= 4.5', st)
      end if
      if (r%nchain_cap > 0) then
        if (cap_harmless(r)) then; st = 'OK'; else; st = 'WARN'; end if
        call wcheck(u, 'chains at recursion_steps above chain_tol', trim(itoa(int(r%nchain_cap))) // ' of ' // &
                    trim(itoa(int(r%nchain))), 'depth check', st)
      end if
      call wcheck(u, 'recursion depth used, mean', trim(ftoa(r%depth_mean, 2)) // ' of ' // trim(itoa(r%nrec)), '-', 'info')
      call wcheck(u, 'bp tail fallbacks, last iteration', trim(itoa(r%nfall)), '-', 'info')
      call wcheck(u, 'Anderson restarts in the run', trim(itoa(r%mix_nrestart)), '-', 'info')
      if (allocated(r%hist_npass)) call wcheck(u, 'E_F passes, last iteration', trim(itoa(r%hist_npass(max(1, r%iter)))), '-', 'info')
    end if
  end subroutine rep_checks


  !> the chain lengths of the depth check as text
  function depth_text(r) result(t)
    type(rep_run_t), intent(in) :: r
    character(len=:), allocatable :: t
    t = trim(itoa(r%depth_steps(1))) // ', ' // trim(itoa(r%depth_steps(2))) // ', ' // trim(itoa(r%depth_steps(3)))
  end function depth_text

  !> chains that reached recursion_steps do no harm when the depth check ran and found energy, charges and moments resolved
  pure logical function cap_harmless(r)
    type(rep_run_t), intent(in) :: r
    cap_harmless = r%depth_checked .and. r%etot_depth_ok .and. r%charge_depth_ok
  end function cap_harmless

  subroutine wcheck(u, name, val, lim, st)
    integer, intent(in) :: u
    character(len=*), intent(in) :: name, val, lim, st
    call wline(u, ' ' // lj(name, 44) // '  ' // lj(val, 20) // '  ' // lj(lim, 12) // '  ' // trim(st))
  end subroutine wcheck


  !> Section 4.11: Timing table.  The total is the whole run (r%timer%wall_total, cpu_total as set by the adapter); "other" is
  !> the time outside the timed parts (input, setup outside the SCF, writing the files).
  subroutine rep_timing(u, r)
    integer, intent(in) :: u
    type(rep_run_t), intent(in) :: r
    real(dp) :: wtot, ctot, wsum, csum
    integer :: ib, rate
    character(len=160) :: bal

    wtot = max(r%timer%wall_total, sum(r%timer%wall), 1.0e-6_dp)
    ctot = max(r%timer%cpu_total, sum(r%timer%cpu))

    call rep_section(u, 'timing')
    call wline(u, ' ' // lj('part', 36) // rj('calls', 8) // rj('wall [s]', 12) // rj('cpu [s]', 12) // rj('cpu/wall', 10) // &
               rj('share', 8))
    call wline(u, ' ' // repeat('-', 85))
    wsum = 0.0_dp; csum = 0.0_dp
    do ib = 1, n_tb
      if (r%timer%ncall(ib) > 0 .or. r%timer%wall(ib) > 0.0_dp) then
        wsum = wsum + r%timer%wall(ib)
        csum = csum + r%timer%cpu(ib)
        call trow(tb_name(ib), trim(itoa(r%timer%ncall(ib))), r%timer%wall(ib), r%timer%cpu(ib))
      end if
    end do
    call trow('other (outside the parts above)', '', max(0.0_dp, wtot - wsum), max(0.0_dp, ctot - csum))
    call wline(u, ' ' // repeat('-', 85))
    call trow('total', '', wtot, ctot)

    if (r%timer%work(tb_chains) > 0_i8) then
      rate = int(real(r%timer%work(tb_chains), dp) / max(1.0e-4_dp, r%timer%wall(tb_chains)))
      call wline(u, ' chain evaluations, SCF contour: ' // trim(i8toa(r%timer%work(tb_chains))) // '   (' // trim(itoa(rate)) // &
                 ' per wall second)')
    end if
    if (r%chain_split(2) > 1) call wline(u, ' chain threads: ' // trim(itoa(r%chain_split(1))) // ' teams of ' // &
                                         trim(itoa(r%chain_split(2))) // ' (fewer chains than threads on a rank)')
    if (allocated(r%chain_rank_wall)) then
      if (size(r%chain_rank_wall) > 1) then
        write (bal, '(a,f10.1,a,f10.1,a,f10.1,a,f6.3)') ' chain time per rank [s]: min', minval(r%chain_rank_wall), '  mean', &
          sum(r%chain_rank_wall) / size(r%chain_rank_wall), '  max', maxval(r%chain_rank_wall), '  max/mean', &
          maxval(r%chain_rank_wall) / max(1.0e-9_dp, sum(r%chain_rank_wall) / size(r%chain_rank_wall))
        call wline(u, trim(bal))
      end if
    end if
    if (r%mem_peak_gb >= 0.0_dp) then
      write (bal, '(a,f10.2,a)') ' peak resident memory, rank 0: ', r%mem_peak_gb, ' GB'
      call wline(u, trim(bal))
    end if
    call wline(u, ' rank 0 of ' // trim(itoa(r%mpi_ranks)) // '; CPU time is the process time of this rank (all threads)')
  contains
    subroutine trow(name, calls, w, c)
      character(len=*), intent(in) :: name, calls
      real(dp), intent(in) :: w, c
      character(len=16) :: bw, bc, bq, bs
      write (bw, '(f12.2)') w
      write (bc, '(f12.2)') c
      if (w >= 0.01_dp) then
        write (bq, '(f10.1)') c / w
      else
        bq = rj('-', 10)
      end if
      write (bs, '(f7.1,a1)') 100.0_dp * w / wtot, '%'
      call wline(u, ' ' // lj(name, 36) // rj(calls, 8) // bw(1:12) // bc(1:12) // bq(1:10) // bs(1:8))
    end subroutine trow
  end subroutine rep_timing


  !> Section 4.12: Warnings (the list of collect_warnings)
  subroutine rep_warnings(u, r)
    integer, intent(in) :: u
    type(rep_run_t), intent(in) :: r
    character(len=128), allocatable :: w(:)
    integer :: i
    call rep_section(u, 'warnings')
    call collect_warnings(r, w)
    if (size(w) == 0) then
      call wline(u, ' none')
    else
      do i = 1, size(w)
        call write_wrapped(u, ' ', trim(w(i)), '   ')
      end do
    end if
  end subroutine rep_warnings

  !> Section 4.12 (files): Files written
  subroutine rep_files(u, r)
    integer, intent(in) :: u
    type(rep_run_t), intent(in) :: r
    character(len=256) :: line
    character(len=28) :: fn
    call rep_section(u, 'files written')
    if (len_trim(r%dos_file) > 0) then
      fn = trim(r%dos_file)
      write (line, '(1x,a28,2x,a)') fn, 'DOS curve'
      call wline(u, line)
    end if
    if (r%spec%on) then
      fn = trim(r%spec%file)
      write (line, '(1x,a28,2x,a)') fn, 'Bloch spectral function A(k, E)'
      call wline(u, line)
      if (r%spec%has_bands) then
        fn = trim(r%spec%file) // '.bands'
        if (r%spec%ed3) then
          write (line, '(1x,a28,2x,a)') fn, 'exact bands of the same H z = E O z'
        else
          write (line, '(1x,a28,2x,a)') fn, 'exact bands of the same H^(2)(k)'
        end if
        call wline(u, line)
      end if
    end if
    if (r%epi%on) then
      fn = trim(r%epi%file)
      write (line, '(1x,a28,2x,a)') fn, 'effective pair interactions'
      call wline(u, line)
    end if
    if (len_trim(r%pot_file) > 0) then
      fn = trim(r%pot_file)
      write (line, '(1x,a28,2x,a)') fn, 'restart potentials (last iteration)'
      call wline(u, line)
    end if
    if (len_trim(r%params_file) > 0) then
      fn = trim(r%params_file)
      write (line, '(1x,a28,2x,a)') fn, 'potential parameters'
      call wline(u, line)
    end if
    if (len_trim(r%json_file) > 0) then
      fn = trim(r%json_file)
      write (line, '(1x,a28,2x,a)') fn, 'machine-readable summary'
      call wline(u, line)
    end if
    if (len_trim(r%out_file) > 0) then
      fn = trim(r%out_file)
      write (line, '(1x,a28,2x,a)') fn, 'text report'
      call wline(u, line)
    end if
  end subroutine rep_files


  !> Section 4.13: End of run
  subroutine rep_close(u, r)
    integer, intent(in) :: u
    type(rep_run_t), intent(in) :: r
    character(len=256) :: line
    character(len=128), allocatable :: w(:)

    call collect_warnings(r, w)
    call rep_section(u, 'end of run')
    write (line, '(a,a,a,f10.2,a)') ' finished           : ', trim(fmt_dt(r%finish_date, r%finish_time)), &
      '   total wall time ', r%wall_total, ' s'
    call wline(u, line)
    if (.not. r%converged) then
      call wline(u, ' status             : NORMAL TERMINATION   SCF NOT CONVERGED')
    else if (size(w) > 0) then
      call wline(u, ' status             : NORMAL TERMINATION   SCF CONVERGED WITH WARNINGS')
    else
      call wline(u, ' status             : NORMAL TERMINATION   SCF CONVERGED')
    end if
    call wline(u, repeat('=', 90))
  end subroutine rep_close

  !> The report file while the run goes: provenance, the resolved input, status RUNNING and, after each SCF iteration, the SCF
  !> history so far (r%iter > 0; the caller sets the hist_* arrays, iter, max_iter, tol, wall_total and the memory).  The full
  !> report replaces it at the end.  The file is written beside the target and renamed over it, so a run killed while writing
  !> leaves the previous complete version; a run that stops early leaves the last one.
  subroutine rep_write_running(r, filename)
    type(rep_run_t), intent(in) :: r
    character(len=*), intent(in) :: filename
    integer :: u
    character(len=10) :: d, t
    character(len=256) :: line
    open (newunit=u, file=trim(filename) // '.tmp', status='replace', action='write')
    call rep_banner(u, r)
    call rep_input(u, r)
    call rep_section(u, 'status')
    call date_and_time(d, t)
    if (r%iter > 0) then
      write (line, '(a,i0,a,i0)') ' status             : RUNNING   SCF iteration ', r%iter, ' of at most ', r%max_iter
      call wline(u, line)
      call wline(u, ' last dV            : ' // trim(esf(r%hist_dv(r%iter), 2)) // ' Ry (tolerance ' // trim(esf(r%tol, 1)) // ' Ry)')
    else
      call wline(u, ' status             : RUNNING   setup and first SCF iteration')
    end if
    call wline(u, ' written            : ' // fmt_dt(d, t) // '   (rewritten after every SCF iteration)')
    write (line, '(a,f12.1,a)') ' wall time so far   : ', r%wall_total, ' s'
    call wline(u, trim(line))
    if (r%mem_rss_gb >= 0.0_dp) then
      write (line, '(a,f10.2,a,f10.2,a)') ' memory, rank 0     : ', r%mem_rss_gb, ' GB resident, ', r%mem_peak_gb, ' GB peak'
      call wline(u, trim(line))
    end if
    write (line, '(a,a,a,i0)') ' process            : host ', trim(r%host), '  pid ', r%pid
    call wline(u, trim(line))
    call wline(u, ' a run that is no longer alive (process gone, file not rewritten for longer than an iteration) stopped here;')
    call wline(u, ' the full report replaces this file at the end of the run; the run log has the details of every iteration')
    call wline(u, repeat('=', 90))
    if (r%iter > 0) call rep_scf_history(u, r)
    close (u)
    call replace_file(trim(filename) // '.tmp', filename)
  end subroutine rep_write_running

  !> Machine-readable counterpart of rep_write_running: provenance, method, status "running" and the history so far.
  subroutine rep_write_json_running(r, filename)
    type(rep_run_t), intent(in) :: r
    character(len=*), intent(in) :: filename
    integer :: u
    character(len=10) :: d, t
    call date_and_time(d, t)
    open (newunit=u, file=trim(filename) // '.tmp', status='replace', action='write')
    write (u, '(a)') '{'
    write (u, '(a)') '  "schema": "asr-summary-1",'
    call json_provenance(u, r)
    call json_method(u, r)
    write (u, '(a)') '  "status": {'
    write (u, '(a)') '    "state": "running",'
    write (u, '(a,a,a)') '    "written": "', fmt_dt(d, t), '",'
    write (u, '(a,i0,a)') '    "pid": ', r%pid, ','
    write (u, '(a,f12.2,a)') '    "wall_s": ', r%wall_total, ','
    if (r%mem_rss_gb >= 0.0_dp) write (u, '(a,f12.3,a,f12.3,a)') '    "memory_gb": ', r%mem_rss_gb, ', "peak_memory_gb": ', &
      r%mem_peak_gb, ','
    write (u, '(a,es24.16,a)') '    "tolerance_ry": ', r%tol, ','
    write (u, '(a,i0,a)') '    "max_iterations": ', r%max_iter, ','
    write (u, '(a,i0)') '    "iterations": ', r%iter
    write (u, '(a)') '  },'
    call json_history(u, r, .true.)
    write (u, '(a)') '}'
    close (u)
    call replace_file(trim(filename) // '.tmp', filename)
  end subroutine rep_write_json_running

  !> rename(2) of a file written beside its target: the target is replaced in one step
  subroutine replace_file(from, to)
    character(len=*), intent(in) :: from, to
    integer :: ios, u
    if (c_rename(trim(from) // c_null_char, trim(to) // c_null_char) == 0) return
    open (newunit=u, file=from, status='old', iostat=ios)           ! rename failed: drop the temporary file, keep the target
    if (ios == 0) close (u, status='delete')
  end subroutine replace_file

  !> Write the entire text report to a file.
  subroutine rep_write_report(r, filename)
    type(rep_run_t), intent(in) :: r
    character(len=*), intent(in) :: filename
    integer :: u

    open (newunit=u, file=trim(filename) // '.tmp', status='replace', action='write')
    call rep_banner(u, r)
    call rep_input(u, r)
    call rep_method(u, r)
    call rep_structure(u, r)
    if (r%sro%has_sro) call rep_sro(u, r)
    call rep_scf_history(u, r)
    call rep_energy(u, r)
    call rep_components(u, r)
    call rep_fermi(u, r)
    if (r%spec%on) call rep_spectral(u, r)
    if (r%epi%on) call rep_epi(u, r)
    call rep_checks(u, r)
    call rep_timing(u, r)
    call rep_warnings(u, r)
    call rep_files(u, r)
    call rep_close(u, r)
    close (u)
    call replace_file(trim(filename) // '.tmp', filename)
  end subroutine rep_write_report

  !> Write machine-readable JSON summary (<out>.json)
  subroutine rep_write_json(r, filename)
    type(rep_run_t), intent(in) :: r
    character(len=*), intent(in) :: filename
    integer :: u, p, it, k, nkey
    character(len=32) :: et_keys(n_et)
    character(len=128), allocatable :: wl(:)

    et_keys = ['band           ', 'core           ', 'double_counting', 'hartree        ', &
               'xc             ', 'madelung       ', 'screened       ', 'hubbard        ']
    nkey = merge(n_et, n_et - 1, r%hubbard)            ! et_hubbard is the last term; written only with +U

    open (newunit=u, file=trim(filename) // '.tmp', status='replace', action='write')
    write (u, '(a)') '{'
    write (u, '(a)') '  "schema": "asr-summary-1",'
    call json_provenance(u, r)
    call json_method(u, r)

    write (u, '(a)') '  "status": {'
    write (u, '(a)') '    "state": "finished",'
    if (r%converged) then
      write (u, '(a)') '    "converged": true,'
    else
      write (u, '(a)') '    "converged": false,'
    end if
    write (u, '(a,i0,a)') '    "iterations": ', r%iter, ','
    call collect_warnings(r, wl)
    write (u, '(a)', advance='no') '    "warnings": ['
    do k = 1, size(wl)
      write (u, '(a,a,a)', advance='no') '"', trim(json_escape(wl(k))), '"'
      if (k < size(wl)) write (u, '(a)', advance='no') ', '
    end do
    write (u, '(a)') ']'
    write (u, '(a)') '  },'

    write (u, '(a,es24.16,a)') '  "fermi_energy_ry": ', r%ef, ','
    write (u, '(a,es24.16,a)') '  "total_energy_ry_per_site": ', r%etot, ','
    if (r%thermal_on) then
      write (u, '(a,es24.16,a)') '  "total_energy_t0_ry_per_site": ', r%etot_t0, ','
      write (u, '(a,es24.16,a)') '  "dos_ef_thermal_per_site_per_ry": ', r%dos_thermal, ','
      write (u, '(a,es24.16,a)') '  "dos_ef_thermal_spread_per_site_per_ry": ', r%dos_thermal_spread, ','
      write (u, '(a,es24.16,a)') '  "total_energy_t0_depth_uncertainty_ry_per_site": ', r%etot_t0_err, ','
      write (u, '(a,a,a)') '  "total_energy_t0_reliable": ', trim(merge('true ', 'false', r%t0_ok)), ','
    end if
    if (r%depth_checked) then
      write (u, '(a,es24.16,a,es24.16,a,es24.16,a)') '  "total_energy_depths_m_m4_m8_ry_per_site": [', r%etot_depth(1), ', ', &
        r%etot_depth(2), ', ', r%etot_depth(3), '],'
      write (u, '(a,es24.16,a)') '  "total_energy_depth_spread_ry_per_site": ', r%etot_depth_spread, ','
      write (u, '(a,a,a)') '  "total_energy_depth_resolved": ', trim(merge('true ', 'false', r%etot_depth_ok)), ','
      write (u, '(a,i0,a,i0,a,i0,a)') '  "depth_check_steps": [', r%depth_steps(1), ', ', r%depth_steps(2), ', ', r%depth_steps(3), '],'
      write (u, '(a,es24.16,a)') '  "net_charge_depth_spread_e": ', r%qnet_depth_spread, ','
      write (u, '(a,es24.16,a)') '  "moment_depth_spread_mub": ', r%moment_depth_spread, ','
    end if
    if (r%chain_alpha >= 0.0_dp) write (u, '(a,es24.16,a)') '  "chain_resolution_alpha": ', r%chain_alpha, ','
    if (r%nchain_cap > 0) write (u, '(a,i0,a)') '  "chains_at_recursion_steps": ', r%nchain_cap, ','

    write (u, '(a)') '  "energy_terms_ry_per_site": {'
    do k = 1, nkey
      write (u, '(a,a,a,es24.16)', advance='no') '    "', trim(et_keys(k)), '": ', r%eterm(k)
      if (k < nkey) then; write (u, '(a)') ','; else; write (u, '(a)') ''; end if
    end do
    write (u, '(a)') '  },'

    write (u, '(a)') '  "components": ['
    do p = 1, r%ncomp
      write (u, '(a)') '    {'
      write (u, '(a,a,a)') '      "label": "', trim(r%comp(p)%label), '",'
      write (u, '(a,a,a)') '      "species": "', trim(r%comp(p)%species), '",'
      write (u, '(a,a,a)') '      "sublattice": "', trim(r%comp(p)%subname), '",'
      write (u, '(a,f6.1,a)') '      "z": ', r%comp(p)%z, ','
      write (u, '(a,es24.16,a)') '      "sphere_radius_bohr": ', r%comp(p)%sws, ','
      write (u, '(a,f8.4,a)') '      "concentration": ', r%comp(p)%concentration, ','
      write (u, '(a,f8.4,a)') '      "weight_per_site": ', r%comp(p)%weight_per_site, ','
      write (u, '(a,es24.16,a)') '      "qnet_e": ', r%comp(p)%qnet, ','
      write (u, '(a,es24.16,a)') '      "moment_mub": ', r%comp(p)%moment, ','
      write (u, '(a,es24.16,a,es24.16,a,es24.16,a)') '      "occupation_e": {"s": ', sum(r%comp(p)%q(0, 0, :)), &
        ', "p": ', sum(r%comp(p)%q(0, 1, :)), ', "d": ', sum(r%comp(p)%q(0, 2, :)), '},'
      write (u, '(a,es24.16,a,es24.16,a,es24.16,a)') '      "dos_ef_per_ry": {"s": ', sum(r%comp(p)%dosef(0, :)), &
        ', "p": ', sum(r%comp(p)%dosef(1, :)), ', "d": ', sum(r%comp(p)%dosef(2, :)), '},'
      if (r%comp(p)%hub_ueff > 0.0_dp) then
        write (u, '(a,es24.16,a,es24.16,a,es24.16,a,es24.16,a,es24.16,a)') '      "hubbard": {"ueff_ry": ', &
          r%comp(p)%hub_ueff, ', "shift_ry": [', r%comp(p)%hub_v(1), ', ', r%comp(p)%hub_v(max(1, r%nspin)), &
          '], "nd_e": [', r%comp(p)%qch(2, 1) / merge(2.0_dp, 1.0_dp, r%nspin == 1), ', ', &
          r%comp(p)%qch(2, max(1, r%nspin)) / merge(2.0_dp, 1.0_dp, r%nspin == 1), ']},'
      end if
      write (u, '(a)') '      "energy_terms_ry": {'
      do k = 1, nkey
        write (u, '(a,a,a,es24.16)', advance='no') '        "', trim(et_keys(k)), '": ', r%comp(p)%ecomp(k)
        if (k < nkey) then; write (u, '(a)') ','; else; write (u, '(a)') ''; end if
      end do
      write (u, '(a)') '      }'
      if (p < r%ncomp) then; write (u, '(a)') '    },'; else; write (u, '(a)') '    }'; end if
    end do
    write (u, '(a)') '  ],'

    write (u, '(a,es24.16,a)') '  "dos_ef_per_site_per_ry": ', r%dosef_site, ','

    call json_history(u, r, .false.)

    write (u, '(a)') '  "checks": {'
    write (u, '(a,i0,a)') '    "nnoncausal": ', r%nnoncausal, ','
    if (allocated(r%hist_drift)) write (u, '(a,es24.16,a)') '    "charge_moment_change_to_come": ', &
      min(r%hist_drift(max(1, r%iter)), 9.9e99_dp), ','
    write (u, '(a,es24.16,a)') '    "atom_bond_alat": ', r%atom_nn, ','
    write (u, '(a,a,a)') '    "range_reaches_atom_bond": ', trim(merge('true ', 'false', r%range_ok)), ','
    write (u, '(a,i0,a)') '    "nnode": ', r%nnode, ','
    write (u, '(a,es24.16,a)') '    "wbelow_first_e": ', r%wbelow1, ','
    write (u, '(a,es24.16,a)') '    "wbelow_final_e": ', r%wbelow, ','
    write (u, '(a,i0,a)') '    "nclamp_last": ', r%nclamp, ','
    write (u, '(a,i0,a)') '    "nclamp_run": ', r%nclamp_run, ','
    write (u, '(a,i0,a)') '    "nfloor_last": ', r%nfloor, ','
    write (u, '(a,es24.16)') '    "qcell_e": ', r%qcell
    write (u, '(a)') '  },'

    if (r%spec%on) then
      write (u, '(a)') '  "spectral": {'
      write (u, '(a,a,a)') '    "file": "', trim(json_escape(r%spec%file)), '",'
      write (u, '(a,i0,a,i0,a)') '    "nk": ', r%spec%nk, ', "ne": ', r%spec%ne, ','
      write (u, '(a,es24.16,a,es24.16,a)') '    "eta_ry": ', r%spec%eta, ', "rmax_alat": ', r%spec%rmax, ','
      write (u, '(a,a,a)') '    "window": "', trim(r%spec%window), '",'
      write (u, '(a,i0,a,i0,a)') '    "chain_steps": ', r%spec%nsteps, ', "target_sites": ', r%spec%nt, ','
      write (u, '(a,es24.16,a)') '    "reciprocity_defect": ', r%spec%rdef, ','
      write (u, '(a,es24.16,a,es24.16,a)') '    "step_spread_offsite": ', r%spec%spread, ', "step_spread_onsite": ', r%spec%spread0, ','
      write (u, '(a,i0,a,es24.16)') '    "n_negative_a": ', r%spec%nneg, ', "min_over_max_a": ', r%spec%amin
      write (u, '(a)') '  },'
    end if
    if (r%epi%on) call json_epi(u, r%epi)
    write (u, '(a)') '  "timing_s": {'
    write (u, '(a,f12.2,a)') '    "total_wall": ', r%timer%wall_total, ','
    write (u, '(a,f12.2,a)') '    "total_cpu": ', r%timer%cpu_total, ','
    if (r%mem_peak_gb >= 0.0_dp) write (u, '(a,f12.3,a)') '    "peak_memory_gb": ', r%mem_peak_gb, ','
    if (allocated(r%chain_rank_wall)) then
      write (u, '(a)', advance='no') '    "chain_wall_per_rank": ['
      do k = 1, size(r%chain_rank_wall)
        write (u, '(f12.2)', advance='no') r%chain_rank_wall(k)
        if (k < size(r%chain_rank_wall)) write (u, '(a)', advance='no') ','
      end do
      write (u, '(a)') '],'
      write (u, '(a,i0,a,i0,a)') '    "chain_teams": [', r%chain_split(1), ', ', r%chain_split(2), '],'
    end if
    write (u, '(a)') '    "parts": {'
    do k = 1, n_tb
      write (u, '(a,a,a,f12.2)', advance='no') '      "', trim(tb_name(k)), '": ', r%timer%wall(k)
      if (k < n_tb) then; write (u, '(a)') ','; else; write (u, '(a)') ''; end if
    end do
    write (u, '(a)') '    }'
    write (u, '(a)') '  }'
    write (u, '(a)') '}'
    close (u)
    call replace_file(trim(filename) // '.tmp', filename)
  end subroutine rep_write_json

  !> JSON "provenance" object (followed by a comma)
  subroutine json_provenance(u, r)
    integer, intent(in) :: u
    type(rep_run_t), intent(in) :: r
    write (u, '(a)') '  "provenance": {'
    write (u, '(a,a,a)') '    "version": "', trim(program_version), '",'
    write (u, '(a,a,a)') '    "git": "', trim(r%git_rev), '",'
    if (r%git_dirty) then
      write (u, '(a)') '    "dirty": true,'
    else
      write (u, '(a)') '    "dirty": false,'
    end if
    write (u, '(a,a,a)') '    "compiler": "', trim(r%compiler_ver), '",'
    write (u, '(a,a,a)') '    "host": "', trim(r%host), '",'
    write (u, '(a,i0,a)') '    "mpi_ranks": ', r%mpi_ranks, ','
    write (u, '(a,i0,a)') '    "omp_threads": ', r%omp_threads, ','
    write (u, '(a,a,a)') '    "input": "', trim(r%infile), '",'
    write (u, '(a,a,a)') '    "input_fnv64": "', trim(r%fingerprint), '"'
    write (u, '(a)') '  },'
  end subroutine json_provenance

  !> JSON "method" object (followed by a comma)
  subroutine json_method(u, r)
    integer, intent(in) :: u
    type(rep_run_t), intent(in) :: r
    write (u, '(a)') '  "method": {'
    write (u, '(a,a,a)') '    "route": "', trim(r%route), '",'
    write (u, '(a,i0,a)') '    "levels": ', r%nlevels, ','
    write (u, '(a,i0,a)') '    "nrec": ', r%nrec, ','
    write (u, '(a,i0,a)') '    "rank": ', r%maxrank, ','
    write (u, '(a,i0,a)') '    "nspin": ', r%nspin, ','
    write (u, '(a,a,a)') '    "xc": "', trim(r%xc), '"'
    write (u, '(a)') '  },'
  end subroutine json_method

  !> JSON "history" object of the SCF iterations 1 .. r%iter; last: no comma after it
  subroutine json_history(u, r, last)
    integer, intent(in) :: u
    type(rep_run_t), intent(in) :: r
    logical, intent(in) :: last
    integer :: it
    write (u, '(a)') '  "history": {'
    write (u, '(a)', advance='no') '    "etot_ry": ['
    if (allocated(r%hist_etot)) then
      do it = 1, r%iter
        write (u, '(es24.16)', advance='no') r%hist_etot(it)
        if (it < r%iter) write (u, '(a)', advance='no') ', '
      end do
    end if
    write (u, '(a)') '],'

    write (u, '(a)', advance='no') '    "dv_ry": ['
    if (allocated(r%hist_dv)) then
      do it = 1, r%iter
        write (u, '(es24.16)', advance='no') r%hist_dv(it)
        if (it < r%iter) write (u, '(a)', advance='no') ', '
      end do
    end if
    write (u, '(a)') '],'

    write (u, '(a)', advance='no') '    "ef_ry": ['
    if (allocated(r%hist_ef)) then
      do it = 1, r%iter
        write (u, '(es24.16)', advance='no') r%hist_ef(it)
        if (it < r%iter) write (u, '(a)', advance='no') ', '
      end do
    end if
    write (u, '(a)') '],'

    write (u, '(a)', advance='no') '    "npass": ['
    if (allocated(r%hist_npass)) then
      do it = 1, r%iter
        write (u, '(i0)', advance='no') r%hist_npass(it)
        if (it < r%iter) write (u, '(a)', advance='no') ', '
      end do
    end if
    write (u, '(a)') '],'

    write (u, '(a)', advance='no') '    "wall_s": ['
    if (allocated(r%hist_wall)) then
      do it = 1, r%iter
        write (u, '(f10.2)', advance='no') r%hist_wall(it)
        if (it < r%iter) write (u, '(a)', advance='no') ', '
      end do
    end if
    write (u, '(a)') ']'
    if (last) then; write (u, '(a)') '  }'; else; write (u, '(a)') '  },'; end if
  end subroutine json_history

  !> Write self-describing DOS file header
  subroutine rep_write_dos_header(u, r, npoints, emin, emax)
    integer, intent(in) :: u
    type(rep_run_t), intent(in) :: r
    integer, intent(in) :: npoints
    real(dp), intent(in) :: emin, emax
    character(len=1), parameter :: lname(0:2) = ['s', 'p', 'd']
    integer :: col, p, l, s, ia, nl
    character(len=13) :: lab(2048)

    write (u, '(a)') '# ASR density of states'
    write (u, '(a,a,a,a,a,a,a)') '# run        : ', trim(r%title), '   (', trim(r%infile), ', git ', trim(r%git_rev), ')'
    if (trim(r%method) == 'kspace') then
      write (u, '(a,i0,a,f8.6,a)') '# route      : kspace, nk ', r%k_nk, ';  smearing ', r%k_smear, ' Ry'
    else
      write (u, '(a,a,a,i0,a,f8.6,a)') '# route      : recursion ', trim(r%route), ', levels ', r%nlevels, &
        ';  broadening eta ', r%eta, ' Ry (G at E + i eta)'
    end if
    write (u, '(a,f12.8,a)') '# E_F        : ', r%ef, ' Ry'
    write (u, '(a,i0,a,f10.6,a,f10.6,a)') '# mesh       : ', npoints, ' energies, ', emin, ' .. ', emax, ' Ry'
    write (u, '(a)') '# units      : E in Ry; DOS in states/Ry per atom of a component, or per site'
    if (r%nspin == 1) then
      write (u, '(a,i0,a)') '# spin       : nspin ', r%nspin, '; DOS columns are sums over both spins'
    else
      write (u, '(a,i0,a)') '# spin       : nspin ', r%nspin, '; spin polarised'
    end if

    ! column labels as two aligned header rows (column number, label) over the data: E is f12.6, every DOS column es14.6
    nl = 0
    call addl('E [Ry]')
    if (trim(r%method) == 'kspace') then
      do ia = 1, r%nat
        do s = 1, r%nspin
          do l = 0, 2
            if (r%nspin == 2) then
              call addl(trim(r%sites(ia)%species) // trim(itoa(ia)) // ' ' // lname(l) // ' ' // trim(spn(s)))
            else
              call addl(trim(r%sites(ia)%species) // trim(itoa(ia)) // ' ' // lname(l))
            end if
          end do
        end do
      end do
    else
      call addl('total')
      do p = 1, r%ncomp
        do l = 0, 2
          call addl(trim(r%comp(p)%label) // ' ' // lname(l))
        end do
      end do
      if (r%nspin == 2) then
        do s = 1, 2
          call addl('total ' // trim(spn(s)))
        end do
        do p = 1, r%ncomp
          do s = 1, 2
            do l = 0, 2
              call addl(trim(r%comp(p)%label) // ' ' // lname(l) // ' ' // trim(spn(s)))
            end do
          end do
        end do
      end if
    end if
    if (trim(r%method) == 'kspace') then
      write (u, '(a)') '# columns    : per atom (species and atom index), s p d, per spin channel'
    else if (r%nspin == 2) then
      write (u, '(a)') '# columns    : total = sum_p w_p N_p per site; component s p d per atom, both spins; then per spin'
    else
      write (u, '(a)') '# columns    : total = sum_p w_p N_p per site; component s p d per atom, both spins'
    end if
    call rep_label_rows(u, lab(1:nl), [12, (14, col=2, nl)])
  contains
    subroutine addl(t)
      character(len=*), intent(in) :: t
      nl = nl + 1
      lab(nl) = t
    end subroutine addl
    function spn(k) result(t)
      integer, intent(in) :: k
      character(len=4) :: t
      t = merge('up  ', 'down', k == 1)
    end function spn
  end subroutine rep_write_dos_header


  !> All warnings of the run: the ones the driver collected, then the failed or doubtful health checks.  The report's warning
  !> section, its status line and the JSON summary use this one list.
  subroutine collect_warnings(r, w)
    type(rep_run_t), intent(in) :: r
    character(len=128), allocatable, intent(out) :: w(:)
    character(len=128) :: buf(64)
    integer :: n, i
    n = 0
    if (allocated(r%warnings)) then
      do i = 1, size(r%warnings)
        if (len_trim(r%warnings(i)) > 0) call add(trim(r%warnings(i)))
      end do
    end if
    if (.not. r%converged) call add('[SCF] not converged after ' // trim(itoa(r%iter)) // ' iterations')
    if (r%nclamp > 0) call add('[health checks] E_nu held at its band window in the last iteration (' // &
                               trim(itoa(r%nclamp)) // ' channels): not a fixed point')
    if (r%nnoncausal > 0) call add('[health checks] Green function not causal at ' // trim(itoa(r%nnoncausal)) // ' of ' // &
                                   trim(itoa(r%nnode)) // ' contour node values')
    if (.not. r%below_ok) call add('[health checks] valence weight below the contour bottom (the charges miss it)')
    if (r%epi%on .and. .not. r%epi%below_ok) &
      call add('[epi] a path species has states below the contour bottom: the pair tables miss them')
    if (abs(r%qcell) > 1.0e-3_dp) call add('[health checks] cell charge residual above 1.0E-03 e per site')
    if (trim(r%method) /= 'kspace' .and. .not. r%range_ok) call add('[health checks] cluster_radius misses the nearest '// &
      'atom-atom bond: some atom hops only to empty spheres within the kept range (raise cluster_radius)')
    if (r%thermal_on .and. .not. r%t0_ok) call add('[health checks] thermal DOS depends on the recursion depth: E_tot at T = 0 '// &
                                                   'is unreliable (raise fermi_kt or the steps)')
    if (r%chain_alpha >= 0.0_dp .and. r%chain_alpha < 4.5_dp) call add('[health checks] chains do not resolve the lowest '// &
      'Matsubara node: 2 m ln(rho) = ' // trim(ftoa(r%chain_alpha, 2)) // ' < 4.5 (raise the steps or fermi_kt)')
    if (r%depth_checked .and. .not. r%charge_depth_ok) &
      call add('[health checks] a net charge or moment depends on the chain depth by more than 1.0E-03')
    if (r%nchain_cap > 0 .and. .not. cap_harmless(r)) call add('[health checks] ' // trim(itoa(int(r%nchain_cap))) // ' of ' // &
      trim(itoa(int(r%nchain))) // ' chains reached recursion_steps without meeting chain_tol')
    if (trim(r%method) == 'kspace' .and. abs(r%eband - r%sumev) > 1.0e-5_dp) &
      call add('[health checks] band energy from the moments differs from the eigenvalue sum')
    allocate (w(n))
    w = buf(1:n)
  contains
    subroutine add(t)
      character(len=*), intent(in) :: t
      if (n < size(buf)) then
        n = n + 1; buf(n) = t
      end if
    end subroutine add
  end subroutine collect_warnings

  !> Compiler flags without the per-file parts of compiler_options() (-c, -o file, -I dir, module directories, file names)
  !> and without repeated flags.
  function clean_flags(opts) result(out)
    character(len=*), intent(in) :: opts
    character(len=len(opts)) :: out
    character(len=512) :: tok
    integer :: p, q, n
    logical :: skipnext
    out = ''; skipnext = .false.
    n = len_trim(opts); p = 1
    do while (p <= n)
      do while (p <= n .and. opts(p:p) == ' '); p = p + 1; end do
      if (p > n) exit
      q = p
      do while (q <= n .and. opts(q:q) /= ' '); q = q + 1; end do
      tok = opts(p:q - 1); p = q
      if (skipnext) then
        skipnext = .false.; cycle
      end if
      select case (trim(tok))
      case ('-c')
        cycle
      case ('-o', '-module', '-J', '-I')
        skipnext = .true.; cycle
      end select
      ! file names and directories (sources, objects, module paths); a plain word is an option value ('-warn all')
      if (index(tok, '/') > 0 .or. ends(tok, '.f90') .or. ends(tok, '.F90') .or. ends(tok, '.o') .or. ends(tok, '.mod')) cycle
      if (tok(1:2) == '-I' .or. tok(1:2) == '-J' .or. index(tok, '-module=') == 1) cycle
      if (tok(1:1) == '-' .and. index(' ' // trim(out) // ' ', ' ' // trim(tok) // ' ') > 0) cycle
      out = trim(out) // ' ' // trim(tok)
    end do
    out = adjustl(out)
  contains
    logical function ends(t, suf)
      character(len=*), intent(in) :: t, suf
      integer :: n
      n = len_trim(t)
      ends = n >= len(suf)
      if (ends) ends = t(n - len(suf) + 1:n) == suf
    end function ends
  end function clean_flags

  !> date_and_time strings (ccyymmdd, hhmmss.sss) as 'ccyy-mm-dd hh:mm:ss'
  function fmt_dt(d, t) result(s)
    character(len=*), intent(in) :: d, t
    character(len=19) :: s
    s = ''
    if (len_trim(d) < 8 .or. len_trim(t) < 6) return
    s = d(1:4) // '-' // d(5:6) // '-' // d(7:8) // ' ' // t(1:2) // ':' // t(3:4) // ':' // t(5:6)
  end function fmt_dt

  !> absolute path of the working directory: workdir if absolute, else $PWD joined with it
  function abs_dir(workdir) result(s)
    character(len=*), intent(in) :: workdir
    character(len=1024) :: s
    character(len=1024) :: pwd
    integer :: st
    if (len_trim(workdir) > 0) then
      if (workdir(1:1) == '/') then
        s = workdir; return
      end if
    end if
    call get_environment_variable('PWD', pwd, status=st)
    if (st /= 0 .or. len_trim(pwd) == 0) pwd = '.'
    if (len_trim(workdir) == 0 .or. trim(workdir) == '.' .or. trim(workdir) == './') then
      s = pwd
    else if (workdir(1:2) == './') then
      s = trim(pwd) // '/' // workdir(3:)
    else
      s = trim(pwd) // '/' // workdir
    end if
  end function abs_dir

  !> s left-justified in a field of width w (cut when longer)
  function lj(s, w) result(r)
    character(len=*), intent(in) :: s
    integer, intent(in) :: w
    character(len=w) :: r
    r = s
  end function lj

  !> s (trimmed) right-justified in a field of width w; a longer string keeps its first w characters
  function rj(s, w) result(r)
    character(len=*), intent(in) :: s
    integer, intent(in) :: w
    character(len=w) :: r
    integer :: n
    n = len_trim(s)
    if (n >= w) then
      r = s(1:w)
    else
      r = repeat(' ', w - n) // s(1:n)
    end if
  end function rj

  !> x with values that print as zero at dec decimals set to +0 (no '-0.00000' in tables)
  elemental function nz(x, dec) result(y)
    real(dp), intent(in) :: x
    integer, intent(in) :: dec
    real(dp) :: y
    y = x
    if (abs(x) < 0.5_dp * 10.0_dp**(-dec)) y = 0.0_dp
  end function nz

  !> x in es format with d decimals, left-justified (es8.1 for d = 1)
  function esf(x, d) result(s)
    real(dp), intent(in) :: x
    integer, intent(in) :: d
    character(len=24) :: s
    character(len=16) :: f
    write (f, '(a,i0,a,i0,a)') '(es', d + 8, '.', d, ')'
    write (s, f) x
    s = adjustl(s)
  end function esf

  !> JSON string body: backslash and double quote escaped
  function json_escape(t) result(s)
    character(len=*), intent(in) :: t
    character(len=2 * len(t)) :: s
    integer :: i, k
    s = ''; k = 0
    do i = 1, len_trim(t)
      if (t(i:i) == '"' .or. t(i:i) == '\') then
        k = k + 1; s(k:k) = '\'
      end if
      k = k + 1; s(k:k) = t(i:i)
    end do
  end function json_escape

  function i8toa(i) result(s)
    integer(i8), intent(in) :: i
    character(len=24) :: s
    write (s, '(i0)') i
    s = adjustl(s)
  end function i8toa

  !> Two aligned comment rows over the columns of a data file: column numbers, then labels.  w(i) is the field width of
  !> column i in the data rows; the first field loses one column to the '#'.  numpy.loadtxt and gnuplot skip both rows.
  subroutine rep_label_rows(u, labels, w)
    integer, intent(in) :: u
    character(len=*), intent(in) :: labels(:)
    integer, intent(in) :: w(:)
    character(len=:), allocatable :: hnum, hlab
    integer :: i
    hnum = '#' // rj(trim(itoa(1)), w(1) - 1)
    hlab = '#' // rj(labels(1), w(1) - 1)
    do i = 2, size(labels)
      hnum = hnum // rj(trim(itoa(i)), w(i))
      hlab = hlab // ' ' // rj(labels(i), w(i) - 1)          ! at least one blank between labels
    end do
    write (u, '(a)') hnum
    write (u, '(a)') hlab
  end subroutine rep_label_rows

  !> Bloch spectral function: path, mesh, chains and the built-in checks of asr_spectral
  !> Section: effective pair interactions (asr_epi).  Per pair type the table U(c, s) (band, screened Coulomb, total) and,
  !> on one sublattice, the exchange interactions V(p, q) with the asymmetry of the band U as the error measure.
  subroutine rep_epi(u, r)
    integer, intent(in) :: u
    type(rep_run_t), intent(in) :: r
    character(len=256) :: line
    real(dp), allocatable :: ut(:, :)
    integer :: i, c, s, n1, n2
    call rep_section(u, 'effective pair interactions')
    if (.not. allocated(r%epi%pair)) return
    if (size(r%epi%pair) == 0) then
      call wline(u, ' none: every sublattice of the requested shells holds one species'); return
    end if
    call write_wrapped(u, '', 'U(c, s) = Omega(c, s) - Omega(c0, s) - Omega(c, s0) + Omega(c0, s0): species c on the ' // &
      'origin, s on the partner, c0 and s0 the first species of the two sublattices; every other site is averaged ' // &
      '(uncorrelated medium).', '')
    call write_wrapped(u, '', 'band: frozen potentials, thermodynamic integration over the species of the origin.  ' // &
      'screened Coulomb: W(R) db_c db_s of the charge-excess model, db the drive deviations.', '')
    call write_wrapped(u, '', 'One sublattice: V(p, q) = U(p,p) + U(q,q) - U(p,q) - U(q,p); V > 0 favours unlike ' // &
      'neighbours (ordering).  SRO energy per site: sum over shells of (z / 2) sum_{p<q} x_p x_q V(p, q) alpha(p, q).', '')
    call kv(u, 'path points', trim(itoa(r%epi%nlam)) // merge(' (midpoint rule: a survey; check with 2)', &
                                                              '                                        ', r%epi%nlam == 1))
    call kv(u, 'weight below bottom', trim(esf(r%epi%wbelow, 2)) // ' e (largest over the path; must vanish)')
    if (r%epi%eblock > 0) call kv(u, 'energy_block', trim(itoa(r%epi%eblock)) // ' (pair chains in blocks of energies)')
    if (r%epi%sym) call kv(u, 'symmetric', 'true: U(c, s) for s >= c only, U(s, c) = U(c, s) (no error measure)')
    if (r%epi%corr) call kv(u, 'medium', 'correlated (rank 1): the sites around the pair have the short-range order of the input; ' // &
      'metric eigenvalues ' // trim(ftoa(r%epi%corr_lmin, 4)) // ' to ' // trim(ftoa(r%epi%corr_lmax, 4)))
    if (r%epi%dmu) then
      call kv(u, 'mu_derivative', 'dU_band/dmu (mRy per mRy) on the thermal window; thermal DOS ' // &
        trim(ftoa(r%epi%dos_t, 4)) // ' /site/Ry')
      call write_wrapped(u, '', 'Fermi-level shift of a state with short-range order alpha, at fixed electron count: ' // &
        'Delta mu = -(1/D_T) sum over pair types of m sum_{c,s} x_c y_s alpha(c,s) dU(c,s)/dmu, m the pairs per site ' // &
        '(asr_epi).  Then U(alpha) = U + dU/dmu Delta mu at fixed mu of the medium.', '')
    end if
    if (.not. r%epi%below_ok) call wline(u, ' WARNING: a path species has states below the contour bottom')
    do i = 1, size(r%epi%pair)
      associate (t => r%epi%pair(i))
        n1 = size(t%uband, 1); n2 = size(t%uband, 2)
        ut = t%uband + t%ues
        call wline(u, '')
        if (maxval(abs(2.0_dp * t%rvec - real(t%vec, dp))) < 1.0e-6_dp) then
          write (line, '(a,a,a,a,a,i0,a,3i3,a,f9.5,a)') ' pair ', trim(t%sub1), ' - ', trim(t%sub2), '   shell ', t%shell, &
            '   vector (a/2)', t%vec, '   R = ', t%dist, ' Bohr'
        else
          write (line, '(a,a,a,a,a,i0,a,3f7.3,a,f9.5,a)') ' pair ', trim(t%sub1), ' - ', trim(t%sub2), '   shell ', t%shell, &
            '   vector (a)', t%rvec, '   R = ', t%dist, ' Bohr'
        end if
        call wline(u, line)
        write (line, '(a,i0,a,i0,a,i0,a,a,a,a,a)') '   sites ', t%mult, '   group order ', t%nop, '   nodes ', t%nodes, &
          '   X1 mismatch ', trim(esf(t%tail, 1)), '   W(R) ', trim(ftoa(t%wr, 5)), ' Ry/e^2'
        call wline(u, line)
        line = '   ' // lj('U (mRy)', 17) // lj('o \ p', 6)
        do s = 1, n2; line = line(1:len_trim(line)) // rj(t%spec2(s), 10); end do
        call wline(u, line)
        call urows('band', t%uband)
        call urows('screened Coulomb', t%ues)
        call urows('total', ut)
        if (allocated(t%dudmu)) call urows('dU band/dmu', t%dudmu, 1.0_dp)
        if (trim(t%sub1) == trim(t%sub2) .and. n1 == n2) then
          call wline(u, '   V(p, q) (mRy)          band   screened      total  |U(p,q)-U(q,p)| band')
          do c = 1, n1
            do s = c + 1, n1
              write (line, '(5x,a4,a,a4,3f11.4)') t%spec1(c), ' - ', t%spec1(s), 1.0e3_dp * vx(t%uband, c, s), &
                1.0e3_dp * vx(t%ues, c, s), 1.0e3_dp * vx(ut, c, s)
              if (c > 1 .and. .not. r%epi%sym) line = line(1:len_trim(line)) // '   ' // &
                trim(esf(1.0e3_dp * abs(t%uband(c, s) - t%uband(s, c)), 2))
              call wline(u, line)
            end do
          end do
        end if
      end associate
    end do
    call wline(u, '')
    call write_wrapped(u, '', 'U(p, q) and U(q, p) come from different chains (path site and frozen site interchanged).  ' // &
      'Their difference measures the error of the chains and of the path quadrature.  It exists for pairs of two species ' // &
      'other than the reference species only (three or more species on the sublattice).', '')
  contains
    subroutine urows(tag, a, scale)
      character(len=*), intent(in) :: tag
      real(dp), intent(in) :: a(:, :)
      real(dp), intent(in), optional :: scale
      integer :: k, j
      real(dp) :: sc
      character(len=256) :: ln
      sc = 1.0e3_dp; if (present(scale)) sc = scale
      do k = 1, size(a, 1)
        ln = '   ' // lj(tag, 17) // lj(r%epi%pair(i)%spec1(k), 6)
        do j = 1, size(a, 2)
          write (ln(len_trim(ln) + 1:), '(f10.4)') nz(sc * a(k, j), 4)
        end do
        call wline(u, ln)
      end do
    end subroutine urows
    pure real(dp) function vx(a, p, q)
      real(dp), intent(in) :: a(:, :)
      integer, intent(in) :: p, q
      vx = a(p, p) + a(q, q) - a(p, q) - a(q, p)
    end function vx
  end subroutine rep_epi

  !> JSON block "epi": the pair tables in Ry, as written to the [epi] file
  subroutine json_epi(u, e)
    integer, intent(in) :: u
    type(rep_epi_t), intent(in) :: e
    integer :: i, n
    write (u, '(a)') '  "epi": {'
    write (u, '(a,a,a)') '    "medium": "', trim(merge('correlated', 'random    ', e%corr)), '",'
    write (u, '(a,a,a)') '    "file": "', trim(json_escape(e%file)), '",'
    write (u, '(a,i0,a,a,a,i0,a)') '    "lambda_points": ', e%nlam, ', "symmetric": ', trim(merge('true ', 'false', e%sym)), &
      ', "energy_block": ', e%eblock, ','
    write (u, '(a,es24.16,a)') '    "wbelow_e": ', e%wbelow, ','
    write (u, '(a,a,a,es24.16,a)') '    "mu_derivative": ', trim(merge('true ', 'false', e%dmu)), ', "thermal_dos_per_ry": ', &
      e%dos_t, ','
    n = 0
    if (allocated(e%pair)) n = size(e%pair)
    if (n == 0) then
      write (u, '(a)') '    "pairs": []'
    else
      write (u, '(a)') '    "pairs": ['
      do i = 1, n
        associate (t => e%pair(i))
          write (u, '(a)') '      {'
          write (u, '(a,a,a,a,a)') '        "sublattices": ["', trim(json_escape(t%sub1)), '", "', trim(json_escape(t%sub2)), '"],'
          if (maxval(abs(2.0_dp * t%rvec - real(t%vec, dp))) < 1.0e-6_dp) then
            write (u, '(a,i0,a,i0,a,i0,a,i0,a)') '        "shell": ', t%shell, ', "vector_half_alat": [', t%vec(1), ', ', &
              t%vec(2), ', ', t%vec(3), '],'
          else
            write (u, '(a,i0,a,es24.16,a,es24.16,a,es24.16,a)') '        "shell": ', t%shell, ', "vector_alat": [', &
              t%rvec(1), ', ', t%rvec(2), ', ', t%rvec(3), '],'
          end if
          write (u, '(a,es24.16,a,i0,a)') '        "distance_bohr": ', t%dist, ', "multiplicity": ', t%mult, ','
          write (u, '(a,i0,a,i0,a)') '        "group_order": ', t%nop, ', "nodes": ', t%nodes, ','
          write (u, '(a,es24.16,a,es24.16,a)') '        "x1_mismatch": ', t%tail, ', "kernel_ry": ', t%wr, ','
          write (u, '(a,a,a)') '        "species_origin": [', slist(t%spec1), '],'
          write (u, '(a,a,a)') '        "species_partner": [', slist(t%spec2), '],'
          call mat('u_band_ry', t%uband, ',')
          if (allocated(t%dudmu)) then
            call mat('u_es_ry', t%ues, ',')
            call mat('du_band_dmu', t%dudmu, '')
          else
            call mat('u_es_ry', t%ues, '')
          end if
          write (u, '(a,a)') '      }', trim(merge(',', ' ', i < n))
        end associate
      end do
      write (u, '(a)') '    ]'
    end if
    write (u, '(a)') '  },'
  contains
    function slist(v) result(o)
      character(len=*), intent(in) :: v(:)
      character(len=:), allocatable :: o
      integer :: k
      o = ''
      do k = 1, size(v)
        o = o // '"' // trim(json_escape(v(k))) // '"'
        if (k < size(v)) o = o // ', '
      end do
    end function slist
    subroutine mat(key, a, tail)
      character(len=*), intent(in) :: key, tail
      real(dp), intent(in) :: a(:, :)
      character(len=24) :: x
      character(len=:), allocatable :: ln
      integer :: k, j
      write (u, '(a,a,a)') '        "', key, '": ['
      do k = 1, size(a, 1)
        ln = '          ['
        do j = 1, size(a, 2)
          write (x, '(es24.16)') a(k, j)
          ln = ln // trim(adjustl(x))
          if (j < size(a, 2)) ln = ln // ', '
        end do
        ln = ln // ']'
        if (k < size(a, 1)) ln = ln // ','
        write (u, '(a)') ln
      end do
      write (u, '(a,a)') '        ]', tail
    end subroutine mat
  end subroutine json_epi

  subroutine rep_spectral(u, r)
    integer, intent(in) :: u
    type(rep_run_t), intent(in) :: r
    character(len=1024) :: path
    character(len=256) :: line
    character(len=16) :: b1, b2
    integer :: i, j, n
    integer, allocatable :: ord(:)

    call rep_section(u, 'Bloch spectral function')
    call kv(u, 'method', 'A(k, E) unfolded on the graph lattice, route ' // trim(merge('ed3', 'edc', r%spec%ed3)))
    path = ''
    if (allocated(r%spec%clabel)) then
      do i = 1, size(r%spec%clabel)
        if (i > 1) path = trim(path) // ' -'
        path = trim(path) // ' ' // trim(r%spec%clabel(i)) // ' (' // trim(ftoa(r%spec%cdist(i), 4)) // ')'
      end do
    end if
    call write_wrapped(u, ' ' // lj('k path (distance)', 19) // ':', trim(path), repeat(' ', 22))
    call kv(u, 'k units', 'Cartesian, 2 pi / a;  ' // trim(itoa(r%spec%nk)) // ' k points')
    call kv(u, 'energies', trim(itoa(r%spec%ne)) // ' from ' // trim(ftoa(r%spec%emin, 4)) // ' to ' // &
            trim(ftoa(r%spec%emax, 4)) // ' Ry;  eta ' // trim(ftoa(r%spec%eta, 4)) // ' Ry')
    call kv(u, 'chains', trim(itoa(r%spec%nsteps)) // ' steps;  ' // trim(itoa(r%spec%nt)) // ' target sites within rmax ' // &
            trim(ftoa(r%spec%rmax, 3)) // ' alat')
    if (trim(r%spec%window) == 'sharp') then
      call kv(u, 'Fourier window', 'sharp (w = 1 up to rmax; rings, A can be negative)')
    else
      call kv(u, 'Fourier window', 'ball, w = (1 - R/rmax)^2 (1 + R/(2 rmax));  A >= 0 for exact G')
    end if
    if (allocated(r%spec%nodes)) then
      line = ''
      do i = 1, size(r%spec%nodes)
        line = trim(line) // ' ' // trim(itoa(r%spec%nodes(i)))
      end do
      call kv(u, 'nodes / origin', trim(adjustl(line)) // '  (D2h-reduced)')
    end if
    call kv(u, 'graph distance', 'largest target ' // trim(itoa(r%spec%maxhop)) // ';  interior of the node set ' // &
            trim(itoa(r%spec%hoplim)))
    call wline(u, '')
    call wline(u, ' ' // lj('check', 44) // '  ' // lj('value', 20) // '  ' // lj('limit', 12) // '  status')
    call wline(u, ' ' // repeat('-', 87))
    call wcheck(u, 'reciprocity defect (two origins, averaged)', trim(esf(r%spec%rdef, 1)), '-', 'info')
    call wcheck(u, 'chains cut 4 steps earlier: off- / on-site', trim(esf(r%spec%spread, 1)) // ' / ' // &
                trim(esf(r%spec%spread0, 1)), '-', 'info')
    call wcheck(u, 'points with A < 0;  min A / max A', trim(itoa(r%spec%nneg)) // ';  ' // trim(esf(r%spec%amin, 1)), '-', 'info')
    if (allocated(r%spec%sumrule)) then
      n = size(r%spec%sumrule, 1)
      do i = 1, n
        write (b1, '(f8.3)') r%spec%sumrule(i, 1)
        write (b2, '(f8.3)') r%spec%sumrule(i, size(r%spec%sumrule, 2))
        call wcheck(u, 'integral of A, first / last k, spin ' // trim(itoa(i)), trim(adjustl(b1)) // ' / ' // trim(adjustl(b2)), &
                    '<= 9', 'info')
      end do
    end if
    if (allocated(r%spec%rsh) .and. allocated(r%spec%decay)) then
      call wline(u, '')
      call wline(u, ' decay of the off-site Green function with distance')
      n = min(size(r%spec%rsh), size(r%spec%decay))
      allocate (ord(n)); ord = [(i, i=1, n)]
      do i = 2, n                                     ! shells in order of distance (insertion sort, few shells)
        j = i
        do while (j > 1)
          if (r%spec%rsh(ord(j - 1)) <= r%spec%rsh(ord(j))) exit
          ord([j - 1, j]) = ord([j, j - 1]); j = j - 1
        end do
      end do
      do i = 1, n, 6
        line = '   shell radius [alat]   '
        call row(r%spec%rsh(ord(i:min(n, i + 5))), '(f10.3)')
        call wline(u, line)
        line = '   max|Im G| / on-site   '
        call row(r%spec%decay(ord(i:min(n, i + 5))), '(f10.4)')
        call wline(u, line)
      end do
    end if
  contains
    subroutine row(x, f)
      real(dp), intent(in) :: x(:)
      character(len=*), intent(in) :: f
      integer :: j
      character(len=16) :: b
      do j = 1, size(x)
        write (b, f) x(j); line = line(1:25 + (j - 1) * 10) // b(1:10)
      end do
    end subroutine row
  end subroutine rep_spectral

  !> one key-value line: key left-justified in 19 columns, then ': ' and the value (the banner's layout)
  subroutine kv(u, key, val)
    integer, intent(in) :: u
    character(len=*), intent(in) :: key, val
    call wline(u, ' ' // lj(key, 19) // ': ' // trim(val))
  end subroutine kv

  ! Helper: integer to string
  function itoa(i) result(s)
    integer, intent(in) :: i
    character(len=16) :: s
    write (s, '(i0)') i
    s = adjustl(s)
  end function itoa

  ! Helper: float to string
  function ftoa(x, dec) result(s)
    real(dp), intent(in) :: x
    integer, intent(in) :: dec
    character(len=24) :: s
    character(len=16) :: fmt
    write (fmt, '(a,i0,a)') '(f16.', dec, ')'
    write (s, fmt) x
    s = adjustl(s)
  end function ftoa

end module asr_report
