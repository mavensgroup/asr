!> The one input format (asr_driver): method selection, strict keys, the removed kind key, and the k-space cell of an ordered
!> decorated structure (primitive reduction by the centering translations, one class per sublattice, B2 sphere ratio).
program test_run_input
  use asr_kinds, only: dp
  use asr_driver
  use asr_testing
  implicit none
  type(run_input_t) :: inp
  character(len=:), allocatable :: msg
  integer :: u
  character(len=*), parameter :: f = 'build/test_run_input_tmp.toml'
  character(len=1), parameter :: nl = new_line('a')
  character(len=*), parameter :: fe = '[[species]]'//nl//'symbol = "Fe"'//nl//'z = 26'//nl//'nval = 8'//nl// &
                                      'occupations = [2.0, 6.0]'//nl
  character(len=*), parameter :: co = '[[species]]'//nl//'symbol = "Co"'//nl//'z = 27'//nl//'nval = 9'//nl// &
                                      'occupations = [2.0, 7.0]'//nl
  character(len=*), parameter :: al = '[[species]]'//nl//'symbol = "Al"'//nl//'z = 13'//nl//'nval = 3'//nl// &
                                      'konfig = [3, 3, 3, 4]'//nl//'occupations = [2.0, 0.0]'//nl
  character(len=*), parameter :: bccfe = '[structure]'//nl//'lattice = "bcc"'//nl//'alat = 2.8665'//nl//'centering = "I"'//nl// &
                                         fe//'[[sublattice]]'//nl//'name = "a"'//nl//'positions = [[0.0, 0.0, 0.0]]'//nl// &
                                         'species = ["Fe"]'//nl
  character(len=*), parameter :: b2 = '[structure]'//nl//'lattice = "bcc"'//nl//'alat = 2.857'//nl//fe//co// &
                                      '[[sublattice]]'//nl//'name = "a"'//nl//'positions = [[0.0, 0.0, 0.0]]'//nl//'species = ["Co"]'//nl// &
                                      '[[sublattice]]'//nl//'name = "b"'//nl//'positions = [[0.5, 0.5, 0.5]]'//nl//'species = ["Fe"]'//nl
  character(len=*), parameter :: alloy = '[structure]'//nl//'lattice = "bcc"'//nl//'alat = 2.8665'//nl//'centering = "I"'//nl// &
                                         fe//co//'[[sublattice]]'//nl//'name = "a"'//nl//'positions = [[0.0, 0.0, 0.0]]'//nl// &
                                         'species = ["Fe", "Co"]'//nl//'concentrations = [0.75, 0.25]'//nl
  character(len=*), parameter :: l21 = '[structure]'//nl//'lattice = "bcc"'//nl//'alat = 2.8635'//nl//'period = 2'//nl// &
                                       'centering = "F"'//nl//co//fe//al// &
                                       '[[sublattice]]'//nl//'name = "8c"'//nl//'positions = [[0.25, 0.25, 0.25], [0.75, 0.75, 0.75]]'//nl// &
                                       'species = ["Co"]'//nl// &
                                       '[[sublattice]]'//nl//'name = "4a"'//nl//'positions = [[0.0, 0.0, 0.0]]'//nl//'species = ["Al"]'//nl// &
                                       '[[sublattice]]'//nl//'name = "4b"'//nl//'positions = [[0.5, 0.5, 0.5]]'//nl//'species = ["Fe"]'//nl
  character(len=*), parameter :: kspace = '[calculation]'//nl//'method = "kspace"'//nl

  print '(a)', 'test_run_input'
  call put(bccfe)
  call read_run_input(f, inp, msg)
  call check(len(msg) == 0, 'pure bcc Fe accepted')
  call check(inp%method == 'asr' .and. inp%ci%dec%ncls == 1 .and. inp%ci%dec%nsite == 2, 'method defaults to asr; bcc graph, 2 sites')
  call check(inp%ci%tol == 1.0e-5_dp .and. inp%ci%nlevels == 4 .and. inp%ci%ed_tail == 'hull', 'asr defaults filled')

  call put('[calculation]'//nl//'kind = "lmto"'//nl//bccfe)
  call read_run_input(f, inp, msg)
  call check(index(msg, 'kind is no longer read') > 0, 'old kind key rejected with a pointer to method')
  call put(bccfe//'[asr]'//nl//'levls = 3'//nl)
  call read_run_input(f, inp, msg)
  call check(index(msg, 'unknown key') > 0, 'typo in [asr] rejected')
  call put(bccfe//'[scf]'//nl//'zeta0 = 1.5'//nl)
  call read_run_input(f, inp, msg)
  call check(index(msg, 'zeta0') > 0, '[scf] zeta0 outside [-1, 1] rejected')
  call put(bccfe//'[scf]'//nl//'mix_metric = "valence"'//nl//'step_limit = "norm"'//nl//'converge_enu = true'//nl)
  call read_run_input(f, inp, msg)
  call check(len(msg) == 0 .and. inp%ci%mix_metric == 'valence' .and. inp%ci%step_limit == 'norm' .and. inp%ci%converge_enu, &
             '[scf] mix_metric, step_limit, converge_enu read')
  call put(bccfe//'[scf]'//nl//'mix_metric = "flat"'//nl)
  call read_run_input(f, inp, msg)
  call check(index(msg, 'mix_metric') > 0, '[scf] unknown mix_metric rejected')
  call put(bccfe//'[scf]'//nl//'step_limit = "rms"'//nl)
  call read_run_input(f, inp, msg)
  call check(index(msg, 'step_limit') > 0, '[scf] unknown step_limit rejected')
  call put('[structure]'//nl//'lattice = "bcc"'//nl//'alat = 2.8665'//nl//'centering = "I"'//nl//fe//'spin_sign = 0'//nl// &
           '[[sublattice]]'//nl//'name = "a"'//nl//'positions = [[0.0, 0.0, 0.0]]'//nl//'species = ["Fe"]'//nl)
  call read_run_input(f, inp, msg)
  call check(len(msg) == 0 .and. inp%species(1)%spin_sign == 0.0_dp, 'species spin_sign = 0 read as an unpolarised start')
  ! [spectral]
  call put(bccfe//'[spectral]'//nl//'kpath = [[0, 0, 0], [1, 0, 0]]'//nl//'labels = ["G", "H"]'//nl//'npoints = 11'//nl)
  call read_run_input(f, inp, msg)
  call check(len(msg) == 0 .and. inp%ci%spectral%on .and. size(inp%ci%spectral%kpts, 2) == 2 .and. inp%ci%spectral%ne == 11 &
             .and. inp%ci%spectral%labels(2) == 'H' .and. inp%spec_file == 'spectral.dat' .and. inp%ci%spectral%rmax == 2.0_dp, &
             '[spectral] accepted with its defaults (rmax 2, file spectral.dat)')
  call put(bccfe//'[asr]'//nl//'route = "ed3"'//nl//'[spectral]'//nl//'kpath = [[0, 0, 0], [1, 0, 0]]'//nl)
  call read_run_input(f, inp, msg)
  call check(len(msg) == 0 .and. inp%ci%spectral%on .and. trim(inp%ci%route) == 'ed3', '[spectral] with route = ed3 accepted')
  call put(bccfe//'[spectral]'//nl//'kpath = [[0, 0, 0]]'//nl)
  call read_run_input(f, inp, msg)
  call check(index(msg, 'at least two points') > 0, '[spectral] kpath with one point rejected')
  call put(bccfe//'[spectral]'//nl//'kpath = [[0, 0, 0], [1, 0, 0]]'//nl//'labels = ["G"]'//nl)
  call read_run_input(f, inp, msg)
  call check(index(msg, 'one label per kpath point') > 0, '[spectral] labels of the wrong length rejected')
  call put(bccfe//'[asr]'//nl//'supercell = 4'//nl//'[spectral]'//nl//'kpath = [[0, 0, 0], [1, 0, 0]]'//nl//'rmax = 2.0'//nl)
  call read_run_input(f, inp, msg)
  call check(len(msg) == 0, 'an old input with [asr] supercell is still read (the key is ignored; the cluster holds rmax)')
  call put(kspace//bccfe//'[spectral]'//nl//'kpath = [[0, 0, 0], [1, 0, 0]]'//nl)
  call read_run_input(f, inp, msg)
  call check(index(msg, '[spectral] is read with method = "asr" only') > 0, '[spectral] with method = kspace rejected')
  ! [epi]
  call put(bccfe//'[epi]'//nl//'shells = 2'//nl//'lambda_points = 6'//nl//'file = "pairs.toml"'//nl//'symmetric = true'//nl// &
           'mu_derivative = true'//nl)
  call read_run_input(f, inp, msg)
  call check(len(msg) == 0 .and. inp%ci%epi_shells == 2 .and. inp%ci%epi_nlam == 6 .and. inp%epi_file == 'pairs.toml' &
             .and. inp%ci%epi_sym .and. inp%ci%epi_dmu, '[epi] read')
  call put(bccfe//'[asr]'//nl//'fermi_kt = 0.0'//nl//'[epi]'//nl//'shells = 1'//nl//'mu_derivative = true'//nl)
  call read_run_input(f, inp, msg)
  call check(index(msg, 'mu_derivative needs [asr] fermi_kt > 0') > 0, '[epi] mu_derivative without a Fermi temperature rejected')
  ! [epi] medium and [[epi.sro]]
  call put(alloy//'[epi]'//nl//'shells = 1'//nl//'medium = "correlated"'//nl//'[[epi.sro]]'//nl//'pairs = [["Fe", "Co", -0.2]]'//nl// &
           '[[epi.sro]]'//nl//'shell = 3'//nl//'pairs = [["Co", "Fe", 0.1]]'//nl)
  call read_run_input(f, inp, msg)
  call check(len(msg) == 0 .and. inp%ci%epi_corr .and. .not. inp%ci%sro, '[epi] correlated medium with two shells of [[epi.sro]] read')
  if (len(msg) == 0) then
    call check(inp%ci%epi_given(1, 1, 1) .and. inp%ci%epi_given(1, 1, 3) .and. count(inp%ci%epi_given) == 2, '[[epi.sro]]: shells 1 and 3 given')
    call check(abs(inp%ci%epi_cond(1, 2, 1, 1, 1) - 0.25_dp * 1.2_dp) < 1.0e-14_dp .and. &
               abs(inp%ci%epi_cond(1, 2, 1, 1, 2) - 0.25_dp) < 1.0e-14_dp .and. &
               abs(inp%ci%epi_cond(1, 2, 1, 1, 3) - 0.25_dp * 0.9_dp) < 1.0e-14_dp, '[[epi.sro]]: conditional probabilities of every shell')
  end if
  call put(alloy//'[[sro]]'//nl//'pairs = [["Fe", "Co", -0.2]]'//nl//'[epi]'//nl//'shells = 1'//nl//'medium = "correlated"'//nl)
  call read_run_input(f, inp, msg)
  call check(len(msg) == 0 .and. inp%ci%epi_corr .and. size(inp%ci%epi_cond, 5) == 1, '[epi] correlated medium from [[sro]]')
  call put(alloy//'[epi]'//nl//'shells = 1'//nl//'medium = "correlated"'//nl)
  call read_run_input(f, inp, msg)
  call check(index(msg, 'needs [[epi.sro]] or [[sro]]') > 0, '[epi] correlated medium without correlations rejected')
  call put(alloy//'[epi]'//nl//'shells = 1'//nl//'[[epi.sro]]'//nl//'pairs = [["Fe", "Co", -0.2]]'//nl)
  call read_run_input(f, inp, msg)
  call check(index(msg, 'needs [epi] medium = "correlated"') > 0, '[[epi.sro]] with the random medium rejected')
  call put(alloy//'[asr]'//nl//'rank = 2'//nl//'[epi]'//nl//'shells = 1'//nl//'medium = "correlated"'//nl//'[[epi.sro]]'//nl// &
           'pairs = [["Fe", "Co", -0.2]]'//nl)
  call read_run_input(f, inp, msg)
  call check(index(msg, 'needs [asr] rank = 1') > 0, '[epi] correlated medium with rank 2 rejected')
  call put(bccfe)
  call read_run_input(f, inp, msg)
  call check(.not. inp%ci%epi_corr, '[epi] default: random medium')
  call put(alloy//'[epi]'//nl//'medium = "correlated"'//nl//'medium_tol = 1.0e-4'//nl//'[[epi.sro]]'//nl//'pairs = [["Fe", "Co", -0.2]]'//nl)
  call read_run_input(f, inp, msg)
  call check(len(msg) == 0 .and. inp%ci%epi_corr_tol == 1.0e-4_dp, '[epi] medium_tol read')
  call check(inp%ci%epi_eblock == inp%ci%eblock, '[epi] energy_block: default of [asr]')
  call put(alloy//'[epi]'//nl//'energy_block = 8'//nl)
  call read_run_input(f, inp, msg)
  call check(len(msg) == 0 .and. inp%ci%epi_eblock == 8 .and. inp%ci%eblock == 0, '[epi] energy_block read, [asr] unchanged')
  call put(bccfe)
  call read_run_input(f, inp, msg)
  call check(inp%ci%epi_shells == 0 .and. inp%ci%epi_nlam == 4 .and. inp%epi_file == 'epi.toml' .and. .not. inp%ci%epi_sym &
             .and. .not. inp%ci%epi_dmu, '[epi] defaults: off, 4 path points, both halves of the table, no dU/dmu')
  call put(bccfe//'[epi]'//nl//'shels = 2'//nl)
  call read_run_input(f, inp, msg)
  call check(index(msg, 'unknown key') > 0, 'typo in [epi] rejected')
  call put(bccfe//'[asr]'//nl//'route = "ed3"'//nl//'[epi]'//nl//'shells = 1'//nl)
  call read_run_input(f, inp, msg)
  call check(len(msg) == 0 .and. inp%ci%epi_shells == 1 .and. trim(inp%ci%route) == 'ed3', '[epi] with route ed3 accepted')
  call put(bccfe//'[asr]'//nl//'route = "ed3"'//nl//'chain_tol = 1.0e-6'//nl)
  call read_run_input(f, inp, msg)
  call check(len(msg) == 0 .and. abs(inp%ci%chain_tol - 1.0e-6_dp) < 1.0e-20_dp, 'chain_tol with route ed3 accepted')
  ! defaults of the chains: metric gamma, and 200 steps on route ed3 only; an explicit 0 still means levels
  call put(bccfe//'[asr]'//nl//'route = "ed3"'//nl//'levels = 3'//nl)
  call read_run_input(f, inp, msg)
  call check(len(msg) == 0 .and. inp%ci%nrec == 200 .and. trim(inp%ci%ed_metric) == 'gamma', 'route ed3: 200 steps, metric gamma by default')
  call put(bccfe//'[asr]'//nl//'route = "ed3"'//nl//'levels = 3'//nl//'recursion_steps = 0'//nl//'ed_metric = "central"'//nl)
  call read_run_input(f, inp, msg)
  call check(len(msg) == 0 .and. inp%ci%nrec == 0 .and. trim(inp%ci%ed_metric) == 'central', 'route ed3: explicit steps and metric kept')
  call put(bccfe//'[asr]'//nl//'levels = 3'//nl)
  call read_run_input(f, inp, msg)
  call check(len(msg) == 0 .and. trim(inp%ci%route) == 'edc' .and. inp%ci%nrec == 0, 'route edc: steps = levels by default, as before')
  call put(bccfe//'[asr]'//nl//'chain_tol = 1.0e-6'//nl)
  call read_run_input(f, inp, msg)
  call check(index(msg, 'chain_tol needs route = "ed3"') > 0, 'chain_tol with route edc rejected')
  call put(bccfe//'[asr]'//nl//'route = "ed3"'//nl//'chain_tol = -1.0'//nl)
  call read_run_input(f, inp, msg)
  call check(index(msg, 'chain_tol must be >= 0') > 0, 'negative chain_tol rejected')
  call put(kspace//bccfe//'[epi]'//nl//'shells = 1'//nl)
  call read_run_input(f, inp, msg)
  call check(index(msg, '[epi] is read with method = "asr" only') > 0, '[epi] with method = kspace rejected')
  call put(kspace//bccfe//'[asr]'//nl//'levels = 3'//nl)
  call read_run_input(f, inp, msg)
  call check(index(msg, '[asr] is read with method = "asr" only') > 0, '[asr] with method = kspace rejected')
  call put(bccfe//'[kspace]'//nl//'nk = 12'//nl)
  call read_run_input(f, inp, msg)
  call check(index(msg, '[kspace] is read') > 0, '[kspace] with method = asr rejected')
  call put('[structure]'//nl//'lattice = "cell"'//nl//'alat = 3.0'//nl//'vectors = [[1,0,0],[0,1,0],[0,0,1]]'//nl//fe// &
           '[[site]]'//nl//'position = [0.0, 0.0, 0.0]'//nl//'species = "Fe"'//nl)
  call read_run_input(f, inp, msg)
  call check(index(msg, 'method = "kspace" only') > 0, 'explicit cell needs method = kspace')
  call put(kspace//'[structure]'//nl//'lattice = "cell"'//nl//'alat = 3.0'//nl//'site_classes = true'//nl// &
           'vectors = [[1,0,0],[0,1,0],[0,0,1]]'//nl//fe//'[[site]]'//nl//'position = [0.0, 0.0, 0.0]'//nl//'species = "Fe"'//nl)
  call read_run_input(f, inp, msg)
  call check(len(msg) == 0 .and. inp%li%lattice == 'cell' .and. inp%li%site_classes .and. size(inp%li%site_sp) == 1, &
             'explicit cell with method = kspace accepted')
  call put(kspace//'[structure]'//nl//'lattice = "bcc"'//nl//'alat = 2.85'//nl//'centering = "I"'//nl//fe//co// &
           '[[sublattice]]'//nl//'positions = [[0.0, 0.0, 0.0]]'//nl//'species = ["Fe", "Co"]'//nl//'concentrations = [0.5, 0.5]'//nl)
  call read_run_input(f, inp, msg)
  call check(index(msg, 'ordered structure') > 0, 'disorder with method = kspace rejected')

  ! k-space cells of ordered decorated structures
  call put(kspace//bccfe)
  call read_run_input(f, inp, msg)
  call check(len(msg) == 0 .and. size(inp%li%site_sp) == 1 .and. abs(inp%li%cell_vec(1, 1) + 0.5_dp) < 1.0e-12_dp, &
             'bcc Fe -> one-atom bcc primitive cell')
  call check(inp%li%tolerance == 1.0e-6_dp .and. inp%li%nk == 12 .and. inp%li%bz == 'tetra', 'kspace defaults filled')
  call check(.not. inp%li%second_order, 'kspace second_order off by default')
  call put(kspace//bccfe//'[kspace]'//nl//'second_order = true'//nl)
  call read_run_input(f, inp, msg)
  call check(len(msg) == 0 .and. inp%li%second_order, '[kspace] second_order = true read')
  call put(kspace//'[structure]'//nl//'lattice = "fcc"'//nl//'alat = 4.09'//nl//'centering = "F"'//nl//fe// &
           '[[sublattice]]'//nl//'positions = [[0.0, 0.0, 0.0]]'//nl//'species = ["Fe"]'//nl)
  call read_run_input(f, inp, msg)
  call check(len(msg) == 0 .and. size(inp%li%site_sp) == 1 .and. abs(inp%li%cell_vec(1, 1)) < 1.0e-12_dp, &
             'fcc -> one-atom fcc primitive cell')
  call put(kspace//b2)
  call read_run_input(f, inp, msg)
  call check(len(msg) == 0 .and. inp%li%lattice == 'cell' .and. size(inp%li%site_sp) == 2, 'B2 -> two-atom simple-cubic cell')
  call put(kspace//b2//'[kspace]'//nl//'sphere_ratio = 1.1'//nl)
  call read_run_input(f, inp, msg)
  call check(len(msg) == 0 .and. inp%li%lattice == 'b2' .and. inp%li%ratio == 1.1_dp .and. inp%li%species(1)%symbol == 'Co', &
             'B2 sphere_ratio -> unequal spheres, origin sublattice first')
  call put(kspace//l21)
  call read_run_input(f, inp, msg)
  call check(len(msg) == 0 .and. size(inp%li%site_sp) == 4 .and. count(inp%li%site_sp == 1) == 2 .and. &
             abs(inp%li%cell_vec(1, 1)) < 1.0e-12_dp .and. abs(inp%li%cell_vec(2, 1) - 1.0_dp) < 1.0e-12_dp, &
             'L2_1 -> four-atom fcc primitive cell (period 2), Co twice')
  call put(kspace//l21//'[kspace]'//nl//'sphere_ratio = 1.1'//nl)
  call read_run_input(f, inp, msg)
  call check(index(msg, 'B2') > 0, 'sphere_ratio outside B2 rejected')

  ! [[sro]]
  call put(bccfe(1:index(bccfe, '[[sublattice]]') - 1)//co//'[[sublattice]]'//nl//'name = "a"'//nl// &
           'positions = [[0.0, 0.0, 0.0]]'//nl//'species = ["Fe", "Co"]'//nl//'concentrations = [0.75, 0.25]'//nl// &
           '[[sro]]'//nl//'pairs = [["Fe", "Co", -0.2]]'//nl)
  call read_run_input(f, inp, msg)
  call check(len(msg) == 0 .and. inp%ci%sro, 'one-sublattice [[sro]] accepted')
  if (len(msg) == 0) call check(abs(inp%ci%sro_cond(1, 2, 1, 1) - 0.25_dp * 1.2_dp) < 1.0e-14_dp .and. &
                                abs(inp%ci%sro_cond(2, 2, 1, 1) - (0.25_dp - 0.75_dp * 0.2_dp)) < 1.0e-14_dp, &
                                '[[sro]] conditional probabilities: P(Co|Fe) = x_Co (1 - alpha), P(Co|Co) = x_Co + x_Fe alpha')
  call put(bccfe(1:index(bccfe, '[[sublattice]]') - 1)//co//'[[sublattice]]'//nl//'name = "a"'//nl// &
           'positions = [[0.0, 0.0, 0.0]]'//nl//'species = ["Fe", "Co"]'//nl//'concentrations = [0.75, 0.25]'//nl// &
           '[[sro]]'//nl//'pairs = [["Fe", "Co", -0.4]]'//nl)
  call read_run_input(f, inp, msg)
  call check(index(msg, '< 0') > 0, '[[sro]] alpha outside the X >= 0 bounds rejected')
  call put(bccfe(1:index(bccfe, '[[sublattice]]') - 1)//co//'[[sublattice]]'//nl//'name = "a"'//nl// &
           'positions = [[0.0, 0.0, 0.0]]'//nl//'species = ["Fe", "Co"]'//nl//'concentrations = [0.75, 0.25]'//nl// &
           '[[sro]]'//nl//'pairs = [["Fe", "Co", -0.1], ["Co", "Fe", -0.1]]'//nl)
  call read_run_input(f, inp, msg)
  call check(index(msg, 'twice') > 0, '[[sro]] pair given twice rejected')
  call put(bccfe(1:index(bccfe, '[[sublattice]]') - 1)//co//'[[sublattice]]'//nl//'name = "a"'//nl// &
           'positions = [[0.0, 0.0, 0.0]]'//nl//'species = ["Fe", "Co"]'//nl//'concentrations = [0.75, 0.25]'//nl// &
           '[[sro]]'//nl//'pairs = [["Fe", "Co", 0.0], ["Co", "Fe", -0.1]]'//nl)
  call read_run_input(f, inp, msg)
  call check(index(msg, 'twice') > 0, '[[sro]] pair given twice rejected when the first alpha is 0')
  call put(b2//'[[sro]]'//nl//'pairs = [["Fe", "Co", -0.1]]'//nl)
  call read_run_input(f, inp, msg)
  call check(index(msg, 'needs sublattices') > 0, '[[sro]] without sublattices on a several-sublattice structure rejected')
  call put(kspace//bccfe//'[[sro]]'//nl//'pairs = []'//nl)
  call read_run_input(f, inp, msg)
  call check(index(msg, 'method = "asr"') > 0, '[[sro]] with method = kspace rejected')

  ! hexagonal prototypes (hcp, nias) and explicit vectors with [[sublattice]]
  call put('[structure]'//nl//'lattice = "hcp"'//nl//'alat = 2.51'//nl//fe//co// &
           '[[sublattice]]'//nl//'name = "hcp"'//nl//'species = ["Fe", "Co"]'//nl//'concentrations = [0.5, 0.5]'//nl)
  call read_run_input(f, inp, msg)
  call check(len(msg) == 0 .and. inp%ci%st%nb == 2 .and. inp%ci%st%nlabel == 1 .and. &
             abs(inp%ci%st%avec(3, 3) - sqrt(8.0_dp / 3.0_dp)) < 1.0e-12_dp .and. &
             inp%ci%dec%nsite == 0 .and. .not. allocated(inp%ci%dec%pts), &
             'hcp prototype accepted without fake cubic decoration')
  call put('[structure]'//nl//'lattice = "nias"'//nl//'alat = 4.14'//nl//co//fe// &
           '[[sublattice]]'//nl//'name = "cat"'//nl//'species = ["Co"]'//nl// &
           '[[sublattice]]'//nl//'name = "an"'//nl//'species = ["Fe"]'//nl)
  call read_run_input(f, inp, msg)
  call check(index(msg, 'c_over_a') > 0, 'nias prototype without c_over_a rejected')
  call put('[structure]'//nl//'lattice = "nias"'//nl//'alat = 4.14'//nl//'c_over_a = 1.62'//nl//co//fe//al// &
           '[[sublattice]]'//nl//'name = "cat"'//nl//'species = ["Co"]'//nl// &
           '[[sublattice]]'//nl//'name = "an"'//nl//'species = ["Fe", "Al"]'//nl//'concentrations = [0.6, 0.4]'//nl// &
           '[[sro]]'//nl//'sublattices = ["an", "an"]'//nl//'pairs = [["Fe", "Al", -0.15]]'//nl)
  call read_run_input(f, inp, msg)
  call check(len(msg) == 0 .and. inp%ci%st%nb == 4 .and. inp%ci%st%nlabel == 2 .and. inp%ci%sro, &
             'nias prototype with anion disorder and intra-sublattice [[sro]] accepted')
  call put('[structure]'//nl//'lattice = "nias"'//nl//'alat = 4.14'//nl//'c_over_a = 1.62'//nl//co//fe//al// &
           '[[sublattice]]'//nl//'name = "cat"'//nl//'species = ["Co", "Fe"]'//nl//'concentrations = [0.5, 0.5]'//nl// &
           '[[sublattice]]'//nl//'name = "an"'//nl//'species = ["Fe", "Al"]'//nl//'concentrations = [0.6, 0.4]'//nl// &
           '[[sro]]'//nl//'sublattices = ["cat", "cat"]'//nl//'pairs = [["Co", "Fe", -0.1]]'//nl// &
           '[[sro]]'//nl//'sublattices = ["an", "an"]'//nl//'pairs = [["Fe", "Al", -0.15]]'//nl)
  call read_run_input(f, inp, msg)
  call check(index(msg, 'same-sublattice SRO on more than one sublattice') > 0, &
             'same-sublattice [[sro]] on two sublattices rejected')
  call put('[structure]'//nl//'lattice = "nias"'//nl//'alat = 4.14'//nl//'c_over_a = 1.62'//nl//co//fe//al// &
           '[[sublattice]]'//nl//'name = "cat"'//nl//'species = ["Co", "Fe"]'//nl//'concentrations = [0.5, 0.5]'//nl// &
           '[[sublattice]]'//nl//'name = "an"'//nl//'species = ["Fe", "Al"]'//nl//'concentrations = [0.6, 0.4]'//nl// &
           '[[sro]]'//nl//'sublattices = ["an", "an"]'//nl//'pairs = [["Fe", "Al", -0.15]]'//nl// &
           '[[sro]]'//nl//'sublattices = ["cat", "an"]'//nl//'pairs = [["Co", "Fe", -0.05]]'//nl)
  call read_run_input(f, inp, msg)
  call check(index(msg, 'combining same-sublattice and inter-sublattice SRO') > 0, &
             'combining same-sublattice and inter-sublattice [[sro]] rejected')
  call put('[structure]'//nl//'lattice = "nias"'//nl//'alat = 4.14'//nl//'c = 6.7068'//nl//co//al// &
           '[[sublattice]]'//nl//'name = "cat"'//nl//'positions = [[0.0, 0.0, 0.0], [0.0, 0.0, 0.5]]'//nl//'species = ["Co"]'//nl// &
           '[[sublattice]]'//nl//'name = "an"'//nl//'positions = [[0.333333333333, 0.666666666667, 0.25], '// &
           '[0.666666666667, 0.333333333333, 0.75]]'//nl//'species = ["Al"]'//nl)
  call read_run_input(f, inp, msg)
  call check(len(msg) == 0 .and. inp%ci%st%nb == 4 .and. inp%ci%st%nlabel == 2, &
             'nias prototype with explicit c and fractional positions accepted')
  call put(kspace//'[structure]'//nl//'lattice = "nias"'//nl//'alat = 4.14'//nl//'c_over_a = 1.62'//nl//co//al// &
           '[[sublattice]]'//nl//'name = "cat"'//nl//'species = ["Co"]'//nl// &
           '[[sublattice]]'//nl//'name = "an"'//nl//'species = ["Al"]'//nl)
  call read_run_input(f, inp, msg)
  call check(len(msg) == 0 .and. inp%li%lattice == 'cell' .and. size(inp%li%site_sp) == 4 .and. size(inp%li%species) == 2, &
             'ordered nias with method = kspace builds four-atom primitive cell')
  call put('[structure]'//nl//'lattice = "cell"'//nl//'alat = 2.51'//nl// &
           'vectors = [[1.0, 0.0, 0.0], [-0.5, 0.8660254037844386, 0.0], [0.0, 0.0, 1.6]]'//nl//fe// &
           '[[sublattice]]'//nl//'name = "hex"'//nl//'positions = [[0.0, 0.0, 0.0]]'//nl//'species = ["Fe"]'//nl)
  call read_run_input(f, inp, msg)
  call check(len(msg) == 0 .and. inp%ci%st%nb == 1 .and. inp%ci%st%nlabel == 1, &
             'explicit vectors with [[sublattice]] accepted for method = asr')

  ! every shipped example is a valid input (the spectral one lives in test/data, not shipped) (fpm test runs from the project root)
  call example('example/feco_b2_asr.toml', 'asr'); call example('example/cuzn_b2.toml', 'asr')
  call example('example/cuzn_alloy.toml', 'asr'); call example('example/co2fe04cr06al_l21.toml', 'asr')
  call example('example/fe66ni14cr20_fcc.toml', 'asr'); call example('example/fe66ni14cr20_fcc_sro.toml', 'asr')
  call example('test/data/cuzn_alloy_spectral.toml', 'asr')
  ! the internal k-space reference inputs (test tool only, not shipped as examples)
  call example('data/kspace/ag_fcc.toml', 'kspace'); call example('data/kspace/fe_bcc.toml', 'kspace')
  call example('data/kspace/feco_b2_kspace.toml', 'kspace'); call example('data/kspace/fecu_b2.toml', 'kspace')
  call report()
contains
  subroutine example(path, method)
    character(len=*), intent(in) :: path, method
    call read_run_input(path, inp, msg)
    if (len(msg) > 0) print '(a)', '        '//msg
    call check(len(msg) == 0 .and. inp%method == method, path//' reads (method = '//method//')')
  end subroutine example

  subroutine put(text)
    character(len=*), intent(in) :: text
    open (newunit=u, file=f, status='replace'); write (u, '(a)') text; close (u)
  end subroutine put
end program test_run_input
