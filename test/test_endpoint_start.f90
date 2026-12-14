!> Start of a disordered run from its end members ([scf] start, asr_driver::endpoint_start).
!>  (A) input: the default is "endpoints" when a sublattice holds two or more species and "atoms" when every sublattice is
!>      ordered; start_potential gives "file"; start = "atoms" is kept; start together with start_potential, an unknown value and
!>      start with method = "kspace" are rejected.
!>  (B) joining (join_endpoint_potentials): component (kappa, k) of a disordered sublattice is the potential, E_nu and +U shift
!>      of sublattice kappa in the end-member run (kappa, k), exactly; a component of an ordered sublattice is the
!>      concentration-weighted mean over the runs; the header E_F is the weighted mean; a run without a +U block counts as zero.
program test_endpoint_start
  use asr_kinds, only: dp
  use asr_driver, only: run_input_t, read_run_input, join_endpoint_potentials
  use asr_testing
  implicit none
  character(len=*), parameter :: f = 'build/test_endpoint_start_tmp.toml'
  character(len=1), parameter :: nl = new_line('a')
  character(len=*), parameter :: cu = '[[species]]'//nl//'symbol = "Cu"'//nl//'z = 29'//nl//'nval = 11'//nl// &
                                      'occupations = [1.0, 10.0]'//nl
  character(len=*), parameter :: ni = '[[species]]'//nl//'symbol = "Ni"'//nl//'z = 28'//nl//'nval = 10'//nl// &
                                      'occupations = [2.0, 8.0]'//nl
  character(len=*), parameter :: head = '[structure]'//nl//'lattice = "fcc"'//nl//'alat = 3.57'//nl//'centering = "F"'//nl// &
                                        '[[sublattice]]'//nl//'name = "fcc"'//nl//'positions = [[0.0, 0.0, 0.0]]'//nl
  character(len=*), parameter :: alloy = head//'species = ["Cu", "Ni"]'//nl//'concentrations = [0.55, 0.45]'//nl//cu//ni
  character(len=*), parameter :: pure = head//'species = ["Cu"]'//nl//cu

  print '(a)', 'test_endpoint_start'
  call input_start()
  call join()
  call report()

contains

  !> (A) the [scf] start key and its default
  subroutine input_start()
    type(run_input_t) :: inp
    character(len=:), allocatable :: msg
    call put(alloy)
    call read_run_input(f, inp, msg)
    call check(len(msg) == 0, 'A: binary alloy input reads')
    call check(inp%start == 'endpoints', 'A: default start of a disordered input is "endpoints"')
    call put(pure)
    call read_run_input(f, inp, msg)
    call check(len(msg) == 0 .and. inp%start == 'atoms', 'A: default start of an ordered input is "atoms"')
    call put(alloy//'[scf]'//nl//'start = "atoms"'//nl)
    call read_run_input(f, inp, msg)
    call check(len(msg) == 0 .and. inp%start == 'atoms', 'A: start = "atoms" is kept for an alloy')
    call put(alloy//'[scf]'//nl//'start_potential = "x.pot"'//nl)
    call read_run_input(f, inp, msg)
    call check(len(msg) == 0 .and. inp%start == 'file', 'A: start_potential gives start "file"')
    call put(alloy//'[scf]'//nl//'start = "endpoints"'//nl//'start_potential = "x.pot"'//nl)
    call read_run_input(f, inp, msg)
    call check(index(msg, 'start') > 0, 'A: start and start_potential together are rejected')
    call put(alloy//'[scf]'//nl//'start = "elements"'//nl)
    call read_run_input(f, inp, msg)
    call check(index(msg, 'start') > 0, 'A: an unknown start value is rejected')
    call put('[calculation]'//nl//'method = "kspace"'//nl//pure//'[scf]'//nl//'start = "atoms"'//nl)
    call read_run_input(f, inp, msg)
    call check(index(msg, 'start') > 0, 'A: start with method = "kspace" is rejected')
  end subroutine input_start

  !> (B) two sublattices: kappa = 1 disordered (A 0.3, B 0.7), kappa = 2 ordered (C); spin polarised; run 1 has a +U block
  subroutine join()
    integer, parameter :: n = 5, nsp = 2
    character(len=*), parameter :: f1 = 'build/test_endpoint_run1.pot', f2 = 'build/test_endpoint_run2.pot', &
                                     fj = 'build/test_endpoint_joined.pot'
    real(dp) :: v1(n, nsp, 2), v2(n, nsp, 2), e1(0:2, nsp, 2), e2(0:2, nsp, 2), h1(nsp, 2)
    real(dp) :: vj(n, nsp, 3), ej(0:2, nsp, 3), hj(nsp, 3), zj(3), rj(3), efj, w(2)
    integer :: i, sg, p, l, nj(3), nspf, ncf
    logical :: hubj
    w = [0.3_dp, 0.7_dp]
    do p = 1, 2
      do sg = 1, nsp
        do i = 1, n
          v1(i, sg, p) = -1.0_dp * i - 0.1_dp * sg - 0.01_dp * p
          v2(i, sg, p) = -2.0_dp * i + 0.1_dp * sg + 0.03_dp * p
        end do
        do l = 0, 2
          e1(l, sg, p) = -0.3_dp + 0.1_dp * l + 0.01_dp * sg + 0.001_dp * p
          e2(l, sg, p) = -0.5_dp + 0.2_dp * l - 0.01_dp * sg + 0.002_dp * p
        end do
        h1(sg, p) = 0.05_dp * sg + 0.01_dp * p
      end do
    end do
    call write_pot(f1, [29.0_dp, 51.0_dp], 2.6_dp, -0.10_dp, v1, e1, h1)
    call write_pot(f2, [28.0_dp, 51.0_dp], 2.6_dp, -0.14_dp, v2, e2)
    call join_endpoint_potentials([2, 1], nsp, [1, 1], [1, 2], w, [-0.10_dp, -0.14_dp], [character(len=256) :: f1, f2], fj)
    call read_pot(fj, nspf, ncf, zj, nj, rj, efj, vj, ej, hj, hubj)
    call check(nspf == nsp .and. ncf == 3, 'B: joined file has nspin 2 and three components')
    call check(zj(1) == 29.0_dp .and. zj(2) == 28.0_dp .and. zj(3) == 51.0_dp, 'B: components in alloy order (A, B, C)')
    call check(all(nj == n) .and. all(abs(rj - 2.6_dp) < 1.0e-14_dp), 'B: meshes and radii carried over')
    call check(maxval(abs(vj(:, :, 1) - v1(:, :, 1))) < 1.0e-14_dp, 'B: A = sublattice 1 of run 1 (potential)')
    call check(maxval(abs(vj(:, :, 2) - v2(:, :, 1))) < 1.0e-14_dp, 'B: B = sublattice 1 of run 2 (potential)')
    call check(maxval(abs(ej(:, :, 1) - e1(:, :, 1))) < 1.0e-14_dp .and. maxval(abs(ej(:, :, 2) - e2(:, :, 1))) < 1.0e-14_dp, &
               'B: E_nu of A and B from their runs')
    call check(maxval(abs(vj(:, :, 3) - (0.3_dp * v1(:, :, 2) + 0.7_dp * v2(:, :, 2)))) < 1.0e-13_dp, &
               'B: ordered C = weighted mean of the runs (potential)')
    call check(maxval(abs(ej(:, :, 3) - (0.3_dp * e1(:, :, 2) + 0.7_dp * e2(:, :, 2)))) < 1.0e-14_dp, &
               'B: ordered C = weighted mean of the runs (E_nu)')
    call check_close(efj, 0.3_dp * (-0.10_dp) + 0.7_dp * (-0.14_dp), 1.0e-14_dp, 'B: header E_F = weighted mean')
    call check(hubj, 'B: +U block written when one run has it')
    call check(maxval(abs(hj(:, 1) - h1(:, 1))) < 1.0e-14_dp .and. maxval(abs(hj(:, 2))) < 1.0e-14_dp .and. &
               maxval(abs(hj(:, 3) - 0.3_dp * h1(:, 2))) < 1.0e-14_dp, 'B: +U shifts (run without the block counts as zero)')
  end subroutine join

  !> a restart file in the format of asr_class_scf::write_potentials
  subroutine write_pot(fn, z, r, ef, v, e, h)
    character(len=*), intent(in) :: fn
    real(dp), intent(in) :: z(:), r, ef, v(:, :, :), e(0:, :, :)
    real(dp), intent(in), optional :: h(:, :)
    integer :: u, p, sg, i
    open (newunit=u, file=fn, status='replace', action='write')
    write (u, '(a,es25.16)') '# asr sublattice component potentials (Ry): test;  E_F= ', ef
    write (u, '(2i5)') size(v, 2), size(z)
    do p = 1, size(z)
      write (u, '(f8.2,i8,es25.16)') z(p), size(v, 1), r
      do sg = 1, size(v, 2); write (u, '(3es25.16)') e(:, sg, p); end do
      do i = 1, size(v, 1); write (u, '(2es25.16)') v(i, :, p); end do
    end do
    if (present(h)) then
      write (u, '(a)') '# hubbard: +U shift'
      do p = 1, size(z); write (u, '(2es25.16)') h(:, p); end do
    end if
    close (u)
  end subroutine write_pot

  subroutine read_pot(fn, nsp, nc, z, nn, r, ef, v, e, h, hub)
    character(len=*), intent(in) :: fn
    integer, intent(out) :: nsp, nc, nn(:)
    real(dp), intent(out) :: z(:), r(:), ef, v(:, :, :), e(0:, :, :), h(:, :)
    logical, intent(out) :: hub
    character(len=512) :: line
    integer :: u, p, sg, i, ios
    open (newunit=u, file=fn, status='old', action='read')
    read (u, '(a)') line
    read (line(index(line, 'E_F=') + 4:), *) ef
    read (u, *) nsp, nc
    do p = 1, nc
      read (u, *) z(p), nn(p), r(p)
      do sg = 1, nsp; read (u, *) e(:, sg, p); end do
      do i = 1, nn(p); read (u, *) v(i, :, p); end do
    end do
    hub = .false.; h = 0.0_dp
    read (u, '(a)', iostat=ios) line
    if (ios == 0 .and. index(line, '# hubbard:') == 1) then
      hub = .true.
      do p = 1, nc; read (u, *) h(:, p); end do
    end if
    close (u)
  end subroutine read_pot

  subroutine put(text)
    character(len=*), intent(in) :: text
    integer :: u
    open (newunit=u, file=f, status='replace'); write (u, '(a)') text; close (u)
  end subroutine put
end program test_endpoint_start
