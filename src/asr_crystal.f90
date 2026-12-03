!> Periodic crystal structures: primitive vectors and basis sites, each with a sublattice label.  This is the only description of
!> a lattice inside the program.  Lengths are Cartesian, in units of alat.  Named lattices are data in asr_prototypes; every
!> geometric and symmetric object (graph, neighbour slots, site types, space group, start orbitals) is derived from structure_t
!> by general code, so a new structure never changes a physics module.  A site of the infinite crystal is (n1, n2, n3, b): integer
!> cell indices and a basis index.  Floating point decides distances only, never whether two sites are the same.
module asr_crystal
  use asr_kinds, only: dp, pi
  implicit none
  private
  public :: structure_t, structure_init, to_frac, to_cart, same_frac, cell_volume, ws_radius, det3, inv3, in_first_shell, fill_spheres, &
            nearest_atom_distance

  !> Tolerance for geometric equality (fractional coordinates and alat units).
  real(dp), parameter, public :: geo_tol = 1.0e-6_dp

  !> Relative width of the first coordination shell.  A neighbour at distance r belongs to the first shell of a site whose
  !> nearest neighbour is at rmin when r <= (1 + shell_rtol) rmin.  Exact equality would make the shell jump with the axial
  !> ratio: hcp has 12 neighbours at the ideal c/a and only 6 at c/a = 1.62, where the two sets of 6 differ by 0.4 %.  The
  !> first and second shells of sc, bcc, fcc, ideal hcp and NiAs-type structures differ by 15 % or more, so they are unchanged.
  real(dp), parameter, public :: shell_rtol = 0.05_dp

  !> Relative tolerance of the ASA volume condition sum_i (4 pi / 3) S_i^3 = cell volume for sphere radii set by hand.  1e-3 in the
  !> volume is 3.3e-4 in the radii.  Radii with three decimals in Bohr pass for spheres above 1.5 Bohr, even with rounding errors
  !> of one sign.  A slip of 0.01 Bohr in one radius of a cell with a few sites fails.
  real(dp), parameter, public :: sphere_fill_tol = 1.0e-3_dp

  type :: structure_t
    real(dp) :: avec(3, 3) = 0.0_dp       !! primitive vectors (columns), alat units
    real(dp) :: bvec(3, 3) = 0.0_dp       !! dual vectors (columns): b_i . a_j = delta_ij (no factor 2 pi)
    integer :: nb = 0                     !! basis sites per primitive cell
    integer :: nlabel = 0                 !! number of sublattice labels (max of label)
    real(dp), allocatable :: frac(:, :)   !! (3, nb) fractional coordinates, wrapped into [0, 1)
    real(dp), allocatable :: tau(:, :)    !! (3, nb) Cartesian positions, alat units (avec frac)
    integer, allocatable :: label(:)      !! sublattice label of each basis site; a symmetry maps a site onto one with its label
  end type structure_t

contains

  !> True when a neighbour at distance r (r2 = r^2 when sq) lies in the first shell of a site whose nearest neighbour is at rmin
  !> (rmin^2 when sq).  Any length unit.
  pure logical function in_first_shell(r, rmin, sq)
    real(dp), intent(in) :: r, rmin
    logical, intent(in), optional :: sq
    logical :: squared
    squared = .false.; if (present(sq)) squared = sq
    if (squared) then
      in_first_shell = r <= rmin * (1.0_dp + shell_rtol)**2
    else
      in_first_shell = r <= rmin * (1.0_dp + shell_rtol)
    end if
  end function in_first_shell

  !> Structure from primitive vectors (columns, alat units) and fractional basis positions with labels.  The positions are
  !> wrapped into the cell.  msg is empty on success.
  subroutine structure_init(s, avec, frac, label, msg)
    type(structure_t), intent(out) :: s
    real(dp), intent(in) :: avec(3, 3), frac(:, :)
    integer, intent(in) :: label(:)
    character(len=:), allocatable, intent(out) :: msg
    integer :: b, c
    msg = ''
    if (size(frac, 1) /= 3 .or. size(frac, 2) < 1 .or. size(label) /= size(frac, 2)) then
      msg = 'structure_init: frac must be (3, nb) and label (nb) with nb >= 1'; return
    end if
    if (abs(det3(avec)) < geo_tol) then; msg = 'structure_init: the primitive vectors are linearly dependent'; return; end if
    if (any(label < 1)) then; msg = 'structure_init: labels must be positive'; return; end if
    s%avec = avec
    s%bvec = transpose(inv3(avec))
    s%nb = size(frac, 2)
    s%nlabel = maxval(label)
    allocate (s%frac(3, s%nb), s%tau(3, s%nb), s%label(s%nb))
    s%frac = frac - floor(frac + geo_tol)
    s%tau = matmul(avec, s%frac)
    s%label = label
    do b = 1, s%nb
      do c = b + 1, s%nb
        if (same_frac(s%frac(:, b), s%frac(:, c))) then; msg = 'structure_init: two basis sites coincide'; return; end if
      end do
    end do
  end subroutine structure_init

  !> Fractional coordinates of a Cartesian vector.
  pure function to_frac(s, r) result(f)
    type(structure_t), intent(in) :: s
    real(dp), intent(in) :: r(3)
    real(dp) :: f(3)
    f = matmul(transpose(s%bvec), r)
  end function to_frac

  !> Cartesian vector of fractional coordinates.
  pure function to_cart(s, f) result(r)
    type(structure_t), intent(in) :: s
    real(dp), intent(in) :: f(3)
    real(dp) :: r(3)
    r = matmul(s%avec, f)
  end function to_cart

  !> Do two fractional positions differ by a lattice vector?
  pure logical function same_frac(f1, f2)
    real(dp), intent(in) :: f1(3), f2(3)
    real(dp) :: d(3)
    d = f1 - f2
    same_frac = all(abs(d - anint(d)) < geo_tol)
  end function same_frac

  !> Volume of the primitive cell, alat^3.
  pure real(dp) function cell_volume(s)
    type(structure_t), intent(in) :: s
    cell_volume = abs(det3(s%avec))
  end function cell_volume

  !> Average Wigner-Seitz radius (alat units): the sphere volume equals the cell volume per basis site.
  pure real(dp) function ws_radius(s)
    type(structure_t), intent(in) :: s
    ws_radius = (3.0_dp * cell_volume(s) / (4.0_dp * pi * real(s%nb, dp)))**(1.0_dp / 3.0_dp)
  end function ws_radius

  !> Largest distance (alat units) from an atom site to its nearest other atom site, periodic images included.  atom(label) marks
  !> the sublattices with a nucleus (an empty sphere has none).  The kept range of S^alpha must reach this distance.  Otherwise
  !> some atom has only empty spheres in range, and its hopping to the other atoms is lost (asr_class_scf: range check).
  !> 0 when there are no atom sites.  Images up to 3 cells in each direction.
  pure real(dp) function nearest_atom_distance(s, atom) result(dmax)
    type(structure_t), intent(in) :: s
    logical, intent(in) :: atom(:)
    real(dp) :: d, dmin, r(3)
    integer :: b, c, n1, n2, n3
    dmax = 0.0_dp
    do b = 1, s%nb
      if (.not. atom(s%label(b))) cycle
      dmin = huge(1.0_dp)
      do c = 1, s%nb
        if (.not. atom(s%label(c))) cycle
        do n3 = -3, 3; do n2 = -3, 3; do n1 = -3, 3
          r = s%tau(:, c) - s%tau(:, b) + matmul(s%avec, real([n1, n2, n3], dp))
          d = norm2(r)
          if (d > geo_tol) dmin = min(dmin, d)
        end do; end do; end do
      end do
      dmax = max(dmax, dmin)
    end do
  end function nearest_atom_distance

  !> ASA spheres fill the cell.  r(nb): sphere radii of the basis sites (any length unit); vol: the cell volume in that unit cubed.
  !> Accepted radii have a volume sum within sphere_fill_tol of vol.  One common factor then scales them to an exact sum.  This
  !> change is below 3.3e-4 and keeps their ratios.  The result therefore does not depend on the number of digits of the input.
  !> msg is empty on success.  Otherwise it gives the volume ratio and the factor for a filled cell.
  subroutine fill_spheres(vol, r, msg)
    real(dp), intent(in) :: vol
    real(dp), intent(inout) :: r(:)
    character(len=:), allocatable, intent(out) :: msg
    character(len=32) :: b1, b2
    real(dp) :: f
    msg = ''
    if (size(r) < 1 .or. .not. (vol > 0.0_dp)) then; msg = 'fill_spheres: no sites or no cell volume'; return; end if
    if (any(.not. (r > 0.0_dp))) then; msg = 'every sphere radius must be > 0'; return; end if
    f = sum(4.0_dp * pi / 3.0_dp * r**3) / vol
    if (abs(f - 1.0_dp) > sphere_fill_tol) then
      write (b1, '(f12.6)') f; write (b2, '(f12.6)') f**(-1.0_dp / 3.0_dp)
      msg = 'the sphere volumes add up to '//trim(adjustl(b1))//' times the cell volume; ASA spheres must fill the cell '// &
            '(to 0.1 %): scale the radii by '//trim(adjustl(b2))//' or change their ratios'
      return
    end if
    r = r * f**(-1.0_dp / 3.0_dp)
  end subroutine fill_spheres

  pure real(dp) function det3(a)
    real(dp), intent(in) :: a(3, 3)
    det3 = a(1, 1) * (a(2, 2) * a(3, 3) - a(2, 3) * a(3, 2)) - a(1, 2) * (a(2, 1) * a(3, 3) - a(2, 3) * a(3, 1)) &
           + a(1, 3) * (a(2, 1) * a(3, 2) - a(2, 2) * a(3, 1))
  end function det3

  !> Inverse of a 3 x 3 matrix (the caller ensures det /= 0).
  pure function inv3(a) result(b)
    real(dp), intent(in) :: a(3, 3)
    real(dp) :: b(3, 3), d
    d = det3(a)
    b(1, 1) = a(2, 2) * a(3, 3) - a(2, 3) * a(3, 2); b(1, 2) = a(1, 3) * a(3, 2) - a(1, 2) * a(3, 3)
    b(1, 3) = a(1, 2) * a(2, 3) - a(1, 3) * a(2, 2); b(2, 1) = a(2, 3) * a(3, 1) - a(2, 1) * a(3, 3)
    b(2, 2) = a(1, 1) * a(3, 3) - a(1, 3) * a(3, 1); b(2, 3) = a(1, 3) * a(2, 1) - a(1, 1) * a(2, 3)
    b(3, 1) = a(2, 1) * a(3, 2) - a(2, 2) * a(3, 1); b(3, 2) = a(1, 2) * a(3, 1) - a(1, 1) * a(3, 2)
    b(3, 3) = a(1, 1) * a(2, 2) - a(1, 2) * a(2, 1)
    b = b / d
  end function inv3
end module asr_crystal
