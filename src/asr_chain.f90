!> The chain machinery of the energy-dependent recursion (asr_edc, asr_ed3): the terminated continued fraction of a
!> complex-symmetric Lanczos chain (cf_species, with its square-root tails), the adaptive depth, the projection switch of the
!> group-reduced chains, and the chain statistics.  Split from asr_endep, which keeps the binary reference routes.
module asr_chain
  use asr_lapack, only: zgeev
  use asr_kinds, only: dp
  implicit none
  private
  public :: ed_depth_tol, ed_nchain, ed_nlev, ed_nfall, ed_tail, cf_species, ed_project, chain_teams, chain_serial_frac, &
            chain_vec_par, ed_ef_ref, gap_weight, ed_rho_im, chain_lnrho, &
            chain_rho_reset, chain_rho_record, chain_rho_median

  !> adaptive depth: from level 8, every 4 levels, stop when the terminated Green function changes by less than ed_depth_tol
  !> (relative); 0 = always use the full depth.  ed_nchain / ed_nlev count chains and levels used (statistics).
  real(dp) :: ed_depth_tol = 0.0_dp
  integer(8) :: ed_nchain = 0, ed_nlev = 0
  !> 'bp' tails whose fixed point failed (zgeev error: last iterate kept; 200 iterations: hull values): statistics
  integer(8) :: ed_nfall = 0
  !> square-root tail of cf_species: 'hull' (band edges = extreme eigenvalues of the finite chain), 'bp' (Beer-Pettifor fixed
  !> point: edges where the terminated fraction has its poles, outside the hull), 'avg2' (last two coefficients).
  !> Warning: on the complex chains of the energy-dependent route 'bp' can lock onto a state split off by the end-site shift; the
  !> terminated fraction then has a pole next to the contour and N(E_F) varies steeply (levels-4 Fe66Ni14Cr20 SCF stall, Cr e_g).
  !> 'hull' is the default of the class SCF; test_terminators checks the Nevanlinna bound |dG/dz| <= -Im G / Im z.
  character(len=8) :: ed_tail = 'hull'
  !> 'gap' tail: the reference energy (E_F of the current pass) at which a gap of the chain spectrum is looked for.  The class
  !> SCF sets it before every pass of chains; huge = unset (the 'gap' tail is then 'hull').
  real(dp) :: ed_ef_ref = huge(1.0_dp)
  !> Resolution of the chains at the lowest Matsubara node (manual, theory/recursion).  While ed_rho_im > 0, every finished chain
  !> at a z with Im z = ed_rho_im records its ln rho (chain_rho_record).  The error of G there falls as rho^(-2m) with the steps m.
  !> The class SCF sets ed_rho_im = pi kT for the contour passes only and takes the median over the chains.  The median, because
  !> a long complex chain can have a stray Ritz value far outside its spectrum.  In an ordered fcc compound (96 steps) such a value
  !> made the hull of a chain wider by half and its ln rho 40 times smaller than the median.
  real(dp) :: ed_rho_im = 0.0_dp
  real(dp), allocatable :: lnrho_all(:)
  integer :: lnrho_n = 0
  real(dp) :: lnrho_last = huge(1.0_dp)            !! of the last cf_species call of this thread; huge: not at the watched height
  !$omp threadprivate(lnrho_last)
  !> The chains on a group-reduced operator (asr_edc, asr_ed3) project every new Lanczos vector onto the symmetric subspace
  !> (asr_augcls::augcls_project_c).  .false. switches this off: for tests and diagnostics only.
  logical :: ed_project = .true.
  !> serial fraction of one chain step when its matrix-vector products run on several threads (chain_teams): the vector
  !> operations of the Lanczos step stay on one thread.  The matrix-vector product costs about 81 nslot flops per node, the
  !> vector operations about 10 per orbital, so the serial part is a few per cent; 0.05 is a safe upper value.
  real(dp) :: chain_serial_frac = 0.05_dp
  !> the element-wise vector loops of a chain step (asr_edc, asr_ed3, asr_augcls::apply_h) run as parallel loops only when this
  !> is true: outside any parallel region (tests, one chain on all threads) and inside a thread team (chain_teams, nin > 1).
  !> With one thread per chain the plain array statements run instead: the entry of an inactive parallel region costs about
  !> 10 % of a step on small operators.  Both forms do the same operations per element, so the results are the same.
  logical :: chain_vec_par = .true.

contains

  !> Split nth threads into nout teams of nin threads for ntask chains of similar cost: the outer threads take whole chains
  !> (dynamic schedule), the nin threads of a team share the matrix-vector products of one chain (the inner parallel loops of
  !> asr_augcls).  The time is about ceil(ntask / nout) chains of cost f + (1 - f) / nin each (f = chain_serial_frac).  The
  !> split is nested only when it beats nin = 1 by more than 10 %: with many chains per thread (one node, many energies) the
  !> program keeps one thread per chain, as before.  It pays when the ranks hold fewer chains than threads (many MPI nodes).
  !> nin = 1 returns nout = nth, the team of the plain parallel region.
  pure subroutine chain_teams(ntask, nth, nout, nin)
    integer, intent(in) :: ntask, nth
    integer, intent(out) :: nout, nin
    real(dp) :: c, c1, best
    integer :: k, no
    nout = max(nth, 1); nin = 1
    if (ntask < 1 .or. nth < 2) return
    c1 = real((ntask + nth - 1) / nth, dp)
    best = c1
    do k = 2, nth
      no = nth / k
      c = real((ntask + no - 1) / no, dp) * (chain_serial_frac + (1.0_dp - chain_serial_frac) / real(k, dp))
      if (c < best - 1.0e-12_dp) then; best = c; nin = k; nout = no; end if
    end do
    if (best > 0.9_dp * c1) then; nout = nth; nin = 1; end if
  end subroutine chain_teams

  !> g_11 and sum_k c_k [g]_{k1} of the complex-symmetric tridiagonal chain (a, b) with spectral variable z, terminated by a
  !> square-root tail whose band edges are the extreme eigenvalues (real parts) of the finite chain (Beer-Pettifor type): the
  !> tail band then contains the spectral variable wherever the energy lies inside the band, giving a continuum instead of
  !> m isolated poles.  tail_in overrides ed_tail (thread-safe tail scans); edges returns the tail's (centre, quarter width).
  !> pv(1:m) returns the factors of f = sum_k c_k pv_k, pv_k = [g]_{k1} (asr_spectral: many projections from one chain).
  subroutine cf_species(a, b, c, m, z, g11, f, tail_in, edges, pv)
    complex(dp), intent(in) :: a(:), b(:), c(:), z
    integer, intent(in) :: m
    complex(dp), intent(out) :: g11, f
    character(len=*), intent(in), optional :: tail_in
    complex(dp), intent(out), optional :: edges(2)
    complex(dp), intent(out), optional :: pv(:)
    complex(dp) :: gt(m + 1), prod, tail, bb, d, s, g1, g2, aa
    complex(dp) :: tm(m, m), ev(m), vl(1, 1), vr(1, 1), wrk(8 * m + 8)
    real(dp) :: rw(2 * m)
    integer :: j, k, info, ilo, ihi
    character(len=8) :: tl
    tl = ed_tail; if (present(tail_in)) tl = tail_in
    lnrho_last = huge(1.0_dp)
    if (m >= 2 .and. trim(tl) /= 'none') then
      tm = (0.0_dp, 0.0_dp)
      do j = 1, m
        tm(j, j) = a(j)
        if (j < m) then; tm(j, j + 1) = b(j); tm(j + 1, j) = b(j); end if
      end do
      call zgeev('N', 'N', m, tm, m, ev, vl, 1, vr, 1, wrk, size(wrk), rw, info)
    else
      info = 1
    end if
    if (info == 0) then
      ilo = minloc(real(ev), 1); ihi = maxloc(real(ev), 1)
      aa = 0.5_dp * (ev(ilo) + ev(ihi)); bb = 0.25_dp * (ev(ihi) - ev(ilo))
      if (ed_rho_im > 0.0_dp) then
        if (abs(aimag(z) - ed_rho_im) <= 1.0e-9_dp * ed_rho_im) lnrho_last = chain_lnrho(z, aa, bb)
      end if
      if (trim(tl) == 'bp') call bp_fixed_point()
    else
      aa = a(m); bb = (0.0_dp, 0.0_dp); if (m > 1) bb = b(m - 1)
    end if
    if (trim(tl) == 'avg2' .and. m >= 3) then
      aa = 0.5_dp * (a(m) + a(m - 1)); bb = sqrt(0.5_dp * (b(m - 1)**2 + b(m - 2)**2))
    end if
    if (trim(tl) == 'none') then; aa = (0.0_dp, 0.0_dp); bb = (0.0_dp, 0.0_dp); end if   ! exact finite spectra (unit tests)
    if (present(edges)) edges = [aa, bb]
    d = z - aa
    if (abs(bb) < 1.0e-14_dp) then
      tail = (0.0_dp, 0.0_dp)
    else
      s = sqrt(d * d - 4.0_dp * bb * bb)
      g1 = (d - s) / (2.0_dp * bb * bb); g2 = (d + s) / (2.0_dp * bb * bb)
      if (abs(bb * g1) <= abs(bb * g2)) then; tail = bb * bb * g1; else; tail = bb * bb * g2; end if
    end if
    if (trim(tl) == 'gap' .and. info == 0 .and. m >= 12 .and. m >= 2) call gap_tail()
    gt(m + 1) = (0.0_dp, 0.0_dp)
    gt(m) = 1.0_dp / (z - a(m) - tail)
    do j = m - 1, 1, -1
      gt(j) = 1.0_dp / (z - a(j) - b(j)**2 * gt(j + 1))
    end do
    g11 = gt(1)
    f = (0.0_dp, 0.0_dp); prod = gt(1)
    do k = 1, m
      f = f + c(k) * prod
      if (present(pv)) pv(k) = prod
      if (k < m) prod = prod * b(k) * gt(k + 1)
    end do
  contains
    !> 'gap' tail: a gap of the chain spectrum at ed_ef_ref is bridged by two square-root bands instead of one.  The Ritz values
    !> x_1 <= ... <= x_m (real parts) are split at the reference energy, x_r < E_ref <= x_r+1.  The tail is
    !>   (1 - theta) tail_hull + theta b_m-1^2 [ (r/m) g(z; x_1..x_r) + (1 - r/m) g(z; x_r+1..x_m) ],
    !> g the normalised semicircle Green function of the band between the given edges.  A convex sum of Nevanlinna functions is
    !> one, so -Im tail >= 0 stays.  theta = gap_weight(...) is 0 (the hull tail) unless the spacing at E_ref stands out from
    !> the local Ritz spacing: a metal, a pseudogap or a node far from the real axis keep the hull tail.
    subroutine gap_tail()
      real(dp) :: x(m), xi(m), t, ti, fv
      integer :: j, k, r
      if (ed_ef_ref >= 0.5_dp * huge(1.0_dp)) return
      x = real(ev(1:m)); xi = aimag(ev(1:m))
      do j = 2, m                                    ! insertion sort by real part (m <= a few hundred)
        t = x(j); ti = xi(j); k = j - 1
        do while (k >= 1)
          if (x(k) <= t) exit
          x(k + 1) = x(k); xi(k + 1) = xi(k); k = k - 1
        end do
        x(k + 1) = t; xi(k + 1) = ti
      end do
      r = count(x < ed_ef_ref)
      t = gap_weight(x, xi, r)
      if (t <= 0.0_dp) return
      fv = real(r, dp) / real(m, dp)
      tail = (1.0_dp - t) * tail + t * b(m - 1)**2 * (fv * semicircle_g(z, x(1), x(r)) + (1.0_dp - fv) * semicircle_g(z, x(r + 1), x(m)))
    end subroutine gap_tail

    !> Beer-Pettifor: A + 2B (A - 2B) = extreme eigenvalue of the chain with a_m -> a_m + B (a_m - B), i.e. the terminated
    !> fraction has its poles exactly at the tail band edges (complex-symmetric version of asr_terminator%bp_asymptote);
    !> keeps the hull values if the fixed point does not converge
    subroutine bp_fixed_point()
      complex(dp) :: ep, em, an, bn
      integer :: it
      do it = 1, 200
        call chain_matrix(a(m) + bb); call zgeev('N', 'N', m, tm, m, ev, vl, 1, vr, 1, wrk, size(wrk), rw, info)
        if (info /= 0) then
          !$omp atomic
          ed_nfall = ed_nfall + 1
          return
        end if
        ep = ev(maxloc(real(ev), 1))
        call chain_matrix(a(m) - bb); call zgeev('N', 'N', m, tm, m, ev, vl, 1, vr, 1, wrk, size(wrk), rw, info)
        if (info /= 0) then
          !$omp atomic
          ed_nfall = ed_nfall + 1
          return
        end if
        em = ev(minloc(real(ev), 1))
        an = 0.5_dp * (ep + em); bn = 0.25_dp * (ep - em)
        if (abs(an - aa) + abs(bn - bb) < 1.0e-12_dp * (1.0_dp + abs(bn))) then
          aa = an; bb = bn; return
        end if
        aa = an; bb = bn
      end do
      ! not converged: back to the hull
      !$omp atomic
      ed_nfall = ed_nfall + 1
      call chain_matrix(a(m)); call zgeev('N', 'N', m, tm, m, ev, vl, 1, vr, 1, wrk, size(wrk), rw, info)
      ilo = minloc(real(ev), 1); ihi = maxloc(real(ev), 1)
      aa = 0.5_dp * (ev(ilo) + ev(ihi)); bb = 0.25_dp * (ev(ihi) - ev(ilo))
    end subroutine bp_fixed_point

    subroutine chain_matrix(am)
      complex(dp), intent(in) :: am
      tm = (0.0_dp, 0.0_dp)
      do j = 1, m
        tm(j, j) = a(j)
        if (j < m) then; tm(j, j + 1) = b(j); tm(j + 1, j) = b(j); end if
      end do
      tm(m, m) = am
    end subroutine chain_matrix
  end subroutine cf_species

  !> forget the recorded values
  subroutine chain_rho_reset()
    lnrho_n = 0
    if (.not. allocated(lnrho_all)) allocate (lnrho_all(256))
  end subroutine chain_rho_reset

  !> called once per finished chain, after its last cf_species: keeps the ln rho of that call if z was at the watched height
  subroutine chain_rho_record()
    real(dp), allocatable :: t(:)
    if (lnrho_last > 1.0e30_dp) return
    !$omp critical (chain_rho_list)
    if (.not. allocated(lnrho_all)) allocate (lnrho_all(256))
    if (lnrho_n == size(lnrho_all)) then
      allocate (t(2 * lnrho_n)); t(1:lnrho_n) = lnrho_all; call move_alloc(t, lnrho_all)
    end if
    lnrho_n = lnrho_n + 1; lnrho_all(lnrho_n) = lnrho_last
    !$omp end critical (chain_rho_list)
    lnrho_last = huge(1.0_dp)
  end subroutine chain_rho_record

  !> median of the recorded values (the lower one of the middle pair); huge when there are none
  real(dp) function chain_rho_median() result(md)
    integer :: i, n
    md = huge(1.0_dp); n = lnrho_n
    do i = 1, n
      if (count(lnrho_all(1:n) < lnrho_all(i)) <= (n - 1) / 2 .and. count(lnrho_all(1:n) <= lnrho_all(i)) > (n - 1) / 2) then
        md = lnrho_all(i); return
      end if
    end do
  end function chain_rho_median

  !> ln rho of z against the spectrum [aa - 2 bb, aa + 2 bb] of a chain (aa, bb: centre and quarter width of the hull).  rho > 1 is
  !> the parameter of the ellipse with these foci through z: rho = max |d +- s| / |2 bb|, d = z - aa, s = (d^2 - 4 bb^2)^1/2.  The
  !> larger root is the right one: with one fixed sign of s, rho turns into 1 / rho in one half of the band.  For Im z = eta small
  !> inside the band, ln rho = 2 eta / W_eff, W_eff = 2 [(E+ - mu)(mu - E-)]^1/2.  huge for a spectrum of zero width.
  pure real(dp) function chain_lnrho(z, aa, bb) result(lr)
    complex(dp), intent(in) :: z, aa, bb
    complex(dp) :: d, s
    lr = huge(1.0_dp)
    if (abs(bb) < 1.0e-14_dp) return
    d = z - aa; s = sqrt(d * d - 4.0_dp * bb * bb)
    lr = log(max(abs(d + s), abs(d - s)) / (2.0_dp * abs(bb)))
  end function chain_lnrho

  !> Weight of the two-band tail ('gap'): x(1:m) the sorted real parts of the Ritz values, xi their imaginary parts, r the
  !> number below the reference energy.  g = x_r+1 - x_r is the spacing at the reference, d_loc the mean of the four
  !> neighbouring spacings, d_adj the larger of the two adjacent ones.  0 when r < 3 or r > m - 3, when g <= 1.8 d_adj, or when
  !> the edge Ritz values have |Im| >= g / 2; otherwise (g / d_loc - 2) / 0.8, clipped to [0, 1].
  pure real(dp) function gap_weight(x, xi, r) result(t)
    real(dp), intent(in) :: x(:), xi(:)
    integer, intent(in) :: r
    real(dp) :: g, dloc, dadj, eta
    integer :: m
    t = 0.0_dp; m = size(x)
    if (r < 3 .or. r > m - 3) return
    g = x(r + 1) - x(r)
    dloc = 0.25_dp * (x(r + 3) - x(r - 2) - g)
    dadj = max(x(r) - x(r - 1), x(r + 2) - x(r + 1))
    eta = max(abs(xi(r)), abs(xi(r + 1)))
    if (dloc <= 0.0_dp .or. g <= 1.8_dp * dadj .or. eta >= 0.5_dp * g) return
    t = min(1.0_dp, max(0.0_dp, (g / dloc - 2.0_dp) / 0.8_dp))
  end function gap_weight

  !> Normalised Green function of the semicircle band [lo, hi]: (d - sqrt(d^2 - 4 B^2)) / (2 B^2), d = z - (lo + hi)/2,
  !> B = (hi - lo)/4, on the branch that decays at large |z| (Im g <= 0 for Im z > 0); 1/d for a band of zero width.
  pure complex(dp) function semicircle_g(z, lo, hi) result(g)
    complex(dp), intent(in) :: z
    real(dp), intent(in) :: lo, hi
    complex(dp) :: d, s, g1, g2
    real(dp) :: bq
    d = z - 0.5_dp * (lo + hi); bq = 0.25_dp * (hi - lo)
    if (bq < 1.0e-14_dp) then; g = 1.0_dp / d; return; end if
    s = sqrt(d * d - 4.0_dp * bq * bq)
    g1 = (d - s) / (2.0_dp * bq * bq); g2 = (d + s) / (2.0_dp * bq * bq)
    if (abs(g1) <= abs(g2)) then; g = g1; else; g = g2; end if
  end function semicircle_g

end module asr_chain
