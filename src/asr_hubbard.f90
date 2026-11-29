!> DFT+U on the d shell of a species: the rotationally invariant form of Dudarev et al. (PRB 57, 1505 (1998)) with the fully
!> localised double counting, in the spherical ASA (manual/src/theory/hubbard.md).
!>
!> Functional.  One parameter U_eff = U - J per species.  For each spin sigma the d occupation matrix n^sigma enters as
!>     E_U = (U_eff / 2) sum_sigma Tr[n^sigma - n^sigma n^sigma].
!> The ASA sphere carries one d channel per spin, so the code takes the orbital average n^sigma = (N_sigma / 5) 1, with
!> N_sigma the d sphere charge of spin sigma (the channel charge Q_2 of the route: M0 for H^(2), q0 + p^gamma q2 for the full
!> ASA problem).  Then
!>     E_U = (U_eff / 2) sum_sigma (N_sigma - N_sigma^2 / 5),     V_sigma = dE_U / dN_sigma = U_eff (1/2 - N_sigma / 5).
!> V_sigma is a constant potential on the d partial wave of spin sigma inside the sphere.  E_U >= 0 for 0 <= N_sigma <= 5; it
!> vanishes for an empty or a full channel.  V_sigma lies in [-U_eff/2, U_eff/2].  U_eff = 0 gives no shift and no energy.
!>
!> The exact shift.  The scalar-relativistic radial equation contains V and E only as E - V(r).  So a constant shift delta of
!> the potential of channel l gives phi_l(r; E, V + delta) = phi_l(r; E - delta, V) for every E and every r, with the same
!> energy derivatives.  At the linearisation energy E_nu = e_nu + delta the radial functions are those of V at e_nu.  The
!> parameters follow: C and E_nu move by delta, while the width sqrt(Delta), gamma, p and C - E_nu stay.  The representation
!> change and o^alpha use only C - E_nu, Delta and gamma, so C^alpha moves by delta and every other alpha parameter stays.  The
!> potential function becomes P_l(z - delta).  In H^(2) = E_nu + h - h o h only E_nu moves; in the full ASA problem the overlap
!> O stays and H gains delta times the channel part of O.  hubbard_shift applies this to the parameters of V at e_nu: no
!> refit.
module asr_hubbard
  use asr_kinds, only: dp, ry_to_ev
  use asr_potpar, only: potpar_l_t
  implicit none
  private
  public :: hubbard_l, hubbard_dim, hubbard_ueff_ry, hubbard_potential, hubbard_energy, hubbard_shift

  integer, parameter :: hubbard_l = 2                     !! the shell that carries +U: d (the only one supported)
  integer, parameter :: hubbard_dim = 2 * hubbard_l + 1   !! its orbitals per spin

contains

  !> U_eff = U - J in Ry from the input values U and J in eV (the one unit conversion of the +U input)
  pure real(dp) function hubbard_ueff_ry(u_ev, j_ev) result(ueff)
    real(dp), intent(in) :: u_ev, j_ev
    ueff = (u_ev - j_ev) / ry_to_ev
  end function hubbard_ueff_ry

  !> V_sigma = U_eff (1/2 - N_sigma / 5) (Ry): the shift of the d channel of spin sigma for the d sphere charge nd of that spin
  pure elemental real(dp) function hubbard_potential(ueff, nd) result(v)
    real(dp), intent(in) :: ueff, nd
    v = ueff * (0.5_dp - nd / real(hubbard_dim, dp))
  end function hubbard_potential

  !> (U_eff / 2) (N_sigma - N_sigma^2 / 5) (Ry): the energy of one spin channel; E_U is the sum over the two spins
  pure elemental real(dp) function hubbard_energy(ueff, nd) result(e)
    real(dp), intent(in) :: ueff, nd
    e = 0.5_dp * ueff * (nd - nd * nd / real(hubbard_dim, dp))
  end function hubbard_energy

  !> Parameters of the channel with the potential V + delta, from those of V at e_nu = pp%enu: E_nu and C move by delta.  Every
  !> other field (sqrt(Delta), p, gamma, the values and log derivatives at S) and the radial functions stay.
  pure subroutine hubbard_shift(pp, delta)
    type(potpar_l_t), intent(inout) :: pp
    real(dp), intent(in) :: delta
    pp%enu = pp%enu + delta
    pp%c = pp%c + delta
  end subroutine hubbard_shift
end module asr_hubbard
