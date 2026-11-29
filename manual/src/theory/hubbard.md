---
title: DFT+U
---

# DFT+U on the d shell

Plain LDA or GGA puts localised d states too close to the ligand states. The exchange splitting of a magnetic d shell
comes out too small, and the p-d mixing comes out too strong. In a Mn compound with a half-filled d shell this gives
too small moments and too small (or no) band gaps. DFT+U adds an orbital-dependent correction for the d shell of chosen
species. It does not come from the xc library. The code adds it to the Hamiltonian itself, so it works with every `xc`
choice (LDA or PBE). The module is [[asr_hubbard]]. The input keys are `hubbard_u`, `hubbard_j` and `hubbard_l` in
`[[species]]` ([Input: Hamiltonian](../input/hamiltonian.html)).

## The functional

The code uses the rotationally invariant form of Dudarev et al. (PRB 57, 1505 (1998)). Its double counting is the fully
localised limit. One parameter per species enters, \(U_\text{eff}=U-J\). For spin \(\sigma\) the d occupation matrix
\(n^\sigma\) gives

\[
E_U=\frac{U_\text{eff}}2\sum_\sigma \mathrm{Tr}\big[n^\sigma-n^\sigma n^\sigma\big].
\]

The ASA sphere has one d radial function per spin. So the code takes the orbital average of the occupation matrix,
\(n^\sigma=(N_\sigma/5)\,\mathbb 1\). Here \(N_\sigma\) is the d sphere charge of spin \(\sigma\). Then

\[
E_U=\frac{U_\text{eff}}2\sum_\sigma\Big(N_\sigma-\frac{N_\sigma^2}5\Big),\qquad
V_\sigma=\frac{\partial E_U}{\partial N_\sigma}=U_\text{eff}\Big(\frac12-\frac{N_\sigma}5\Big).
\]

\(V_\sigma\) is a constant potential on the d partial wave of spin \(\sigma\) inside the sphere. On \(0\le N_\sigma\le5\)
it lies in \([-U_\text{eff}/2,\,U_\text{eff}/2]\), and \(E_U\ge0\). \(E_U\) vanishes for an empty or a full channel.

| Case | \(N_\uparrow,N_\downarrow\) | \(V_\uparrow,V_\downarrow\) | Effect |
|---|---|---|---|
| \(U_\text{eff}=0\) (default) | any | \(0,0\) | no shift, no energy: the plain functional, bit for bit |
| full shell | \(5,5\) | \(-U_\text{eff}/2,\,-U_\text{eff}/2\) | the d band moves down by \(U_\text{eff}/2\); \(E_U=0\) |
| empty shell | \(0,0\) | \(+U_\text{eff}/2,\,+U_\text{eff}/2\) | the d band moves up by \(U_\text{eff}/2\) |
| half-filled high spin | \(5,0\) | \(-U_\text{eff}/2,\,+U_\text{eff}/2\) | the exchange splitting grows by \(U_\text{eff}\); \(E_U=0\) |
| any | | \(V_\uparrow-V_\downarrow=-U_\text{eff}(N_\uparrow-N_\downarrow)/5\) | the splitting grows with the d moment |
| `spin = 1` | \(N/2,N/2\) | \(U_\text{eff}(1/2-N/10)\) both | a rigid shift of the d band against s and p |

### Why the orbital average

The occupation matrix of the d shell is not available in the recursion. A chain gives the diagonal element of the Green
function for one start orbital per orbital group of the site group (cubic: t2g and eg). The orbital average needs only the
d sphere charge per spin. The recursion and k space have that charge in the same form, so both routes carry the
identical model and can be compared term by term. The average is exact whenever the occupation matrix of a spin channel
is a multiple of the unit matrix: an empty, a full and a half-filled high-spin shell. A d⁵ Mn ion is close to the last
case.

The average has limits. It gives no orbital polarisation inside a spin channel (no t2g against eg splitting, and no a1g
against eg splitting on a trigonal site). It has no off-diagonal occupations. So it does not open a gap that needs orbital
order within one spin channel. NiO and CoO are examples: their minority t2g and eg occupations differ. The next level would
take one occupation per orbital group, \(V_{g\sigma}=U_\text{eff}(1/2-N_{g\sigma}/d_g)\). It reduces to the average when
every group is equally filled. It needs an \(E_\nu\) per orbital in the operators, group-resolved moments in both routes,
and the same orbital groups on every site of a sublattice. The code does not do that today.

## The exact shift

The scalar-relativistic radial equation of the code ([[asr_radial]]) is

\[
P'=MQ+P/r,\qquad Q'=-Q/r+\Big[\frac{l(l+1)}{Mr^2}+V-E\Big]P,\qquad M=1+\frac{E-V}{c^2}.
\]

\(V\) and \(E\) appear only as \(E-V(r)\). The regular start at the origin depends on \(Z\) and on \(E-V\) too. So a constant
shift \(\delta\) of the potential of channel \(l\) gives

\[
\phi_l(r;\,E,\,V+\delta)=\phi_l(r;\,E-\delta,\,V)
\]

for every \(E\) and every \(r\). The energy derivatives \(\dot\phi\), \(\ddot\phi\) and the norm are the same. At the
linearisation energy \(E_\nu=e_\nu+\delta\) the radial functions are those of \(V\) at \(e_\nu\). The potential parameters
come from the values and log derivatives at \(S\) ([[asr_potpar]]). Here \(\Delta\) without index is the width
parameter, not the shift:

* \(C=E_\nu-W\{K,\phi\}/W\{K,\dot\phi\}\) moves by \(\delta\);
* \(\sqrt\Delta\), \(\gamma\) and \(p=\langle\dot\phi^2\rangle\) stay, and so does \(C-E_\nu\).

The representation change uses only \(C-E_\nu\), \(\Delta\) and \(\gamma\), and adds \(E_\nu\) back. So \(C^\alpha\) moves by
\(\delta\), while \(C^\alpha-E_\nu\), \(\sqrt{\Delta^\alpha}\), \(o^\alpha\) and \(p^\alpha\) stay. The potential function becomes

\[
P^\alpha_l(z)=\frac{z-C^\alpha-\delta}{\Delta^\alpha+(\gamma-\alpha)(z-C^\alpha-\delta)}=P^\alpha_l(z-\delta)\big|_{V}.
\]

The exact potential function of the radial equation ([[asr_pfun]]) obeys the same identity. The code applies the shift to
the parameters of \(V\) at \(e_\nu\) (`hubbard_shift`): \(E_\nu\) and \(C\) move by \(V_\sigma\), and nothing else changes. It does
not refit anything.

What the shift does to the Hamiltonian follows from \(h=(C^\alpha-E_\nu)+\sqrt{\Delta^\alpha}\,S\sqrt{\Delta^\alpha}\), which
stays. Let \(D\) be the diagonal matrix of the shifts \(\delta_{RL}\).

* \(H^{(2)}=E_\nu+h-hoh\) (route `edc`, `[kspace] second_order`) becomes \(H^{(2)}+D\).
* In the full ASA problem (route `ed3`, k space) the overlap \(O=1+oh+ho+hph\) stays, and \(H\) becomes

  \[
  H+D+Doh+hoD+hDph=H+(1+ho)\,D\,(1+oh)+h\,D\,p^\gamma h .
  \]

  The added term is \(D\) times the channel part of \(O\).

So for every eigenvector \(z\) with \(z^TOz=1\), \(\partial\varepsilon/\partial\delta_{RL}\) is the sphere charge of that
channel in that state. It is \(|z_{RL}|^2\) for \(H^{(2)}\) and \(q_0+p^\gamma q_2\) for the full problem. At a fixed number
of electrons the band energy obeys \(\partial E_\text{band}/\partial V_\sigma=N_\sigma\) (Hellmann-Feynman). This is the
identity that makes the total energy below stationary.

## Where the shift enters

Both SCF routes ([[asr_class_scf]], [[asr_asa]]) build the potential parameters of every component, spin and \(l\) from the
radial equation in \(V\) at \(e_\nu\). For a +U component the d channel then gets `hubbard_shift`. Every later step reads
these parameters. So the shift reaches every route without further code:

| Part | How it sees the shift |
|---|---|
| `edc` chains | \(E-H(E)\) contains \(E_\nu\) and \(C-E_\nu\) only ([[asr_edc]]) |
| `ed3` chains | \(\varepsilon=E-E_\nu\); \(c\), \(o\), \(p\), \(\Delta\) stay ([[asr_ed3]]) |
| k space | \(H(\mathbf k)\) and \(O(\mathbf k)\) from the same parameters (`hsmall_k`) |
| spectral function | the same operator; `ordered_bands` builds \(H^{(2)}(\mathbf k)\) from it |
| pair interactions (EPI) | the species parameters with their shift; the path between two species interpolates them |
| DOS on the real axis | the same parameters |

Three places need the Hamiltonian's \(E_\nu\) and use the shifted one. The moments \(M_k\) are taken about it. The
band energy \(\sum_l(q_1+E_\nu Q_l)\) uses it. The contour starts `ebot_offset` below the lowest shifted \(E_\nu\). The
radial functions in the density are those of \(V\) at \(e_\nu\). They are the radial functions of \(V+V_\sigma\) at
\(E_\nu\), so the density formula does not change.

The mixing vector holds \(e_\nu\), the linearisation energy of the radial equation in \(V\). The update
\(e_\nu\to e_\nu+0.7\,M_1/M_0\) puts \(E_\nu\) at the centre of the occupied band in both pictures. The window check
(`clamp_enu`) acts on \(e_\nu\) and \(V\). It is the window of \(V+V_\sigma\) moved by \(V_\sigma\). When only the shift
changes, the radial functions stay, and the d band and its \(E_\nu\) move together.

The core states feel no shift. The free-atom start has no +U.

## Occupations

\(N_\sigma\) is the d sphere charge of spin \(\sigma\), the channel charge \(Q_2\) of the route. It is \(M_0\) for `edc` and
`[kspace] second_order`, and \(q_0+p^\gamma q_2\) for `ed3` and the full k-space problem. Only this choice couples to a
constant shift of the channel (the identity above), so only this choice keeps the energy stationary. In an alloy every
component (a species on a sublattice) has its own \(N_\sigma\) and its own shift. Species without `hubbard_u` get none.

## Self-consistency

The shift depends on the occupations. The code treats \(V_\sigma\) as part of the potential.

* \(V_{\sigma,\text{in}}\) of every +U component and spin is part of the Anderson mixing vector, next to the potentials,
  the \(e_\nu\) and the SRO drive.
* Each iteration gives \(V_{\sigma,\text{out}}=U_\text{eff}(1/2-N_\sigma/5)\) from the output d charges.
* The residual \(|V_{\sigma,\text{out}}-V_{\sigma,\text{in}}|\) (Ry) enters \(dV\). The step limit of the potentials (0.15 Ry)
  applies.
* In the metric of the Anderson fit, the shift weighs as a constant potential of its size on the sphere mesh. With
  weight 1 against the hundreds of mesh points of each potential, the fit ignored its residual but applied the fitted step
  of the potentials to it. In bcc Fe in k space the shift then ran out of \([-U_\text{eff}/2,U_\text{eff}/2]\) and the moment
  flipped. With the metric it stays in range.
* \(V_{\sigma,\text{in}}\) starts at zero, from free atoms and from a start potential without it.
* Far from self-consistency (\(dV\) near 0.5 Ry) the Anderson steps can still carry \(V_{\sigma,\text{in}}\) out of
  \([-U_\text{eff}/2,U_\text{eff}/2]\) for a few iterations, as they carry the potentials. The output shift stays in range.
  At the fixed point the shift is \(V_\sigma[N]\) (`test_hubbard`, `test_hubbard_scf`). The code does not clip the input
  to that range. The clip would be exact for \(H^{(2)}\), where \(N_\sigma\le5\), but not for the full ASA problem, where
  the sphere charge of a channel is not bounded by its number of orbitals.

A recomputation of the shift from the last output occupations without mixing would move it with step 1 while the rest
moves with `mixing`. Near a large d DOS at \(E_F\) the gain \(U_\text{eff}N_d(E_F)/5\) can exceed 1, and that iteration
would oscillate. In the Anderson vector the coupling between the shift and the potentials is part of the fit.

`save_potential` writes the shift of the next iteration as a block `# hubbard:` (one line per component, one value per
spin) after the potentials. `start_potential` reads it. A file without the block (an older file, or a run without +U)
starts the shift at zero. A run without +U skips the block. The \(E_\nu\) in the file is \(e_\nu\) of \(V\), so the file is
valid with and without +U.

## Total energy

The total energy keeps the Kohn-Sham form of [SCF and electrostatics](scf_electrostatics.html#total-energy): the output
density in the input potential. The shift is part of the input potential of the d channel. So the kinetic energy needs
\(-\sum_\sigma V_{\sigma,\text{in}}N_\sigma\) as well, and the +U energy of the output charges is added:

\[
E=E_\text{band}+\sum\varepsilon_\text{core}-\int n\,\tilde v_\text{in}-\sum_\sigma V_{\sigma,\text{in}}N_\sigma
+\tfrac12\int nV_H[n]+\int n\,\varepsilon_{xc}[n]+E_M+E_U[N].
\]

The report puts \(-\sum_\sigma V_{\sigma,\text{in}}N_\sigma\) into the double counting and \(E_U\) into its own term
(`+U energy`, `et_hubbard`; JSON key `hubbard`). At the fixed point \(V_{\sigma,\text{in}}=V_\sigma[N]\), and \(E\) is the
DFT+U functional with the fully localised double counting.

\(E\) is stationary in the input shift. With \(\partial E_\text{band}/\partial V_{\sigma,\text{in}}=N_\sigma\) and
\(\partial E_U/\partial N_\sigma=V_\sigma[N]\),

\[
\frac{\partial E}{\partial V_{\sigma,\text{in}}}=\big(V_\sigma[N]-V_{\sigma,\text{in}}\big)\frac{\partial N_\sigma}{\partial V_{\sigma,\text{in}}}
+\int(v_\text{out}-v_\text{in})\frac{\partial n}{\partial V_{\sigma,\text{in}}} ,
\]

which vanishes at self-consistency. The error of \(E\) is of second order in the residual of the shift, as for the
potential. The Fermi smearing adds its usual small term (the entropy is not included). In k space with tetrahedra the
identity holds to the finite-difference error (`test_hubbard`). In the recursion it holds to the error of the chains.

## Output

`asr.out` lists the +U energy as a row of the energy table (only in runs with +U). The component section shows
\(U_\text{eff}\) in eV and Ry, the shift \(V_\sigma\) and \(N_\sigma\) per spin. The listed \(E_\nu\) and \(C\) of the d channel
include the shift. `asr.json` has, per +U component, `hubbard` with `ueff_ry`, `shift_ry` and `nd_e`. The k-space parameter
file marks that its d \(E_\nu\) and \(C\) include the shift. The verbose SCF log prints \(N_\sigma\) and the shifts in and out
in every iteration.

## Limits

* Orbital average per spin: no orbital polarisation inside a spin channel, no off-diagonal occupations (see above).
* The d shell only (`hubbard_l = 2`). The basis has no f channel.
* Collinear spin. The shift is per spin channel.
* The pair interactions use the frozen self-consistent shifts of the species (force theorem). They do not include the
  change of \(E_U\) with the pair.
* \(U\) and \(J\) are input parameters. The code does not compute them.
