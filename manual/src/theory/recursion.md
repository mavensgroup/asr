---
title: Recursion and terminators
---

# Recursion and terminators

## Lanczos / Haydock recursion

For a Hermitian operator \(H\) and a start vector \(u_1\), the Lanczos process
builds an orthonormal basis \(\{u_n\}\) in which \(H\) is tridiagonal:

\[
H|u_n\rangle=b_{n-1}|u_{n-1}\rangle+a_n|u_n\rangle+b_n|u_{n+1}\rangle .
\]

Vectors are normalised, so Haydock's \(\beta_n^2\) (unnormalised form) is
\(b_n^2\) here. Only a routine `apply(H, v)` is required; this is the abstract
interface of [[asr_operator]] and the reason **the same recursion code serves
tight-binding, LMTO and augmented-space operators** — the operator is matrix-free.
The implementation is [[asr_recursion]].

!!! note "Real symmetric today"
    The recursion is real-symmetric and scalar. Block and complex-Hermitian
    versions are needed for degenerate orbitals and non-collinear magnetism
    and are on the [roadmap](../appendix/roadmap.html).

## Continued fraction

The diagonal element of the resolvent is

\[
G_{11}(z)=\cfrac{1}{z-a_1-\cfrac{b_1^2}{z-a_2-\cfrac{b_2^2}{z-a_3-\dots}}} ,
\qquad \mathrm{LDOS}(E)=-\tfrac1\pi\,\mathrm{Im}\,G_{11}(E+i\eta) .
\]

[[asr_greens]] evaluates it from the bottom up with a *tail* \(t(z)\)
replacing the unknown part after level \(n\). If \(t\) is wrong, the
unresolved structure of the spectrum is missing: **depth, not the tail, is the
lever** — see below.

## Terminators

A terminator is a pair *(explicit extended coefficients, asymptotic tail)*
([[asr_terminator]]). Asymptotes \(a_\infty,b_\infty\):

| Asymptote | Rule |
|---|---|
| `last` | the last computed \((a_n,b_n)\) |
| `avg2` | average of the last two levels |
| Beer–Pettifor (`bp`) | \((A,B)\) such that the denominator of the terminated fraction vanishes exactly at both band edges \(A\pm2B\) — no loss of spectral weight; solved by fixed-point iteration from the `avg2` start |
| period 2 | levels repeat with period 2; the link \(b_n\) is exact |

The square-root tail of \((a_\infty,b_\infty)\) is

\[
t(z)=\frac{(z-a_\infty)-\sqrt{(z-a_\infty)^2-4b_\infty^2}}{2}.
\]

Joiners: *butt* (none) or *Luchini–Nex* (linear interpolation of the coefficients from
\((a_n,b_n)\) to \((a_\infty,b_\infty)\) over `ninterp` levels, then held constant).

!!! warning "Luchini–Nex is unverified"
    The implementation follows the published *description* via secondary
    sources. It has **not** been compared with the original paper. Treat results
    that depend on this joiner with care.

The energy-dependent route uses `hull`, `bp`, `avg2` and `gap` tails ([[asr_chain]]), the
`ed_terminator` key. The default is `hull`.

`test_gap_tail` measures the tails on gapped diatomic chains against the exact Green function. In a gap of 0.12 Ry
(15 kT at `fermi_kt` = 0.008) every tail converges exponentially with the depth. The electron count and the band energy
are within \(10^{-7}\) at 48 steps and within \(10^{-9}\) at 72 steps. `gap` brings \(D_T(E_F)\) 4 to 20 times closer at
24 and 36 steps, but not the energy. At 48 steps both tails are equally good. A hard wall at 8 cells moves the energy by \(3\times10^{-6}\) Ry. So on these chains
neither the tail nor the wall comes near the mRy scale.

| Tail | Rule on the chain at one contour energy |
|---|---|
| `hull` | The band edges are the extreme Ritz values of the chain itself. There is no fixed point and no end-site shift. |
| `bp` | The Beer–Pettifor fixed point. The last diagonal element is shifted to \(a_m - B\). |
| `avg2` | The average of the last two levels. |
| `gap` | Experimental. Where the Ritz values of the chain leave a gap at \(E_F\), two square-root bands bridge it: one from the lowest Ritz value to the last one below \(E_F\), one from the first one above to the highest. Their weights are the shares of Ritz values below and above \(E_F\). In a metal, or at a node far from the real axis, it is `hull`. |
| `exact` | Diagnostic reference, route `ed3` only. No chain. Each contour energy solves \(K'(z)\,x = a\) and \(K'(z)\,y = v\) on the same cluster by restarted GMRES. The true residual must fall below \(10^{-10}\). The result is the limit of an infinitely deep chain on this cluster. A run with `exact` and one with a tail differ only by the chain and tail error. The output reports the solves, the largest residual and the symmetry \(\langle v \vert x\rangle - \langle a \vert y\rangle\). It costs several times a chain run. |

!!! warning "Why `bp` is not the default"
    On an energy-dependent chain the coefficients are complex. The `bp` end-site
    shift can then split off a bound state. Its pole can lie very close to a
    contour node. The Green function of that chain stays continuous, but it
    becomes very steep in energy. In the Fe66Ni14Cr20 fcc run at levels 4 this
    made \(N(E_F)\) and the Cr charge jump. The SCF stalled for 72 iterations.
    With `hull` the same run converged in 6 iterations.

    The exact \(G_c(z)\) is the resolvent of a real symmetric operator, so it
    obeys the Nevanlinna bound \(|dG/dz| \le -\mathrm{Im}\,G/\mathrm{Im}\,z\).
    `test_terminators` checks this bound on two real Cr e_g chains. `hull`
    reaches 0.41 of the bound. `bp` exceeds it by a factor of about 1000. No
    general repair of `bp` was found. The `bp` tail is kept for comparison only.

    `bp` was first chosen because `hull` is too narrow on very short chains
    (4 to 6 steps). Production chains have 24 or 36 steps. There all tails agree
    within 0.005 muB.

## What the measurements say

Measured against exact k-space truth (max \(|\Delta\mathrm{LDOS}|\),
`app/term_bench`, `test_terminators`):

* sc, fcc: all single-band terminators agree within a few percent once depth ≥ 16;
  depth limits accuracy.
* bcc: nothing helps; ≈ 5·10⁻³ at depth 60 for every one-band tail (van Hove
  singularity at band centre, oscillating \(b_n^2\)). *Open problem.*
* gapped B2 compound: period-2 tail is 1–3 orders of magnitude better than any
  one-band tail (e.g. 1.9·10⁻² vs 2.7·10⁻⁵ at depth 60).
* Real d band (ordered Ag, LMTO): no terminator rescues shallow depth; ≈ 1 %
  LDOS error needs depth ≈ 40. The augmented space reaches only ~10–20 levels.

The consequence for the disordered code: use the highest `levels` the machine
allows, check LDOS convergence in `levels`, and treat features narrower than the
depth-limited resolution as unreliable. See the
[Convergence guide](../guides/convergence.html).

## Contour integration

Occupied moments are evaluated on the complex plane, where the continued fraction is
analytic and smooth:

\[
M_k=-\frac1\pi\,\mathrm{Im}\int_C (z-E_\nu)^k\,G(z)\,dz
=\int_{E_\text{bot}}^{E_F}(E-E_\nu)^k N(E)\,dE ,
\]

where \(C\) is a semicircle in the upper half-plane from \(E_\text{bot}\) to
\(E_F\), integrated by Gauss–Legendre in the angle ([[asr_contour]],
`contour_points`). For a finite temperature `fermi_kt` the contour is
extended by Matsubara poles (`contour_nodes_fermi`, `fermi_poles`).

### Fermi temperature and resolution

The Matsubara poles lie at \(\mu + i(2n+1)\pi kT\). The lowest one is \(\pi kT\) above the
real axis. A chain of \(m\) steps resolves structure of about \(W/m\) in a band of width \(W\).
At a node closer to the axis \(G\) depends on the terminator. It also depends on the position
of the chain's quasi-discrete poles relative to \(E_F\). These positions move with \(m\). The
total energy then oscillates with the number of steps. In a magnetic compound with empty
spheres this oscillation reached 2 mRy per site at `fermi_kt` = 0.001 and 60 to 72 steps. At
`fermi_kt` = 0.008 it fell to 0.16 mRy per site. The charges and moments hardly depend on it.

A larger \(kT\) adds the Sommerfeld term to the energy. At a fixed electron count

\[
E(T) = E_0 + \frac{\pi^2}{6}(kT)^2 D(\mu) + O(T^4).
\]

This also holds for the self-consistent Kohn-Sham energy. The energy is stationary in the
density, so the change of the density enters at order \(T^4\). The code evaluates the thermally
broadened DOS

\[
D_T(\mu) = \int \Big(-\frac{\partial f}{\partial E}\Big) n(E)\,dE
\]

on its own contour (`contour_nodes_fermi_dos`). The function \(-\partial f/\partial E\) decays on both
sides. So the path is one line at the height of the Fermi contour, plus the Matsubara points.
These are double poles of \(-\partial f/\partial z\) with residue \(-kT\,G'(z_n)\). A central difference
gives \(G'(z_n)\). The chains run at full depth for this step. \(D_T\) differs from \(D\) by order
\(T^2\). So \(E_0 = E(T) - \tfrac{\pi^2}{6}(kT)^2 D_T\) is correct to order \(T^4\). The remainder at a fixed
electron count is

\[
E(T) - \frac{\pi^2}{6}(kT)^2 D_T - E_0 = \pi^4 (kT)^4 \Big[\frac{11}{360} D'' - \frac{1}{72}\frac{D'^2}{D}\Big] + O(T^6),
\]

with \(D\), \(D'\) and \(D''\) at the Fermi level of \(T = 0\). The plain DOS \(D(\mu)\) in place of \(D_T\) leaves
\(7/120\) instead of \(11/360\). `test_contour` checks \(D_T\) on discrete levels to \(10^{-6}\). It checks this
remainder on a semicircular band to 2 %.

The rule for \(kT\) follows from the decay of the chain error. At the Matsubara point \(\mu + i\pi kT\) the error of
\(G\) falls as \(\exp(-\alpha)\), with

\[
\alpha = \frac{4\pi m\,kT}{W_\mathrm{eff}}, \qquad W_\mathrm{eff} = 2\sqrt{(E_+ - \mu)(\mu - E_-)}.
\]

Here \(E_-\) and \(E_+\) are the edges of the whole chain spectrum, not of the d band. The ringing of the energy with
\(m\) scales with \(\alpha/\sinh\alpha\). It does not shrink until \(\alpha > 1\). For energy differences of 0.25 mRy
per site choose \(\alpha \approx 4.5\):

\[
kT \approx \frac{4.5\,W_\mathrm{eff}}{4\pi m}.
\]

With \(W_\mathrm{eff} \approx 1.7\) Ry this gives about 9 mRy at 66 to 72 steps. The \(T^4\) remainder is then a few
\(10^{-2}\) mRy per site. At 36 steps the rule asks for about 17 mRy. The \(T^4\) remainder is then too large. So the
energy route `ed3` needs about 65 steps or more for energy differences at this accuracy.

The code checks the resolution itself, in two ways.

* **The energy.** After the last iteration the code evaluates \(E_\mathrm{tot}\) again at the input potential of that
  iteration, with the chains cut by 4 and 8 steps. Each of these passes repeats the \(E_F\) search, the densities and the
  energy, without mixing. The spread of the three energies is the depth uncertainty of \(E_\mathrm{tot}\). The energy counts
  as resolved when the spread stays below 0.25 mRy per site. Otherwise `asr.out` carries a warning. The check costs two
  passes of the contour. `[asr] depth_check = false` switches it off.
* **The Sommerfeld term.** The code evaluates \(D_T\) at full depth and with the chains cut by 4 and 8 steps. Its spread
  times \(\tfrac{\pi^2}{6}(kT)^2\) is the depth uncertainty of the correction to \(T = 0\). \(E_0\) counts as reliable
  when all three values are positive and the spread stays below 5 % of \(D_T\).

The second check alone is not enough. In a magnetic compound with empty spheres (96 steps, `fermi_kt` = 0.008) it gave
0.006 mRy per site. Going from 96 to 120 steps moved the energy by 1 mRy per site. The cut depths only shorten chains that
run to the full depth. With `depth_tol` > 0 the other chains stop early anyway. At `fermi_kt` = 0.001 this happens often: a d metal with \(E_F\) on a steep edge of the d
band gave \(D_T\) between 480 and 1560 states per Ry against 32. The thermal DOS step then costs about 6 % of the
contour time.

### Resolution depth

The exact cluster reference (`ed_terminator = "exact"`) shows where the chain error of the energy comes from. In a
magnetic compound with empty spheres, at 96 steps and `fermi_kt` = 0.008, 85 to 100 % of it sits in the lowest Matsubara
nodes, at \(\pi kT\) and \(3\pi kT\) above \(E_F\). The other nodes are converged at 96 steps. The error was 1.5 mRy per site in
one magnetic order and 0.2 mRy in the other. So the energy difference of the two orders had the wrong sign. At 192 steps
both errors fell to about 0.1 mRy per site. At levels 4 the finite cluster changed the node values about 100 times less
than the chain did.

A chain at the energy \(z\) converges as \(\rho^{-2m}\). Here

\[
\rho = \big|\xi + \sqrt{\xi^2 - 1}\big|, \qquad \xi = \frac{z - c}{2B},
\]

and \(c\), \(B\) are the centre and the quarter width of the chain's own Ritz hull. This is the classical rate of a
polynomial approximation of \(1/(z - x)\) on the segment \([c - 2B, c + 2B]\). Near the real axis \(2\ln\rho \approx 4\,\mathrm{Im}\,z / W\).
With `[asr] resolve_eps` = \(\varepsilon\) > 0 a chain that reaches `recursion_steps` goes on until

\[
m \ge \frac{\ln(1/\varepsilon)}{2 \ln\rho}.
\]

The hull is recomputed at each new target, and a target grows by at least 8 steps. `max_steps` caps the depth (default
4 `recursion_steps`). Every contour node has its own chain on the energy-dependent routes. So only the few nodes near the
axis get deep chains, and the cost stays close to that of `recursion_steps`. `asr.out` reports how many chains went deeper
and the deepest one. The rule is an upper bound. `test_resolve_depth` checks it on the centre of the square lattice, whose
tail is not exact. At the chosen depth the error of \(G\) stays below \(0.03\,\varepsilon\), because the hull tail speeds up
the convergence. With the rule on, the energy depth check cuts only `recursion_steps`. It then measures the nodes far from
the axis.

## Reference methods

Independent of the continued-fraction machinery the code provides:

* [[asr_kspace]]: exact k-space Green function of ordered cubic NN bands,
* [[asr_kpm]]: Kernel Polynomial Method (Chebyshev, stochastic trace, Jackson
  kernel) used as ground truth for large disordered supercells,
* [[asr_lmto_realization]]: one random realisation of the LMTO alloy on a
  periodic supercell, for comparison with the augmented-space recursion.
