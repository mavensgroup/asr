---
title: TB-LMTO-ASA
---

# TB-LMTO-ASA

This is the one Hamiltonian that `asr` implements at present. The method itself
([Theory](../theory/index.html)) does not depend on it; see
[Hamiltonians](index.html) for the interface.

The Hamiltonian is the second-order **tight-binding linear muffin-tin orbital**
Hamiltonian in the **atomic-sphere approximation** for an \(spd\) basis, in the
screened (\(\alpha\)) representation. *Every* parameter is generated inside
the code; nothing is read from tables, and nothing from other codes is used as
an input (Stuttgart's AMscf and Questaal are reference *code* only).

## From atom to potential parameters

For each species and each \(l\):

1. **Radial equation** ([[asr_radial]]). A scalar-relativistic
   Koelling–Harmon solver on a shifted logarithmic mesh
   \(r_i=b(e^{a(i-1)}-1)\), in Rydberg units (\(\hbar^2/2m=1\), \(e^2=2\),
   \(c=274.07\ldots\)):

   \[
   P'=MQ+\tfrac Pr,\qquad
   Q'=-\tfrac Qr+\Big[\tfrac{l(l+1)}{Mr^2}+V-E\Big]P,\qquad M=1+\tfrac{E-V}{c^2}.
   \]

   As \(c\to\infty\) this is the Schrödinger equation. The energy derivatives
   \(\dot\phi\) and \(\ddot\phi\) are obtained **exactly** from the variational
   equations, not by finite differences.
   `relativistic = false` selects the non-relativistic limit.

2. **Parameters** ([[asr_potpar]]) at the sphere radius \(S\), through Wronskians of
   the bare \(K\) and \(J\) functions with the normalised \(\phi\) and
   \(\dot\phi\) (\(\langle\phi|\dot\phi\rangle=0\)):

   \[
   C=E_\nu-\frac{W\{K,\phi\}}{W\{K,\dot\phi\}},\quad
   \sqrt\Delta=-\sqrt{\frac{(S/w)^{2l+1}}{2S}}\;\frac1{W\{K,\dot\phi\}},\quad
   \gamma=(S/w)^{2l+1}\frac{W\{J,\dot\phi\}}{W\{K,\dot\phi\}},\quad
   p=\langle\dot\phi|\dot\phi\rangle ,
   \]

   with \(w\) the average Wigner–Seitz radius.

## Structure constants

[[asr_strconst]] and [[asr_lmto_cell]] build the bare canonical (\(\kappa=0\))
structure constants \(S^0\) on a finite cluster around each atom and screen them
with the Andersen–Jepsen transformation

\[
S^\alpha=S^0\,(1-\alpha S^0)^{-1},\qquad
\alpha_l=\frac{\sigma^{2l+1}}{2(2l+1)}\ \text{(hard-core)},
\]

with `sigma` = 0.7 by default, or the *standard* TB-LMTO set
\(\alpha=(0.3485,\,0.05303,\,0.010714)\) for s, p, d. The real spherical
harmonics and the Gaunt coefficients ([[asr_harmonics]]) are computed by exact quadrature, so
nothing depends on tabulated Clebsch–Gordan data.

!!! note "Orbital order"
    Within an l-shell the order is \(m=-l..l\): s | p(y,z,x) | d(xy, yz, 3z²−r²,
    xz, x²−y²) — the Stuttgart/INFO order.

## Unequal spheres

The spheres may have one radius per sublattice ([Sphere radii](../input/structure.html#sphere-radii)). The length
scale \(w\) of \(K\), \(J\), \(S^0\) and \(\alpha\) stays the average Wigner-Seitz radius. Each sphere computes its
parameters at its own radius \(S_R\). Its \(\gamma_{Rl}\) and \(\Delta_{Rl}\) therefore carry the factor
\((S_R/w)^{2l+1}\). Its \(C\) and \(p\) carry no such factor (`test_empty_spheres` checks this scaling).

Both methods scale the screening constants with the sphere:

| | screening constants of site \(R\) | with unequal spheres |
|---|---|---|
| `method = "asr"` (both routes) | the standard set times \((S_R/w)^{2l+1}\) | one set per sublattice |
| `kspace`, default | hard spheres of radius `sigma` \(\times S_R\) | scale with \((S_R/w)^{2l+1}\) |
| `kspace`, `std_alpha = true` | the standard set times \((S_R/w)^{2l+1}\) | the recursion's sets |

With equal spheres every row is one set for all sites, and the first row is the standard set itself. The full ASA
problem of `kspace` (without `second_order`) does not depend on \(\alpha\), apart from the truncation of \(S^\alpha\)
on its cluster. \(H^{(2)}\) depends on \(\alpha\) at third order. The recursion and `kspace` with
`second_order = true` and `std_alpha = true` therefore solve the same Hamiltonian for unequal spheres too. This pair is
the cross-check of an ordered structure with empty spheres.

All components of one sublattice share its set. \(S^\alpha\) then does not depend on the configuration, as the
augmented space requires. Two sites share a table of structure constants only when a translation maps the sets too.

!!! note "Why the set follows the sphere"
    The standard set is fixed in units of the sphere radius. Its hard cores are about 0.7 of the radius
    (0.697, 0.683, 0.640 for s, p, d). One fixed set in units of \(w\) puts the hard core of a small sphere outside
    the sphere. Take fcc Pd with empty spheres in the octahedral holes, \(S_E = 0.63\,w\). There the fixed set lies
    above the empty sphere's own \(\gamma\) in s, p and d. The E levels of the \(\alpha\) representation then sit 10
    to 19 Ry above \(E_\nu\) in p and d. The chains must resolve this wider spectrum, and \(S^\alpha\) decays
    more slowly. Scaled with \((S_R/w)^{2l+1}\), the set keeps the equal-sphere relation in every sphere. This is also
    Questaal's default: hard cores of 0.7 times each sphere's own radius. `common_alpha = true` (section `[asr]`) restores
    the fixed set for comparison.

## The Hamiltonian

In the \(\alpha\) representation

\[
h=(C-E_\nu)+\sqrt\Delta\,S^\alpha\sqrt\Delta,\qquad
H^{(2)}=E_\nu+h-h\,o\,h,
\]

with \(o^\alpha=\dfrac{\gamma-\alpha}{(\gamma-\alpha)(E_\nu-C)-\Delta}\)
(as in the Stuttgart `makpph`). For an ordered crystal the \(9\times9\) block
\(H(\mathbf k)\) is built in [[asr_lmto_ham]] (one atom) or [[asr_lmto_cell]] (general
cell, per-species parameters and screening) and integrated over the Brillouin
zone with the linear tetrahedron method ([[asr_tetra]]).

For disordered alloys the structure constants must not depend on the local
composition, so **one common screening** is used for all species
([[asr_lmto_alloy]]); species enter only through the site-diagonal random
parameters \(c\), \(\sqrt\Delta\), \(o\), \(E_\nu\), which become operators
\(X_B+(X_A-X_B)\,\mathcal M_R\) in the augmented space. The matrix-free
operator application is [[asr_augorb]] and the point-group reduced version is
[[asr_augsym]]. [[asr_lmto_realization]] applies the same Hamiltonian to a *single
numerical realisation* and optionally implements the third-order ASA
Hamiltonian:

\[
H^{(3)}=H^{(2)}+h\,o\,h\,o\,h-\tfrac12\,(h\,p\,h\,h+h\,h\,p\,h),\quad p=p^\gamma .
\]

!!! warning "Conventions that were each a bug once"
    1. Stuttgart `ctrl` files store \(c\), \(\sqrt\Delta\), \(p\) in the **gamma
       representation**; they must be transformed to the structure-constant
       \(\alpha\) with `pptrns` before use. Skipping the transformation placed
       the p band at +3 Ry.
    2. \(S\) enters with sign **+**; the sign of \(\sqrt\Delta(p)\) is a pure gauge.
    3. A finite-cluster \(S^\alpha\) row is Hermitian only to truncation error, so the
       Bloch sum is Hermitianised.

## What is *not* included

* No combined correction and no downfolding; the basis is s, p, d.
* Collinear spin only; non-collinear magnetism needs the complex-Hermitian
  recursion first.
* Spherical (ASA) potentials; no full-potential terms.
