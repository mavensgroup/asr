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

The two methods choose the screening constants differently:

| | screening constants of site \(R\) | with unequal spheres |
|---|---|---|
| `method = "asr"` (both routes) | the standard set, one for every site | the same on every site |
| `kspace`, default | hard spheres of radius `sigma` \(\times S_R\) | scale with \((S_R/w)^{2l+1}\) |
| `kspace`, `std_alpha = true` | the standard set, one for every site | the same on every site |

With equal spheres every row is one set for all sites. The full ASA problem of `kspace` (without `second_order`) does
not depend on \(\alpha\), apart from the truncation of \(S^\alpha\) on its cluster. \(H^{(2)}\) depends on \(\alpha\) at
third order. The recursion and `kspace` with `second_order = true` and `std_alpha = true` therefore solve the same
Hamiltonian for unequal spheres too. This pair is the cross-check of an ordered structure with empty spheres.

!!! note "Small spheres and the standard set"
    The standard set is fixed in units of \(w\). Inside a small sphere it is large next to the sphere's own
    \(\gamma\propto(S_R/w)^{2l+1}\). An empty sphere with \(S_R=0.75\,w\) sees a d constant 4.2 times larger than an
    equal sphere does. The overlap \(o^\alpha\) is the small parameter of \(H^{(2)}\). It grows with \(\gamma-\alpha\).
    The third-order error of \(H^{(2)}\) is therefore larger in small spheres. A set scaled with \((S_R/w)^{2l+1}\) per
    site would keep the equal-sphere relation in every sphere. It is not implemented.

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
