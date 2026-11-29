---
title: Theory
ordered_subpage: augmented_space.md
                 recursion.md
                 energy_dependent.md
                 scf_electrostatics.md
                 hubbard.md
                 spectral.md
---

# Theory

This chapter explains what the code computes and why the numerical methods
work, at the depth needed to interpret results and read the source. It is not a
substitute for the original papers (see [References](../appendix/references.html)).

| Page | Question it answers |
|---|---|
| [Augmented space](augmented_space.html) | How can disorder be averaged *exactly* with a single Hamiltonian? |
| [Recursion and terminators](recursion.html) | How is the Green function extracted, and why does depth matter? |
| [Hamiltonians](../hamiltonian/index.html) | Which Hamiltonian does the method run on, and which parameters does the code generate? (TB-LMTO-ASA is the only one implemented) |
| [Energy-dependent ASR](energy_dependent.html) | What are the production routes (`edc`, `ed3`) and the reference forms? |
| [SCF and electrostatics](scf_electrostatics.html) | How are charges, Fermi level, Madelung energy and mixing handled? |
| [DFT+U](hubbard.html) | How does the +U correction of the d shell enter the parameters, the SCF and the energy? |
| [Bloch spectral function](spectral.html) | How is \(A(\mathbf k,E)\) of a disordered alloy obtained from the recursion? |

## The pipeline

```text
 input.toml ─▶ species ─▶ radial solver ─▶ potential parameters (E_ν, C, √Δ, p, γ)
                                              │
        structure constants S^α  ◀────────────┘
                 │
                 ▼
   operator H (ordered: H(k) | disordered: augmented-space operator on a graph)
                 │
        Lanczos / Haydock recursion  →  (a_n, b_n)
                 │
     terminated continued fraction  →  G(z)  →  DOS, moments M_k over a contour
                 │
   charge density → Hartree + xc + Madelung → mixing ──┐
                 ▲                                       │
                 └───────────── self-consistency ◀───────┘
```
