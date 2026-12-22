---
title: Hamiltonian (TB-LMTO-ASA)
---

# Input: Hamiltonian

These keys belong to the Hamiltonian, not to the method. Today the only
Hamiltonian is [TB-LMTO-ASA](../hamiltonian/tb_lmto_asa.html), so they are
documented for it. A second Hamiltonian would bring its own species block
and a selector key ([Adding a Hamiltonian](../hamiltonian/adding.html)).

## `[[species]]`

The atomic data from which the code generates all potential parameters itself
(radial solver, free-atom start). Any number of entries, unique symbols.

| Key | Required | Meaning |
|---|---|---|
| `symbol` | yes | Label; matches `species` in `[[sublattice]]` / `[[site]]` |
| `z` | yes | Atomic number; `0` is an empty sphere ([below](#empty-spheres-and-vacancies)) |
| `nval` | yes | Number of valence electrons, \(1\le\) `nval` \(\le z\); `0` with `z = 0` |
| `konfig` | no | `[ns, np, nd, nf]`: valence principal quantum numbers, e.g. `[4, 4, 3, 4]` for Fe (the default); `[1, 2, 3, 4]` (no core) for `z = 0` |
| `occupations` | no | `[n_s, n_d]` of the neutral-atom start, e.g. `[2.0, 6.0]` for Fe; `[0, 0]` for `z = 0` |
| `spin_sign` | no (`1`) | `1`, `-1` or `0`: sign of the start polarisation of this species; `0` starts it unpolarised |
| `hubbard_u` | no | \(U\) of the d shell in **eV**, \(\ge 0\). Switches on DFT+U for this species ([DFT+U](../theory/hubbard.html)) |
| `hubbard_j` | no (`0`) | \(J\) in **eV**, \(0\le J\le U\). Needs `hubbard_u`. The code uses \(U_\text{eff}=U-J\) |
| `hubbard_l` | no (`2`) | The shell of the correction. Only `2` (d) is supported. Needs `hubbard_u` |

Concentrations are not here; they live in `[[sublattice]]`.

### Empty spheres and vacancies

A species with `z = 0` and `nval = 0` has no nucleus, no core and no electrons of its own. It is an **empty sphere**: an
ASA sphere on an interstitial site. It holds the charge that spills out of the atoms. The same species is also the
**vacancy** component of a partly filled site, as one more species in its `[[sublattice]]` with a concentration. Its sphere
still has a potential, a valence charge (from the neighbours) and its own potential parameters.

* `konfig` defaults to `[1, 2, 3, 4]`: the s, p and d branches without nodes, so no core. The reader rejects a `konfig`
  with core states.
* `occupations` defaults to `[0, 0]`. The reader rejects other values.
* There is no free atom. The start potential is the constant \(-0.5\) Ry, with \(E_\nu=-0.4\) Ry and no spin splitting.
  The first iteration fills the sphere from the neighbours.
* `hubbard_u` needs an atom (`z > 0`). The structure needs at least one atom.
* Empty spheres usually need unequal sphere radii: give `radius` on every `[[sublattice]]`
  ([Sphere radii](structure.html#sphere-radii)).

```toml
[[species]]
symbol = "E"
z = 0
nval = 0
```

!!! note "Screening of a vacancy"
    In a partly filled site, the same screened-impurity term screens the charge deviation of the vacancy component as
    that of any other component (`sim_beta`, [Electrostatics](../theory/scf_electrostatics.html)). Its radius \(R_1\) is the
    first shell of the whole structure. Empty spheres on interstitial sites can shorten this shell. A screening model made
    for vacancies is not implemented.

### DFT+U

`hubbard_u` and `hubbard_j` are in eV, because published values of \(U\) are in eV. Every other energy of the input is
in Ry. The reader converts \(U_\text{eff}=U-J\) to Ry once (1 Ry = 13.605693123 eV). The correction is the
Dudarev form with the fully localised double counting. It uses the orbital-averaged d occupation of each spin. It works
with every `xc`, with both routes of `method = "asr"` and with `method = "kspace"`. A species without `hubbard_u` has no
correction. `hubbard_u = 0` (or \(J=U\)) gives the plain functional bit for bit. The free-atom start has no correction.
The shift starts at zero and is iterated with the potentials. `save_potential` stores it. `start_potential` reads it
back.

```toml
[[species]]
symbol = "Mn"
z = 25
nval = 7
konfig = [4, 4, 3, 4]
occupations = [2.0, 5.0]
hubbard_u = 4.0      # eV
hubbard_j = 0.0      # eV (default); U_eff = 4 eV
```

The resolved input in `asr.out` lists `hubbard_u`, `hubbard_j` and `hubbard_l` for every species that sets
`hubbard_u`. The report shows \(U_\text{eff}\), the shift and the d charge per spin of each +U component, and the
+U energy as its own term.

## `[scf]`

| Key | Default | Meaning |
|---|---|---|
| `spin` | `1` | `1` non-magnetic, `2` collinear spin-polarised |
| `xc` | `vbh` | libxc functional name: `vbh`, `vwn`, `pw`, `pwmod`, or `pbe` |
| `relativistic` | `true` | Scalar-relativistic radial solver; `false` is the non-relativistic limit |
| `zeta0` | `0.1` (`0.4` for `kspace`) | Initial spin polarisation (seed) |
| `mixing` | `0.3` | Anderson mixing parameter |
| `tolerance` | `1e-5` (`1e-6` for `kspace`) | Convergence of the potential, Ry. With `asr` two iterations in a row must lie below it. The net charges and moments must have settled too: their last change, times the number of such steps that the residual still needs, must be below 100 × `tolerance` (e and \(\mu_B\)). Near a magnetic instability a small residual alone does not show this |
| `max_iterations` | `60` (`100` for `kspace`) | Iteration limit |
| `mix_metric` | `"radial"` | Weight of each entry in the Anderson metric. `"radial"` weights a mesh point by \((r/(1+r))^2\) and each \(E_\nu\) by 1. `"valence"` weights an entry by the valence charge it acts on: a mesh point by the valence density times the volume element, an \(E_\nu\) by the charge of its channel, a +U shift by the charge of its shell. Optional, not a tested default |
| `step_limit` | `"point"` | Limit on one mixing step. `"point"` holds each mesh point to 0.15 Ry. `"norm"` scales the whole step so that the largest weighted RMS step of a sphere is 0.15 Ry. From free atoms `"norm"` can overshoot, because large residuals in regions of small weight take the full step. Optional |
| `converge_enu` | `false` | `true`: the run stops only when the largest \(E_\nu\) residual is also below `tolerance`. The report always shows the last \(E_\nu\) residual |

Keys read with `method = "asr"` only:

| Key | Default | Meaning |
|---|---|---|
| `sim_beta` | `1.0` | Hardness of the screened-impurity (SIM) charge-excess model, \(0\le\beta<\) the lattice maximum (about 1.39 on bcc). The net charge of a sphere is screened by its first shell, \(V=-\beta\,2q_\text{net}/R_1\) (Ry). With `[[sro]]` it also sets the screened potential of the SRO modes (closure of the first-shell order). See [Electrostatics](../theory/scf_electrostatics.html) |
| `mixing_restart` | = `mixing` | Linear step after an Anderson restart; smaller for stiff charge-transfer maps. With `[[sro]]` the SRO potential is iterated in its own variable (the drive \(u=\delta b\), saved in the potential file), which keeps strong clustering stable |
| `save_potential` | — | File written every iteration |
| `start` | `"endpoints"` if a sublattice holds two or more species, else `"atoms"` | Start potential. `"endpoints"`: before the alloy run, one ordered SCF per species of every disordered sublattice, on the same structure, lattice constant and spheres. That species sits alone on its sublattice; every other disordered sublattice holds its majority species. Each component then starts from its converged end-member potential (ordered sublattices: the concentration-weighted mean over the end-member runs). The end-member potentials are kept as `start_<sublattice>_<species>.pot`, the joined start as `start_endpoints.pot`. `"atoms"`: superposed free atoms. A free-atom start can put about 1 e of charge transfer on the components in the first iteration; where a component has a large d DOS at the Fermi level, the SCF may then not recover |
| `start_potential` | — | Start from a saved potential (excludes `start`) |

An exit with code 3 means the SCF did not converge within `max_iterations`.
