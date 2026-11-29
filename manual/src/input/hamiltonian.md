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
| `z` | yes | Atomic number |
| `nval` | yes | Number of valence electrons |
| `konfig` | no | `[ns, np, nd, nf]`: valence principal quantum numbers, e.g. `[4, 4, 3, 4]` for Fe |
| `occupations` | no | `[n_s, n_d]` of the neutral-atom start, e.g. `[2.0, 6.0]` for Fe |
| `spin_sign` | no (`1`) | `1` or `-1`: sign of the start polarisation of this species |
| `hubbard_u` | no | \(U\) of the d shell in **eV**, \(\ge 0\). Switches on DFT+U for this species ([DFT+U](../theory/hubbard.html)) |
| `hubbard_j` | no (`0`) | \(J\) in **eV**, \(0\le J\le U\). Needs `hubbard_u`. The code uses \(U_\text{eff}=U-J\) |
| `hubbard_l` | no (`2`) | The shell of the correction. Only `2` (d) is supported. Needs `hubbard_u` |

Concentrations are not here; they live in `[[sublattice]]`.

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
| `tolerance` | `1e-5` (`1e-6` for `kspace`) | Convergence of the potential, Ry |
| `max_iterations` | `60` (`100` for `kspace`) | Iteration limit |

Keys read with `method = "asr"` only:

| Key | Default | Meaning |
|---|---|---|
| `sim_beta` | `1.0` | Hardness of the screened-impurity (SIM) charge-excess model, \(0\le\beta<\) the lattice maximum (about 1.39 on bcc). The net charge of a sphere is screened by its first shell, \(V=-\beta\,2q_\text{net}/R_1\) (Ry). With `[[sro]]` it also sets the screened potential of the SRO modes (closure of the first-shell order). See [Electrostatics](../theory/scf_electrostatics.html) |
| `mixing_restart` | = `mixing` | Linear step after an Anderson restart; smaller for stiff charge-transfer maps. With `[[sro]]` the SRO potential is iterated in its own variable (the drive \(u=\delta b\), saved in the potential file), which keeps strong clustering stable |
| `save_potential` | — | File written every iteration |
| `start_potential` | — | Start from a saved potential |

An exit with code 3 means the SCF did not converge within `max_iterations`.
