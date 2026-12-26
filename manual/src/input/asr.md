---
title: Recursion and disorder (method = "asr")
---

# Input: the recursion

`method = "asr"` is the default. The keys below are read only for it.

## `[asr]`

### Augmented space

The recursion runs on a cluster of sites about the start site. It holds every site that `levels` can reach: the radius is
2 `levels` times the longest bond within `cluster_radius` (or `[spectral] rmax` if that is larger). Nothing wraps around, and
there is no size to converge. The key `supercell` of earlier versions is read and ignored.

| Key | Default | Meaning |
|---|---|---|
| `levels` | `4` | Recursion depth, ≥ 2 |
| `recursion_steps` | `200` with route `ed3`, `0` with route `edc` | Lanczos steps; `0` = `levels`; otherwise ≥ `levels`. With `levels` steps only, soft moments are far too small or vanish ([Convergence](../guides/convergence.html)) |
| `rank` | `1` | Maximum number of simultaneously flipped sites in an augmented-space state (≥ 0). Sites beyond are an average medium. Rank 2 is a refinement; for soft-moment alloys it changes moments by several percent ([Convergence](../guides/convergence.html)) |
| `flip_radius` | `99` | Only sites within this distance may flip |
| `cluster_radius`, `inversion_radius` | `1.2`, `0.0` | Real-space cluster for the structure constants and for their inversion (in `alat`; `0.0` keeps `cluster_radius`). See the warning below |

!!! warning "`cluster_radius` on a decorated graph"
    `cluster_radius` is in units of `alat`, the constant of the graph lattice. A decorated cell with `period = 2` uses
    a graph of half the conventional constant. The default 1.2 then covers only 0.6 of the conventional constant. Empty
    spheres on interstitial sites make this worse: the nearest bonds of an atom may all go to empty spheres. Example: fcc Pd
    with empty spheres on the octahedral sites, on the sc graph of \(a/2\). The Pd-Pd bond is 1.414 `alat` and lies outside
    1.2. The recursion then had no Pd-Pd hopping. The run checks this. Every atom must have another atom within
    `cluster_radius`. Otherwise `asr.out` carries a warning. Set `cluster_radius` to at least 1.2 times the conventional
    constant, here 2.4. k space keeps \(S^\alpha\) within four average Wigner-Seitz radii instead. Compare the two only with
    ranges that hold the same shells.

### Energy integration

| Key | Default | Meaning |
|---|---|---|
| `contour_points` | `32` | Gauss–Legendre nodes on the complex-energy contour |
| `fermi_kt` | `0.001` | Electronic temperature (Ry); gives a smooth \(N(E_F)\). The report adds the energy at \(T = 0\). For energy differences take about 0.008 ([Recursion and terminators](../theory/recursion.html)) |
| `fermi_poles` | `0` | Matsubara poles enclosed (0 = automatic, range 0 to 200) |
| `ed_terminator` | `hull` | Tail of each chain: `hull`, `bp`, `avg2`, `gap` (experimental, gapped spectra), `exact` (diagnostic: a converged linear solve on the cluster, route `ed3`, `energy_block = 0`). Keep `hull` ([Recursion and terminators](../theory/recursion.html)) |
| `depth_tol` | `1e-5` | A chain stops early when \(G\) changes by less than this; `levels` is the maximum |
| `chain_tol` | `0` | Route `ed3`: stop each contour chain when its share of the node's energy and charge has changed by less than this over the last 16 steps (Ry and electrons per site per node). The thermal DOS chains follow their share of the energy at \(T=0\). 0 = off; with a value, `recursion_steps` is the cap ([Energy dependence](../theory/energy_dependent.html)) |
| `ed_metric` | `gamma` | Route `ed3`: scale of the chains, `central`, `sublattice` or `gamma`, in the SCF and in `[epi]`. The moments do not depend on it; the convergence near the real axis does ([Energy dependence](../theory/energy_dependent.html)) |
| `sum_rule_check` | `true` if every sublattice holds one species, else `false` | Before the first iteration, one pass of the contour up to 6 Ry at the start potential; prints the zeroth moments per channel, which should be near 1. It costs one contour pass: seconds to minutes for an ordered compound, hours for a disordered sublattice with a large augmented space. Its time is a separate line of the timing table |

### Route (Hamiltonian-dependent)

| Key | Default | Meaning |
|---|---|---|
| `route` | `edc` | `edc`: AMscf energy-dependent form of \(H^{(2)}\). `ed3`: the full generalised ASA problem including the \(hph\) term. See [Energy-dependent ASR](../theory/energy_dependent.html) |

### Speed

| Key | Default | Meaning |
|---|---|---|
| `energy_block` | `0` | Contour energies per chain block. `0` runs one chain per energy. `8` runs eight in one block, 1.35× faster for CoCrFeNi at about 6× the memory. Same result within the chain's length error. The chains of `[epi]` use the same setting |
| `ef_linear_max` | `0` | Ry. \(E_F\) steps up to this size are taken to first order without a new contour (exact at self-consistency); `0` = off |

An MPI build (`-DUSE_MPI`) splits the chain tasks over ranks with no input change.  Build it with the flags of your MPI
library added to the usual ones, for OpenMPI `--flag "... -DUSE_MPI -I<mpi>/include" --link-flag "... -L<mpi>/lib -lmpi_mpifh
-lmpi"` (MPICH and Intel MPI: `-lmpifort -lmpi`).  Run one rank per node with all its cores as OpenMP threads.  A serial build
started by `mpirun` stops at once: its copies would all write the same files.

Threads.  A chain task is one start orbital, species, spin and contour energy, so a run has
\(4\,N_{\text{species}}\,N_{\text{spin}}\,N_E\) of them (random CuZn, 32 energies: 256).  While every thread has several, each
thread runs whole chains.  When a rank holds fewer chains than threads (many nodes), teams of threads share the
matrix-vector products of one chain (nested OpenMP); the log says `chains: ... teams of ... threads`.  The results do not
depend on the split.  With the Intel runtime set `KMP_HOT_TEAMS_MAX_LEVEL=2`, so that the inner teams are kept between
products (gfortran's runtime keeps them anyway).  Keep the maths library single-threaded (`MKL_NUM_THREADS=1`,
`OPENBLAS_NUM_THREADS=1`): its calls come from inside the threads.  Thread binding is optional.  If you bind, use
`OMP_PLACES=cores` with `OMP_PROC_BIND=spread,close`: `spread` gives each outer thread its own share of the cores, and its
team stays inside that share.  `close` at the outer level does not split the cores between the teams, so teams can land on
the same cores.

With several ranks, the timing section of `asr.out` (and `timing_s` in `asr.json`) gives each rank's own chain time:
min, mean, max and max/mean.  A max/mean well above 1 means some ranks wait for others at the sum over ranks.

### Diagnostics

| Key | Default | Meaning |
|---|---|---|
| `ef_scan` | `0` | Diagnostic: scan \(N(E)\) on `2 * ef_scan + 1` energies around `ef_scan_center` at the start potential, then stop |
| `ef_scan_step` | `2e-5` | Energy step (Ry) for `ef_scan` |
| `ef_scan_center` | start \(E_F\) | Centre energy (Ry) for `ef_scan` |
| `ef_scan_dump` | — | File: dump \(N(E)\) at the start potential, then stop |
| `alpha_scale` | `1` | Multiply the screening constants by this factor |
| `common_alpha` | `false` | Diagnostic: one standard set of screening constants on every sphere. The default scales the set to each sublattice's sphere ([Unequal spheres](../hamiltonian/tb_lmto_asa.html#unequal-spheres)); with equal spheres the two are the same |
| `depth_check` | `true` | With `fermi_kt` > 0: after the last iteration, evaluate the energy again with the chains cut by 4 and 8 steps and report the spread (two extra passes; [Recursion](../theory/recursion.html)) |

### Constraints enforced by the reader

* `levels` ≥ 2; `recursion_steps` is 0 or ≥ `levels`.
* `fermi_poles` in 0 to 200; `route` is `edc` or `ed3`.
* `energy_block` ≥ 0; `ef_linear_max` ≥ 0; `alpha_scale` > 0.

## `[[sro]]`

First-shell Warren–Cowley short-range order (decorated lattice, `method = "asr"`).
The first shell of the frozen centre carries the conditional concentrations
\(P(s\mid c)\) ([[asr_sro]]); shell sites are independent of each other, and sites
beyond the first shell are uncorrelated.

| Key | Meaning |
|---|---|
| `sublattices` | `["A", "B"]`; optional with one sublattice |
| `shell` | `1` |
| `pairs` | `[["Fe", "Ni", alpha], …]`. \(\alpha>0\): the pair avoids contact (clustering); \(\alpha=1\): never neighbours; \(\alpha<0\): ordering |

With one sublattice the unlike pairs are symmetric and the diagonal is derived.
With two sublattices, `[a, b, alpha]` is species `a` on the first and `b` on the
second; unset pairs are 0 and both marginals must vanish. Example:
`example/fe66ni14cr20_fcc_sro.toml`.

The electrostatics of the SRO follow the same model: the first-shell structure factor
is used wherever it is non-negative, and beyond that range it is completed with as
little further-shell order as possible ([SCF and electrostatics](../theory/scf_electrostatics.html)).
Every \(\alpha\) up to complete clustering is allowed. A species with \(\alpha=1\) to
all others (only its own kind as neighbours) stays neutral. `asr.out` lists the SRO
modes and their screened potentials. With `sim_beta` above about 1 the result for strong
clustering depends on the order beyond the first shell, which this input does not fix.

## `[epi]`

Effective pair interactions of the converged alloy ([[asr_epi]]). They are the input
of a Monte Carlo or cluster-variation treatment of the short-range order, or can be
compared with interactions fitted to experiment. The section needs
`method = "asr"`. Both routes work. `edc` uses \(H^{(2)}\), and `ed3` uses the full
generalised ASA problem of the SCF.

| Key | Default | Meaning |
|---|---|---|
| `shells` | `0` | Coordination shells per sublattice. `0` switches the calculation off |
| `lambda_points` | `4` | Gauss–Legendre nodes of the species path |
| `symmetric` | `false` | `true`: on one sublattice only \(U(c,s)\) with \(s\ge c\) is computed, and \(U(s,c)=U(c,s)\) is copied |
| `mu_derivative` | `false` | `true`: also \(\partial U_\mathrm{band}/\partial\mu\), the input of the Fermi-level shift of a state with short-range order. Needs `fermi_kt > 0` |
| `medium` | `random` | `correlated`: the sites around the pair have short-range order, given by `[[epi.sro]]`. Needs `rank = 1` |
| `energy_block` | that of `[asr]` | Contour energies per block of the pair chains. `8` is a good choice, also when the SCF runs with `0` |
| `medium_tol` | `1e-6` | Correlated medium: on-site couplings below this value are dropped. The cost grows with the number of couplings per node, which the log lists |
| `file` | `epi.toml` | Pair tables (TOML) |

The run computes the pair table \(U(c,s)\) for every pair type after the SCF.
A pair type is one shell of one pair of sublattices. Species \(c\) sits on the
origin and species \(s\) on the partner site. Every other site is averaged with
the concentrations of its sublattice.

\[
U(c,s)=\Omega(c,s)-\Omega(c_0,s)-\Omega(c,s_0)+\Omega(c_0,s_0)
\]

\(\Omega\) is the grand potential at frozen potentials. \(c_0\) and \(s_0\) are
the first species of the two sublattices. The pair model has the energy
\(E=\sum_{i<j}U(s_i,s_j)\). On one sublattice the exchange interaction of an unlike
pair is

\[
V(p,q)=U(p,p)+U(q,q)-U(p,q)-U(q,p).
\]

\(V>0\) favours unlike neighbours. The SRO energy per site is
\(\sum_n \tfrac{z_n}{2}\sum_{p<q}x_p x_q V_n(p,q)\,\alpha_n(p,q)\).

The table has two parts.

* **Band part.** The species of the origin moves from \(c_0\) to \(c\) on a straight
  path in the parameters of \(H^{(2)}\). The derivative of \(\Omega\) along the path
  is \(\mathrm{Tr}[f(H)\,\partial H/\partial\lambda]\). It needs only the diagonal
  blocks \(G\), \(hG\) and \(hGh\) of the origin. The expression is linear in \(G\).
  So the configuration average is exact in augmented space. The partner site is
  frozen. The path integral uses `lambda_points` nodes.
* **Screened Coulomb part.** \(W(R)\,\delta b_c\,\delta b_s\) with the pair kernel
  \(W\) of the charge-excess model and its drive deviations \(\delta b\)
  ([SCF and electrostatics](../theory/scf_electrostatics.html)).

`asr.out` lists both parts and their sum. \(U(p,q)\) and \(U(q,p)\) come from
different chains. Their difference measures the error of the chains and of the path
quadrature. The chains run the full `recursion_steps`. The medium around the pair is
uncorrelated, also in a run with `[[sro]]`, unless `medium = "correlated"`.

Cost. One pair type needs
\((n_1-1)\times\) `lambda_points` \(\times\,n_2\times 9\times 2\) chains per
contour energy and spin. \(n_1\) and \(n_2\) are the numbers of species on the two
sublattices. One Fermi-level pass of the SCF needs 4 chains per component. The pair
group has order 2 to 4, so the node set is 4 to 8 times that of the SCF. A quaternary
alloy with 4 path points costs roughly 200 to 400 Fermi-level passes of the SCF per
shell. Use MPI for alloys with four or more species. Three settings reduce the cost.

* **Path points.** Two points are enough for species that are close, such as neighbours
  in a transition series. The unit test `test_epi` finds an error of 0.01 % there.
  One point is the midpoint rule. It costs a quarter of the default. It is not safe.
  Its error is 2 % of the largest entry and can reach a factor of two on a small entry.
  Use it for a first survey only. Species that differ strongly need four points (0.1 %).
* **`symmetric = true`.** The exact table of one sublattice is symmetric. The option
  computes one half. For four species the chains drop by a quarter, for five species
  by 30 %. The error measure \(U(p,q)-U(q,p)\) is then not available. Check one shell
  without the option first.
* **`energy_block`.** The pair chains run in blocks of contour energies, as in the SCF.
  `[epi]` can set its own block size: the pair chains run at full length, so a block has
  no idle members, while in the SCF the energies of a block stop at different lengths.
  The block size is capped so that one thread needs less than 400 MB. The table changes
  at rounding level only. The SCF gains 1.35× with `energy_block = 8` for a large
  augmented space and can lose up to 20 % for a small one.

`epi.toml` holds one `[[pair]]` table per pair type, energies in Ry. Any Monte Carlo
code of the pair model \(E=\sum_{i<j}U(s_i,s_j)\) can read it.

**Correlated medium (`medium = "correlated"`).** The sites around the pair then have
pair correlations instead of random occupations. They do not depend on the two species
of the pair. The correlations are Warren–Cowley parameters, one `[[epi.sro]]` entry per
shell, with the keys and the sign convention of `[[sro]]`. `shell` can be 1 to 20 and
counts the coordination shells of the first sublattice, sites of all sublattices
included. Without `[[epi.sro]]` the entries of `[[sro]]` are used.

```toml
[epi]
shells = 2
medium = "correlated"

[[epi.sro]]
shell = 1
pairs = [["A", "B", 0.10]]

[[epi.sro]]
shell = 2
pairs = [["A", "B", -0.05]]
```

The potentials and the chemical potential are those of the SCF run. Only the
configuration average of the pair calculation changes. It is the projection of the
average over the correlated measure on the rank-1 configuration functions
([[asr_corrmed]]). Correlations of three distinct sites follow from the pair
correlations to leading order. With all parameters zero the result is that of the
random medium.

The parameters of all shells together must belong to a possible alloy: the structure
factor \(S(\mathbf q)=1+\sum_n\alpha_n\sum_{\mathbf R\in n}e^{i\mathbf q\cdot\mathbf R}\) must be
positive. The run stops if it is not. The log lists the extreme eigenvalues of the
metric, which lie within the range of \(S(\mathbf q)\). Values far from 1 mean strong
correlations. The rank-1 truncation is then less reliable. Its error vanishes for weak
disorder. At strong disorder it can reach half of the change that the correlations
make. Use the option for that change, and check it against a larger calculation before
a quantitative statement.

**Fermi-level shift (`mu_derivative = true`).** The table \(U\) belongs to the
random alloy at its chemical potential \(\mu\). Short-range order changes the
number of electrons at fixed \(\mu\). At fixed electron count \(\mu\) therefore
moves, and the pair interactions move with it. The grand potential is linear in the
configuration probabilities. A pair type with pair probabilities
\(P(c,s)=x_c y_s\,[1-\alpha(c,s)]\) changes the electron count per site at fixed
\(\mu\) by

\[
\Delta N = m\sum_{c,s} x_c\,y_s\,\alpha(c,s)\,\frac{\partial U(c,s)}{\partial\mu}.
\]

\(m\) is the number of such pairs per site. It is \(fz/2\) on one sublattice and
\(fz\) between two sublattices, with \(f\) the site fraction of the origin's
sublattice and \(z\) the multiplicity. The chemical potential at fixed electron
count moves by \(\Delta\mu=-\sum\Delta N/D_T\), summed over the pair types.
\(D_T\) is the thermal DOS per site at \(E_F\). To first order in \(\alpha\) the
pair interaction of the ordered state is then \(U+(\partial U/\partial\mu)\,\Delta\mu\),
plus the terms of the correlated medium at fixed \(\mu\). `medium = "correlated"`
computes these. For a binary alloy on one sublattice,
\(\Delta\mu=\tfrac{z}{2}\,x(1-x)\,\alpha\,(\partial U/\partial\mu)/D_T\).
The derivative uses the thermal window of \(D_T\): 48 energies on a line and two per
Matsubara pole. With the default `contour_points` this adds about two thirds to the
cost of the pair tables. `epi.toml` then
holds `du_band_dmu` for every pair type and `thermal_dos` and `fermi_kt` in its header.
