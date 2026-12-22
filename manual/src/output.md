---
title: Output files
---

# Output files

All files are written to the directory of the input file. Every
`method` prints a short summary to the terminal. The full information is in the
report (`out_file`, default `asr.out`), in its machine-readable copy (`asr.json`) and in
plain-text data files. The data files load directly into gnuplot, matplotlib or
`numpy.loadtxt`; lines starting with `#` are comments.

## The report `asr.out`

Plain text, at most 90 columns ([[asr_report]]). Every number in the report is a
number the run computed, or a stated formula of such numbers. Every table header
carries its unit. Section headers have a fixed form `=== name ===…`, so the file can
be grepped:

```bash
grep -A12 "=== health checks" asr.out
sed -n '/=== total energy/,/=== converged results/p' asr.out
tail -2 asr.out          # the status line
```

| Section | Content |
|---|---|
| *(banner)* | Program version, git revision and whether the working tree had changes, compiler and flags, start time, host, process id, MPI ranks and OpenMP threads, input file and its fingerprint, working directory, units and conversions |
| `input` | Every input key the run used, with its value, in TOML form. Keys that are not in the input file carry the mark `# default`. Sections that the chosen method does not read are left out. The block is valid TOML: saved to a file, it reruns the same calculation. |
| `method` | Hamiltonian and route, basis, XC functional; for the recursion: levels, recursion steps, rank, the radius of the site cluster, augmented-space nodes per sublattice, screening \(\alpha\), terminator, the occupation contour (nodes, Matsubara poles, \(kT\), bottom, \(E_F\) probe \(\eta\)), electrostatics and the screening model; for k-space: screening \(\sigma\) and the Brillouin-zone integration; mixing and the convergence criterion |
| `structure` | Lattice, lattice constant (Bohr and Å), decoration cell or primitive vectors, sphere radius (or one per sublattice, with \(S/w\) and the volume shares), volume per site, the sublattices with their species and concentrations, or the atoms with positions (k-space) |
| `short-range order` | Only with `[[sro]]`: the conditional probabilities \(P(j\mid i)\), the Warren-Cowley \(\alpha_{ij}\), the screening modes (eigenvalue of \(\hat A\), \(\Gamma=\delta q/\delta b\), the first-shell value, \(F\) in Ry/e, "infinite" for a fully clustered mode) and the drive \(u\) |
| `SCF history` | One line per iteration: \(E_{tot}\), its change, \(dV\), the largest change of \(E_\nu\), \(E_F\), the number of \(E_F\) passes and the wall time. Then per component the moment and the net charge per iteration, in blocks of columns. |
| `total energy` | The terms of \(E_{tot}\) (see below) per site, and per component for alloys |
| `converged results` | \(E_F\), the cell charge residual, the moment per site; per component \(Z\), valence, concentration, weight, \(S\), electrons in the sphere, net charge, moment; the potential parameters and the moments with the DOS at \(E_F\) for each spin and \(l\) |
| `Fermi level` | \(N(E_F)\) per site (both spins), its broadening, the bare Sommerfeld coefficient \(\gamma_e\) and the bare Pauli susceptibility \(\chi_P\), and \(N(E_F)\) per component and \(l\) |
| `Bloch spectral function` | Only with `[spectral]`: the k path with its corners, the energy mesh, the chain steps and the target sites, the nodes per origin class, a table of the built-in checks (reciprocity defect, change of \(G\) when the chains are cut 4 steps earlier, points with \(A<0\), the energy integral of \(A\) at the first and the last k point) and the decay of the off-site \(\mathrm{Im}\,G\) with distance |
| `effective pair interactions` | Only with `[epi]`: per pair type (sublattices, shell, vector, distance, sites in the shell, group order, nodes, the \(X_1\) mismatch of the two chains, the kernel \(W(R)\)) the tables \(U(c,s)\) in mRy (band, screened Coulomb, total) and, on one sublattice, the exchange interactions \(V(p,q)\) with the asymmetry of the band \(U\) as the error measure |
| `health checks` | Each check with its value, its limit and a status: `OK`, `WARN`, `FAIL` or `info` (see below) |
| `timing` | Wall and CPU time per part of the run, calls, CPU/wall and share; the time outside the parts; chain evaluations per second; the peak resident memory of rank 0 (Linux) |
| `warnings` | Every `WARN` and `FAIL` of the health checks and every warning of the run; `none` if there are none |
| `files written` | The files of this run |
| `end of run` | Finish time, total wall time and one status line |

The run rewrites this file while it goes. At the start it holds the banner, the input and the
status `RUNNING`. After every SCF iteration it also holds the iteration count, the last dV
against the tolerance, the time it was written, the wall time and memory so far, the host and
process id, and the section `SCF history` up to that iteration. At the end the full report
replaces it. The converged results (charges, moments, energy terms, checks) appear only then.

Each version is written to a temporary file beside the report and renamed over it. A run that
stops early (killed, out of time, a crash) therefore leaves the last complete version: the run
is identified and its SCF history is readable. A file with status `RUNNING` whose process is
gone, or which has not been rewritten for longer than an iteration takes, belongs to a run that
stopped.

The status line is one of

```text
 status             : RUNNING
 status             : NORMAL TERMINATION   SCF CONVERGED
 status             : NORMAL TERMINATION   SCF CONVERGED WITH WARNINGS
 status             : NORMAL TERMINATION   SCF NOT CONVERGED
```

!!! note "Units and spin in the report"
    Energies in Rydberg, lengths in Bohr (Å in parentheses where stated), charges in
    electrons, moments in μ<sub>B</sub>, DOS in states/Ry. The banner repeats this
    with the conversions. With `spin = 1` the charges and the DOS are sums over both
    spins. With `spin = 2` the tables list each spin channel, and a row `1-2` gives
    spin 1 minus spin 2.

### The total energy

The total energy has the Kohn-Sham form: the output density in the input potential.
The Fermi smearing entropy is not included. The report lists its terms; their sum is
\(E_{tot}\) to rounding.

With `fermi_kt` > 0 the occupations follow a Fermi function. This raises the energy by
\(\tfrac{\pi^2}{6}(kT)^2 D(E_F)\) at a fixed electron count. The report therefore adds
\(E_{tot}\) at \(T = 0\):

\[
E_0 = E_{tot} - \frac{\pi^2}{6}(kT)^2 D_T(E_F) .
\]

\(D_T\) is the thermally broadened DOS at \(E_F\) per site. Its error and the error of
\(E_0\) are of order \(T^4\). Use \(E_0\) for energy differences between runs
([Recursion and terminators](theory/recursion.html), Fermi temperature and resolution).
The report also gives the spread of \(D_T\) over the depths \(m\), \(m-4\) and \(m-8\) (\(m+4\) and \(m+8\) below 16 steps) and the resulting
uncertainty of \(E_0\). A spread above 5 % of \(D_T\) marks \(E_0\) as unreliable. The chains then do not resolve the
Matsubara points. Raise `fermi_kt` or the number of steps.

| Term | Formula |
|---|---|
| valence band energy | \(\sum_l (q_{1,l} + E_{\nu,l} Q_l)\), \(Q_l\) the sphere charge of the channel |
| core eigenvalue sum | sum of the relaxed core eigenvalues |
| double counting | \(-\int n\,(v_{in} + 2Z/r)\) |
| sphere Hartree | \(\tfrac12 \int n\, V_H[n]\) of the electrons |
| exchange-correlation | \(\int n\, \varepsilon_{xc}[n]\) |
| Madelung | \(\tfrac12 q V_M\) (sublattice-average charges; k-space: the cell charges) |
| screened deviations | \(\tfrac12 q V_F\) (screened charge deviations, SIM; with SRO the drive form) |
| +U energy (d shell) | \(\tfrac{U_\text{eff}}2\sum_\sigma(N_\sigma-N_\sigma^2/5)\); only in runs with `hubbard_u` ([DFT+U](theory/hubbard.html)) |

With +U the double counting also holds \(-\sum_\sigma V_\sigma N_\sigma\), the share of the d shift in the band energy.

The nuclear terms \(-2Z\int n/r\) of the kinetic energy and of the sphere
electrostatics cancel. So neither the double counting nor the Hartree term holds them,
and these two large terms nearly cancel each other. For alloys a second table gives
each term per atom of each component and per site
(\(\sum_p w_p E_p\)).

### Reading `converged results`

```text
   potential parameters, gamma representation [Ry]
   spin  l         E_nu            C  sqrt(Delta)            p        gamma
      1  d    -0.260398    -0.252370     0.097030     2.500828    -0.003822

   moments and DOS at E_F, both spins
   spin  l      q0 [e]   q1 [e Ry]  q2 [e Ry^2]     Q_l [e]   N_l(E_F) [1/Ry]
      1  d     9.55236     0.00015      0.07210     9.55236            1.3913
```

| Column | Meaning |
|---|---|
| `E_nu` | Linearisation energy (Ry) |
| `C` | Band-centre potential parameter (Ry) |
| `sqrt(Delta)` | Band-width parameter. Its sign is a pure gauge (observed e.g. for p). |
| `p` | \(\langle\dot\phi|\dot\phi\rangle\), the overlap parameter |
| `gamma` | \(\gamma\) of the gamma representation |
| `q0`, `q1`, `q2` | Energy moments of the \(l\) channel |
| `Q_l` | Sphere charge of the channel: \(q_0\) for the recursion route `edc`, \(q_0 + p\,q_2\) for `ed3` and k-space |
| `N_l(E_F)` | DOS of the channel at \(E_F\) (states/Ry) |

The row `sum` gives the valence electrons in the sphere (\(\sum Q_l\)) and
\(N(E_F)\) of the component. \(C\), \(\sqrt\Delta\), \(p\), \(\gamma\), \(q_0..q_2\)
are in the **gamma representation**. This matters if you compare to other LMTO codes:
a code that stores parameters in a different representation must transform them first
(see [Conventions](appendix/conventions.html#gamma-representation)).

### Derived quantities at the Fermi level

\(\gamma_e = (\pi^2/3)\,k_B^2\,N(E_F)\) and \(\chi_P = \mu_B^2\,N(E_F)\), with
\(N(E_F)\) per site and both spins, and one mole of sites. The report prints the
constants: 0.173247 mJ/(mol K²) and 2.37605×10⁻⁶ emu/mol per state/Ry. Both are bare
band values: they leave out the electron-phonon and the Stoner enhancement.

### Health checks

| Check | Limit | Status when not met |
|---|---|---|
| SCF converged (\(dV\)); recursion: two iterations in a row | `tolerance` | `FAIL` |
| charge and moment change still to come, estimate (`tolerance` in [Hamiltonian and SCF](input/hamiltonian.html)) | 100 × `tolerance` (0.001 at \(10^{-5}\)) | `FAIL` |
| \(E_\nu\) held at the top of its band window, last iteration / whole run | 0 in the last iteration | `FAIL` |
| \(E_\nu\) at the floor \(D_l = l\), last iteration (printed only when nonzero) | none | `info` |
| non-causal contour values (\(-\mathrm{Im}\,G \le 0\)), recursion | 0 | `WARN` |
| valence weight below the contour bottom, first / final potential, recursion | \(10^{-3}\) e | `WARN` |
| cell charge residual, recursion | \(10^{-3}\) e per site | `WARN` |
| kept \(S^\alpha\) range against the longest nearest atom-atom bond (`alat`), recursion | range ≥ bond | `WARN` |
| thermal DOS spread over the depths \(m\), \(m-4\), \(m-8\) relative to \(D_T\), recursion with `fermi_kt` > 0 | 0.05 | `WARN` |
| \(E_{tot}\) spread over the same depths | 0.25 mRy per site | `WARN` |
| net charge and moment spread of a component over the same depths | 0.001 | `WARN` |
| chain resolution \(2m\ln\rho\) at \(\mu + i\pi kT\) ([Recursion and terminators](theory/recursion.html)) | ≥ 4.5 | `WARN` |
| chains that reached `recursion_steps` without meeting `chain_tol`, last iteration (printed only when nonzero) | 0, or energy, charges and moments resolved | `WARN` |
| band energy from the moments against the eigenvalue sum, k-space | \(10^{-5}\) Ry | `WARN` |
| recursion depth used, terminator fallbacks, Anderson restarts, \(E_F\) passes | none | `info` |

The band window of a channel runs from the floor, where the logarithmic derivative is \(D_l = l\), to 5 % below the band top.
The SCF keeps \(E_\nu\) inside it.
It also keeps the \(E_\nu\) target inside it, at the potential of the same iteration.
So a channel whose centre of gravity lies under the floor converges with \(E_\nu\) at the floor.
This is a convention: Questaal applies the same floor to the fractional part of \(P_l\).
It occurs in the nodeless channels of empty spheres, whose weight comes from the tails of the neighbours' states.
A channel held at the top margin is not a fixed point, and the run is reported as not converged.
The JSON key `nfloor_last` counts the channels at the floor.

## The summary `asr.json`

The same final numbers as the report, in JSON, written next to it (the name of
`out_file` with the extension `.json`). Scripts and tables should read this file, not
the text report. Numbers carry the full double precision; units are in the key names.

| Key | Content |
|---|---|
| `schema` | `"asr-summary-1"` |
| `provenance` | version, git revision, dirty flag, compiler, host, MPI ranks, OpenMP threads, input file, input fingerprint |
| `method` | route, levels, recursion steps, rank, spin, XC |
| `status` | `state` (`"finished"`), `converged`, `iterations`, `warnings` (the list of the report) |
| `fermi_energy_ry`, `total_energy_ry_per_site` | \(E_F\), \(E_{tot}\) |
| `total_energy_t0_ry_per_site`, `dos_ef_thermal_per_site_per_ry` | \(E_0\) at \(T = 0\) and \(D_T(E_F)\); recursion runs with `fermi_kt` > 0 only |
| `dos_ef_thermal_spread_per_site_per_ry`, `total_energy_t0_depth_uncertainty_ry_per_site`, `total_energy_t0_reliable` | spread of \(D_T\) over the depths \(m\), \(m-4\), \(m-8\); the resulting uncertainty of \(E_0\); `false` when the spread exceeds 5 % or a \(D_T\) is negative |
| `total_energy_depths_m_m4_m8_ry_per_site`, `total_energy_depth_spread_ry_per_site`, `total_energy_depth_resolved` | \(E_{tot}\) at the three depths `depth_check_steps`, their spread, and whether it is below 0.25 mRy |
| `net_charge_depth_spread_e`, `moment_depth_spread_mub` | largest spread of a component's net charge and moment over these depths |
| `chain_resolution_alpha`, `chains_at_recursion_steps` | \(2m\ln\rho\) at the lowest Matsubara point; chains that reached `recursion_steps` without meeting `chain_tol` |
| `energy_terms_ry_per_site` | the terms of \(E_{tot}\) |
| `components` | per component: label, species, sublattice, \(Z\), concentration, weight, net charge, moment, s/p/d occupations, s/p/d DOS at \(E_F\), energy terms; with +U also `hubbard` (`ueff_ry`, `shift_ry` and `nd_e` per spin) |
| `dos_ef_per_site_per_ry` | \(N(E_F)\) per site |
| `history` | per iteration: `etot_ry`, `dv_ry`, `ef_ry`, `npass`, `wall_s` |
| `checks` | non-causal values, the longest nearest atom-atom bond `atom_bond_alat` and `range_reaches_atom_bond`, contour values, weight below the contour (first, final), \(E_\nu\) clamps (last, run), cell charge residual |
| `spectral` | only with `[spectral]`: file, k points, energies, \(\eta\), `rmax`, window, chain steps, target sites and the built-in checks |
| `epi` | only with `[epi]`: file, path points, `symmetric`, `energy_block`, the weight below the contour bottom, and per pair type the data of the report with `u_band_ry` and `u_es_ry` (Ry, full precision) |
| `timing_s` | total wall and CPU time, wall time per part |

While the run goes, the file holds `schema`, `provenance`, `method`, `history` so far and a
`status` with `state` `"running"`, `written`, `pid`, `wall_s`, `memory_gb`,
`peak_memory_gb`, `tolerance_ry`, `max_iterations` and `iterations`. It is rewritten
after every SCF iteration, like the report.

```python
import json
s = json.load(open("asr.json"))
print(s["status"]["converged"], s["total_energy_ry_per_site"], s["components"][0]["moment_mub"])
```

## `dos_file`

States/Ry on the energy mesh of `[dos]`. The header records the run, the route, the
broadening, \(E_F\), the mesh, the units and the spin convention. Two aligned comment
rows close the header: the column numbers, then a label over each column.

```text
#          1             2             3             4             5             6             7             8
#     E [Ry]         total      Cu@bcc s      Cu@bcc p      Cu@bcc d      Zn@bcc s      Zn@bcc p      Zn@bcc d
   -0.900000  9.890731E-01  1.288636E-01  4.872272E-02  1.680909E-01  3.151507E-01  6.290973E-02  1.254408E+00
```

**`method = "asr"`.** `total` is per site, \(\sum_p w_p N_p\). Then for each component
(`species@sublattice`) the s, p, d DOS per atom, summed over both spins. With
`spin = 2` follow the per-site totals of spin up and spin down, and for each component
the s, p, d DOS of each spin channel.

**`method = "kspace"`.** For each atom and each spin channel the s, p, d DOS
(states/Ry per atom and spin channel), atom by atom.

```python
import numpy as np
d = np.loadtxt("dos.dat")
E, total = d[:, 0], d[:, 1]
```

## `[spectral]` file

The Bloch spectral function \(A(\mathbf k, E)\) (`file`, default `spectral.dat`), in
states/Ry per graph site. The header records the run, the route, \(\eta\), the chain
steps, \(r_{max}\), \(E_F\), the mesh, the units and the corners of the k path (label,
block index, path distance, \(\mathbf k\) in units \(2\pi/a\)). Two aligned comment rows
close the header, as in the DOS file. One block of energies follows per k point; a blank
line separates the blocks, so gnuplot reads them with `index` or `splot`.

```text
#        1         2         3         4           5             6             7             8             9            10
#     dist        kx        ky        kz      E [Ry]             A           A s           A p           A d         A bcc
   0.00000   0.00000   0.00000   0.00000   -0.900000   1.23456E-01   ...
```

Columns: path distance, \(k_x, k_y, k_z\), \(E\) (Ry), \(A\) summed over spins and
\(s, p, d\), its \(s, p, d\) parts, with `spin = 2` the two spin channels (`A up`, `A down`),
and the part of each origin sublattice (`A <sublattice>`, the parts add up to \(A\)).

For an ordered structure with one species, the file `<file>.bands` gives the exact
eigenvalues of the same \(H^{(2)}(\mathbf k)\) along the path (9 per spin channel, Ry), with
the same header.

## `[epi]` file (`epi.toml`)

Written when `[epi] shells > 0` (`file`, default `epi.toml`). A TOML file holding
run metadata (`name`, `lattice`, `alat` in Bohr, `period`, `fermi_energy`, `converged`,
`lambda_points`, `symmetric`, `medium`, `fermi_kt` and `thermal_dos` in Ry and states/Ry/site), one `[[sublattice]]` table per sublattice (`name`,
`site_fraction`, `species`, `concentrations`, `sites` in units of `alat / 2`), and one
`[[pair]]` table per pair type (`sublattices`, `shell`, `vector`, `distance`,
`multiplicity`, `kernel`, `vectors`, `u_band`, `u_es` in Ry, and with `mu_derivative`
the dimensionless `du_band_dmu`). See the
[Short-range order and EPI guide](guides/sro_epi.html).

## `params_file` (`method = "kspace"` only)

Potential parameters in the gamma representation (Ry):

```text
# fcc Ag  (generated by asr lmto; gamma representation, Ry)
# E_F =  -0.17371795
# class symbol  spin l      enu            c          sqrt(Delta)        p            gamma
  1  Ag         1   0    -0.53399071    -0.44941372     0.36490979     0.08176447     0.42492068
```

## Other files

| File | When | Content |
|---|---|---|
| `save_potential` | `method = "asr"` | Species potentials and \(E_\nu\) of the last iteration (written every iteration); read back with `start_potential` |

## Terminal output of SCF iterations

The run first prints the banner of the report (program, git revision, host, threads, input
fingerprint). After the set-up it prints its wall time and the memory in use:

```text
  setup done after       12.3 s;  memory 0.41 GB resident, 0.41 GB peak
```

The recursion prints one block per iteration in the terminal. Its first line is

```text
it 30  dV= 4.021E-06  EF=  0.017089  qnet(A,B)=  0.06709 -0.06709  m(A,B)=  0.0000  0.0000
```

and its last line gives the wall time of the iteration, the time since the start and the memory:

```text
      wall time      843.5 s (run so far     2.11 h);  memory 0.43 GB resident, 0.45 GB peak
```

A pass over the chains that runs longer than 15 minutes reports its progress every 15 minutes:

```text
  progress, recursion chains: SCF contour (iteration 1, E_F step 2):  37.5 % of the chain work after     2.31 h; about     3.85 h left
```

The share counts each chain by the size of its augmented space, the cost of one recursion
step. The chains stop at different depths, so the time left is an estimate. With MPI, rank 0
reports its own share. The output is flushed after each iteration and each progress line, so
a log redirected to a file is up to date.
The environment variable `ASR_PROGRESS_SECONDS` sets another interval, for example
`ASR_PROGRESS_SECONDS=10` to see the reports on a short test run.

The convergence criterion is the maximum change of \(rV/(1+r)\) between
iterations (below `tolerance`, in Ry): the weight \(r/(1+r)\) keeps the
nucleus region \(r\sim10^{-5}\) Bohr from dominating the measure.
