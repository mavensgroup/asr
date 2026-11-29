---
title: Validation
---

# Validation

The code's policy: **only verified claims are stated**. Every row below is
either an automated test (`fpm test`, harness in [[asr_testing]]) or a recorded measurement.
A number taken from another code is a *target*, never a result of
asr; each target is given with its source, functional and lattice constant.

!!! note "What asr is, for validation purposes"
    LDA (von Barth–Hedin `vbh` through libxc), ASA (space-filling spheres,
    spd, scalar-relativistic, no non-spherical terms). Do not compare to GGA
    numbers at tight tolerance (PBE enlarges lattice constants and moments).
    Compare at the same lattice constant; relative energies (\(E_d-E_F\), splittings), electron
    counts and moments are meaningful, absolute \(E_F\) is only an internal
    regression number.

## Test suite

```bash
source env.sh
asr_test                  # everything, about 3 minutes on 16 cores
asr_test test_radial      # a single test (fpm test <name>)
```

| Area | Tests | Claim |
|---|---|---|
| Recursion | `test_recursion_dense` | Exhausted Krylov space equals dense diagonalisation (MKL `dsyev`): \(G(z)\) to 10⁻¹⁴, second moment to 10⁻¹⁵ |
| | `test_ordered_dos` | NN band on sc/bcc/fcc: \(a_1=0\), \(b_1^2=z\) (6, 8, 12); LDOS vs k-space (nk = 128, η = 0.1) error falls with depth, 2.6·10⁻⁴ / 3.9·10⁻⁴ at depth 40 (sc, fcc) |
| Terminators | `test_terminators` | unit tests of every asymptote/join, plus the gapped-band (B2) stress test |
| Contour | `test_contour` | Contour moments from a terminated continued fraction equal the tetrahedron method (independent) for the ordered sc band (\(M_0\) = occupied states, \(M_1\)); the Fermi-smeared contour reproduces \(f(\varepsilon)\) occupation |
| Radial / atom / xc | `test_radial`, `test_atom`, `test_xc`, `test_band_window` | hydrogenic levels to 10⁻¹⁰ Ry; free atoms He (−2.834836 Ha), Ne (−128.233481 Ha) vs NIST LDA (VWN) to 3·10⁻⁷ Ha; libxc binding (unpolarised = polarised at ζ = 0, spin-splitting sign); the valence window of the radial solution contains \(E_\nu\) and \(C\) |
| Parameters | `test_potpar`, `test_harmonics`, `test_strconst`, `test_orbital_rep` | \(C\) agrees with the exact zero of \(W\{K,\phi\}\) (error second order in \(E_\nu-C\)); Gaunt coefficients exact; orbital representation of D\(_{4h}\) is a group homomorphism; screened fcc on-site block equals the legacy `INFO_FCC` to 6·10⁻⁴ (s 3.2326, p 3.0223, t2g 2.7422, eg 1.9492) |
| Ordered LMTO | `test_lmto_ham`, `test_lmto_cell`, `test_asa_ag`, `test_asa_mag`, `test_asa_b2` | \(H(\\mathbf k)\) Hermitian with the correct cubic degeneracies; Ag vs Stuttgart; cell code equals the single-atom code at generic k to 3·10⁻¹⁵; moments of Fe, Ni, B2 systems |
| BZ / electrostatics | `test_tetra`, `test_ewald`, `test_mixing` | tetrahedra: free-electron sphere volume, half-filled tight binding, weight sum rule, grid convergence; Ewald: CsCl 1.762675, NaCl 1.747565, independent of the cell choice; Anderson mixing converges on a stiff map where linear mixing diverges |
| Augmented space | `test_augspace`, `test_augorb`, `test_augn`, `test_augcls`, `test_augsym`, `test_augsym_orb`, `test_partial` | Recursion equals the exact average over **all** \(2^N\) configurations to 10⁻¹⁴ (also multi-orbital, n-species, class-resolved); the point-group-reduced operators give identical Lanczos coefficients to the unreduced ones; species-resolved \(\langle\langle n_RG_{RR}\rangle\rangle\) equals the occupation-weighted enumeration |
| Alloy LMTO | `test_alloy_ordered`, `test_lmto_real`, `test_lmto_real3`, `test_alloy_scf`, `test_alloy_scf_spin`, `test_alloy_b2` | Real-space augmented-space recursion equals the ordered k-space recursion coefficients to 2.5·10⁻¹⁴ (s) / 1.6·10⁻¹⁴ (e\(_g\)) over 6 levels; the trivial-alloy limit reproduces the ordered SCF; third-order real-space Hamiltonian equals dense matrix algebra; ordered B2 CuZn real-space SCF against the k-space \(H^{(2)}\) at the same parameters (separates recursion error from the representation difference — \(H^{(2)}\) misses the \(hph\) overlap term and puts \(E_F\) ≈ 35 mRy too high, which \(H^{(3)}\) must close) |
| Energy-dependent | `test_endep`, `test_endep_ordered`, `test_pfun`, `test_asr_ed`, `test_asr_ed_n`, `test_asr_ed_sym` | Ordered limit equals the exact k-space inverse of \(P(z)-S(\mathbf k)\); disordered species-resolved \(G\) equals ensemble averages of dense inverses (ring, brute force) for `asr_endep`, `asr_ed` (binary), `asr_edn` (3 species); reduced = unreduced; exact potential function equals the real-axis radial solver on the real axis |
| Structures | `test_crystal_symmetry`, `test_crystal_graph`, `test_structure_blocks`, `test_cluster_scf` | Space and site groups of sc, bcc, fcc, B2, simple hexagonal, hcp and NiAs; orbital groups and the monomial reduction group (cubic: s, p, t2g, eg and the 16 operations of today); the site cluster holds the sites of `lattice_cluster` bit for bit and every neighbour the closure needs; structure constants per translation type equal the cubic ones bit for bit and obey every space-group operation of hcp and NiAs (10⁻¹⁴); reduced = unreduced moments on hcp and NiAs with disorder on every sublattice (10⁻¹⁵); the class SCF on the cluster reproduces the periodic graph where that graph does not wrap (node counts exact, \(E_F\) 10⁻¹⁵ Ry) for spin, a period-2 decoration, SRO and route `ed3` |
| SRO electrostatics | `test_screening` | Lattice Coulomb kernel (CsCl, NaCl Madelung constants); the screening closure equals the first-shell form wherever that is realizable, is positive and decreasing up to complete clustering (no pole; on some coarse meshes it rises by about 10⁻⁴ where the sampled clip curve meets an end segment), is continuous, gives \(\Gamma=G(H)\) for perfect B2 order, and equals the numpy closure that was checked against exact solutions on Monte Carlo supercells (`tools/sro_closure`); the drive iteration reaches \(V=F\,\delta q\), and \(\delta q=0\) on a fully clustered mode; the first shell has a 5 % width (hcp and the NiAs anion sublattice keep 12 neighbours at \(c/a=1.62\), where \(g_\text{ord}\) lies within 10⁻³ of ideal hcp); chain shells (simple hexagonal at \(c/a=0.8\), the NiAs cation chain at \(c/a=1.331\)) give plane ordering and clustering sets whose averages equal a direct 48 × 48 plane average to 10⁻¹³; without SRO the model builds for any first shell |
| KPM | `test_kpm` | KPM on a periodic sc lattice reproduces the exact k-space DOS (independent truth for disordered tests) |
| Input & reporting | `test_run_input`, `test_inputdump`, `test_report` | Unknown keys and bad values are errors, never silent defaults; resolved inputs and JSON/text reports match |
| DFT+U | `test_hubbard`, `test_hubbard_scf` | \(dE_U/dN_\sigma=V_\sigma\); the limits of a full, an empty and a half-filled high-spin shell; the shift of \(E_\nu\) and \(C\) equals the radial solver on \(V+\delta\) for l = 0, 1, 2 (the difference falls as the fourth power of the mesh step: \(1.7\cdot10^{-9}\) to \(1.1\cdot10^{-10}\)), also the exact \(P(z)\) and the \(\alpha\) representation; k space: a shift \(\delta\) of every channel moves every eigenvalue by \(\delta\), \(\partial E_\text{band}/\partial V_\sigma=N_\sigma\) (full ASA and \(H^{(2)}\)), and the +U energy is stationary at the fixed point (first order \(<10^{-4}\) of the band term); input keys and errors. Class SCF, bcc Fe, \(U_\text{eff}\) = 2 eV: converges, the shift equals \(V_\sigma\) of the output charges, the restart file round trip; at one fixed potential the recursion (`edc`, `ed3`) against k space on the same structure constants: \(N_d\) within 0.006, the change of \(N_d\) by the shift within 5 %, of the band energy within 0.3 %; `hubbard_u = 0` bit for bit; at \(\Gamma\) the five d eigenvalues of `ordered_bands` move by exactly \(V_\sigma\); at the fixed point the first difference of \(E_{tot}\) in the input shift is 0.13 % of that of the band energy (stationary) |
| SRO, EPI, Spectral, MPI | `test_sro`, `test_epi`, `test_epi_scf`, `test_spectral`, `test_spectral_scf`, `test_mpi`, `test_chain_teams` | First-shell SRO conditionals; frozen-pair EPI chains vs exact `Tr[G dH/dlambda]` (`1e-11`) and path integral vs grand-potential differences (`0.1 %` at 4 points); Bloch spectral unfolding and ball window; serial vs MPI and nested OpenMP teams |

The tests in `test/` (49 programs) form the fast suite run by `fpm test` (about 1.5 min). Seventeen
self-consistent and enumeration tests take 25 s to several minutes each. They live in
`test_slow/` as fpm examples, assert in the same way, and run with `asr_test_slow`
(`env.sh`). The table above lists both.

The `probe_*` programs in `probe/` are exploratory studies (e.g. terminator depth
scans, route comparisons) that print results rather than assert them. They are fpm
examples, not tests: `fpm build` compiles them, `fpm test` does not run them, and
`fpm run --example probe_cuzn -- <arguments>` runs one (the arguments are listed in
the first line of each source file).

## Headline results

| Claim | Evidence |
|---|---|
| Own ASA SCF reproduces Stuttgart Ag parameters \((\\sqrt\\Delta,\\gamma,p)\) | ≈ 1 % |
| d weight 9.58 vs 9.50; d centroid within 0.6 mRy; occupations s/p/d 0.687/0.633/9.635 vs 0.683/0.648/9.565; \(N(E_F)\) 3.165 vs 3.177 /Ry/atom | `test_lmto_ham`, `probe_ag_dos` (parameters from `data/reference/ag_fcc_stuttgart`) |
| Fe 2.2 μ\(_B\), Ni 0.64 μ\(_B\), Cu 0 | ordered ASA SCF |
| B2 FeCu occupations | 0.01–0.02 e vs Stuttgart (d: Fe 6.766 / Cu 9.429 vs 6.763 / 9.426) |
| B2 FeCo (FM) moments | Fe 2.760, Co 1.768 μ\(_B\) (k-space) vs Elk LSDA 2.75 / ≈ 1.75 (2.856 Å); real-space recursion, depth 24: 2.745 / 1.716 |
| Augmented-space recursion = exact configuration average | 10⁻¹⁴ |
| Real-space augmented-space recursion = ordered k-space recursion | 10⁻¹⁴ |
| Ordered hexagonal SCF = `method = "kspace"` (same Hamiltonian, \(n_k=40\)) | hcp Co, hcp Cu, NiAs, ferromagnetic MnSb: differences of the size of the cubic recursion error at the same settings (\(E_F\) within 2.7 mRy, charges within 0.007 e, moments within about 1 %); the charge error falls with the chain length; hcp − fcc energy of Cu +0.90 mRy (k space +0.87) |
| Alloy SCF in the trivial-alloy limit = ordered SCF | `test_alloy_scf` (14 assertions) |
| Energy-dependent exact KKR-ASA = same-model k-space KKR | ordered limit passed |
| Sum rule: for \(E_F\) far above the bands \(M_0=1,3,5\) (s, p, d) | exact for Fe at 8 and 14 levels |

## Known limitations

!!! warning "Open problems — do not quote around them"
    * **bcc terminator.** Single-band tails give 1.4·10⁻² LDOS error at depth 40,
      falling only slowly; the k-space reference is converged (nk 128 vs 256
      differ ≈ 10⁻³). The cause is the van Hove singularity at the band centre and
      even/odd oscillation of \(b_n^2\).
    * **Depth.** On a real d band ≈ 1 % LDOS error needs depth ≈ 40 for an *ordered*
      Ag test, while the augmented space reaches only ≈ 10–20 levels. No
      terminator removes this.
    * **Magnetic d-band alloys** need more levels than exact generation affords
      without symmetry (Ni loses its moment at depth 3).
    * **Fe in the alloy route** gives ≈ 5–6 % more moment than the ordered
      first-order ASA route; depth-converged and not yet explained.
    * **Luchini–Nex joiner** is implemented from a secondary description and not
      checked against the original paper.
    * **s,p occupations** are 3–5 % above the Stuttgart moments for B2 FeCu
      (≈ 0.1 e surplus); hypothesis (o and p terms) untested.
    * Recursion is **real-symmetric and scalar**; no block / complex-Hermitian
      recursion (needed for non-collinear magnetism).
    * The CuZn comparison with Banerjee & Mookerjee (2010): the 50:50 point
      agrees (Zn d 4 mRy, Cu d 21 mRy at depth 4, rank 1), the concentration trend
      is opposite to that paper, whose Fig. 3 is internally inconsistent
      (Cu\(_{0.75}\) panel holds +1.04 e below its "E\(_F\)").

## Reference data

| Path | Content |
|---|---|
| `data/reference/ag_fcc_stuttgart/` | Stuttgart `ctrl` and s, p, d, f DOS of Ag (regression target only) |
| `data/reference/mncr/banerjee2009_fig1_50-50.dat` | Digitised published DOS (shape and peak positions only) |
