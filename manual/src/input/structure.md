---
title: Structure and disorder
---

# Structure and disorder

Nothing on this page depends on the Hamiltonian. It describes a periodic
structure, the sublattices of its decoration cell, and the species and
concentrations on each sublattice. The same blocks run under both methods.

## `[structure]`

| Key | Default | Meaning |
|---|---|---|
| `lattice` | `bcc` | A cubic **graph lattice** `sc`, `bcc` or `fcc` (every site of it belongs to one sublattice), a named prototype `b2`, `hex`, `hcp` or `nias` ([Hexagonal structures](#hexagonal-structures)), or `cell`: explicit `vectors` with `[[sublattice]]` positions, or (`method = "kspace"` only) with `[[site]]` entries |
| `alat` | — (required, > 0) | Lattice constant of the graph lattice, Å |
| `c_over_a` | — | Hexagonal prototypes: \(c/a\). Required for `hex` and `nias`; `hcp` defaults to the ideal \(\sqrt{8/3}\). `coa` is the same key; `c` gives \(c\) in Å instead |
| `period` | `1` | Decoration cell = `period`³ conventional cubes (≥ 1) |
| `centering` | `P` | `P`, `I` or `F`: translations of the decoration cell applied to every position |
| `vectors` | — | `cell` only: three lattice vectors `[[a1], [a2], [a3]]` in `alat` units; `[[sublattice]]` positions are then fractional in these vectors |
| `site_classes` | `false` | `cell` only: one potential per site instead of per species (local moments and charges, as an SQS supercell needs) |

`period` / `centering` and `lattice = "cell"` exclude each other.

## `[[sublattice]]` (decorated lattice)

| Key | Required | Meaning |
|---|---|---|
| `name` | no (`S`) | Label |
| `positions` | cubic lattices and `cell` | `[[x, y, z], …]`, fractional coordinates of the decoration cell (or of the prototype cell). Optional for a named prototype: see below |
| `species` | yes | Species symbols (each a `[[species]]`); no duplicates within a sublattice |
| `concentrations` | with > 1 species | Same length as `species`; each > 0; sum to 1. May be omitted for one species |
| `radius` | no | ASA sphere radius of the sublattice's sites, in **Bohr**, shared by all its species. On every sublattice or on none (equal spheres). See [Sphere radii](#sphere-radii) |

One species on every sublattice is an ordered compound. Several species on a
sublattice is disorder on that sublattice. Any mix of the two is allowed
(partial disorder), with any number of species (binary to high-entropy).

### Examples

Pure bcc Fe: one sublattice, `centering = "I"`.

```toml
[structure]
lattice = "bcc"
alat = 2.8665
centering = "I"

[[sublattice]]
name = "bcc"
positions = [[0.0, 0.0, 0.0]]
species = ["Fe"]
```

Ordered B2 FeCo: `centering = "P"`, two sublattices (cube corner and centre).

Random fcc \(\text{Fe}_{66}\text{Ni}_{14}\text{Cr}_{20}\): `lattice = "fcc"`, `centering = "F"`, one sublattice
with `species = ["Fe", "Ni", "Cr"]` and `concentrations = [0.66, 0.14, 0.20]`
(`example/fe66ni14cr20_fcc.toml`).

Partially disordered L2\(_1\) \(\text{Co}_2\text{Fe}_{0.4}\text{Cr}_{0.6}\text{Al}\): the cell is a decoration of the
bcc graph with \(a_\text{bcc}=a/2\), so `period = 2`, `centering = "F"`; Co on
8c, Al on 4a, Fe/Cr random on 4b (`example/co2fe04cr06al_l21.toml`).

!!! tip "Site symmetry"
    The space group, the site groups and the start orbitals come from the structure. A cubic site starts from s, p\(_z\),
    t\(_{2g}\) and e\(_g\) as before; a site of lower symmetry starts from the orbital groups its site group allows.

## Hexagonal structures

The prototypes use the cell \(\mathbf a_1=(1,0,0)\), \(\mathbf a_2=(-\tfrac12,\tfrac{\sqrt3}{2},0)\),
\(\mathbf a_3=(0,0,c/a)\) in units of `alat` (= \(a\)). Basis sites in fractional coordinates:

| `lattice` | Sites | Sublattices without `positions` |
|---|---|---|
| `hex` | \((0,0,0)\) | one |
| `hcp` | \((0,0,0)\), \((\tfrac13,\tfrac23,\tfrac12)\) | one sublattice holds both sites; or two, one site each |
| `nias` | cation 2a: \((0,0,0)\), \((0,0,\tfrac12)\); anion 2c: \((\tfrac13,\tfrac23,\tfrac14)\), \((\tfrac23,\tfrac13,\tfrac34)\); optional interstitial 2d: \((\tfrac13,\tfrac23,\tfrac34)\), \((\tfrac23,\tfrac13,\tfrac14)\) | first `[[sublattice]]` = cation, second = anion; or four, one site each. With the 2d sites: a third `[[sublattice]]` = 2d; or six, one site each |

Without `positions` the sublattices take the prototype's sites in this order. The number of sublattices decides about the
optional sites. Without them the structure is the one of before. With `positions` (given on every sublattice) each position
must be a site of the prototype. Every site must belong to one sublattice. The exception is an optional site without a
position: the reader leaves it out. Positions split the sites in any other way. A structure outside the list takes
`lattice = "cell"` with `vectors` and `[[sublattice]]` positions.

The 2d sites are the interstitial sites of the NiAs structure. Each has three anions in its plane and six cations above and
below. They hold empty spheres, or the extra cations of a partly filled interstitial site (a species and a vacancy on one
sublattice). An ordered NiAs-type compound with empty spheres on 2d:

```toml
[structure]
lattice = "nias"
alat = 4.148            # Angstrom
c = 6.711               # Angstrom

[[species]]
symbol = "E"
z = 0
nval = 0

[[sublattice]]
name = "cation"
species = ["M"]         # a [[species]] symbol
radius = 3.294          # Bohr (S/w = 1.10)

[[sublattice]]
name = "anion"
species = ["X"]
radius = 3.144          # Bohr (S/w = 1.05)

[[sublattice]]
name = "2d"
species = ["E"]
radius = 2.395          # Bohr (S/w = 0.80); the three radii fill the cell
```

```toml
[structure]
lattice = "nias"
alat = 3.619            # Angstrom
c_over_a = 1.391

[[sublattice]]
name = "cation"
species = ["Ni"]

[[sublattice]]
name = "anion"
species = ["As"]
```

!!! warning "Validated range of the hexagonal structures"
    The ordered limit agrees with `method = "kspace"` (same Hamiltonian) to the accuracy of the recursion itself, as for the
    cubic structures: hcp Co and Cu, and NiAs-type NiAs and ferromagnetic MnSb, at levels 4 to 6 and 24 to 48 recursion steps
    (charges to 0.007 e, moments to about 1 %). Antiferromagnetic order with the two cation sites on separate sublattices,
    vacancies and empty spheres, and short-range order on more than one sublattice are not validated yet.

## Sphere radii

By default every site has the same ASA sphere: the average Wigner-Seitz radius \(w\), with
\(\tfrac{4\pi}{3}w^3\) = cell volume / number of sites. This default is unchanged bit for bit.

`radius` on every `[[sublattice]]` sets one sphere radius per sublattice by hand. The unit is Bohr, as for every radius in
the report. The sphere belongs to the site. All species on a sublattice share it. A metal and a vacancy on one partly filled
site therefore have one sphere. Empty spheres ([species with `z = 0`](hamiltonian.html#empty-spheres-and-vacancies)) on
interstitial sites usually need smaller radii than the atoms.

The spheres must fill the cell:

\[
\sum_{\text{sites } i}\tfrac{4\pi}{3}S_i^3=V_\text{cell}.
\]

The sum counts every site of a sublattice. The reader accepts radii with a volume sum within 0.1 % of the cell volume.
This tolerance is 0.03 % in the radii. Radii with three decimals in Bohr pass it. The reader then scales the accepted radii
by one common factor. After this step they fill the cell exactly. Their ratios stay as given. The result does not depend on
the number of digits. Radii outside the tolerance stop the run with an input error. The message gives the factor for a
filled cell. The report lists the radii in use, \(S/w\) and the volume share of each sublattice.

The same radii hold for `method = "asr"` and `method = "kspace"`. In the recursion the radial mesh of every component ends
at the radius of its sublattice. The potential parameters, the sphere Hartree term \(2q/S\) and the core are therefore those
of its own sphere. The Madelung matrix depends only on the positions. The length scale of the structure constants and of
the parameters stays \(w\). The screening constants are discussed under
[TB-LMTO-ASA](../hamiltonian/tb_lmto_asa.html#unequal-spheres).

```toml
[[sublattice]]
name = "anion"
species = ["Te"]
radius = 3.05          # Bohr
```

Automatic radii (from the overlap or from neutral spheres) are not implemented yet.

## `[[site]]` (general cell, k-space only)

`lattice = "cell"` takes one `[[site]]` per atom: `position = [x, y, z]`
(Cartesian, `alat` units) and `species` (a `[[species]]` symbol). Use it for
special quasirandom structures ([SQS generation](../guides/sqs.html)) as an
ordered-supercell cross-check of the recursion. `radius` (Bohr) on every site or on none sets the spheres as on
`[[sublattice]]`. The sites of one species share one potential (one class). They need one radius, except with
`site_classes = true`.

```toml
[structure]
lattice = "cell"
alat = 2.86
vectors = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
site_classes = true

[[site]]
position = [0.0, 0.0, 0.0]
species = "Fe"
```
