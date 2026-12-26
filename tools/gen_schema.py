#!/usr/bin/env python3
"""Write schema/asr.schema.json, the JSON Schema of the asr TOML input.

The key lists must equal the check_keys lists of src/asr_driver.f90;
tools/check_schema_keys.py tests this.  Edit the tables below, then run
    python3 tools/gen_schema.py
"""
import json
import pathlib

I, N, S, B = "integer", "number", "string", "boolean"


def k(typ, desc, default=None, **kw):
    d = {"type": typ, "description": desc}
    if default is not None:
        d["default"] = default
    d.update(kw)
    return d


def arr(desc, items, **kw):
    return {"type": "array", "description": desc, "items": items, **kw}


vec3 = arr("Three numbers", {"type": N}, minItems=3, maxItems=3)

calculation = {
    "name": k(S, "Free text, echoed in output headers", "asr"),
    "method": k(S, "asr: augmented-space recursion (default, also for ordered crystals). "
                   "kspace: Brillouin-zone reference, ordered structures only (internal test tool)",
                "asr", enum=["asr", "kspace"]),
}
structure = {
    "lattice": k(S, "Graph lattice sc, bcc or fcc; prototype b2, hex, hcp, nias; or cell (explicit vectors)",
                 "bcc", enum=["sc", "bcc", "fcc", "b2", "hex", "hcp", "nias", "cell"]),
    "alat": k(N, "Lattice constant of the graph lattice, Angstrom", exclusiveMinimum=0),
    "c_over_a": k(N, "Hexagonal prototypes: c/a (required for hex and nias; hcp defaults to ideal)", exclusiveMinimum=0),
    "coa": k(N, "Same as c_over_a", exclusiveMinimum=0),
    "c": k(N, "Hexagonal prototypes: c in Angstrom instead of c_over_a", exclusiveMinimum=0),
    "period": k(I, "Decoration cell = period^3 conventional cubes", 1, minimum=1),
    "centering": k(S, "Translations of the decoration cell applied to every position", "P", enum=["P", "I", "F"]),
    "vectors": arr("lattice = cell only: three lattice vectors in alat units", vec3, minItems=3, maxItems=3),
    "site_classes": k(B, "lattice = cell only: one potential per site instead of per species", False),
}
species = {
    "symbol": k(S, "Label; matches species in [[sublattice]] / [[site]]"),
    "z": k(I, "Atomic number; 0 is an empty sphere", minimum=0),
    "nval": k(I, "Valence electrons, 1 <= nval <= z; 0 with z = 0", minimum=0),
    "konfig": arr("[ns, np, nd, nf] valence principal quantum numbers, e.g. [4, 4, 3, 4] for Fe",
                  {"type": I, "minimum": 1}, minItems=4, maxItems=4),
    "occupations": arr("[n_s, n_d] of the neutral-atom start, e.g. [2.0, 6.0] for Fe", {"type": N, "minimum": 0},
                       minItems=2, maxItems=2),
    "spin_sign": k(I, "Sign of the start polarisation of this species; 0 starts it unpolarised", 1, enum=[-1, 0, 1]),
    "hubbard_u": k(N, "U of the d shell in eV; switches on DFT+U for this species", minimum=0),
    "hubbard_j": k(N, "J in eV, 0 <= J <= U; needs hubbard_u", 0, minimum=0),
    "hubbard_l": k(I, "Shell of the correction; only 2 (d) is supported; needs hubbard_u", 2, enum=[2]),
}
sublattice = {
    "name": k(S, "Label", "S"),
    "positions": arr("Fractional coordinates of the decoration cell (optional for named prototypes)", vec3),
    "species": arr("Species symbols (each a [[species]]); no duplicates", {"type": S}, minItems=1, uniqueItems=True),
    "concentrations": arr("Same length as species; each > 0; sum to 1 (may be omitted for one species)",
                          {"type": N, "exclusiveMinimum": 0}, minItems=1),
    "radius": k(N, "ASA sphere radius of the sublattice in Bohr; on every sublattice or on none", exclusiveMinimum=0),
}
site = {
    "position": {**vec3, "description": "Cartesian position in alat units (method = kspace)"},
    "species": k(S, "A [[species]] symbol"),
    "radius": k(N, "Sphere radius in Bohr; on every site or on none", exclusiveMinimum=0),
}
scf = {
    "spin": k(I, "1 non-magnetic, 2 collinear spin-polarised", 1, enum=[1, 2]),
    "xc": k(S, "libxc functional name: vbh, vwn, pw, pwmod, pbe", "vbh"),
    "relativistic": k(B, "Scalar-relativistic radial solver", True),
    "zeta0": k(N, "Initial spin polarisation (seed); default 0.1, 0.4 for kspace", minimum=-1, maximum=1),
    "mixing": k(N, "Anderson mixing parameter", 0.3, exclusiveMinimum=0, maximum=1),
    "tolerance": k(N, "Convergence of the potential, Ry; default 1e-5, 1e-6 for kspace", exclusiveMinimum=0),
    "max_iterations": k(I, "Iteration limit; default 60, 100 for kspace", minimum=1),
    "mix_metric": k(S, "Weight of each entry in the Anderson metric", "radial", enum=["radial", "valence"]),
    "step_limit": k(S, "Limit on one mixing step", "point", enum=["point", "norm"]),
    "converge_enu": k(B, "Stop only when the E_nu residual is also below tolerance", False),
    "sim_beta": k(N, "asr only: hardness of the screened-impurity charge model, 0 <= beta < lattice maximum "
                     "(about 1.39 on bcc)", 1.0, minimum=0),
    "mixing_restart": k(N, "asr only: linear step after an Anderson restart; default = mixing", minimum=0),
    "save_potential": k(S, "asr only: potential file written every iteration (relative to the input file)"),
    "start": k(S, "asr only: start potential; default endpoints if a sublattice holds two or more species, else atoms",
               enum=["atoms", "endpoints"]),
    "start_potential": k(S, "asr only: start from a saved potential file (excludes start)"),
}
asr = {
    "levels": k(I, "Recursion depth", 4, minimum=2),
    "recursion_steps": k(I, "Lanczos steps; 0 = levels, otherwise >= levels; default 200 with route ed3, 0 with route edc", minimum=0),
    "rank": k(I, "Maximum number of simultaneously flipped sites in an augmented-space state", 1, minimum=0),
    "supercell": k(I, "Read and ignored (earlier versions)"),
    "flip_radius": k(N, "Only sites within this distance may flip", 99),
    "cluster_radius": k(N, "Real-space cluster of the structure constants, in graph alat units", 1.2, exclusiveMinimum=0),
    "inversion_radius": k(N, "Cluster for their inversion in alat; 0 keeps cluster_radius", 0.0, minimum=0),
    "contour_points": k(I, "Gauss-Legendre nodes on the complex-energy contour", 32, minimum=1),
    "fermi_kt": k(N, "Electronic temperature, Ry; about 0.008 for energy differences", 0.001, minimum=0),
    "fermi_poles": k(I, "Matsubara poles enclosed; 0 = automatic", 0, minimum=0, maximum=200),
    "ed_terminator": k(S, "Tail of each chain; keep hull", "hull", enum=["hull", "bp", "avg2", "gap", "exact"]),
    "depth_tol": k(N, "A chain stops early when G changes by less than this", 1e-5, minimum=0),
    "chain_tol": k(N, "Route ed3: stop each contour chain on the change of its share; 0 = off", 0, minimum=0),
    "ed_metric": k(S, "Route ed3: scale of the chains", "gamma", enum=["central", "sublattice", "gamma"]),
    "route": k(S, "edc: AMscf energy-dependent H(2); ed3: full generalised ASA problem", "edc", enum=["edc", "ed3"]),
    "energy_block": k(I, "Contour energies per chain block; 0 = one chain per energy", 0, minimum=0),
    "ef_linear_max": k(N, "Ry; E_F steps up to this size are taken to first order; 0 = off", 0, minimum=0),
    "ef_scan": k(I, "Diagnostic: scan N(E) on 2*ef_scan+1 energies, then stop", 0, minimum=0),
    "ef_scan_step": k(N, "Energy step (Ry) for ef_scan", 2e-5, exclusiveMinimum=0),
    "ef_scan_center": k(N, "Centre energy (Ry) for ef_scan"),
    "ef_scan_dump": k(S, "Diagnostic: dump N(E) at the start potential to this file, then stop"),
    "alpha_scale": k(N, "Multiply the screening constants by this factor", 1, exclusiveMinimum=0),
    "common_alpha": k(B, "Diagnostic: one standard set of screening constants on every sphere", False),
    "depth_check": k(B, "After the last iteration evaluate the energy with chains cut by 4 and 8 steps", True),
    "sum_rule_check": k(B, "Diagnostic 6 Ry contour pass at iteration 1; default: only if every sublattice holds one species"),
}
epi = {
    "shells": k(I, "Coordination shells per sublattice; 0 switches the calculation off", 0, minimum=0, maximum=20),
    "lambda_points": k(I, "Gauss-Legendre nodes of the species path", 4, minimum=1),
    "symmetric": k(B, "One sublattice: compute U(c,s) with s >= c only", False),
    "mu_derivative": k(B, "Also dU_band/dmu, for the Fermi-level shift of a state with short-range order; needs fermi_kt > 0", False),
    "medium": k(S, "Sites around the pair: random, or correlated (short-range order of [[epi.sro]], else of [[sro]]); "
                   "correlated needs rank = 1", "random", enum=["random", "correlated"]),
    "energy_block": k(I, "Contour energies per block of the pair chains; default: energy_block of [asr]", minimum=0),
    "medium_tol": k(N, "Correlated medium: on-site couplings below this value are dropped", 1e-6, minimum=0, maximum=0.1),
    "file": k(S, "Pair tables (TOML)", "epi.toml"),
}
kspace = {
    "nk": k(I, "SCF k mesh nk^3", 12, minimum=4),
    "bz": k(S, "tetra: linear tetrahedron method; gauss: Gaussian smearing", "tetra", enum=["tetra", "gauss"]),
    "smear": k(N, "Gaussian width, Ry (bz = gauss)", 0.01, exclusiveMinimum=0),
    "sigma": k(N, "Hard-core screening radius of the alpha representation", 0.7, exclusiveMinimum=0),
    "trace": k(B, "Verbose iteration trace", False),
    "dos_nk": k(I, "k mesh of the DOS", 24, minimum=1),
    "sphere_ratio": k(N, "B2 only: sphere-radius ratio rA/rB", 1, exclusiveMinimum=0),
    "second_order": k(B, "Use the orthogonal H(2) instead of the full generalised ASA problem", False),
    "alpha_scale": k(N, "Multiply the screening constants by this factor", 1, exclusiveMinimum=0),
    "std_alpha": k(B, "Use the standard alpha set of the recursion", False),
}
dos = {
    "emin": k(N, "Energy window start, Ry", -1.0),
    "emax": k(N, "Energy window end, Ry; > emin", 1.0),
    "npoints": k(I, "Grid points; default 401, 801 for kspace", minimum=2),
    "eta": k(N, "Imaginary part of the energy (recursion) or Gaussian smearing (kspace); default 0.02, 0.01 for kspace",
             exclusiveMinimum=0),
}
output = {
    "dos_file": k(S, "DOS table", "dos.dat"),
    "out_file": k(S, "Report", "asr.out"),
    "params_file": k(S, "Potential parameters; method = kspace only", "params.dat"),
}
spectral = {
    "kpath": arr("Corners of the path, Cartesian, units 2 pi / a of the graph lattice", vec3, minItems=2),
    "labels": arr("One label per corner", {"type": S}),
    "nk": k(I, "Points per segment", 30, minimum=1),
    "emin": k(N, "Energy window start, Ry; default that of [dos]"),
    "emax": k(N, "Energy window end, Ry; default that of [dos]"),
    "npoints": k(I, "Energies", 201, minimum=2),
    "eta": k(N, "Imaginary part of the energy, Ry", 0.01, exclusiveMinimum=0),
    "rmax": k(N, "Largest displacement in the Fourier sum, units of a", 2.0, exclusiveMinimum=0),
    "window": k(S, "Weight of each displacement: ball (A >= 0) or sharp", "ball", enum=["ball", "sharp"]),
    "steps": k(I, "Length of the spectral chains; default recursion_steps", minimum=1),
    "file": k(S, "Output table", "spectral.dat"),
}
sro = {
    "sublattices": arr("Sublattice names; optional with one sublattice", {"type": S}),
    "shell": k(I, "Only the first shell (1) is implemented", 1, enum=[1]),
    "pairs": arr("[[species_a, species_b, alpha], ...]; alpha > 0 avoids contact, alpha < 0 orders",
                 {"type": "array", "minItems": 3, "maxItems": 3}),
}

epi_sro = {**sro, "shell": k(I, "Coordination shell of the pairs", 1, minimum=1, maximum=20)}


def table(props, desc, required=()):
    t = {"type": "object", "description": desc, "properties": props, "additionalProperties": False}
    if required:
        t["required"] = list(required)
    return t


epi["sro"] = {"type": "array", "description": "Short-range order around the pair (medium = correlated)",
              "items": table(epi_sro, "One SRO block", ["pairs"])}
schema = {
    "$schema": "http://json-schema.org/draft-07/schema#",
    "title": "asr input",
    "description": "One TOML file describes an asr run. Unknown keys are errors in the program too.",
    "type": "object",
    "additionalProperties": False,
    "properties": {
        "calculation": table(calculation, "Run name and method"),
        "structure": table(structure, "Geometry (Hamiltonian-independent)", ["alat"]),
        "species": {"type": "array", "description": "Atomic data (TB-LMTO-ASA)",
                    "items": table(species, "One species", ["symbol", "z", "nval"])},
        "sublattice": {"type": "array", "description": "Sublattices, species and concentrations",
                       "items": table(sublattice, "One sublattice", ["species"])},
        "site": {"type": "array", "description": "General cell, method = kspace only",
                 "items": table(site, "One site", ["position", "species"])},
        "scf": table(scf, "Self-consistency"),
        "asr": table(asr, "Recursion, contour, route, diagnostics"),
        "kspace": table(kspace, "Brillouin-zone reference (method = kspace)"),
        "dos": table(dos, "Energy window"),
        "output": table(output, "Output files"),
        "sro": {"type": "array", "description": "First-shell short-range order",
                "items": table(sro, "One SRO block", ["pairs"])},
        "spectral": table(spectral, "Bloch spectral function A(k,E)", ["kpath"]),
        "epi": table(epi, "Effective pair interactions"),
    },
}

if __name__ == "__main__":
    out = pathlib.Path(__file__).resolve().parent.parent / "schema" / "asr.schema.json"
    out.write_text(json.dumps(schema, indent=2) + "\n")
    print("wrote", out)
