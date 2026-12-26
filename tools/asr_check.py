#!/usr/bin/env python3
"""asr_check: validate an asr TOML input before it goes to the queue.

    python3 tools/asr_check.py input.toml [more.toml ...]
    python3 tools/asr_check.py --template alloy > my.toml

Python 3.11+, standard library only (runs on a login node).  It checks the file against
schema/asr.schema.json (types, enums, ranges, unknown keys) and then the cross-key rules of the
reader and some physics advice.  Exit status: 0 = no errors, 1 = errors, 2 = file unreadable.
Warnings never change the exit status.
"""
import json
import math
import pathlib
import sys
import tomllib

ROOT = pathlib.Path(__file__).resolve().parent.parent
BOHR = 0.529177210903  # Angstrom
CENTERING = {"P": 1, "I": 2, "F": 4}

TEMPLATES = {
    "alloy": """\
[calculation]
name = "random fcc alloy"

[structure]
lattice = "fcc"
alat = 3.6            # Angstrom
centering = "F"

[[sublattice]]
name = "fcc"
positions = [[0.0, 0.0, 0.0]]
species = ["Fe", "Ni"]
concentrations = [0.5, 0.5]

[[species]]
symbol = "Fe"
z = 26
nval = 8
konfig = [4, 4, 3, 4]
occupations = [2.0, 6.0]

[[species]]
symbol = "Ni"
z = 28
nval = 10
konfig = [4, 4, 3, 4]
occupations = [2.0, 8.0]

[scf]
spin = 2

[asr]
levels = 4
route = "ed3"

[dos]
emin = -0.9
emax = 0.8
""",
    "ordered": """\
[calculation]
name = "ordered B2"

[structure]
lattice = "bcc"
alat = 2.86
centering = "P"

[[sublattice]]
name = "corner"
positions = [[0.0, 0.0, 0.0]]
species = ["Fe"]

[[sublattice]]
name = "centre"
positions = [[0.5, 0.5, 0.5]]
species = ["Co"]

[[species]]
symbol = "Fe"
z = 26
nval = 8
konfig = [4, 4, 3, 4]
occupations = [2.0, 6.0]

[[species]]
symbol = "Co"
z = 27
nval = 9
konfig = [4, 4, 3, 4]
occupations = [2.0, 7.0]

[scf]
spin = 2

[asr]
levels = 4
""",
}


class Report:
    def __init__(self):
        self.errors, self.warnings, self.notes = [], [], []

    def err(self, where, msg):
        self.errors.append(f"{where}: {msg}")

    def warn(self, where, msg):
        self.warnings.append(f"{where}: {msg}")

    def note(self, where, msg):
        self.notes.append(f"{where}: {msg}")


# ----- a small JSON Schema subset: type, enum, min/max, items, required, additionalProperties -----
def _type_ok(v, t):
    if t == "integer":
        return isinstance(v, int) and not isinstance(v, bool)
    if t == "number":
        return isinstance(v, (int, float)) and not isinstance(v, bool)
    return {"string": str, "boolean": bool, "array": list, "object": dict}[t] is type(v) or isinstance(v, {
        "string": str, "boolean": bool, "array": list, "object": dict}[t])


def validate(v, s, path, rep):
    t = s.get("type")
    if t and not _type_ok(v, t):
        rep.err(path, f"expected {t}, got {type(v).__name__} ({v!r})")
        return
    if "enum" in s and v not in s["enum"]:
        rep.err(path, f"{v!r} is not one of {s['enum']}")
    if isinstance(v, (int, float)) and not isinstance(v, bool):
        if "minimum" in s and v < s["minimum"]:
            rep.err(path, f"{v} is below the minimum {s['minimum']}")
        if "maximum" in s and v > s["maximum"]:
            rep.err(path, f"{v} is above the maximum {s['maximum']}")
        if "exclusiveMinimum" in s and v <= s["exclusiveMinimum"]:
            rep.err(path, f"{v} must be > {s['exclusiveMinimum']}")
    if isinstance(v, list):
        if "minItems" in s and len(v) < s["minItems"]:
            rep.err(path, f"needs at least {s['minItems']} entries, has {len(v)}")
        if "maxItems" in s and len(v) > s["maxItems"]:
            rep.err(path, f"takes at most {s['maxItems']} entries, has {len(v)}")
        if s.get("uniqueItems") and len({json.dumps(x) for x in v}) != len(v):
            rep.err(path, "entries must be unique")
        for i, x in enumerate(v):
            if "items" in s:
                validate(x, s["items"], f"{path}[{i}]", rep)
    if isinstance(v, dict):
        props = s.get("properties", {})
        for key in s.get("required", []):
            if key not in v:
                rep.err(path, f'missing required key "{key}"')
        for key, val in v.items():
            if key not in props:
                if s.get("additionalProperties") is False:
                    rep.err(path, f'unknown key "{key}"' + _suggest(key, props))
                continue
            validate(val, props[key], f"{path}.{key}", rep)


def _suggest(key, props):
    import difflib
    m = difflib.get_close_matches(key, list(props), n=1)
    return f' (did you mean "{m[0]}"?)' if m else ""


# ----- cross-key rules and physics advice -----
def cell_volume_bohr3(st, subs):
    """Cell volume and site count for a cubic graph lattice with explicit positions, else None."""
    if st.get("lattice") not in ("sc", "bcc", "fcc") or "alat" not in st:
        return None
    if any("positions" not in s for s in subs):
        return None
    n = sum(len(s["positions"]) for s in subs) * CENTERING.get(st.get("centering", "P"), 1)
    vol = (st.get("period", 1) * st["alat"] / BOHR) ** 3
    return vol, n


def cross_checks(d, rep):
    calc = d.get("calculation", {})
    method = calc.get("method", "asr")
    kspace = method == "kspace"
    st, scf, asr = d.get("structure", {}), d.get("scf", {}), d.get("asr", {})
    species = {s.get("symbol"): s for s in d.get("species", []) if isinstance(s, dict)}
    subs = [s for s in d.get("sublattice", []) if isinstance(s, dict)]

    if "kind" in calc:
        rep.err("[calculation]", "kind is no longer read; use method")
    if kspace:
        for sec in ("asr", "epi", "spectral", "sro"):
            if sec in d:
                rep.err(f"[{sec}]", 'is read with method = "asr" only')
        for key in ("sim_beta", "start", "start_potential", "save_potential", "mixing_restart"):
            if key in scf:
                rep.err("[scf]", f'{key} is read with method = "asr" only')
    else:
        if "kspace" in d:
            rep.err("[kspace]", 'is read with method = "kspace" only')
        if "params_file" in d.get("output", {}):
            rep.err("[output]", 'params_file is written by method = "kspace" only')
    if "start" in scf and "start_potential" in scf:
        rep.err("[scf]", "give either start or start_potential, not both")

    # species
    for sym, s in species.items():
        z, nval = s.get("z"), s.get("nval")
        if isinstance(z, int) and isinstance(nval, int):
            if z == 0 and nval != 0:
                rep.err(f"[[species]] {sym}", "an empty sphere (z = 0) needs nval = 0")
            if z > 0 and not 1 <= nval <= z:
                rep.err(f"[[species]] {sym}", f"nval = {nval} must be between 1 and z = {z}")
            if z == 0 and "hubbard_u" in s:
                rep.err(f"[[species]] {sym}", "hubbard_u needs an atom (z > 0)")
        if "hubbard_j" in s or "hubbard_l" in s:
            if "hubbard_u" not in s:
                rep.err(f"[[species]] {sym}", "hubbard_j / hubbard_l need hubbard_u")
        if "hubbard_u" in s and isinstance(s.get("hubbard_j", 0), (int, float)) and s.get("hubbard_j", 0) > s["hubbard_u"]:
            rep.err(f"[[species]] {sym}", "hubbard_j must not exceed hubbard_u")
    names = [s.get("symbol") for s in d.get("species", []) if isinstance(s, dict)]
    for sym in {x for x in names if names.count(x) > 1}:
        rep.err("[[species]]", f'symbol "{sym}" is defined twice')

    # sublattices
    if not subs and not d.get("site"):
        rep.err("input", "needs at least one [[sublattice]] (or [[site]] with method = kspace)")
    if d.get("site") and not kspace:
        rep.err("[[site]]", 'is read with method = "kspace" only; use [[sublattice]]')
    used = set()
    for i, s in enumerate(subs):
        w = f"[[sublattice]] {s.get('name', i + 1)}"
        sp, conc = s.get("species", []), s.get("concentrations")
        used.update(x for x in sp if isinstance(x, str))
        for x in sp:
            if isinstance(x, str) and x not in species:
                rep.err(w, f'species "{x}" has no [[species]] entry')
        if len(sp) > 1 and conc is None:
            rep.err(w, "several species need concentrations")
        if conc is not None and isinstance(conc, list):
            if len(conc) != len(sp):
                rep.err(w, f"{len(conc)} concentrations for {len(sp)} species")
            elif all(isinstance(c, (int, float)) for c in conc) and abs(sum(conc) - 1) > 1e-8:
                rep.err(w, f"concentrations sum to {sum(conc):.10g}, not 1")
        if kspace and len(sp) > 1:
            rep.err(w, 'disorder needs method = "asr"')
    for sym in species:
        if sym not in used and subs:
            rep.warn(f"[[species]] {sym}", "is not used by any sublattice")

    # radii: on every sublattice or on none; spheres must fill the cell
    nrad = sum("radius" in s for s in subs)
    if 0 < nrad < len(subs):
        rep.err("[[sublattice]]", "radius must be on every sublattice or on none")
    elif nrad == len(subs) and subs:
        cv = cell_volume_bohr3(st, subs)
        if cv:
            vol, _ = cv
            tot = sum(4 * math.pi / 3 * s["radius"] ** 3 * len(s["positions"]) * CENTERING.get(st.get("centering", "P"), 1)
                      for s in subs)
            dev = tot / vol - 1
            if abs(dev) > 1e-3:
                rep.err("[[sublattice]]", f"the spheres fill {100 * tot / vol:.3f} % of the cell (tolerance 0.1 %); "
                        f"scale all radii by {(vol / tot) ** (1 / 3):.5f}")
            else:
                rep.note("[[sublattice]]", f"spheres fill the cell to {100 * dev:+.3f} %")
        else:
            rep.note("[[sublattice]]", "radii not checked against the cell volume (prototype or cell lattice)")

    # structure
    lat = st.get("lattice", "bcc")
    if lat in ("hex", "nias") and not any(k in st for k in ("c", "c_over_a", "coa")):
        rep.err("[structure]", f'lattice = "{lat}" needs c_over_a (or c)')
    if lat == "cell" and "vectors" not in st:
        rep.err("[structure]", 'lattice = "cell" needs vectors')
    if ("period" in st or "centering" in st) and lat == "cell":
        rep.err("[structure]", "period / centering exclude lattice = cell")
    if lat != "cell" and ("vectors" in st or "site_classes" in st):
        rep.err("[structure]", 'vectors / site_classes are for lattice = "cell" only')
    if sum(k in st for k in ("c", "c_over_a", "coa")) > 1:
        rep.warn("[structure]", "c, c_over_a and coa are alternatives; give one")
    for s in subs:
        for p in s.get("positions", []):
            if isinstance(p, list) and lat in ("sc", "bcc", "fcc") and not kspace and any(
                    isinstance(x, (int, float)) and not 0 <= x < 1 for x in p):
                rep.warn(f"[[sublattice]] {s.get('name', '')}", f"position {p} is outside [0, 1) of the cell")

    # asr
    lv = asr.get("levels", 4)
    steps = asr.get("recursion_steps", 200 if asr.get("route", "edc") == "ed3" else 0)
    if isinstance(steps, int) and isinstance(lv, int) and steps != 0 and steps < lv:
        rep.err("[asr]", f"recursion_steps = {steps} must be 0 or >= levels = {lv}")
    if "ed_metric" in asr and asr.get("route", "edc") != "ed3":
        rep.warn("[asr]", "ed_metric is read by route ed3 only")
    if asr.get("chain_tol", 0) and asr.get("route", "edc") != "ed3":
        rep.warn("[asr]", "chain_tol is read by route ed3 only")
    if asr.get("ed_terminator") == "exact" and (asr.get("route", "edc") != "ed3" or asr.get("energy_block", 0) != 0):
        rep.err("[asr]", 'ed_terminator = "exact" needs route = "ed3" and energy_block = 0')
    if asr.get("ed_terminator") in ("bp", "avg2", "gap", "exact"):
        rep.warn("[asr]", f'ed_terminator = "{asr["ed_terminator"]}" is a diagnostic; production uses "hull"')
    if not kspace and species and any(s.get("z") == 0 for s in species.values()):
        period = st.get("period", 1)
        cr = asr.get("cluster_radius", 1.2)
        if isinstance(cr, (int, float)) and cr < 1.2 * period:
            rep.warn("[asr]", f"empty spheres present and cluster_radius = {cr} is below 1.2 x period = {1.2 * period}: "
                     "an atom may find no atom neighbour (cluster_radius is in graph alat units)")
    kt = asr.get("fermi_kt", 0.001)
    if not kspace and isinstance(kt, (int, float)) and kt < 0.004 and (asr.get("route") == "ed3" or "epi" in d):
        rep.note("[asr]", f"fermi_kt = {kt} Ry: for energy differences take about 0.008 Ry (manual: Recursion and terminators)")
    if asr.get("ef_scan_dump") or asr.get("ef_scan", 0):
        rep.note("[asr]", "ef_scan diagnostics stop the run after the scan; no SCF is done")

    # dos / spectral / epi / sro
    dos = d.get("dos", {})
    emin, emax = dos.get("emin", -1.0), dos.get("emax", 1.0)
    if isinstance(emin, (int, float)) and isinstance(emax, (int, float)) and emax <= emin:
        rep.err("[dos]", "emax must be larger than emin")
    sp = d.get("spectral")
    if isinstance(sp, dict):
        kp, lab = sp.get("kpath", []), sp.get("labels", [])
        if lab and len(lab) != len(kp):
            rep.err("[spectral]", f"{len(lab)} labels for {len(kp)} kpath corners")
        if "steps" in sp and isinstance(steps, int) and steps and sp["steps"] > steps:
            rep.note("[spectral]", "steps exceeds recursion_steps")
        if any(len(s.get("species", [])) > 1 for s in subs) and lat == "fcc" and st.get("period", 1) > 1:
            rep.warn("[spectral]", "every sublattice must be one lattice of translations (not L1_2)")
    ep = d.get("epi")
    if isinstance(ep, dict) and ep.get("shells", 0) == 0:
        rep.note("[epi]", "shells = 0: the calculation is switched off")
    nsp = max((len(s.get("species", [])) for s in subs), default=1)
    if isinstance(ep, dict) and ep.get("shells", 0) > 0 and ep.get("lambda_points", 4) == 1:
        rep.warn("[epi]", "lambda_points = 1 is a first survey only (error about 2 % of the largest entry)")
    if isinstance(ep, dict) and ep.get("shells", 0) > 0 and nsp >= 4:
        rep.note("[epi]", f"{nsp} species on a sublattice: the pair run costs 200-400 SCF Fermi passes per shell; use MPI")
    if isinstance(ep, dict):
        if ep.get("medium", "random") == "correlated":
            if asr.get("rank", 1) != 1:
                rep.err("[epi]", 'medium = "correlated" needs [asr] rank = 1')
            if not ep.get("sro") and not d.get("sro"):
                rep.err("[epi]", 'medium = "correlated" needs [[epi.sro]] or [[sro]]')
        elif "sro" in ep:
            rep.err("[[epi.sro]]", 'needs [epi] medium = "correlated"')
        if ep.get("mu_derivative") and isinstance(kt, (int, float)) and kt <= 0:
            rep.err("[epi]", "mu_derivative needs [asr] fermi_kt > 0")
    blocks = [(f"[[sro]] {i + 1}", r) for i, r in enumerate(d.get("sro", []))]
    if isinstance(ep, dict):
        blocks += [(f"[[epi.sro]] {i + 1}", r) for i, r in enumerate(ep.get("sro", []))]
    for where, r in blocks:
        if not isinstance(r, dict):
            continue
        if len(subs) > 1 and "sublattices" not in r:
            rep.err(where, "sublattices is needed with more than one sublattice")
        known = {n.get("name", "S") for n in subs}
        for n in r.get("sublattices", []):
            if n not in known:
                rep.err(where, f'sublattice "{n}" does not exist')
        for pr in r.get("pairs", []):
            if isinstance(pr, list) and len(pr) == 3:
                for x in pr[:2]:
                    if x not in species:
                        rep.err(where, f'species "{x}" has no [[species]] entry')
                if not isinstance(pr[2], (int, float)) or isinstance(pr[2], bool) or pr[2] > 1:
                    rep.err(where, f"alpha = {pr[2]!r} must be a number <= 1")

    if scf.get("spin", 1) == 1 and any(s.get("spin_sign") not in (None, 1) for s in species.values()):
        rep.note("[[species]]", "spin_sign has no effect with spin = 1")
    if d.get("sublattice") and scf.get("spin", 1) == 1 and "zeta0" in scf:
        rep.note("[scf]", "zeta0 has no effect with spin = 1")


def check_file(path):
    rep = Report()
    try:
        with open(path, "rb") as f:
            data = tomllib.load(f)
    except tomllib.TOMLDecodeError as e:
        rep.err("toml", str(e))
        return rep, 2
    except OSError as e:
        rep.err("file", str(e))
        return rep, 2
    schema = json.loads((ROOT / "schema" / "asr.schema.json").read_text())
    validate(data, schema, "input", rep)
    try:  # the cross rules assume the types are right; after type errors they may fail
        cross_checks(data, rep)
    except (TypeError, AttributeError, KeyError, ValueError):
        if not rep.errors:
            raise
        rep.note("input", "cross-key checks stopped early because of the errors above")
    return rep, (1 if rep.errors else 0)


def main(argv):
    if len(argv) >= 2 and argv[0] == "--template":
        if argv[1] not in TEMPLATES:
            print(f"templates: {', '.join(TEMPLATES)}", file=sys.stderr)
            return 2
        sys.stdout.write(TEMPLATES[argv[1]])
        return 0
    if not argv or argv[0] in ("-h", "--help"):
        print(__doc__)
        return 0
    worst = 0
    for p in argv:
        rep, code = check_file(p)
        print(f"{p}: {'FAILED' if rep.errors else 'ok'} ({len(rep.errors)} errors, {len(rep.warnings)} warnings)")
        for tag, items in (("error", rep.errors), ("warning", rep.warnings), ("note", rep.notes)):
            for m in items:
                print(f"  {tag}: {m}")
        worst = max(worst, code)
    return worst


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
