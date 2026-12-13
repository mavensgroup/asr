#!/usr/bin/env python3
"""Fail if schema/asr.schema.json and the check_keys lists of src/asr_driver.f90 differ."""
import json
import pathlib
import re
import sys

root = pathlib.Path(__file__).resolve().parent.parent
src = (root / "src" / "asr_driver.f90").read_text()
src = re.sub(r"&\s*\n\s*", "", src)          # join continuation lines
code = {}
for m in re.finditer(r"call check_keys\(\w+,\s*\[(.*?)\],\s*'([^']*)'", src):
    keys = set(re.findall(r"'([^']*)'", m.group(1)))
    code[m.group(2)] = {x.strip() for x in keys}

schema = json.loads((root / "schema" / "asr.schema.json").read_text())
props = schema["properties"]
want = {"top level": set(props)}
for name, sec in props.items():
    body = sec["items"] if sec["type"] == "array" else sec
    label = f"[[{name}]]" if sec["type"] == "array" else f"[{name}]"
    want[label] = set(body["properties"])

bad = 0
for label in sorted(set(code) | set(want)):
    if code.get(label) != want.get(label):
        bad += 1
        print(f"{label}: only in Fortran {sorted((code.get(label) or set()) - (want.get(label) or set()))}, "
              f"only in schema {sorted((want.get(label) or set()) - (code.get(label) or set()))}")
print("schema and reader agree" if not bad else f"{bad} sections differ")
sys.exit(1 if bad else 0)
