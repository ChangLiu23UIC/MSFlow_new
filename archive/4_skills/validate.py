"""Validate msskills are in good format AND compatible with the workflow design.

Two layers:
  1. STRUCTURAL — each SKILL.md parses, has name/description, name matches its
     directory, parameters are well-typed, scripts/ exists, skills.json is in sync.
  2. WORKFLOW-COMPAT — every parameter the workflow harness sets on a node of this
     skill is actually DECLARED in the skill's SKILL.md. A param the design sets but
     the skill doesn't declare is a silent mismatch the executor has to guess at.

Run:  python msskills/validate.py        (exit 1 on any ERROR)
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import yaml

HERE = Path(__file__).parent
VALID_TYPES = {"string", "number", "enum", "boolean"}

# Parameters the backend workflow harness sets per skill (agent/workflow_harness.py).
# Keep in sync if the harness's add_node parameter sets change.
HARNESS_PARAMS = {
    "raw-to-mzml": {"vendor", "peak_picking", "centroiding", "compression",
                    "recursive", "file_pattern"},
    "download-fasta": {"organism", "source", "include_isoforms", "reviewed_only",
                       "include_contaminants"},
    "add-reverse-decoys": {"decoy_prefix", "force_regenerate"},
    "mzml-database-search": {"search_type", "enzyme", "missed_cleavages",
                             "precursor_tolerance", "fragment_tolerance",
                             "fixed_mods", "variable_mods", "fdr_threshold"},
    "proteomics-analysis": {"analysis_type"},
    "proteomics-plotting": set(),
}


def _frontmatter(path: Path) -> dict:
    parts = path.read_text(encoding="utf-8").split("---", 2)
    if len(parts) < 3:
        raise ValueError("missing --- frontmatter")
    return yaml.safe_load(parts[1]) or {}


def main() -> int:
    errors: list[str] = []
    warnings: list[str] = []
    infos: list[str] = []

    skill_dirs = sorted(p.parent for p in HERE.glob("*/SKILL.md"))
    found_names = set()

    for d in skill_dirs:
        name_hint = d.name
        try:
            fm = _frontmatter(d / "SKILL.md")
        except Exception as e:  # noqa: BLE001
            errors.append(f"{name_hint}: cannot parse SKILL.md ({e})")
            continue

        name = fm.get("name")
        if not name:
            errors.append(f"{name_hint}: missing 'name'")
            continue
        found_names.add(name)
        if name != name_hint:
            errors.append(f"{name}: 'name' != directory '{name_hint}'")
        if not fm.get("description"):
            errors.append(f"{name}: missing 'description'")

        inputs = fm.get("inputs", [])
        outputs = fm.get("outputs", [])
        if not isinstance(inputs, list) or not isinstance(outputs, list):
            errors.append(f"{name}: inputs/outputs must be lists")
        if not outputs:
            errors.append(f"{name}: no outputs declared (a node must produce something)")
        if not inputs:
            infos.append(f"{name}: no inputs — treated as a SOURCE node (ok if intended)")

        # parameters
        declared = set()
        for p in fm.get("parameters", []) or []:
            pname = p.get("name")
            ptype = p.get("type")
            if not pname:
                errors.append(f"{name}: a parameter is missing 'name'")
                continue
            if pname in declared:
                errors.append(f"{name}.{pname}: duplicate parameter name")
            declared.add(pname)
            if ptype not in VALID_TYPES:
                errors.append(f"{name}.{pname}: invalid type {ptype!r} (use {sorted(VALID_TYPES)})")
            if ptype == "enum" and not p.get("values"):
                errors.append(f"{name}.{pname}: enum without 'values'")

        # scripts dir
        if not (d / "scripts").is_dir():
            warnings.append(f"{name}: no scripts/ directory")

        # WORKFLOW-COMPAT: every harness-set param must be declared
        missing = HARNESS_PARAMS.get(name, set()) - declared
        if missing:
            errors.append(f"{name}: workflow sets undeclared param(s): {sorted(missing)} "
                          f"— add them to SKILL.md parameters")

    # skills.json sync
    sj = HERE / "skills.json"
    if sj.exists():
        listed = set(json.loads(sj.read_text(encoding="utf-8")).get("skills", []))
        if listed != found_names:
            errors.append(f"skills.json out of sync: listed={sorted(listed)} "
                          f"found={sorted(found_names)}")

    for i in infos:
        print(f"  [info ] {i}")
    for w in warnings:
        print(f"  [warn ] {w}")
    for e in errors:
        print(f"  [ERROR] {e}")
    print()
    if errors:
        print(f"FAIL — {len(errors)} error(s). Skills not fully compatible with the workflow design.")
        return 1
    print(f"PASS — {len(found_names)} skills well-formed and workflow-compatible.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
