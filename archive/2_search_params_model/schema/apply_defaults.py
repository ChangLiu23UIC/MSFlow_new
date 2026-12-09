#!/usr/bin/env python3
"""Fill a model extraction with default search parameters.

The model outputs extraction_template.json: every field is null unless the
protocol text states it, with an evidence quote. This step fills each null
from default_template.json and records where every value came from.

Merge rules:
- A scalar that is null takes the default; otherwise the extracted value is kept.
- A modification list (fixed / variable) that the text states *replaces* the
  default list entirely; it is not merged with it.
- Tolerance value and unit are filled together, so a stated value never gets
  paired with the default unit.
- FDR levels (psm / peptide / protein) are filled independently. Labelling
  convention: an FDR stated without a level ("1% FDR") is written to all three
  levels; "1% protein FDR" sets only protein, the other levels take the default.

Usage:
    python schema/apply_defaults.py extraction.json > filled.json
"""
import copy
import json
import sys
from pathlib import Path

DEFAULTS = json.loads((Path(__file__).parent / "default_template.json").read_text())

# Fields whose sub-values must be taken from the text or the default together
ATOMIC = {"precursor_tolerance", "fragment_tolerance"}


def apply_defaults(extracted: dict) -> dict:
    filled = copy.deepcopy(DEFAULTS)
    source = {}
    evidence = {}

    for field, default in DEFAULTS.items():
        got = extracted.get(field) or {}
        if got.get("evidence"):
            evidence[field] = got["evidence"]

        if not isinstance(default, dict):  # e.g. acquisition_method: "DDA"
            value = got.get("value")
            if value is not None:
                filled[field] = value
            source[field] = "text" if value is not None else "default"
            continue

        if field in ATOMIC:
            stated = got.get("value") is not None
            if stated:
                filled[field] = {k: got.get(k) for k in default}
            source[field] = "text" if stated else "default"
            continue

        for key in default:
            value = got.get(key)
            if value is not None:
                filled[field][key] = value
            source[f"{field}.{key}"] = "text" if value is not None else "default"

    return {"parameters": filled, "source": source, "evidence": evidence}


if __name__ == "__main__":
    extraction = json.load(open(sys.argv[1]) if len(sys.argv) > 1 else sys.stdin)
    json.dump(apply_defaults(extraction), sys.stdout, indent=2)
    print()
