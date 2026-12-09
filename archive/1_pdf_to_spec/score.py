"""Score built specs against hand-made answer keys, so a prompt change gets a number.

An answer key is `<paper>.answer.yaml` next to `<paper>.pdf` (see
Test_papers/test_1.answer.yaml for the shape). Its `analyses` has three lists:
`required` (a miss is a miss), `absent` (naming one is a false alarm) and `arguable`
(counted neither way — the paper is ambiguous and so is the vocabulary).

    python score.py <pdf-or-directory> --model recursive/flint-v1.0:free

Needs MSFLOW_MINERU_CMD and MSFLOW_LLM_API_KEY, like spec_gen itself. Every paper is
eight model calls, so a directory of six papers is roughly a free tier's day.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import sys
import time
from pathlib import Path

import yaml

# Answer-key method fields → where the spec keeps them.
_METHOD_FIELDS = {
    "instrument": ("experimental_design", "instrument"),
    "acquisition": ("experimental_design", "acquisition"),
    "search_engine": ("verification", "original_method", "search_engine"),
    "enzyme": ("verification", "original_method", "enzyme"),
    "missed_cleavages": ("verification", "original_method", "missed_cleavages"),
    "fdr": ("verification", "original_method", "fdr"),
    "precursor_tolerance": ("verification", "original_method", "precursor_tolerance"),
    "fragment_tolerance": ("verification", "original_method", "fragment_tolerance"),
}


def _get(d, *path):
    for p in path:
        if not isinstance(d, dict):
            return None
        d = d.get(p)
    return d


def _same_fact(got, want) -> bool:
    """Loose equality for method values: 'MaxQuant 1.3.0.5' ~ 'MaxQuant', '7 ppm' ~ '7',
    '1%' ~ '0.01'. The leading word or the number is the fact; units and versions are
    presentation."""
    if got is None or want is None:
        return False
    g, w = str(got).strip().lower(), str(want).strip().lower()
    if g == w:
        return True
    gn, wn = re.findall(r"\d+(?:\.\d+)?", g), re.findall(r"\d+(?:\.\d+)?", w)
    if gn and wn:
        a, b = float(gn[0]), float(wn[0])
        if a == b or ("%" in w and abs(a * 100 - b) < 1e-9) or ("%" in g and abs(b * 100 - a) < 1e-9):
            return True
    gw, ww = re.sub(r"[^a-z]", "", g.split()[0]), re.sub(r"[^a-z]", "", w.split()[0])
    return bool(gw) and gw == ww


def score(spec: dict, answer: dict) -> dict:
    a = answer.get("analyses", {})
    required, absent = set(a.get("required", [])), set(a.get("absent", []))
    arguable = set(a.get("arguable", []))
    got = {s["analysis"] for s in _get(spec, "analysis_plan", "steps") or []}

    hits, missed = 0, []
    for field, path in _METHOD_FIELDS.items():
        want = _get(answer, "methods", field)
        if want is None:
            continue
        g = _get(spec, *path)
        if _same_fact(g, want):
            hits += 1
        else:
            missed.append((field, g, want))

    return {
        "analyses": {
            "hit": sorted(got & required),
            "missed": sorted(required - got),
            "false": sorted(got & absent),
            "ignored": sorted(got & arguable),
            "n_required": len(required),
        },
        "methods": {"hit": hits, "missed": missed},
        # Not scored: 'compound_12' and 'furoxan_12' are one group, and no string rule
        # knows it. Shown so a reader can judge.
        "groups": {"got": list(_get(spec, "experimental_design", "groups") or {}),
                   "want": list(_get(answer, "design", "groups") or {})},
        "organism": _same_fact(_get(spec, "inputs", "fasta", "organism"), answer.get("organism")),
        "accession": _get(spec, "meta", "source", "repository", "accession")
                     == _get(answer, "paper", "accession"),
        "experiment_type": spec.get("experiment_type") == answer.get("experiment_type"),
        "quant_strategy": _same_fact(_get(spec, "experimental_design", "quant_strategy"),
                                     _get(answer, "design", "quant_strategy")),
    }


def summary_line(name: str, r: dict) -> str:
    an = r["analyses"]
    flags = " ".join(f"{k}={'ok' if r[k] else 'X'}"
                     for k in ("organism", "accession", "experiment_type", "quant_strategy"))
    line = (f"{name:12s} analyses {len(an['hit'])}/{an['n_required']} +{len(an['false'])} false"
            f" | methods {r['methods']['hit']}/{r['methods']['hit'] + len(r['methods']['missed'])}"
            f" | {flags}")
    if an["missed"] or an["false"]:
        line += f"  (missed {an['missed']}, false {an['false']})"
    line += f" | groups {', '.join(r['groups']['got']) or '—'} (want {', '.join(r['groups']['want']) or '—'})"
    return line


def _papers(target: Path) -> list[tuple[Path, Path]]:
    pdfs = [target] if target.is_file() else sorted(target.glob("*.pdf"))
    pairs = [(p, p.with_suffix(".answer.yaml")) for p in pdfs]
    return [(p, a) for p, a in pairs if a.exists()]


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("target", type=Path, help="a PDF with a .answer.yaml beside it, or a directory")
    ap.add_argument("--model", default=os.getenv("MSFLOW_LLM_MODEL"))
    ap.add_argument("--base", default=os.getenv("MSFLOW_LLM_BASE") or "https://openrouter.ai/api/v1")
    ap.add_argument("--json", action="store_true", help="dump the full score dicts too")
    args = ap.parse_args(argv)
    if not args.model:
        ap.error("--model or MSFLOW_LLM_MODEL is required")

    import spec_gen  # noqa: PLC0415 — after argparse so --help stays instant

    pairs = _papers(args.target)
    if not pairs:
        print(f"no <paper>.pdf with a <paper>.answer.yaml under {args.target}", file=sys.stderr)
        return 1
    for pdf, key in pairs:
        answer = yaml.safe_load(key.read_text(encoding="utf-8"))
        t = time.time()
        spec, _ = spec_gen.build_spec(pdf_path=str(pdf), sdrf_text=None, doi=None,
                                      model=args.model, llm_base=args.base, spec_id=pdf.stem)
        r = score(spec, answer)
        print(summary_line(pdf.stem, r) + f"  [{time.time() - t:.0f}s]")
        for field, g, want in r["methods"]["missed"]:
            print(f"{'':12s}   method {field}: got {g!r}, want {want!r}")
        if args.json:
            print(json.dumps(r, indent=2, default=str))
    return 0


if __name__ == "__main__":
    sys.exit(main())
