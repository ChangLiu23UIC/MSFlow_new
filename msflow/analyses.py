"""Step 4: read from the paper what the authors did with the data after the search.

The database search settings come from Paper_model (step 3). What follows the search
(normalisation, the statistical test, the plots) is only in the paper's own words, so a
model reads it: the parts of the paper that talk about data analysis are picked out by
keyword, and the model answers in JSON held to a schema by the server.

Nothing the model says is taken on trust where code can check it: an analysis is kept
only if the paper uses the words for it (no volcano plot unless "volcano" is in the
text), and `needs` may only name `processing` or another analysis.

    python -m msflow.analyses data/pdf_cache/<hash>-pipeline/doc/auto/doc.md
"""

from __future__ import annotations

import json
import re
from typing import Callable

import requests

from . import config

MAX_EXCERPT_CHARS = 30000   # about 8k tokens, a third of Gemma's context as it is served
MAX_PARAGRAPH_CHARS = 1800  # a keyword paragraph longer than this is cut
MAX_REPLY_TOKENS = 2500
MAX_ANALYSES = 12
TEMPERATURE = 0.1

# An analysis type, and the words a paper uses when it ran one. `other` is never checked.
TYPES = {
    "differential_abundance": r"t-?test|anova|limma|differential|fold[- ]?change|significan|p[- ]?value|fdr",
    "volcano_plot": r"volcano",
    "pca": r"\bpca\b|principal component",
    "heatmap": r"heat ?map",
    "correlation": r"correlat",
    "clustering": r"cluster",
    "pathway_enrichment": r"enrich|gene ontology|\bgo\b|kegg|pathway|reactome",
    "interaction_network": r"network|string|interact",
    "venn_diagram": r"venn",
    "identification_summary": r"identif",
    "other": r"",
}

# Short ids, one per kind. `other` keeps the id the model gave it.
_IDS = {"differential_abundance": "differential", "volcano_plot": "volcano", "pca": "pca", "heatmap": "heatmap",
        "correlation": "correlation", "clustering": "clustering", "pathway_enrichment": "enrichment",
        "interaction_network": "network", "venn_diagram": "venn", "identification_summary": "identification"}
# Plots whose name in a figure caption means one thing only. A small model overlooks
# some, so a caption that names one adds it even when the model did not.
_IN_CAPTIONS = ("volcano_plot", "venn_diagram", "pca", "heatmap")

# A heading that opens a part of the paper about data analysis: the whole part is kept.
_ANALYSIS_HEADING = re.compile(
    r"data analysis|statistic|bioinformatic|data processing|quantif|proteomic|mass spectrometry data|"
    r"differential|enrichment", re.I)
# A paragraph elsewhere is kept when it uses these words; more of them ranks it higher.
_KEYWORDS = re.compile(
    r"normali[sz]|log ?2|log-transform|imput|missing value|t-?test|anova|limma|perseus|maxquant|"
    r"proteome discoverer|fragpipe|spectronaut|dia-nn|msstats|fold[- ]?change|p[- ]?value|\bfdr\b|"
    r"q[- ]?value|benjamini|volcano|\bpca\b|principal component|heat ?map|cluster|correlat|"
    r"enrich|gene ontology|kegg|reactome|venn|significan|differential|replicate|contaminant", re.I)
_CAPTION = re.compile(r"^\s*(fig(ure)?\.?|table)\s*\w+", re.I)
_END = re.compile(r"^(references|bibliography|literature cited)\b", re.I)

PROMPT = """\
You read excerpts of a proteomics paper and report how the authors processed and \
analysed their mass spectrometry data AFTER the database search.

Report only what the excerpts say. Use null (or an empty list) when the paper does not \
say. Never guess a number.

- processing: how the search output became the table the statistics ran on \
(software, the quantity used, normalisation, log transform, imputation, filters).
- conditions: the sample groups that were compared (treatment, control, ...).
- comparisons: which condition was compared against which.
- analyses: one entry per distinct analysis of the PROTEOMICS data, in the order the \
paper ran them: the statistical test, then each kind of plot or follow-up analysis \
(volcano plot, PCA, heatmap, enrichment, ...). One entry per kind, not one per figure \
panel. Leave out the database search itself, sample preparation, LC-MS settings, and \
experiments that are not mass spectrometry (western blots, cell assays).
  - evidence: up to 25 words copied from the excerpts that show this analysis was done.
  - needs: what it reads. ["processing"] for an analysis of the protein table; the id \
of an earlier entry when it reads that entry's result (a volcano plot needs the \
differential test).
  - alpha and fold_change_min: the thresholds as plain numbers, as the paper states \
them (a fold change, not its log).
"""

_TEXT = {"type": ["string", "null"]}
_NUMBER = {"type": ["number", "null"]}
SCHEMA = {
    "type": "object",
    "required": ["processing", "conditions", "comparisons", "analyses"],
    "properties": {
        "processing": {"type": "object",
                       "required": ["software", "quantity", "normalization", "log_transform", "imputation", "filters"],
                       "properties": {"software": _TEXT, "quantity": _TEXT, "normalization": _TEXT,
                                      "log_transform": _TEXT, "imputation": _TEXT,
                                      "filters": {"type": "array", "maxItems": 6, "items": {"type": "string"}}}},
        "conditions": {"type": "array", "maxItems": 12, "items": {
            "type": "object", "required": ["id", "description"],
            "properties": {"id": {"type": "string"}, "description": {"type": "string"}}}},
        "comparisons": {"type": "array", "maxItems": 12, "items": {
            "type": "object", "required": ["id", "numerator", "denominator"],
            "properties": {"id": {"type": "string"}, "numerator": {"type": "string"},
                           "denominator": {"type": "string"}}}},
        "analyses": {"type": "array", "maxItems": MAX_ANALYSES, "items": {
            "type": "object",
            "required": ["evidence", "type", "id", "needs", "comparison", "test", "multiple_testing",
                         "alpha", "fold_change_min", "reported_in"],
            "properties": {"evidence": {"type": "string"},
                           "type": {"type": "string", "enum": list(TYPES)},
                           "id": {"type": "string"},
                           "needs": {"type": "array", "maxItems": 3, "items": {"type": "string"}},
                           "comparison": _TEXT, "test": _TEXT, "multiple_testing": _TEXT,
                           "alpha": _NUMBER, "fold_change_min": _NUMBER, "reported_in": _TEXT}}},
    },
}


class AnalysesError(RuntimeError):
    """The paper could not be read for its analyses; the message is for the page."""


def excerpt(markdown: str) -> str:
    """The parts of the paper that talk about data analysis, in the paper's order.

    Whole sections under a data-analysis heading first, then figure captions and
    paragraphs that use analysis words, until the budget is spent.
    """
    blocks, heading, in_analysis = [], "", False     # (position, rank, heading, text)
    for position, block in enumerate(re.split(r"\n\s*\n", markdown or "")):
        block = block.strip()
        if not block:
            continue
        if block.startswith("#"):
            heading = block.lstrip("# ").strip()
            if _END.match(heading):
                break
            in_analysis = bool(_ANALYSIS_HEADING.search(heading))
            continue
        hits = len(set(m.group(0).lower() for m in _KEYWORDS.finditer(block)))
        if in_analysis:
            blocks.append((position, 1000 + hits, heading, block))
        elif hits and _CAPTION.match(block):
            blocks.append((position, 100 + hits, heading, block[:MAX_PARAGRAPH_CHARS]))
        elif hits >= 2:
            blocks.append((position, hits, heading, block[:MAX_PARAGRAPH_CHARS]))

    kept, used = [], 0
    for item in sorted(blocks, key=lambda b: -b[1]):
        if used + len(item[3]) > MAX_EXCERPT_CHARS:
            continue
        kept.append(item)
        used += len(item[3])
    out, last = [], None
    for _, _, heading, text in sorted(kept):
        if heading != last:
            out.append(f"## {heading or 'Start of the paper'}")
            last = heading
        out.append(text)
    return "\n\n".join(out)


def _body(markdown: str) -> str:
    """The paper without its reference list, whose titles name analyses this paper never ran."""
    kept = []
    for block in re.split(r"\n\s*\n", markdown or ""):
        if block.strip().startswith("#") and _END.match(block.strip().lstrip("# ").strip()):
            break
        kept.append(block)
    return "\n\n".join(kept)


def captions(markdown: str) -> list[str]:
    """The figure and table captions of the paper, before its reference list."""
    found = []
    for block in re.split(r"\n\s*\n", markdown or ""):
        block = block.strip()
        if block.startswith("#") and _END.match(block.lstrip("# ").strip()):
            break
        if _CAPTION.match(block):
            found.append(" ".join(block.split()))
    return found


def ask_model(messages: list[dict]) -> str:
    """The model's reply text, held to SCHEMA by the server."""
    headers = {"Authorization": f"Bearer {config.dag_api_key()}"} if config.dag_api_key() else {}
    r = requests.post(f"{config.dag_url()}/chat/completions", headers=headers, timeout=600, json={
        "model": config.dag_model(), "messages": messages,
        "temperature": TEMPERATURE, "max_tokens": MAX_REPLY_TOKENS,
        "response_format": {"type": "json_schema",
                            "json_schema": {"name": "paper_analyses", "strict": True, "schema": SCHEMA}},
    })
    if not r.ok:
        raise AnalysesError(f"The model answered {r.status_code}: {r.text[:300]}")
    return r.json()["choices"][0]["message"].get("content") or ""


def _text(value) -> str | None:
    value = " ".join(str(value).split()) if isinstance(value, (str, int, float)) and not isinstance(value, bool) else ""
    return None if value.lower() in ("", "null", "none", "n/a", "not stated", "not specified", "unknown") else value


def _slug(value, fallback: str) -> str:
    return re.sub(r"[^a-z0-9]+", "_", str(value or "").lower()).strip("_") or fallback


def _number(value) -> float | int | None:
    if isinstance(value, bool) or not isinstance(value, (int, float)) or value <= 0:
        return None
    return int(value) if float(value).is_integer() else value


def clean(reply: dict, paper_text: str) -> dict:
    """The model's answer with everything code can check, checked.

    Returns {"processing", "conditions", "comparisons", "analyses", "dropped"}; `dropped`
    says which analyses were left out and why.
    """
    text = _body(paper_text).lower()
    raw = reply.get("processing") if isinstance(reply.get("processing"), dict) else {}
    processing = {k: _text(raw.get(k)) for k in ("software", "quantity", "normalization", "log_transform", "imputation")}
    filters = [f for f in (_text(x) for x in raw.get("filters") or []) if f]
    processing["filters"] = filters or None
    if not any(processing.values()):
        processing = None

    conditions = {}
    for c in reply.get("conditions") or []:
        if isinstance(c, dict) and _text(c.get("description")):
            conditions.setdefault(_slug(c.get("id"), f"condition_{len(conditions) + 1}"), _text(c["description"]))
    comparisons = []
    for c in reply.get("comparisons") or []:
        if not isinstance(c, dict):
            continue
        num, den = _slug(c.get("numerator"), ""), _slug(c.get("denominator"), "")
        if num and den and num != den and not any(x["numerator"] == num and x["denominator"] == den for x in comparisons):
            comparisons.append({"id": f"{num}_vs_{den}", "numerator": num, "denominator": den})

    known = {c["id"] for c in comparisons}
    analyses, dropped, renamed = [], [], {}
    for a in reply.get("analyses") or []:
        if not isinstance(a, dict) or a.get("type") not in TYPES:
            continue
        kind = a["type"]
        if TYPES[kind] and not re.search(TYPES[kind], text):
            dropped.append(f"{kind}: the paper never uses the words for it")
            continue
        ident = _IDS.get(kind) or _slug(a.get("id"), "other")
        if kind != "other" and any(x["type"] == kind for x in analyses):
            continue                                  # one entry per kind
        while any(x["id"] == ident for x in analyses) or ident == "processing":
            ident += "_2"
        renamed[_slug(a.get("id"), "")] = ident
        entry = {"id": ident, "type": kind, "needs": [_slug(n, "") for n in a.get("needs") or [] if isinstance(n, str)]}
        if _slug(a.get("comparison"), "") in known:
            entry["comparison"] = _slug(a["comparison"], "")
        for key in ("test", "multiple_testing"):
            if _text(a.get(key)):
                entry[key] = _text(a[key])
        for key in ("alpha", "fold_change_min"):
            if _number(a.get(key)) is not None:
                entry[key] = _number(a[key])
        for key in ("reported_in", "evidence"):
            if _text(a.get(key)):
                entry[key] = _text(a[key])[:240]
        analyses.append(entry)

    for kind in _IN_CAPTIONS:
        caption = next((c for c in captions(paper_text) if re.search(TYPES[kind], c, re.I)), None)
        if caption and not any(a["type"] == kind for a in analyses) and len(analyses) < MAX_ANALYSES:
            found = re.search(TYPES[kind], caption, re.I)
            analyses.append({"id": _IDS[kind], "type": kind, "needs": [],
                             "reported_in": " ".join(caption.split()[:2]).rstrip(".:,"),
                             "evidence": caption[max(0, found.start() - 90):found.end() + 110].strip(),
                             "note": "added because a figure caption names it; the model did not list it"})

    # A volcano plot is drawn from a test's results. If the paper shows one, a test was run.
    if any(a["type"] == "volcano_plot" for a in analyses) and not any(a["type"] == "differential_abundance" for a in analyses):
        analyses.append({"id": "differential", "type": "differential_abundance", "needs": [],
                         "note": "not described on its own; implied by the volcano plot"})
    analyses.sort(key=lambda a: a["type"] != "differential_abundance")    # the test first; the rest keep their order
    test = next((a["id"] for a in analyses if a["type"] == "differential_abundance"), None)
    ids = [a["id"] for a in analyses]
    for position, a in enumerate(analyses):
        earlier = set(ids[:position])
        needs = [renamed.get(n, n) for n in a["needs"]]
        a["needs"] = [n for n in dict.fromkeys(needs) if n in earlier] or ["processing"]
        if a["type"] in ("volcano_plot", "venn_diagram") and test:
            a["needs"] = [test]
    return {"processing": processing, "conditions": conditions or None, "comparisons": comparisons or None,
            "analyses": analyses or None, "dropped": dropped}


def read(markdown: str, ask: Callable[[list[dict]], str] = ask_model) -> dict:
    """What the paper did after the search, as `clean` returns it. AnalysesError if it cannot be read."""
    picked = excerpt(markdown)
    if not picked:
        raise AnalysesError("No part of the paper talks about data analysis.")
    try:
        answer = ask([{"role": "system", "content": PROMPT},
                      {"role": "user", "content": "Excerpts of the paper:\n\n" + picked}])
    except requests.RequestException as e:
        raise AnalysesError(f"The model that reads the paper is not answering: {e}") from None
    try:
        reply = json.loads(answer)
    except ValueError:
        raise AnalysesError("The model's answer was cut off or was not JSON.") from None
    if not isinstance(reply, dict):
        raise AnalysesError("The model's answer was not a JSON object.")
    return clean(reply, markdown)


def main() -> None:
    import argparse
    import sys
    import time
    from pathlib import Path

    import yaml

    sys.stdout.reconfigure(encoding="utf-8")
    ap = argparse.ArgumentParser(description="Read a paper's analyses from its markdown.")
    ap.add_argument("markdown", type=Path)
    ap.add_argument("--excerpt", action="store_true", help="print what the model would be shown, and stop")
    args = ap.parse_args()
    text = args.markdown.read_text(encoding="utf-8")
    if args.excerpt:
        print(excerpt(text))
        return
    started = time.time()
    print(yaml.safe_dump(read(text), sort_keys=False, allow_unicode=True, width=110))
    print(f"{len(excerpt(text))} characters shown to {config.dag_model()}, {time.time() - started:.0f}s")


if __name__ == "__main__":
    main()
