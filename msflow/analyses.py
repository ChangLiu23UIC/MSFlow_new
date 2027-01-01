"""Step 4: read from the paper what the authors did with the data after the search.

The database search settings come from Paper_model (step 3). What follows the search
(normalisation, the statistical test, the plots) is only in the paper's own words, so a
model reads it, in two passes, answering in JSON held to a schema by the server:

1. The parts of the paper that talk about data analysis, picked out by keyword, give
   the processing, the conditions and the statistical test.
2. Each figure legend, one call per figure, gives its panels: what plot each one is and
   whether it shows this study's mass spectrometry data. A paper's figures also hold
   western blots, RNA data and cell assays; those cannot be redrawn from the dataset,
   so only the mass spectrometry panels become analyses. The rest are listed as skipped.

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
MAX_REPLY_TOKENS = 4500     # a paper with many analyses, each with a quote, needs the room
MAX_FIGURES = 12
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
    "violin_plot": r"violin",
    "box_plot": r"box ?plot",
    "scatter_plot": r"scatter",
    "bar_plot": r"",          # legends rarely say "bar"; taken from the figure pass on its word
    "other": r"",
}

# Short ids, one per kind. `other` keeps the id the model gave it.
_IDS = {"differential_abundance": "differential", "volcano_plot": "volcano", "pca": "pca", "heatmap": "heatmap",
        "correlation": "correlation", "clustering": "clustering", "pathway_enrichment": "enrichment",
        "interaction_network": "network", "venn_diagram": "venn", "identification_summary": "identification",
        "violin_plot": "violin", "box_plot": "boxplot", "scatter_plot": "scatter", "bar_plot": "barplot"}

# What a figure panel can be. The ones in _PANEL_TYPE are analyses; the rest are not redrawn.
_PANEL_TYPE = {"volcano_plot": "volcano_plot", "heatmap": "heatmap", "pca": "pca", "venn_diagram": "venn_diagram",
               "violin_plot": "violin_plot", "box_plot": "box_plot", "bar_plot": "bar_plot",
               "scatter_plot": "scatter_plot", "enrichment": "pathway_enrichment",
               "interaction_network": "interaction_network"}
# The words a legend uses for a panel, where they are wider than the paper-level ones in TYPES.
_PANEL_WORDS = {"heatmap": r"heat ?map|cluster"}
PLOTS = list(_PANEL_TYPE) + ["survival_curve", "blot_or_microscopy", "schematic", "other"]
DATA = ["mass_spectrometry", "other_omics", "lab_assay", "none"]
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
_FIGURE = re.compile(r"^(fig(?:ure)?\.?\s*\d+)\b[.:|]?\s*(.*)$", re.I)
_PANEL_LINE = re.compile(r"^\(\s*[A-Za-z](\s*(and|to|,|-|–|—)\s*[A-Za-z])*\s*\)\s+\S")   # "(A) ", "(B and C) ", "(D–F) "
_IMAGE = re.compile(r"^!\[[^\]]*\]\([^)]*\)\s*$")
_END = re.compile(r"^(references|bibliography|literature cited)\b", re.I)

PROMPT = """\
You read excerpts of a proteomics paper and report how the authors processed and \
analysed their mass spectrometry data AFTER the database search.

Report only what the excerpts say. Use null (or an empty list) when the paper does not \
say. Never guess a number.

- processing: how the search output became the table the statistics ran on \
(software, the quantity used, normalisation, log transform, imputation, filters).
- conditions: the sample groups whose PROTEINS were measured by mass spectrometry and \
compared with each other (treatment, control, ...). Groups that were only compared in \
other experiments (growth curves, western blots, cell assays, microscopy) are not \
conditions. Empty when mass spectrometry was used only to identify proteins.
- comparisons: which condition's protein amounts were compared against which. Empty \
when the paper ran no such comparison on its mass spectrometry data.
- analyses: one entry per distinct analysis of the PROTEOMICS data, in the order the \
paper ran them: the statistical test, then each kind of plot or follow-up analysis \
(volcano plot, PCA, heatmap, enrichment, ...). One entry per kind, not one per figure \
panel. Leave out the database search itself, sample preparation, LC-MS settings, and \
experiments that are not mass spectrometry (western blots, cell assays).
  - evidence: up to 25 words copied from the excerpts that show this analysis was done.
    For enrichment quote how genes were selected or ranked, including the cutoff if given.
  - needs: what it reads. ["processing"] for an analysis of the protein table; the id \
of an earlier entry when it reads that entry's result (a volcano plot needs the \
differential test).
  - alpha and fold_change_min: the thresholds as plain numbers, as the paper states \
them (a fold change, not its log).
"""

FIGURE_PROMPT = """\
You are given the legend of one figure from a proteomics paper. The study measured \
proteins by mass spectrometry; its figures also show other experiments.

List every lettered panel (a, b, c, ...). When the legend groups panels ("d-f"), give \
one entry for the group. For a figure without letters, give one entry with panel "".
- shows: what the panel shows, in at most 15 words.
- plot: the kind of plot. Use the name the legend gives (volcano plot, heatmap, violin \
plot, ...). Hierarchical clustering drawn as a coloured matrix is a heatmap. Gene \
Ontology or pathway terms are enrichment. A protein-protein interaction network is \
interaction_network. Western blots, immunoblots, gels and \
micrographs are blot_or_microscopy. Workflows and models are schematic.
- data: where the plotted values come from.
  mass_spectrometry: proteins measured by mass spectrometry in this study (the \
proteome, the secretome, identified or quantified proteins).
  other_omics: RNA, transcriptome, microarray, FPKM, gene expression, patient cohorts.
  lab_assay: western blot, PCR, luciferase, cell viability, and other bench assays.
  none: a schematic.
"""

FIGURE_SCHEMA = {
    "type": "object", "required": ["panels"],
    "properties": {"panels": {"type": "array", "maxItems": 14, "items": {
        "type": "object", "required": ["panel", "shows", "plot", "data"],
        "properties": {"panel": {"type": "string"}, "shows": {"type": "string"},
                       "plot": {"type": "string", "enum": PLOTS},
                       "data": {"type": "string", "enum": DATA}}}}},
}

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
        block = "\n".join(line for line in block.splitlines() if not _IMAGE.match(line.strip())).strip()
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
    """The figure and table captions of the paper, before its reference list.

    By line, not by paragraph: MinerU often puts a caption straight under its image.
    """
    return [" ".join(line.split()) for line in _body(markdown).splitlines() if _CAPTION.match(line)]


def figures(markdown: str) -> list[tuple[str, str]]:
    """(label, legend) of each numbered figure, e.g. ("Fig. 3", "Generation of ... a The volcano plot ...")."""
    found: dict[str, tuple[str, str]] = {}
    lines = [" ".join(line.split()) for line in _body(markdown).splitlines()]
    for at, line in enumerate(lines):
        m = _FIGURE.match(line) if _CAPTION.match(line) else None
        if not m:
            continue
        legend = m.group(2)
        # Some journals (Cell Press) put only the figure's title on the caption line and each
        # panel's text in a paragraph of its own under it: "(A) ...", "(B and C) ...", "(D–F) ...".
        for later in lines[at + 1:]:
            if later and not _PANEL_LINE.match(later):
                break
            if later:
                legend += " " + later
        if len(legend) < 40:                           # a mention in running text, not a legend
            continue
        number = re.search(r"\d+", m.group(1)).group(0)
        if len(legend) > len(found.get(number, ("", ""))[1]):
            found[number] = (f"Fig. {number}", legend)
    return [found[n] for n in sorted(found, key=int)][:MAX_FIGURES]


def read_figures(markdown: str, ask: Callable) -> tuple[list[dict], list[str]]:
    """Every figure's panels as the model classed them, and the figures it could not read.

    One short call per figure: a small model sorts ten panels of one legend far better
    than sixty panels of six.
    """
    read_, failed = [], []
    body = _body(markdown)
    for label, legend in figures(markdown):
        try:
            reply = json.loads(ask([{"role": "system", "content": FIGURE_PROMPT},
                                    {"role": "user", "content": f"{label}. {legend}"}], FIGURE_SCHEMA))
            panels = reply["panels"] if isinstance(reply, dict) else None
        except (AnalysesError, requests.RequestException, ValueError, KeyError):
            panels = None
        if not isinstance(panels, list):
            failed.append(f"{label}: the model's answer could not be used")
            continue
        kept = []
        for p in panels:
            if not isinstance(p, dict) or p.get("plot") not in PLOTS or p.get("data") not in DATA:
                continue
            plot, data = p["plot"], p["data"]
            words = _PANEL_WORDS.get(plot) or TYPES.get(_PANEL_TYPE.get(plot, ""), "")
            if words and not re.search(words, legend, re.I):
                plot = "other"                         # the legend never names that plot
            if plot in ("schematic", "blot_or_microscopy") and data == "mass_spectrometry":
                data = "none" if plot == "schematic" else "lab_assay"
            if plot in _ANY_ASSAY_PLOTS and data == "mass_spectrometry" and not _figure_is_mass_spec(label, legend, body):
                data = "lab_assay"                     # bars of blot or PCR values, not of the proteomics
            kept.append({"panel": re.sub(r"[^a-z0-9,–-]", "", str(p.get("panel") or "").lower())[:8],
                         "shows": (_text(p.get("shows")) or "")[:160], "plot": plot, "data": data})
        read_.append({"figure": label, "panels": kept})
    return read_, failed


# Plots that bench assays use as often as proteomics does. A small model told "this is a
# proteomics paper" calls their panels mass spectrometry, so the paper's text has to agree.
_ANY_ASSAY_PLOTS = ("bar_plot", "box_plot", "violin_plot", "scatter_plot", "interaction_network")


# Words that only a text about mass spectrometry uses ("protein levels" is also how blots are described).
_MASS_SPEC_ONLY = re.compile(
    r"mass spectrom|proteom|peptide|\blfq\b|label[- ]free|\btmt\b|itraq|silac|maxquant|perseus|msstats|"
    r"spectronaut|dia-nn|fragpipe|proteome discoverer|lc[-– ]ms|ms/ms|spectral count|volcano|"
    r"(identified|quantified|detected|regulated|modulated|differentially \w+) proteins?|"
    r"proteins (identified|quantified|detected|modulated)|\babundances?\b|interactors?\b|interactome|secretome", re.I)


def _figure_is_mass_spec(label: str, legend: str, body: str) -> bool:
    """Whether the figure's legend, or a sentence that cites the figure (with the one before and
    after it), writes about the mass spectrometry data."""
    if _MASS_SPEC_ONLY.search(legend):
        return True
    number = re.search(r"\d+", label).group(0)
    cite = re.compile(rf"\bfig(?:ure|s)?\.?\s*{number}(?!\d)", re.I)
    for block in re.split(r"\n\s*\n", body):
        # "Fig. 2a" is not the end of a sentence
        sentences = re.split(r"(?<=[.!?;])\s+|\n+", re.sub(r"(?i)\b(figs?)\.\s+", r"\1.", block))
        for at, sentence in enumerate(sentences):
            if cite.search(sentence) and not _CAPTION.match(sentence) \
                    and _MASS_SPEC_ONLY.search(" ".join(sentences[max(0, at - 1):at + 2])):
                return True
    return False


def add_panels(found: dict, figures_read: list[dict]) -> None:
    """Make the mass spectrometry panels analyses of `found` (as `clean` returned it), in place."""
    analyses_ = found["analyses"] or []
    test = next((a["id"] for a in analyses_ if a["type"] == "differential_abundance"), None)
    for figure in figures_read:
        for p in figure["panels"]:
            kind = _PANEL_TYPE.get(p["plot"])
            if not kind or p["data"] != "mass_spectrometry":
                continue
            where = figure["figure"] + p["panel"]
            entry = next((a for a in analyses_ if a["type"] == kind), None)
            if entry is None:
                if len(analyses_) >= MAX_ANALYSES:
                    continue
                entry = {"id": _IDS[kind], "type": kind, "needs": ["processing"], "figures": [],
                         "evidence": p["shows"], "note": "from the figure legend"}
                analyses_.append(entry)
            entry.setdefault("figures", [])
            if where not in entry["figures"]:
                entry["figures"].append(where)
    if any(a["type"] == "volcano_plot" for a in analyses_) and not test:
        test = "differential"
        analyses_.insert(0, {"id": test, "type": "differential_abundance", "needs": ["processing"],
                             "note": "not described on its own; implied by the volcano plot"})
    _volcano_needs_a_test(analyses_)
    for a in analyses_:
        if a["type"] in ("volcano_plot", "venn_diagram") and test:
            a["needs"] = [test]
    found["analyses"] = analyses_ or None


def ask_model(messages: list[dict], schema: dict | None = None) -> str:
    """The model's reply text, held to `schema` (SCHEMA unless given) by the server."""
    headers = {"Authorization": f"Bearer {config.dag_api_key()}"} if config.dag_api_key() else {}
    r = requests.post(f"{config.dag_url()}/chat/completions", headers=headers, timeout=600, json={
        "model": config.dag_model(), "messages": messages,
        "temperature": TEMPERATURE, "max_tokens": MAX_REPLY_TOKENS,
        "response_format": {"type": "json_schema",
                            "json_schema": {"name": "paper_analyses", "strict": True, "schema": schema or SCHEMA}},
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


# A paper names its tests once, often for its blots and microscopy, and a model puts them on the
# proteomics. A test is kept on the mass spectrometry data unless every paragraph that names it is
# about other experiments.
_TEST_NAMES = [re.compile(w, re.I) for w in (
    r"analysis of variance|anova", r"t[-–‑ ]?tests?\b", r"tukey", r"kruskal", r"wilcoxon|mann[-–‑ ]whitney", r"welch",
    r"dunnett", r"bonferroni", r"benjamini", r"\bholm\b", r"sidak", r"permutation", r"limma", r"msstats",
    r"\brots\b", r"\bsam\b", r"fisher", r"chi-?square", r"friedman")]
_MASS_SPEC = re.compile(
    r"mass spectrom|proteom|peptide|\blfq\b|label[- ]free|\btmt\b|itraq|silac|maxquant|perseus|msstats|limma|"
    r"spectronaut|dia-nn|fragpipe|proteome discoverer|lc[-– ]ms|ms/ms|spectral count|volcano|"
    r"\bproteins\b|protein (abundance|intensit|group|level|quantif|expression|ratio)|\babundances?\b|"
    r"log[ -]?2? ?ratios?|injection replicate", re.I)
_OTHER_ASSAY = re.compile(
    r"graphpad|prism|blot|densitometr|microscop|colocali|fluorescen|immunostain|immunohisto|qpcr|rt-pcr|"
    r"viability|luciferase|imagej|\bfiji\b|flow cytometry|elisa|pearson.s coefficient|time course", re.I)
_RATIO = re.compile(r"fold[- ]?change|\bratios?\b|differential", re.I)


def test_is_elsewhere(named: str, paper_text: str) -> bool:
    """Whether the paper names this test only where it writes about experiments other than mass
    spectrometry: no sentence that names it, nor the one before or after, is about the mass
    spectrometry data, and a paragraph that names it is about another kind of experiment.
    False when it cannot be told: a test is taken off only on evidence."""
    tests = [t for t in _TEST_NAMES if t.search(named or "")]
    if not tests:
        return False
    elsewhere = False
    blocks = re.split(r"\n\s*\n", _body(paper_text))
    for number, block in enumerate(blocks):
        # a paragraph cut by a page break goes on in the next block
        if not re.search(r"[.!?]\s*$", block) and number + 1 < len(blocks):
            block += " " + blocks[number + 1]
        sentences = re.split(r"(?<=[.!?;])\s+|\n+", block)
        for at, sentence in enumerate(sentences):
            if not any(t.search(sentence) for t in tests):
                continue
            if _MASS_SPEC.search(" ".join(sentences[max(0, at - 1):at + 2])):
                return False
            elsewhere = elsewhere or bool(_OTHER_ASSAY.search(block))
    return elsewhere


_SEARCH_FDR = re.compile(r"\bfdrs?\b|false[\s-]+discovery[\s-]+rate", re.I)


def clean(reply: dict, paper_text: str, caption_backstop: bool = True) -> dict:
    """The model's answer with everything code can check, checked.

    `caption_backstop` adds a plot that a figure caption names and the model did not
    list. It is for when the figure legends were not read panel by panel: it cannot
    tell a heatmap of the proteome from a heatmap of something else.

    Returns {"processing", "conditions", "comparisons", "analyses", "dropped"}; `dropped`
    says which analyses were left out and why.
    """
    text = _body(paper_text).lower()
    raw = reply.get("processing") if isinstance(reply.get("processing"), dict) else {}
    processing = {k: _text(raw.get(k)) for k in ("software", "quantity", "normalization", "log_transform", "imputation")}
    # An identification FDR is applied inside the search (spec `search.fdr`); listed here it becomes a filter step.
    filters = [f for f in (_text(x) for x in raw.get("filters") or []) if f and not _SEARCH_FDR.search(f)]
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
        named = " ".join(entry.get(k, "") for k in ("test", "multiple_testing"))
        elsewhere = test_is_elsewhere(named, paper_text)
        if elsewhere:
            dropped.append(f"the test '{named.strip()}': the paper names it for other experiments, "
                           "not for its mass spectrometry data")
            for key in ("test", "multiple_testing", "alpha"):
                entry.pop(key, None)
        if elsewhere and kind == "differential_abundance":
            if not any(_MASS_SPEC.search(b) and _RATIO.search(b) for b in re.split(r"\n\s*\n", _body(paper_text))):
                dropped.append("differential_abundance: the paper compares nothing in its mass spectrometry data")
                del renamed[_slug(a.get("id"), "")]
                continue
            entry["fold_change_only"] = True
            entry["note"] = "fold change only: the paper names no test for its mass spectrometry data"
        analyses.append(entry)

    for kind in _IN_CAPTIONS if caption_backstop else ():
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
    _volcano_needs_a_test(analyses)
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


def _volcano_needs_a_test(analyses: list[dict]) -> None:
    """A volcano plot of the proteins is drawn from a test, even when the paper names none for them."""
    if any(a["type"] == "volcano_plot" for a in analyses):
        for a in analyses:
            if a.pop("fold_change_only", None):
                a["note"] = "the test is not named for the mass spectrometry data; implied by the volcano plot"


def drop_unused_design(found: dict) -> None:
    """Conditions and comparisons are kept only when an analysis uses them.

    The model reads the whole paper's vocabulary: strains compared in a growth assay come
    back as "conditions" of a study whose mass spectrometry only identified proteins. A
    comparison means a differential test was run; conditions mean some analysis was.
    """
    analyses = found.get("analyses") or []
    if found.get("comparisons") and not any(a.get("type") == "differential_abundance" for a in analyses):
        found["comparisons"] = None
        found["dropped"].append("comparisons: the paper reports no differential test on its mass spectrometry data")
    if found.get("conditions") and not analyses:
        found["conditions"] = None
        found["dropped"].append("conditions: the paper reports no analysis of its mass spectrometry data that compares groups")


def read(markdown: str, ask: Callable = ask_model) -> dict:
    """What the paper did after the search: `clean`'s result plus "figures" (every figure's
    panels, see `read_figures`). AnalysesError if the paper cannot be read at all."""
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
    figures_read, failed = read_figures(markdown, ask)
    found = clean(reply, markdown, caption_backstop=not figures_read)
    add_panels(found, figures_read)
    drop_unused_design(found)
    found["figures"] = figures_read
    found["dropped"] = list(dict.fromkeys(found["dropped"] + failed))
    return found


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
    print(yaml.safe_dump(read(text), sort_keys=False, allow_unicode=True, width=150))
    print(f"{len(excerpt(text))} characters shown to {config.dag_model()}, {time.time() - started:.0f}s")


if __name__ == "__main__":
    main()
