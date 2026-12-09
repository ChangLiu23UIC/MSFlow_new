"""Core: (PDF [+ SDRF] [+ DOI]) -> MSFlow experiment spec (v0.2 YAML), AGENT-LED.

The model reads the paper and determines the open-ended fields — organism, instrument,
software, methods, experiment type, analyses, claims. There are NO keyword/regex tables
enumerating organisms or instruments (the agent names whatever the paper says).

Deterministic still: the structural facts that aren't open vocabularies — the Crossref
title, the PXD accession (+ PRIDE species match), and the SDRF / group-list design. With
no model loaded the spec is a valid skeleton (those structural fields) with the paper-
derived fields left blank — this harness is agent-only by design.
"""

from __future__ import annotations

import json
import re
import urllib.parse
import urllib.request

import yaml

import llm
from msflow_spec.manifest import read_manifest
from msflow_spec.sdrf import comparisons_from_groups, parse_sdrf_text
from msflow_spec.vocab import QUANT, normalize_quant, quant_from_text

SPEC_VERSION = "0.2"
PROFILE = "proteomics-general@1"   # one profile; assay variation lives in the vocabulary
_DOI_RE = re.compile(r"\b10\.\d{4,9}/[-._;()/:A-Za-z0-9]+\b")
_PXD_RE = re.compile(r"\b(PXD\d{6,}|MSV\d{9})\b")

# Canonical analysis types → (default plots, skill_backed). This is a BOUNDED vocabulary
# because each type maps to an MSFlow skill — the agent CHOOSES from it (not enumeration).
# skill_backed=False means the analysis is recorded but no skill runs it yet.
_ANALYSIS_VOCAB = {
    "deg": (["deg_volcano_plot"], True),
    "pathway_enrichment": (["pathway_dot_plot"], True),
    "correlation": (["correlation_heatmap"], True),
    "pca": (["pca"], False),
    "umap": (["umap_visualization"], True),
    "clustering": (["deg_heatmap"], True),
    "id_summary": (["barplot_protein_identification"], True),
    "venn": (["venn_diagram"], True),
    "abundance_comparison": (["boxplot"], False),
    "ppi_network": (["interaction_network"], False),
}
_ANALYSIS_TYPES = list(_ANALYSIS_VOCAB)   # the list the agent is told to choose from

# What each name means, for the model. Written against the confusions seen on real
# papers: 'differential abundance' is deg, not abundance_comparison; a MetaCore pathway
# map is pathway_enrichment; a heatmap on its own is clustering.
ANALYSIS_DEFINITIONS = {
    "deg": "proteome-wide statistical test of protein abundance or ratio between conditions, "
           "giving significantly up/down-regulated proteins (fold change + p-value, t-test, "
           "significance B, limma; often shown as a volcano plot or a table of regulated proteins)",
    "pathway_enrichment": "over-representation or enrichment of GO terms, KEGG/Reactome pathways, "
                          "pathway maps or gene sets among the changed proteins",
    "correlation": "correlation between samples, replicates or proteins (Pearson/Spearman, "
                   "correlation matrix or scatter)",
    "pca": "principal component analysis of samples",
    "umap": "UMAP or t-SNE embedding of samples",
    "clustering": "hierarchical or k-means clustering of proteins or samples, typically shown "
                  "as a clustered heatmap",
    "id_summary": "counts of identified or quantified proteins/peptides per sample or run, "
                  "reported as a plot or table of numbers",
    "venn": "Venn or UpSet diagram of the overlap between protein lists (e.g. two experiments, "
            "two conditions)",
    "abundance_comparison": "plots of the measured abundance of a few individual proteins across "
                            "groups (box/bar plots per protein) — NOT the proteome-wide test, "
                            "which is deg",
    "ppi_network": "protein–protein interaction or regulatory network built from the changed "
                   "proteins (STRING, MetaCore, Cytoscape, IPA)",
}

# Discovery's default analyses when the agent can't be reached (no-model floor).
_LAB_STANDARD = [
    {"analysis": "deg", "plots": ["deg_volcano_plot", "deg_heatmap", "venn_diagram"], "supported": True},
    {"analysis": "pathway_enrichment", "plots": ["pathway_dot_plot"], "supported": True},
]

# experiment type → the analysis it really does (prepended to the agent's analyses).
_TYPE_ANALYSIS = {
    "ap_ms": {"analysis": "interactor_enrichment", "plots": ["enrichment_volcano"], "supported": True,
              "note": "bait vs control enrichment (SAINT / fold-change vs IgG/beads)"},
    "targeted": {"analysis": "targeted_quantification", "plots": ["targeted_boxplot"], "supported": False,
                 "note": "PRM/SRM targeted quant of selected peptides (no skill yet)"},
    "benchmark": {"analysis": "benchmark_metrics", "plots": ["roc", "cv_distribution"], "supported": False,
                  "note": "spike-in recovery: ratio accuracy, FP rate, CV, missing values (no skill yet)"},
}


def _vocab_step(atype):
    """An analysis_plan step for a canonical type the agent named."""
    plots, supported = _ANALYSIS_VOCAB[atype]
    return {"analysis": atype, "plots": list(plots), "supported": supported}


def read_paper(path: str):
    """The paper as typed blocks (reproduce path only — the import is heavy)."""
    from msflow_spec.pdf import parse_pdf

    return parse_pdf(path)


def extract_pdf_text(path: str) -> str:
    return read_paper(path).text


# Words a paragraph about the proteomics part of a paper contains. Used only to cut a
# section that is too long for one prompt down to the paragraphs that matter: in a
# pharmacology paper with one SILAC experiment, Methods is 13k characters of which the
# mass-spec subsections are the last 3k.
_PROTEOMICS_RE = re.compile(
    r"mass spectrom|LC-?MS|MS/MS|proteom|peptide|trypsin|digest|SILAC|TMT|iTRAQ|"
    r"label-?free|LFQ|MaxQuant|Perseus|FragPipe|DIA-NN|Spectronaut|Proteome Discoverer|"
    r"PEAKS|MSFragger|Orbitrap|Q[- ]?Exactive|timsTOF|Astral|FDR|\bppm\b|\bDDA\b|\bDIA\b|"
    r"UniProt|database search|fold[- ]change|differential|volcano|heat ?map|Venn|"
    r"enrichment|GO term|KEGG|Reactome|pathway|network|STRING|MetaCore|\bPCA\b|"
    r"principal component|cluster|PXD\d+|ProteomeXchange|PRIDE", re.I)

# A line that names a subsection rather than saying something: short, no sentence end.
_HEADING_LINE_RE = re.compile(r"^(?:\d+(?:\.\d+)*\.?\s+)?[^.]{3,100}$")


def focus_proteomics(text: str, limit: int) -> str:
    """`text`, or — when it is longer than `limit` — its proteomics paragraphs, each
    preceded by the subsection heading it sits under, cut to `limit`."""
    if len(text) <= limit:
        return text
    kept: list[str] = []
    heading: str | None = None
    emitted_heading = False
    for line in text.split("\n"):
        if _HEADING_LINE_RE.match(line.strip()):
            heading, emitted_heading = line, False
            continue
        if _PROTEOMICS_RE.search(line):
            if heading and not emitted_heading:
                kept.append(heading)
                emitted_heading = True
            kept.append(line)
    return "\n".join(kept)[:limit]


def _find_doi(text):
    m = _DOI_RE.search(text or "")
    return m.group(0).rstrip(".") if m else None


def _crossref_title(doi):
    if not doi:
        return None
    try:
        req = urllib.request.Request("https://api.crossref.org/works/" + urllib.parse.quote(doi),
                                     headers={"User-Agent": "yaml-workflow-gen/0.1"})
        with urllib.request.urlopen(req, timeout=15) as r:
            t = (json.load(r)["message"].get("title") or [None])[0]
        return re.sub(r"\s+", " ", t).strip() if t else None
    except Exception:
        return None


def _pride_species(acc):
    try:
        req = urllib.request.Request(f"https://www.ebi.ac.uk/pride/ws/archive/v3/projects/{acc}",
                                     headers={"User-Agent": "yaml-workflow-gen/0.1"})
        with urllib.request.urlopen(req, timeout=10) as r:
            data = json.load(r)
        for o in (data.get("organisms") or []):
            n = o.get("name") if isinstance(o, dict) else o
            if n:
                return n
    except Exception:
        return None
    return None


def _pick_accession(accs, organism):
    """When a paper lists several datasets, pick the one whose PRIDE species matches
    the organism (e.g. human PXD over a mouse companion PXD). Returns (acc, matched).
    PRIDE reports e.g. 'Homo sapiens (human)', so we substring-match the organism."""
    if not accs:
        return None, False
    if len(accs) == 1 or not organism:
        return accs[0], False
    org = organism.strip().lower()
    for acc in accs:
        sp = _pride_species(acc)
        if sp and org in sp.strip().lower():
            return acc, True
    return accs[0], False


def _tidy(title):
    if not title:
        return None
    t = re.sub(r"\s+", " ", title).strip()
    return re.sub(r"^Article\s+", "", t, flags=re.I)[:200] or None


def _stem(f):
    return re.sub(r"\.(raw|wiff|d|mzml|mzML|RAW)$", "", f.strip(), flags=re.I)


def _fmt(files):
    if not files:
        return None
    for f in files:
        m = re.search(r"\.(raw|wiff|d|mzml)$", f, flags=re.I)
        if m:
            return {"mzml": "mzML"}.get(m.group(1).lower(), m.group(1).lower())
    return None


def _norm(v):
    return re.sub(r"[^0-9A-Za-z]+", "_", v).strip("_") or "group"


_CTRL_KW = re.compile(r"(?i)(control|ctrl|\bwt\b|dmso|vehicle|untreated|mock|naive|igg|igm)")
_TRT_KW = re.compile(r"(?i)(treat|treated|\bko\b|mutant|\bmut\b|drug|stim|case|disease|patient)")


def _infer_groups_from_filenames(files):
    """No labels given — guess groups by control/treatment keyword, else by leading token."""
    ctrl, trt, other = [], [], []
    for f in files:
        (ctrl if _CTRL_KW.search(f) else trt if _TRT_KW.search(f) else other).append(_stem(f))
    if ctrl and trt:
        g = {"control": ctrl, "treatment": trt}
        if other:
            g["unassigned"] = other
        return g
    from collections import defaultdict
    by_tok = defaultdict(list)
    for f in files:
        m = re.match(r"[A-Za-z]+", _stem(f))
        by_tok[(m.group(0) if m else "group").lower()].append(_stem(f))
    return {_norm(k): v for k, v in by_tok.items()} if len(by_tok) >= 2 else {"all": [_stem(f) for f in files]}


def parse_groups_input(text):
    """Parse a no-SDRF group spec → {group: [sample stems]}. Accepts either:
      • YAML with a `groups:`/`group_samples:` mapping, or
      • lines like 'control: a.raw, b.raw' / 'treatment: c.raw d.raw', or
      • a bare list of filenames (groups are then inferred)."""
    if not text or not text.strip():
        return {}
    try:
        y = yaml.safe_load(text)
        if isinstance(y, dict):
            gs = y.get("group_samples") or y.get("groups") or (y.get("experimental_design") or {}).get("group_samples")
            if isinstance(gs, dict) and all(isinstance(v, list) for v in gs.values()):
                return {_norm(k): [_stem(str(x)) for x in v] for k, v in gs.items()}
    except Exception:
        pass
    groups, bare = {}, []
    for line in text.splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        if ":" in line:
            g, rest = line.split(":", 1)
            files = [f for f in re.split(r"[,\s]+", rest.strip()) if f]
            if files:
                groups[_norm(g)] = [_stem(f) for f in files]
        else:
            bare += [f for f in re.split(r"[,\s]+", line) if f]
    if not groups and bare:
        groups = _infer_groups_from_filenames(bare)
    return groups


def _pdf_name(path, spec_id):
    """Just the original filename (handles Windows backslashes + the upload id prefix)."""
    if not path:
        return None
    name = path.replace("\\", "/").split("/")[-1]
    return name[len(spec_id) + 1:] if name.startswith(spec_id + "_") else name


def _todo_cmp(groups):
    return [{"id": "TODO", "contrast": list(groups)[:1],
             "goal": "differential_abundance", "paired": "auto"}]


def _str_or_none(v):
    return str(v).strip() if v not in (None, "", "null", "None") else None


def _list_or_none(v):
    if isinstance(v, list) and v:
        return [str(x) for x in v]
    return None


def _paper_parts(paper, prov: list[str]) -> dict[str, str]:
    """The text each prompt reads. Search parameters live in Methods, plots and claims
    in Results (and its captions), the question in the abstract. A paper whose top-level
    headings were not recognised gives every prompt the whole text, as before."""
    if paper is None:
        return dict.fromkeys(("front", "methods", "results", "results_methods", "front_methods"), "")
    text = paper.text
    sections = paper.top_sections()
    found = [k for k in ("results", "methods") if sections.get(k)]
    if not found:
        prov.append("sections: none recognised — every prompt reads the whole paper")
        return dict.fromkeys(("front", "methods", "results", "results_methods", "front_methods"), text)
    prov.append(f"sections: {', '.join(found)} found; prompts read their own section")
    lim = llm.SECTION_CHARS
    front = sections.get("front") or text
    methods = sections.get("methods") or text
    results = sections.get("results") or text
    return {
        "front": front,
        "methods": focus_proteomics(methods, lim),
        "results": focus_proteomics(results, lim),
        "results_methods": focus_proteomics(results + "\n" + methods, lim),
        "front_methods": front[:lim // 3] + "\n" + focus_proteomics(methods, lim - lim // 3),
    }


def build_spec(pdf_path: str | None, sdrf_text: str | None, doi: str | None,
               model: str | None, llm_base: str | None, spec_id: str,
               sdrf_name: str | None = None, groups_text: str | None = None,
               intent: str | None = None, filenames: list[str] | None = None
               ) -> tuple[dict, list[str]]:
    """Return (spec_dict, provenance_notes). The agent (model) determines the paper-derived
    fields; SDRF / group list provide the design; Crossref + PXD provide structural metadata.
    SDRF is OPTIONAL — design can also come from a group/file list, or be left TODO.

    Two modes. `reproduce` reconstructs a published experiment. `de_novo` describes the
    caller's own data: they supply a raw-file manifest and STATE the objective, so that
    slot needs no model at all."""
    prov: list[str] = []
    paper = read_paper(pdf_path) if pdf_path else None
    text = paper.text if paper else ""
    parts = _paper_parts(paper, prov)
    sdrf = parse_sdrf_text(sdrf_text) if sdrf_text else {}
    has_sdrf = bool(sdrf.get("is_sdrf"))
    manual_groups = parse_groups_input(groups_text)

    # de_novo needs BOTH no paper and something of the caller's own. An SDRF alone is
    # still a reproduction (it describes a published deposition), so it stays reproduce.
    manifest = read_manifest(filenames or [])
    prov.extend(manifest["notes"])
    mode = "de_novo" if not (pdf_path or doi) and (intent or manifest["files"]) else "reproduce"
    prov.append(f"mode: {mode}")
    have_agent = bool(model and llm_base and text)
    if text and not have_agent:
        prov.append("agent: NO model — paper-derived fields (organism, methods, analyses, "
                    "claims) left blank; only structural fields (title, accession, design) filled")

    doi = doi or _find_doi(text)
    title = _crossref_title(doi) or _tidy(text[:400] if text else None) or "Untitled experiment"
    prov.append(f"title: {'Crossref' if _crossref_title(doi) else 'PDF/fallback'}")

    # ---- one agent pass: the model reads the paper for every open-ended field ----
    facts = {}
    organism = sdrf.get("organism")
    exp_type = "discovery"
    question = summary = None
    paper_groups: list[str] = []
    claims: list[dict] = []
    agent_analyses: set[str] | None = None
    if have_agent:
        facts = llm.extract_methods(llm_base, model, parts["methods"]) or {}
        if not organism:
            organism = llm.extract_organism(llm_base, model, parts["front_methods"])
            prov.append(f"organism: agent → {organism or 'unknown (VERIFY)'}")
        else:
            prov.append(f"organism: SDRF → {organism}")
        exp_type = llm.classify_experiment(llm_base, model, parts["front_methods"]) or "discovery"
        question = llm.extract_objective(llm_base, model, parts["front"])
        summary = llm.summarize(llm_base, model, parts["front"])
        claims = llm.extract_claims(llm_base, model, parts["results"])
        agent_analyses = set(llm.extract_analyses(llm_base, model, parts["results_methods"],
                                                  _ANALYSIS_TYPES, ANALYSIS_DEFINITIONS))
        if not (has_sdrf or manual_groups):
            paper_groups = llm.extract_groups(llm_base, model, parts["results"])
        prov.append(f"agent '{model}': type={exp_type}, question {'ok' if question else '—'}, "
                    f"{len(claims)} claim(s), analyses {sorted(agent_analyses)}, groups {paper_groups or '—'}")
    elif organism:
        prov.append(f"organism: SDRF → {organism}")

    accs = list(dict.fromkeys(_PXD_RE.findall(text)))
    if not accs and sdrf_text:
        accs = list(dict.fromkeys(_PXD_RE.findall(sdrf_text)))
    accession, matched = _pick_accession(accs, organism)
    if not accession:
        prov.append("accession: none found")
    elif len(accs) > 1:
        tag = f"species-matched to {organism}" if matched else "first; species match inconclusive — VERIFY"
        prov.append(f"accession: candidates {accs} → {accession} ({tag})")
    else:
        prov.append(f"accession: {accession}")

    # ---- methods fields: SDRF (source of truth) > agent. No regex tables. ----
    instrument = sdrf.get("instrument") or _str_or_none(facts.get("instrument"))
    search_engine = _str_or_none(facts.get("search_engine"))
    enzyme = sdrf.get("enzyme") or _str_or_none(facts.get("enzyme"))
    fixed_mods = sdrf.get("fixed_mods") or _list_or_none(facts.get("fixed_mods"))
    variable_mods = sdrf.get("variable_mods") or _list_or_none(facts.get("variable_mods"))
    acq = _str_or_none(facts.get("acquisition"))
    acquisition = acq.upper() if acq and acq.upper() in ("DDA", "DIA", "PRM", "SRM", "MRM") else acq
    detail = {k: _str_or_none(facts.get(k)) for k in
              ("fdr", "precursor_tolerance", "fragment_tolerance",
               "missed_cleavages", "fractionation", "quant_method")}

    # quant strategy: SDRF (carries the plex) > paper regex > agent > default LFQ.
    agent_quant = _str_or_none(facts.get("quant_strategy"))
    quant, quant_flag, quant_src = sdrf.get("quant_strategy"), sdrf.get("quant_flag"), "SDRF"
    if not quant and text:
        quant, quant_flag = quant_from_text(text)
        quant_src = "paper regex"
    if not quant and agent_quant:
        quant, quant_flag = normalize_quant(
            next((q for q in ("TMT", "iTRAQ", "SILAC", "LFQ")
                  if q.lower() in agent_quant.lower()), None), None)
        quant_src = "agent"
    if not quant:
        quant, quant_flag, quant_src = "LFQ", None, "default"
    assert quant in QUANT, f"quant_strategy '{quant}' is not in the closed vocabulary"
    prov.append(f"quant_strategy: {quant_src} → {quant}"
                + (" [REVIEW: plex underspecified]" if quant_flag else ""))
    prov.append(f"methods (agent): instrument={instrument}, engine={search_engine}, "
                f"acquisition={acquisition}, enzyme={enzyme}")

    # ---- profile: one general profile; assay variation is in the vocabulary ----
    profile = PROFILE
    if exp_type == "other":
        prov.append("experiment_type: OTHER — proteomics is a minor tool here, NOT a "
                    "discovery proteome; analyses/profile may not apply (review)")
    prov.append(f"experiment_type: {exp_type} (profile: {profile})")

    # de_novo states its objective outright — strictly more reliable than extracting it.
    if intent and intent.strip():
        question = intent.strip()
        prov.append("objective.question: input (user-stated) — no model needed")

    # ---- design + binding: SDRF > group/file list > manifest > paper (UNBOUND) > none ----
    group_samples = None
    manual_files = None
    if has_sdrf and sdrf.get("groups"):
        groups = sdrf["groups"]
        comparisons = comparisons_from_groups(groups) or _todo_cmp(groups)
        group_samples = sdrf.get("group_samples") or None
        design_source, bound = "sdrf", True
        prov.append(f"groups: SDRF → {list(groups)} (files BOUND)")
    elif manual_groups:
        groups = {g: {"samples": s} for g, s in manual_groups.items()}
        comparisons = comparisons_from_groups(manual_groups) or _todo_cmp(manual_groups)
        group_samples = manual_groups
        manual_files = sorted({f for v in manual_groups.values() for f in v})
        design_source, bound = "group_list", True
        prov.append(f"groups: file/group list → {list(manual_groups)} (files BOUND)")
    elif manifest["groups"]:
        groups = {g: {"samples": s} for g, s in manifest["groups"].items()}
        comparisons = (comparisons_from_groups(manifest["groups"])
                       or _todo_cmp(manifest["groups"]))
        group_samples = manifest["groups"]
        manual_files = list(manifest["files"])
        design_source, bound = "manifest", True
        prov.append(f"groups: manifest → {list(manifest['groups'])} (files BOUND)")
    elif paper_groups:
        gnames = [_norm(g) for g in paper_groups]
        groups = {g: {"description": orig, "samples": "unbound"} for g, orig in zip(gnames, paper_groups)}
        comparisons = comparisons_from_groups({g: None for g in gnames}) or _todo_cmp(groups)
        group_samples = {g: "unbound" for g in gnames}
        design_source, bound = "paper", False
        prov.append(f"groups: from PAPER → {gnames} (files UNBOUND — bind your raw files/SDRF downstream)")
    else:
        groups = {"_TODO": {"match": {}}}
        comparisons = [{"id": "TODO", "contrast": [], "goal": "differential_abundance", "paired": "auto"}]
        design_source, bound = "none", False
        prov.append("groups: NONE — provide an SDRF, a group/file list, or a model to read the paper")

    # ---- analyses: AGENT chooses from the canonical (skill-mapped) vocab. No keyword scan. ----
    if agent_analyses is not None:
        steps = [_vocab_step(a) for a in _ANALYSIS_TYPES if a in agent_analyses]
        analysis_source = "agent" if steps else "agent_none"
    else:
        steps = []
        analysis_source = None
    # discovery floor only (non-discovery types get their own primary below; 'other' gets none).
    if not steps and exp_type == "discovery":
        steps = [dict(s) for s in _LAB_STANDARD]
        analysis_source = "lab_standard"
    # Prepend the experiment type's REAL analysis (interactor enrichment / targeted quant /
    # benchmark metrics) and fold a generic 'deg' into it (it would double-count the
    # differential test AND pull in the discovery DE policy, wrong for these types).
    if exp_type in _TYPE_ANALYSIS:
        primary = _TYPE_ANALYSIS[exp_type]["analysis"]
        had_deg = any(s["analysis"] == "deg" for s in steps)
        steps = [dict(_TYPE_ANALYSIS[exp_type])] + [s for s in steps
                                                    if s["analysis"] not in (primary, "deg")]
        if had_deg:
            prov.append(f"analyses: {exp_type} — folded generic 'deg' into '{primary}'; "
                        f"profile '{profile}' supplies the enrichment/quant policy (not discovery limma)")
    prov.append(f"analyses ({analysis_source}): {[s['analysis'] for s in steps]}")

    analysis_plan = {"source": analysis_source, "steps": steps}
    if any(s["analysis"] == "deg" for s in steps):
        isobaric = quant in ("TMT", "iTRAQ")
        de = {"filter_contaminants": True, "missing_value_policy": "auto",
              "transform": "log2",
              "normalization": "irs" if isobaric else "quantile",
              "method": "limma", "cutoffs": {"padj": 0.05, "abs_log2fc": 0.58}}
        if isobaric:
            de["note"] = "isobaric multi-plex: bridge across plexes (IRS) before differential testing"
        analysis_plan["differential_expression"] = de
        if isobaric:
            prov.append("normalization: IRS (cross-plex bridging) — TMT/iTRAQ, not quantile")

    # de_novo describes the caller's own files: the manifest IS the file list, and the
    # bytes live wherever the caller put them (MSFlow's object store), not here.
    if mode == "de_novo" and manifest["files"]:
        raw_data = {"source": "manifest",
                    "format": manifest["raw_format"] or "auto",
                    "files": manifest["files"],
                    "session_id": None}
    else:
        raw_data = {"source": "repository" if accession else "local",
                    "format": sdrf.get("raw_format") or _fmt(manual_files) or "auto",
                    "files": sdrf.get("data_files") or manual_files or "auto"}

    spec = {
        "spec_version": SPEC_VERSION,
        "mode": mode,                  # reproduce | de_novo
        "kind": "ms-experiment",
        "experiment_type": exp_type,   # discovery | ap_ms | targeted | benchmark | other
        "profile": profile,
        "extends": None,
        "meta": {
            "id": spec_id,
            "title": title,
            "authors": None,
            "source": {"type": "paper", "doi": doi, "pdf": _pdf_name(pdf_path, spec_id),
                       "repository": {"provider": "PRIDE" if accession else None, "accession": accession}},
        },
        # Richer paper info when the input is a PDF (summary + methods + what it compared).
        "paper": ({
            "summary": summary or (_tidy(text[:600]) if text else None),
            "search_method": search_engine,
            "experimental_groups": paper_groups or None,
        } if text else None),
        "objective": {
            "purpose": "reproduce",
            "question": question,
            "success_criteria": [
                "A ranked differential-abundance table with FDR-controlled significance.",
                "Every verification claim receives a verdict.",
            ],
        },
        "inputs": {
            "raw_data": raw_data,
            "sdrf": {"path": sdrf_name if sdrf_text else None},
            "fasta": {"source": "auto", "organism": organism},
        },
        "experimental_design": {
            "source": design_source,
            "quant_strategy": quant,
            "acquisition": acquisition,          # DDA | DIA | PRM
            # isobaric => sample is a TMT/iTRAQ reporter channel within a plex, not a file.
            "quant_layout": sdrf.get("quant_layout") or ("label_free" if manual_groups else None),
            "instrument": instrument,
            "groups": groups,
            # which samples belong to each group — LFQ: file stems; TMT: 'PLEX:channel'.
            "group_samples": group_samples,
            "replicates": {"biological": sdrf.get("n_biological") or "auto",
                           "technical": sdrf.get("n_technical") or "auto"},
            "comparisons": comparisons,
        },
        # Whether group → file mapping is resolved. 'unbound' = the design is known but
        # the actual files aren't yet; bind them downstream from your files or SDRF.
        "binding": {
            "status": "bound" if bound else "unbound",
            "files_from": design_source if bound else None,
            "note": (f"Files mapped to groups via {design_source}." if bound else
                     "Groups are defined but NOT bound to files. Downstream: provide your raw "
                     "files or an SDRF and map them to these groups (re-run with a group/file "
                     "list or SDRF) to fill experimental_design.group_samples."),
        },
        "analysis_plan": analysis_plan,
        "verification": {
            "mode": "reproduce_robust",
            "original_method": {
                "search_engine": search_engine,
                "acquisition": acquisition,
                "enzyme": enzyme,
                "fixed_mods": fixed_mods,
                "variable_mods": variable_mods,
                "fdr": detail.get("fdr"),
                "precursor_tolerance": detail.get("precursor_tolerance"),
                "fragment_tolerance": detail.get("fragment_tolerance"),
                "missed_cleavages": detail.get("missed_cleavages"),
                "fractionation": detail.get("fractionation"),
                "quant_method": detail.get("quant_method"),
            },
            "claims": claims,
            "tolerance": {"set_overlap_jaccard_min": 0.7, "count": {"abs_pct": 20}},
            "on_mismatch": "report",
        },
        "outputs": {
            "dir": f"results/{spec_id}",
            "artifacts": ["differential_abundance.csv", "verification_report.csv", "figures/*.png"],
            "manifest": "run_manifest.yaml",
        },
    }
    # de_novo has no prior result to reproduce, so there is nothing to verify against.
    # Leaving the reproduce block in place would invite the model to invent claims.
    if mode == "de_novo":
        spec["verification"] = {"mode": "none", "claims": None,
                                "note": "de_novo: no prior result to reproduce"}
        spec["objective"]["purpose"] = "analyze"
        prov.append("verification: none (de_novo has no paper claims)")

    return spec, prov


class _NoAliasDumper(yaml.SafeDumper):
    """Never emit YAML anchors/aliases.

    groups and group_samples legitimately share list objects, which PyYAML renders as
    `control: *id001`. That is valid YAML but this document is pasted into a model
    prompt and read by a DAG builder — both want the value spelled out, not a
    back-reference.
    """

    def ignore_aliases(self, data):
        return True


def to_yaml(spec: dict) -> str:
    header = ("# MSFlow experiment spec (v0.2) — generated by yaml_workflow_gen.\n"
              "# The agent (local model) read the paper for organism, methods, analyses and\n"
              "# claims — review them. Structural fields (title, accession, design) are exact.\n")
    return header + yaml.dump(spec, Dumper=_NoAliasDumper, sort_keys=False,
                              allow_unicode=True, default_flow_style=False)
