"""The paper spec: one YAML holding everything needed to draw the workflow.

Format rules (see templates/paper-spec.PXD043814.yaml for a fully filled example):
no "auto"; a field is a value or null; every null is listed under `missing` with the
reason; where each value came from is under `sources`; a rejected value from another
source is under `conflicts`.

`build` writes the part steps 1-3 know: the paper's identity, the dataset accession,
the sequence database, the search settings and the quantification label. The rest is
left null for step 4.
"""

from __future__ import annotations

import re

import yaml

from .search_params import _mods
from . import enrichment

VERSION = "1.0-draft"

# A DOI on the first page is the paper's own; 10.6019 is PRIDE's prefix for datasets.
_DOI = re.compile(r"\b10\.(?!6019/)\d{4,9}/[-._;()/:A-Za-z0-9]+[A-Za-z0-9]")

_SOURCE = {"protocol": "pride_protocol", "api": "pride", "sdrf": "sdrf",
           "default": "default", "fixed": "default"}

_STEP4 = "reading this from the paper is not built yet"
_NOT_FOUND = "the model that reads the paper did not find it"
_WHY = {  # longest matching prefix wins
    "paper.doi": "no DOI on the first page of the PDF",
    "paper.title": "MinerU found no title",
    "paper.journal": _STEP4,
    "dataset.accession": "no PXD accession in the paper",
    "dataset.files": "no PRIDE file listing available",
    "dataset.file_format": "file format has not been verified",
    "acquisition": _STEP4,
    "design": _STEP4,
    "design.conditions": _NOT_FOUND,
    "design.comparisons": _NOT_FOUND,
    "design.quantification.strategy": "Paper_model did not return it",
    "design.quantification.plex": "Paper_model did not return it",
    "database": _STEP4,
    "database.proteomes": "Paper_model did not return a species",
    "search": "Paper_model did not return it",
    "search.paper_engine": _STEP4,
    "processing": _NOT_FOUND,
    "analyses": _NOT_FOUND,
    "claims": _STEP4,
}


def _mod_list(mods):
    """Paper_model modifications without the noise: no nulls, no 'Anywhere'."""
    out = []
    for m in mods or []:
        item = {"name": m["name"], "unimod": m.get("unimod")}
        if m.get("site"):
            item["site"] = m["site"]
        if m.get("position") and m["position"] != "Anywhere":
            item["position"] = m["position"]
        out.append({k: v for k, v in item.items() if v is not None})
    return out


def _same(a: dict, b: dict) -> bool:
    return (a.get("name") or "").lower() == (b.get("name") or "").lower() and \
        (a.get("site") or a.get("position") or "").lower() == (b.get("site") or b.get("position") or "").lower()


_CARBAMIDOMETHYL = {"name": "Carbamidomethyl", "unimod": "UNIMOD:4", "site": "C", "position": "Anywhere"}
_CARBAMIDOMETHYL_NAMED = re.compile(r"carbamidomethyl|iodoacetamide", re.I)

# Variable modifications the PRIDE protocol text names in ways the model is known to skip.
# Each is: how it is written, the modification (Unimod name), and the residues it may sit on.
# With residues, the site is the ones the text names beside it ("lysine methylation", "Methyl (R)"),
# or all of them when it names none.
_NAMED = [
    (re.compile(r"\box(idation)?\s*\(?\s*(of\s+)?(m|met|methionine)\b|\b(met|methionine)[\s-]+oxidation", re.I),
     {"name": "Oxidation", "unimod": "UNIMOD:35", "site": "M", "position": "Anywhere"}, None),
    (re.compile(r"\bn-?term(inal)?\s+(protein\s+)?acetyl|\bacetyl(ation)?\s*\(?\s*(of\s+)?(the\s+)?(protein\s+)?n-?term", re.I),
     {"name": "Acetyl", "unimod": "UNIMOD:1", "position": "Protein N-term"}, None),
    (re.compile(r"\bacetyl(ation)?\s*\(?\s*(of\s+)?(k|lys|lysine)\b|\blysine acetylation|\bacetyl-?lysine", re.I),
     {"name": "Acetyl", "unimod": "UNIMOD:1", "site": "K", "position": "Anywhere"}, None),
    # Ubiquitin leaves two glycines on a lysine after trypsin. "Ub" counts only as written, not inside a word.
    (re.compile(r"(?-i:\bUb\b)|\bubiquit(in|yl)|\bgly-?gly\b|\bdi-?gly\b|\bk-(ε-|epsilon-)?gg\b", re.I),
     {"name": "GlyGly", "unimod": "UNIMOD:121", "site": "K", "position": "Anywhere"}, None),
    # "phosphopeptide enrichment" names no search setting, so the word must stand alone.
    (re.compile(r"\bphospho(rylation|rylated)?\b", re.I),
     {"name": "Phospho", "unimod": "UNIMOD:21", "position": "Anywhere"}, "STY"),
    (re.compile(r"\bdeamidat(ion|ed)\b", re.I),
     {"name": "Deamidated", "unimod": "UNIMOD:7", "position": "Anywhere"}, "NQ"),
    (re.compile(r"\bcitrullin", re.I),       # the same mass as deamidation, on arginine
     {"name": "Deamidated", "unimod": "UNIMOD:7", "position": "Anywhere"}, "R"),
    # Not inside carbamidomethyl, dimethyl or methylthio, and not the reagent MMTS.
    (re.compile(r"(?<![a-z])(?<!di-)(?<!tri-)(mono-?)?methyl(ation|ated)?\b(?!\s+methanethio)", re.I),
     {"name": "Methyl", "unimod": "UNIMOD:34", "position": "Anywhere"}, "KR"),
    (re.compile(r"\bdi-?methyl(ation|ated)?\b", re.I),
     {"name": "Dimethyl", "unimod": "UNIMOD:36", "position": "Anywhere"}, "KR"),
    (re.compile(r"\btri-?methyl(ation|ated)?\b", re.I),
     {"name": "Trimethyl", "unimod": "UNIMOD:37", "position": "Anywhere"}, "K"),
    # Hydroxylation is Unimod's Oxidation on proline or lysine. Hydroxylamine is a reagent.
    (re.compile(r"\bhydroxyl(ation|ated)?\b|\bhydroxy-?(?=proline|lysine)", re.I),
     {"name": "Oxidation", "unimod": "UNIMOD:35", "position": "Anywhere"}, "PK"),
    (re.compile(r"\bsuccinyl(ation|ated)?\b", re.I),
     {"name": "Succinyl", "unimod": "UNIMOD:64", "position": "Anywhere"}, "K"),
    (re.compile(r"\bmalonyl(ation|ated)?\b", re.I),
     {"name": "Malonyl", "unimod": "UNIMOD:747", "position": "Anywhere"}, "K"),
    (re.compile(r"\blactyl(ation|ated)?\b", re.I),
     {"name": "Lactyl", "unimod": "UNIMOD:2114", "position": "Anywhere"}, "K"),
    (re.compile(r"\bO-?GlcNAc(ylation|ylated)?\b|\bHexNAc\b", re.I),
     {"name": "HexNAc", "unimod": "UNIMOD:43", "position": "Anywhere"}, "ST"),
]
# Dimethyl labelling is a way to quantify, not a modification to look for.
_DIMETHYL_LABEL = re.compile(r"dimethyl\s*-?\s*label|reductive\s+(di)?methyl|isotope\s+dimethyl", re.I)

_UNREVIEWED = re.compile(r"\btrembl\b|\bunreviewed\b", re.I)

_PYRO = re.compile(r"\bpyro-?\s?glu", re.I)
_PYRO_FROM_Q = re.compile(r"gln\s*-?>|glutamine|(?-i:\bQ\b)", re.I)
_PYRO_FROM_E = re.compile(r"glu\s*-?>\s*pyro|(?<!pyro)(?<!pyro-)glutamic acid|(?-i:\bE\b)", re.I)
_PYRO_Q = {"name": "Gln->pyro-Glu", "unimod": "UNIMOD:28", "site": "N-term Q", "position": "Any N-term"}
_PYRO_E = {"name": "Glu->pyro-Glu", "unimod": "UNIMOD:27", "site": "N-term E", "position": "Any N-term"}

_RESIDUE_NAMES = {"lysine": "K", "lys": "K", "arginine": "R", "arg": "R", "serine": "S", "ser": "S",
                  "threonine": "T", "thr": "T", "tyrosine": "Y", "tyr": "Y", "asparagine": "N", "asn": "N",
                  "glutamine": "Q", "gln": "Q", "proline": "P", "pro": "P"}
_ONE = r"(?:(?i:" + "|".join(sorted(_RESIDUE_NAMES, key=len, reverse=True)) + r")(?i:s)?\b(?i:\s+residues?\b)?|[A-Z]{1,4}\b)"
_CHAIN = _ONE + r"(?:\s*(?:,|/|(?i:and|or))?\s*" + _ONE + r")*"
_SITES_AFTER = re.compile(r"\s*-?\s*(?i:of|on|at)?\s*(?i:the\s+)?\(?\s*(" + _CHAIN + r")")
_SITES_BEFORE = re.compile(r"(" + _CHAIN + r")[\s-]+$")


def _sites(text: str, found: re.Match, allowed: str) -> str:
    """The residues the text names right after or right before a modification, or all it may sit on."""
    # Only the 80 characters before are looked at: the text comes from outside, and a long one must not be slow.
    named = ""
    for chain in (_SITES_AFTER.match(text, found.end()), _SITES_BEFORE.search(text[max(0, found.start() - 80):found.start()])):
        for word in re.findall(_ONE, chain.group(1)) if chain else []:
            word = re.sub(r"(?i)\s+residues?$", "", word)
            named += _RESIDUE_NAMES.get(word.lower()) or _RESIDUE_NAMES.get(word.lower().rstrip("s")) or \
                (word if word.isupper() else "")
    return "".join(r for r in allowed if r in named) or allowed


def named_modifications(text: str) -> list[dict]:
    """The modifications a methods text names, each once."""
    mods = []

    def add(mod):
        if not any(_same(m, mod) for m in mods):
            mods.append(mod)

    for pattern, mod, allowed in _NAMED:
        if mod["name"] == "Dimethyl" and _DIMETHYL_LABEL.search(text):
            continue
        for found in pattern.finditer(text):
            add({**mod, "site": _sites(text, found, allowed)} if allowed else mod)
    if _PYRO.search(text):
        from_e = bool(_PYRO_FROM_E.search(text))
        if _PYRO_FROM_Q.search(text) or not from_e:
            add(_PYRO_Q)
        if from_e:
            add(_PYRO_E)
    return mods


def _is_carbamidomethyl(mod: dict) -> bool:
    return (mod.get("name") or "").lower().startswith("carbamidomethyl")


def correct_modifications(param: dict) -> tuple[dict, list[dict]]:
    """The modifications field with the model's known mistakes put right, and what was changed.

    The model reads the dataset's protocol text from PRIDE. A list there such as
    "Modifications = C carbamidomethylation, Ox(M)" does not say which are fixed, and the
    model tends to call the first one variable and drop the rest. So:
    - carbamidomethylation is always fixed, wherever it is seen (any source, or the quoted text);
    - a modification the SDRF calls fixed is fixed;
    - one PRIDE lists as identified, or the quoted text names, is variable unless it is fixed.
    """
    value = param.get("effective_value")
    if not isinstance(value, dict):
        return param, []
    fixed, variable = list(value.get("fixed") or []), list(value.get("variable") or [])
    source = dict(param.get("source") or {})
    listed = list((param.get("api_identified_ptms") or {}).get("mapped") or [])
    evidence = param.get("evidence") or ""
    changes = []

    def make_fixed(mod: dict, where: str) -> None:
        nonlocal variable
        moved = [m for m in variable if _same(m, mod)]
        if moved:
            variable = [m for m in variable if not _same(m, mod)]
            changes.append({"field": "search.variable_modifications", "used": "not variable",
                            "other": _mods(moved), "other_source": "pride_protocol"})
        if not any(_same(m, mod) for m in fixed):
            fixed.append(mod)
            source["fixed"] = where

    for mod in [m for m in variable if _is_carbamidomethyl(m)]:
        make_fixed(mod, "rule")
    if any(_is_carbamidomethyl(m) for m in listed) or _CARBAMIDOMETHYL_NAMED.search(evidence):
        if not any(_is_carbamidomethyl(m) for m in fixed):
            make_fixed(_CARBAMIDOMETHYL, "rule")
    for mod in (param.get("sdrf_value") or {}).get("fixed") or []:
        make_fixed(mod, "sdrf")

    named = named_modifications(evidence)
    for mod, where in [(m, "api") for m in listed] + [(m, "protocol") for m in named]:
        if not _is_carbamidomethyl(mod) and not any(_same(m, mod) for m in fixed + variable):
            variable.append(mod)
            source["variable"] = where

    if fixed == (value.get("fixed") or []) and variable == (value.get("variable") or []):
        return param, []
    return {**param, "effective_value": {**value, "fixed": fixed, "variable": variable}, "source": source}, changes


def _number(x):
    """7.0 -> 7, so the YAML reads the way the paper does."""
    return int(x) if isinstance(x, float) and x.is_integer() else x


# spec path, Paper_model field, subfield, how to store it, how to print it in a conflict
_LEAVES = [
    ("design.quantification.strategy", "label", "type", str, str),
    ("design.quantification.plex", "label", "plex", _number, str),
    ("search.mode", "acquisition_method", "value", str, str),
    ("search.enzyme", "enzyme", "name", str, str),
    ("search.missed_cleavages", "enzyme", "missed_cleavages", _number, str),
    ("search.precursor_tolerance.value", "precursor_tolerance", "value", _number, str),
    ("search.precursor_tolerance.unit", "precursor_tolerance", "unit", str, str),
    ("search.fragment_tolerance.value", "fragment_tolerance", "value", _number, str),
    ("search.fragment_tolerance.unit", "fragment_tolerance", "unit", str, str),
    ("search.fixed_modifications", "modifications", "fixed", _mod_list, _mods),
    ("search.variable_modifications", "modifications", "variable", _mod_list, _mods),
    ("search.max_variable_modifications", "modifications", "max_variable_mods", _number, str),
    ("search.peptide_length.min", "peptide_length", "min", _number, str),
    ("search.peptide_length.max", "peptide_length", "max", _number, str),
    ("search.mz_range.min", "mz_range", "min", _number, str),
    ("search.mz_range.max", "mz_range", "max", _number, str),
    ("search.fdr.psm", "fdr", "psm", _number, str),
    ("search.fdr.peptide", "fdr", "peptide", _number, str),
    ("search.fdr.protein", "fdr", "protein", _number, str),
]


def _skeleton() -> dict:
    return {
        "spec_version": VERSION,
        "paper": {"title": None, "doi": None, "journal": None, "pdf": None},
        "dataset": {"repository": "PRIDE", "accession": None, "files": None, "file_format": None},
        "acquisition": None,
        "design": {
            "quantification": {"strategy": None, "plex": None, "channels": None},
            "conditions": None, "experiments": None, "replicates": None, "comparisons": None,
        },
        "database": {"proteomes": None, "paper_name": None, "contaminants": None, "decoys": None},
        "search": {
            "paper_engine": None, "mode": None, "enzyme": None, "missed_cleavages": None,
            "precursor_tolerance": {"value": None, "unit": None},
            "fragment_tolerance": {"value": None, "unit": None},
            "fixed_modifications": None, "variable_modifications": None,
            "max_variable_modifications": None,
            "peptide_length": {"min": None, "max": None},
            "mz_range": {"min": None, "max": None},
            "fdr": {"psm": None, "peptide": None, "protein": None},
        },
        "processing": None,
        "analyses": None,
        "claims": None,
    }


def _put(spec: dict, path: str, value) -> None:
    *parents, leaf = path.split(".")
    for key in parents:
        spec = spec[key]
    spec[leaf] = value


def _nulls(node, path=""):
    """Paths of every null. A dict whose leaves are ALL null is reported once, as itself."""
    if node is None:
        return [path]
    if not isinstance(node, dict):
        return []
    if path and all(leaf is None for leaf in _leaves(node)):
        return [path]
    return [p for key, child in node.items() for p in _nulls(child, f"{path}.{key}" if path else key)]


def _leaves(node):
    for child in node.values():
        if isinstance(child, dict):
            yield from _leaves(child)
        else:
            yield child


def count_missing(spec: dict) -> int:
    """How many fields of a spec are null, counted the way `build` lists them."""
    body = {k: v for k, v in spec.items() if k not in ("missing", "conflicts", "sources")}
    return len(_nulls(body))


def _why(path: str) -> str:
    parts = path.split(".")
    for n in range(len(parts), 0, -1):
        reason = _WHY.get(".".join(parts[:n]))
        if reason:
            return reason
    return "not filled in"


def build(title: str | None, filename: str, front_text: str,
          accession: str | None, record: dict | None, reading: dict | None = None,
          description: str = "") -> dict:
    """The spec as far as steps 1-4 can fill it.

    `description` is the paper's full text: the database is the reviewed proteins only
    unless it (or the protocol sentence Paper_model quotes) names TrEMBL or unreviewed entries.

    `front_text` is the start of the paper (for its DOI); `record` is the Paper_model
    record for `accession`, or None when that step did not succeed; `reading` is what
    `analyses.read` found in the paper, or None when that step did not run or failed.
    """
    spec = _skeleton()
    sources: dict[str, str] = {}
    conflicts: list[dict] = []

    doi = _DOI.search(front_text or "")
    spec["paper"].update(title=title, doi=doi.group(0) if doi else None, pdf=filename)
    for key in ("title", "doi", "pdf"):
        if spec["paper"][key] is not None:
            sources[f"paper.{key}"] = "paper"
    if accession:
        spec["dataset"]["accession"] = accession
        sources["dataset.accession"] = "paper"

    params = dict((record or {}).get("parameters") or {})
    if isinstance(params.get("modifications"), dict):
        params["modifications"], changed = correct_modifications(params["modifications"])
        conflicts.extend(changed)
    for path, field, key, store, show in _LEAVES:
        if show is str:
            show = lambda v: str(_number(v))  # noqa: E731  ("7", not "7.0")
        param = params.get(field) or {}
        value = (param.get("effective_value") or {}).get(key)
        if value is None:
            continue
        _put(spec, path, store(value))
        source = (param.get("source") or {}).get(key)
        if source:
            sources[path] = _SOURCE.get(source, source)
        for other in param.get("disagree_with") or []:
            alt = (param.get(f"{other}_value") or {}).get(key)
            if alt is not None and show(alt) != show(value):
                conflicts.append({"field": path, "used": show(value), "other": show(alt),
                                  "other_source": _SOURCE.get(other, other)})

    species = params.get("species") or {}
    # Reviewed (Swiss-Prot) entries only, unless the paper or the dataset's protocol names the unreviewed ones.
    unreviewed = _UNREVIEWED.search(f"{description}\n{species.get('evidence') or ''}")
    proteomes = [
        {"organism": f.get("species"), "taxid": f.get("taxid"), "source": "UniProt",
         "proteome": f.get("proteome"), "reviewed_only": not unreviewed}
        for f in species.get("fasta") or []
    ]
    names = (species.get("effective_value") or {}).get("names") or []
    if not proteomes and names:
        proteomes = [{"organism": n, "reviewed_only": not unreviewed} for n in names]
    if proteomes:
        spec["database"]["proteomes"] = proteomes
        sources["database.reviewed_only"] = "paper" if unreviewed else "default"
        source = (species.get("source") or {}).get("names")
        if source:
            sources["database.proteomes"] = _SOURCE.get(source, source)
        for other in species.get("disagree_with") or []:
            alt = (species.get(f"{other}_value") or {}).get("names") or []
            if alt and alt != names:
                conflicts.append({"field": "database.proteomes", "used": ", ".join(names),
                                  "other": ", ".join(alt), "other_source": _SOURCE.get(other, other)})

    for path, key in (("design.conditions", "conditions"), ("design.comparisons", "comparisons"),
                      ("processing", "processing"), ("analyses", "analyses")):
        if (reading or {}).get(key):
            _put(spec, path, reading[key])
            sources[path] = "paper_llm"

    body = " ".join(description.casefold().split())
    if spec.get("analyses"):
        spec["analyses"] = [dict(a) for a in spec["analyses"]]
    for a in spec.get("analyses") or []:
        quote = str(a.get("evidence") or "")
        if a.get("type") == "pathway_enrichment" and quote and " ".join(quote.casefold().split()) in body:
            a.update(enrichment.infer(quote))
    spec["missing"] = [{"field": p, "why": _why(p)} for p in _nulls(spec)]
    spec["conflicts"] = conflicts
    spec["sources"] = sources
    return spec


_HEADER = """\
# MSFlow paper spec. Written automatically by steps 1-4 (read the PDF, find the
# dataset, get the search settings, work out the analyses). A field is a value or
# null; every null is listed under `missing`; where each value came from is under
# `sources`. Values from `paper_llm` were read from the paper by a small model:
# check them, and correct them here before rebuilding the workflow.
"""


def to_yaml(spec: dict) -> str:
    return _HEADER + yaml.safe_dump(spec, sort_keys=False, allow_unicode=True, width=100)
