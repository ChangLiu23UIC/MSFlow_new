"""Step 5: turn a paper spec into a workflow graph of skills.

The model never writes the graph as text. It calls four tools and code checks each
call, answering a bad one with a message the model can act on:

    set_workflow_metadata   name the workflow
    add_node                one skill step (skill must exist, parameters must be valid)
    add_edge                connect two steps (files must be able to flow, no cycles)
    finish_workflow         check the whole graph

The model is reached through an OpenAI-style chat endpoint (llama.cpp serving Gemma by
default), so another model is a change of URL and name.

    python -m msflow.dag templates/paper-spec.PXD043814.yaml --runs 10
"""

from __future__ import annotations

import json
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable

import requests
import yaml

from . import config, sample_plan, preflight
from .execute import is_input, is_output
from .skills import Skill, describe, load

MAX_TURNS = 100       # model replies per build; a 10-step graph needs about 25 calls
MAX_REJECTED_IN_A_ROW = 6   # the model is stuck repeating a call it cannot fix
MAX_NUDGES = 3        # times the model may stop early before the build gives up
MAX_REPLY_TOKENS = 1500   # one tool call is short; this stops a reply that runs away
TEMPERATURE = 0.1     # low, so repeated builds of one spec agree with each other

PROMPT = """\
You build a workflow that reproduces the proteomics analysis of one paper.
You are given the paper spec (YAML) and a list of skills. A workflow is a graph:
each node runs one skill, each edge passes files from one node to the next.

Work only through the tools, one call at a time, in this order:
1. set_workflow_metadata, once.
2. add_node for every step, from the raw data to the last figure: download the raw
   files (when the spec gives a PXD accession), get the sequence database, prepare it,
   convert the raw files, search them, process the result table, then one node per
   entry in the spec's `analyses`. The search also quantifies: set its `quantification`
   to what the spec says was used (label-free, or the TMT / iTRAQ label), and its
   `search_type` to the spec's search mode (dda or dia).
3. add_edge for every pair of nodes where one reads what the other writes. An entry's
   `needs` in the spec tells you which earlier step it reads. A step that reads two
   kinds of file needs an edge for each: the database search reads the spectra AND the
   prepared sequence database, so it has two incoming edges.
4. finish_workflow.

Rules:
- Use only skills from the list, by their exact name.
- Give every REQUIRED parameter. Use only parameter names the skill lists. All values
  are strings. Copy values from the spec (enzyme, tolerances, modifications, organism,
  thresholds); do not invent values the spec does not give, leave optional ones out.
- Files: each node writes into a folder named after its id, and reads the files of
  the nodes joined to it by an edge. Parameters that are file or folder paths may be
  left out; they are filled in when the workflow runs.
- One node per kind of step, not one per file: a single node converts all the raw
  files, a single node searches all of them. Make two nodes of the same skill only
  when the spec runs an analysis separately (`run_per`).
- A sample of several organisms still has ONE database and ONE search: a single
  download-fasta node with all the organisms in `organism`, separated by commas. Never
  one database or one search per organism.
- When dataset.file_groups exists, use only its keys for group references. Python supplies
  group_dict and sample_columns. File counts are not biological replicate counts.
  Do not combine experiments or species, or invent comparisons for unmatched paper labels.
- Every node must be joined to the graph by at least one edge.
- If no skill does a step exactly, use the closest one and say in the node's
  description what differs from the paper. If nothing is close, leave the step out.
- A skill marked NOT RUNNABLE YET may still be used; the graph should be complete.
- When a tool answers with an error, fix the call and make it again.
- After finish_workflow succeeds, reply with one short paragraph: what the workflow
  does, and which steps of the paper it could not match.

# Skills

{skills}
"""

TOOLS = [
    {"type": "function", "function": {
        "name": "set_workflow_metadata",
        "description": "Name the workflow. Call this first.",
        "parameters": {"type": "object", "required": ["title", "description"], "properties": {
            "title": {"type": "string"}, "description": {"type": "string"}}}}},
    {"type": "function", "function": {
        "name": "add_node",
        "description": "Add one step that runs one skill.",
        "parameters": {"type": "object", "required": ["id", "skill", "title", "parameters"], "properties": {
            "id": {"type": "string", "description": "short, unique, kebab-case, e.g. db-search"},
            "skill": {"type": "string", "description": "exact skill name from the list"},
            "title": {"type": "string"},
            "description": {"type": "string", "description": "what this step does for this paper"},
            "covers": {"type": "string", "description": "id of the spec `analyses` entry this step reproduces, if any"},
            "parameters": {"type": "object", "additionalProperties": {"type": "string"},
                           "description": "parameter name -> value, all strings"}}}}},
    {"type": "function", "function": {
        "name": "add_edge",
        "description": "Connect two existing nodes: `target` reads a file `source` writes.",
        "parameters": {"type": "object", "required": ["source", "target"], "properties": {
            "source": {"type": "string"}, "target": {"type": "string"},
            "label": {"type": "string", "description": "the file passed, e.g. deg_results.csv"}}}}},
    {"type": "function", "function": {
        "name": "finish_workflow",
        "description": "Check the finished graph. Call after every node and edge is added.",
        "parameters": {"type": "object", "properties": {}}}},
]

# File kinds a step cannot do without. A search reads spectra AND a sequence database, so
# one edge into it is not enough. Tables and figures stand in for each other: not checked.
_NEEDED = {"a sequence database": {".fasta", ".fa", ".faa"}, "spectra": {".mzml"}}

_ID = re.compile(r"^[a-z0-9]+(-[a-z0-9]+)*$")

# The steps that take a dataset to its result table. When the paper's spec lists no
# analyses (the authors only identified proteins, say), the graph is built from these
# alone: a model left with the whole list fills the graph out with a differential test
# and plots the paper never had.
DATA_SKILLS = {"download-pride-files", "download-fasta", "add-reverse-decoys", "raw-to-mzml", "mzml-database-search",
               "tmt-reporter-quant", "dia-quantification", "spectral-library-build", "contaminant-filter",
               "id-count-summary"}
# There are more skills than a small model's context holds in full. The ones a spec is likely to
# need are described in full, the rest in a line each: the steps that prepare a matrix, the skills
# for each kind of analysis the spec lists, and the skills whose words the spec uses.
# The skills that test for a difference between groups. When the spec lists analyses but no
# differential test, none of these may be used: a model with an enrichment or a plot to feed
# puts a test in front of it that the paper never ran.
TEST_SKILLS = sample_plan.TESTS | {"deg-analysis", "rots-differential", "spectral-count-test"}
PREPARE_SKILLS = {"log2-transform", "normalize-matrix", "impute-missing-values", "filter-valid-values", "merge-tables"}
SKILLS_FOR_TYPE = {
    "differential_abundance": ["deg-analysis", "statistical-testing", "group-fold-change"],
    "volcano_plot": ["deg-volcano-plot"], "pca": ["pca-analysis"], "heatmap": ["deg-heatmap"],
    "correlation": ["correlation-analysis", "correlation-heatmap"], "clustering": ["deg-heatmap", "profile-clustering"],
    "pathway_enrichment": ["pathway-enrichment", "enrichment-dot-plot"], "interaction_network": ["stringdb-enrichment"],
    "venn_diagram": ["venn-diagram", "shared-unique-proteins"],
    "identification_summary": ["id-count-summary", "barplot-protein-identification"],
    "violin_plot": ["abundance-boxplot"], "box_plot": ["abundance-boxplot"], "scatter_plot": ["scatter-plot"],
    "bar_plot": ["abundance-barplot", "barplot-protein-identification"],
}
SKILLS_FOR_WORDS = {
    r"limma|moderated": ["limma-differential-expression"], r"permutation|\bs0\b|\bsam\b": ["permutation-fdr-test"],
    r"msstats|mixed model|mapdia": ["msstats-differential"], r"storey|q-?value": ["qvalue-correction"],
    r"\brots\b": ["rots-differential"], r"spectral count|edger|nsaf": ["spectral-count-test"],
    r"kolmogorov|f-test|normality|shapiro|chi-?squ|grubbs": ["distribution-tests"],
    r"hypergeometric|representation factor|jaccard": ["list-overlap-test"], r"z-?score": ["zscore-scaling", "fold-change-zscore"],
    r"\bcox\b|survival|log-rank|kaplan": ["survival-analysis"],
    r"classifier|\broc\b|random forest|logistic|machine learning|cross-validation": ["classifier-roc"],
    r"batch|combat": ["batch-correction"], r"ibaq|top-?3|summari[sz]": ["summarize-to-protein"],
    r"internal reference|\birs\b|sample loading": ["tmt-irs-normalization"],
    r"\bbait\b|housekeeping|spike-?in": ["reference-normalization"],
    r"only in|presence|absence|exclusive|unique to": ["presence-absence"],
    r"fold[- ]change (only|cutoff|alone)|no (statistical )?test|pull-?down|interactor|immunoprecip": ["fold-change-filter"],
    r"\bgsea\b|gene set enrichment": ["gsea"], r"kinase|ksea": ["kinase-substrate-enrichment"], r"motif|logo": ["sequence-logo"],
    r"mitocarta|matrisome|locali[sz]ation|annotat|exocarta": ["annotate-proteins"],
    r"transcript|mrna|rna-?seq": ["dataset-comparison"], r"occupancy|stoichiometr": ["ptm-site-occupancy"],
    r"phospho|ubiquit|acetyl|glyc|modification sites?": ["ptm-site-summary"],
    r"aqua|absolute quant|calibration curve": ["absolute-quantification", "targeted-protein-quant"],
    r"half-?li|turnover": ["protein-turnover"], r"thermal|melting": ["thermal-profiling"],
    r"taxon|metaproteom": ["taxonomy-summary"], r"pls-?da|discriminant": ["plsda-analysis"],
    r"c-means|k-means|time[- ]course|trend|profile": ["profile-clustering", "profile-line-plot"],
    r"upset": ["upset-plot"], r"\bpie\b|donut": ["category-pie-chart"], r"histogram|density|dynamic range|ranked": ["distribution-plot"],
    r"peptide length|missed cleav|mass error": ["id-quality-plots"], r"umap|t-?sne|\bmds\b": ["umap-visualization", "pca-analysis"],
    r"coverage": ["sequence-coverage"], r"spectrum|spectra": ["ms2-spectrum-viewer"], r"variant": ["variant-peptide-search"],
    r"\bprm\b|\bsrm\b|\bmrm\b|targeted": ["targeted-protein-quant"],
}


def in_full(spec: dict, skills: dict[str, Skill]) -> set[str]:
    """The skills to describe in full for this spec; the others get a line each."""
    wanted = set(DATA_SKILLS) | PREPARE_SKILLS
    analyses = [a for a in spec.get("analyses") or [] if isinstance(a, dict)]
    for a in analyses:
        wanted.update(SKILLS_FOR_TYPE.get(a.get("type"), []))
    text = yaml.safe_dump({"analyses": [{k: v for k, v in a.items() if k != "evidence"} for a in analyses],
                           "processing": spec.get("processing")}, allow_unicode=True)
    for words, names in SKILLS_FOR_WORDS.items():
        if re.search(words, text, re.I):
            wanted.update(names)
    return wanted & set(skills)


NO_ANALYSES = ("The spec lists no analyses: the paper reports none of its mass spectrometry data beyond the "
               "search result. End the workflow at the search (an identification count may follow it). "
               "Add no statistical test and no plot, whatever conditions the spec names.")


def _extensions(patterns: list[str]) -> set[str]:
    return {Path(p).suffix.lower() for p in patterns if Path(p).suffix}


@dataclass
class Builder:
    """The graph so far. Each tool is a method returning the text the model reads;
    an answer starting with "Error" means nothing was changed."""

    skills: dict[str, Skill]
    title: str = ""
    description: str = ""
    nodes: list[dict] = field(default_factory=list)
    edges: list[dict] = field(default_factory=list)
    finished: bool = False
    rejected: int = 0    # tool calls answered with an error
    data_only: bool = False    # the spec lists no analyses: only DATA_SKILLS may be used
    has_file_groups: bool = False
    no_test: bool = False      # the spec lists no differential test: TEST_SKILLS may not be used

    def _node(self, node_id: str) -> dict | None:
        return next((n for n in self.nodes if n["id"] == node_id), None)

    def set_workflow_metadata(self, title: str = "", description: str = "", **_) -> str:
        if not str(title).strip():
            return "Error: title is empty."
        self.title, self.description = str(title).strip(), str(description).strip()
        return "Named. Now call add_node for each step."

    def add_node(self, id: str = "", skill: str = "", title: str = "", description: str = "",
                 parameters: dict | None = None, covers: str = "", **_) -> str:
        if not _ID.match(str(id)):
            return f"Error: id '{id}' must be short kebab-case, like db-search."
        if self._node(id):
            return f"Error: a node with id '{id}' already exists. Nodes so far: {[n['id'] for n in self.nodes]}."
        if self.data_only and skill in self.skills and skill not in DATA_SKILLS:
            return (f"Error: '{skill}' is an analysis step, and the spec lists no analyses. The workflow ends at "
                    "the search result. Leave this step out and go on.")
        if self.no_test and skill in TEST_SKILLS:
            return (f"Error: '{skill}' is a statistical test, and the spec lists no differential test: the paper "
                    "did not run one. Leave this step out. To compare groups without a test use "
                    "group-fold-change, and connect later steps to that or to the protein table.")
        found = self.skills.get(skill)
        if not found:
            return f"Error: unknown skill '{skill}'. The skills are: {', '.join(self.skills)}."
        if parameters is None:
            parameters = {}
        if not isinstance(parameters, dict):
            return "Error: parameters must be an object of name -> value."

        problems = []
        known = [p.name for p in found.parameters]
        for name in parameters:
            if name not in known:
                problems.append(f"'{name}' is not a parameter of {skill} (it has: {', '.join(known)})")
        values = {k: v if isinstance(v, str) else json.dumps(v) if isinstance(v, (dict, list)) else str(v)
                  for k, v in parameters.items() if k in known}
        for p in found.parameters:
            wired = is_input(p.name) or is_output(p.name)     # file paths are set when the workflow runs
            if self.has_file_groups and skill == "deg-analysis" and p.name in ("group1_samples", "group2_samples"):
                continue
            if self.has_file_groups and p.name == "group_dict" and skill != "tmt-irs-normalization":
                continue
            if p.required and not wired and not values.get(p.name, "").strip() and p.default is None:
                problems.append(f"required parameter '{p.name}' is missing ({p.description})")
            if p.values and p.name in values and values[p.name] not in p.values:
                problems.append(f"'{p.name}' must be one of {', '.join(p.values)}, not '{values[p.name]}'")
        if problems:
            return "Error: " + "; ".join(problems) + ". Fix and call add_node again."

        self.nodes.append({
            "id": id, "skill": skill, "title": str(title).strip() or id,
            "description": str(description).strip(), "covers": str(covers).strip() or None,
            "parameters": values, "runnable": found.runnable,
            "why_not_runnable": found.why_not_runnable or None,
        })
        self.finished = False
        return f"Added '{id}'. Nodes so far: {[n['id'] for n in self.nodes]}."

    def _reaches(self, start: str, goal: str) -> bool:
        seen, todo = set(), [start]
        while todo:
            here = todo.pop()
            if here == goal:
                return True
            if here not in seen:
                seen.add(here)
                todo += [e["target"] for e in self.edges if e["source"] == here]
        return False

    def add_edge(self, source: str = "", target: str = "", label: str = "", **_) -> str:
        ids = [n["id"] for n in self.nodes]
        for end, name in ((source, "source"), (target, "target")):
            if end not in ids:
                return f"Error: {name} '{end}' is not a node. Nodes: {ids}."
        if source == target:
            return "Error: source and target are the same node."
        if any(e["source"] == source and e["target"] == target for e in self.edges):
            return f"Error: the edge {source} -> {target} already exists. Add a different edge or call finish_workflow."
        if self._reaches(target, source):
            return f"Error: {source} -> {target} would make a cycle, because {target} already leads to {source}."
        writer, reader = (self.skills[self._node(x)["skill"]] for x in (source, target))
        if not reader.inputs:
            return f"Error: {target} ({reader.name}) reads no files, so nothing can feed it."
        if not _extensions(writer.outputs) & _extensions(reader.inputs):
            return (f"Error: {source} ({writer.name}) writes {', '.join(writer.outputs)}, but {target} "
                    f"({reader.name}) reads {', '.join(reader.inputs)}. A step is missing between them, "
                    f"or the edge is wrong.")
        self.edges.append({"source": source, "target": target, "label": str(label).strip() or None})
        self.finished = False
        return f"Edge {source} -> {target} added ({len(self.edges)} so far)."

    def problems(self) -> list[str]:
        """What is wrong with the graph as a whole. Empty means it is a usable DAG."""
        if not self.nodes:
            return ["there are no nodes"]
        if len(self.nodes) == 1:
            return []
        linked = {e["source"] for e in self.edges} | {e["target"] for e in self.edges}
        problems = [f"node '{n['id']}' has no edges" for n in self.nodes if n["id"] not in linked]
        writes = {n["id"]: _extensions(self.skills[n["skill"]].outputs) for n in self.nodes}
        for n in self.nodes:
            reads = _extensions(self.skills[n["skill"]].inputs)
            fed = {ext for e in self.edges if e["target"] == n["id"] for ext in writes[e["source"]]}
            for kind, extensions in _NEEDED.items():
                if not reads & extensions or fed & extensions:
                    continue
                # Another step writes that kind and nothing connects it here: an edge is missing.
                # Prefer a writer whose output nobody reads yet (the last step of its chain).
                writers = [m["id"] for m in self.nodes if m is not n and writes[m["id"]] & extensions
                           and not self._reaches(n["id"], m["id"])]
                unused = [w for w in writers if not any(e["source"] == w for e in self.edges)]
                if writers:
                    problems.append(f"node '{n['id']}' reads {kind} but no edge gives it one; "
                                    f"add an edge from '{(unused or writers)[-1]}' to '{n['id']}'")
        return problems

    def finish_workflow(self, **_) -> str:
        problems = self.problems()
        if problems:
            return "Error: " + "; ".join(problems) + ". Add the missing edges, then call finish_workflow again."
        self.finished = True
        return f"Workflow accepted: {len(self.nodes)} nodes, {len(self.edges)} edges. Now write the short summary."

    def call(self, name: str, arguments) -> str:
        if name not in {t["function"]["name"] for t in TOOLS}:
            answer = f"Error: there is no tool '{name}'."
        else:
            try:
                args = json.loads(arguments) if isinstance(arguments, str) else (arguments or {})
                answer = getattr(self, name)(**args) if isinstance(args, dict) else "Error: arguments must be an object."
            except (ValueError, TypeError) as e:
                answer = f"Error: could not read the arguments ({e})."
        if answer.startswith("Error"):
            self.rejected += 1
        return answer

    def workflow(self) -> dict:
        return {"title": self.title, "description": self.description,
                "nodes": self.nodes, "edges": self.edges}


def ask_model(messages: list[dict], tools: list[dict]) -> dict:
    """One model reply (an OpenAI-style message) from the configured endpoint."""
    headers = {"Authorization": f"Bearer {config.dag_api_key()}"} if config.dag_api_key() else {}
    r = requests.post(f"{config.dag_url()}/chat/completions", headers=headers, timeout=600, json={
        "model": config.dag_model(), "messages": messages, "tools": tools,
        "temperature": TEMPERATURE, "max_tokens": MAX_REPLY_TOKENS,
    })
    if not r.ok:
        raise RuntimeError(f"The DAG model answered {r.status_code}: {r.text[:300]}")
    return r.json()["choices"][0]["message"]


def spec_for_model(spec: dict) -> str:
    """The spec without the parts that do not shape the graph (where values came from,
    rejected values, and the numbers to check the result against)."""
    kept = {k: v for k, v in spec.items() if k not in ("sources", "conflicts", "claims")}
    if isinstance(kept.get("dataset"), dict) and "sample_manifest" in kept["dataset"]:
        # Keep the full manifest local. The graph needs group labels and counts.
        kept["dataset"] = {k: v for k, v in kept["dataset"].items() if k not in ("files", "sample_manifest")}
        mapping = sample_plan.plan(spec)
        if mapping:
            kept["dataset"]["file_groups"] = mapping["summary"]
            kept["dataset"]["assignment_notes"] = mapping["issues"] + mapping["review"]
            design = dict(kept.get("design") or {})
            labels = {v["condition"].casefold(): k for k, v in mapping["summary"].items()}
            aliases = {k: labels[str(v).casefold()] for k, v in (design.get("conditions") or {}).items()
                       if str(v).casefold() in labels and not mapping["issues"]}
            design["conditions"] = {k: v["condition"] for k, v in mapping["summary"].items()}
            design["comparisons"] = [
                {**c, "numerator": aliases[c["numerator"]], "denominator": aliases[c["denominator"]]}
                for c in design.get("comparisons") or []
                if c.get("numerator") in aliases and c.get("denominator") in aliases]
            kept["design"] = design
    if isinstance(kept.get("analyses"), list):   # the quote that shows an analysis was done is for people
        kept["analyses"] = [{k: v for k, v in a.items() if k != "evidence"} if isinstance(a, dict) else a
                            for a in kept["analyses"]]
    return yaml.safe_dump(kept, sort_keys=False, allow_unicode=True, width=100)


SEARCH_SKILL = "mzml-database-search"
SEARCH_SETTINGS = ("search_type", "quantification", "enzyme", "missed_cleavages", "fixed_mods", "variable_mods",
                   "precursor_tolerance", "fragment_tolerance", "fdr_threshold")


def _mod_text(mods) -> str | None:
    """Spec modifications as the search script reads them: 'Oxidation (M), Acetyl (Protein N-term)'."""
    if mods is None:
        return None
    return ", ".join(f"{m['name']} ({m.get('site') or m.get('position')})" for m in mods
                     if isinstance(m, dict) and m.get("name") and (m.get("site") or m.get("position"))) or "none"


def search_settings(spec: dict) -> dict:
    """The search step's parameters as the spec gives them.

    These are copied by code, not by the model, which garbles or drops them. A value the
    spec marks as a default (found nowhere, only backfilled) is left out, so the search
    program's own setting for that kind of data stands.
    """
    search = spec.get("search") or {}
    sources = spec.get("sources") or {}
    quant = (spec.get("design") or {}).get("quantification") or {}
    given = lambda path: sources.get(path) != "default"   # noqa: E731
    out = {}

    mode = str(search.get("mode") or "").lower()
    if mode in ("dda", "dia"):
        out["search_type"] = mode
    strategy, plex = str(quant.get("strategy") or "").lower().replace("-", ""), quant.get("plex")
    if "lfq" in strategy or strategy == "labelfree":
        out["quantification"] = "lfq"
    elif strategy in ("tmt", "tmtpro", "itraq") and plex:
        kind = f"{'itraq' if strategy == 'itraq' else 'tmt'}{int(plex)}"
        if kind in ("tmt6", "tmt10", "tmt11", "tmt16", "tmt18", "itraq4", "itraq8"):
            out["quantification"] = kind
    if search.get("enzyme") and given("search.enzyme"):
        out["enzyme"] = str(search["enzyme"])
    if search.get("missed_cleavages") is not None and given("search.missed_cleavages"):
        out["missed_cleavages"] = str(search["missed_cleavages"])
    for key, path in (("fixed_mods", "fixed_modifications"), ("variable_mods", "variable_modifications")):
        text = _mod_text(search.get(path))
        # an empty list usually means "not read", so it does not clear the search program's defaults
        if text and text != "none" and given(f"search.{path}"):
            out[key] = text
    for key, path in (("precursor_tolerance", "precursor_tolerance"), ("fragment_tolerance", "fragment_tolerance")):
        tol = search.get(path) or {}
        if tol.get("value") is not None and tol.get("unit") and given(f"search.{path}.value"):
            out[key] = f"{tol['value']:g} {tol['unit']}"
    fdr = (search.get("fdr") or {}).get("psm")
    if fdr is not None and given("search.fdr.psm"):
        out["fdr_threshold"] = f"{fdr:g}"
    return out


def apply_search_settings(workflow: dict, spec: dict) -> None:
    """Every database-search step gets the spec's search settings and none of the model's own."""
    settings = search_settings(spec)
    for node in workflow.get("nodes") or []:
        if node.get("skill") == SEARCH_SKILL:
            kept = {k: v for k, v in (node.get("parameters") or {}).items() if k not in SEARCH_SETTINGS}
            node["parameters"] = {**kept, **settings}


# Steps a dataset has one of. The model sometimes draws one per organism (a database and a
# search each for human and mouse), which searches every file twice and leaves two result
# tables that nothing can join.
ONE_OF = ("download-pride-files", "download-fasta", "add-reverse-decoys", "raw-to-mzml", SEARCH_SKILL)
_TITLES = {"download-pride-files": "Download the raw files", "download-fasta": "Download the sequence database",
           "add-reverse-decoys": "Add decoys to the database", "raw-to-mzml": "Convert the raw files",
           SEARCH_SKILL: "Database search"}
_DATABASE = _NEEDED["a sequence database"]


def _has_cycle(nodes: list[dict], edges: list[dict]) -> bool:
    left, edges = {n["id"] for n in nodes}, list(edges)
    while left:
        free = {n for n in left if not any(e["target"] == n for e in edges)}
        if not free:
            return True
        left -= free
        edges = [e for e in edges if e["source"] not in free]
    return False


def _reaches(edges: list[dict], start: str, goal: str) -> bool:
    seen, todo = set(), [start]
    while todo:
        here = todo.pop()
        if here == goal:
            return True
        if here not in seen:
            seen.add(here)
            todo += [e["target"] for e in edges if e["source"] == here]
    return False


def tidy(workflow: dict, spec: dict, skills: dict[str, Skill]) -> list[str]:
    """Put right, by code, what the model is known to draw wrong. Returns what was changed.

    - Steps a dataset has one of (ONE_OF) are made one: the repeats are removed and their
      edges moved to the one kept.
    - The database step downloads the organisms the spec lists, all into one database.
    - A database that reaches the search through a step that prepares it (decoys) does not
      also feed the search directly.
    - A merge-tables step left with one table to merge is taken out.
    """
    nodes, edges, notes = workflow.get("nodes") or [], workflow.get("edges") or [], []

    for skill in ONE_OF:
        same = [n for n in nodes if n.get("skill") == skill]
        if len(same) < 2:
            continue
        keep, gone = same[0], {n["id"] for n in same[1:]}
        moved = []
        for e in edges:
            a = keep["id"] if e["source"] in gone else e["source"]
            b = keep["id"] if e["target"] in gone else e["target"]
            if a != b and not any(m["source"] == a and m["target"] == b for m in moved):
                moved.append({**e, "source": a, "target": b})
        left = [n for n in nodes if n["id"] not in gone]
        if _has_cycle(left, moved):       # the repeats were in a chain: not the mistake this is for
            continue
        nodes[:], edges[:] = left, moved
        keep["title"] = _TITLES[skill]
        keep["description"] = (f"One step for the whole dataset. The model drew {len(same)} "
                               f"({', '.join([keep['id'], *sorted(gone)])}); they were made one.")
        notes.append(f"{len(same)} {skill} steps were made one ('{keep['id']}')")

    proteomes = [p for p in ((spec.get("database") or {}).get("proteomes") or []) if isinstance(p, dict) and p.get("organism")]
    databases = [n for n in nodes if n.get("skill") == "download-fasta"]
    if proteomes and len(databases) == 1 and (databases[0].get("parameters") or {}).get("source", "uniprot") == "uniprot":
        node, organisms = databases[0], ", ".join(str(p["organism"]) for p in proteomes)
        wanted = {"organism": organisms}
        reviewed = {p.get("reviewed_only") for p in proteomes}
        if len(reviewed) == 1 and isinstance(next(iter(reviewed)), bool):
            wanted["reviewed_only"] = "true" if reviewed.pop() else "false"
        parameters = node.get("parameters") or {}
        if any(parameters.get(k) != v for k, v in wanted.items()):
            node["parameters"] = {**parameters, **wanted}
            notes.append(f"the database step downloads {organisms}, as the spec lists")
        if len(proteomes) > 1:
            node["title"] = f"Download the sequence database ({organisms})"

    writes = {n["id"]: _extensions(skills[n["skill"]].outputs) if n.get("skill") in skills else set() for n in nodes}
    for e in list(edges):
        target = next((n for n in nodes if n["id"] == e["target"]), None)
        if not target or target.get("skill") != SEARCH_SKILL or not writes.get(e["source"], set()) & _DATABASE:
            continue
        others = [x for x in edges if x["source"] == e["source"] and x is not e]
        if any(writes.get(x["target"], set()) & _DATABASE and _reaches(edges, x["target"], e["target"]) for x in others):
            edges.remove(e)
            notes.append(f"the edge {e['source']} -> {e['target']} was removed: the database reaches the search through the step that prepares it")

    for node in [n for n in nodes if n.get("skill") == "merge-tables"]:
        feeding = [e for e in edges if e["target"] == node["id"]]
        if len(feeding) != 1:
            continue
        source = feeding[0]["source"]
        for e in [e for e in edges if e["source"] == node["id"]]:
            if not any(x["source"] == source and x["target"] == e["target"] for x in edges):
                edges.append({**e, "source": source})
        edges[:] = [e for e in edges if node["id"] not in (e["source"], e["target"])]
        nodes[:] = [n for n in nodes if n is not node]
        notes.append(f"the merge step '{node['id']}' was taken out: it had one table to merge")
    notes.extend(sample_plan.bind(nodes, spec, skills))
    return notes


def build(spec: dict, skills: dict[str, Skill], ask: Callable = ask_model,
          on_change: Callable[[dict], None] | None = None) -> dict:
    """Have the model build the workflow for `spec`.

    Returns {"ok", "workflow", "summary", "problems", "calls", "rejected"}. `ok` is true
    only when the model finished and the graph passed every check; otherwise the partial
    graph is returned with what is wrong. `on_change` gets the graph after each accepted call.
    """
    data_only = not spec.get("analyses")
    no_test = not any(isinstance(a, dict) and a.get("type") == "differential_abundance" and not a.get("fold_change_only")
                      for a in spec.get("analyses") or [])
    builder = Builder(skills, data_only=data_only, has_file_groups=bool(sample_plan.plan(spec)), no_test=no_test)
    shown = {name: s for name, s in skills.items() if name in DATA_SKILLS} if data_only else skills
    messages = [
        {"role": "system", "content": PROMPT.format(skills=describe(shown, brief=set(shown) - in_full(spec, shown)))},
        {"role": "user", "content": "The paper spec:\n\n" + spec_for_model(spec)
                                    + ("\n" + NO_ANALYSES + "\n" if data_only else "")
                                    + "\nBuild the workflow now. Start with set_workflow_metadata."},
    ]
    calls = nudges = stuck = 0
    summary = stopped = ""
    for _ in range(MAX_TURNS):
        try:
            reply = ask(messages, TOOLS)
        except (RuntimeError, requests.RequestException, KeyError, ValueError) as e:
            stopped = f"the model's reply could not be used: {e}"   # e.g. its context filled up
            break
        tool_calls = reply.get("tool_calls") or []
        messages.append({"role": "assistant", "content": reply.get("content") or "",
                         **({"tool_calls": tool_calls} if tool_calls else {})})
        if not tool_calls:
            if builder.finished:
                summary = (reply.get("content") or "").strip()
                break
            nudges += 1
            if nudges > MAX_NUDGES:
                stopped = "the model stopped calling tools before the graph was finished"
                break
            todo = "; ".join(builder.problems()) if builder.nodes else "no nodes have been added"
            messages.append({"role": "user", "content":
                             f"The workflow is not finished ({todo}). Continue with the next tool call; "
                             "end with finish_workflow."})
            continue
        for tc in tool_calls:
            fn = tc.get("function") or {}
            answer = builder.call(fn.get("name", ""), fn.get("arguments"))
            calls += 1
            messages.append({"role": "tool", "tool_call_id": tc.get("id", ""), "content": answer})
            stuck = stuck + 1 if answer.startswith("Error") else 0
            if on_change and not answer.startswith("Error"):
                on_change(builder.workflow())
        if stuck >= MAX_REJECTED_IN_A_ROW:
            stopped = f"the model made {stuck} rejected calls in a row"
            break

    adjusted = tidy(builder.workflow(), spec, skills)
    apply_search_settings(builder.workflow(), spec)
    workflow = builder.workflow()
    adjusted.extend(preflight.repair(workflow, skills, spec))
    workflow["preflight"] = preflight.check(workflow, skills)
    if on_change and adjusted:
        on_change(workflow)
    problems = builder.problems()
    if not builder.finished:
        problems = [stopped or f"not finished after {MAX_TURNS} replies"] + problems
    return {"ok": builder.finished, "workflow": workflow, "summary": summary,
            "problems": problems, "calls": calls, "rejected": builder.rejected, "adjusted": adjusted}


def main() -> None:
    import argparse
    import sys
    import time

    sys.stdout.reconfigure(encoding="utf-8")
    ap = argparse.ArgumentParser(description="Build the workflow for a paper spec, and count how often it passes.")
    ap.add_argument("spec", type=Path)
    ap.add_argument("--runs", type=int, default=1)
    ap.add_argument("--out", type=Path, help="folder to save each run's result as JSON")
    args = ap.parse_args()

    spec = yaml.safe_load(args.spec.read_text(encoding="utf-8"))
    skills = load(config.skills_dir())
    print(f"{len(skills)} skills, model {config.dag_model()} at {config.dag_url()}")
    passed = 0
    for i in range(1, args.runs + 1):
        started = time.time()
        result = build(spec, skills)
        passed += result["ok"]
        wf = result["workflow"]
        print(f"\nrun {i}: {'PASS' if result['ok'] else 'FAIL'}  {len(wf['nodes'])} nodes, {len(wf['edges'])} edges, "
              f"{result['calls']} calls ({result['rejected']} rejected), {time.time() - started:.0f}s")
        for n in wf["nodes"]:
            print(f"   {n['id']:<28} {n['skill']:<26} {'' if n['runnable'] else '(not runnable)'}")
        for e in wf["edges"]:
            print(f"   {e['source']} -> {e['target']}")
        for p in result["problems"]:
            print(f"   ! {p}")
        if args.out:
            args.out.mkdir(parents=True, exist_ok=True)
            (args.out / f"run_{i:02d}.json").write_text(json.dumps(result, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\n{passed}/{args.runs} passed")


if __name__ == "__main__":
    main()
