"""Does this workflow satisfy the spec?

The agent designs the DAG — that is the flexibility we want. This runs after
generation and before execution, and its messages are written to be fed straight back
to the model: each one names what is missing and which skills would satisfy it.

Ported from MSFlow_copy/specs/harness/check.py, extended with per-ANALYSIS coverage.
The original only checked the profile's six stages, which every spec shares, so it
could not tell one experiment's requirements from another's — every paper produced an
identical nine-node workflow and the check still passed.
"""

from __future__ import annotations

from dataclasses import dataclass

# Which skills legitimately realize each analysis, and what it reads from.
# A coverage map, NOT a build script: it says what a valid realization looks like,
# never how to construct one. Supporting a new analysis is adding a row plus a skill.
ANALYSIS_ACCEPTS: dict[str, dict] = {
    "deg": {"accepts": {"proteomics-analysis"}, "after": "preprocess"},
    "pathway_enrichment": {"accepts": {"proteomics-analysis"}, "after": "deg"},
    "correlation": {"accepts": {"proteomics-analysis"}, "after": "preprocess"},
    "umap": {"accepts": {"proteomics-analysis"}, "after": "preprocess"},
    "clustering": {"accepts": {"proteomics-analysis"}, "after": "preprocess"},
    "id_summary": {"accepts": {"proteomics-analysis"}, "after": "identification"},
    "venn": {"accepts": {"proteomics-plotting"}, "after": "deg"},
    "interactor_enrichment": {
        "accepts": {"proteomics-analysis"},
        "after": "preprocess",
    },
}

SEARCH_SKILLS = {"mzml-database-search", "raw-to-mzml", "download-fasta",
                 "add-reverse-decoys"}


@dataclass
class Finding:
    level: str      # "error" | "warn" | "info"
    code: str
    message: str


def _has_cycle(ids: set[str], edges: list[dict]) -> bool:
    adj: dict[str, list[str]] = {i: [] for i in ids}
    for e in edges:
        if e.get("source") in ids and e.get("target") in ids:
            adj[e["source"]].append(e["target"])
    color = dict.fromkeys(ids, 0)

    def visit(node: str) -> bool:
        color[node] = 1
        for nxt in adj[node]:
            if color[nxt] == 1 or (color[nxt] == 0 and visit(nxt)):
                return True
        color[node] = 2
        return False

    return any(color[i] == 0 and visit(i) for i in ids)


def check(spec: dict, workflow: dict) -> list[Finding]:
    """Return findings, most structural first. No errors means it satisfies the spec."""
    findings: list[Finding] = []
    nodes = workflow.get("nodes") or []
    edges = workflow.get("edges") or []

    if not nodes:
        return [Finding("error", "STRUCT.empty", "workflow has no nodes")]

    ids = {n["id"] for n in nodes}
    skills = {n.get("skill_ref") for n in nodes}

    if len(ids) != len(nodes):
        findings.append(Finding("error", "STRUCT.dupe", "duplicate node ids"))
    if _has_cycle(ids, edges):
        findings.append(
            Finding("error", "STRUCT.cycle",
                "workflow contains a cycle — must be a DAG")
        )

    inputs = spec.get("inputs") or {}
    has_prior = bool(inputs.get("prior_results"))
    needs_search = bool(inputs.get("raw_data")) and not has_prior
    if needs_search and "mzml-database-search" not in skills:
        findings.append(Finding(
            "error", "IO.search",
            "spec provides raw_data but the workflow has no identification/quant "
            "node — add mzml-database-search, with raw-to-mzml and download-fasta "
            "feeding it",
        ))
    if "mzml-database-search" in skills and "download-fasta" not in skills:
        findings.append(Finding(
            "warn", "IO.fasta",
            "database search present but no FASTA acquisition node",
        ))

    design = spec.get("experimental_design") or {}
    if design.get("comparisons") and "proteomics-analysis" not in skills:
        findings.append(Finding(
            "error", "IO.compare",
            "spec declares comparisons but no proteomics-analysis node tests them",
        ))

    steps = (spec.get("analysis_plan") or {}).get("steps") or []
    for step in steps:
        raw = step.get("analysis") if isinstance(step, dict) else step
        analysis = str(raw) if raw is not None else ""
        rule = ANALYSIS_ACCEPTS.get(analysis)
        if rule is None:
            findings.append(Finding(
                "warn", "ANALYSIS.unknown",
                f"no coverage rule for analysis '{analysis}' — cannot verify it was "
                f"realized (no skill backs it yet)",
            ))
            continue
        if not (skills & rule["accepts"]):
            findings.append(Finding(
                "error", "ANALYSIS.missing",
                f"required analysis '{analysis}' is NOT realized — no node uses any "
                f"of {sorted(rule['accepts'])} (it reads from {rule['after']})",
            ))

    return findings


def repair_prompt(findings: list[Finding]) -> str | None:
    """Turn errors into a correction message for the model. None if nothing to fix."""
    errors = [f for f in findings if f.level == "error"]
    if not errors:
        return None
    lines = "\n".join(f"- [{f.code}] {f.message}" for f in errors)
    return (
        "The workflow you built does not satisfy the experiment spec:\n"
        f"{lines}\n\n"
        "Fix these by adding the missing nodes and edges. Do not remove existing "
        "nodes that are already correct."
    )
