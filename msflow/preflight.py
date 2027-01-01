"""Workflow checks using declared skill contracts, before starting any script."""
import fnmatch
import json
from pathlib import Path

from .execute import is_input, is_output, order
from . import matrix_input, quantitative, enrichment

FASTA = {"*.fa", "*.faa", "*.fas", "*.fasta"}
MATRICES = {"normalize-matrix", "log2-transform", "filter-valid-values", "impute-missing-values",
            "zscore-scaling", "contaminant-filter", "summarize-to-protein", "zero-filling",
            "mzml-database-search", "dia-quantification", "tmt-reporter-quant", "reference-normalization"}
TESTS = {"statistical-testing", "deg-analysis", "limma-differential-expression",
         "permutation-fdr-test", "rots-differential", "msstats-differential", "spectral-count-test"}


def patterns(skill, port):
    if port in {"fasta_db", "input_fasta", "fasta"}:
        return sorted(FASTA)
    if port == "mzml_input":
        return [p for p in skill.inputs if p.lower() in {"*.raw", "*.mzml"}]
    if port == "library":
        return ["*.tsv"]
    if port == "input_gmt":
        return ["*.gmt"]
    return skill.inputs


def overlaps(output, accepted):
    a, b = output.lower(), accepted.lower()
    if fnmatch.fnmatchcase(a, b) or fnmatch.fnmatchcase(b, a):
        return True
    return "*" in a and "*" in b and Path(a).suffix == Path(b).suffix


def compatible(source, target, port):
    if not source:
        return False
    if port == "deg_results" and source.name in MATRICES | {"group-fold-change", "pathway-enrichment"}:
        return False
    if port == "expression_data" and source.name in TESTS:
        return False
    if port == "input" and target.name in MATRICES | TESTS | {"group-fold-change", "pca-analysis"}:
        if source.name in {"download-pride-files", "download-fasta", "raw-to-mzml",
                           "pathway-enrichment", "enrichment-dot-plot", "group-fold-change",
                           "deg-volcano-plot", "deg-heatmap"}:
            return False
    if port == "library" and source.name in {"download-pride-files", "mzml-database-search"}:
        return False
    if target.name == "enrichment-dot-plot" and source.name in MATRICES | TESTS | {"group-fold-change"}:
        return False
    return any(overlaps(out, pat) for out in source.outputs for pat in patterns(target, port))


def repair(workflow, skills, spec):
    """Only deterministic repairs. Never infer thresholds, replicates or significance."""
    nodes, edges = workflow["nodes"], workflow["edges"]
    by_id = {n["id"]: n for n in nodes}
    notes = enrichment.route(workflow, spec, skills)
    for n in list(nodes):
        kind = n["skill"]
        params = n.setdefault("parameters", {})
        accession = (spec.get("dataset") or {}).get("accession")
        if kind == "download-pride-files" and accession and not params.get("accession"):
            params["accession"] = accession
            notes.append(f"{n['id']} uses the project's accession {accession}")
        incoming = [e for e in edges if e["target"] == n["id"] and e["source"] in by_id]
        if kind == "normalize-matrix" and len(incoming) == 1 and "zeros_as_missing" not in params:
            parent = by_id[incoming[0]["source"]]
            if (parent["skill"] == "mzml-database-search"
                    and (parent.get("parameters") or {}).get("quantification") == "lfq"
                    and str(params.get("log_space", "false")).lower() == "false"):
                params["zeros_as_missing"] = "true"
                notes.append(f"{n['id']} treats zero FragPipe LFQ intensities as unmeasured")
        if kind == "deg-heatmap" and len(incoming) == 1:
            test = by_id[incoming[0]["source"]]
            sources = [e["source"] for e in edges if e["target"] == test["id"]
                       and by_id.get(e["source"], {}).get("skill") in MATRICES]
            if test["skill"] in TESTS and len(sources) == 1:
                edges.append(dict(source=sources[0], target=n["id"], label="expression matrix"))
                notes.append(f"{n['id']} also receives the matrix from {sources[0]}")
        if kind != "dia-quantification" or "raw-to-mzml" not in skills:
            continue
        # Convert only a known raw-only feed. A mixed listing is not proof of format.
        for edge in incoming:
            parent = by_id[edge["source"]]
            writer = skills.get(parent["skill"])
            if not writer:
                continue
            formats = {Path(p).suffix.lower() for p in writer.outputs}
            pattern = (parent.get("parameters") or {}).get("file_pattern", "")
            if ".raw" not in formats or (".mzml" in formats and not str(pattern).lower().endswith(".raw")):
                continue
            identifier = parent["id"] + "_to_mzml"
            if identifier in by_id:
                continue
            step = dict(id=identifier, skill="raw-to-mzml", title="Convert raw spectra to mzML", parameters={})
            nodes.append(step)
            by_id[identifier] = step
            edges.append(dict(source=parent["id"], target=identifier))
            edge["source"] = identifier
            notes.append(f"Added {identifier} for {n['id']}")
    _, changes = quantitative.propagate(workflow, order(workflow), repair=True)
    return notes + changes


def check(workflow, skills, supplied=None):
    nodes = {n["id"]: n for n in workflow["nodes"]}
    if len(nodes) != len(workflow["nodes"]):
        raise ValueError("Duplicate workflow step IDs")
    parents = {i: [] for i in nodes}
    for edge in workflow["edges"]:
        if edge["target"] not in nodes or edge["source"] not in nodes:
            raise ValueError("An edge refers to an unknown workflow step")
        parents[edge["target"]].append(edge["source"])
    report = {}
    scales, _ = quantitative.propagate(workflow, order(workflow))
    for i in order(workflow):
        node = nodes[i]
        skill = skills.get(node.get("skill"))
        errors, pending = [], []
        report[i] = dict(errors=errors, pending=pending, inputs={}, outputs=skill.outputs if skill else [])
        report[i].update(scale=scales[i]["scale"], normalized=scales[i]["normalized"])
        errors.extend(scales[i]["errors"])
        if node.get("enrichment_block"):
            errors.append(node["enrichment_block"])
        if node.get("sample_block"):
            errors.append(node["sample_block"])
        if any(p not in report or p == i for p in parents[i]):
            errors.append("Dependency cycle")
        if not skill:
            errors.append(f"Unknown skill {node.get('skill')}")
            continue
        if not skill.runnable:
            pending.append("Supply completed outputs in the step folder")
        params = node.get("parameters") or {}
        selection = params.get("selection", "significance") if skill.name == "pathway-enrichment" else None
        if selection == "fold_change":
            try:
                if not 1 < float(params.get("fold_threshold", 0)) < float("inf"):
                    errors.append("Specify a paper-supported fold_threshold above one")
            except (TypeError, ValueError):
                errors.append("Invalid fold_threshold")
        if selection == "author_list" or (skill.name == "gsea" and not params.get("enrichr_library")):
            filename = "author_genes.csv" if selection == "author_list" else "gene_sets.gmt"
            if supplied is None:
                pending.append(f"Supply inputs/{filename}")
            elif not any(f.name == filename for f in supplied):
                errors.append(f"Missing inputs/{filename}")
        ports = [p for p in skill.parameters if is_input(p.name)]
        for p in (skill.parameters if skill.runnable else []):
            if is_output(p.name) or is_input(p.name):
                continue
            value = params.get(p.name, p.default)
            if value is None or not str(value).strip():
                if p.required:
                    errors.append(f"Missing required parameter {p.name}")
                continue
            # The FragPipe wrapper accepts the paper's enzyme spelling (e.g. Trypsin).
            enum_value = str(value)
            if skill.name == "mzml-database-search" and p.name == "enzyme":
                enum_value = enum_value.lower().replace(" ", "")
            if p.values and enum_value not in p.values:
                errors.append(f"Invalid {p.name} (expected {', '.join(p.values)})")
            if p.type in {"integer", "int", "number", "float"}:
                try:
                    (int if p.type in {"integer", "int"} else float)(str(value))
                except ValueError:
                    errors.append(f"Expected {p.type} for {p.name}")
            if p.name == "group_dict":
                try:
                    groups = json.loads(value) if isinstance(value, str) else value
                    if not isinstance(groups, dict) or not groups or any(
                            not isinstance(v, list) or not v or not all(isinstance(x, str) and x for x in v)
                            for v in groups.values()):
                        raise ValueError
                except (ValueError, TypeError):
                    errors.append("group_dict requires JSON groups of sample columns")
        for p in ports:
            if not p.required and p != ports[0] and not params.get(p.name):
                continue
            accepted = patterns(skill, p.name)
            sources = [j for j in parents[i] if compatible(skills.get(nodes[j]["skill"]), skill, p.name)]
            if p.name == "deg_results" and selection in ("fold_change", "author_list"):
                sources = [j for j in parents[i] if nodes[j]["skill"] in (
                    {"group-fold-change"} if selection == "fold_change" else MATRICES | TESTS | {"group-fold-change"})]
            report[i]["inputs"][p.name] = dict(accepts=accepted, sources=sources)
            if not skill.runnable:
                continue
            if not parents[i]:
                if supplied is None:
                    pending.append(f"Check inputs folder for {p.name}")
                elif not any(overlaps(f.name, pat) for f in supplied for pat in accepted):
                    errors.append(f"No file to give to '{p.name}' in inputs (expected {', '.join(accepted)})")
            elif not sources and (p.required or p == ports[0]):
                errors.append(f"No upstream output for {p.name} ({', '.join(accepted)})")
            elif sources:
                pending.append(f"Verify actual {p.name} from {', '.join(sources)}")
        if skill.runnable and not parents[i] and supplied is not None:
            required = [p for p in ports if p.required]
            candidates = {f for f in supplied for p in required
                          if any(overlaps(f.name, pat) for pat in patterns(skill, p.name))}
            if len(required) > 1 and len(candidates) < len(required):
                errors.append(f"Need {len(required)} distinct input files")
            if skill.name == "deg-analysis" and candidates and not errors:
                try:
                    matrix_input.select(sorted(candidates), params)
                except (ValueError, TypeError) as error:
                    errors.append(str(error))
        if selection == "significance" and not report[i]["inputs"].get("deg_results", {}).get("sources") and parents[i]:
            errors.append("Enrichment requires Gene, significant and direction from a differential result")
    return report


def unused_expensive_steps(workflow, report):
    """Avoid acquisition work whose only paths to a requested endpoint are blocked."""
    children = {n["id"]: [] for n in workflow["nodes"]}
    for edge in workflow["edges"]:
        children[edge["source"]].append(edge["target"])
    needed, unreachable = set(), set()
    ids = order(workflow)
    for i in ids:
        if report[i]["errors"] or i in unreachable:
            unreachable.add(i)
            unreachable.update(children[i])
    # Preserve useful results even if the last consumer (e.g. enrichment) cannot run.
    results = {n["id"] for n in workflow["nodes"] if n["skill"] in TESTS | MATRICES | {"group-fold-change"}
               and n["skill"] not in {"mzml-database-search", "dia-quantification"}}
    for i in reversed(ids):
        if i not in unreachable and (i in results or not children[i] or any(j in needed for j in children[i])):
            needed.add(i)
    expensive = {"download-pride-files", "raw-to-mzml", "mzml-database-search", "dia-quantification"}
    return {n["id"] for n in workflow["nodes"] if n["skill"] in expensive
            and n["id"] not in needed and not report[n["id"]]["errors"]}
