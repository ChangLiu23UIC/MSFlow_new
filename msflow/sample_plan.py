"""Translate file evidence into matrix columns and workflow parameters."""
import json
import re
from collections import defaultdict

from .samples import basename


def column(name):
    stem = re.sub(r"\.(gz|zip)$", "", basename(name), flags=re.I)
    return re.sub(r"\.(raw|mzml|mzxml|wiff2?|d|baf|tdf)$", "", stem, flags=re.I)


def plan(spec):
    manifest = (spec.get("dataset") or {}).get("sample_manifest")
    if manifest is None:
        return None
    if not manifest.get("rows"):
        return dict(groups={}, columns=[], summary={}, control=None, review=[],
                    issues=["No file assignments available. Check the PRIDE listing and sample manifest"])
    rows = [r for r in manifest["rows"] if r.get("include", True)]
    if not rows:
        raise ValueError("Include at least one sample manifest row")
    groups = defaultdict(list)
    details = {}
    columns, issues, hints = [], [], []
    strata = set()
    # Repeated acquisition identifiers are evidence for review, not biological replicates.
    ids = [re.search(r"(?:^|[_-])(MSQ\d+)(?=[_.-])", r["file"], re.I) for r in rows]
    split = all(ids) and len({m[1].lower() for m in ids}) > 1
    strategy = ((spec.get("design") or {}).get("quantification") or {}).get("strategy") or ""
    if re.search("tmt|itraq", strategy, re.I) or any(
            re.search("tmt|itraq", r.get("channel") or "", re.I) for r in rows):
        issues.append("Map reporter channels to matrix columns before using file groups")
    for row, match in zip(rows, ids):
        name = column(row["file"])
        columns.append(name)
        condition = str(row.get("condition") or "").strip()
        species = str(row.get("species") or "").strip()
        experiment = str(row.get("experiment") or (match[1] if split else ""))
        strata.add((species.casefold(), experiment.casefold()))
        if not condition or " / " in condition or " / " in species:
            issues.append("Resolve missing or ambiguous file assignments")
        if not row.get("confirmed") and row.get("condition_source") == "filename" and not row.get("paper_evidence"):
            issues.append("Confirm filename conditions against the paper's MS experiment")
        elif not row.get("confirmed") and any(flag.startswith("Check ") for flag in row.get("review", [])):
            issues.append("Resolve conflicting sample metadata or filename evidence")
        if not row.get("confirmed") and "filename" in (row.get("condition_source"), row.get("species_source")):
            hints.append("Review filename-inferred assignments")
        if not species:
            hints.append("Species missing for some files")
        label = re.sub(r"^[^=,]+=", "", condition) if "," not in condition else condition
        group = (species.casefold(), experiment.casefold(), label.casefold())
        groups[group].append(name)
        details[group] = (species, experiment, label)
    if len(set(map(str.casefold, columns))) != len(columns) or any(
            not c or c.startswith("-") or "," in c for c in columns):
        issues.append("Resolve duplicate, multiplexed or ambiguous matrix columns")
    if len(strata) > 1:
        issues.append("Select one experiment and species per analysis before pooling files")
    proteomes = (spec.get("database") or {}).get("proteomes") or []
    if not all(s for s, _ in strata) and len(proteomes) > 1:
        issues.append("Assign missing species before grouping a multi-species dataset")
    if split and any(not r.get("experiment") for r in rows):
        hints.append("Experiment identifiers inferred from MSQ filename tokens")
    grouped, summary, controls = {}, {}, []
    for i, (group, names) in enumerate(groups.items(), 1):
        species, experiment, label = details[group]
        group_id = label if len(strata) == 1 and re.fullmatch(r"[\w.-]+", label) else f"group_{i}"
        while group_id in grouped:
            group_id += "_"
        grouped[group_id] = names
        if re.search(r"\b(control|untreated|vehicle|mock)\b", label, re.I):
            controls.append(group_id)
        summary[group_id] = dict(species=species, experiment=experiment, condition=label,
                                 file_count=len(names), example=names[0])
    control = controls[0] if len(controls) == 1 else None
    if control:
        grouped = {control: grouped[control], **grouped}
        summary[control]["role"] = "control"
    return dict(groups=grouped, summary=summary, columns=columns, control=control,
                issues=list(dict.fromkeys(issues)), review=list(dict.fromkeys(hints)))


MATRIX = {"normalize-matrix", "filter-valid-values", "summarize-to-protein", "zscore-scaling",
          "impute-missing-values"}
TESTS = {"statistical-testing", "limma-differential-expression", "permutation-fdr-test",
         "msstats-differential"}


def bind(nodes, spec, skills):
    mapping = plan(spec)
    if not mapping:
        return []
    groups = mapping["groups"]
    notes = mapping["review"] + mapping["issues"]
    for node in nodes:
        kind = node["skill"]
        skill = skills.get(kind)
        if not skill:
            continue
        params = node.setdefault("parameters", {})
        grouped = skill.parameter("group_dict") and kind != "tmt-irs-normalization"
        matrix = kind in MATRIX and skill.parameter("sample_columns")
        if not (matrix or grouped):
            continue
        node.pop("sample_block", None)
        problems = list(mapping["issues"])
        if matrix and not problems:
            params["sample_columns"] = ",".join(mapping["columns"])
        if grouped:
            params["group_dict"] = json.dumps(groups, ensure_ascii=False)
            if kind == "statistical-testing" and mapping["control"]:
                params["control_group"] = mapping["control"]
            if str(params.get("paired", "")).lower() in ("true", "yes", "1") or params.get("test") in {
                    "paired_t", "wilcoxon_signed_rank", "rm_anova", "friedman"}:
                problems.append("File order does not establish subject pairing")
            if kind in TESTS and (len(groups) < 2 or min(map(len, groups.values())) < 2):
                problems.append("Insufficient files for replicated statistical groups")
            for field in ("control_group", "reference_group"):
                if params.get(field) and params[field] not in groups:
                    problems.append(f"Check {field} against the file groups")
            if kind == "group-fold-change" and params.get("comparisons"):
                for pair in params["comparisons"].split(","):
                    labels = pair.strip().split(" vs ")
                    if len(labels) != 2 or any(label not in groups for label in labels):
                        problems.append("Check fold-change comparisons against file groups")
                        break
        if problems:
            node["sample_block"] = ". ".join(problems)
            notes.append(f"{node['id']} blocked: {node['sample_block']}")
        else:
            notes.append(f"{node['id']} uses {len(mapping['columns'])} manifest columns")
    return notes
