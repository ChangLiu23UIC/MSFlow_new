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
    columns, issues, hints, group_issues = [], [], [], []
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
        if " / " in species:
            issues.append("Resolve ambiguous species assignments")
        if not condition or " / " in condition:
            group_issues.append("Resolve missing or ambiguous file assignments")
        if not row.get("confirmed") and row.get("condition_source") == "filename" and not row.get("paper_evidence"):
            group_issues.append("Confirm filename conditions against the paper's MS experiment")
        elif not row.get("confirmed") and any(flag.startswith("Check ") for flag in row.get("review", [])):
            # A doubt about a file's condition leaves its matrix column known: only grouped steps wait.
            about_groups = all(flag.startswith("Check condition ") for flag in row["review"] if flag.startswith("Check "))
            (group_issues if about_groups else issues).append("Resolve conflicting sample metadata or filename evidence")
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
    unknown = [r["file"] for r in rows if not str(r.get("condition") or "").strip()]
    help_text = ""
    if unknown:
        shown = ", ".join(unknown[:4]) + (", …" if len(unknown) > 4 else "")
        help_text = (f"No condition is known for {len(unknown)} of {len(rows)} files ({shown}): the repository gives "
                     "none and the filenames do not tell. To fix, open Spec (YAML), give each file under "
                     "dataset.sample_manifest.rows a condition and confirmed: true, then press Rebuild workflow")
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
                column_issues=list(dict.fromkeys(issues)), help=help_text,
                issues=list(dict.fromkeys(issues + group_issues)), review=list(dict.fromkeys(hints)))


MATRIX = {"normalize-matrix", "filter-valid-values", "summarize-to-protein", "zscore-scaling",
          "impute-missing-values"}
TESTS = {"statistical-testing", "limma-differential-expression", "permutation-fdr-test",
         "msstats-differential"}


def aliases(mapping, design):
    """Resolve only unique group labels and paper condition IDs."""
    lookup = defaultdict(set)
    for group, detail in mapping["summary"].items():
        for value in (group, detail["condition"]):
            lookup[value.strip().casefold()].add(group)
    original = {k: set(v) for k,v in lookup.items()}
    for code, label in (design.get("conditions") or {}).items():
        lookup[str(code).casefold()].update(original.get(str(label).strip().casefold(), ()))
    return {k: next(iter(v)) for k,v in lookup.items() if len(v) == 1}


def bind(nodes, spec, skills):
    mapping = plan(spec)
    if not mapping:
        return []
    groups = mapping["groups"]
    design = spec.get("design") or {}
    names = aliases(mapping, design)
    def resolve(value):
        return names.get(str(value).strip().casefold(), value)
    notes = mapping["review"] + mapping["issues"]
    for node in nodes:
        kind = node["skill"]
        skill = skills.get(kind)
        if not skill:
            continue
        params = node.setdefault("parameters", {})
        grouped = skill.parameter("group_dict") and kind != "tmt-irs-normalization"
        matrix = kind in MATRIX and skill.parameter("sample_columns")
        if not (matrix or grouped or kind == "deg-analysis"):
            continue
        node.pop("sample_block", None)
        problems = list(mapping["issues"])
        if kind == "deg-analysis":
            comparisons = design.get("comparisons") or []
            pair = comparisons[0] if len(comparisons) == 1 else {}
            selected = []
            for field, role in (("group1_samples", "denominator"), ("group2_samples", "numerator")):
                value = params.get(field) or pair.get(role, "")
                group = resolve(value)
                if not isinstance(group, str) or group not in groups:
                    matches = [k for k, cols in groups.items() if value in (cols, ",".join(cols), " ".join(cols))]
                    group = matches[0] if len(matches) == 1 else None
                if group is None or len(groups[group]) < 2:
                    problems.append(f"Resolve {field} to one group with replicate files")
                else:
                    selected.append(group)
                    params[field] = list(groups[group])
            if len(selected) == 2 and selected[0] == selected[1]:
                problems.append("Both sides resolve to the same group")
        if matrix and not grouped and params.get("method") != "reference":
            problems = list(mapping.get("column_issues", problems))
        if matrix and not problems:
            params["sample_columns"] = ",".join(mapping["columns"])
        if grouped:
            params["group_dict"] = json.dumps(groups, ensure_ascii=False)
            if kind == "statistical-testing" and mapping["control"]:
                params["control_group"] = mapping["control"]
            if (kind == "group-fold-change" and not params.get("comparisons")
                    and not params.get("reference_group") and not params.get("relative_to")
                    and str(params.get("collapse_only", "")).lower() not in ("true", "yes", "1")
                    and any(a.get("fold_change_only") for a in spec.get("analyses") or [])):
                if len(groups) == 2 and mapping["control"]:
                    params["reference_group"] = mapping["control"]
                    notes.append(f"{node['id']} uses {mapping['control']} as the fold-change denominator")
                else:
                    problems.append("Specify the fold-change numerator and denominator")
            if str(params.get("paired", "")).lower() in ("true", "yes", "1") or params.get("test") in {
                    "paired_t", "wilcoxon_signed_rank", "rm_anova", "friedman"}:
                problems.append("File order does not establish subject pairing")
            if kind in TESTS and (len(groups) < 2 or min(map(len, groups.values())) < 2):
                problems.append("Insufficient files for replicated statistical groups")
            for field in ("control_group", "reference_group"):
                if params.get(field):
                    params[field] = resolve(params[field])
                if params.get(field) and params[field] not in groups:
                    problems.append(f"Check {field} against the file groups")
            if kind == "group-fold-change" and params.get("comparisons"):
                params["comparisons"] = ", ".join(" vs ".join(resolve(x.strip()) for x in pair.split(" vs "))
                                                   for pair in params["comparisons"].split(","))
                for pair in params["comparisons"].split(","):
                    labels = pair.strip().split(" vs ")
                    if len(labels) != 2 or any(label not in groups for label in labels):
                        problems.append("Check fold-change comparisons against file groups")
                        break
        if problems:
            if mapping.get("help") and (grouped or kind == "deg-analysis"):
                problems.append(mapping["help"])
            node["sample_block"] = ". ".join(problems)
            notes.append(f"{node['id']} blocked: {node['sample_block']}")
        else:
            notes.append(f"{node['id']} uses {len(mapping['columns'])} manifest columns")
    return notes
