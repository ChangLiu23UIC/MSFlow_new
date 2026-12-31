"""Quantitative state of each step's primary table, in dependency order."""

PRESERVE = {"contaminant-filter", "filter-valid-values", "filter-table", "annotate-proteins",
            "impute-missing-values", "zero-filling", "batch-correction"}


def enabled(v):
    return str(v).lower() in {"yes", "true", "1", "on"}


def propagate(workflow, ids, *, repair=False):
    nodes = {n["id"]: n for n in workflow["nodes"]}
    states, changes = {}, []
    for i in ids:
        node = nodes[i]
        kind = node["skill"]
        params = node.setdefault("parameters", {}) if repair else node.get("parameters", {})
        parents = [states[e["source"]] for e in workflow["edges"]
                   if e["target"] == i and e["source"] in states]
        known = {(p["scale"], p["normalized"]) for p in parents if p["scale"] != "unknown"}
        scale, normalized = next(iter(known)) if len(known) == 1 else ("unknown", None)
        errors = []
        def assign(name, expected):
            if name in params:
                actual = str(params[name]).lower()
                if (enabled(actual) != enabled(expected) if expected in ("true", "false") else actual != expected):
                    errors.append(f"{name} conflicts with upstream {scale} values")
            elif repair:
                params[name] = expected
                changes.append(f"{i} uses {name}={expected} from its input scale")
        if kind == "mzml-database-search":
            q = str(params.get("quantification") or "none").lower()
            if q == "lfq":
                scale, normalized = "raw", False
            elif q.startswith(("tmt", "itraq")):
                scale, normalized = "log2", True
            else:
                scale, normalized = "unknown", None
        elif kind == "log2-transform":
            if scale not in ("unknown", "raw"):
                errors.append(f"Cannot log2-transform {scale} values")
            if enabled(params.get("quantile_normalize")):
                if normalized:
                    errors.append("Input is already normalized")
                normalized = True
            scale = "log2"
        elif kind in ("normalize-matrix", "summarize-to-protein", "group-fold-change"):
            if len(known) > 1 or scale not in ("unknown", "raw", "log2"):
                errors.append("Expected a single intensity scale")
            if scale in ("raw", "log2"):
                if kind == "group-fold-change":
                    assign("input_scale", scale)
                else:
                    assign("log_space" if kind == "normalize-matrix" else "log2_input",
                           "true" if scale == "log2" else "false")
            if kind == "normalize-matrix" and params.get("method", "median") != "none":
                if normalized:
                    errors.append("Input is already normalized")
                normalized = True
                if params.get("method") == "zscore":
                    scale = "z-score"
                elif params.get("method") == "vsn":
                    scale = "vsn"
            if kind == "summarize-to-protein" and enabled(params.get("log2_output")):
                scale = "log2"
            if kind == "group-fold-change" and not enabled(params.get("collapse_only")) and (
                    params.get("comparisons") or params.get("reference_group")):
                scale, normalized = "fold change", None
        elif kind in ("deg-analysis", "statistical-testing", "limma-differential-expression"):
            if scale not in ("unknown", "log2"):
                errors.append(f"Expected log2 abundance, got {scale}. Check the paper before transforming.")
            scale, normalized = "differential results", None
        elif kind == "zscore-scaling":
            scale, normalized = "z-score", True
        elif kind in ("reference-normalization", "presence-absence"):
            if scale in ("raw", "log2"):
                assign("input_scale", scale)
            if kind == "reference-normalization":
                normalized = True
            else:
                scale, normalized = "presence/absence", None
        elif kind not in PRESERVE:
            scale, normalized = "unknown", None
        states[i] = dict(scale=scale, normalized=normalized, errors=errors)
    return states, changes
