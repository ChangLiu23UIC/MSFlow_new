"""Select enrichment inputs only from a reported method or an explicit spec edit."""
import re


def infer(quote):
    text = " ".join(quote.casefold().split())
    if not re.search(r"enrich|over.representation|\bgsea\b|\bfgsea\b|\bgseapreranked\b", text):
        return {}
    if re.search(r"\b(?:gsea|fgsea|gseapreranked)\b|ranked gene list", text):
        if re.search(r"\bt.statistic\b", text):
            return {"selection": "gsea", "rank_by": "t"}
        return {"selection": "gsea"}
    significant = re.search(r"significantly (?:changed|regulated|different|up|down)|significant (?:proteins|genes|deg)|adjusted p|\bfdr\b", text)
    if re.search(r"\b(?:log|log2|log₂|lfc)", text):
        return {}
    threshold = re.search(r"(?:absolute |at least )?(?:fold[ -]change|fc)\s*(?:>=|≥|of at least)\s*(\d+(?:\.\d+)?)\b", text)
    if threshold and not significant and float(threshold[1]) > 1 and not re.search(r"\b(upregulated|increased|downregulated|decreased)\b", text):
        return {"selection": "fold_change", "fold_threshold": threshold[1]}
    if significant and not threshold and not re.search("fold[ -]change", text):
        return {"selection": "significance"}
    if re.search(r"(?:author.defined|curated|supplementary|predefined) (?:protein|gene) list", text):
        return {"selection": "author_list"}
    return {}


def route(workflow, spec, skills):
    methods = [a for a in spec.get("analyses") or [] if a.get("type") == "pathway_enrichment"]
    notes = []
    for node in workflow["nodes"]:
        if node["skill"] not in {"gsea", "pathway-enrichment"} or not methods:
            continue
        choices = methods if len(methods) == 1 else [a for a in methods if a.get("id") == node.get("covers")]
        method = choices[0] if len(choices) == 1 else {}
        mode = method.get("selection")
        if mode not in {"gsea", "significance", "author_list", "fold_change"}:
            node["enrichment_block"] = "Confirm enrichment selection in the paper spec before execution."
            continue
        node.pop("enrichment_block", None)
        target = "gsea" if mode == "gsea" else "pathway-enrichment"
        if target not in skills:
            node["enrichment_block"] = "Required enrichment skill unavailable"
            continue
        params = node.setdefault("parameters", {})
        if node["skill"] != target:
            node.update(skill=target, title="Ranked gene set enrichment" if target == "gsea" else "Pathway enrichment")
            params = node["parameters"] = {}
        if mode == "gsea":
            params["method"] = method.get("method", "prerank")
            for key in ("rank_by", "rank_column", "enrichr_library"):
                if method.get(key):
                    params[key] = method[key]
        else:
            params["selection"] = mode
            params.pop("fold_threshold", None)
            if mode == "fold_change" and method.get("fold_threshold"):
                params["fold_threshold"] = str(method["fold_threshold"])
            for key in ("gene_sets", "organism"):
                if method.get(key):
                    params[key] = method[key]
        notes.append(f"{node['id']} uses {mode} enrichment selection")
    return notes
