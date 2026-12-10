"""Step 4 without a model: what the model is shown, and what is kept of its answer."""

import json

import pytest

from msflow import analyses, dag

PAPER = """# A Paper

## Introduction

Kinases matter. Nothing here is about the data.

## Cell culture

Cells were grown in DMEM with 10% FCS.

## Proteomics data analysis

Raw files were searched with MaxQuant. Intensities were normalised by vsn and tested with limma.

## Results

Figure 2. A, volcano plot of protein abundance between drug- and DMSO-treated cells.

Figure 3. Western blot of EED.

## References

1. A paper about PCA, heatmaps and Venn diagrams.
"""


def reply(*entries, **other):
    base = {"evidence": "", "id": "", "needs": [], "comparison": None, "test": None,
            "multiple_testing": None, "alpha": None, "fold_change_min": None, "reported_in": None}
    return {"processing": other.get("processing", {}), "conditions": other.get("conditions", []),
            "comparisons": other.get("comparisons", []), "analyses": [{**base, **e} for e in entries]}


def test_excerpt_keeps_the_analysis_parts_and_stops_at_the_references():
    shown = analyses.excerpt(PAPER)
    assert "normalised by vsn" in shown and "## Proteomics data analysis" in shown
    assert "volcano plot of protein abundance" in shown
    assert "DMEM" not in shown and "Western blot" not in shown and "Kinases" not in shown
    assert "A paper about PCA" not in shown


def test_an_analysis_the_paper_never_names_is_dropped():
    found = analyses.clean(reply({"type": "differential_abundance", "id": "t", "test": "limma"},
                                 {"type": "pca", "id": "p"},                 # "PCA" is only in a reference's title
                                 {"type": "pathway_enrichment", "id": "e"}), PAPER)
    assert [a["type"] for a in found["analyses"]] == ["differential_abundance", "volcano_plot"]
    assert found["dropped"] == ["pca: the paper never uses the words for it",
                                "pathway_enrichment: the paper never uses the words for it"]


def test_caption_adds_the_plot_the_model_missed_and_the_test_it_implies():
    found = analyses.clean(reply(), PAPER)
    test, volcano = found["analyses"]
    assert (test["id"], test["type"], test["needs"]) == ("differential", "differential_abundance", ["processing"])
    assert "implied by the volcano plot" in test["note"]
    assert (volcano["id"], volcano["needs"], volcano["reported_in"]) == ("volcano", ["differential"], "Figure 2")
    assert "volcano plot of protein abundance" in volcano["evidence"] and "caption" in volcano["note"]


def test_ids_order_needs_and_values_are_put_right():
    found = analyses.clean(reply(
        {"type": "volcano_plot", "id": "Drug vs DMSO", "needs": ["TPP abundance"], "comparison": "Drug_vs_DMSO",
         "alpha": 0.05, "fold_change_min": 2.0, "reported_in": "Figure 2A"},
        {"type": "differential_abundance", "id": "TPP abundance", "needs": ["nonsense"], "comparison": "abundance",
         "test": "limma", "multiple_testing": "not stated", "alpha": 0},
        {"type": "volcano_plot", "id": "again"},
        processing={"software": "MaxQuant", "normalization": "vsn", "log_transform": "null", "filters": ["reverse hits", ""]},
        conditions=[{"id": "Drug", "description": "drug-treated"}, {"id": "DMSO", "description": "vehicle"}],
        comparisons=[{"id": "x", "numerator": "Drug", "denominator": "DMSO"}, {"id": "y", "numerator": "Drug", "denominator": "Drug"}],
    ), PAPER)
    assert found["analyses"] == [
        {"id": "differential", "type": "differential_abundance", "needs": ["processing"], "test": "limma"},
        {"id": "volcano", "type": "volcano_plot", "needs": ["differential"], "comparison": "drug_vs_dmso",
         "alpha": 0.05, "fold_change_min": 2, "reported_in": "Figure 2A"}]
    assert found["processing"] == {"software": "MaxQuant", "quantity": None, "normalization": "vsn",
                                   "log_transform": None, "imputation": None, "filters": ["reverse hits"]}
    assert found["conditions"] == {"drug": "drug-treated", "dmso": "vehicle"}
    assert found["comparisons"] == [{"id": "drug_vs_dmso", "numerator": "drug", "denominator": "dmso"}]


def test_read_asks_once_and_reports_an_answer_it_cannot_use():
    asked = []

    def ask(messages):
        asked.append(messages)
        return json.dumps(reply({"type": "differential_abundance", "id": "t"}))
    assert analyses.read(PAPER, ask=ask)["analyses"][0]["id"] == "differential"
    assert len(asked) == 1 and "normalised by vsn" in asked[0][1]["content"]

    with pytest.raises(analyses.AnalysesError, match="cut off"):
        analyses.read(PAPER, ask=lambda messages: '{"processing": {"softw')
    with pytest.raises(analyses.AnalysesError, match="data analysis"):
        analyses.read("# A Paper\n\nNothing relevant.", ask=ask)


def test_the_graph_model_is_not_shown_the_evidence_quotes():
    shown = dag.spec_for_model({"analyses": [{"id": "volcano", "type": "volcano_plot", "evidence": "a long quote"}]})
    assert "volcano_plot" in shown and "a long quote" not in shown
