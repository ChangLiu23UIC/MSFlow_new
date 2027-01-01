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

Figure 2. A, volcano plot of protein abundance between drug- and DMSO-treated cells. B, hierarchical clustering of the regulated proteins. C, expression of EED in patient tumours shown as violin plots.

Figure 3. Western blot of EED in the lysates of the indicated cell lines.

## References

1. A paper about PCA, heatmaps and Venn diagrams.
"""


def reply(*entries, **other):
    base = {"evidence": "", "id": "", "needs": [], "comparison": None, "test": None,
            "multiple_testing": None, "alpha": None, "fold_change_min": None, "reported_in": None}
    return {"processing": other.get("processing", {}), "conditions": other.get("conditions", []),
            "comparisons": other.get("comparisons", []), "analyses": [{**base, **e} for e in entries]}


PANELS = {"panels": [
    {"panel": "A", "shows": "Volcano plot of abundance", "plot": "volcano_plot", "data": "mass_spectrometry"},
    {"panel": "B", "shows": "Clustering of regulated proteins", "plot": "heatmap", "data": "mass_spectrometry"},
    {"panel": "C", "shows": "EED in patient tumours", "plot": "violin_plot", "data": "other_omics"},
    {"panel": "D", "shows": "A PCA nobody drew", "plot": "pca", "data": "mass_spectrometry"},   # the legend never says PCA
    {"panel": "E", "shows": "bad", "plot": "pie", "data": "mass_spectrometry"},                 # not a known plot
]}
BLOT = {"panels": [{"panel": "", "shows": "A western blot", "plot": "blot_or_microscopy", "data": "mass_spectrometry"}]}


def test_figures_are_found_under_images_and_read_one_by_one():
    text = PAPER.replace("Figure 3. Western blot of EED in the lysates of the indicated cell lines.", "![](images/x.jpg)  \nFig. 3 Western blot of EED in the lysates of the indicated cell lines.")
    assert [label for label, _ in analyses.figures(text)] == ["Fig. 2", "Fig. 3"]
    assert analyses.figures("As shown in Fig. 2\n\nFig. 2 too short") == []

    replies = iter([json.dumps(PANELS), "not json"])
    read_, failed = analyses.read_figures(text, lambda messages, schema: next(replies))
    assert [f["figure"] for f in read_] == ["Fig. 2"] and failed == ["Fig. 3: the model's answer could not be used"]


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
        processing={"software": "MaxQuant", "normalization": "vsn", "log_transform": "null", "filters": ["reverse hits", "", "Protein and peptide false discovery rates (FDRs) (set to 1%)", "1% FDR"]},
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

    def ask(messages, schema=None):
        asked.append(messages)
        if schema is analyses.FIGURE_SCHEMA:
            return json.dumps(PANELS if "volcano" in messages[1]["content"] else BLOT)
        return json.dumps(reply({"type": "differential_abundance", "id": "t", "test": "limma"}))
    found = analyses.read(PAPER, ask=ask)
    assert len(asked) == 3 and "normalised by vsn" in asked[0][1]["content"]       # the paper, then one call per figure
    assert asked[1][1]["content"].startswith("Fig. 2. A, volcano plot")
    # The mass spec panels became analyses; the violin plot of patient RNA and the blot did not.
    assert [(a["id"], a["needs"], a.get("figures")) for a in found["analyses"]] == [
        ("differential", ["processing"], None), ("volcano", ["differential"], ["Fig. 2a"]), ("heatmap", ["processing"], ["Fig. 2b"])]
    assert [(p["panel"], p["plot"], p["data"]) for p in found["figures"][0]["panels"]] == [
        ("a", "volcano_plot", "mass_spectrometry"), ("b", "heatmap", "mass_spectrometry"),
        ("c", "violin_plot", "other_omics"), ("d", "other", "mass_spectrometry")]
    assert found["figures"][1] == {"figure": "Fig. 3", "panels": [
        {"panel": "", "shows": "A western blot", "plot": "blot_or_microscopy", "data": "lab_assay"}]}

    with pytest.raises(analyses.AnalysesError, match="cut off"):
        analyses.read(PAPER, ask=lambda messages, schema=None: '{"processing": {"softw')
    with pytest.raises(analyses.AnalysesError, match="data analysis"):
        analyses.read("# A Paper\n\nNothing relevant.", ask=ask)


def test_the_graph_model_is_not_shown_the_evidence_quotes():
    shown = dag.spec_for_model({"analyses": [{"id": "volcano", "type": "volcano_plot", "evidence": "a long quote"}]})
    assert "volcano_plot" in shown and "a long quote" not in shown


def test_conditions_and_comparisons_need_an_analysis_that_uses_them():
    design = {"conditions": {"wt": "wild type", "mut": "mutant"},
              "comparisons": [{"id": "mut_vs_wt", "numerator": "mut", "denominator": "wt"}]}
    found = {**design, "analyses": None, "dropped": []}
    analyses.drop_unused_design(found)                 # identification only: the groups are from other experiments
    assert found["conditions"] is None and found["comparisons"] is None and len(found["dropped"]) == 2

    found = {**design, "analyses": [{"id": "heatmap", "type": "heatmap"}], "dropped": []}
    analyses.drop_unused_design(found)                 # groups are shown, but nothing was tested
    assert found["conditions"] == design["conditions"] and found["comparisons"] is None

    found = {**design, "analyses": [{"id": "differential", "type": "differential_abundance"}], "dropped": []}
    analyses.drop_unused_design(found)
    assert found["conditions"] and found["comparisons"] and not found["dropped"]


def test_a_legend_whose_panels_are_on_their_own_lines_is_read_whole():
    # Cell Press: the caption line is only the figure's title; each panel's text follows as a paragraph of its own.
    text = ("![](images/x.jpg)  \nFigure 4. The autophagic intake of the polyQ is a p62-mediated process\n\n"
            "(A) Experiment workflow: vesicles extracted from co-transfected HEK293.\n\n"
            "(B and C) Fluorescence vesicle sorting.\n\n"
            "(D–F) Label-free quantitative mass spectrometry analyses of the sorted vesicles.\n\n"
            "of the vesicle interior volume, indicating inefficient uptake (Figures 3D–3G).\n\n"
            "(G) is not part of the legend: the running text came between.\n\n"
            "Figure 5. Short title\n(A) Volcano plot of the proteins quantified in both conditions.\n")
    found = dict(analyses.figures(text))
    assert found["Fig. 4"].startswith("The autophagic intake") and "(B and C) Fluorescence" in found["Fig. 4"]
    assert found["Fig. 4"].endswith("mass spectrometry analyses of the sorted vesicles.")
    assert found["Fig. 5"] == "Short title (A) Volcano plot of the proteins quantified in both conditions."


BLOTS = """# A Paper

## Mass spectrometry and data analysis

Data analysis was performed in MaxQuant. Peptide signals were summarized into ratios for each protein, yielding a fold change value.

## Statistical analysis

All statistical analyses were performed using GraphPad Prism 8. For normally distributed data, one-way analysis of variance (ANOVA) was used.

Fig. 4. Degradation over time. (C) Western blot quantified by two-way ANOVA followed by Tukey\u2019s multiple comparison test.
"""


def test_a_test_named_for_blots_is_not_put_on_the_mass_spectrometry_data():
    """PXD038364: ANOVA and Tukey are for the blots; the proteomics has fold changes only."""
    wrong = {"type": "differential_abundance", "test": "one-way analysis of variance (ANOVA)",
             "multiple_testing": "Tukey\u2019s multiple comparison test", "alpha": 0.05}
    found = analyses.clean(reply(wrong), BLOTS, caption_backstop=False)
    entry = found["analyses"][0]
    assert "test" not in entry and "multiple_testing" not in entry and "alpha" not in entry
    assert entry["fold_change_only"] and any("other experiments" in d for d in found["dropped"])

    nothing = BLOTS.replace("summarized into ratios for each protein, yielding a fold change value", "summed")
    assert analyses.clean(reply(wrong), nothing, caption_backstop=False)["analyses"] is None

    kept = analyses.clean(reply({"type": "differential_abundance", "test": "limma"}), PAPER)["analyses"][0]
    assert kept["test"] == "limma" and "fold_change_only" not in kept
    plain = "## Statistics\n\nSignificance was assessed with a two-sided t-test."          # cannot be told: kept
    assert analyses.clean(reply({"type": "differential_abundance", "test": "t-test"}), plain)["analyses"][0]["test"] == "t-test"
    both = BLOTS.replace("one-way analysis of variance (ANOVA) was used", "ANOVA was used for blots and for protein abundance")
    assert "test" in analyses.clean(reply(wrong), both, caption_backstop=False)["analyses"][0]

    other = analyses.clean(reply({**wrong, "type": "identification_summary"}), BLOTS + "\nProteins were identified.", caption_backstop=False)
    assert "test" not in other["analyses"][0]                      # on any kind of analysis

    volcano = analyses.clean(reply(wrong, {"type": "volcano_plot"}), BLOTS + "\nFig. 5. Volcano plot of the pull-down.", caption_backstop=False)
    assert "fold_change_only" not in volcano["analyses"][0] and volcano["analyses"][1]["needs"] == ["differential"]

    asked = []
    real = dag.Builder
    try:
        dag.Builder = lambda *a, **k: asked.append(k) or real(*a, **k)
        dag.build({"analyses": found["analyses"]}, dag.load(dag.config.skills_dir()), ask=lambda messages, tools: {"content": "", "tool_calls": []})
    finally:
        dag.Builder = real
    assert asked[0]["no_test"] is True


def test_a_bar_plot_the_model_calls_mass_spectrometry_needs_the_paper_to_say_so():
    paper = ("# Results\n\nOnly Cys66 was identified as the SNO-site according to the LC-MS/MS analysis (Fig. 2a).\n\n"
             "HG and oxLDL raised the level of iNOS in the cells (Fig. 6a).\n\n"
             "Fig. 2 Cys66 carries the modification. a The site found in GNAI2. b Amounts of GNAI2 in each group of cells.\n\n"
             "Fig. 6 iNOS is responsible for the effect. a HG + oxLDL increases the level of iNOS. n = 5 cell samples.\n\n"
             "# Methods\n\nStatistical analysis. Unpaired Student’s t-test was used, otherwise Mann–Whitney test was used. "
             "Differences were considered\n\nstatistically significant. Analyses were performed with GraphPad Prism 8.0.\n")
    reply = json.dumps({"panels": [{"panel": "a", "shows": "levels", "plot": "bar_plot", "data": "mass_spectrometry"}]})
    read_, _ = analyses.read_figures(paper, lambda messages, schema=None: reply)
    assert {f["figure"]: f["panels"][0]["data"] for f in read_} == {"Fig. 2": "mass_spectrometry", "Fig. 6": "lab_assay"}
    # the dash in "Mann–Whitney" is matched, and a paragraph cut by a page break is read with its next part
    assert analyses.test_is_elsewhere("Mann–Whitney test", paper)
