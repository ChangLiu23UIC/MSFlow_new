"""Scoring a built spec against a hand-made answer key (Test_papers/*.answer.yaml)."""

import score

ANSWER = {
    "paper": {"accession": "PXD043814"},
    "experiment_type": "discovery",
    "organism": "Homo sapiens",
    "design": {"quant_strategy": "SILAC", "groups": {"control": "vehicle", "furoxan_12": "cpd 12"}},
    "methods": {"instrument": "Q-Exactive", "acquisition": "DDA", "search_engine": "MaxQuant 1.3.0.5",
                "enzyme": "Trypsin/P", "missed_cleavages": 2, "fdr": "1%",
                "precursor_tolerance": "7 ppm", "fragment_tolerance": "0.5 Da"},
    "analyses": {"required": ["deg", "venn", "ppi_network"],
                 "arguable": ["pathway_enrichment", "id_summary"],
                 "absent": ["pca", "umap", "clustering", "correlation", "abundance_comparison"]},
}


def _spec(analyses, **method):
    m = {"search_engine": "MaxQuant", "acquisition": "DDA", "enzyme": "Trypsin/P",
         "fdr": "0.01", "precursor_tolerance": "7", "fragment_tolerance": "0.5",
         "missed_cleavages": "2"}
    m.update(method)
    return {
        "experiment_type": "discovery",
        "meta": {"source": {"repository": {"accession": "PXD043814"}}},
        "inputs": {"fasta": {"organism": "Homo sapiens"}},
        "experimental_design": {"quant_strategy": "SILAC", "instrument": "Q-Exactive",
                                "acquisition": "DDA", "groups": {"control": {}, "compound_12": {}}},
        "analysis_plan": {"steps": [{"analysis": a} for a in analyses]},
        "verification": {"original_method": m},
    }


def test_required_analyses_count_as_hits_and_absent_ones_as_false_alarms():
    r = score.score(_spec(["venn", "abundance_comparison", "ppi_network"]), ANSWER)
    assert r["analyses"]["hit"] == ["ppi_network", "venn"]
    assert r["analyses"]["missed"] == ["deg"]
    assert r["analyses"]["false"] == ["abundance_comparison"]


def test_arguable_analyses_are_neither_hits_nor_false_alarms():
    r = score.score(_spec(["deg", "venn", "ppi_network", "pathway_enrichment"]), ANSWER)
    assert r["analyses"]["false"] == []
    assert r["analyses"]["missed"] == []
    assert r["analyses"]["ignored"] == ["pathway_enrichment"]


def test_method_fields_match_on_the_number_or_the_leading_word_not_the_exact_string():
    """'MaxQuant 1.3.0.5' vs 'MaxQuant', '7 ppm' vs '7', '1%' vs '0.01' are all the same fact."""
    r = score.score(_spec(["deg"]), ANSWER)
    assert r["methods"]["missed"] == []
    assert r["methods"]["hit"] >= 8


def test_a_wrong_method_value_is_reported_with_both_sides():
    r = score.score(_spec(["deg"], search_engine="FragPipe"), ANSWER)
    assert ("search_engine", "FragPipe", "MaxQuant 1.3.0.5") in r["methods"]["missed"]


def test_null_method_fields_are_misses():
    r = score.score(_spec(["deg"], enzyme=None), ANSWER)
    assert any(f == "enzyme" for f, *_ in r["methods"]["missed"])


def test_structural_fields_are_compared_directly():
    r = score.score(_spec(["deg"]), ANSWER)
    assert r["organism"] is True
    assert r["accession"] is True
    assert r["experiment_type"] is True
    assert r["quant_strategy"] is True


def test_groups_are_shown_for_a_human_not_scored():
    """'compound_12' and 'furoxan_12' are the same group; no string rule knows that."""
    r = score.score(_spec(["deg"]), ANSWER)
    assert r["groups"] == {"got": ["control", "compound_12"], "want": ["control", "furoxan_12"]}
    assert "groups control, compound_12" in score.summary_line("t", r)


def test_the_summary_line_is_one_readable_row():
    line = score.summary_line("test_1", score.score(_spec(["venn", "abundance_comparison"]), ANSWER))
    assert line.startswith("test_1")
    assert "analyses 1/3" in line
    assert "+1 false" in line
