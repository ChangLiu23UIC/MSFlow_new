"""The DAG builder, without a model: the tools' checks, and the loop driven by a script."""

import json

import yaml

from msflow import config, dag, skills


def _skills():
    return skills.load(config.skills_dir())


def test_skills_load_and_know_what_can_run():
    found = _skills()
    assert "proteomics-common" not in found          # helper code, not a step
    assert found["deg-analysis"].runnable
    assert found["mzml-database-search"].runnable    # drives FragPipe
    assert found["download-pride-files"].runnable and found["tmt-reporter-quant"].runnable
    assert not found["filter-table"].runnable        # no script
    assert found["deg-analysis"].parameter("input").required


def test_add_node_rejects_what_cannot_run():
    b = dag.Builder(_skills())
    assert "unknown skill" in b.add_node(id="x", skill="nope", parameters={})
    assert "required parameter 'accession'" in b.add_node(id="get", skill="download-pride-files", parameters={})
    assert "not a parameter" in b.add_node(
        id="deg", skill="deg-analysis",
        parameters={"input": "m.csv", "output_dir": "deg", "group1_samples": "a", "group2_samples": "b", "alpha": "0.05"})
    assert "must be one of" in b.add_node(
        id="deg", skill="deg-analysis",
        parameters={"input": "m.csv", "output_dir": "deg", "group1_samples": "a", "group2_samples": "b", "method": "anova"})
    assert not b.nodes and b.rejected == 0           # direct calls are not counted; `call` counts
    assert b.call("add_node", '{"id": "Bad Id", "skill": "venn-diagram"}').startswith("Error")
    assert b.call("add_node", "{not json").startswith("Error")
    assert b.rejected == 2


def _three_nodes():
    b = dag.Builder(_skills())
    assert b.add_node(id="fasta", skill="download-fasta", parameters={"organism": "Homo sapiens"}).startswith("Added")
    assert b.add_node(id="decoys", skill="add-reverse-decoys", parameters={"input_fasta": "fasta/x.fasta"}).startswith("Added")
    assert b.add_node(id="venn", skill="venn-diagram",
                      parameters={"set1": "a.txt", "set2": "b.txt", "output": "venn/v.png"}).startswith("Added")
    return b


def test_add_edge_checks_files_and_cycles():
    b = _three_nodes()
    assert b.add_edge("fasta", "decoys", "*.fasta").startswith("Edge")
    assert "already exists" in b.add_edge("fasta", "decoys")
    assert "reads no files" in b.add_edge("venn", "fasta")
    assert "A step is missing" in b.add_edge("venn", "decoys")       # a picture cannot feed a FASTA step
    assert "is not a node" in b.add_edge("decoys", "ghost")
    b.add_node(id="filter", skill="contaminant-filter", parameters={"input": "a.csv", "output": "b.csv"})
    b.add_node(id="log2", skill="log2-transform", parameters={"input": "b.csv", "output": "c.csv"})
    assert b.add_edge("filter", "log2").startswith("Edge")
    assert "cycle" in b.add_edge("log2", "filter")


def test_file_paths_need_not_be_given():
    b = dag.Builder(_skills())                       # the run sets them, so a step may leave them out
    assert b.add_node(id="venn", skill="venn-diagram", parameters={}).startswith("Added")
    assert b.add_node(id="search", skill="mzml-database-search", parameters={"quantification": "lfq"}).startswith("Added")


def test_finish_needs_every_node_connected():
    b = _three_nodes()
    b.add_edge("fasta", "decoys")
    assert "node 'venn' has no edges" in b.finish_workflow()
    assert not b.finished


def test_finish_needs_the_search_fed_both_spectra_and_a_database():
    b = dag.Builder(_skills())
    b.add_node(id="fasta", skill="download-fasta", parameters={"organism": "Homo sapiens"})
    b.add_node(id="decoys", skill="add-reverse-decoys", parameters={})
    b.add_node(id="convert", skill="raw-to-mzml", parameters={})
    assert b.add_node(id="search", skill="mzml-database-search", parameters={}).startswith("Added")
    b.add_edge("fasta", "decoys")
    b.add_edge("convert", "search")
    # Every node has an edge, but the decoy database goes nowhere and the search has no database.
    answer = b.finish_workflow()
    assert "node 'search' reads a sequence database but no edge gives it one" in answer
    assert "add an edge from 'decoys' to 'search'" in answer and not b.finished
    b.add_edge("decoys", "search")
    assert b.finish_workflow().startswith("Workflow accepted")


def test_a_missing_kind_is_only_asked_for_when_some_step_writes_it():
    b = dag.Builder(_skills())
    b.add_node(id="convert", skill="raw-to-mzml", parameters={})
    b.add_node(id="search", skill="mzml-database-search", parameters={})
    assert b.add_edge("convert", "search").startswith("Edge")
    assert b.problems() == []        # no step makes a database, so the file is taken as given


def _script(*calls):
    """A stand-in model that makes the given tool calls, one per reply, then sums up."""
    queue = list(calls)

    def ask(messages, tools):
        if not queue:
            return {"content": "Done."}
        name, args = queue.pop(0)
        return {"content": "", "tool_calls": [{"id": f"c{len(queue)}", "function": {"name": name, "arguments": json.dumps(args)}}]}
    return ask


def test_build_runs_the_loop_to_an_accepted_graph():
    seen = []
    result = dag.build({"paper": {"title": "t"}}, _skills(), on_change=seen.append, ask=_script(
        ("set_workflow_metadata", {"title": "Demo", "description": "d"}),
        ("add_node", {"id": "fasta", "skill": "download-fasta", "title": "Get FASTA", "parameters": {"organism": "Homo sapiens"}}),
        ("add_node", {"id": "decoys", "skill": "no-such-skill", "title": "x", "parameters": {}}),
        ("add_node", {"id": "decoys", "skill": "add-reverse-decoys", "title": "Add decoys", "parameters": {"input_fasta": "fasta/x.fasta"}}),
        ("add_edge", {"source": "fasta", "target": "decoys", "label": "*.fasta"}),
        ("finish_workflow", {}),
    ))
    assert result["ok"] and result["summary"] == "Done."
    assert (result["calls"], result["rejected"]) == (6, 1)
    assert [n["id"] for n in result["workflow"]["nodes"]] == ["fasta", "decoys"]
    assert len(seen) == 5                             # one snapshot per accepted call


def test_build_reports_a_model_that_stops_early():
    result = dag.build({}, _skills(), ask=_script(
        ("set_workflow_metadata", {"title": "Demo", "description": "d"}),
        ("add_node", {"id": "fasta", "skill": "download-fasta", "title": "Get FASTA", "parameters": {}}),
        ("add_node", {"id": "decoys", "skill": "add-reverse-decoys", "title": "Add decoys", "parameters": {}}),
    ))
    assert not result["ok"]
    assert result["problems"][0].startswith("the model stopped")
    assert "node 'fasta' has no edges" in result["problems"]


def test_build_survives_a_stuck_or_broken_model():
    bad = ("add_node", {"id": "x", "skill": "nope", "parameters": {}})
    result = dag.build({}, _skills(), ask=_script(*[bad] * 20))
    assert not result["ok"] and "rejected calls in a row" in result["problems"][0]
    assert result["calls"] == dag.MAX_REJECTED_IN_A_ROW

    def broken(messages, tools):
        raise RuntimeError("The DAG model answered 500")
    result = dag.build({}, _skills(), ask=broken)
    assert not result["ok"] and "could not be used" in result["problems"][0]


def test_the_model_is_not_shown_sources_or_claims():
    spec = yaml.safe_load((config.ROOT / "templates" / "paper-spec.PXD043814.yaml").read_text(encoding="utf-8"))
    shown = yaml.safe_load(dag.spec_for_model(spec))
    assert "analyses" in shown and "missing" in shown
    assert not {"sources", "conflicts", "claims"} & set(shown)


def test_a_spec_with_no_analyses_gets_no_analysis_steps():
    seen = {}

    def ask(messages, tools):
        seen.setdefault("system", messages[0]["content"])
        seen.setdefault("user", messages[1]["content"])
        return _script(
            ("set_workflow_metadata", {"title": "Demo", "description": "d"}),
            ("add_node", {"id": "deg", "skill": "deg-analysis", "title": "Test", "parameters": {"group1_samples": "c1", "group2_samples": "c2"}}),
            ("add_node", {"id": "fasta", "skill": "download-fasta", "title": "Get FASTA", "parameters": {"organism": "ecoli"}}),
        )(messages, tools)

    spec = {"design": {"conditions": {"c1": "wild type", "c2": "mutant"}}, "analyses": None}
    result = dag.build(spec, _skills(), ask=ask)
    assert "## deg-analysis" not in seen["system"] and "## mzml-database-search" in seen["system"]
    assert "lists no analyses" in seen["user"]

    b = dag.Builder(_skills(), data_only=True)
    assert "is an analysis step" in b.add_node(id="deg", skill="deg-analysis", parameters={"group1_samples": "a", "group2_samples": "b"})
    assert b.add_node(id="count", skill="id-count-summary", parameters={}).startswith("Added")
    assert dag.DATA_SKILLS <= set(_skills())           # every name in the list is a real skill

    with_analyses = {"analyses": [{"id": "differential", "type": "differential_abundance"}]}
    seen.clear()
    dag.build(with_analyses, _skills(), ask=ask)
    assert "## deg-analysis" in seen["system"] and "lists no analyses" not in seen["user"]


def test_no_test_step_when_the_paper_ran_none():
    """An enrichment or a plot does not bring a differential test with it (PXD038364: limma on 1 v 1)."""
    b = dag.Builder(_skills(), no_test=True)
    for skill in ("limma-differential-expression", "deg-analysis", "statistical-testing"):
        assert "did not run one" in b.add_node(id="test", skill=skill, parameters={})
    assert not b.nodes and dag.TEST_SKILLS <= set(_skills())
    assert "did not run one" not in b.add_node(id="ratio", skill="group-fold-change", parameters={})
    assert "did not run one" not in dag.Builder(_skills()).add_node(id="test", skill="deg-analysis", parameters={})

    made = []
    real = dag.Builder
    try:
        dag.Builder = lambda *a, **k: made.append(k) or real(*a, **k)
        ask = lambda messages, tools: {"content": "", "tool_calls": []}
        dag.build({"analyses": [{"id": "enrichment", "type": "pathway_enrichment"}]}, _skills(), ask=ask)
        dag.build({"analyses": [{"id": "differential", "type": "differential_abundance"}]}, _skills(), ask=ask)
    finally:
        dag.Builder = real
    assert [k["no_test"] for k in made] == [True, False]


def test_search_settings_come_from_the_spec_not_from_the_model():
    spec = {"design": {"quantification": {"strategy": "LFQ", "plex": None}},
            "search": {"mode": "DIA", "enzyme": "Trypsin", "missed_cleavages": 2,
                       "precursor_tolerance": {"value": 20, "unit": "ppm"},
                       "fixed_modifications": [{"name": "Carbamidomethyl", "site": "C"}],
                       "variable_modifications": [{"name": "Oxidation", "site": "M"},
                                                  {"name": "Acetyl", "position": "Protein N-term"}],
                       "fdr": {"psm": 0.01}},
            "sources": {"search.missed_cleavages": "default", "search.precursor_tolerance.value": "default",
                        "search.fdr.psm": "default", "search.enzyme": "pride_protocol"}}
    workflow = {"nodes": [{"id": "s", "skill": "mzml-database-search",
                           "parameters": {"variable_mods": "Carbamidomethyl:UNIMOD:4;max:1", "fasta_db": "db",
                                          "precursor_tolerance": "20ppm"}},
                          {"id": "c", "skill": "raw-to-mzml", "parameters": {"vendor": "auto"}}]}
    dag.apply_search_settings(workflow, spec)
    assert workflow["nodes"][0]["parameters"] == {
        "fasta_db": "db", "search_type": "dia", "quantification": "lfq", "enzyme": "Trypsin",
        "fixed_mods": "Carbamidomethyl (C)", "variable_mods": "Oxidation (M), Acetyl (Protein N-term)"}
    assert workflow["nodes"][1]["parameters"] == {"vendor": "auto"}
    assert dag.search_settings({"design": {"quantification": {"strategy": "TMT", "plex": 6}}}) == {"quantification": "tmt6"}
    assert dag.search_settings({}) == {}


TWO_SPECIES = {"database": {"proteomes": [{"organism": "Homo sapiens", "reviewed_only": True},
                                          {"organism": "Mus musculus", "reviewed_only": True}]},
               "analyses": [{"id": "differential", "type": "differential_abundance"}]}


def _drawn_for_two_species():
    """The graph Gemma drew for PXD044261: a database and a search per species, joined by a merge."""
    node = lambda id, skill, **p: ("add_node", {"id": id, "skill": skill, "title": id, "parameters": p})   # noqa: E731
    edge = lambda a, b: ("add_edge", {"source": a, "target": b})                                            # noqa: E731
    return _script(
        ("set_workflow_metadata", {"title": "Demo", "description": "d"}),
        node("get", "download-pride-files", accession="PXD044261"),
        node("human-db", "download-fasta", organism="Homo sapiens", reviewed_only="true"),
        node("mouse-db", "download-fasta", organism="Mus musculus", reviewed_only="true"),
        node("convert", "raw-to-mzml"), node("decoys", "add-reverse-decoys"),
        node("search-human", "mzml-database-search"), node("search-mouse", "mzml-database-search"),
        node("merge", "merge-tables", inputs="search-human,search-mouse", output="merge/m.csv"),
        node("deg", "deg-analysis", group1_samples="c2", group2_samples="c4"),
        edge("get", "convert"), edge("human-db", "decoys"), edge("mouse-db", "search-mouse"),
        edge("convert", "search-human"), edge("convert", "search-mouse"),
        edge("search-human", "merge"), edge("search-mouse", "merge"), edge("merge", "deg"),
        edge("decoys", "search-human"), edge("decoys", "search-mouse"),
        ("finish_workflow", {}),
    )


def test_several_species_get_one_database_and_one_search():
    result = dag.build(TWO_SPECIES, _skills(), ask=_drawn_for_two_species())
    wf = result["workflow"]
    assert result["ok"] and result["problems"] == []
    assert [n["id"] for n in wf["nodes"]] == ["get", "human-db", "convert", "decoys", "search-human", "deg"]
    assert sorted((e["source"], e["target"]) for e in wf["edges"]) == [
        ("convert", "search-human"), ("decoys", "search-human"), ("get", "convert"),
        ("human-db", "decoys"), ("search-human", "deg")]
    database = wf["nodes"][1]
    assert database["parameters"]["organism"] == "Homo sapiens, Mus musculus"
    assert database["parameters"]["reviewed_only"] == "true"
    assert "Homo sapiens" not in database["title"] or "Mus musculus" in database["title"]
    assert "Human" not in wf["nodes"][4]["title"]
    assert len(result["adjusted"]) >= 3               # what code changed is said


def test_the_database_step_takes_its_organism_from_the_spec():
    wf = {"nodes": [{"id": "db", "skill": "download-fasta", "title": "db", "parameters": {"organism": "mouse", "include_isoforms": "true"}}],
          "edges": []}
    dag.tidy(wf, {"database": {"proteomes": [{"organism": "Homo sapiens", "reviewed_only": False}]}}, _skills())
    assert wf["nodes"][0]["parameters"] == {"organism": "Homo sapiens", "include_isoforms": "true", "reviewed_only": "false"}
    by_url = {"nodes": [{"id": "db", "skill": "download-fasta", "title": "db", "parameters": {"source": "url", "url": "https://x"}}], "edges": []}
    dag.tidy(by_url, TWO_SPECIES, _skills())
    assert "organism" not in by_url["nodes"][0]["parameters"]      # a database given by address is left alone


def test_a_graph_that_needs_no_tidying_is_left_alone():
    wf = {"nodes": [{"id": "a", "skill": "contaminant-filter", "title": "a", "parameters": {}},
                    {"id": "b", "skill": "contaminant-filter", "title": "b", "parameters": {}},
                    {"id": "m", "skill": "merge-tables", "title": "m", "parameters": {}}],
          "edges": [{"source": "a", "target": "m", "label": None}, {"source": "b", "target": "m", "label": None}]}
    before = json.dumps(wf)
    assert dag.tidy(wf, {}, _skills()) == [] and json.dumps(wf) == before   # two analysis steps and a real merge stay


def test_only_the_skills_a_spec_calls_for_are_described_in_full():
    found = _skills()
    spec = {"analyses": [{"type": "differential_abundance", "id": "differential", "test": "limma moderated t-test",
                          "multiple_testing": "Benjamini-Hochberg", "evidence": "survival was not analysed"},
                         {"type": "volcano_plot", "id": "volcano"}],
            "processing": {"imputation": "down-shifted normal distribution", "normalization": "median"}}
    full = dag.in_full(spec, found)
    assert {"mzml-database-search", "impute-missing-values", "limma-differential-expression", "deg-volcano-plot"} <= full
    assert "survival-analysis" not in full and "thermal-profiling" not in full    # the quote is not read for words
    text = skills.describe(found, brief=set(found) - full)
    assert "## limma-differential-expression" in text and "## thermal-profiling" not in text
    assert "- thermal-profiling: " in text                      # still named, in one line
    assert len(text) < 45000 < len(skills.describe(found))      # all in full no longer fits a small model
    for names in list(dag.SKILLS_FOR_TYPE.values()) + list(dag.SKILLS_FOR_WORDS.values()):
        assert set(names) <= set(found), names                  # every skill the tables name exists


def test_build_groups_from_filenames_without_model_group_dict():
    from msflow.samples import manifest, ground_conditions
    names = ["mouse_trt1.raw", "mouse_ctrl1.raw", "mouse_ctrl2.raw", "mouse_trt2.raw"]
    mapping = ground_conditions(manifest(names, []), {"a": "control", "b": "treated"},
                                "LC-MS compared control and treated samples.")
    spec = {"dataset": {"sample_manifest": mapping},
            "analyses": [{"type": "differential_abundance"}],
            "design": {"conditions": {"c1": "knockdown"}, "comparisons": []}}
    assert "knockdown" not in dag.spec_for_model(spec)
    result = dag.build(spec, _skills(), ask=_script(
        ("add_node", {"id": "norm", "skill": "normalize-matrix", "title": "Normalize", "parameters": {}}),
        ("add_node", {"id": "test", "skill": "statistical-testing", "title": "Test", "parameters": {}}),
        ("add_edge", {"source": "norm", "target": "test"}),
        ("finish_workflow", {})))
    assert result["ok"], result
    norm, test = result["workflow"]["nodes"]
    assert "sample_block" not in test
    assert norm["parameters"]["sample_columns"].split(",") == [n[:-4] for n in names]
    assert json.loads(test["parameters"]["group_dict"]) == {
        "control": ["mouse_ctrl1", "mouse_ctrl2"], "treated": ["mouse_trt1", "mouse_trt2"]}
    assert test["parameters"]["control_group"] == "control"


def test_pxd038364_distinct_experiments_and_no_pooled_test():
    from msflow import sample_plan
    rows = [{"file": f"{prefix}_{sample}.raw", "species": "Homo sapiens",
             "condition": "phenotype=" + label}
            for prefix, sample, label in [("FL1109_MSQ1657", "S1", "WT BiFC"),
                                          ("FL1109_MSQ1657", "S2", "deltaGG control"),
                                          ("QE1176_MSQ1742", "Synuclein", "WT BiFC"),
                                          ("QE1176_MSQ1742", "GFP", "GFP control")]]
    spec = {"dataset": {"sample_manifest": {"rows": rows}}}
    node = {"skill": "statistical-testing", "id": "test", "parameters": {"group_dict": "c1:WT,c2:KO"}}
    sample_plan.bind([node], spec, _skills())
    assert len(json.loads(node["parameters"]["group_dict"])) == 4
    assert "experiment" in node["sample_block"]
    rows[2]["include"] = rows[3]["include"] = False
    sample_plan.bind([node], spec, _skills())
    assert "Insufficient" in node["sample_block"]
    assert len(json.loads(node["parameters"]["group_dict"])) == 2


def test_normalization_does_not_require_a_contrast():
    from msflow import sample_plan, samples
    spec = {"dataset": {"sample_manifest": samples.manifest(["A.raw", "B.raw"], [])}}
    norm = {"id": "norm", "skill": "normalize-matrix", "parameters": {"method": "median"}}
    test = {"id": "test", "skill": "statistical-testing", "parameters": {}}
    sample_plan.bind([norm, test], spec, _skills())
    assert norm["parameters"]["sample_columns"] == "A,B"
    assert "sample_block" not in norm and test["sample_block"]


def test_fold_change_only_uses_control():
    from msflow import sample_plan
    rows = [{"file": label + ".raw", "condition": label, "condition_source": "SDRF"}
            for label in ("treated", "control")]
    spec = {"dataset": {"sample_manifest": {"rows": rows}}, "analyses": [{"fold_change_only": True}]}
    fold = {"id": "fold", "skill": "group-fold-change", "parameters": {}}
    sample_plan.bind([fold], spec, _skills())
    assert fold["parameters"]["reference_group"] == "control"
