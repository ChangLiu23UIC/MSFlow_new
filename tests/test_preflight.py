import pytest
from msflow import config, execute, preflight, skills


@pytest.fixture(scope="module")
def catalog():
    return skills.load(config.skills_dir())


def graph(kinds, links):
    return {"nodes": [dict(id=k, skill=k, parameters={}) for k in kinds],
            "edges": [dict(source=a, target=b) for a, b in links]}


def test_every_skill_has_report(catalog):
    workflow = graph(catalog, [])
    checks = preflight.check(workflow, catalog)
    assert set(checks) == set(catalog)
    for k, skill in catalog.items():
        assert checks[k]["outputs"] == skill.outputs
        if skill.runnable:
            assert all(p.name in checks[k]["inputs"] for p in skill.parameters
                       if execute.is_input(p.name) and p.required)
    assert not execute.is_input("input_scale")


def test_spectra_cannot_fill_database_port(catalog):
    a, b = "raw-to-mzml", "mzml-database-search"
    wf = graph([a,b], [(a,b)])
    report = preflight.check(wf, catalog)
    assert report[b]["inputs"]["mzml_input"]["sources"] == [a]
    assert "fasta_db" in report[b]["errors"][0]
    assert preflight.unused_expensive_steps(wf, report) == {a}


def test_paper_enzyme_matches_fragpipe_spelling(catalog):
    wf = graph(["mzml-database-search"], [])
    params = wf["nodes"][0]["parameters"]
    params["enzyme"] = "Trypsin"
    assert not preflight.check(wf, catalog)["mzml-database-search"]["errors"]
    params["enzyme"] = "invalid"
    assert "Invalid enzyme" in preflight.check(wf, catalog)["mzml-database-search"]["errors"][0]


def test_fold_change_not_significance_and_shared_branch(catalog):
    a,b,c,d = "mzml-database-search","group-fold-change","pathway-enrichment","normalize-matrix"
    wf = graph([a,b,c,d], [(a,b),(b,c),(a,d)])
    wf["nodes"][1]["parameters"]["group_dict"] = '{"a":["x"],"b":["y"]}'
    report = preflight.check(wf, catalog)
    assert "significant" in " ".join(report[c]["errors"])
    assert not report[d]["errors"]
    assert not preflight.unused_expensive_steps(wf, report)


def test_repair_heatmap_and_raw_only_dia(catalog):
    a,b,c,d,e,f = ("normalize-matrix","statistical-testing","deg-heatmap",
                   "download-pride-files","dia-quantification","spectral-library-build")
    wf = graph([a,b,c,d,e,f], [(a,b),(b,c),(d,e),(f,e)])
    wf["nodes"][3]["parameters"]["file_pattern"] = "*.raw"
    assert len(preflight.repair(wf,catalog,{"dataset":{"accession":"PXD038364"}})) == 3
    assert not preflight.repair(wf,catalog,{})
    report = preflight.check(wf,catalog)
    assert report[c]["inputs"]["expression_data"]["sources"] == [a]
    assert report[c]["inputs"]["deg_results"]["sources"] == [b]
    assert report[e]["inputs"]["mzml_input"]["sources"] == [d+"_to_mzml"]
    assert report[e]["inputs"]["library"]["sources"] == [f]


def test_bad_graph_and_parameters(catalog):
    wf = graph(["statistical-testing"], [])
    wf["nodes"][0]["parameters"].update(test="fiction", group_dict="a:b")
    report = preflight.check(wf,catalog)
    assert len(report["statistical-testing"]["errors"]) == 2
    wf["edges"].append(dict(source="missing", target="statistical-testing"))
    with pytest.raises(ValueError, match="unknown"):
        preflight.check(wf,catalog)


def test_unneeded_download_and_missing_root_inputs(catalog):
    a, b, c = "download-pride-files", "normalize-matrix", "raw-to-mzml"
    wf = graph([a,b,c], [(a,b)])
    wf["nodes"][0]["parameters"]["accession"] = "PXD038364"
    checks = preflight.check(wf,catalog,[])
    assert b in checks and checks[b]["errors"]
    assert a in preflight.unused_expensive_steps(wf,checks)
    assert checks[c]["errors"]


def test_two_required_inputs_cannot_share_one_file(tmp_path,catalog):
    wf = graph(["deg-heatmap"], [])
    report = preflight.check(wf,catalog,[tmp_path / "results.csv"])
    assert "distinct" in " ".join(report["deg-heatmap"]["errors"])


def test_keep_search_for_valid_ratio_before_incompatible_enrichment(catalog):
    a, b, c = "mzml-database-search", "group-fold-change", "pathway-enrichment"
    wf = graph([a,b,c], [(a,b),(b,c)])
    wf["nodes"][1]["parameters"]["group_dict"] = '{"control":["S2"],"wt":["S1"]}'
    report = preflight.check(wf, catalog)
    assert report[c]["errors"] and not preflight.unused_expensive_steps(wf, report)


def test_deg_rejects_condition_ids_in_place_of_samples(tmp_path, catalog):
    table = tmp_path / "protein_matrix.csv"
    table.write_text("Protein,Gene,Sample01,Sample02\n")
    wf = graph(["deg-analysis"], [])
    wf["nodes"][0]["parameters"].update(group1_samples="c2", group2_samples="c4")
    assert "c2, c4" in preflight.check(wf, catalog, [table])["deg-analysis"]["errors"][0]


@pytest.mark.parametrize("quant,explicit,expected", [
    ("lfq", None, "true"), ("lfq", "false", "false"), ("itraq4", None, None)])
def test_normalize_raw_lfq_only(catalog, quant, explicit, expected):
    a,b = "mzml-database-search", "normalize-matrix"
    wf = graph([a,b], [(a,b)])
    wf["nodes"][0]["parameters"]["quantification"] = quant
    params = wf["nodes"][1]["parameters"]
    if explicit:
        params["zeros_as_missing"] = explicit
    preflight.repair(wf, catalog, {})
    assert params.get("zeros_as_missing") == expected
