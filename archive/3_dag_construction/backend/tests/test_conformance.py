from msflow_spec.spec_gen_vocab import SKILL_BACKED_ANALYSES

from agent.conformance import ANALYSIS_ACCEPTS, check, repair_prompt

SPEC = {
    "inputs": {"raw_data": {"files": ["a.raw"], "source": "manifest"}},
    "experimental_design": {"comparisons": [{"id": "KO_vs_WT"}]},
    "analysis_plan": {"steps": [{"analysis": "deg"},
                                {"analysis": "pathway_enrichment"}]},
}


def _wf(skills):
    nodes = [{"id": f"n{i}", "skill_ref": s,
              "config": {"skill_name": s, "parameters": {}}}
             for i, s in enumerate(skills)]
    edges = [{"source": f"n{i}", "target": f"n{i + 1}"}
             for i in range(len(nodes) - 1)]
    return {"nodes": nodes, "edges": edges}


FULL = ["download-fasta", "raw-to-mzml", "mzml-database-search",
        "proteomics-analysis", "proteomics-plotting"]


def test_a_complete_workflow_passes():
    assert [f for f in check(SPEC, _wf(FULL)) if f.level == "error"] == []


def test_missing_search_is_caught_when_the_spec_supplies_raw_data():
    findings = check(SPEC, _wf(["proteomics-analysis", "proteomics-plotting"]))
    codes = {f.code for f in findings if f.level == "error"}
    assert "IO.search" in codes


def test_a_requested_analysis_with_no_realizing_node_is_an_error():
    findings = check(SPEC, _wf(["download-fasta", "raw-to-mzml",
                                "mzml-database-search", "proteomics-plotting"]))
    missing = [f for f in findings if f.code == "ANALYSIS.missing"]
    assert missing and "deg" in missing[0].message


def test_declared_comparisons_need_an_analysis_node():
    findings = check(SPEC, _wf(["raw-to-mzml", "mzml-database-search"]))
    assert any(f.code == "IO.compare" for f in findings)


def test_an_empty_workflow_fails_fast():
    findings = check(SPEC, {"nodes": [], "edges": []})
    assert findings[0].code == "STRUCT.empty"


def test_a_cycle_is_rejected():
    wf = _wf(FULL)
    wf["edges"].append({"source": "n4", "target": "n0"})
    assert any(f.code == "STRUCT.cycle" for f in check(SPEC, wf))


def test_every_skill_backed_analysis_type_has_a_coverage_entry():
    for analysis in SKILL_BACKED_ANALYSES:
        assert analysis in ANALYSIS_ACCEPTS, analysis


def test_an_analysis_with_no_coverage_rule_warns_rather_than_passing_silently():
    spec = {**SPEC, "analysis_plan": {"steps": [{"analysis": "pca"}]}}
    findings = check(spec, _wf(FULL))
    assert any(f.code == "ANALYSIS.unknown" for f in findings)


def test_the_repair_prompt_names_the_skills_that_would_satisfy_the_stage():
    findings = check(SPEC, _wf(["proteomics-analysis"]))
    prompt = repair_prompt(findings)
    assert "mzml-database-search" in prompt


def test_no_errors_means_no_repair_prompt():
    assert repair_prompt(check(SPEC, _wf(FULL))) is None
