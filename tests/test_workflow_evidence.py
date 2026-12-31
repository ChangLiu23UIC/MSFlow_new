import runpy
from types import SimpleNamespace

import pandas as pd
import pytest

from msflow import config, enrichment, execute, preflight, sample_plan, skills, spec


@pytest.fixture(scope="module")
def catalog():
    return skills.load(config.skills_dir())


def chain(*steps):
    nodes = [{"id":str(i), "skill":s, "parameters":p} for i,(s,p) in enumerate(steps)]
    return {"nodes":nodes, "edges":[{"source":str(i-1),"target":str(i)} for i in range(1,len(nodes))]}


def test_repair_condition_ids(catalog):
    rows = [{"file":f"{label}_{i}.raw", "condition":f"treatment={label}", "species":"human",
             "condition_source":"SDRF"} for label in ("vehicle","drug") for i in range(2)]
    paper = {"dataset":{"sample_manifest":{"rows":rows}}, "design":{"conditions":{"c1":"vehicle","c2":"drug"}}}
    wf = chain(("deg-analysis",{"group1_samples":"c1","group2_samples":"c2"}),
               ("group-fold-change",{"comparisons":"c2 vs c1"}))
    sample_plan.bind(wf["nodes"], paper, catalog)
    test, fold = wf["nodes"]
    assert test["parameters"]["group1_samples"] == ["vehicle_0","vehicle_1"]
    assert test["parameters"]["group2_samples"] == ["drug_0","drug_1"]
    assert fold["parameters"]["comparisons"] == "drug vs vehicle"
    test["parameters"]["group1_samples"] = "c9"
    sample_plan.bind([test],paper,catalog)
    assert test["sample_block"]


def test_scale_repairs_and_protection(catalog):
    wf = chain(("mzml-database-search",{"quantification":"lfq"}), ("normalize-matrix",{}),
               ("log2-transform",{}), ("contaminant-filter",{}), ("group-fold-change",{"reference_group":"C"}))
    preflight.repair(wf,catalog,{})
    assert wf["nodes"][-1]["parameters"]["input_scale"] == "log2"
    assert preflight.check(wf,catalog)["4"]["scale"] == "fold change"
    for name in ("normalize-matrix","log2-transform"):
        wf = chain(("mzml-database-search",{"quantification":"itraq4"}),(name,{}))
        preflight.repair(wf,catalog,{})
        assert preflight.check(wf,catalog)["1"]["errors"]


def test_paper_selection_requires_matching_excerpt(catalog):
    phrase = "GO enrichment of proteins with fold change >= 2"
    reading = {"analyses":[{"type":"pathway_enrichment","evidence":phrase}]}
    data = spec.build("x","x.pdf","",None,None,reading,description=phrase)
    wf = chain(("group-fold-change",{}),("pathway-enrichment",{}))
    preflight.repair(wf,catalog,data)
    assert wf["nodes"][1]["parameters"]["fold_threshold"] == "2"
    assert not preflight.check(wf,catalog)["1"]["errors"]
    assert enrichment.infer("GO enrichment of associated proteins") == {}
    assert enrichment.infer("GO enrichment using significant proteins")["selection"] == "significance"
    assert enrichment.infer("Enrichment using a curated gene list")["selection"] == "author_list"
    assert enrichment.infer("Enrichment using log2 fold change >= 2") == {}


def test_gsea_and_author_sidecars(tmp_path,catalog):
    for mode, filename in (("gsea","gene_sets.gmt"),("author_list","author_genes.csv")):
        wf = chain(("group-fold-change",{}), ("pathway-enrichment",{}))
        paper = {"analyses":[{"type":"pathway_enrichment","selection":mode}]}
        preflight.repair(wf,catalog,paper)
        assert filename in str(preflight.check(wf,catalog,[])["1"]["errors"])
        table = tmp_path/"result.csv"
        table.write_text("Gene,log2FC,fold_change\nA,1,2\n")
        sidecar = tmp_path/"inputs"/filename
        sidecar.parent.mkdir(exist_ok=True)
        sidecar.write_text("Gene\nA\n")
        assert not preflight.check(wf,catalog,[sidecar])["1"]["errors"]
        n = wf["nodes"][1]
        s = catalog[n["skill"]]
        cmd, _, err = execute.command(n,s,execute.script_for(config.skills_dir()/s.name),tmp_path/"ora",
                                     [(catalog["group-fold-change"],table)],"python")
        assert not err and filename in " ".join(cmd)


def test_ora_modes_offline(monkeypatch):
    mod = runpy.run_path(str(config.skills_dir()/"pathway-enrichment/scripts/pathway_enrichment.py"))
    calls = []
    def fake(**kwargs):
        calls.append(kwargs["gene_list"])
        return SimpleNamespace(results=pd.DataFrame({"Term":["test"],"Adjusted P-value":[0.01]}))
    monkeypatch.setattr(mod["gp"],"enrichr",fake)
    data = pd.DataFrame(dict(Gene=list("ABCDEFG"), Protein=list("1234567"),
                             fold_change=[2,3,4,0.5,0.2,0.1,1],
                             significant=[True]*3+[False]*4, direction=["Up"]*7))
    for mode in ("significance","fold_change","author_list"):
        chosen = mod["select_genes"](data,mode,2,data.iloc[1:4][["Protein"]])
        out = mod["run_pathway_enrichment"](chosen,selection=mode)
        assert set(out["selection"]) == {mode}
    assert calls == [list("ABC"),list("ABC"),list("DEF"),list("BCD")]
