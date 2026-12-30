"""Steps 2 and 3, and the job that strings the steps together. No MinerU, no network."""

import json
import time
from pathlib import Path

import pytest
from fastapi.testclient import TestClient

from msflow import paper, search_params
from msflow.app import create_app
from msflow.jobs import Runner
from msflow.pdf import Block, Document

RECORD = json.loads((Path(__file__).parent / "paper_model_PXD043814.json").read_text(encoding="utf-8"))
PDF = b"%PDF-1.4 fake"
READING = {"processing": {"software": "MaxQuant", "normalization": "vsn"}, "conditions": {"drug": "treated", "dmso": "vehicle"},
           "comparisons": [{"id": "drug_vs_dmso", "numerator": "drug", "denominator": "dmso"}], "dropped": [],
           "analyses": [{"id": "differential", "type": "differential_abundance", "needs": ["processing"], "test": "limma"},
                        {"id": "volcano", "type": "volcano_plot", "needs": ["differential"]}]}
WORKFLOW = {"title": "W", "description": "", "edges": [{"source": "convert", "target": "db-search", "label": None}],
            "nodes": [{"id": "convert", "skill": "raw-to-mzml", "title": "Convert", "parameters": {}},
                      {"id": "db-search", "skill": "mzml-database-search", "title": "Search", "parameters": {}}]}


def doc(text: str) -> Document:
    return Document(blocks=[Block("text", "A Paper Title", 1, 0), Block("text", text, None, 2)], markdown=f"# A Paper Title\n\n{text}")


def finished(client, job_id):
    for _ in range(200):
        state = client.get(f"/api/papers/{job_id}").json()
        if state["status"] != "running":
            return state
        time.sleep(0.01)
    raise AssertionError("job never finished")


def step(state, key):
    return next(s for s in state["steps"] if s["key"] == key)


# --- step 2 -----------------------------------------------------------------

def test_most_mentioned_accession_comes_first():
    text = "We reused PXD000001. Our data: PXD043814. Data availability: PXD043814."
    assert paper.find_accessions(text) == ["PXD043814", "PXD000001"]


def test_accession_split_by_a_space_is_still_found():
    assert paper.find_accessions("identifier PXD 043814.") == ["PXD043814"]


def test_no_accession():
    assert paper.find_accessions("data are available on request") == []


# --- step 3 -----------------------------------------------------------------

def test_summary_keeps_values_and_their_sources():
    rows = {r["label"]: r for r in search_params.summarize(RECORD)["rows"]}
    assert rows["Enzyme"]["value"] == "Trypsin/P"
    assert rows["Precursor tolerance"]["value"] == "7 ppm"
    assert rows["Fragment tolerance"]["value"] == "0.5 Da"
    assert rows["Fixed modifications"]["value"] == "Carbamidomethyl (C)"
    assert rows["Variable modifications"]["value"] == "Oxidation (M), Acetyl (Protein N-term)"
    assert rows["Label"]["value"] == "SILAC, 2-plex"
    assert rows["FDR"]["value"] == "1%"
    assert rows["Enzyme"]["sources"] == ["PRIDE protocol"]


def test_defaults_are_labelled_as_defaults():
    rows = {r["label"]: r for r in search_params.summarize(RECORD)["rows"]}
    assert rows["Shortest peptide"]["sources"] == ["PRIDE protocol"]
    assert rows["Longest peptide"]["sources"] == ["default"]
    assert rows["Max variable mods"]["sources"] == ["default"]
    assert rows["FDR"]["sources"] == ["fixed"]


def test_disagreeing_sources_are_shown():
    summary = search_params.summarize(RECORD)
    rows = {r["label"]: r for r in summary["rows"]}
    assert summary["species"] == ["Homo sapiens"]
    assert summary["species_source"] == "PRIDE"
    assert summary["species_notes"] == ["SDRF says Rattus norvegicus. Using Homo sapiens."]
    assert rows["Precursor tolerance"]["note"] == "SDRF says 5 ppm"
    assert rows["Enzyme"]["note"] == "SDRF says Trypsin"
    assert rows["Missed cleavages"]["note"] == ""  # the SDRF gives none, so nothing disagrees


def test_summary_survives_a_record_with_missing_fields():
    assert search_params.summarize({"parameters": {"enzyme": {"effective_value": None}}})["rows"] == []


# --- the job ----------------------------------------------------------------

@pytest.fixture
def client(tmp_path, monkeypatch):
    monkeypatch.setenv("MSFLOW_DATA", str(tmp_path))
    calls = []

    def fetch(acc):
        calls.append(acc)
        return RECORD

    builds = []   # the spec each build was given

    def build(paper_spec, on_change):
        builds.append(paper_spec)
        on_change({"title": "W", "description": "", "nodes": WORKFLOW["nodes"][:1], "edges": []})
        return {"ok": True, "workflow": WORKFLOW, "summary": "Searches the raw files.",
                "problems": [], "calls": 4, "rejected": 1}

    runner = Runner(read_pdf=lambda path: doc("Data are on PRIDE: PXD043814."), fetch=fetch, build=build,
                    read_analyses=lambda markdown: READING)
    c = TestClient(create_app(runner))
    c.runner, c.calls, c.builds = runner, calls, builds
    return c


def test_upload_runs_all_three_steps(client):
    job = client.post("/api/papers", files={"file": ("p.pdf", PDF, "application/pdf")}).json()
    state = finished(client, job["id"])
    assert state["status"] == "done"
    assert state["paper"] == {"title": "A Paper Title", "pages": 3}
    assert state["dataset"]["accession"] == "PXD043814"
    assert client.calls == ["PXD043814"]
    assert len(state["search"]["rows"]) == 13
    assert "PXD043814" in client.get(f"/api/papers/{job['id']}/markdown").text


def test_sample_manifest_survives_analysis(client):
    from msflow.samples import manifest
    import yaml
    client.runner.lookup_samples = lambda acc, species: manifest(["mouse_ctrl01.raw"], [])
    job = client.post("/api/papers", files={"file": ("p.pdf", PDF, "application/pdf")}).json()
    state = finished(client, job["id"])
    mapping = state["search"]["sample_manifest"]
    assert mapping["rows"][0]["condition"] == "control"
    saved = yaml.safe_load(client.get(f"/api/papers/{job['id']}/spec").text)
    assert saved["dataset"]["sample_manifest"] == mapping
    assert saved["dataset"]["files"] == ["mouse_ctrl01.raw"]


def test_not_a_pdf_is_refused(client):
    assert client.post("/api/papers", files={"file": ("p.pdf", b"hello", "application/pdf")}).status_code == 400


def test_paper_without_accession_stops_and_accepts_one(client):
    client.runner.read_pdf = lambda path: doc("Data are available on request.")
    job = client.post("/api/papers", files={"file": ("p.pdf", PDF, "application/pdf")}).json()
    state = finished(client, job["id"])
    assert state["status"] == "failed"
    assert step(state, "dataset")["state"] == "failed"
    assert state["paper"]["title"] == "A Paper Title"  # step 1's result is kept

    assert client.post(f"/api/papers/{job['id']}/accession", json={"accession": "nonsense"}).status_code == 400
    client.post(f"/api/papers/{job['id']}/accession", json={"accession": "pxd043814"})
    state = finished(client, job["id"])
    assert state["status"] == "done" and state["dataset"]["accession"] == "PXD043814"


def test_paper_model_down_fails_only_the_search_step(client):
    def down(acc):
        raise search_params.PaperModelError("The Paper_model service is not answering.")
    client.runner.fetch = down
    job = client.post("/api/papers", files={"file": ("p.pdf", PDF, "application/pdf")}).json()
    state = finished(client, job["id"])
    assert state["status"] == "failed"
    assert step(state, "dataset")["state"] == "done"
    assert step(state, "search") == {"key": "search", "label": "Get the search settings",
                                     "state": "failed", "detail": "The Paper_model service is not answering."}


def test_mineru_failure_is_reported(client):
    def broken(path):
        raise RuntimeError("mineru CLI failed (exit 1)")
    client.runner.read_pdf = broken
    job = client.post("/api/papers", files={"file": ("p.pdf", PDF, "application/pdf")}).json()
    state = finished(client, job["id"])
    assert step(state, "read")["state"] == "failed" and "mineru" in step(state, "read")["detail"]


# --- the spec ---------------------------------------------------------------

from msflow import spec  # noqa: E402
import yaml  # noqa: E402

FRONT = "Article\n# A Paper Title\nhttps://doi.org/10.3390/molecules28155724\nData: 10.6019/PXD043814"


def test_spec_holds_what_steps_1_to_3_know():
    s = spec.build("A Paper Title", "p.pdf", FRONT, "PXD043814", RECORD)
    assert s["paper"] == {"title": "A Paper Title", "doi": "10.3390/molecules28155724", "journal": None, "pdf": "p.pdf"}
    assert s["dataset"]["accession"] == "PXD043814"
    assert s["design"]["quantification"] == {"strategy": "SILAC", "plex": 2, "channels": None}
    assert s["database"]["proteomes"] == [{"organism": "Homo sapiens", "taxid": 9606, "source": "UniProt",
                                           "proteome": "UP000005640", "reviewed_only": True}]
    assert s["sources"]["database.reviewed_only"] == "default"
    # only the reviewed proteins, unless the paper names the unreviewed ones
    for text in ("searched against the Swissprot/Trembl FASTA", "reviewed and unreviewed UniProt entries"):
        named = spec.build("A Paper Title", "p.pdf", FRONT, "PXD043814", RECORD, description=text)
        assert named["database"]["proteomes"][0]["reviewed_only"] is False, text
        assert named["sources"]["database.reviewed_only"] == "paper"
    plain = spec.build("A Paper Title", "p.pdf", FRONT, "PXD043814", RECORD, description="searched against UniProt human")
    assert plain["database"]["proteomes"][0]["reviewed_only"] is True
    assert s["search"]["enzyme"] == "Trypsin/P"
    assert s["search"]["precursor_tolerance"] == {"value": 7, "unit": "ppm"}
    assert s["search"]["variable_modifications"] == [
        {"name": "Oxidation", "unimod": "UNIMOD:35", "site": "M"},
        {"name": "Acetyl", "unimod": "UNIMOD:1", "position": "Protein N-term"}]
    assert s["search"]["fdr"] == {"psm": 0.01, "peptide": 0.01, "protein": 0.01}


def test_spec_never_says_auto_and_lists_every_null():
    s = spec.build("A Paper Title", "p.pdf", FRONT, "PXD043814", RECORD)
    text = spec.to_yaml(s)
    assert ": auto" not in text and "- auto" not in text
    assert yaml.safe_load(text) == s
    missing = {m["field"] for m in s["missing"]}
    assert {"acquisition", "analyses", "claims", "processing", "dataset.files",
            "search.paper_engine", "design.conditions", "paper.journal"} <= missing
    assert "search.enzyme" not in missing and "search" not in missing
    assert all(m["why"] for m in s["missing"])


def test_spec_records_sources_and_conflicts():
    s = spec.build("A Paper Title", "p.pdf", FRONT, "PXD043814", RECORD)
    assert s["sources"]["search.enzyme"] == "pride_protocol"
    assert s["sources"]["search.peptide_length.max"] == "default"
    assert s["sources"]["search.fdr.psm"] == "default"
    assert s["sources"]["database.proteomes"] == "pride"
    assert s["sources"]["dataset.accession"] == "paper"
    conflicts = {c["field"]: c for c in s["conflicts"]}
    assert conflicts["database.proteomes"] == {"field": "database.proteomes", "used": "Homo sapiens",
                                               "other": "Rattus norvegicus", "other_source": "sdrf"}
    assert conflicts["search.precursor_tolerance.value"]["other"] == "5"
    assert conflicts["search.enzyme"]["other"] == "Trypsin"


def test_spec_without_a_paper_model_record_marks_the_search_missing():
    s = spec.build("A Paper Title", "p.pdf", "no doi here", None, None)
    missing = {m["field"]: m["why"] for m in s["missing"]}
    assert missing["search"] == "Paper_model did not return it"
    assert missing["dataset.accession"] == "no PXD accession in the paper"
    assert missing["paper.doi"] == "no DOI on the first page of the PDF"
    assert s["conflicts"] == [] and "dataset.accession" not in s["sources"]


def test_job_writes_the_spec_to_disk_and_serves_it(client, tmp_path):
    job = client.post("/api/papers", files={"file": ("p.pdf", PDF, "application/pdf")}).json()
    state = finished(client, job["id"])
    served = client.get(f"/api/papers/{job['id']}/spec").text
    assert yaml.safe_load(served)["search"]["enzyme"] == "Trypsin/P"
    assert Path(state["spec"]["path"]).read_text(encoding="utf-8") == served
    assert state["spec"]["conflicts"] > 0 and state["spec"]["missing"] > 0


def test_spec_is_still_written_when_paper_model_is_down(client):
    def down(acc):
        raise search_params.PaperModelError("down")
    client.runner.fetch = down
    job = client.post("/api/papers", files={"file": ("p.pdf", PDF, "application/pdf")}).json()
    finished(client, job["id"])
    s = yaml.safe_load(client.get(f"/api/papers/{job['id']}/spec").text)
    assert s["dataset"]["accession"] == "PXD043814" and s["search"] is not None
    assert "search" in {m["field"] for m in s["missing"]}


# --- step 4: the workflow on the page ---------------------------------------

def upload(client):
    job = client.post("/api/papers", files={"file": ("p.pdf", PDF, "application/pdf")}).json()
    return finished(client, job["id"])


def test_upload_builds_the_workflow_from_the_spec(client):
    state = upload(client)
    assert state["status"] == "done"
    assert step(state, "build") == {"key": "build", "label": "Draw the workflow",
                                    "state": "done", "detail": "Drew 2 steps, 1 link"}
    assert state["workflow"] == WORKFLOW
    assert state["build"] == {"ok": True, "summary": "Searches the raw files.", "problems": [],
                              "calls": 4, "rejected": 1, "adjusted": [], "no_analyses": False}
    assert client.builds[0]["search"]["enzyme"] == "Trypsin/P"   # built from the spec just written
    assert [a["id"] for a in client.builds[0]["analyses"]] == ["differential", "volcano"]


def test_unfinished_graph_is_kept_and_reported(client):
    partial = {**WORKFLOW, "edges": []}
    client.runner.build = lambda paper_spec, on_change: {
        "ok": False, "workflow": partial, "summary": "", "calls": 9, "rejected": 6,
        "problems": ["the model made 6 rejected calls in a row", "node 'convert' has no edges"]}
    state = upload(client)
    assert state["status"] == "failed" and state["search"] is not None
    assert step(state, "build")["state"] == "failed"
    assert "6 rejected calls" in step(state, "build")["detail"]
    assert state["workflow"] == partial and state["build"]["ok"] is False


def test_build_that_crashes_fails_only_its_own_step(client):
    def crash(paper_spec, on_change):
        raise FileNotFoundError("no skills folder")
    client.runner.build = crash
    state = upload(client)
    assert step(state, "search")["state"] == "done"
    assert step(state, "build")["state"] == "failed" and "no skills folder" in step(state, "build")["detail"]


def test_no_build_without_search_settings(client):
    def down(acc):
        raise search_params.PaperModelError("down")
    client.runner.fetch = down
    state = upload(client)
    assert step(state, "build")["state"] == "pending" and client.builds == [] and state["workflow"] is None


def test_edited_spec_is_saved_and_rebuilt(client):
    state = upload(client)
    edited = yaml.safe_load(client.get(f"/api/papers/{state['id']}/spec").text)
    edited["analyses"].append({"id": "pca", "type": "pca", "needs": ["processing"]})
    edited["claims"] = [{"id": "c1", "expect": 838}]
    text = yaml.safe_dump(edited, sort_keys=False)

    r = client.post(f"/api/papers/{state['id']}/workflow", json={"spec": text})
    assert r.status_code == 200
    after = finished(client, state["id"])
    assert len(client.builds) == 2 and client.builds[1]["analyses"][2]["id"] == "pca"
    assert after["build"]["no_analyses"] is False
    assert after["spec"]["missing"] == state["spec"]["missing"] - 1
    assert after["spec"]["version"] == state["spec"]["version"] + 1
    assert Path(after["spec"]["path"]).read_text(encoding="utf-8") == text
    assert client.get(f"/api/papers/{state['id']}/spec").text == text


def test_rebuild_without_a_body_uses_the_saved_spec(client):
    state = upload(client)
    assert client.post(f"/api/papers/{state['id']}/workflow", json={}).status_code == 200
    after = finished(client, state["id"])
    assert len(client.builds) == 2 and after["spec"]["version"] == state["spec"]["version"]


def test_spec_that_is_not_yaml_is_refused_and_nothing_changes(client):
    state = upload(client)
    for bad in ("paper: [unclosed", "just a sentence"):
        r = client.post(f"/api/papers/{state['id']}/workflow", json={"spec": bad})
        assert r.status_code == 400 and "spec" in r.json()["detail"].lower()
    assert len(client.builds) == 1
    assert client.get(f"/api/papers/{state['id']}").json()["spec"] == state["spec"]


def test_rebuild_is_refused_while_a_build_is_running(client):
    import threading
    go = threading.Event()

    def slow(paper_spec, on_change):
        go.wait(5)
        return {"ok": True, "workflow": WORKFLOW, "summary": "", "problems": [], "calls": 1, "rejected": 0}
    client.runner.build = slow
    job = client.post("/api/papers", files={"file": ("p.pdf", PDF, "application/pdf")}).json()
    for _ in range(200):
        if step(client.get(f"/api/papers/{job['id']}").json(), "build")["state"] == "running":
            break
        time.sleep(0.01)
    assert client.post(f"/api/papers/{job['id']}/workflow", json={}).status_code == 409
    go.set()
    assert finished(client, job["id"])["status"] == "done"


def test_a_new_accession_clears_the_old_workflow(client):
    state = upload(client)
    client.runner.build = lambda paper_spec, on_change: (_ for _ in ()).throw(RuntimeError("stop"))
    client.post(f"/api/papers/{state['id']}/accession", json={"accession": "PXD000001"})
    after = finished(client, state["id"])
    assert after["dataset"]["accession"] == "PXD000001" and after["workflow"] is None


# --- step 4: the analyses read from the paper --------------------------------

def test_analyses_go_into_the_spec_and_onto_the_page(client):
    state = upload(client)
    assert step(state, "analyses")["state"] == "done"
    assert step(state, "analyses")["detail"] == "Found 2: differential, volcano"
    assert [a["id"] for a in state["analyses"]["items"]] == ["differential", "volcano"]
    s = yaml.safe_load(client.get(f"/api/papers/{state['id']}/spec").text)
    assert s["processing"]["normalization"] == "vsn" and s["design"]["conditions"]["dmso"] == "vehicle"
    assert s["sources"]["analyses"] == "paper_llm" and s["sources"]["processing"] == "paper_llm"
    assert not {"analyses", "processing"} & {m["field"] for m in s["missing"]}


def test_failed_reading_still_builds_the_workflow(client):
    def down(markdown):
        raise RuntimeError("The model that reads the paper is not answering")
    client.runner.read_analyses = down
    state = upload(client)
    assert step(state, "analyses")["state"] == "failed" and "not answering" in step(state, "analyses")["detail"]
    assert step(state, "build")["state"] == "done" and state["status"] == "done"
    assert state["analyses"] is None and state["build"]["no_analyses"] is True
    assert client.builds[0]["analyses"] is None


def test_paper_with_no_analyses_says_so(client):
    client.runner.read_analyses = lambda markdown: {"processing": None, "conditions": None, "comparisons": None,
                                                    "analyses": None, "dropped": []}
    state = upload(client)
    assert step(state, "analyses")["detail"].startswith("Found none")
    assert state["analyses"]["items"] == [] and state["build"]["no_analyses"] is True


def test_modifications_the_model_misread_are_put_right_from_the_other_sources():
    carb = {"name": "Carbamidomethyl", "unimod": "UNIMOD:4", "site": "C", "position": "Anywhere"}
    param = {   # what Paper_model returned for PXD059551
        "effective_value": {"fixed": [], "variable": [carb], "max_variable_mods": 1},
        "evidence": "Modifications = N-term M excision, C carbamidomethylation, Ox(M);",
        "sdrf_value": {"fixed": [carb], "variable": [], "max_variable_mods": None},
        "source": {"fixed": "sdrf", "variable": "protocol", "max_variable_mods": "protocol"},
        "api_identified_ptms": {"mapped": [{"name": "Oxidation", "unimod": "UNIMOD:35", "site": "M",
                                            "position": "Anywhere"}]},
    }
    s = spec.build("T", "p.pdf", "", "PXD059551", {"parameters": {"modifications": param}})
    assert s["search"]["fixed_modifications"] == [{"name": "Carbamidomethyl", "unimod": "UNIMOD:4", "site": "C"}]
    assert s["search"]["variable_modifications"] == [{"name": "Oxidation", "unimod": "UNIMOD:35", "site": "M"}]
    assert s["conflicts"] == [{"field": "search.variable_modifications", "used": "not variable",
                               "other": "Carbamidomethyl (C)", "other_source": "pride_protocol"}]
    # with no PRIDE list, the quoted text still gives the oxidation
    del param["api_identified_ptms"]
    s = spec.build("T", "p.pdf", "", "PXD059551", {"parameters": {"modifications": param}})
    assert [m["name"] for m in s["search"]["variable_modifications"]] == ["Oxidation"]
    # carbamidomethylation is fixed wherever it is seen, with no SDRF to say so
    del param["sdrf_value"]
    s = spec.build("T", "p.pdf", "", "PXD059551", {"parameters": {"modifications": param}})
    assert [m["name"] for m in s["search"]["fixed_modifications"]] == ["Carbamidomethyl"]
    assert [m["name"] for m in s["search"]["variable_modifications"]] == ["Oxidation"]
    assert s["sources"]["search.fixed_modifications"] == "rule"
    listed = {"effective_value": {"fixed": [], "variable": []},
              "api_identified_ptms": {"mapped": [dict(carb)]}}
    s = spec.build("T", "p.pdf", "", "PXD059551", {"parameters": {"modifications": listed}})
    assert [m["name"] for m in s["search"]["fixed_modifications"]] == ["Carbamidomethyl"]
    assert not s["search"]["variable_modifications"]


def test_modifications_that_agree_are_left_alone():
    param = RECORD["parameters"]["modifications"]
    assert spec.correct_modifications(param) == (param, [])


def test_ubiquitin_named_in_the_protocol_is_searched_as_glygly_on_lysine():
    param = {   # what Paper_model returned for PXD044261
        "effective_value": {"fixed": [{"name": "Carbamidomethyl", "unimod": "UNIMOD:4", "site": "C", "position": "Anywhere"}],
                            "variable": [{"name": "Oxidation", "unimod": "UNIMOD:35", "site": "M", "position": "Anywhere"}]},
        "evidence": "Cys carbamidomethylation was set as static, and Ub, Met oxidation and N-terminal acetylation as variable modifications.",
        "source": {"fixed": "protocol", "variable": "protocol"},
    }
    s = spec.build("T", "p.pdf", "", "PXD044261", {"parameters": {"modifications": param}})
    assert {"name": "GlyGly", "unimod": "UNIMOD:121", "site": "K"} in s["search"]["variable_modifications"]
    for text in ("variable: ubiquitylation (K)", "diGly remnant on lysine", "GlyGly (K)", "K-GG"):
        changed, _ = spec.correct_modifications({**param, "evidence": text})
        assert "GlyGly" in [m["name"] for m in changed["effective_value"]["variable"]], text
    for text in ("the subunit was variable", "tubes were rubbed", "Oxidation (M)"):
        changed, _ = spec.correct_modifications({**param, "evidence": text})
        assert "GlyGly" not in [m["name"] for m in changed["effective_value"]["variable"]], text


def test_the_journal_name_printed_above_the_title_is_not_the_title():
    # Cell Press papers: the journal's name is the first heading, then the title, on the cover page and again on the article.
    head = lambda text, page: Block("text", text, 1, page)   # noqa: E731
    doc = Document(blocks=[head("Molecular Cell", 0), head("Autophagy preferentially degrades non-fibrillar polyQ aggregates", 0),
                           Block("text", "Highlights", 2, 0), head("Autophagy preferentially degrades non-fibrillar polyQ aggregates", 1)])
    assert doc.title == "Autophagy preferentially degrades non-fibrillar polyQ aggregates"
    doc = Document(blocks=[head("Cell Reports", 0), head("A protein complex that senses heat <sup>†</sup>", 0)])
    assert doc.title == "A protein complex that senses heat"
    assert Document(blocks=[head("Proteome dynamics", 0), head("STAR Methods", 9)]).title == "Proteome dynamics"   # a short title stays
    assert Document(blocks=[head("A Paper Title", 0)]).title == "A Paper Title" and Document().title is None


def test_common_modifications_named_in_the_protocol_are_searched():
    param = {"effective_value": {"fixed": [], "variable": []}, "source": {}}

    def found(text):
        changed, _ = spec.correct_modifications({**param, "evidence": text})
        return {(m["name"], m.get("site") or m["position"]) for m in changed["effective_value"]["variable"]}

    assert ("Phospho", "STY") in found("variable: oxidation (M), phosphorylation (STY)")
    assert ("Phospho", "STY") in found("Phospho (STY) was variable")
    assert ("Deamidated", "NQ") in found("deamidation of asparagine and glutamine")
    assert ("Acetyl", "K") in found("lysine acetylation was set as variable")
    assert ("Acetyl", "K") in found("Acetyl (K)")
    assert found("Acetyl (Protein N-term)") == {("Acetyl", "Protein N-term")}
    assert found("phosphopeptides were enriched on TiO2 beads; Oxidation (M)") == {("Oxidation", "M")}


def test_methylation_is_on_lysine_and_arginine_unless_the_text_says_which():
    def found(text):
        return {(m["name"], m["site"]) for m in spec.named_modifications(text)}

    assert found("methylation was variable") == {("Methyl", "KR")}
    assert found("Methyl (K), Dimethyl (KR), Trimethyl (K)") == {("Methyl", "K"), ("Dimethyl", "KR"), ("Trimethyl", "K")}
    assert found("arginine methylation") == {("Methyl", "R")}
    assert found("mono-methylation of lysine and di-methylation of arginine") == {("Methyl", "K"), ("Dimethyl", "R")}
    assert found("lysine and arginine methylation, phosphorylation (ST)") == {("Methyl", "KR"), ("Phospho", "ST")}
    assert found("trimethylation of arginine") == {("Trimethyl", "K")}       # not a site it may sit on
    assert found("carbamidomethyl (C), methylthio (C), methyl methanethiosulfonate") == set()
    assert found("stable isotope dimethyl labeling; Dimethyl (K)") == set()


def test_the_other_common_modifications_are_known_by_name():
    def found(text):
        return {(m["name"], m.get("site") or m["position"]) for m in spec.named_modifications(text)}

    assert found("pyro-Glu") == {("Gln->pyro-Glu", "N-term Q")}
    assert found("Gln->pyro-Glu and Glu->pyro-Glu") == {("Gln->pyro-Glu", "N-term Q"), ("Glu->pyro-Glu", "N-term E")}
    assert found("pyroglutamate from glutamic acid") == {("Glu->pyro-Glu", "N-term E")}
    assert found("hydroxyproline") == {("Oxidation", "P")}
    assert found("hydroxylation, quenched with hydroxylamine") == {("Oxidation", "PK")}
    assert found("succinylation, malonylation and lactylation of lysine") == \
        {("Succinyl", "K"), ("Malonyl", "K"), ("Lactyl", "K")}
    assert found("citrullination; O-GlcNAc (ST)") == {("Deamidated", "R"), ("HexNAc", "ST")}
    assert found("deamidation (N)") == {("Deamidated", "N")}
    assert found("Ub, Met oxidation and N-terminal acetylation") == \
        {("GlyGly", "K"), ("Oxidation", "M"), ("Acetyl", "Protein N-term")}

