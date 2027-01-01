"""Running a workflow graph. The skills here are tiny scripts written by the test."""

import sys
import textwrap
import time
from pathlib import Path

import pytest
from fastapi.testclient import TestClient

from msflow import config, execute, skills
from msflow.app import create_app
from msflow.jobs import Runner
from msflow.pdf import Block, Document

TOOLS = {"programs": {"python": {"path": sys.executable, "found": True},
                      "msconvert": {"path": "X:/pwiz/msconvert.exe", "found": False}},
         "settings": {"threads": 4}}


def skill(root: Path, name: str, inputs: list, outputs: list, parameters: list, script: str | None, run: str = "") -> None:
    folder = root / name
    (folder / "scripts").mkdir(parents=True)
    params = "".join(f"  - name: {p.rstrip('*')}\n    type: string\n    required: {str(p.endswith('*')).lower()}\n" for p in parameters)
    (folder / "SKILL.md").write_text(
        f"---\nname: {name}\ndescription: test\ninputs: {inputs}\noutputs: {outputs}\nparameters:\n{params}{run}---\n", encoding="utf-8")
    if script is not None:
        (folder / "scripts" / "main.py").write_text(textwrap.dedent(script), encoding="utf-8")


@pytest.fixture
def lib(tmp_path):
    """make-table writes a table; double reads one and writes one; join reads two; no-script cannot run."""
    root = tmp_path / "skills"
    skill(root, "make-table", [], ["*.csv"], ["output", "rows"], """
        import argparse
        p = argparse.ArgumentParser(); p.add_argument("--output", required=True); p.add_argument("--rows", default="2")
        a = p.parse_args(); open(a.output, "w").write("n\\n" + "1\\n" * int(a.rows))
    """)
    skill(root, "double", ["*.csv"], ["*_doubled.csv"], ["input*", "output*", "id_columns", "verbose", "missing_flag"], """
        import argparse, os
        p = argparse.ArgumentParser(); p.add_argument("--input", required=True); p.add_argument("--output", required=True)
        p.add_argument("--id_columns", nargs="+"); p.add_argument("--verbose", action="store_true")
        a = p.parse_args(); text = open(a.input).read()
        print("ids", a.id_columns, "verbose", a.verbose, "tool", os.environ.get("MSFLOW_TOOL_MSCONVERT"), os.environ.get("MSFLOW_THREADS"))
        open(a.output, "w").write(text + text)
    """)
    skill(root, "join", ["*.csv"], ["joined.txt"], ["deg_results*", "expression_data*", "output_dir*"], """
        import argparse, pathlib
        p = argparse.ArgumentParser()
        p.add_argument("--deg_results", required=True); p.add_argument("--expression_data", required=True)
        p.add_argument("--output_dir", required=True)
        a = p.parse_args()
        pathlib.Path(a.output_dir, "joined.txt").write_text(pathlib.Path(a.deg_results).name + "+" + pathlib.Path(a.expression_data).name)
    """)
    skill(root, "broken", ["*.csv"], ["*.csv"], ["input*", "output*"], """
        import argparse, sys
        p = argparse.ArgumentParser(); p.add_argument("--input"); p.add_argument("--output"); p.parse_args()
        print("reading"); sys.exit("Column 'padj' not found")
    """)
    skill(root, "no-script", ["*.csv"], ["*.csv"], ["input*", "output*"], None)
    skill(root, "renamed", ["*.csv"], ["*_copy.csv"], ["input_table", "output_table"], """
        import argparse, shutil
        p = argparse.ArgumentParser(); p.add_argument("--src", required=True); p.add_argument("--dst", required=True)
        a = p.parse_args(); shutil.copy(a.src, a.dst)
    """, run="run:\n  script: main.py\n  flags: {input_table: src, output_table: dst}\n")
    return root


def node(id, skill_name, **parameters):
    return {"id": id, "skill": skill_name, "title": id, "parameters": parameters}


def go(lib, tmp_path, nodes, edges, **kw):
    workflow = {"nodes": nodes, "edges": [{"source": s, "target": t} for s, t in edges]}
    return execute.run(workflow, skills.load(lib), lib, tmp_path / "run", TOOLS, **kw)


def test_steps_run_in_order_and_each_reads_what_the_last_wrote(lib, tmp_path):
    # Listed backwards, and with made-up paths as the model writes them.
    final = go(lib, tmp_path,
               [node("twice", "double", input="quant/whatever.csv", output="out.csv", id_columns="Protein, Gene", verbose="true"),
                node("table", "make-table", output="results/table.csv", rows="3")],
               [("table", "twice")])
    assert final["status"] == "done" and final["order"] == ["table", "twice"]
    assert final["steps"]["table"]["files"] == ["01_table/table.csv"]
    assert (tmp_path / "run" / "02_twice" / "out.csv").read_text().split() == ["n", "1", "1", "1"] * 2
    twice = final["steps"]["twice"]
    assert twice["wiring"] == ["input = 01_table/table.csv"]
    assert "ids ['Protein', 'Gene'] verbose True" in twice["log"]          # a list option and a switch
    assert "tool X:/pwiz/msconvert.exe 4" in twice["log"]                   # tools.yaml reaches the script
    assert "--verbose" in twice["command"] and (tmp_path / "run" / "02_twice" / "_command.txt").is_file()


def test_output_is_named_from_the_skill_when_the_model_gave_no_file_name(lib, tmp_path):
    final = go(lib, tmp_path, [node("table", "make-table"), node("twice", "double", input="x", output="some/folder")], [("table", "twice")])
    assert final["steps"]["table"]["files"] == ["01_table/table.csv"]
    assert final["steps"]["twice"]["files"] == ["02_twice/twice_doubled.csv"]


def test_a_step_reading_two_files_gets_one_from_each_feeder(lib, tmp_path):
    final = go(lib, tmp_path,
               [node("expression", "make-table", output="matrix.csv"), node("test", "make-table", output="deg_results.csv"),
                node("both", "join", deg_results="a.csv", expression_data="b.csv", output_dir="x")],
               [("expression", "both"), ("test", "both")])
    assert final["status"] == "done"
    assert (tmp_path / "run" / "03_both" / "joined.txt").read_text() == "deg_results.csv+matrix.csv"


def test_a_failed_step_reports_the_script_and_blocks_what_follows(lib, tmp_path):
    final = go(lib, tmp_path,
               [node("table", "make-table"), node("bad", "broken", input="x", output="y.csv"), node("after", "double", input="x", output="y"),
                node("aside", "double", input="x", output="y")],
               [("table", "bad"), ("bad", "after"), ("table", "aside")])
    steps = final["steps"]
    assert final["status"] == "failed"
    assert steps["bad"]["state"] == "failed" and "Column 'padj' not found" in steps["bad"]["detail"]
    assert steps["after"]["state"] == "blocked" and "bad" in steps["after"]["detail"]
    assert steps["aside"]["state"] == "done"          # a branch that does not depend on the failure still runs


def test_a_skill_without_a_script_cannot_run_until_its_files_are_supplied(lib, tmp_path):
    nodes = [node("quant", "no-script", input="x", output="y"), node("twice", "double", input="x", output="y.csv")]
    final = go(lib, tmp_path, nodes, [("quant", "twice")])
    assert final["steps"]["quant"]["state"] == "cannot_run" and "01_quant" in final["steps"]["quant"]["detail"]
    assert final["steps"]["twice"]["state"] == "blocked"

    (tmp_path / "run" / "01_quant" / "protein_matrix.csv").write_text("n\n7\n")
    final = go(lib, tmp_path, nodes, [("quant", "twice")])
    assert final["steps"]["quant"]["state"] == "supplied" and final["status"] == "done"
    assert (tmp_path / "run" / "02_twice" / "y.csv").read_text().split() == ["n", "7"] * 2


def test_a_first_step_reads_from_the_inputs_folder(lib, tmp_path):
    nodes = [node("twice", "double", input="x", output="y.csv")]
    final = go(lib, tmp_path, nodes, [])
    assert final["steps"]["twice"]["state"] == "failed"
    assert "No file to give to 'input'" in final["steps"]["twice"]["detail"] and "inputs" in final["steps"]["twice"]["detail"]

    (tmp_path / "run" / "inputs" / "mine.csv").write_text("n\n5\n")
    assert go(lib, tmp_path, nodes, [])["steps"]["twice"]["wiring"] == ["input = inputs/mine.csv"]


def test_skill_md_can_rename_options(lib, tmp_path):
    final = go(lib, tmp_path, [node("table", "make-table"), node("copy", "renamed")], [("table", "copy")])
    assert final["steps"]["copy"]["files"] == ["02_copy/copy_copy.csv"]


def test_an_option_the_script_lacks_is_left_out_and_said(lib, tmp_path):
    final = go(lib, tmp_path, [node("table", "make-table"), node("twice", "double", input="x", output="y.csv", missing_flag="1")],
               [("table", "twice")])
    assert final["steps"]["twice"]["state"] == "done"
    assert any("missing_flag was left out" in note for note in final["steps"]["twice"]["wiring"])


def test_the_workflow_cannot_point_a_step_at_files_elsewhere_or_slip_in_options(lib, tmp_path):
    secret = tmp_path / "secret.csv"
    secret.write_text("n\n9\n")
    elsewhere = tmp_path / "elsewhere.csv"
    final = go(lib, tmp_path,
               [node("table", "make-table"),
                node("twice", "double", input=str(secret), output=str(elsewhere), id_columns=f"Protein,--output,{elsewhere},-3")],
               [("table", "twice")])
    twice = final["steps"]["twice"]
    assert twice["state"] == "done" and twice["wiring"][0] == "input = 01_table/table.csv"   # not the absolute path
    assert not elsewhere.exists() and twice["files"] == ["02_twice/elsewhere.csv"]
    assert any("id_columns was left out: it is a file path" in note for note in twice["wiring"])

    final = go(lib, tmp_path / "c", [node("table", "make-table"), node("twice", "double", input="x", output="y.csv", id_columns="Protein,--output,-3")],
               [("table", "twice")])
    assert "ids ['Protein', '-3']" in final["steps"]["twice"]["log"]                        # the option-like value is gone
    assert any("look like options" in note for note in final["steps"]["twice"]["wiring"])

    # With nothing feeding it, an absolute path is still not read.
    alone = go(lib, tmp_path / "b", [node("twice", "double", input=str(secret), output="y.csv")], [])
    assert alone["steps"]["twice"]["state"] == "failed"


def test_plain_values_that_are_paths_or_stray_links_never_reach_a_script():
    for bad in ("C:/Windows/win.ini", "/etc/passwd", "\\\\host\\share\\x", "../../secret.json", "~/x", "file:///c:/x",
                "http://uniprot.org/x.fasta", "https://127.0.0.1/x", "https://uniprot.org.evil.example/x", "ftp://ftp.uniprot.org/x",
                "https://rest.uniprot.org/a/../../x", "KEGG_2021_Human, C:/secret.gmt", "GO; /etc/passwd", "a,../b.gmt"):
        assert execute.unsafe(bad, link_allowed=True), bad
    for fine in ("Protein", "Intensity H/L", "0.05", "-1.5", "Treated vs control", "KEGG_2021_Human,GO_Biological_Process_2023",
                 "https://rest.uniprot.org/uniprotkb/stream?query=x", "https://ftp.thegpm.org/fasta/cRAP/crap.fasta"):
        assert not execute.unsafe(fine, link_allowed=True), fine
    assert not execute.unsafe('{"a": ["s1", "s2"], "b": ["s3"]}')
    assert execute.unsafe("https://rest.uniprot.org/uniprotkb/stream?query=x")     # a link where none belongs


def test_a_path_in_a_plain_parameter_is_left_out_and_said(lib, tmp_path):
    final = go(lib, tmp_path, [node("table", "make-table", rows="C:/Windows/win.ini")], [])
    assert final["steps"]["table"]["state"] == "done"                     # the script's own default was used
    assert "rows was left out: it is a file path" in final["steps"]["table"]["wiring"][0]
    assert "win.ini" not in final["steps"]["table"]["command"]


def test_a_step_past_the_time_limit_is_stopped(lib, tmp_path):
    skill(lib, "slow", [], ["*.csv"], ["output"], """
        import argparse, time
        p = argparse.ArgumentParser(); p.add_argument("--output"); p.parse_args(); time.sleep(30)
    """)
    started = time.time()
    final = go(lib, tmp_path, [node("wait", "slow")], [], timeout=0.5)
    assert time.time() - started < 10
    assert final["steps"]["wait"]["state"] == "failed" and "time limit" in final["steps"]["wait"]["detail"]


def test_real_skills_all_have_a_script_the_executor_can_read():
    found = skills.load(config.skills_dir())
    for name, s in found.items():
        if s.runnable:
            script = execute.script_for(config.skills_dir() / name)
            assert script and script.flags, name
    decoys = execute.script_for(config.skills_dir() / "add-reverse-decoys")
    assert decoys.flag("input_fasta") == "--input" and decoys.flag("force_regenerate") in decoys.switches


# --- through the web API ------------------------------------------------------

@pytest.fixture
def client(lib, tmp_path, monkeypatch):
    monkeypatch.setenv("MSFLOW_DATA", str(tmp_path / "data"))
    monkeypatch.setenv("MSFLOW_SKILLS", str(lib))
    monkeypatch.setenv("MSFLOW_TOOLS", str(tmp_path / "tools.yaml"))
    (tmp_path / "tools.yaml").write_text("programs:\n  msconvert: X:/nowhere/msconvert.exe\nsettings:\n  threads: 2\n", encoding="utf-8")
    workflow = {"title": "W", "description": "", "edges": [{"source": "table", "target": "twice", "label": None}],
                "nodes": [node("table", "make-table", rows="2"), node("twice", "double", input="x", output="y.csv")]}
    text = "Data are in PXD043814."
    runner = Runner(
        read_pdf=lambda path: Document(blocks=[Block("text", "T", 1, 0), Block("text", text, None, 2)], markdown=f"# T\n\n{text}"),
        fetch=lambda accession: {"accession": accession, "final": {}},
        read_analyses=lambda markdown: {"analyses": []},
        build=lambda spec, on_change: {"ok": True, "summary": "", "problems": [], "calls": 1, "rejected": 0, "workflow": workflow})
    return TestClient(create_app(runner))


def wait(client, job_id, done):
    for _ in range(400):
        state = client.get(f"/api/papers/{job_id}").json()
        if done(state):
            return state
        time.sleep(0.02)
    raise AssertionError("never finished")


def test_run_from_the_page_and_fetch_a_file(client):
    job = client.post("/api/papers", files={"file": ("p.pdf", b"%PDF-1.4 fake", "application/pdf")}).json()
    ready = wait(client, job["id"], lambda s: s["status"] != "running")
    assert ready["run"] is None
    url = f"/api/papers/{job['id']}/run"
    options = {"review_id": ready["review_id"], "confirmed": True, "folder": "pilot-01"}
    for invalid in ({"confirmed": False}, {"review_id": "stale"}, {"folder": "../outside"}, {"folder": "C:/bad"}):
        assert client.post(url, json={**options, **invalid}).status_code in (400, 409)
    assert client.get(f"/api/papers/{job['id']}").json()["run"] is None
    assert client.post(url, json=options).status_code == 200
    state = wait(client, job["id"], lambda s: s["run"] and s["run"]["status"] != "running")
    assert state["run"]["status"] == "done"
    assert Path(state["run"]["folder"]) == Path(ready["run_root"]) / "pilot-01" / ready["paper_key"]
    assert state["run"]["steps"]["twice"]["files"] == ["02_twice/y.csv"]
    got = client.get(f"/api/papers/{job['id']}/run/file", params={"path": "02_twice/y.csv"})
    assert got.status_code == 200 and got.text.split() == ["n", "1", "1"] * 2
    assert got.headers["content-disposition"].startswith("attachment") and got.headers["x-content-type-options"] == "nosniff"
    assert "sandbox" in got.headers["content-security-policy"]
    assert client.get(f"/api/papers/{job['id']}/run/file", params={"path": "../../tools.yaml"}).status_code == 404


def test_tools_endpoint_says_what_was_found(client):
    tools = client.get("/api/tools").json()
    assert tools["exists"] and tools["settings"] == {"threads": 2}
    assert tools["programs"]["msconvert"] == {"path": "X:/nowhere/msconvert.exe", "found": False}
    assert tools["programs"]["python"]["found"]            # blank means the Python running MSFlow


def test_a_second_run_does_not_repeat_the_steps_that_finished(lib, tmp_path):
    nodes = lambda rows: [node("table", "make-table", rows=rows), node("twice", "double"), node("bad", "broken")]   # noqa: E731
    edges = [("table", "twice"), ("table", "bad")]
    first = go(lib, tmp_path, nodes("3"), edges)
    assert first["steps"]["twice"]["state"] == "done" and first["steps"]["bad"]["state"] == "failed"
    written = (tmp_path / "run" / "01_table" / "table.csv").stat().st_mtime_ns

    again = go(lib, tmp_path, nodes("3"), edges)
    for step in ("table", "twice"):
        assert again["steps"][step]["state"] == "done" and again["steps"][step]["detail"].startswith("Not run again")
        assert again["steps"][step]["files"] == first["steps"][step]["files"]
    assert (tmp_path / "run" / "01_table" / "table.csv").stat().st_mtime_ns == written
    assert again["steps"]["bad"]["detail"].startswith("The script failed")       # a failed step is tried again
    assert again["steps"]["twice"]["files"] == ["02_twice/twice_doubled.csv"]    # the marker is not passed on as a result

    (tmp_path / "run" / "01_table" / "table_uncalibrated.bin").write_text("left by a program that read the folder")
    left = go(lib, tmp_path, nodes("3"), edges)                                  # a file left later is not a changed input
    assert left["steps"]["twice"]["detail"].startswith("Not run again")
    (tmp_path / "run" / "01_table" / "table_uncalibrated.bin").unlink()

    changed = go(lib, tmp_path, nodes("5"), edges)                               # a new setting runs the step, and what reads it
    assert changed["steps"]["table"]["detail"].startswith("Wrote") and changed["steps"]["twice"]["detail"].startswith("Wrote")
    assert len((tmp_path / "run" / "02_twice" / "twice_doubled.csv").read_text().split()) == 12

    (tmp_path / "run" / "02_twice" / "twice_doubled.csv").unlink()               # its result was deleted: run it again
    gone = go(lib, tmp_path, nodes("5"), edges)
    assert gone["steps"]["table"]["detail"].startswith("Not run again") and gone["steps"]["twice"]["detail"].startswith("Wrote")


def test_a_run_folder_given_as_a_relative_path_still_gets_each_steps_files(lib, tmp_path, monkeypatch):
    # A step runs inside its own folder, so a relative output path would land in a folder nested under it.
    monkeypatch.chdir(tmp_path)
    workflow = {"nodes": [node("table", "make-table"), node("twice", "double")], "edges": [{"source": "table", "target": "twice"}]}
    final = execute.run(workflow, skills.load(lib), lib, Path("run"), TOOLS)
    assert final["status"] == "done" and final["steps"]["twice"]["files"] == ["02_twice/twice_doubled.csv"]
    assert sorted(p.name for p in (tmp_path / "run" / "01_table").iterdir() if not p.name.startswith("_")) == ["table.csv"]


def test_a_step_that_reads_many_tables_gets_one_from_each_step_that_feeds_it(lib, tmp_path):
    skill(lib, "gather", ["*.csv"], ["gathered.txt"], ["inputs*", "output*"], """
        import argparse, pathlib
        p = argparse.ArgumentParser(); p.add_argument("--inputs", nargs="+", required=True); p.add_argument("--output", required=True)
        a = p.parse_args(); pathlib.Path(a.output).write_text(" ".join(pathlib.Path(i).name for i in a.inputs))
    """)
    final = go(lib, tmp_path, [node("one", "make-table"), node("two", "make-table"), node("all", "gather", inputs="one,two")],
               [("one", "all"), ("two", "all")])
    assert final["status"] == "done", final["steps"]["all"]
    assert (tmp_path / "run" / "03_all" / "gathered.txt").read_text() == "one.csv two.csv"
    assert final["steps"]["all"]["wiring"] == ["inputs = 01_one/one.csv, 02_two/two.csv"]


def test_assignment_block_prevents_execution(lib, tmp_path):
    first = node("table", "make-table")
    first["sample_block"] = "Conflicting assignments"
    final = go(lib, tmp_path, [first, node("twice", "double")], [("table", "twice")])
    assert final["steps"]["table"]["state"] == final["steps"]["twice"]["state"] == "blocked"
    assert final["steps"]["table"]["detail"] == "Blocked by the check before the run: Conflicting assignments."
    # the step after it names where the run first stopped, and why
    assert "The first problem is at “table”" in final["steps"]["twice"]["detail"]
    assert "Conflicting assignments" in final["steps"]["twice"]["detail"]


def test_preflight_prunes_download_before_launch_and_runs_valid_branch(lib, tmp_path):
    skill(lib, "download-pride-files", [], ["*.raw"], ["output"],
          "raise AssertionError('This script must never launch')")
    snapshots = []
    final = go(lib, tmp_path, [node("get", "download-pride-files"), node("bad", "double"),
                               node("good", "make-table")], [("get", "bad")],
               on_change=lambda state: snapshots.append(state["preflight"]["bad"]["errors"]))
    assert snapshots[0] and "No upstream output" in snapshots[0][0]
    assert final["steps"]["get"]["state"] == "blocked"
    assert not final["steps"]["get"]["command"]
    # the download that was held back names the step that blocks it and that step's error
    assert "“bad” cannot run: No upstream output" in final["steps"]["get"]["detail"]
    assert final["steps"]["good"]["state"] == "done"


def test_matrix_to_normalization_to_fold_change(tmp_path):
    import json
    root = config.skills_dir()
    supplied = tmp_path / "inputs"
    supplied.mkdir()
    (supplied / "report.csv").write_text("sample,median\nA,10\n")
    (supplied / "matrix.csv").write_text("Protein,Gene,n_peptides,A,B\np1,g1,5,10,20\np2,g2,2,30,40\n")
    nodes = [node("norm", "normalize-matrix", input="report.csv", method="median", sample_columns="a.raw,b"),
             node("fold", "group-fold-change", group_dict=json.dumps({"control": ["a"], "treated": ["b"]}),
                  reference_group="control"),
             node("bad", "group-fold-change", group_dict=json.dumps({"a": ["a"], "b": ["missing"]}))]
    wf = {"nodes": nodes, "edges": [{"source": "norm", "target": t} for t in ("bad", "fold")]}
    result = execute.run(wf, skills.load(root), root, tmp_path, TOOLS)
    norm, fold, bad = [result["steps"][i] for i in ("norm", "fold", "bad")]
    assert norm["state"] == "done", norm
    assert "matrix.csv" in norm["command"] and "2 samples" in norm["log"]
    assert fold["state"] == "done", fold
    assert "_normalized.csv" in fold["command"]
    assert "missing" in bad["detail"] and not bad["command"]


def test_matrix_rejects_ambiguous_samples(tmp_path):
    from msflow.matrix_input import select
    table = tmp_path / "data.tsv"
    table.write_text("Protein\tA\tA.raw\n")
    with pytest.raises(ValueError, match="ambiguous"):
        select([table], {"sample_columns": "A"})


def test_enrichment_rejects_means_without_significance(tmp_path):
    root = config.skills_dir()
    lib = skills.load(root)
    folder = tmp_path / "enrichment"
    folder.mkdir()
    means = tmp_path / "group_fold_change.csv"
    means.write_text("Gene,log2FC\nG,1\n")
    n = node("ora", "pathway-enrichment", deg_results=means.name)
    skill_info = lib[n["skill"]]
    script = execute.script_for(root / skill_info.name)
    cmd, _, reason = execute.command(n, skill_info, script, folder, [(None, means)], sys.executable)
    assert not cmd and "significant" in reason
    good = tmp_path / "test.csv"
    good.write_text("Gene,significant,direction\nG,True,Up\n")
    cmd, _, _ = execute.command(n, skill_info, script, folder, [(None, means), (None, good)], sys.executable)
    assert str(good) in " ".join(cmd)
