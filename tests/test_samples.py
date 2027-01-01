from msflow.samples import manifest, lookup

HEADER = "source name\tcomment[data file]\tcharacteristics[organism]\tfactor value[condition]\tcomment[label]\n"


def test_filename_boundaries_and_unknown():
    a, b, c = manifest(["human-Ctrl1.raw", "mouse_untreated2.raw", "contract_A01.raw"], [])["rows"]
    assert (a["species"], a["condition"]) == ("Homo sapiens", "control")
    assert a["species_source"] == "filename" and a["review"]
    assert b["condition"] == "untreated"
    assert not c["species"] and not c["condition"]


def test_sdrf_priority_and_channels():
    t = HEADER + "a\tpath/mouse_ctrl.raw\tHomo sapiens\ttreated\t126\nb\tmouse_ctrl.raw\tMus musculus\tcontrol\t127\n"
    a, b = manifest(["MOUSE_ctrl.raw.gz"], [("study.sdrf.tsv", t)])["rows"]
    assert a["species"] == "Homo sapiens" and a["condition"] == "condition=treated"
    assert a["evidence"].endswith("row 2") and len(a["review"]) == 3
    assert b["channel"] == "127" and b["species_source"] == "SDRF"


def test_partial_sdrf(monkeypatch):
    import io
    entries = [{"fileName": "study.sdrf.tsv"}, {"fileName": "X_trt.raw"}]
    t = HEADER + "x\tX_trt.raw\tMus musculus\tnot available\t\n"
    monkeypatch.setattr("msflow.samples.runpy.run_path", lambda path: {
        "file_list": lambda acc: entries, "https_address": lambda e: "fixture",
        "fetch": lambda url, timeout: io.BytesIO(t.encode())})
    row = lookup("PXD000001", [])["rows"][0]
    assert row["species_source"] == "SDRF"
    assert row["condition_source"] == "filename" and row["condition"] == "treated"


def test_assignment_conflicts_and_species_do_not_pool():
    from msflow.sample_plan import plan
    table = HEADER + "s1\tmouse_ctrl.raw\tHomo sapiens\tcontrol\t\n"
    mapping = manifest(["mouse_ctrl.raw", "mouse_trt.raw"], [("a.sdrf.tsv", table)])
    spec = {"dataset": {"sample_manifest": mapping}}
    issues = " ".join(plan(spec)["issues"])
    assert "conflicting" in issues and "species" in issues
    assert plan({"dataset": {"sample_manifest": {"rows": []}}})["issues"]
    assert plan({"dataset": {}}) is None


def test_explicit_sdrf_experiment_overrides_filename():
    from msflow.sample_plan import plan
    text = HEADER.strip() + "\tcomment[experiment]\n"
    text += "a\tMSQ1_ctrl.raw\tHomo sapiens\tcontrol\t\tstudy A\n"
    text += "b\tMSQ2_trt.raw\tHomo sapiens\ttreated\t\tstudy A\n"
    mapping = manifest(["MSQ1_ctrl.raw", "MSQ2_trt.raw"], [("a.sdrf.tsv", text)])
    result = plan({"dataset": {"sample_manifest": mapping}})
    assert result["summary"]["control"]["experiment"] == "study A"
    assert not result["issues"]


def test_paper_specific_labels_and_unrelated_assay():
    from msflow.samples import ground_conditions
    from msflow.sample_plan import plan
    source = manifest(["mouse_DMSO_1.raw", "mouse_KO1.raw"], [])
    result = ground_conditions(source, {"a": "DMSO", "b": "knockout"},
                               "LC-MS measured DMSO samples. Microscopy used knockout cells.")
    a, b = result["rows"]
    assert a["condition"] == "DMSO" and "LC-MS" in a["paper_evidence"]
    assert "paper_evidence" not in b
    assert any("Confirm filename" in i for i in plan({"dataset": {"sample_manifest": result}})["issues"])
    assert not source["rows"][0]["condition"]


def test_metadata_fills_sdrf_and_survives_paper_matching():
    from msflow.samples import ground_conditions
    sdrf = HEADER + "a\tA.raw\tHomo sapiens\tnot available\t\n"
    meta = "Raw File,Species,Condition\nA,Mus musculus,Drug X\n"
    m = manifest(["A.raw"], [("metadata.csv", meta), ("study.sdrf.tsv", sdrf)])
    row = ground_conditions(m, {}, "")["rows"][0]
    assert row["species"] == "Homo sapiens" and row["species_source"] == "SDRF"
    assert row["condition"] == "Drug X" and row["condition_source"] == "PRIDE metadata"
    assert "metadata.csv row 2" in row["evidence"]
    assert any("Mus musculus" in flag for flag in row["review"])


def test_metadata_discovery_and_ambiguous_stem(monkeypatch):
    import io
    entries = [{"fileName": "info.txt", "fileCategory": {"value": "METADATA"}},
               {"fileName": "A.raw"}, {"fileName": "A.mzML"}, {"fileName": "B.raw"}]
    text = b"Filename\tGroup\nA\tcase\nB\tvehicle\n"
    monkeypatch.setattr("msflow.samples.runpy.run_path", lambda path: {
        "file_list": lambda acc: entries, "https_address": lambda e: "fixture",
        "fetch": lambda url, timeout: io.BytesIO(text)})
    result = lookup("PXD000001", [])
    a, duplicate, b = result["rows"]
    assert not a["condition"] and not duplicate["condition"] and result["warnings"]
    assert b["condition"] == "vehicle" and b["evidence"] == "info.txt row 3"


def test_metadata_workbook():
    import io
    import pytest
    from msflow.repository_metadata import sheets
    book = pytest.importorskip("openpyxl").Workbook()
    book.active.append(["Raw filename", "Treatment", "Organism"])
    book.active.append(["B.raw", "vehicle", "Mus musculus"])
    buf = io.BytesIO()
    book.save(buf)
    result = manifest(["B.raw"], sheets("sample_sheet.xlsx", buf.getvalue()))
    row = result["rows"][0]
    assert row["condition"] == "vehicle" and row["species"] == "Mus musculus"
    assert "Sheet" in row["evidence"]


def test_metadata_limits_are_counted_as_read():
    import io, openpyxl, pytest
    from msflow import repository_metadata, samples
    book = openpyxl.Workbook()
    for i in range(30):
        book.active.append([f"f{i}.raw", "control"])
    data = io.BytesIO(); book.save(data)
    assert len(list(repository_metadata.sheets("design.xlsx", data.getvalue()))[0][1].splitlines()) == 30
    old = repository_metadata.MAX_CELLS
    repository_metadata.MAX_CELLS = 20
    try:
        with pytest.raises(ValueError):
            list(repository_metadata.sheets("design.xlsx", data.getvalue()))
    finally:
        repository_metadata.MAX_CELLS = old
    table = "file\tcondition\tchannel\n" + "".join(f"a.raw\tx\tc{i}\n" for i in range(samples.MAX_ROWS_PER_FILE + 1))
    result = manifest(["a.raw"], [("design.tsv", table)])
    assert any("rows for one file" in w for w in result["warnings"])

    long = manifest(["a.raw"], [("design.tsv", "file\tcondition\na.raw\t" + "x" * 5000 + "\n")])
    assert len(long["rows"][0]["condition"]) == repository_metadata.MAX_VALUE
    many = "file\tcondition\tchannel\n" + "".join(f"a.raw\tx\tc{i}\n" for i in range(400))
    noisy = manifest(["a.raw"], [("design.tsv", many)])
    assert len(noisy["rows"]) == 400 and all(len(r["review"]) <= samples.MAX_FLAGS + 4 for r in noisy["rows"])
    old = samples.MAX_PAIRS
    samples.MAX_PAIRS = 1000
    try:
        with pytest.raises(ValueError):
            manifest(["a.raw"], [("design.tsv", many)])
    finally:
        samples.MAX_PAIRS = old
    # a conflict after many agreeing rows is still seen, and still blocks
    from msflow.sample_plan import plan
    late = "file\tcondition\n" + "a.raw\tcontrol\n" * 60 + "a.raw\ttreated\n"
    result = manifest(["a.raw"], [("design.tsv", late)])
    assert any(f.startswith("Check condition") for f in result["rows"][0]["review"])
    assert any("conflicting" in i for i in plan({"dataset": {"sample_manifest": result}})["issues"])
    wide = "comment[data file]\t" + "\t".join(f"factor value[f{i}]" for i in range(600)) + "\na.raw\n"
    assert any("columns" in w for w in manifest(["a.raw"], [("x.sdrf.tsv", wide)])["warnings"])


def test_a_file_with_no_known_condition_blocks_grouped_steps_but_not_matrix_steps():
    from msflow import config, sample_plan, skills
    row = {"species": "", "species_source": "unknown", "condition": "", "condition_source": "unknown",
           "review": ["Missing condition", "Check condition against the paper's MS experiment"]}
    spec = {"dataset": {"sample_manifest": {"rows": [dict(row, file=f"CML-{i}.raw") for i in (1, 2, 3, 4)]}}}
    summary = {"id": "processing", "skill": "summarize-to-protein", "parameters": {}}
    test = {"id": "differential", "skill": "statistical-testing", "parameters": {}}
    sample_plan.bind([summary, test], spec, skills.load(config.skills_dir()))
    assert "sample_block" not in summary
    assert summary["parameters"]["sample_columns"] == "CML-1,CML-2,CML-3,CML-4"
    assert "Resolve conflicting sample metadata" in test["sample_block"]
    assert "No condition is known for 4 of 4 files (CML-1.raw" in test["sample_block"]
    assert "dataset.sample_manifest.rows" in test["sample_block"]

    conflict = dict(row, review=["Check unmatched channel in sdrf.tsv"])
    spec["dataset"]["sample_manifest"]["rows"][0] = dict(conflict, file="CML-1.raw")
    sample_plan.bind([summary], spec, skills.load(config.skills_dir()))
    assert "sample_block" in summary
