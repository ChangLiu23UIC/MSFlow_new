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
