"""The page for checking papers by hand (labelling/review.py)."""
import json
import sys
from pathlib import Path

from fastapi.testclient import TestClient

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "labelling"))
import review  # noqa: E402


def folder(tmp_path):
    auto = tmp_path / "parsed" / "abc-pipeline" / "doc" / "auto"
    (auto / "images").mkdir(parents=True)
    (auto / "images" / "a.jpg").write_bytes(b"jpg")
    (tmp_path / "secret.txt").write_text("no")
    blocks = [
        {"type": "text", "text": "Methods", "text_level": 1, "page_idx": 0},
        {"type": "text", "text": "Proteins were compared with a two-sided t-test and Benjamini-Hochberg FDR below 0.05.", "page_idx": 0},
        {"type": "text", "text": "Cells were grown in flasks.", "page_idx": 0},
        {"type": "image", "img_path": "images/a.jpg", "image_caption": [], "page_idx": 1},
        {"type": "chart", "img_path": "images/a.jpg", "chart_caption": ["Figure 2. Volcano plot of treated against control cells."], "page_idx": 1},
        {"type": "table", "table_caption": ["Table 1"], "page_idx": 2,
         "table_body": "<table><tr><td colspan='2' onclick='x()'>a &lt; b</td></tr></table><script>alert(1)</script><img src=x onerror=y><!-- c --><<b>"},
    ]
    (auto / "doc_content_list.json").write_text(json.dumps(blocks), encoding="utf-8")
    papers = [{"accession": "PXD000001", "title": "T", "pdf": "pdf/PXD000001.pdf", "parsed": "parsed/abc-pipeline", "pages": 3}]
    (tmp_path / "papers.json").write_text(json.dumps(papers), encoding="utf-8")
    return tmp_path


def test_a_paper_is_shown_as_passages_figures_and_tables(tmp_path):
    client = TestClient(review.create_app(folder(tmp_path)), base_url="http://127.0.0.1:8200")
    paper = client.get("/api/papers/PXD000001").json()
    assert [p["text"][:8] for p in paper["passages"]] == ["Proteins"] and paper["passages"][0]["section"] == "Methods"
    assert len(paper["figures"]) == 1 and len(paper["figures"][0]["images"]) == 2      # the panel joins its legend
    assert paper["figures"][0]["id"] == "Figure 2"
    table = paper["tables"][0]["html"]
    assert '<td colspan="2">a &lt; b</td>' in table
    assert "<script" not in table and "onclick" not in table and "<img" not in table and "<!--" not in table


def test_labels_are_saved_per_paper_and_shown_in_the_list(tmp_path):
    client = TestClient(review.create_app(folder(tmp_path)), base_url="http://127.0.0.1:8200")
    assert client.put("/api/papers/PXD000001/labels", json={"tests": ["ANOVA"], "status": "done"}).status_code == 200
    assert json.loads((tmp_path / "labels" / "PXD000001.json").read_text(encoding="utf-8"))["tests"] == ["ANOVA"]
    assert client.get("/api/papers").json()[0]["status"] == "done"
    assert client.get("/api/papers/PXD000001").json()["labels"]["status"] == "done"
    assert client.put("/api/papers/PXD999999/labels", json={}).status_code == 404


def test_only_pictures_and_pdfs_of_the_papers_are_served(tmp_path):
    client = TestClient(review.create_app(folder(tmp_path)), base_url="http://127.0.0.1:8200")
    assert client.get("/files/parsed/abc-pipeline/doc/auto/images/a.jpg").status_code == 200
    assert client.get("/files/secret.txt").status_code == 404
    assert client.get("/files/parsed/../secret.txt").status_code == 404
    assert client.get("/files/parsed/abc-pipeline/doc/auto/doc_content_list.json").status_code == 404


def test_another_site_cannot_reach_the_page_or_save_labels(tmp_path):
    app = review.create_app(folder(tmp_path))
    assert TestClient(app, base_url="http://evil.example").get("/api/papers").status_code == 400
    client = TestClient(app, base_url="http://127.0.0.1:8200")
    assert client.put("/api/papers/PXD000001/labels", json={}, headers={"Origin": "http://evil.example"}).status_code == 403
    assert client.put("/api/papers/PXD000001/labels", json={}, headers={"Origin": "http://127.0.0.1:8200"}).status_code == 200


def test_the_models_guess_is_shown_with_the_paper_and_kept_apart_from_the_labels(tmp_path):
    root = folder(tmp_path)
    (root / "guesses").mkdir()
    (root / "guesses" / "PXD000001.json").write_text(json.dumps({"model": "m", "guess": {"tests": ["ANOVA"]}}), encoding="utf-8")
    paper = TestClient(review.create_app(root), base_url="http://127.0.0.1:8200").get("/api/papers/PXD000001").json()
    assert paper["guess"] == {"tests": ["ANOVA"]} and paper["guess_model"] == "m" and paper["labels"] == {}
    assert not (root / "labels" / "PXD000001.json").exists()
    (root / "corrected").mkdir()            # a second reader's correction takes the first guess's place
    (root / "corrected" / "PXD000001.json").write_text(json.dumps({"model": "c", "guess": {"tests": []}}), encoding="utf-8")
    paper = TestClient(review.create_app(root), base_url="http://127.0.0.1:8200").get("/api/papers/PXD000001").json()
    assert paper["guess"] == {"tests": []} and paper["guess_model"] == "c"


def test_a_guess_is_made_from_the_passages_and_the_legends(tmp_path):
    import guess
    root = folder(tmp_path)
    asked = []

    def ask(messages, schema):
        asked.append(messages[1]["content"])
        if schema is guess.PAPER:
            return json.dumps({**{k: "" for k in guess.PAPER["properties"]}, "has_stats": "yes", "tests": ["Student's t-test", "Student's t-test", "ANOVA"],
                               "quantification": [], "correction": ["Benjamini-Hochberg"], "software": ["MaxQuant"],
                               "comparisons": ["treated vs control", " "]})
        return json.dumps({"figures": [{"id": "Figure 2", "plot": "Volcano", "shows": "Mass spec data"},
                                       {"id": "Figure 9", "plot": "Other", "shows": "Not mass spec"}]})

    paper = json.loads((root / "papers.json").read_text(encoding="utf-8"))[0]
    found = guess.guess_paper(root, paper, ask)
    assert "t-test" in asked[0] and "flasks" not in asked[0] and "Volcano plot" in asked[1]
    assert found["tests"] == ["Student's t-test"] and found["comparisons"] == "treated vs control"
    assert "quantification" not in found and "p_cutoff" not in found          # nothing said, nothing filled in
    assert "software" not in found and found["correction"] == ["Benjamini-Hochberg"]   # ANOVA and MaxQuant are not in the paper
    assert found["figures"] == {"Figure 2": {"plot": "Volcano", "shows": "Mass spec data"}}   # a figure not asked about is dropped
