import json
import os
from pathlib import Path

import pytest

from msflow_spec.pdf import Block, Document, canonical_section, load_content_list, parse_pdf

FIXTURE = Path(__file__).parent / "fixtures" / "content_list.json"
PAPER = Path("G:/UIC_PHD/MSFlow/MSFlow_copy/5_Papers/1 of 5.pdf")


@pytest.fixture
def doc() -> Document:
    return load_content_list(FIXTURE)


def test_title_is_the_level_one_heading_not_the_journal_name(doc):
    assert doc.title.startswith("Focal clusters of peri-synaptic matrix")


def test_running_heads_and_page_numbers_are_dropped_from_text(doc):
    assert "Article" not in doc.text
    assert "Cell Reports 43, 114112" not in doc.text


def test_body_text_survives(doc):
    assert "4,213 proteins" in doc.text


def test_a_section_can_be_retrieved_by_heading(doc):
    methods = doc.section("STAR Methods", "Methods")
    assert "TMT10plex" in methods
    assert "4,213 proteins" not in methods, "section must stop at the next heading"


def test_section_lookup_is_case_insensitive_and_accepts_aliases(doc):
    assert doc.section("methods") == doc.section("STAR Methods")


def test_a_missing_section_returns_empty_not_the_whole_paper(doc):
    assert doc.section("Supplementary Discussion") == ""


def test_image_blocks_contribute_no_text(doc):
    assert "images/abc.jpg" not in doc.text


# ---- top-level sections on MinerU's flat heading list -------------------------------
# MinerU labels every heading level 2, so "4. Materials and Methods" and "4.6. Protein
# Evaluation by SILAC" look alike. The boundary has to come from the heading's NAME.

def _h(text, page=0):
    return Block(type="text", text=text, level=2, page=page)


def _p(text, page=0):
    return Block(type="text", text=text, level=None, page=page)


@pytest.fixture
def mdpi() -> Document:
    """Shape of an MDPI paper (test_1.pdf): numbered sections, all headings level 2."""
    return Document(blocks=[
        Block(type="text", text="Proteomics Studies Suggest That Furoxans Inhibit SMC", level=1, page=0),
        _p("Abstract: furoxans were tested on smooth muscle cells."),
        _h("1. Introduction"), _p("Atherosclerosis is a chronic disease."),
        _h("1.1. SMCs and Atherosclerosis"), _p("SMCs migrate into the intima."),
        _h("2. Results"),
        _h("2.1. Effect of NO Donors"), _p("Compound 12 released NO."),
        _h("2.4. Effect of Furoxans on Protein Expression by SILAC"), _p("838 proteins were quantified."),
        _h("3. Discussion"), _p("SUMO1 is a hub."),
        _h("4. Materials and Methods"),
        _h("4.1. Chemicals"), _p("DMSO was from Sigma."),
        _h("4.6. Protein Evaluation by SILAC and Mass Spectrometry"), _p("Cells were grown in SILAC medium."),
        _h("4.8. Data Analysis"), _p("MaxQuant 1.3.0.5 with Trypsin/P."),
        _h("5. Conclusions"), _p("Furoxans act NO-independently."),
        _h("References"), _p("1. Smith J. Some paper. 2020."),
    ])


@pytest.mark.parametrize("heading, expected", [
    ("4. Materials and Methods", "methods"),
    ("STAR Methods", "methods"),
    ("Method details", "methods"),
    ("Experimental Procedures", "methods"),
    ("2. Results", "results"),
    ("Results and Discussion", "results"),
    ("3. Discussion", "discussion"),
    ("1. Introduction", "introduction"),
    ("5. Conclusions", "conclusions"),
    ("References", "references"),
    ("Acknowledgments", "references"),
])
def test_top_level_headings_are_recognized_with_or_without_numbering(heading, expected):
    assert canonical_section(heading) == expected


@pytest.mark.parametrize("heading", [
    "4.6. Protein Evaluation by SILAC and Mass Spectrometry",
    "2.4. Effect of Furoxans on Cellular Protein Expression",
    "Cell Reports",                       # journal name MinerU promoted to a heading
    "Results of the SILAC screen",        # a subsection that merely starts with a keyword
])
def test_subsection_and_stray_headings_are_not_boundaries(heading):
    assert canonical_section(heading) is None


def test_methods_section_spans_all_its_numbered_subsections(mdpi):
    methods = mdpi.top_sections()["methods"]
    assert "DMSO was from Sigma" in methods
    assert "MaxQuant 1.3.0.5" in methods
    assert "4.6. Protein Evaluation by SILAC" in methods, "subsection titles are kept: they say what the text is about"
    assert "838 proteins" not in methods
    assert "Furoxans act NO-independently" not in methods


def test_results_section_stops_at_discussion(mdpi):
    results = mdpi.top_sections()["results"]
    assert "Compound 12 released NO" in results
    assert "838 proteins" in results
    assert "SUMO1 is a hub" not in results


def test_front_matter_is_what_precedes_the_first_top_level_heading(mdpi):
    front = mdpi.top_sections()["front"]
    assert "furoxans were tested" in front
    assert "Atherosclerosis is a chronic disease" not in front


def test_a_paper_with_no_recognized_headings_has_only_front_matter():
    doc = Document(blocks=[_p("Some text."), _h("Odd heading"), _p("More text.")])
    assert set(doc.top_sections()) == {"front"}
    assert "More text" in doc.top_sections()["front"]


def test_figure_captions_are_part_of_the_section_that_shows_the_figure(tmp_path):
    """Plots are named in captions, not in prose: 'Figure 5. Venn diagram ...'. MinerU
    stores captions on the image/table/chart block, sometimes wrapped in <sup> tags."""
    raw = [
        {"type": "text", "text": "2. Results", "text_level": 2, "page_idx": 4},
        {"type": "text", "text": "Eleven proteins changed.", "page_idx": 4},
        {"type": "table", "img_path": "images/t.jpg", "page_idx": 10,
         "table_caption": ["Figure 5. Upper panel: Venn diagram of the 11 proteins."],
         "table_footnote": []},
        {"type": "image", "img_path": "images/f6.jpg", "page_idx": 11,
         "image_caption": ["<sup>Figure</sup> <sup>6.</sup> <sup>MetaCore</sup> <sup>network</sup>"],
         "image_footnote": []},
        {"type": "text", "text": "3. Discussion", "text_level": 2, "page_idx": 12},
        {"type": "text", "text": "SUMO1 is a hub.", "page_idx": 12},
    ]
    path = tmp_path / "c.json"
    path.write_text(json.dumps(raw), encoding="utf-8")
    results = load_content_list(path).top_sections()["results"]
    assert "Venn diagram" in results
    assert "Figure 6. MetaCore network" in results, "markup stripped, words joined"
    assert "images/" not in results


def test_the_cell_reports_fixture_yields_methods_and_results(doc):
    sections = doc.top_sections()
    assert "TMT10plex" in sections["methods"]
    assert "4,213 proteins" in sections["results"]


def test_extraction_is_cached_by_content_hash(tmp_path, monkeypatch):
    """The second call must not invoke MinerU: ~51 s per run on CPU."""
    calls = []

    def fake_run(pdf_bytes, out_dir, backend, pages):
        calls.append(backend)
        target = out_dir / "doc" / "auto"
        target.mkdir(parents=True)
        (target / "doc_content_list.json").write_text(
            FIXTURE.read_text(encoding="utf-8"), encoding="utf-8")

    monkeypatch.setattr("msflow_spec.pdf._run_mineru", fake_run)
    pdf = tmp_path / "paper.pdf"
    pdf.write_bytes(b"%PDF-1.4 fake")

    first = parse_pdf(pdf, cache_dir=tmp_path / "cache")
    second = parse_pdf(pdf, cache_dir=tmp_path / "cache")
    assert calls == ["pipeline"], "second call must hit the cache"
    assert first.title == second.title


def test_the_backend_is_always_passed_explicitly(tmp_path, monkeypatch):
    """MinerU's CLI defaults to hybrid-engine — we must never inherit a default."""
    seen = {}

    def fake_run(pdf_bytes, out_dir, backend, pages):
        seen["backend"] = backend
        target = out_dir / "doc" / "auto"
        target.mkdir(parents=True)
        (target / "doc_content_list.json").write_text("[]", encoding="utf-8")

    monkeypatch.setattr("msflow_spec.pdf._run_mineru", fake_run)
    pdf = tmp_path / "p.pdf"
    pdf.write_bytes(b"%PDF-1.4")
    parse_pdf(pdf, cache_dir=tmp_path / "c")
    assert seen["backend"] == "pipeline"


def test_importing_the_module_does_not_load_torch():
    import sys
    assert "torch" not in sys.modules, "MinerU must be imported lazily, inside the call"


@pytest.mark.skipif(not os.getenv("RUN_MINERU"),
                    reason="set RUN_MINERU=1; roughly a minute for two pages on CPU")
def test_integration_real_mineru_on_a_real_paper(tmp_path):
    doc = parse_pdf(PAPER, cache_dir=tmp_path, pages=(0, 1))
    assert doc.title and "Focal clusters" in doc.title
    assert len(doc.blocks) > 10
