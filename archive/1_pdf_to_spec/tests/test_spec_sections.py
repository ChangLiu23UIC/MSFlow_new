"""Each model prompt reads the part of the paper that answers it.

Before this, every prompt got text[:4500] — the title, abstract and the start of the
introduction — so search parameters (in Methods) and plots (in Results captions) were
never seen. The split comes from `Document.top_sections()`; this file checks the plumbing
from there to the prompts, with the model faked.
"""

import pytest

import spec_gen
from msflow_spec.pdf import Block, Document


def _h(text):
    return Block(type="text", text=text, level=2, page=0)


def _p(text):
    return Block(type="text", text=text, level=None, page=0)


PAPER = Document(blocks=[
    Block(type="text", text="Furoxans and the SMC proteome", level=1, page=0),
    _p("ABSTRACT-TEXT: furoxans were compared with vehicle in smooth muscle cells."),
    _h("1. Introduction"), _p("INTRO-TEXT: atherosclerosis background."),
    _h("2. Results"),
    _h("2.4. Protein Expression by SILAC"), _p("RESULTS-TEXT: 838 proteins quantified."),
    Block(type="image", text="Figure 5. Venn diagram of the 11 common proteins.", level=None, page=0),
    _h("3. Discussion"), _p("DISCUSSION-TEXT: SUMO1 is a hub."),
    _h("4. Materials and Methods"),
    _h("4.8. Data Analysis"), _p("METHODS-TEXT: MaxQuant 1.3.0.5 with Trypsin/P, 7 ppm."),
    _h("References"), _p("REFS-TEXT: 1. Smith 2020."),
])

FLAT = Document(blocks=[
    _p("ABSTRACT-TEXT: no headings MinerU recognised."),
    _h("Weird heading"), _p("BODY-TEXT: MaxQuant was used."),
])


@pytest.fixture
def seen(monkeypatch):
    """Fake the paper and every model call; record the text each prompt received."""
    seen: dict[str, str] = {}

    def record(name, ret):
        def f(base, model, text, *a, **k):
            seen[name] = text
            return ret
        return f

    for name, ret in [("extract_methods", {}), ("extract_organism", None),
                      ("classify_experiment", None), ("extract_objective", None),
                      ("summarize", None), ("extract_claims", []),
                      ("extract_analyses", []), ("extract_groups", [])]:
        monkeypatch.setattr(spec_gen.llm, name, record(name, ret))
    return seen


def _build(monkeypatch, doc):
    monkeypatch.setattr(spec_gen, "read_paper", lambda path: doc)
    return spec_gen.build_spec(pdf_path="paper.pdf", sdrf_text=None, doi=None,
                               model="m", llm_base="http://llm", spec_id="t")


def test_search_parameters_are_read_from_the_methods_section(monkeypatch, seen):
    _build(monkeypatch, PAPER)
    assert "METHODS-TEXT" in seen["extract_methods"]
    assert "ABSTRACT-TEXT" not in seen["extract_methods"]
    assert "DISCUSSION-TEXT" not in seen["extract_methods"]


def test_analyses_are_read_from_results_and_methods_including_captions(monkeypatch, seen):
    _build(monkeypatch, PAPER)
    text = seen["extract_analyses"]
    assert "RESULTS-TEXT" in text and "METHODS-TEXT" in text
    assert "Venn diagram" in text
    assert "INTRO-TEXT" not in text and "DISCUSSION-TEXT" not in text


def test_claims_and_groups_are_read_from_the_results(monkeypatch, seen):
    _build(monkeypatch, PAPER)
    assert "RESULTS-TEXT" in seen["extract_claims"]
    assert "INTRO-TEXT" not in seen["extract_claims"]
    assert "RESULTS-TEXT" in seen["extract_groups"]


def test_question_and_summary_still_read_the_front_matter(monkeypatch, seen):
    _build(monkeypatch, PAPER)
    for name in ("extract_objective", "summarize"):
        assert "ABSTRACT-TEXT" in seen[name]
        assert "METHODS-TEXT" not in seen[name]


def test_organism_and_experiment_type_read_front_matter_plus_methods(monkeypatch, seen):
    """Species and design can be stated in either place (human cells, human database)."""
    _build(monkeypatch, PAPER)
    for name in ("extract_organism", "classify_experiment"):
        assert "ABSTRACT-TEXT" in seen[name] and "METHODS-TEXT" in seen[name]


def test_without_recognised_sections_every_prompt_gets_the_whole_text(monkeypatch, seen):
    _build(monkeypatch, FLAT)
    for text in seen.values():
        assert "ABSTRACT-TEXT" in text and "BODY-TEXT" in text


def test_provenance_says_which_sections_were_found(monkeypatch, seen):
    _, prov = _build(monkeypatch, PAPER)
    assert any("sections:" in p and "methods" in p and "results" in p for p in prov)


# ---- focus: a long section is cut to its proteomics paragraphs ----------------------

CHEM = "4.1. Chemicals\nDMSO and MEM were from Sigma. " + "Buffers were prepared daily. " * 40
MS = "4.6. Protein Evaluation by SILAC and Mass Spectrometry\nCells were grown in SILAC medium and peptides were analysed on a Q-Exactive. " + "Columns were washed. " * 40
WB = "4.5. Western Blotting\nMembranes were incubated with antibodies overnight. " + "Bands were quantified. " * 40


def test_a_section_that_fits_is_sent_whole():
    assert spec_gen.focus_proteomics("short methods text", limit=1000) == "short methods text"


def test_a_long_section_keeps_proteomics_paragraphs_with_their_headings():
    text = "\n".join([CHEM, WB, MS])
    out = spec_gen.focus_proteomics(text, limit=len(MS) + 200)
    assert "Q-Exactive" in out
    assert "4.6. Protein Evaluation by SILAC" in out, "the subsection heading travels with its paragraph"
    assert "antibodies overnight" not in out
    assert "DMSO" not in out


def test_focus_never_exceeds_the_limit():
    text = "\n".join([MS] * 10)
    assert len(spec_gen.focus_proteomics(text, limit=500)) <= 500
