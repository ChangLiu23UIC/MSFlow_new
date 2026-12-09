"""What the analysis prompt tells the model about the vocabulary."""

import llm
import spec_gen


def _capture(monkeypatch, reply="deg"):
    seen = {}

    def fake_chat(base_url, model, system, user, **kw):
        seen["system"], seen["user"] = system, user
        return reply

    monkeypatch.setattr(llm, "chat", fake_chat)
    return seen


def test_each_vocabulary_name_comes_with_its_definition(monkeypatch):
    """Bare names invite guesses: 'differential abundance' in the paper was read as
    abundance_comparison, not deg. The model needs to know what each name means."""
    seen = _capture(monkeypatch)
    defs = {"deg": "statistical test of protein abundance between conditions",
            "venn": "overlap of protein lists"}
    llm.extract_analyses("http://x", "m", "TEXT", ["deg", "venn"], definitions=defs)
    assert "deg: statistical test of protein abundance between conditions" in seen["system"]
    assert "venn: overlap of protein lists" in seen["system"]


def test_the_answer_is_still_parsed_from_bare_names(monkeypatch):
    _capture(monkeypatch, reply="deg, venn")
    out = llm.extract_analyses("http://x", "m", "TEXT", ["deg", "venn", "pca"],
                               definitions={"deg": "d", "venn": "v", "pca": "p"})
    assert out == ["deg", "venn"]


def test_spec_gen_defines_every_analysis_type_it_offers():
    assert set(spec_gen.ANALYSIS_DEFINITIONS) == set(spec_gen._ANALYSIS_VOCAB)
    assert all(len(d) > 20 for d in spec_gen.ANALYSIS_DEFINITIONS.values())
