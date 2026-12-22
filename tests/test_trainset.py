"""The training examples hold only what the model can see, and the scorer counts what it should."""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "labelling"))
import score  # noqa: E402
import trainset  # noqa: E402


def test_a_text_is_kept_only_when_its_numbers_and_half_its_words_are_in_the_source():
    source = "Proteins with an adjusted p-value below 0.05 and a fold change above 2 were called significant."
    assert trainset.supported("adjusted p-value < 0.05", source)
    assert not trainset.supported("adjusted p-value < 0.01", source)             # a number the source does not have
    assert not trainset.supported("median normalisation across channels", source)


def test_a_quote_comes_back_as_the_source_writes_it():
    source = "Missing values were   imputed (k-nearest\nneighbours) before testing."
    assert trainset.span("imputed k nearest neighbours", source) == "imputed (k-nearest neighbours"
    assert trainset.span("imputed from a normal distribution", source) is None


def test_the_form_keeps_what_the_excerpt_supports():
    form = {"has_stats": "yes", "tests": ["Student's t-test", "Moderated t-test (limma)"], "software": ["Perseus"],
            "p_cutoff": "p < 0.05", "fc_cutoff": "fold change > 4", "comparisons": "treated vs control\nmutant vs wild type"}
    target = trainset.form_target(form, "A two-sided t-test (p < 0.05) compared treated and control samples in Perseus.")
    assert list(target) == list(trainset.guess.PAPER["properties"])              # the schema's fields, in its order
    assert target["tests"] == ["Student's t-test"] and target["software"] == ["Perseus"]
    assert target["p_cutoff"] == "p < 0.05" and target["fc_cutoff"] == ""
    assert target["comparisons"] == ["treated vs control"]


def test_methods_are_one_per_capability_with_a_quote_from_the_excerpt():
    methods = [{"kind": "test", "name": "limma moderated t-test", "data": "mass spec", "quote": "tested with limma"},
               {"kind": "test", "name": "limma with blocking", "data": "mass spec", "quote": "limma again"},
               {"kind": "plot", "name": "volcano plot", "data": "mass spec", "quote": "not in the excerpt at all"},
               {"kind": "test", "name": "ANOVA", "data": "other", "quote": "ANOVA of the blots"}]
    target = trainset.methods_target(methods, "Proteins were tested with limma. ANOVA of the blots.")
    assert target == {"methods": [{"capability": "limma moderated t-test", "quote": "tested with limma"}]}
    assert set(trainset.METHODS["properties"]["methods"]["items"]["properties"]["capability"]["enum"]) == set(trainset.CAPABILITIES)
    assert "other" not in trainset.CAPABILITIES and all(f"- {c}" in trainset.METHODS_PROMPT for c in trainset.CAPABILITIES)


def test_the_split_is_fixed_and_keeps_papers_apart():
    groups = {"yes": [f"PXD{n:06d}" for n in range(80)], "no": [f"PXD9{n:05d}" for n in range(20)]}
    parts = trainset.split_of(groups)
    assert parts == trainset.split_of(groups)
    for group, share in (("yes", 80), ("no", 20)):
        counts = [sum(parts[a] == part for a in groups[group]) for part in ("train", "val", "test")]
        assert counts == [share * 7 // 10, share // 10, share * 2 // 10]


def _row(task, target, user="the excerpt says tested with limma here"):
    return {"accession": "PXD1", "task": task, "system": "", "user": user, "target": json.dumps(target)}


def test_the_scorer_counts_choices_methods_and_figures():
    form = {key: "" for key in score.TEXTS} | {key: [] for key in score.LISTS} | {"has_stats": "yes"}
    form |= {"tests": ["ANOVA", "Welch's t-test"], "p_cutoff": "p < 0.05"}
    rows = [_row("form", form),
            _row("methods", {"methods": [{"capability": "limma moderated t-test", "quote": "x"}, {"capability": "volcano plot", "quote": "y"}]}),
            _row("figures", {"figures": [{"id": "Fig. 1", "plot": "Volcano", "shows": "Mass spec data"},
                                         {"id": "Fig. 2", "plot": "Heatmap", "shows": "Not mass spec"}]})]
    answers = {
        ("PXD1", "form"): "```json\n" + json.dumps({"has_stats": "yes", "tests": ["ANOVA", "Paired t-test"], "normalization": "median"}) + "\n```",
        ("PXD1", "methods"): json.dumps({"methods": [{"capability": "limma moderated t-test", "quote": "tested with limma"},
                                                     {"capability": "ROTS", "quote": "made up"}]}),
        ("PXD1", "figures"): json.dumps({"figures": [{"id": "Fig. 1", "plot": "Volcano", "shows": "Partly mass spec"}]}),
    }
    n = score.score(rows, answers)
    assert n["form json"] == 1 and n["has_stats right"] == 1
    assert (n["tests wanted"], n["tests given"], n["tests right"]) == (2, 2, 1)
    assert n["texts filled as wanted"] == len(score.TEXTS) - 2                   # p_cutoff missed, normalization made up
    assert (n["capabilities wanted"], n["capabilities given"], n["capabilities right"]) == (2, 2, 1)
    assert (n["quotes given"], n["quotes in the excerpt"]) == (2, 1)
    assert (n["figures"], n["plot right"], n["shows right"]) == (2, 1, 0)
    assert score.lines(n)[1] == ("form: has statistics right", "1/1 (100%)")


def test_an_answer_that_is_not_json_is_wrong_everywhere():
    n = score.score([_row("methods", {"methods": [{"capability": "volcano plot", "quote": "x"}]})], {("PXD1", "methods"): "I think"})
    assert n["methods json"] == 0 and n["capabilities right"] == 0 and n["capabilities wanted"] == 1
