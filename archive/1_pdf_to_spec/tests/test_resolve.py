from msflow_spec.resolve import Resolution, provenance, resolve_slots
from msflow_spec.slots import SLOTS, Slot


def _providers(**kwargs):
    """Build a provider table from {tier: {path: value}} pairs."""
    return {tier: (lambda path, m=mapping: m.get(path)) for tier, mapping in kwargs.items()}


SLOT = Slot(path="experimental_design.quant_strategy",
            tiers={"reproduce": ("sdrf", "regex", "extract"),
                   "de_novo": ("sdrf", "manifest", "extract")})


def test_first_tier_that_answers_wins():
    providers = _providers(
        sdrf={"experimental_design.quant_strategy": "TMT-10plex"},
        regex={"experimental_design.quant_strategy": "LFQ"},
    )
    [res] = resolve_slots([SLOT], providers, "reproduce")
    assert res.value == "TMT-10plex"
    assert res.tier == "sdrf"


def test_resolution_falls_through_silent_tiers():
    providers = _providers(
        sdrf={}, regex={"experimental_design.quant_strategy": "LFQ"},
    )
    [res] = resolve_slots([SLOT], providers, "reproduce")
    assert (res.value, res.tier) == ("LFQ", "regex")


def test_unresolved_slot_is_null_with_no_tier():
    [res] = resolve_slots([SLOT], _providers(sdrf={}, regex={}), "reproduce")
    assert res.value is None and res.tier is None


def test_mode_changes_which_tiers_are_consulted():
    """regex is not a de_novo tier: there is no paper to pattern-match."""
    providers = _providers(
        sdrf={}, regex={"experimental_design.quant_strategy": "LFQ"},
        manifest={"experimental_design.quant_strategy": "TMT-6plex"},
    )
    [res] = resolve_slots([SLOT], providers, "de_novo")
    assert (res.value, res.tier) == ("TMT-6plex", "manifest")


def test_a_missing_provider_is_skipped_not_an_error():
    providers = _providers(sdrf={})       # no 'regex' or 'extract' provider at all
    [res] = resolve_slots([SLOT], providers, "reproduce")
    assert res.value is None


def test_provider_returning_a_flag_tuple_records_the_flag():
    providers = {"sdrf": lambda path: ("iTRAQ", "review")}
    [res] = resolve_slots([SLOT], providers, "reproduce")
    assert res.value == "iTRAQ" and res.flag == "review"


def test_provenance_is_human_readable_and_names_the_tier():
    res = [Resolution(path="inputs.fasta.organism", value="Homo sapiens",
                      tier="sdrf", flag=None)]
    assert provenance(res) == ["inputs.fasta.organism: sdrf -> Homo sapiens"]


def test_provenance_marks_review_and_abstention():
    res = [Resolution("a.b", "iTRAQ", "sdrf", "review"),
           Resolution("c.d", None, None, None)]
    assert provenance(res) == ["a.b: sdrf -> iTRAQ [REVIEW]",
                               "c.d: unresolved -> null"]


def test_every_registered_slot_declares_tiers_for_every_mode():
    for slot in SLOTS:
        assert set(slot.tiers) == {"reproduce", "de_novo"}, slot.path
        for mode, tiers in slot.tiers.items():
            assert isinstance(tiers, tuple) and tiers, (slot.path, mode)


def test_de_novo_states_its_objective_rather_than_extracting_it():
    objective = next(s for s in SLOTS if s.path == "objective.question")
    assert objective.tiers["de_novo"] == ("input",)
    assert "extract" in objective.tiers["reproduce"]
