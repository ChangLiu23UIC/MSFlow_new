import pytest

from msflow_spec import vocab


def test_plexed_families_resolve_to_exact_vocabulary_members():
    assert vocab.normalize_quant("iTRAQ", 8) == ("iTRAQ-8plex", None)
    assert vocab.normalize_quant("iTRAQ", 4) == ("iTRAQ-4plex", None)
    assert vocab.normalize_quant("TMT", 10) == ("TMT-10plex", None)
    assert vocab.normalize_quant("TMT", 16) == ("TMT-16plex", None)


def test_label_free_families_ignore_channel_count():
    assert vocab.normalize_quant("LFQ", None) == ("LFQ", None)
    assert vocab.normalize_quant("LFQ", 1) == ("LFQ", None)
    assert vocab.normalize_quant("SILAC", 3) == ("SILAC", None)


def test_illegal_plex_flags_review_and_never_snaps():
    value, flag = vocab.normalize_quant("iTRAQ", 9)
    assert value == "iTRAQ"          # the family, NOT iTRAQ-8plex
    assert flag == "review"
    assert vocab.is_underspecified(value)


def test_isobaric_family_without_channel_count_is_underspecified():
    assert vocab.normalize_quant("TMT", None) == ("TMT", "review")


def test_unknown_family_resolves_to_nothing():
    assert vocab.normalize_quant(None, 10) == (None, None)
    assert vocab.normalize_quant("magic", 10) == (None, None)


def test_every_resolved_value_is_in_the_closed_vocabulary():
    for family, n in [("TMT", 6), ("TMT", 11), ("TMT", 18), ("iTRAQ", 4), ("LFQ", None)]:
        value, _ = vocab.normalize_quant(family, n)
        assert value in vocab.QUANT


@pytest.mark.parametrize("text,expected", [
    ("samples were labelled with TMT10plex reagent", "TMT-10plex"),
    ("TMT 16-plex was used", "TMT-16plex"),
    ("iTRAQ 8-plex labelling", "iTRAQ-8plex"),
    ("a label-free DDA experiment", "LFQ"),
])
def test_quant_from_text_reads_plex_out_of_prose(text, expected):
    assert vocab.quant_from_text(text)[0] == expected


def test_tmtpro_is_ambiguous_and_flagged():
    value, flag = vocab.quant_from_text("TMTpro labelling was performed")
    assert value == "TMT"
    assert flag == "review"


def test_quant_from_text_abstains_on_silence():
    assert vocab.quant_from_text("no labelling information here") == (None, None)
