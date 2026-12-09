from msflow_spec.manifest import read_manifest


def test_format_comes_from_the_dominant_extension():
    out = read_manifest(["a.raw", "b.raw", "notes.txt"])
    assert out["raw_format"] == "raw"


def test_mzml_keeps_its_canonical_casing():
    assert read_manifest(["x.mzML", "y.mzml"])["raw_format"] == "mzML"


def test_control_and_treatment_are_inferred_from_keywords():
    out = read_manifest(["WT_rep1.raw", "WT_rep2.raw", "KO_rep1.raw", "KO_rep2.raw"])
    assert set(out["groups"]) == {"control", "treatment"}
    assert out["groups"]["control"] == ["WT_rep1", "WT_rep2"]
    assert out["groups"]["treatment"] == ["KO_rep1", "KO_rep2"]


def test_without_keywords_grouping_falls_back_to_the_leading_token():
    out = read_manifest(["alpha_1.raw", "alpha_2.raw", "beta_1.raw", "beta_2.raw"])
    assert set(out["groups"]) == {"alpha", "beta"}


def test_plex_hint_is_read_from_batch_tokens_in_filenames():
    out = read_manifest(["LCMS_TMT1_Frac1.raw", "LCMS_TMT2_Frac1.raw"])
    assert out["plex_hint"] == 2          # two plexes seen, not a channel count


def test_no_plex_token_means_no_hint():
    assert read_manifest(["a.raw", "b.raw"])["plex_hint"] is None


def test_empty_manifest_is_safe():
    out = read_manifest([])
    assert out["files"] == [] and out["groups"] == {} and out["raw_format"] is None
