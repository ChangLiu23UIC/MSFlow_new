from pathlib import Path

import yaml

PROFILE = Path(__file__).parent.parent / "templates" / "proteomics-general.yaml"
STAGES = ["identification_and_quant", "preprocess", "quality_control",
          "differential_abundance", "interpretation", "figures"]


def test_the_general_profile_exists_and_is_the_only_one():
    templates = Path(__file__).parent.parent / "templates"
    profiles = [p.name for p in templates.glob("proteomics-*.yaml")]
    assert profiles == ["proteomics-general.yaml"]


def test_it_keeps_the_six_canonical_stages_in_order():
    prof = yaml.safe_load(PROFILE.read_text(encoding="utf-8"))
    assert [s["stage"] for s in prof["analysis"]] == STAGES


def test_isobaric_and_interactor_behaviour_survive_as_runtime_branches():
    prof = yaml.safe_load(PROFILE.read_text(encoding="utf-8"))
    decisions = prof["policy"]["decisions"]
    assert "differential_method" in decisions
    rules = yaml.dump(decisions)
    assert "data.has_controls" in rules      # AP-MS interactor scoring
    assert "data.is_isobaric" in rules       # TMT cross-plex normalisation


def test_diagnostics_define_every_variable_the_decisions_branch_on():
    prof = yaml.safe_load(PROFILE.read_text(encoding="utf-8"))
    exposed = {d["exposes"] for d in prof["diagnostics"].values()}
    referenced = {tok.strip("{}'\",:")
                  for tok in yaml.dump(prof["policy"]["decisions"]).split()
                  if tok.startswith("data.")}
    assert referenced <= exposed, referenced - exposed
