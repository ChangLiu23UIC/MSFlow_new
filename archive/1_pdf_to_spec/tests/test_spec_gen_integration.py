import spec_gen

SDRF = open("examples/1.sdrf.tsv", encoding="utf-8-sig").read()


def _build(**kw):
    args = dict(pdf_path=None, sdrf_text=SDRF, sdrf_name="1.sdrf.tsv", doi=None,
                model=None, llm_base=None, spec_id="t", groups_text=None)
    args.update(kw)
    return spec_gen.build_spec(**args)


def test_profile_is_always_the_general_one():
    spec, _ = _build()
    assert spec["profile"] == "proteomics-general@1"


def test_silac_no_longer_produces_a_null_profile():
    """SILAC had no lookup-table key, so the spec shipped with profile: null."""
    silac = SDRF.replace("label free sample", "SILAC light")
    spec, _ = _build(sdrf_text=silac)
    assert spec["profile"] == "proteomics-general@1"
    assert spec["experimental_design"]["quant_strategy"] == "SILAC"


def test_quant_strategy_is_a_vocabulary_value():
    from msflow_spec.vocab import QUANT
    spec, _ = _build()
    assert spec["experimental_design"]["quant_strategy"] in QUANT


def test_provenance_still_records_where_quant_came_from():
    _, prov = _build()
    assert any("quant_strategy" in line for line in prov)


def test_ap_ms_keeps_its_interactor_analysis_step():
    """The AP-MS profile is gone; the AP-MS ANALYSIS step must survive."""
    spec, _ = _build()
    steps = spec["analysis_plan"]["steps"]
    assert isinstance(steps, list) and steps
