import spec_gen

FILES = ["WT_rep1.raw", "WT_rep2.raw", "WT_rep3.raw",
         "KO_rep1.raw", "KO_rep2.raw", "KO_rep3.raw"]


def _denovo(**kw):
    args = dict(pdf_path=None, sdrf_text=None, sdrf_name=None, doi=None,
                model=None, llm_base=None, spec_id="dn", groups_text=None,
                intent="Compare KO against WT and find enriched pathways",
                filenames=FILES)
    args.update(kw)
    return spec_gen.build_spec(**args)


def test_mode_is_de_novo_when_no_paper_is_supplied():
    spec, _ = _denovo()
    assert spec["mode"] == "de_novo"


def test_the_stated_intent_becomes_the_objective_without_a_model():
    spec, _ = _denovo()
    assert spec["objective"]["question"] == "Compare KO against WT and find enriched pathways"


def test_groups_and_comparisons_come_from_the_filenames():
    spec, _ = _denovo()
    design = spec["experimental_design"]
    assert set(design["group_samples"]) == {"control", "treatment"}
    assert design["comparisons"], "a two-group manifest must yield a comparison"


def test_raw_data_records_the_manifest_source_and_files():
    spec, _ = _denovo()
    raw = spec["inputs"]["raw_data"]
    assert raw["source"] == "manifest"
    assert raw["files"] == FILES
    assert raw["format"] == "raw"


def test_de_novo_has_nothing_to_verify():
    spec, _ = _denovo()
    assert spec["verification"]["mode"] == "none"
    assert not spec["verification"].get("claims")


def test_reproduce_mode_is_unaffected():
    spec, _ = spec_gen.build_spec(
        pdf_path=None, sdrf_text=open("examples/1.sdrf.tsv", encoding="utf-8-sig").read(),
        sdrf_name="1.sdrf.tsv", doi=None, model=None, llm_base=None, spec_id="r",
        groups_text=None)
    assert spec["mode"] == "reproduce"


def test_provenance_names_the_manifest_as_the_evidence():
    _, prov = _denovo()
    assert any("manifest" in line for line in prov)
