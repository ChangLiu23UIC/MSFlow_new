import yaml

from agent.spec_context import build_session_spec, is_sdrf_name, spec_prompt

FILES = ["WT_rep1.raw", "WT_rep2.raw", "KO_rep1.raw", "KO_rep2.raw"]
INTENT = "Compare KO against WT and find enriched pathways"

# Inlined rather than read from disk: the spec library lives in a sibling repo, so a
# relative fixture path would couple this suite to that checkout's layout.
SDRF = (
    "source name\tcharacteristics[organism]\tcharacteristics[phenotype]\t"
    "comment[data file]\tcomment[label]\n"
    "S1\tHomo sapiens\tCS56\tData_05.wiff\tAC=MS:1002038;NT=label free sample\n"
    "S2\tHomo sapiens\tCS56\tData_06.wiff\tAC=MS:1002038;NT=label free sample\n"
    "S3\tHomo sapiens\tIgM\tData_07.wiff\tAC=MS:1002038;NT=label free sample\n"
    "S4\tHomo sapiens\tIgM\tData_08.wiff\tAC=MS:1002038;NT=label free sample\n"
)


def test_a_session_with_files_and_intent_yields_a_de_novo_spec():
    text, _ = build_session_spec("sess-1", FILES, INTENT)
    spec = yaml.safe_load(text)
    assert spec["mode"] == "de_novo"
    assert spec["objective"]["question"] == INTENT
    assert spec["inputs"]["raw_data"]["files"] == FILES


def test_the_session_id_is_recorded_on_the_spec():
    text, _ = build_session_spec("sess-1", FILES, INTENT)
    assert yaml.safe_load(text)["inputs"]["raw_data"]["session_id"] == "sess-1"


def test_groups_are_inferred_so_the_agent_is_not_guessing_the_design():
    text, _ = build_session_spec("sess-1", FILES, INTENT)
    design = yaml.safe_load(text)["experimental_design"]
    assert set(design["group_samples"]) == {"control", "treatment"}
    assert design["comparisons"]


class _Storage:
    """Minimal stand-in: the SDRF is now fetched from session storage, not passed in."""

    def __init__(self, blobs):
        self.blobs = blobs

    def download_file(self, session_id, filename):
        return self.blobs[filename]


def test_an_uploaded_sdrf_overrides_filename_inference():
    storage = _Storage({"design.sdrf.tsv": SDRF.encode("utf-8")})
    text, _ = build_session_spec("sess-1", ["Data_05.wiff", "design.sdrf.tsv"],
                                 INTENT, storage)
    design = yaml.safe_load(text)["experimental_design"]
    assert design["source"] == "sdrf"
    assert set(design["groups"]) == {"CS56", "IgM"}


def test_the_sdrf_is_not_mistaken_for_a_raw_file():
    assert is_sdrf_name("design.sdrf.tsv")
    assert not is_sdrf_name("WT_rep1.raw")
    text, _ = build_session_spec("sess-1", ["WT_1.raw", "design.sdrf.tsv"], INTENT)
    files = yaml.safe_load(text)["inputs"]["raw_data"]["files"]
    assert "design.sdrf.tsv" not in files


def test_provenance_is_returned_for_the_ui():
    _, prov = build_session_spec("sess-1", FILES, INTENT)
    assert any("manifest" in line for line in prov)


def test_the_prompt_block_carries_the_yaml_and_an_instruction():
    block = spec_prompt("mode: de_novo\n")
    assert "## Experiment Spec" in block
    assert "mode: de_novo" in block
    assert "satisf" in block.lower()   # stem: "satisfies"/"satisfy" both count


def test_no_files_and_no_intent_yields_no_spec():
    assert build_session_spec("sess-1", [], "") == (None, [])
