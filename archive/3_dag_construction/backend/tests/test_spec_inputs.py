"""Input routing: a session's files are classified and fed to the right evidence tier.

MinerU is never invoked here — extraction costs ~55 s on CPU. These tests assert that
a PDF is IDENTIFIED, downloaded, and handed to the engine as a path; the engine's own
suite covers what MinerU does with it.
"""

import asyncio
import time

import pytest
import yaml

from agent.spec_context import build_session_spec_async, classify_files

PDF_BYTES = b"%PDF-1.4 not a real pdf"
SDRF = (
    "source name\tcharacteristics[organism]\tcharacteristics[phenotype]\t"
    "comment[data file]\tcomment[label]\n"
    "S1\tHomo sapiens\tCS56\tData_05.wiff\tAC=MS:1002038;NT=label free sample\n"
    "S2\tHomo sapiens\tIgM\tData_06.wiff\tAC=MS:1002038;NT=label free sample\n"
)
PROMPT = "Reproduce the CS56 vs IgM comparison and add pathway enrichment"


class FakeStorage:
    def __init__(self, blobs=None):
        self.blobs = blobs or {}
        self.uploaded = {}

    def download_file(self, session_id, filename):
        if filename not in self.blobs:
            raise FileNotFoundError(filename)
        return self.blobs[filename]

    def upload_file(self, session_id, filename, data, content_type):
        self.uploaded[filename] = data


def test_files_are_split_into_pdf_sdrf_and_raw():
    pdf, sdrf, raw = classify_files(
        ["paper.pdf", "design.sdrf.tsv", "WT_1.raw", "KO_1.raw"]
    )
    assert pdf == "paper.pdf"
    assert sdrf == "design.sdrf.tsv"
    assert raw == ["WT_1.raw", "KO_1.raw"]


def test_a_session_with_none_of_them_classifies_cleanly():
    pdf, sdrf, raw = classify_files([])
    assert (pdf, sdrf) == (None, None) and raw == []


def test_the_pdf_is_downloaded_and_handed_to_the_engine_as_a_path(monkeypatch):
    seen = {}

    def fake_build(**kwargs):
        seen.update(kwargs)
        return {"mode": "reproduce", "inputs": {"raw_data": {}}}, ["prov"]

    monkeypatch.setattr("spec_gen.build_spec", fake_build)
    monkeypatch.setattr("spec_gen.to_yaml", lambda spec: yaml.safe_dump(spec))

    storage = FakeStorage({"paper.pdf": PDF_BYTES})
    asyncio.run(build_session_spec_async(
        "s1", ["paper.pdf", "WT_1.raw"], PROMPT, storage))

    assert seen["pdf_path"] is not None, "a PDF in the session must reach the engine"
    assert seen["pdf_path"].endswith(".pdf")
    assert seen["intent"] == PROMPT, "the user's prompt must reach the spec"
    assert seen["filenames"] == ["WT_1.raw"], "the PDF is not a raw input file"


def test_the_sdrf_is_downloaded_and_decoded(monkeypatch):
    seen = {}

    def fake_build(**kwargs):
        seen.update(kwargs)
        return {"mode": "reproduce", "inputs": {"raw_data": {}}}, []

    monkeypatch.setattr("spec_gen.build_spec", fake_build)
    monkeypatch.setattr("spec_gen.to_yaml", lambda spec: yaml.safe_dump(spec))

    storage = FakeStorage({"design.sdrf.tsv": SDRF.encode("utf-8")})
    asyncio.run(build_session_spec_async(
        "s1", ["design.sdrf.tsv", "Data_05.wiff"], PROMPT, storage))

    assert "characteristics[organism]" in seen["sdrf_text"]
    assert seen["sdrf_name"] == "design.sdrf.tsv"


def test_raw_files_only_still_works_without_storage_reads():
    """The de-novo path must not regress: no PDF, no SDRF, nothing downloaded."""
    text, _ = asyncio.run(build_session_spec_async(
        "s1", ["WT_1.raw", "WT_2.raw", "KO_1.raw", "KO_2.raw"], PROMPT, FakeStorage()))
    spec = yaml.safe_load(text)
    assert spec["mode"] == "de_novo"
    assert set(spec["experimental_design"]["group_samples"]) == {"control", "treatment"}


def test_an_sdrf_alone_drives_the_design():
    storage = FakeStorage({"design.sdrf.tsv": SDRF.encode("utf-8")})
    text, _ = asyncio.run(build_session_spec_async(
        "s1", ["design.sdrf.tsv", "Data_05.wiff", "Data_06.wiff"], PROMPT, storage))
    spec = yaml.safe_load(text)
    assert spec["experimental_design"]["source"] == "sdrf"
    assert set(spec["experimental_design"]["groups"]) == {"CS56", "IgM"}


def test_the_prompt_becomes_the_objective_in_every_mode():
    storage = FakeStorage({"design.sdrf.tsv": SDRF.encode("utf-8")})
    text, _ = asyncio.run(build_session_spec_async(
        "s1", ["design.sdrf.tsv", "Data_05.wiff"], PROMPT, storage))
    assert yaml.safe_load(text)["objective"]["question"] == PROMPT


def test_an_unreadable_pdf_does_not_sink_the_whole_spec(monkeypatch):
    """Storage hiccup on the PDF: fall back to the other evidence, do not crash."""
    storage = FakeStorage()          # download_file raises FileNotFoundError
    text, prov = asyncio.run(build_session_spec_async(
        "s1", ["paper.pdf", "WT_1.raw", "KO_1.raw"], PROMPT, storage))
    assert text is not None
    assert yaml.safe_load(text)["mode"] == "de_novo"
    assert any("pdf" in line.lower() for line in prov)


def _engine_args(monkeypatch):
    """Run one spec build and return what the engine was called with."""
    seen = {}

    def fake_build(**kwargs):
        seen.update(kwargs)
        return {"mode": "reproduce", "inputs": {"raw_data": {}}}, []

    monkeypatch.setattr("spec_gen.build_spec", fake_build)
    monkeypatch.setattr("spec_gen.to_yaml", lambda spec: yaml.safe_dump(spec))
    asyncio.run(build_session_spec_async("s1", ["WT_1.raw"], PROMPT, FakeStorage()))
    return seen


def test_a_named_model_reaches_the_engine_on_openrouter_by_default(monkeypatch):
    monkeypatch.setenv("MSFLOW_LLM_MODEL", "vendor/some-model")
    monkeypatch.delenv("MSFLOW_LLM_BASE", raising=False)

    seen = _engine_args(monkeypatch)

    assert seen["model"] == "vendor/some-model"
    assert seen["llm_base"] == "https://openrouter.ai/api/v1"


def test_the_endpoint_can_be_pointed_somewhere_else(monkeypatch):
    """OpenRouter is a default, not a commitment: a local server is one variable."""
    monkeypatch.setenv("MSFLOW_LLM_MODEL", "qwen-local")
    monkeypatch.setenv("MSFLOW_LLM_BASE", "http://localhost:8080/v1")

    seen = _engine_args(monkeypatch)

    assert seen["model"] == "qwen-local"
    assert seen["llm_base"] == "http://localhost:8080/v1"


@pytest.mark.parametrize("unset", [None, "", "   "])
def test_without_a_named_model_the_engine_runs_model_free(monkeypatch, unset):
    """No model named means no model called, even with an endpoint configured."""
    if unset is None:
        monkeypatch.delenv("MSFLOW_LLM_MODEL", raising=False)
    else:
        monkeypatch.setenv("MSFLOW_LLM_MODEL", unset)
    monkeypatch.setenv("MSFLOW_LLM_BASE", "https://openrouter.ai/api/v1")

    seen = _engine_args(monkeypatch)

    assert seen["model"] is None
    assert seen["llm_base"] is None


@pytest.mark.asyncio
async def test_the_build_does_not_block_the_event_loop(monkeypatch):
    """A 55 s extraction on the loop would stall every other request."""
    def slow_build(**kwargs):
        time.sleep(0.3)
        return {"mode": "reproduce", "inputs": {"raw_data": {}}}, []

    monkeypatch.setattr("spec_gen.build_spec", slow_build)
    monkeypatch.setattr("spec_gen.to_yaml", lambda spec: yaml.safe_dump(spec))

    ticks = 0

    async def heartbeat():
        nonlocal ticks
        for _ in range(20):
            await asyncio.sleep(0.02)
            ticks += 1

    beat = asyncio.create_task(heartbeat())
    await build_session_spec_async("s1", ["WT_1.raw"], PROMPT, FakeStorage())
    await beat
    assert ticks > 5, "the loop was blocked during the spec build"
