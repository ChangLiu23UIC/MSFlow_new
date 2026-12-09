"""How the extractor reaches MinerU: in-process, or via the CLI in another env.

MinerU's dependency tree conflicts with some hosts (transformers pins
huggingface-hub <1.0, which full pydantic-ai 1.x cannot accept). Shelling out to the
CLI lets such a host use MinerU without sharing its dependency graph.
"""

import json

import pytest

from msflow_spec import pdf as pdfmod

CONTENT_LIST = [
    {"type": "text", "text": "A Paper Title", "text_level": 1, "page_idx": 0},
    {"type": "text", "text": "Body text here.", "page_idx": 0},
]


def _out_dir_from(cmd):
    """The CLI writes under whatever -o names; mirror that."""
    import pathlib as _p
    return _p.Path(cmd[cmd.index("-o") + 1])


def _fake_cli_output(out_dir):
    target = out_dir / "doc" / "auto"
    target.mkdir(parents=True, exist_ok=True)
    (target / "doc_content_list.json").write_text(
        json.dumps(CONTENT_LIST), encoding="utf-8")


def test_the_cli_is_used_when_mineru_cannot_be_imported(tmp_path, monkeypatch):
    calls = []

    def fake_run(cmd, **kwargs):
        calls.append(cmd)
        _fake_cli_output(_out_dir_from(cmd))

        class R:
            returncode = 0
            stdout = ""
            stderr = ""
        return R()

    monkeypatch.setattr(pdfmod, "_mineru_importable", lambda: False)
    monkeypatch.setattr(pdfmod, "_mineru_executable", lambda: "mineru")
    monkeypatch.setattr(pdfmod.subprocess, "run", fake_run)

    pdf = tmp_path / "p.pdf"
    pdf.write_bytes(b"%PDF-1.4")
    doc = pdfmod.parse_pdf(pdf, cache_dir=tmp_path / "cache")

    assert doc.title == "A Paper Title"
    assert calls, "the CLI was never invoked"
    cmd = calls[0]
    assert "-b" in cmd and cmd[cmd.index("-b") + 1] == "pipeline", (
        "the CLI defaults to hybrid-engine; the backend must be explicit")


def test_a_page_range_is_passed_to_the_cli(tmp_path, monkeypatch):
    captured = {}

    def fake_run(cmd, **kwargs):
        captured["cmd"] = cmd
        _fake_cli_output(_out_dir_from(cmd))

        class R:
            returncode = 0
            stdout = ""
            stderr = ""
        return R()

    monkeypatch.setattr(pdfmod, "_mineru_importable", lambda: False)
    monkeypatch.setattr(pdfmod, "_mineru_executable", lambda: "mineru")
    monkeypatch.setattr(pdfmod.subprocess, "run", fake_run)

    pdf = tmp_path / "p.pdf"
    pdf.write_bytes(b"%PDF-1.4")
    pdfmod.parse_pdf(pdf, cache_dir=tmp_path / "cache", pages=(0, 1))
    cmd = captured["cmd"]
    assert "-s" in cmd and "-e" in cmd


def test_a_failing_cli_reports_its_stderr(tmp_path, monkeypatch):
    def fake_run(cmd, **kwargs):
        class R:
            returncode = 1
            stdout = ""
            stderr = "model weights missing"
        return R()

    monkeypatch.setattr(pdfmod, "_mineru_importable", lambda: False)
    monkeypatch.setattr(pdfmod, "_mineru_executable", lambda: "mineru")
    monkeypatch.setattr(pdfmod.subprocess, "run", fake_run)

    pdf = tmp_path / "p.pdf"
    pdf.write_bytes(b"%PDF-1.4")
    with pytest.raises(RuntimeError, match="model weights missing"):
        pdfmod.parse_pdf(pdf, cache_dir=tmp_path / "cache")


def test_no_mineru_at_all_says_how_to_fix_it(tmp_path, monkeypatch):
    monkeypatch.setattr(pdfmod, "_mineru_importable", lambda: False)
    monkeypatch.setattr(pdfmod, "_mineru_executable", lambda: None)

    pdf = tmp_path / "p.pdf"
    pdf.write_bytes(b"%PDF-1.4")
    with pytest.raises(RuntimeError, match="mineru"):
        pdfmod.parse_pdf(pdf, cache_dir=tmp_path / "cache")


def test_in_process_is_preferred_when_available(tmp_path, monkeypatch):
    used = []

    monkeypatch.setattr(pdfmod, "_mineru_importable", lambda: True)
    monkeypatch.setattr(pdfmod, "_mineru_executable", lambda: "mineru")
    monkeypatch.setattr(
        pdfmod, "_run_mineru_inprocess",
        lambda *a, **k: (used.append("inproc"), _fake_cli_output(a[1]))[0])

    pdf = tmp_path / "p.pdf"
    pdf.write_bytes(b"%PDF-1.4")
    pdfmod.parse_pdf(pdf, cache_dir=tmp_path / "cache")
    assert used == ["inproc"]


def test_an_explicit_command_overrides_the_import(tmp_path, monkeypatch):
    """A host that CAN import mineru may still prefer an isolated CLI."""
    used = []

    def fake_run(cmd, **kwargs):
        used.append("cli")
        _fake_cli_output(_out_dir_from(cmd))

        class R:
            returncode = 0
            stdout = ""
            stderr = ""
        return R()

    monkeypatch.setenv("MSFLOW_MINERU_CMD", "/opt/mineru/bin/mineru")
    monkeypatch.setattr(pdfmod, "_mineru_importable", lambda: True)
    monkeypatch.setattr(pdfmod.subprocess, "run", fake_run)

    pdf = tmp_path / "p.pdf"
    pdf.write_bytes(b"%PDF-1.4")
    pdfmod.parse_pdf(pdf, cache_dir=tmp_path / "cache")
    assert used == ["cli"]
