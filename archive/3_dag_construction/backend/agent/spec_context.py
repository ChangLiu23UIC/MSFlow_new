"""Session -> experiment spec -> prompt block.

The spec is the contract between the two model steps: it is built from what the
session actually contains (uploaded filenames, an optional SDRF) plus what the user
said they want, and the DAG-building agent is then asked to satisfy it. Building it
here keeps workflow_agent.py to one import and one call.
"""

from __future__ import annotations

import asyncio
import logging
import os
import shutil
import tempfile
from pathlib import Path

import spec_gen

logger = logging.getLogger(__name__)

_SDRF_SUFFIXES = (".sdrf.tsv", "sdrf.tsv", ".sdrf.txt")
_DEFAULT_LLM_BASE = "https://openrouter.ai/api/v1"

_PROMPT = """

## Experiment Spec
This session has a structured experiment spec. It states the design, the comparisons,
and the analyses this experiment requires.

```yaml
{yaml_text}```

Build a workflow that satisfies this spec: every analysis in `analysis_plan.steps`
must be realized by a node, using the files listed in `inputs.raw_data.files`.
Do not invent groups, comparisons, or analyses that the spec does not state.
"""


def is_sdrf_name(filename: str) -> bool:
    """A sample sheet is evidence, not an input file to be analysed."""
    lowered = filename.lower()
    return any(lowered.endswith(suffix) for suffix in _SDRF_SUFFIXES)


def is_pdf_name(filename: str) -> bool:
    return filename.lower().endswith(".pdf")


def classify_files(files: list[str]) -> tuple[str | None, str | None, list[str]]:
    """Split a session's files into (pdf, sdrf, raw).

    A paper and a sample sheet are EVIDENCE about the experiment; everything else is
    measurement data. Feeding a PDF into the raw-file manifest would invent a group
    called "paper".
    """
    pdf = next((f for f in files if is_pdf_name(f)), None)
    sdrf = next((f for f in files if is_sdrf_name(f)), None)
    raw = [f for f in files if not is_pdf_name(f) and not is_sdrf_name(f)]
    return pdf, sdrf, raw


def _engine_model() -> tuple[str | None, str | None]:
    """(model, base URL) for the engine's paper-reading step, or (None, None).

    The model is OFF until MSFLOW_LLM_MODEL names one: the engine then builds the
    spec from structural evidence alone, exactly as it did before a model existed.
    The endpoint defaults to OpenRouter and is any OpenAI-compatible /v1 URL; its key
    is MSFLOW_LLM_API_KEY, which the engine reads itself. Read per call, not at
    import, because main.py loads .env after this module is imported.
    """
    model = (os.getenv("MSFLOW_LLM_MODEL") or "").strip()
    if not model:
        return None, None
    base = (os.getenv("MSFLOW_LLM_BASE") or "").strip() or _DEFAULT_LLM_BASE
    return model, base


def _fetch(storage, session_id: str, filename: str) -> bytes | None:
    try:
        return storage.download_file(session_id, filename)
    except Exception:
        logger.warning("could not read %s from session %s", filename, session_id)
        return None


def build_session_spec(
    session_id: str,
    files: list[str],
    intent: str,
    storage=None,
) -> tuple[str | None, list[str]]:
    """Build the spec YAML for a session. Returns (yaml_text, provenance).

    Blocking: a PDF goes through MinerU, which costs roughly a minute per paper on
    CPU the first time (afterwards it is served from the extraction cache). Call
    build_session_spec_async from async code.
    """
    if not files and not (intent or "").strip():
        return None, []

    pdf_name, sdrf_name, raw_files = classify_files(files)
    notes: list[str] = []

    sdrf_text = None
    if sdrf_name and storage is not None:
        blob = _fetch(storage, session_id, sdrf_name)
        if blob is None:
            notes.append(f"sdrf: {sdrf_name} could not be read — ignoring it")
            sdrf_name = None
        else:
            sdrf_text = blob.decode("utf-8-sig", errors="ignore")

    pdf_path = None
    tmp_dir = None
    if pdf_name and storage is not None:
        blob = _fetch(storage, session_id, pdf_name)
        if blob is None:
            notes.append(f"pdf: {pdf_name} could not be read — building without it")
        else:
            # MinerU takes a path, so the blob is staged on disk. Its own cache is
            # keyed by content hash, so a re-parse of the same paper is free.
            tmp_dir = tempfile.mkdtemp(prefix="msflow-spec-")
            pdf_path = str(Path(tmp_dir) / Path(pdf_name).name)
            Path(pdf_path).write_bytes(blob)

    model, llm_base = _engine_model()
    try:
        spec, prov = spec_gen.build_spec(
            pdf_path=pdf_path,
            sdrf_text=sdrf_text,
            sdrf_name=sdrf_name,
            doi=None,
            model=model,
            llm_base=llm_base,
            spec_id=session_id,
            groups_text=None,
            intent=intent or None,
            filenames=raw_files or None,
        )
    finally:
        if tmp_dir:
            shutil.rmtree(tmp_dir, ignore_errors=True)

    raw_data = spec.get("inputs", {}).get("raw_data")
    if isinstance(raw_data, dict):
        raw_data["session_id"] = session_id
    return spec_gen.to_yaml(spec), notes + prov


async def build_session_spec_async(
    session_id: str,
    files: list[str],
    intent: str,
    storage=None,
) -> tuple[str | None, list[str]]:
    """build_session_spec on a worker thread.

    PDF extraction is synchronous and slow; running it on the event loop would stall
    every other request for the duration.
    """
    return await asyncio.to_thread(
        build_session_spec, session_id, files, intent, storage
    )


def spec_prompt(yaml_text: str) -> str:
    """The instruction block appended to the agent's system prompt."""
    return _PROMPT.format(yaml_text=yaml_text)
