# MSFlow Spec Wiring Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Make an MSFlow session emit a `spec.yaml`, hand that spec to the DAG-building agent at low temperature, and verify the resulting workflow against it.

**Architecture:** Two low-temperature model steps with one contract between them. Step one builds the spec from the session's uploaded filenames plus the user's stated intent (the library from the previous plan). Step two is the existing tool-calling agent — `set_workflow_metadata` / `add_node` / `add_edge` — now reading that spec instead of a bare filename list. A ported conformance checker verifies the built graph realizes what the spec asked for, and its errors feed back for one repair attempt.

**Tech Stack:** Python 3.12+, FastAPI, pydantic-ai, MinIO, uv, pytest.

**Spec:** `docs/superpowers/specs/2026-08-18-msflow-spec-engine-design.md`

**Depends on:** `docs/superpowers/plans/2026-08-19-msflow-spec-library.md` must be complete — this plan imports `msflow_spec`.

## Global Constraints

- **All work happens in the replicate** `G:\UIC_PHD\MSFlow\MSFlow_copy_Chris_dev_wired`. Never edit `MSFlow_copy_Chris_dev`. `MSFlow_copy` is read-only donor source for `check.py`.
- Work on a branch: `git checkout -b feat/spec-wiring` before Task 1.
- Ruff is configured with `line-length = 88` and rule `PLC0415` (no imports inside functions). Every import goes at module top level. Run `ruff check backend/` before each commit.
- The backend uses `uv`. Add dependencies to `backend/pyproject.toml`, then `uv sync`.
- The agent keeps building the DAG. Do not add a code planner.
- Any new model call sets explicit low-temperature `ModelSettings`. No call relies on the provider default.
- Failure to load skills must be loud. Never let the app serve an empty skill registry.

---

### Task 1: Test scaffolding, local skills, and loud failure

**Files:**
- Modify: `backend/pyproject.toml` (dev deps)
- Create: `backend/tests/__init__.py`, `backend/tests/test_skill_loading.py`
- Modify: `backend/main.py:51-69`
- Create: `backend/agent/registry/skill_source.py`

**Interfaces:**
- Consumes: `SkillRegistry.load_from_directory` (already exists), `sync_skills`.
- Produces: `agent.registry.skill_source.load_skills(skill_registry, skill_storage, skills_dir: str | None, version: str | None) -> str` returning a source label (`"local:<path>"` or the resolved GitHub version tag), raising `RuntimeError` when no skill can be loaded.

Why first: nothing downstream is testable while `add_node` rejects every skill as unknown, which is exactly what an empty registry causes.

- [ ] **Step 1: Add the test dependencies**

In `backend/pyproject.toml`, extend the `dev` dependency group:

```toml
dev = [
    "debugpy>=1.8.0",
    "mypy>=1.15.0",
    "ruff>=0.9.0",
    "types-aiofiles>=24.1.0",
    "types-pyyaml>=6.0.12.20250915",
    "pytest>=8.0",
    "pytest-asyncio>=0.24",
]
```

Then:

```bash
cd G:/UIC_PHD/MSFlow/MSFlow_copy_Chris_dev_wired
git checkout -b feat/spec-wiring
cd backend && uv sync
```

- [ ] **Step 2: Write the failing test**

Create `backend/tests/__init__.py` (empty) and `backend/tests/test_skill_loading.py`:

```python
import pytest

from agent.registry.skill_registry import SkillRegistry
from agent.registry.skill_source import load_skills

SKILL_MD = """---
name: proteomics-analysis
description: Analyse a quantitative proteomics matrix.
---

# proteomics-analysis
"""


@pytest.fixture
def skills_dir(tmp_path):
    d = tmp_path / "msskills" / "proteomics-analysis"
    d.mkdir(parents=True)
    (d / "SKILL.md").write_text(SKILL_MD, encoding="utf-8")
    return tmp_path / "msskills"


def test_a_local_directory_is_loaded_without_network_or_minio(skills_dir):
    registry = SkillRegistry()
    source = load_skills(registry, skill_storage=None,
                         skills_dir=str(skills_dir), version=None)
    assert source == f"local:{skills_dir}"
    assert registry.get("proteomics-analysis") is not None


def test_local_wins_over_github_so_offline_development_is_deterministic(skills_dir):
    def _explode(*a, **kw):
        raise AssertionError("GitHub must not be consulted when SKILLS_DIR is set")

    registry = SkillRegistry()
    load_skills(registry, skill_storage=None, skills_dir=str(skills_dir),
                version=None, sync=_explode)
    assert registry.list_all()


def test_an_empty_local_directory_raises_instead_of_serving_no_skills(tmp_path):
    registry = SkillRegistry()
    with pytest.raises(RuntimeError, match="no skills"):
        load_skills(registry, skill_storage=None, skills_dir=str(tmp_path), version=None)


def test_a_failed_github_sync_raises_instead_of_booting_empty():
    def _fail(*a, **kw):
        raise OSError("network down")

    registry = SkillRegistry()
    with pytest.raises(RuntimeError, match="no skills"):
        load_skills(registry, skill_storage=object(), skills_dir=None,
                    version=None, sync=_fail)
```

- [ ] **Step 3: Run the test to verify it fails**

Run: `cd backend && uv run pytest tests/test_skill_loading.py -v`
Expected: FAIL — `ModuleNotFoundError: No module named 'agent.registry.skill_source'`

- [ ] **Step 4: Write the implementation**

Create `backend/agent/registry/skill_source.py`:

```python
"""Where skills come from, and the guarantee that they came from somewhere.

Two sources: a local directory (SKILLS_DIR — no network, no MinIO, deterministic for
tests) and a GitHub release synced into MinIO. Local wins when set.

Previously both paths were wrapped in `except: logger.warning(...)`, so a failed sync
left the app serving an EMPTY registry — every add_node call then failed as "unknown
skill" and the agent produced confident nonsense. Loading no skills is now fatal.
"""

from __future__ import annotations

import logging
from pathlib import Path
from typing import TYPE_CHECKING, Callable

from agent.registry.skills_sync import sync_skills

if TYPE_CHECKING:
    from agent.registry.skill_registry import SkillRegistry
    from storage.skill_storage import SkillStorageService

logger = logging.getLogger(__name__)


def load_skills(
    skill_registry: SkillRegistry,
    skill_storage: SkillStorageService | None,
    skills_dir: str | None,
    version: str | None,
    sync: Callable[..., str] = sync_skills,
) -> str:
    """Populate the registry. Returns a source label. Raises if nothing loaded."""
    source = ""
    if skills_dir:
        path = Path(skills_dir)
        skill_registry.load_from_directory(path)
        source = f"local:{path}"
        logger.info("Loaded skills from %s", source)
    elif skill_storage is not None:
        resolved = sync(skill_storage, version)
        skill_registry.load_from_minio(skill_storage, resolved)
        source = resolved
        logger.info("Loaded skills from GitHub release %s", source)

    if not skill_registry.list_all():
        raise RuntimeError(
            "no skills loaded — set SKILLS_DIR to a directory of */SKILL.md, or make "
            "the GitHub release sync and MinIO reachable. Refusing to start with an "
            "empty registry."
        )
    return source
```

- [ ] **Step 5: Rewire `main.py`**

Add to the imports:

```python
from agent.registry.skill_source import load_skills
```

Replace the sync-and-load block (`main.py:51-69`, from `# Sync skills from release into MinIO` through the `load_from_minio` try/except) with:

```python
    # Skills: local directory wins, else GitHub release -> MinIO. Never silent.
    skills_source = load_skills(
        skill_registry,
        skill_storage,
        skills_dir=os.getenv("SKILLS_DIR"),
        version=os.getenv("SKILLS_VERSION"),
    )
    logger.info(
        "Loaded %d skills (source %s)",
        len(skill_registry.list_all()),
        skills_source,
    )
```

- [ ] **Step 6: Run the tests and the linter**

Run: `cd backend && uv run pytest tests/ -v && uv run ruff check .`
Expected: 4 passed, ruff clean

- [ ] **Step 7: Verify against the real skills**

```bash
cd backend
SKILLS_DIR="G:/UIC_PHD/MSFlow/MSFlow_copy/msskills" uv run python -c "
import os
from agent.registry.skill_registry import SkillRegistry
from agent.registry.skill_source import load_skills
r = SkillRegistry()
print(load_skills(r, None, os.environ['SKILLS_DIR'], None))
print(sorted(s.name for s in r.list_all()))
"
```

Expected: the source label, then all six skill names.

- [ ] **Step 8: Commit**

```bash
git add backend/agent/registry/skill_source.py backend/main.py backend/tests/ backend/pyproject.toml backend/uv.lock
git commit -m "feat(skills): SKILLS_DIR local loading and fail-loud on empty registry"
```

---

### Task 2: The spec adapter

**Files:**
- Modify: `backend/pyproject.toml` (add the library)
- Create: `backend/agent/spec_context.py`
- Create: `backend/tests/test_spec_context.py`

**Interfaces:**
- Consumes: `spec_gen.build_spec(...)` and `msflow_spec` from the previous plan.
- Produces:
  - `agent.spec_context.build_session_spec(session_id, files, intent, sdrf_text=None) -> tuple[str, list[str]]` returning `(yaml_text, provenance)`.
  - `agent.spec_context.spec_prompt(yaml_text) -> str` returning the block appended to the agent's instructions.

Keeping this in its own module means `workflow_agent.py` gains one import and one call
rather than spec-building logic.

- [ ] **Step 1: Add the library dependency**

In `backend/pyproject.toml`, add to `dependencies`:

```toml
    "msflow-spec",
```

and add the local source resolution:

```toml
[tool.uv.sources]
msflow-spec = { path = "../../yaml_workflow_gen", editable = true }
```

Then `cd backend && uv sync`.

- [ ] **Step 2: Write the failing test**

Create `backend/tests/test_spec_context.py`:

```python
import yaml

from agent.spec_context import build_session_spec, spec_prompt

FILES = ["WT_rep1.raw", "WT_rep2.raw", "KO_rep1.raw", "KO_rep2.raw"]
INTENT = "Compare KO against WT and find enriched pathways"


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


def test_an_uploaded_sdrf_overrides_filename_inference():
    sdrf = open("../examples/1.sdrf.tsv", encoding="utf-8-sig").read()
    text, _ = build_session_spec("sess-1", ["Data031215_05.wiff"], INTENT, sdrf_text=sdrf)
    design = yaml.safe_load(text)["experimental_design"]
    assert design["source"] == "sdrf"
    assert set(design["groups"]) == {"CS56", "IgM"}


def test_provenance_is_returned_for_the_ui():
    _, prov = build_session_spec("sess-1", FILES, INTENT)
    assert any("manifest" in line for line in prov)


def test_the_prompt_block_carries_the_yaml_and_an_instruction():
    block = spec_prompt("mode: de_novo\n")
    assert "## Experiment Spec" in block
    assert "mode: de_novo" in block
    assert "satisfy" in block.lower()


def test_no_files_and_no_intent_yields_no_spec():
    assert build_session_spec("sess-1", [], "") == (None, [])
```

- [ ] **Step 3: Run the test to verify it fails**

Run: `cd backend && uv run pytest tests/test_spec_context.py -v`
Expected: FAIL — `ModuleNotFoundError: No module named 'agent.spec_context'`

- [ ] **Step 4: Write the implementation**

Create `backend/agent/spec_context.py`:

```python
"""Session -> experiment spec -> prompt block.

The spec is the contract between the two model steps: it is built from what the
session actually contains (uploaded filenames, an optional SDRF) plus what the user
said they want, and the DAG-building agent is then asked to satisfy it. Building it
here keeps workflow_agent.py to one import and one call.
"""

from __future__ import annotations

import logging

import spec_gen

logger = logging.getLogger(__name__)

_SDRF_SUFFIXES = (".sdrf.tsv", "sdrf.tsv", ".sdrf.txt")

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
    lowered = filename.lower()
    return any(lowered.endswith(suffix) for suffix in _SDRF_SUFFIXES)


def build_session_spec(
    session_id: str,
    files: list[str],
    intent: str,
    sdrf_text: str | None = None,
) -> tuple[str | None, list[str]]:
    """Build the spec YAML for a session. Returns (yaml_text, provenance)."""
    if not files and not (intent or "").strip():
        return None, []

    raw_files = [f for f in files if not is_sdrf_name(f)]
    sdrf_name = next((f for f in files if is_sdrf_name(f)), None)

    spec, prov = spec_gen.build_spec(
        pdf_path=None,
        sdrf_text=sdrf_text,
        sdrf_name=sdrf_name,
        doi=None,
        model=None,
        llm_base=None,
        spec_id=session_id,
        groups_text=None,
        intent=intent or None,
        filenames=raw_files or None,
    )
    raw_data = spec.get("inputs", {}).get("raw_data")
    if isinstance(raw_data, dict):
        raw_data["session_id"] = session_id
    return spec_gen.to_yaml(spec), prov


def spec_prompt(yaml_text: str) -> str:
    """The instruction block appended to the agent's system prompt."""
    return _PROMPT.format(yaml_text=yaml_text)
```

- [ ] **Step 5: Run the tests and the linter**

Run: `cd backend && uv run pytest tests/ -v && uv run ruff check .`
Expected: 11 passed total, ruff clean

- [ ] **Step 6: Commit**

```bash
git add backend/agent/spec_context.py backend/tests/test_spec_context.py backend/pyproject.toml backend/uv.lock
git commit -m "feat(spec): build an experiment spec from session files and stated intent"
```

---

### Task 3: Inject the spec, persist it, pin the temperature

**Files:**
- Modify: `backend/agent/workflow_agent.py` — `create_chat_agent` (line 127), `prepare_chat` (line 330), `streaming_generator` (line 509), `non_streaming_generator` (line 598)
- Modify: `backend/api/routes.py:288-310` (pass storage through), add a `GET /sessions/{session_id}/spec` route
- Create: `backend/tests/test_prepare_chat.py`

**Interfaces:**
- Consumes: `agent.spec_context.build_session_spec`, `agent.spec_context.spec_prompt`.
- Produces:
  - `prepare_chat(request, skill_registry, model_name, session_manager, storage=None)` — one added keyword argument.
  - `create_chat_agent(...)` now returns `ModelSettings(temperature=0.1)` instead of `None`.
  - `GET /api/sessions/{session_id}/spec` returning `application/x-yaml`, 404 before a spec exists.

- [ ] **Step 1: Write the failing test**

Create `backend/tests/test_prepare_chat.py`:

```python
from dataclasses import dataclass, field

import pytest

from agent.models.messages import ChatMessage, ChatRequest
from agent.registry.skill_registry import SkillRegistry
from agent.workflow_agent import prepare_chat

INTENT = "Compare KO against WT and find enriched pathways"
FILES = ["WT_rep1.raw", "WT_rep2.raw", "KO_rep1.raw", "KO_rep2.raw"]


@dataclass
class FakeSession:
    files: list[str]


@dataclass
class FakeSessionManager:
    session: FakeSession

    async def get_session(self, session_id):
        return self.session

    async def get_message_history(self, session_id):
        return None


@dataclass
class FakeStorage:
    uploaded: dict = field(default_factory=dict)

    def upload_file(self, session_id, filename, data, content_type):
        self.uploaded[(session_id, filename)] = data

    def download_file(self, session_id, filename):
        raise FileNotFoundError(filename)


def _request():
    return ChatRequest(messages=[ChatMessage(role="user", content=INTENT)],
                       session_id="sess-1")


@pytest.mark.asyncio
async def test_the_spec_is_injected_into_the_agent_instructions():
    storage = FakeStorage()
    agent, _settings, _deps, _prompt, _hist = await prepare_chat(
        _request(), SkillRegistry(), "openai:gpt-4o",
        FakeSessionManager(FakeSession(FILES)), storage,
    )
    instructions = agent._instructions          # pydantic-ai stores the prompt here
    assert "## Experiment Spec" in instructions
    assert "mode: de_novo" in instructions


@pytest.mark.asyncio
async def test_the_spec_is_persisted_to_the_session():
    storage = FakeStorage()
    await prepare_chat(_request(), SkillRegistry(), "openai:gpt-4o",
                       FakeSessionManager(FakeSession(FILES)), storage)
    assert ("sess-1", "spec.yaml") in storage.uploaded


@pytest.mark.asyncio
async def test_temperature_is_pinned_low_rather_than_provider_default():
    _agent, settings, *_ = await prepare_chat(
        _request(), SkillRegistry(), "openai:gpt-4o",
        FakeSessionManager(FakeSession(FILES)), FakeStorage(),
    )
    assert settings is not None
    assert settings["temperature"] <= 0.2


@pytest.mark.asyncio
async def test_a_session_with_no_files_still_prepares_without_a_spec():
    agent, _s, _d, _p, _h = await prepare_chat(
        _request(), SkillRegistry(), "openai:gpt-4o",
        FakeSessionManager(FakeSession([])), FakeStorage(),
    )
    assert "## Experiment Spec" not in agent._instructions


@pytest.mark.asyncio
async def test_spec_failure_does_not_break_chat():
    """A spec is an improvement, not a precondition for answering."""

    class Broken(FakeStorage):
        def upload_file(self, *a, **kw):
            raise OSError("minio down")

    prepared = await prepare_chat(_request(), SkillRegistry(), "openai:gpt-4o",
                                  FakeSessionManager(FakeSession(FILES)), Broken())
    assert prepared is not None
```

- [ ] **Step 2: Run the test to verify it fails**

Run: `cd backend && uv run pytest tests/test_prepare_chat.py -v`
Expected: FAIL — `TypeError: prepare_chat() takes 4 positional arguments but 5 were given`

- [ ] **Step 3: Set the temperature in `create_chat_agent`**

In `backend/agent/workflow_agent.py`, at the end of `create_chat_agent`, the function
currently returns the agent with settings of `None`. Change the return to:

```python
    return agent, ModelSettings(temperature=0.1)
```

Add the module-level constant above `create_chat_agent`:

```python
# The DAG is built through validated tool calls, so the model needs to pick nodes and
# wiring, not prose. Low temperature makes repeated builds of the same spec agree.
_DAG_MODEL_SETTINGS = ModelSettings(temperature=0.1)
```

and return `_DAG_MODEL_SETTINGS` instead of constructing it inline.

- [ ] **Step 4: Build and inject the spec in `prepare_chat`**

Add to the imports at the top of `workflow_agent.py`:

```python
from agent.spec_context import build_session_spec, is_sdrf_name, spec_prompt
```

Change the signature to:

```python
async def prepare_chat(
    request: ChatRequest,
    skill_registry: SkillRegistry,
    model_name: str,
    session_manager: SessionManager | None,
    storage: StorageService | None = None,
) -> (
    tuple[
        Agent[ChatDeps, str],
        ModelSettings | None,
        ChatDeps,
        str,
        list | None,
    ]
    | None
):
```

Replace the `file_context` block (the `if session and session.files:` branch) with:

```python
    file_context = ""
    message_history = None
    if request.session_id and session_manager:
        session = await session_manager.get_session(request.session_id)
        if session and session.files:
            file_context = _spec_context(
                request.session_id, session.files, user_message, storage
            )

        message_history = await session_manager.get_message_history(
            request.session_id,
        )
```

Add the helper immediately above `prepare_chat`:

```python
def _spec_context(
    session_id: str,
    files: list[str],
    user_message: str,
    storage: StorageService | None,
) -> str:
    """Build the spec, persist it, and return the prompt block.

    A spec is an improvement, not a precondition: any failure falls back to the plain
    file list so chat keeps working.
    """
    file_list = "\n".join(f"  - {f}" for f in files)
    fallback = (
        f"\n\n## Uploaded Files\nThe user has uploaded the following files to this "
        f"session:\n{file_list}\nUse these exact filenames in node parameters."
    )
    try:
        sdrf_text = None
        sdrf_name = next((f for f in files if is_sdrf_name(f)), None)
        if sdrf_name and storage is not None:
            sdrf_text = storage.download_file(session_id, sdrf_name).decode(
                "utf-8-sig", errors="ignore"
            )

        yaml_text, prov = build_session_spec(
            session_id, files, user_message, sdrf_text
        )
        if not yaml_text:
            return fallback

        if storage is not None:
            storage.upload_file(
                session_id, "spec.yaml", yaml_text.encode("utf-8"),
                "application/x-yaml",
            )
        logger.info("spec built for session %s (%d provenance notes)",
                    session_id, len(prov))
        return fallback + spec_prompt(yaml_text)
    except Exception:
        logger.exception("spec build failed for session %s — using file list only",
                         session_id)
        return fallback
```

Add the `StorageService` import for the type hint:

```python
from storage.minio_client import StorageService
```

- [ ] **Step 5: Thread storage through the generators**

In `streaming_generator` and `non_streaming_generator`, add the parameter:

```python
    storage: StorageService | None = None,
```

and pass it through in both bodies:

```python
        prepared = await prepare_chat(
            request, skill_registry, model_name, session_manager, storage
        )
```

In `backend/api/routes.py`, update both generator calls in `chat_stream`:

```python
    if stream_llm:
        gen = streaming_generator(
            request, _skill_registry, model_name, _session_manager, _storage
        )
    else:
        gen = non_streaming_generator(
            request, _skill_registry, model_name, _session_manager, _storage
        )
```

- [ ] **Step 6: Add the spec route**

In `backend/api/routes.py`, after the results route, add:

```python
# ── Experiment Spec ──────────────────────────────────────────────────


@router.get("/sessions/{session_id}/spec")
async def get_session_spec(session_id: str):
    """Return the experiment spec emitted for this session (YAML).

    404 until a spec has been emitted — that is, until the session has files and the
    user has stated what they want.
    """
    if not _storage:
        raise HTTPException(status_code=500, detail="Storage not initialized")
    try:
        content = _storage.download_file(session_id, "spec.yaml")
    except Exception as err:
        raise HTTPException(
            status_code=404, detail="No spec emitted for this session yet"
        ) from err
    return Response(
        content=content,
        media_type="application/x-yaml",
        headers={"Content-Disposition": 'inline; filename="spec.yaml"'},
    )
```

Ensure `Response` is imported from `fastapi` at the top of the file.

- [ ] **Step 7: Run the tests and the linter**

Run: `cd backend && uv run pytest tests/ -v && uv run ruff check .`
Expected: 16 passed total, ruff clean

- [ ] **Step 8: Commit**

```bash
git add backend/agent/workflow_agent.py backend/api/routes.py backend/tests/test_prepare_chat.py
git commit -m "feat(chat): inject and persist the session spec, pin DAG temperature"
```

---

### Task 4: Conformance check and repair

**Files:**
- Create: `backend/agent/conformance.py` (ported from `MSFlow_copy/specs/harness/check.py`)
- Create: `backend/tests/test_conformance.py`
- Modify: `backend/agent/workflow_agent.py` (`_persist_after_run`, line 395)

**Interfaces:**
- Consumes: `msflow_spec.vocab`, the spec YAML from Task 3.
- Produces:
  - `agent.conformance.ANALYSIS_ACCEPTS: dict[str, dict]` — per analysis type, `{"accepts": set[str], "after": str | None}`.
  - `agent.conformance.check(spec: dict, workflow: dict) -> list[Finding]` where `Finding` is a dataclass with `level`, `code`, `message`.
  - `agent.conformance.repair_prompt(findings) -> str | None` — `None` when there is nothing to repair.

Ported rather than imported: `check.py` lives in a sibling repo with a `plan` import and
a CLI. Only the checking logic is wanted.

- [ ] **Step 1: Write the failing test**

Create `backend/tests/test_conformance.py`:

```python
from agent.conformance import ANALYSIS_ACCEPTS, check, repair_prompt

SPEC = {
    "inputs": {"raw_data": {"files": ["a.raw"], "source": "manifest"}},
    "experimental_design": {"comparisons": [{"id": "KO_vs_WT"}]},
    "analysis_plan": {"steps": [{"analysis": "deg"},
                                {"analysis": "pathway_enrichment"}]},
}


def _wf(skills):
    nodes = [{"id": f"n{i}", "skill_ref": s,
              "config": {"skill_name": s, "parameters": {}}}
             for i, s in enumerate(skills)]
    edges = [{"source": f"n{i}", "target": f"n{i + 1}"}
             for i in range(len(nodes) - 1)]
    return {"nodes": nodes, "edges": edges}


FULL = ["download-fasta", "raw-to-mzml", "mzml-database-search",
        "proteomics-analysis", "proteomics-plotting"]


def test_a_complete_workflow_passes():
    assert [f for f in check(SPEC, _wf(FULL)) if f.level == "error"] == []


def test_missing_search_is_caught_when_the_spec_supplies_raw_data():
    findings = check(SPEC, _wf(["proteomics-analysis", "proteomics-plotting"]))
    codes = {f.code for f in findings if f.level == "error"}
    assert "IO.search" in codes


def test_a_requested_analysis_with_no_realizing_node_is_an_error():
    findings = check(SPEC, _wf(["download-fasta", "raw-to-mzml",
                                "mzml-database-search", "proteomics-plotting"]))
    missing = [f for f in findings if f.code == "ANALYSIS.missing"]
    assert missing and "deg" in missing[0].message


def test_declared_comparisons_need_an_analysis_node():
    findings = check(SPEC, _wf(["raw-to-mzml", "mzml-database-search"]))
    assert any(f.code == "IO.compare" for f in findings)


def test_an_empty_workflow_fails_fast():
    findings = check(SPEC, {"nodes": [], "edges": []})
    assert findings[0].code == "STRUCT.empty"


def test_a_cycle_is_rejected():
    wf = _wf(FULL)
    wf["edges"].append({"source": "n4", "target": "n0"})
    assert any(f.code == "STRUCT.cycle" for f in check(SPEC, wf))


def test_every_skill_backed_analysis_type_has_a_coverage_entry():
    from msflow_spec.spec_gen_vocab import SKILL_BACKED_ANALYSES

    for analysis in SKILL_BACKED_ANALYSES:
        assert analysis in ANALYSIS_ACCEPTS, analysis


def test_the_repair_prompt_names_the_skills_that_would_satisfy_the_stage():
    findings = check(SPEC, _wf(["proteomics-analysis"]))
    prompt = repair_prompt(findings)
    assert "mzml-database-search" in prompt


def test_no_errors_means_no_repair_prompt():
    assert repair_prompt(check(SPEC, _wf(FULL))) is None
```

Note this test imports `SKILL_BACKED_ANALYSES` — add it to the library in Step 3.

- [ ] **Step 2: Run the test to verify it fails**

Run: `cd backend && uv run pytest tests/test_conformance.py -v`
Expected: FAIL — `ModuleNotFoundError: No module named 'agent.conformance'`

- [ ] **Step 3: Export the analysis vocabulary from the library**

In `yaml_workflow_gen`, create `msflow_spec/spec_gen_vocab.py`:

```python
"""The analysis vocabulary, exported for consumers that must check coverage."""

from __future__ import annotations

import spec_gen

SKILL_BACKED_ANALYSES = [name for name, (_plots, backed)
                         in spec_gen._ANALYSIS_VOCAB.items() if backed]
ALL_ANALYSES = list(spec_gen._ANALYSIS_VOCAB)
```

Commit that in the library repo:

```bash
cd G:/UIC_PHD/MSFlow/yaml_workflow_gen
git add msflow_spec/spec_gen_vocab.py
git commit -m "feat(vocab): export the analysis vocabulary for coverage checking"
```

- [ ] **Step 4: Write the conformance checker**

Create `backend/agent/conformance.py`:

```python
"""Does this workflow satisfy the spec?

The agent designs the DAG — that is the flexibility we want. This runs after
generation and before execution, and its messages are written to be fed straight back
to the model: each one names what is missing and which skills would satisfy it.

Ported from MSFlow_copy/specs/harness/check.py, extended with per-ANALYSIS coverage.
The original only checked the profile's six stages, which every spec shares, so it
could not tell one experiment's requirements from another's.
"""

from __future__ import annotations

from dataclasses import dataclass

# Which skills legitimately realize each analysis, and what it reads from.
# A coverage map, NOT a build script: it says what a valid realization looks like,
# never how to construct one. Adding an analysis is adding a row.
ANALYSIS_ACCEPTS: dict[str, dict] = {
    "deg": {"accepts": {"proteomics-analysis"}, "after": "preprocess"},
    "pathway_enrichment": {"accepts": {"proteomics-analysis"}, "after": "deg"},
    "correlation": {"accepts": {"proteomics-analysis"}, "after": "preprocess"},
    "umap": {"accepts": {"proteomics-analysis"}, "after": "preprocess"},
    "clustering": {"accepts": {"proteomics-analysis"}, "after": "preprocess"},
    "id_summary": {"accepts": {"proteomics-analysis"}, "after": "identification"},
    "venn": {"accepts": {"proteomics-plotting"}, "after": "deg"},
    "interactor_enrichment": {"accepts": {"proteomics-analysis"}, "after": "preprocess"},
}

SEARCH_SKILLS = {"mzml-database-search", "raw-to-mzml", "download-fasta",
                 "add-reverse-decoys"}


@dataclass
class Finding:
    level: str      # "error" | "warn" | "info"
    code: str
    message: str


def _has_cycle(ids: set[str], edges: list[dict]) -> bool:
    adj: dict[str, list[str]] = {i: [] for i in ids}
    for e in edges:
        if e.get("source") in ids and e.get("target") in ids:
            adj[e["source"]].append(e["target"])
    color = dict.fromkeys(ids, 0)

    def visit(node: str) -> bool:
        color[node] = 1
        for nxt in adj[node]:
            if color[nxt] == 1 or (color[nxt] == 0 and visit(nxt)):
                return True
        color[node] = 2
        return False

    return any(color[i] == 0 and visit(i) for i in ids)


def check(spec: dict, workflow: dict) -> list[Finding]:
    """Return findings, most structural first. An empty error list means it passes."""
    findings: list[Finding] = []
    nodes = workflow.get("nodes") or []
    edges = workflow.get("edges") or []

    if not nodes:
        return [Finding("error", "STRUCT.empty", "workflow has no nodes")]

    ids = {n["id"] for n in nodes}
    skills = {n.get("skill_ref") for n in nodes}

    if len(ids) != len(nodes):
        findings.append(Finding("error", "STRUCT.dupe", "duplicate node ids"))
    if _has_cycle(ids, edges):
        findings.append(
            Finding("error", "STRUCT.cycle", "workflow contains a cycle — must be a DAG")
        )

    inputs = spec.get("inputs") or {}
    has_prior = bool(inputs.get("prior_results"))
    if inputs.get("raw_data") and not has_prior and "mzml-database-search" not in skills:
        findings.append(Finding(
            "error", "IO.search",
            "spec provides raw_data but the workflow has no identification/quant "
            "node — add mzml-database-search (with raw-to-mzml and download-fasta "
            "feeding it)",
        ))
    if "mzml-database-search" in skills and "download-fasta" not in skills:
        findings.append(Finding(
            "warn", "IO.fasta",
            "database search present but no FASTA acquisition node",
        ))

    design = spec.get("experimental_design") or {}
    if design.get("comparisons") and "proteomics-analysis" not in skills:
        findings.append(Finding(
            "error", "IO.compare",
            "spec declares comparisons but no proteomics-analysis node tests them",
        ))

    steps = (spec.get("analysis_plan") or {}).get("steps") or []
    for step in steps:
        analysis = step.get("analysis") if isinstance(step, dict) else step
        rule = ANALYSIS_ACCEPTS.get(analysis)
        if rule is None:
            findings.append(Finding(
                "warn", "ANALYSIS.unknown",
                f"no coverage rule for analysis '{analysis}' — cannot verify",
            ))
            continue
        if not (skills & rule["accepts"]):
            findings.append(Finding(
                "error", "ANALYSIS.missing",
                f"required analysis '{analysis}' is NOT realized — no node uses any "
                f"of {sorted(rule['accepts'])} (it reads from {rule['after']})",
            ))

    return findings


def repair_prompt(findings: list[Finding]) -> str | None:
    """Turn errors into a correction message for the model. None if nothing to fix."""
    errors = [f for f in findings if f.level == "error"]
    if not errors:
        return None
    lines = "\n".join(f"- [{f.code}] {f.message}" for f in errors)
    return (
        "The workflow you built does not satisfy the experiment spec:\n"
        f"{lines}\n\n"
        "Fix these by adding the missing nodes and edges. Do not remove existing "
        "nodes that are already correct."
    )
```

- [ ] **Step 5: Run the tests and the linter**

Run: `cd backend && uv run pytest tests/ -v && uv run ruff check .`
Expected: 25 passed total, ruff clean

- [ ] **Step 6: Wire the check into the run**

In `workflow_agent.py`, add the import:

```python
import yaml

from agent.conformance import check, repair_prompt
```

In `_persist_after_run`, after the workflow is captured and before it is persisted, add:

```python
    workflow = deps.captured_workflow
    if workflow is not None and storage is not None and request.session_id:
        try:
            spec_bytes = storage.download_file(request.session_id, "spec.yaml")
            spec = yaml.safe_load(spec_bytes.decode("utf-8"))
            findings = check(spec, workflow.model_dump())
            for finding in findings:
                logger.info("conformance %s %s: %s",
                            finding.level, finding.code, finding.message)
            prompt = repair_prompt(findings)
            if prompt:
                logger.warning("workflow does not satisfy spec for session %s",
                               request.session_id)
        except FileNotFoundError:
            pass          # no spec for this session — nothing to check against
        except Exception:
            logger.exception("conformance check failed")
```

Note: this landing **logs** the findings and builds the repair prompt. Feeding the
prompt back into the agent for a second pass is deliberately a separate change — see
Open Question 3 in the spec (how many repair attempts) — and must not be implemented
until that is answered.

- [ ] **Step 7: Run the full suite and the linter**

Run: `cd backend && uv run pytest tests/ -v && uv run ruff check . && uv run mypy .`
Expected: tests pass, ruff clean, mypy no new errors

- [ ] **Step 8: Commit**

```bash
git add backend/agent/conformance.py backend/agent/workflow_agent.py backend/tests/test_conformance.py
git commit -m "feat(conformance): check built workflows against the experiment spec"
```

---

## Done when

- `cd backend && uv run pytest tests/ -v` passes (25 tests) and `ruff check .` is clean.
- With `SKILLS_DIR` pointing at `MSFlow_copy/msskills`, the backend starts and logs
  `Loaded 6 skills (source local:...)`. With `SKILLS_DIR` unset and no network, it
  refuses to start rather than serving an empty registry.
- A session with uploaded `.raw` files plus a chat message produces `spec.yaml`,
  retrievable at `GET /api/sessions/{id}/spec`.
- The agent's instructions contain the spec block, and its `ModelSettings` carry
  `temperature=0.1`.
- A workflow missing the search sub-pipeline logs `IO.search` and `ANALYSIS.missing`
  findings against that session's spec.

## Deferred, pending answers to the spec's open questions

- **Repair loop execution** (Open Question 3): findings are logged and a repair prompt
  is built, but not fed back. Implement once the attempt budget is decided.
- **Edit-versus-spec precedence** (Open Question 4): when a `WorkflowPatch` removes a
  node the spec requires, nothing currently updates the spec. Implement once it is
  decided whether the spec follows the edit or the edit is rejected.
- **Stability test** (spec §8): building the same spec N times and asserting the node
  set is identical needs a live model, so it belongs in an integration suite rather
  than these unit tests.
