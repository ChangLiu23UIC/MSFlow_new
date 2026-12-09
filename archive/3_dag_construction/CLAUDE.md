# MSFlow

AI-powered proteomics workflow platform. A user uploads a paper, a sample sheet and
raw MS files, describes the goal in chat, and the system derives a structured
**experiment spec**, builds a DAG of skill nodes that satisfies it, then executes that
DAG with an autonomous shell-tool agent.

## Quick Start

```sh
# Full stack
docker compose up

# Or locally (MinIO is required either way):
docker compose up minio                                             # 9000 / console 9001
cd backend && uv sync && uv run uvicorn main:app --reload            # 8000
cd backend && uv run uvicorn executor.main:app --port 8001 --reload  # 8001
cd frontend && npm install && npm run dev                            # 5173
```

`backend/.env` (see `backend/.env.example`) needs an API key for whichever provider
`MODEL_NAME` names, plus `ANTHROPIC_API_KEY` for the default executor model.

### Checks

```sh
cd backend && uv run pytest        # tests
cd backend && uv run mypy .        # type check (NOT pyright)
cd backend && uv run ruff check --fix && uv run ruff format
cd frontend && npm run lint && npm run format:check
pre-commit run --all-files         # runs all of the above
```

## Architecture Overview

Four containers: **frontend** (React) → **backend** (FastAPI) → **executor** (FastAPI)
↔ **MinIO**. Backend and executor **build from the same `./backend` image** and differ
only in entrypoint (`main:app` vs `executor.main:app`), so they share `utils/`,
`storage/` and `models/`.

```
┌──────────┐  SSE /chat/stream   ┌──────────┐  SSE /execute    ┌──────────┐
│ Frontend │ ─────────────────►  │ Backend  │ ───────────────► │ Executor │
│ React    │ ◄─────────────────  │ FastAPI  │ ◄─────────────── │ FastAPI  │
└──────────┘  workflow snapshots └──────────┘  node_status      └──────────┘
                                      │                              │
                                      └────────── MinIO ◄────────────┘
                                          files · results · skills
```

Both LLM sides use **pydantic-ai**:

1. **Backend** — a chat agent that builds the DAG through validated *tool calls*
   (`add_node`, `add_edge`), not structured prose output.
2. **Executor** — an agent with shell/file tools that runs the DAG node by node.

## The Spec Pipeline (the core of this project)

A session's files are split three ways by `agent/spec_context.py:classify_files`:
a **PDF** (the paper) and an **SDRF** (sample sheet) are *evidence*; everything else is
*measurement data*. Feeding the PDF into the raw-file manifest would invent a sample
group called "paper".

1. PDF → MinerU CLI → text; SDRF → text; plus user intent and raw filenames
2. → `spec_gen.build_spec()` → spec dict → `spec.yaml`, persisted to MinIO
3. → injected into the chat prompt: *every* `analysis_plan.steps` entry must be
   realized by a node, and no groups/comparisons may be invented
4. → after the build, `agent/conformance.py:check()` verifies coverage

Spec building is an **improvement, not a precondition** — any failure falls back to a
plain file list (`workflow_agent.py:_spec_context`).

### Conformance

`ANALYSIS_ACCEPTS` in `agent/conformance.py` is a **coverage map, not a build script**:
it says which skills legitimately realize each analysis (`deg`, `pathway_enrichment`,
`correlation`, `umap`, `clustering`, `id_summary`, `venn`, `interactor_enrichment`) and
what each reads from. Supporting a new analysis = one row plus a skill.

**Currently log-only.** `repair_prompt()` builds a model-ready correction message, but
`_check_against_spec` only logs it — deciding retry count and whether failure blocks
execution is still open.

## Project Structure

### `backend/` — FastAPI (Python ≥3.12, `uv`)

| Path | Purpose |
|------|---------|
| `main.py` | Lifespan startup: `init_db` → repo → SessionManager → **skill loading** → `configure()` routes |
| `api/routes.py` | All endpoints. Deps injected via module-level `configure()`, not `Depends()` |
| `agent/workflow_agent.py` | `create_chat_agent()` + `WorkflowBuilder`; SSE generators; spec context; conformance call |
| `agent/spec_context.py` | Session files → `spec.yaml`; file classification; MinerU staging |
| `agent/conformance.py` | `check(spec, workflow)` → `Finding[]`; `repair_prompt()` |
| `agent/prompts.py` | `SYSTEM_PROMPT`, `EDIT_CONTEXT_TEMPLATE`; skills injected via `to_prompt_description()` |
| `agent/registry/` | `skill_registry.py` (parses `*/SKILL.md`), `skill_source.py` (local vs release), `skills_sync.py` (GitHub → MinIO) |
| `agent/session/manager.py` | Session façade over the DB repository |
| `agent/models/` | `SkillDefinition`, `Session`, `ChatMessage`, `ChatRequest` |
| `models/workflow.py` | `Workflow`, `WorkflowNode`, `WorkflowEdge`, `WorkflowPatch`, `NodeSpec`, `EdgeSpec` |
| `db/` | `engine.py` (async SQLAlchemy), `models.py` (4 tables), `repository.py` |
| `storage/` | `minio_client.py` (sessions bucket), `skill_storage.py` (skills bucket) |
| `utils/events.py` | Every SSE event as a Pydantic model with `sse_format()` |
| `utils/model_resolution.py` | Shared model-name resolution + thinking settings |
| `executor/` | `main.py`, `runner.py` (`WorkflowRunner`), `agent.py`, `tools.py`, `emitter.py`, `settings.py` |
| `tests/` | pytest: conformance, spec context, spec inputs, prepare_chat, skill loading |
| `vendor/` | `msflow_spec-*.whl` — the spec engine, vendored (see Gotchas) |

**Endpoints:** `POST|GET /api/sessions` · `GET|DELETE|PATCH /api/sessions/{id}` ·
`POST /api/sessions/{id}/upload` · `GET /api/sessions/{id}/files` ·
`POST /api/sessions/{id}/execution-state` · `GET /api/sessions/{id}/spec` ·
`GET /api/sessions/{id}/results/{filename}` · `POST /api/chat/stream` ·
`POST /api/sessions/{id}/execute` · `POST /api/workflow/validate` ·
`GET /api/skills[/{name}]` · `GET /api/models`

### Execution flow (`executor/runner.py`)

1. Download the pinned skills version from MinIO to a temp dir (cleaned in `finally`)
2. Download session files to the work dir
3. Topologically sort the DAG (Kahn's algorithm)
4. Build the system prompt: work dir, file list, workflow JSON, topo order, and the
   **full `SKILL.md`** of every referenced skill
5. Agent loop, `UsageLimits(request_limit=100)`, `retries=3`
6. Upload outputs to `{session_id}/results/`, emit `results`, then `done`

**Executor tools:** `run_command`, `write_file`, `read_file`, `install_packages`,
`list_files`, `update_node_status`.

**SSE events:** chat — `text`, `reasoning`, `workflow`, `workflow_patch`,
`session_title`, `error`; execution — `node_status`, `thought`, `tool_call`,
`tool_result`, `log`, `results`, `execution_error`, `done`.

### Skills

Skills live **outside this repo**. Loading order (`agent/registry/skill_source.py`):

1. `SKILLS_DIR` — a local directory of `*/SKILL.md`. No network, deterministic; use for tests.
2. Otherwise the `chrisagrams/msflow-skills` GitHub release (`SKILLS_VERSION`, else
   latest) synced into the `msflow-skills` MinIO bucket.

Startup **refuses to continue on an empty registry** — otherwise every `add_node` fails
as "unknown skill". The resolved `skills_version` is sent to the executor so a run uses
the same skills the DAG was designed against.

Skills referenced by the conformance map: `proteomics-analysis`, `proteomics-plotting`,
`mzml-database-search`, `raw-to-mzml`, `download-fasta`, `add-reverse-decoys`. The
release is authoritative — check `GET /api/skills` for what is actually loaded.

### `frontend/` — React + TypeScript + Vite + Tailwind v4

No router. Sidebar (session history) + three horizontal panels.

| Path | Purpose |
|------|---------|
| `context/WorkflowContext.tsx` | Central hub composing the hooks; `useWorkflowContext.ts` is the accessor |
| `hooks/useWorkflowStream.ts` | Chat SSE; handles `text`/`reasoning`/`workflow`/`workflow_patch`; `applyPatch()` |
| `hooks/useExecution.ts` | Execution SSE; `steps[]`, `nodeStatuses`, `results`; merges consecutive `thought`s |
| `hooks/useSession.ts` · `useSessionHistory.ts` | Session lifecycle, uploads, past-session list |
| `hooks/useSkillRegistry.ts` · `useModels.ts` | Skill defs and the `/api/models` list |
| `lib/sse-parser.ts` | `parseSSEStream()` async generator over a `ReadableStream` |
| `components/ai-elements/` | Vercel ai-elements primitives (canvas, node, edge, message, …) |
| `components/ui/` | shadcn/ui components |
| `components/{chat,workflow,execution,sidebar}/` | Feature panels |

`effectiveWorkflow` = `useMemo` overlaying live `execution.nodeStatuses` onto
`stream.workflow` nodes, so the canvas updates in real time. Node selection sends
`selected_node_id` in the chat body to scope edits.

## Environment Variables

| Var | Default | Notes |
|-----|---------|-------|
| `MODEL_NAME` | `openai:gpt-4o` | Chat/DAG model |
| `EXECUTOR_MODEL_NAME` | `anthropic:claude-sonnet-4-20250514` | `EXECUTOR_` prefix via pydantic-settings |
| `LITELLM_API_KEY` / `LITELLM_API_BASE` | — | Used when a model name starts with `litellm:` |
| `STREAM_LLM` | `false` | Picks `streaming_generator` vs `non_streaming_generator` |
| `DATABASE_URL` | `sqlite+aiosqlite:///./msflow.db` | Tables auto-created by `init_db()` |
| `EXECUTOR_URL` | `http://executor:8001` | Backend → executor proxy target |
| `SKILLS_DIR` / `SKILLS_VERSION` | — | Local skills dir wins over the release |
| `MINIO_*` | see compose | `MINIO_BUCKET`, `MINIO_SKILLS_BUCKET` |
| `MSFLOW_LLM_MODEL` | — | Spec engine's paper-reading model. **Unset = off**: the spec is built model-free |
| `MSFLOW_LLM_BASE` / `MSFLOW_LLM_API_KEY` | `https://openrouter.ai/api/v1` / — | Any OpenAI-compatible `/v1` endpoint; the key is read by the engine itself |
| `MSFLOW_MINERU_CMD` | `/opt/mineru/bin/mineru` | MinerU CLI path |
| `HF_HOME` / `MSFLOW_PDF_CACHE` | `/models` / `/pdf-cache` | Both on named volumes |

## Gotchas

- **MinerU lives in its own venv.** `msflow-spec` is installed *without* the `[pdf]`
  extra: MinerU pins `huggingface-hub<1.0`, incompatible with pydantic-ai 1.x. PDF
  extraction shells out to the `mineru` CLI via `MSFLOW_MINERU_CMD`. Do not "fix" this
  by adding the extra.
- **The spec engine is a vendored wheel**, not a path dependency — a relative path
  outside the Docker build context cannot resolve. Rebuild with
  `backend/scripts/vendor-spec.sh` after changing it. The wheel keeps its version, so
  a plain `uv lock && uv sync` leaves a stale hash and fails — use
  `uv lock --upgrade-package msflow-spec && uv sync --reinstall-package msflow-spec`.
  The engine source is the sibling repo `../yaml_workflow_gen`; when running its
  scripts, put that directory on `PYTHONPATH` or the installed wheel shadows the source.
- **Prompt changes in the engine are scored, not eyeballed.** Each test paper in
  `../Test_papers/` has a hand-made `<paper>.answer.yaml`;
  `python ../yaml_workflow_gen/score.py ../Test_papers --model <m>` builds every spec
  and prints analyses hits/false alarms and method-field hits per paper (8 model calls
  per paper — mind the free-tier quota).
- **Anthropic rejects `temperature != 1` while extended thinking is on.**
  `_dag_settings` pins `DAG_TEMPERATURE = 0.1` so repeated builds of the same spec
  agree; read the guard there before changing thinking settings.
- **A cold PDF costs ~1 min on CPU.** MinerU's cache is keyed by content hash, so
  re-parsing the same paper is free; model weights (~1–2 GB) sit on the `mineru-models`
  volume. `build_session_spec` is blocking — always call `build_session_spec_async`.
- **`openai:` is silently rewritten to `openai-responses:`** in `resolve_model()`.
- **`ruff target-version = "py310"` but `requires-python = ">=3.12"`** — the lint target
  is intentionally conservative; do not assume a 3.10 runtime.
- **Snapshots skip validation.** `build_snapshot()` uses `model_construct` so a partial
  DAG can stream to the canvas; only `build()` validates.
- Backend and executor mount the same source tree — a backend-only edit reloads both.

## Code Style

**Backend:** ruff (`E, F, W, I, N, UP, B, A, SIM, TCH, PLC0415`, line length 88) + mypy.
**Frontend:** ESLint + Prettier (no semicolons, single quotes, trailing commas);
`cn()` from `src/lib/cn.ts`.

- UI components: check the `shadcn` MCP registry before building custom ones.
- AI chat components: use the `ai-elements` skill.

## Conventions

- All request/response bodies are Pydantic models; every SSE event is a model with
  `sse_format()`
- SSE for all streaming — never WebSockets
- No authentication anywhere
- Dark mode only; tokens in `frontend/src/index.css` via `@theme`
- Node status colors: pending=gray, running=blue, completed=green, failed=red
- Session and workflow IDs are 12-char hex; node IDs are short kebab-case (`"db-search"`)
- File and skill mentions in chat output **must** be markdown links —
  `[100.mzML](#file:100.mzML)`, `[proteomics-analysis](#skill:proteomics-analysis)`.
  Backticks around them break frontend parsing.
