# MSFlow Spec Engine — design

**Date:** 2026-08-18
**Status:** proposed, awaiting review
**Target repo:** `G:\UIC_PHD\MSFlow\MSFlow_copy_Chris_dev_wired` (replicate of `MSFlow_copy_Chris_dev`, branch `dev`, clean)
**Library home:** `G:\UIC_PHD\MSFlow\yaml_workflow_gen`

## 1. Problem

MSFlow can already accept raw files and a chat instruction, and its LLM builds a
workflow DAG from them. What it cannot do is say *what experiment it thinks it is
running*. There is no spec intermediate on the no-paper path, which means:

- The chat agent is handed a bare filename list and asked to invent a design. The
  current context string (`workflow_agent.py:365-375`) is literally CSV-shaped:
  "When creating load-csv nodes, use these exact filenames" — it says nothing about
  groups, comparisons, labeling, or acquisition.
- Nothing can be validated. There is no statement of intent for the produced DAG to be
  checked against.
- Nothing is reproducible or reviewable. No provenance, no record of which facts came
  from a sample sheet versus a model guess.

Separately, `yaml_workflow_gen` produces exactly that spec — but only from a paper PDF,
and it selects its analysis profile from a hardcoded table with real gaps.

## 2. Goals

1. One spec engine, two entry modes: **reproduce** (paper) and **de novo** (raw files
   plus a stated intent). Same schema, same slots, same YAML.
2. One general analysis profile, replacing profile-file-per-assay selection.
3. Labeling and quantification expressed as a **flat closed vocabulary** that carries
   the plex, so a downstream reporter-ion node can be configured from the spec.
4. Wire the spec into `MSFlow_copy_Chris_dev_wired` so a de-novo session produces a
   `spec.yaml`, and make it the **contract the DAG is built from and checked against**.
   Both model steps — spec construction and DAG construction — run at low temperature
   through typed slots and validated tool calls.
5. Support user-requested analyses: a new analysis becomes a node at the right place in
   the graph, added by the model through the same tool calls, and verified.
6. Keep the emitted YAML small. It is DAG input, not documentation.

## 3. Non-goals

- Rewriting `MSFlow_copy`'s harness CLI, or reconciling its duplicate spec builders.
  Chris_dev has none of that duplication; `MSFlow_copy` is a **donor** for `plan.py`,
  `check.py`, and the profile, not a merge target.
- Replacing the agentic DAG builder with a code planner. The model keeps building and
  editing the graph through tool calls; what changes is that it now works from a spec,
  at low temperature, and its output is checked against that spec.
- Executing workflows, or anything downstream of DAG construction.

## 4. Architecture

A package `msflow_spec/` in `yaml_workflow_gen`, imported by both callers.

```
msflow_spec/
  vocab.py      closed lists: quant strategy, acquisition, analysis types,
                experiment types                      <- single source of truth
  sdrf.py       the one SDRF / sample-sheet parser
  manifest.py   NEW: filenames -> format, plex hints, inferred groups
  pdf.py        MinerU extraction -> typed blocks + section index (reproduce only)
  evidence.py   Crossref, PRIDE, regex extractors over those blocks  (reproduce only)
  slots.py      slot registry: every spec field declares its tier
  resolve.py    tier walker: first tier that answers wins; records provenance
  build.py      resolved slots -> spec dict -> YAML
templates/
  proteomics-general.yaml    the one profile
```

Callers: `yaml_workflow_gen/app.py` (authoring and inspection UI), and
`MSFlow_copy_Chris_dev_wired/backend/agent/workflow_agent.py` (in-product).

### 4.0 How MSFlow gets the library

The two repos are separate directories, so the import needs a decision. Assumption:
`msflow_spec/` carries a minimal `pyproject.toml` and the backend installs it with
`pip install -e ../yaml_workflow_gen` during development, moving to a pinned package or
a vendored subtree once it stabilises. Core dependencies are `yaml` and `requests` only.
MinerU (and the torch stack under it) is an OPTIONAL extra, `[pdf]`, imported inside the
reproduce path alone — a de-novo backend must never pay for a PDF engine it will not
call.

### 4.0.1 PDF extraction: MinerU pipeline

PDF text comes from **MinerU** (3.4.2 verified locally), backend `pipeline`, not
PyMuPDF. The backend is a parameter so the future move to `vlm-engine` or
`vlm-http-client` is configuration, not a rewrite.

This is a capability change, not a like-for-like swap. MinerU emits
`<stem>_content_list.json`: typed blocks carrying `type`, `text`, `text_level`,
`page_idx`, `bbox`, `img_path`. Verified on paper 1:

```
type=text   level=2    page=0   Cell Reports
type=text   level=1    page=0   Focal clusters of peri-synaptic matrix contribute...
type=text   level=2    page=0   Highlights
type=image  level=None page=0
```

What that buys the slot registry:

- **Title** is `text_level == 1` on page 0 — deterministic, replacing regex guessing at
  page-1 prose, and a real fallback when Crossref has no DOI to answer for.
- **Sections** are `text_level == 2` blocks, so "the Methods section" is a lookup rather
  than a lexical search. The `extract` tier's retrieved windows get sharper input, which
  is exactly where small models win or lose.
- **Headers, footers, and page numbers arrive classified** and can be dropped instead of
  polluting the text the model sees.
- Tables arrive as structured blocks rather than positional soup.

Costs, stated plainly:

- **Latency.** Two pages took ~51 s on this machine (CPU-only torch, ~30 s of it model
  init). PyMuPDF parsed whole papers in milliseconds. Extraction must therefore be
  cached by file hash and never run twice for the same PDF, and it must not block a
  request thread — `mineru.cli.common.aio_do_parse` is the async entry point.
- **Weight.** Torch plus model weights. This makes the import-light rule load-bearing:
  the de-novo path must never import the PDF module, and MinerU stays an optional
  dependency (`pip install "msflow-spec[pdf]"`).
- **Default drift.** The MinerU CLI defaults to `hybrid-engine` as of 3.4.2. The
  backend must be passed explicitly every time, never inherited from a default.

**MinerU cannot share an environment with the MSFlow backend.** Discovered while
wiring it in: `mineru[pipeline]` requires `transformers <5`, which pins
`huggingface-hub <1.0`; full `pydantic-ai` 1.x pulls `pydantic-ai-slim[huggingface]`,
which requires `huggingface-hub >=1.3.4`. The two are unsatisfiable together, and a
resolver left to its own devices "solves" it by upgrading pydantic-ai to 2.x — which
removes `FunctionToolResultEvent.result` and `AgentStream.get`, both used by the
existing streaming code, with no test covering the breakage.

So extraction runs **out of process**. `msflow_spec.pdf` uses MinerU in-process when
it is importable, and otherwise shells out to the `mineru` CLI; `MSFLOW_MINERU_CMD`
forces the CLI even where import would succeed. `yaml_workflow_gen` runs it in-process;
the MSFlow backend shells out to a MinerU installed in its own virtualenv
(`/opt/mineru` in the image). Backend dependencies are therefore unchanged from
upstream.

Two directories must outlive a container: `HF_HOME` for the model weights (~1-2 GB,
downloaded on first use) and `MSFLOW_PDF_CACHE` for extraction output. Both are named
volumes in `docker-compose.yml`.

### 4.1 Vocabulary

Flat enum, plex included in the value:

```python
QUANT = ["LFQ", "SILAC",
         "iTRAQ-4plex", "iTRAQ-8plex",
         "TMT-6plex", "TMT-10plex", "TMT-11plex", "TMT-16plex", "TMT-18plex"]
ACQUISITION = ["DDA", "DIA", "PRM", "SRM"]
```

Rationale: a single value is one constrained enum question for a small model, and one
string for a human to eyeball. Acquisition stays a **separate axis** — conflating the
two is what currently routes DIA data to a DDA-only profile.

A channel count that is not a legal plex (for example 9 distinct labels) resolves to
the family with a `review` flag rather than snapping to the nearest legal value. A
wrong plex misconfigures the reporter-ion search downstream; abstaining is cheaper than
guessing.

### 4.2 One general profile

`templates/proteomics-general.yaml` replaces `proteomics-lfq-dda`, `proteomics-tmt`,
and `proteomics-apms`. This costs no structure: all three declare the **identical six
stages** (`identification_and_quant`, `preprocess`, `quality_control`,
`differential_abundance`, `interpretation`, `figures`). They differ only in decision
rules and a few diagnostics, which become runtime branches:

- cross-plex / IRS normalization fires on `data.is_isobaric`
- interactor scoring fires on `data.has_controls`

`spec.profile` becomes the constant `proteomics-general@1`. The lookup tables
(`spec_gen.py:27` `_PROFILE_FOR`, `spec_gen.py:64` `_TYPE_PROFILE`) are deleted. This
fixes two live bugs by construction:

| Bug | Today | After |
|---|---|---|
| SILAC | no table key, so `profile: null` — the spec ships with no policy at all | general profile |
| DIA | keys on quant only, so it gets `proteomics-lfq-dda@1`, whose `applies_to` says DDA | general profile, acquisition carried separately |

### 4.3 Slot registry: mode selects tiers, not schema

Both modes fill the same registry. Tier order per slot, first answer wins, every
resolution recorded in provenance.

| Slot | reproduce | de_novo |
|---|---|---|
| `meta.title` | `crossref` -> `pdf` (`text_level == 1`) | `input` |
| `objective.question` | `extract` (model reads abstract) | **`input`** (user states it) |
| `experimental_design.quant_strategy` | `sdrf` -> `regex` -> `extract` | `sdrf` -> `manifest` -> `extract` |
| `experimental_design.groups` | `sdrf` -> `derived` | `sdrf` -> `manifest` -> `derived` |
| `analysis_plan.steps` | `extract` (enum from vocab) | `extract` (enum from intent) |
| `verification.claims` | `extract`, flagged `VERIFY` | **`null`, `mode: none`** |

De-novo has **fewer** model-touched slots than reproduce: the objective is stated
rather than inferred, and there are no paper claims to verify. The no-paper path is the
more trustworthy one, not a degraded fallback.

### 4.4 Spec delta

```yaml
spec_version: "0.2"
mode: de_novo                     # NEW
profile: proteomics-general@1     # was: one of 3, via lookup table
inputs:
  raw_data:
    source: manifest              # repository | manifest | session
    files: [A_rep1.raw, ...]
    session_id: null              # set when produced inside an MSFlow session
experimental_design:
  quant_strategy: iTRAQ-8plex     # was: iTRAQ (plex discarded)
  acquisition: DDA
verification:
  mode: none                      # de_novo has nothing to reproduce
```

Raw bytes are never handled by the spec engine. In de-novo mode it takes a
**manifest** — filenames and sizes. The gigabytes stay in MinIO behind MSFlow's
existing `POST /sessions/{id}/upload`.

## 5. Wiring into Chris_dev_wired

### 5.1 The seam

`backend/agent/workflow_agent.py`, `prepare_chat()` at line 330. Everything needed is
already in scope there:

| Design input | Available as |
|---|---|
| raw file manifest | `session.files` (line 361) |
| free-text intent | `user_message` (line 350) |
| SDRF / PDF bytes | `storage.download_file(session_id, filename)` |
| spec persistence | `storage.upload_file(session_id, "spec.yaml", ...)` |

The existing `file_context` string is replaced by a spec block, passed through the
`extra_context` parameter that `create_chat_agent` already appends to the system prompt
(line 135). The injected block states the mode, the experimental design, and the
analysis plan, followed by the instruction to build a workflow satisfying it.

Roughly 40 lines in one function. No new routes are required for the DAG to improve.

### 5.2 Division of labour: two low-temperature model steps, one contract between them

Both steps use a model; neither is free-form generation.

1. **Spec construction** — typed slots, one enum / integer / one-sentence answer at a
   time, temperature 0.0-0.2. Code assembles the YAML.
2. **DAG construction** — the model reads that YAML and builds the graph through the
   existing tool calls (`set_workflow_metadata`, `add_node`, `add_edge`), also at low
   temperature. Tool calling is what makes this reliable rather than generative: every
   node is schema-validated against the skill registry on the way in, and the tools
   return correctable errors the model acts on immediately.

The YAML is the **contract between the two steps**, and the thing the result is checked
against. This preserves the agentic flexibility `plan.py` was explicitly written not to
displace: "By design, MSFlow's LLM builds the workflow from the spec — that is the
agentic flexibility we want."

Two settings changes are required, both small:

- `create_chat_agent` passes **no `ModelSettings`** at all
  (`workflow_agent.py:143-150`), so the DAG builder runs at the provider default,
  likely temperature 1.0. It needs an explicit low temperature.
- The spec path needs its own low-temperature settings, independent of chat.

### 5.3 The spec must constrain the DAG

Today it does not. Generated v0.2 specs carry no `analysis` key, so
`plan.resolve_analysis()` always falls through to the profile's static six stages, and
every experiment yields the same shape — papers 1, 2, and 3 all produce 9-node
workflows despite paper 1 being AP-MS. The spec has no influence on the DAG at all.
Meanwhile `yaml_workflow_gen` emits per-experiment `analysis_plan.steps` that nothing
consumes.

The fix is not a code planner. It is that **`analysis_plan.steps` reaches the model as
part of the contract, and conformance is checked against it afterwards.** The spec
states which analyses this experiment requires; the model builds a graph realizing
them; `check.py` verifies each one was realized.

That requires extending the coverage map. `STAGE_ACCEPTS` today is keyed by the
profile's six stages; it needs entries keyed by analysis type, declaring which skills
legitimately realize each and what it depends on:

```python
"deg":                {"accepts": {"proteomics-analysis"},  "after": "preprocess"},
"pathway_enrichment": {"accepts": {"proteomics-analysis"},  "after": "deg"},
"venn":               {"accepts": {"proteomics-plotting"},  "after": "deg"},
```

This table is a **coverage map, not a build script** — it says what a valid realization
looks like, never how to construct one. It serves two consumers: skill guidance in the
prompt, and the conformance check afterwards. Supporting a new analysis is adding a row
plus a skill, not editing a planner.

Of the 10 current vocabulary entries, `_ANALYSIS_VOCAB` marks 7 as skill-backed; `pca`,
`abundance_comparison`, and `ppi_network` are recorded with `supported: false` and no
skill runs them. A requested analysis with no coverage entry is reported as unsupported rather
than realized as an invented node.

### 5.4 User-added analyses and node insertion

Both paths are model plus tool calling at low temperature, and both keep spec and DAG
in step. The machinery already exists — `build_edit_prompt` passes the current workflow
JSON (and optionally a `selected_node_id`) to an `edit_workflow` tool returning a
`WorkflowPatch` (`models/workflow.py:153`: `added_nodes`, `added_edges`,
`removed_edges` — enough to splice a node into an existing edge).

1. **Restated intent** ("also run a PCA"): the model maps the request onto the analysis
   vocabulary, the spec gains a step, and the model adds the corresponding node and
   edges. Conformance re-checked against the updated spec.
2. **Direct structural edit** ("add a QC step before differential abundance"): a patch
   against the current graph, with the spec updated to match so the two do not drift.

The insertion point comes from the coverage map's `after:` relation, given to the model
as guidance — not computed and imposed. A misplaced node is caught by the conformance
check, not prevented by construction.

### 5.5 Landings

**A. Spec produced, persisted, injected; temperature pinned.** Build the spec in
`prepare_chat`, persist to the session, expose `GET /sessions/{id}/spec`, inject it as
`extra_context`, and set explicit low-temperature `ModelSettings` on both model steps.

**B. Conformance check.** Port `check.py`, extend `STAGE_ACCEPTS` to cover analysis
types, and run it on every built or edited workflow. Errors feed back to the model for
a bounded repair attempt before surfacing.

**C. Offline baseline (optional).** `plan.py` kept out of the request path, useful as a
reference realization for tests and for reviewing what a spec implies. Not a fallback
the product depends on.

### 5.3 Disclosed DAG diff

AP-MS specs currently emit `decision: interactor_scoring` on the
`differential_abundance` node. Under the general profile that becomes
`decision: differential_method`, branching on `data.has_controls` at runtime. Same
node, same skill, one parameter string changes. No other node changes.

## 6. Skills sourcing

Needed because the replicate cannot currently run: no `.venv`, no `msskills/`, no
`specs/`.

Today `main.py:51-69` does GitHub release -> MinIO -> `load_from_minio`, and nothing
else. `SkillRegistry.load_from_directory()` exists and reads `*/SKILL.md` from any
directory, but **is never called at startup**.

Two supported sources after this change:

1. **GitHub** (already wired): `SKILLS_REPO` = `chrisagrams/msflow-skills`
   (`skills_sync.py:18`), latest release or pinned via `SKILLS_VERSION`, private repos
   via `GITHUB_TOKEN`. Requires a published release and a running MinIO.
2. **Local directory** (to add): a `SKILLS_DIR` env var that calls
   `load_from_directory` and short-circuits GitHub and MinIO entirely. The six skills
   already exist at `MSFlow_copy/msskills/` with valid `SKILL.md` files.

**Fix while here:** both startup blocks swallow failure into `logger.warning`, so with
no network or no MinIO the app boots with zero skills and the chat agent receives an
empty skill list — then generates confident nonsense. An empty registry after a failed
sync should abort startup.

## 7. Rollout

Ordered so nothing breaks mid-way.

1. `msflow_spec/` built with tests; `yaml_workflow_gen` switched onto it. Nothing in
   MSFlow touched.
2. `SKILLS_DIR` support plus the loud-failure fix, in the replicate. The replicate can
   now boot with a known skill set, no network.
3. Landing A: spec built, persisted, and injected in `prepare_chat`; `GET
   /sessions/{id}/spec` added; explicit low-temperature `ModelSettings` on both the
   spec path and the DAG-building agent.
4. Landing B: `check.py` ported, `STAGE_ACCEPTS` extended to analysis types, wired to
   run on every built or edited workflow with a bounded repair attempt.
5. Landing C (optional): `plan.py` as an offline reference realization for tests.

Each landing is its own commit on a branch in the replicate.

## 8. Testing

No tests exist in `yaml_workflow_gen` today, so this starts the suite.

- **Vocabulary resolution**, one case per member, including the illegal-plex flag and
  SILAC (which yields a null profile today).
- **Manifest inference**: filenames to format, plex hint, groups.
- **Mode/tier selection**: the same slot resolves from a different tier per mode, and
  `verification` is `none` in de-novo.
- **Spec regression** on papers 1-5: expected deltas versus the current generated specs
  are exactly `profile:`, `quant_strategy:`, and the added `mode:`. Anything else is a
  bug.
- **Conformance, not byte-equality.** The DAG comes from a model, so the assertion is
  that it *satisfies* the spec — `check.py` returns no errors — never that it matches a
  stored graph. Golden-file comparison would encode one sampling of a stochastic step.
- **Stability under low temperature**: build the same spec N times (N=5) and require
  every run to pass conformance, and the node *set* to be identical even if ids or
  ordering vary. This is the test that tells you whether the chosen temperature is low
  enough, and it is the one that should gate the setting.
- **Coverage map**: every skill-backed analysis type has an `accepts` entry, and a spec
  requesting it fails conformance when no node realizes it.
- **Repair loop**: a deliberately broken workflow (search node removed) produces
  `COVER.missing` / `IO.search`, and the repair attempt is driven by those messages.
- **Edit keeps them in step**: after an `edit_workflow` patch, the spec reflects the
  change and conformance still passes.
- **Unsupported analysis**: a request with no coverage entry is reported as unsupported
  rather than silently dropped or realized as an invented node.
- **Determinism where it is real**: the *spec* — not the DAG — is deterministic given
  the same inputs and a fixed model seed path; the golden files live at that layer.
- **Wiring**: `prepare_chat` with a stub session produces a spec containing the
  uploaded filenames, and injects it into `extra_context`.

## 9. Open questions

1. Should `mode` be inferred (PDF present -> reproduce) or explicit in the request?
   Current assumption: inferred, overridable.
2. Does `chrisagrams/msflow-skills` have a published release to pin, or is `SKILLS_DIR`
   the only working path right now?
3. When `check.py` fails on an agent-built or user-edited workflow, the intended loop
   is repair: its docstring specifies "LLM builds -> check -> (errors? feed back -> LLM
   fixes) -> execute", and messages like `COVER.missing` name the exact skills that
   would satisfy the stage. Assumption: one bounded repair attempt, then surface
   remaining errors to the user; block only if repair fails. How many attempts?
4. When a user edit conflicts with the spec (a patch removing a stage the spec
   requires), does the spec follow the edit, or does the edit get rejected? Assumption:
   the spec follows, and the change is recorded in provenance.

## 10. Out of scope, flagged

- `MSFlow_copy/specs/harness/slots.py` is still `spec_version 0.1` while everything
  else is 0.2.
- `MSFlow_copy`'s three-way duplication (`spec_gen.py`, `specs/harness/`,
  `backend/agent/spec_builder.py`, each with its own `_PROFILE_FOR` and SDRF parser).
  Not inherited by Chris_dev; listed only so it is not rediscovered later.
- Standing up the replicate's runtime (deps, MinIO, docker compose) beyond the
  `SKILLS_DIR` path.
