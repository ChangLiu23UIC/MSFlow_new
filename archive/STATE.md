# Current state — 2026-12-09

What is built, what is half-built, what was decided (do not re-open), what bit us.

## 1. Stage by stage

### Stage 1 — PDF → MinerU → spec  (`1_pdf_to_spec/`)  — WORKING

- `msflow_spec/pdf.py` runs **MinerU, backend `pipeline`** (CPU layout + OCR; *not* the
  VLM backends). It yields typed blocks: `text_level == 1` is the title, `text_level == 2`
  are headings, headers/footers/page numbers are labelled and dropped. Sections
  (Methods, Results, …) are found by *heading name*, because MinerU puts every heading at
  level 2. Extraction is **cached by content hash** (`MSFLOW_PDF_CACHE`, default
  `.mineru_cache/`), so a paper costs ~1 min on CPU once and 0 s afterwards.
- MinerU runs **in-process when importable, else via the `mineru` CLI** (`MSFLOW_MINERU_CMD`).
  In the MSFlow Docker image it is the CLI, from a separate venv `/opt/mineru` — see §4.
- `spec_gen.build_spec()` merges evidence tiers (slot registry in `msflow_spec/slots.py`,
  tier walker in `resolve.py`): `const → input → crossref → pdf → sdrf → manifest → pride
  → regex → derived → extract(model)`. First tier that answers wins; every answer gets a
  provenance line.
- The **SDRF is authoritative** when present (organism, groups, comparisons, files, enzyme,
  mods, quant). Without it, a de-novo session infers groups from filenames
  (`manifest.py`), and a paper-only build leaves groups `_TODO`.
- The **model step** (`llm.py`) is any OpenAI-compatible `/v1` endpoint. Currently
  OpenRouter, model `recursive/flint-v1.0:free`, key in `MSFLOW_LLM_API_KEY`. Unset =
  model OFF = skeleton spec (title, accession, SDRF design) with paper-derived fields
  blank. It fills: objective question, organism (if no SDRF), methods facts, experiment
  type, `analysis_plan.steps` (chosen from a **closed vocabulary**), claims. Reasoning
  models need `REASONING_ALLOWANCE` extra tokens or they stop mid-thought — handled.
- **Analysis vocabulary** (`spec_gen._ANALYSIS_VOCAB`, exported via
  `msflow_spec/spec_gen_vocab.py`): `deg, pathway_enrichment, correlation, pca, umap,
  clustering, id_summary, venn, abundance_comparison, ppi_network`. Seven are
  skill-backed; `pca`, `abundance_comparison`, `ppi_network` are recorded with
  `supported: false` (no skill yet). Experiment type adds `interactor_enrichment` (AP-MS),
  `targeted_quantification`, `benchmark_metrics` (the last two unsupported).
- **Quality is measured, not eyeballed:** `score.py <dir> --model <m>` scores every
  `<paper>.pdf` against its hand-written `<paper>.answer.yaml` (analysis hits / false
  alarms, method-field hits). Only one test paper exists (`test_papers/test_1.*`,
  PXD043814, SILAC, MaxQuant). Make more answer keys before changing prompts.
- Spec shape: v0.2, one profile `proteomics-general@1` (`templates/proteomics-general.yaml`
  — six stages, runtime decision rules). Top-level keys: `meta, objective, inputs,
  experimental_design, analysis_plan, verification` (+ planned `search_parameters`).

**Uncommitted in `yaml_workflow_gen` at snapshot time** (the archive has the working tree,
i.e. *with* these): `llm.py` (OpenRouter auth, reasoning allowance, section-sized prompts),
`msflow_spec/pdf.py` (section index by heading name), `spec_gen.py` (`read_paper`,
`focus_proteomics`, `_paper_parts`, analysis definitions), `tests/test_pdf.py`; untracked
`score.py`, `tests/test_llm_auth.py`, `tests/test_llm_prompts.py`, `tests/test_score.py`,
`tests/test_spec_sections.py`, and the three `docs/superpowers/*` documents. Last commit:
`8941076 docs: record the MinerU/pydantic-ai dependency conflict and the out-of-process fix`.

### Stage 1.2 — re-search the PRIDE data, reproduce the result — NOT BUILT

Nothing downloads raw files from PRIDE. The spec records the accession
(`meta.repository.accession`, regex `PXD\d{6,}|MSV\d{9}`, disambiguated by PRIDE species
when a paper lists several) and `_pride_species()` queries
`https://www.ebi.ac.uk/pride/ws/archive/v3/projects/{acc}`, but that is all.

What exists to build on:
- Paper_model's `GET /fasta/<PXD>` returns the searched species' UniProt proteomes as one
  FASTA; `GET /workflow/<PXD>` returns a **FragPipe workflow** (MSFragger + MSBooster +
  Percolator) filled with the extracted parameters (`fragpipe_export.py`, templates in
  `2_search_params_model/fragpipe_templates/`). That is the closest thing to a real
  "search node" today.
- The conformance map (`backend/agent/conformance.py`) already says a spec with
  `raw_data` needs `mzml-database-search` fed by `raw-to-mzml` and `download-fasta`.

What is missing: a `download-pride` (or `fetch-raw`) skill (PRIDE FTP/Aspera/API file
listing by PXD), a real conversion node (ThermoRawFileParser / msconvert), a real search
node (FragPipe/MSFragger, DIA-NN, Sage…), and a comparison step that checks the paper's
`verification.claims` against the reproduced numbers.

### Stage 2 — PXD → Paper_model → search parameters  (`2_search_params_model/`)  — SERVICE WORKS, INTEGRATION NOT WRITTEN

- Model: **granite-4.2-3b + LoRA adapter `granite-species-v6`**, fine-tuned on PRIDE
  protocol text. Weights: `G:\UIC_PHD\Paper_model\runs\granite-species-v6\best` (not here).
- `serve.py` (stdlib HTTP server, GPU lock, disk cache per adapter) — endpoints:
  `GET /health`, `GET /extract/{PXD}` (`?refresh=1`), `POST /extract {"accessions": [...]}`,
  `GET /project/{PXD}`, `GET /workflow/{PXD}` (FragPipe), `GET /fasta/{PXD}`.
  Errors: `{"accession", "error"}` with 502; bad accession 400. CORS open, no auth.
- `extract.py` resolves each field from three sources in order **protocol (model) → api
  (PRIDE structured fields) → sdrf**, then backfills from `schema/default_template.json`.
  Every field carries `extracted_value`, `evidence`, `effective_value`, and a per-subfield
  `source` ∈ {`protocol`, `api`, `sdrf`, `default`/`fixed`}. `fdr` is *always* `fixed` 1%.
  Mods are Unimod-resolved (`mod_parser.py`, `unimod.py`); species via `species.py`.
- A real record is at `2_search_params_model/example_record/PXD043814.json` — it is the
  test paper's PXD. Note: SDRF says *Rattus norvegicus*, Paper_model says *Homo sapiens*
  (correct — the search was against the human proteome); enzyme `Trypsin/P`, 7 ppm /
  0.5 Da, `peptide_length.max` and `max_variable_mods` are defaults.
- **Port trap:** `serve.py` defaults to 8000 = MSFlow backend's port. Use `--port 8010`;
  from inside Docker the host is `http://host.docker.internal:8010`.

**Integration into the spec engine — designed, planned, zero code written.** Read, in order:
`1_pdf_to_spec/docs/superpowers/2026-12-09-paper-model-progress.md` (handoff),
`…/specs/2026-11-12-paper-model-search-parameters-design.md` (approved design),
`…/plans/2026-11-18-paper-model-search-parameters.md` (task-by-task plan with tests).
Summary: new module `msflow_spec/paper_model.py` with `fetch(accession)` (never raises;
`MSFLOW_PAPER_MODEL_URL` unset = off) and pure `to_spec_fields(record)` returning an
`extracted` view (sources protocol/api/sdrf only) and a `complete` view (defaults
included). `build_spec` fills `verification.original_method.*` from `extracted`
(**Paper_model > SDRF > nothing**), overrides the organism, and writes a new top-level
`search_parameters` block from `complete` with per-field provenance.

### Stage 2.2 — one YAML for the DAG  — WORKING (minus the Paper_model block)

In MSFlow, `backend/agent/spec_context.py:build_session_spec()` classifies the session's
files (one PDF = evidence, one SDRF = evidence, everything else = raw data), stages the
PDF to disk for MinerU, calls `spec_gen.build_spec(...)`, stamps `inputs.raw_data.session_id`,
and persists `spec.yaml` to MinIO (`GET /api/sessions/{id}/spec`). Always called via
`build_session_spec_async` (thread) because MinerU blocks ~1 min. **A spec is an
improvement, not a precondition** — any failure falls back to a plain file list.

### Stage 3 — DAG of skill nodes  (`3_dag_construction/`)  — WORKING, conformance log-only

- Chat agent (`agent/workflow_agent.py`, pydantic-ai) builds the DAG through **validated
  tool calls**, not prose: `set_workflow_metadata → add_node (×n) → add_edge (×n) →
  finish_workflow`. `add_node` rejects unknown skills and missing required parameters
  with a correctable error string; `finish_workflow` runs `Workflow`'s validator
  (edges reference real nodes, acyclic, has source + sink, no hanging nodes).
  Every tool call streams a `model_construct` snapshot to the canvas (`workflow` SSE).
- The spec is injected into the system prompt (`spec_context.spec_prompt`): *every
  `analysis_plan.steps` entry must be realized by a node; do not invent groups,
  comparisons or analyses.* `DAG_TEMPERATURE = 0.1` so repeated builds agree
  (not applied on Anthropic models with extended thinking — API rejects temp ≠ 1).
- **Conformance** (`agent/conformance.py`): `check(spec, workflow)` → findings
  `STRUCT.empty/dupe/cycle`, `IO.search` (raw data but no search node), `IO.fasta`,
  `IO.compare` (comparisons but no `proteomics-analysis`), `ANALYSIS.missing` /
  `ANALYSIS.unknown` per spec step, driven by `ANALYSIS_ACCEPTS` — a **coverage map, not a
  build script** (which skills legitimately realize each analysis, and what it reads
  from). `repair_prompt()` turns errors into a model-ready correction message.
  **Currently `_check_against_spec` only logs.** Retry count and whether failure blocks
  execution were never decided (open question since the 2026-08-18 design, §9.3).
- `edit_workflow` (patch an existing DAG with `WorkflowPatch`) is **commented out** in
  `workflow_agent.py` although the prompt still mentions it and `build_edit_prompt` exists.
- Executor (`executor/runner.py`): downloads the pinned skills version + session files,
  Kahn topo-sort, system prompt = work dir + files + workflow JSON + topo order + the
  **full `SKILL.md`** of every referenced skill + script path; agent with tools
  `run_command, write_file, read_file, install_packages, list_files, update_node_status`;
  `UsageLimits(request_limit=100)`; uploads outputs to `{session}/results/`. The prompt
  still says "load-csv" in one place (a leftover from the CSV-era demo). The system
  prompt says nothing about the spec — the executor never sees `spec.yaml`.
- Skill registry parses `*/SKILL.md` YAML front matter (`name, description, inputs,
  outputs, parameters[]`) into `SkillDefinition`; `to_prompt_description()` is what the
  chat model sees. Source: `SKILLS_DIR` (local, deterministic) else GitHub release
  `chrisagrams/msflow-skills` → MinIO. **Empty registry aborts startup** (it used to boot
  silently with zero skills and the agent produced confident nonsense).

**Uncommitted in MSFlow `dev` at snapshot time** (archive has the working tree):
`.claude/CLAUDE.md` rewrite, `.env.example` (MSFLOW_LLM_* vars), `spec_context.py`
(`_engine_model()` — passes model/base to the engine), `vendor-spec.sh` (lock-upgrade
note), `tests/test_spec_inputs.py`, `uv.lock` + the rebuilt vendored wheel. Last commit:
`4f502c9 build: install MinerU in the docker image, in its own venv`.

### Stage 4 — Skills  (`4_skills/`)  — 6 skills; 2 are placeholders

| Skill | Scripts | Real? |
|---|---|---|
| `raw-to-mzml` | `conversion.py` | **Placeholder** — prints parameters, writes nothing real. Needs ThermoRawFileParser/msconvert |
| `download-fasta` | `download_fasta.py` | Real (UniProt proteome by organism/UP id, NCBI, URL) |
| `add-reverse-decoys` | `add_decoys.py` | Real (checks for existing decoys, appends reversed) |
| `mzml-database-search` | `search_engine.py` | **Placeholder** — writes a `# Placeholder results` TSV. Needs MSFragger/FragPipe, DIA-NN, Sage, Comet… |
| `proteomics-analysis` | `zero_filling, log2_transform, correlation_analysis, deg_analysis, statistical_testing, pathway_enrichment` + `file_utils, column_detection, _plot_helpers` | Real (pandas/scipy/statsmodels-style; takes a protein × sample matrix) |
| `proteomics-plotting` | `barplot_protein_identification, correlation_heatmap, correlation_scatter, correlation_pairs, deg_volcano_plot, deg_heatmap, venn_diagram, umap_visualization, pathway_dot_plot` | Real (matplotlib/seaborn) |

Each `SKILL.md` front matter is the contract the registry parses; `validate.py` checks
structure and that every parameter the (old) harness sets is declared. `skills.json`
lists the set (`version 0.0.1`). The published release lives at GitHub
`chrisagrams/msflow-skills`; this directory is the local source of those.

Owner's direction for new skills: nodes wrapping external software (MSFragger, DIA-NN,
…) and statistical/plotting nodes. The `after:` relation in `ANALYSIS_ACCEPTS`
(`preprocess`, `deg`, `identification`) is the insertion hint for new analysis nodes.

## 2. Decisions already made — do not re-open

1. **Spec first, DAG second, check afterwards.** The YAML is the contract between two
   low-temperature model steps. The model keeps building the graph (agentic flexibility);
   code checks it. No code planner.
2. **SDRF is the source of truth** for design when present; **Paper_model wins over SDRF
   and paper for search parameters AND species** (owner: "SDRF could be wrong"); the
   disagreement is flagged `REVIEW` in provenance. OpenRouter stops extracting search
   parameters once Paper_model is wired.
3. **Defaults are not extractions.** Paper_model's `default`/`fixed` values go only into
   `search_parameters.values` with `default` provenance; never into `original_method`,
   never beat an SDRF value, never score as a hit.
4. `experimental_design.acquisition` stays with SDRF/paper-model-of-record, *not*
   Paper_model (its `acquisition_method` is a search mode that folds PRM/SRM into DDA).
5. Paper_model is consulted only in `reproduce` mode (a PXD in a de-novo user's SDRF must
   not import a foreign project's parameters).
6. One general profile `proteomics-general@1`; assay variation lives in vocabulary
   values (`quant_strategy` carries the plex: `TMT-10plex`; acquisition is a separate axis).
7. MinerU stays out of the backend's environment (dependency conflict, §4) — shell out.
8. Spec building never blocks chat; Paper_model never blocks spec building.
9. Skills live in their own directory/release; a skill = `SKILL.md` + `scripts/`
   (+ `references/`). Supporting a new analysis = one `ANALYSIS_ACCEPTS` row + one skill.
10. Prompt changes to the engine are **scored** with `score.py` against answer keys.

## 3. Open questions (nobody decided)

- Conformance repair loop: how many retries, and does a failing check block execution?
  (Design assumption: one bounded repair, then surface; block only if repair fails.)
- When a user edit removes a stage the spec requires: does the spec follow the edit or is
  the edit rejected? (Assumption: spec follows, recorded in provenance.)
- `mode` inferred (PDF present → reproduce) or explicit? (Currently inferred.)
- Where the Paper_model FragPipe workflow should enter the DAG (a parameter of the search
  node? a separate node?).
- How the executor should receive `spec.yaml` (today it only sees the workflow JSON).

## 4. Gotchas that cost real time

- **MinerU ≠ pydantic-ai in one venv.** `mineru[pipeline]` → `transformers<5` →
  `huggingface-hub<1.0`; `pydantic-ai 1.x` → `huggingface-hub>=1.3.4`. A resolver
  "fixes" it by upgrading to pydantic-ai 2.x, which removes
  `FunctionToolResultEvent.result` and `AgentStream.get` — silently breaking streaming.
  Hence `/opt/mineru` venv + `MSFLOW_MINERU_CMD`. **Do not add the `[pdf]` extra to the
  backend.**
- MinerU 3.4.5 has an **undeclared dependency on `six`** (its bundled pytorchocr) — install it
  or OCR dies with `ModuleNotFoundError`. Torch must come from the CPU index or the image
  gains several GB of CUDA libs. opencv needs `libgl1 libglib2.0-0` even headless.
- MinerU CLI **defaults to `hybrid-engine`** since 3.4.2 — always pass `-b pipeline`.
- **Vendored wheel keeps its version** (`0.1.0`), so after `vendor-spec.sh` a plain
  `uv lock && uv sync` keeps the stale hash and fails. Use
  `uv lock --upgrade-package msflow-spec && uv sync --reinstall-package msflow-spec`.
  In the restart, make the engine a path/package dependency and delete this dance.
- Running engine scripts from `yaml_workflow_gen` with the wheel installed: the wheel
  **shadows the source** unless the repo dir is on `PYTHONPATH`.
- **Anthropic rejects `temperature != 1` with extended thinking on** — `_dag_settings`
  guards it.
- `openai:` model names are silently rewritten to `openai-responses:` in `resolve_model()`.
- Reasoning models on OpenRouter stop mid-thought at small `max_tokens`; `llm.chat` adds
  `REASONING_ALLOWANCE = 8000` and retries once with double room.
- Short filename tokens (`wt`, `ko`) need separator boundaries, not `\b` — underscores
  are word chars, so `\bwt\b` never matches `WT_rep1` (`manifest.py`, `sdrf.py`).
- Feeding the PDF into the raw-file manifest invents a sample group called "paper" —
  hence `classify_files`.
- Free-tier OpenRouter: ~8 model calls per paper in `score.py`; a directory of six papers
  is roughly a day's quota.
- Spec snapshots use `model_construct` (no validation) so partial DAGs can stream; only
  `build()` validates. Tests assert *conformance*, never byte-equality of a DAG.

## 5. Environment variables that mattered

| Var | Meaning |
|---|---|
| `MODEL_NAME` / `EXECUTOR_MODEL_NAME` | chat/DAG model, executor model (pydantic-ai names; `litellm:` prefix supported) |
| `MSFLOW_LLM_MODEL` / `MSFLOW_LLM_BASE` / `MSFLOW_LLM_API_KEY` | spec engine's paper-reading model; unset model = off |
| `MSFLOW_MINERU_CMD` | MinerU CLI path (forces out-of-process) |
| `MSFLOW_PDF_CACHE`, `HF_HOME` | extraction cache, model weights — both must persist |
| `MSFLOW_PAPER_MODEL_URL` | **planned**: Paper_model base URL; unset = off |
| `SKILLS_DIR` / `SKILLS_VERSION` | local skills dir wins over the GitHub release |
| `MINIO_*`, `DATABASE_URL`, `EXECUTOR_URL`, `STREAM_LLM` | infrastructure |
