# File guide — what every copied file is and why it is here

Paths are relative to `archive/`. "Keep" = carry into the restart largely as-is;
"Reference" = read for the idea, rewrite; "Replace" = known placeholder.

---

## `1_pdf_to_spec/` — the spec engine (`msflow-spec`, from `yaml_workflow_gen`)

| File | What it is | Verdict |
|---|---|---|
| `README.md` | Engine README: install, llama.cpp/OpenRouter model, the authoring UI, what the YAML contains. Written when the model was local llama.cpp; the OpenRouter path is the one in use now | Reference |
| `pyproject.toml` | Package `msflow-spec 0.1.0`; deps `pyyaml`, `requests` only; optional `[pdf] = mineru[pipeline]>=3.4,<4`; packages `msflow_spec` + modules `spec_gen, llm, sdrf` | Keep |
| `requirements.txt` | Pip requirements for running the UI (`app.py`) locally | Reference |
| `spec_gen.py` | **The core.** `build_spec(pdf_path, sdrf_text, sdrf_name, doi, model, llm_base, spec_id, groups_text, intent, filenames) -> (spec dict, provenance list)`. Holds `_ANALYSIS_VOCAB` (analysis → default plots, skill-backed?), `ANALYSIS_DEFINITIONS` (what each analysis means, written against real confusions), `_LAB_STANDARD` (no-model floor), `_TYPE_ANALYSIS` (experiment type → implied analysis), `focus_proteomics()` (cuts a long Methods to its MS paragraphs), `_paper_parts()` (which section each prompt reads), DOI/PXD regexes, Crossref title, `_pride_species`, `_pick_accession` (several PXDs → the one whose PRIDE species matches), `to_yaml()` | Keep |
| `llm.py` | OpenAI-compatible `/v1` chat client. `chat()`, `list_models()`, `_auth_headers()` (Bearer from `MSFLOW_LLM_API_KEY`), `REASONING_ALLOWANCE`, `SECTION_CHARS`; the extraction prompts: `extract_organism`, `extract_methods` (`_METHOD_KEYS`), analyses, claims, question. The design says `_METHOD_KEYS` shrinks to `instrument, search_engine, acquisition, fractionation, quant_method` once Paper_model is wired | Keep |
| `sdrf.py` | Back-compat shim → `msflow_spec.sdrf` | Drop |
| `score.py` | Scores built specs against `<paper>.answer.yaml`: analyses `required/absent/arguable`, method fields via `_same_fact` (loose string match: `Trypsin` vs `Trypsin/P` hits). `python score.py <pdf-or-dir> --model <m>` | Keep |
| `app.py` | FastAPI authoring UI (`/api/generate`, `/api/models`, `/api/template`) on port 8200; `static/index.html` is the page (no build step) | Reference |
| `static/index.html` | The UI: upload PDF+SDRF, pick model, generate, provenance tab | Reference |
| `msflow_spec/__init__.py` | Package marker | Keep |
| `msflow_spec/pdf.py` | MinerU wrapper. `parse_pdf(path, backend="pipeline")` → `Paper` with typed blocks, `.text`, section index by **heading name** (`_TOP_LEVEL` aliases → `canonical_section()`), chrome dropped (`header/footer/page_number`); hash cache in `DEFAULT_CACHE`; in-process import or CLI (`MSFLOW_MINERU_CMD`) | Keep |
| `msflow_spec/sdrf.py` | Deterministic SDRF parser, no model: organism, groups, comparisons (`comparisons_from_groups`), data files, instrument, enzyme, mods, label → quant vocabulary with reporter-channel plex counting; `_clean_ontology` (`AC=…;NT=Trypsin` → `Trypsin`) | Keep |
| `msflow_spec/manifest.py` | Filenames → format, plex hint, inferred groups (control/treatment keywords with separator-boundary regexes, else leading token). De-novo counterpart of the SDRF parser. Never touches bytes | Keep |
| `msflow_spec/vocab.py` | Closed vocabularies: `QUANT` (`LFQ, SILAC, iTRAQ-4/8plex, TMT-6/10/11/16/18plex`, bare `TMT`/`iTRAQ` = underspecified → review flag), `ACQUISITION`, `normalize_quant`, `quant_from_text` (parses "TMT 10-plex") | Keep |
| `msflow_spec/slots.py` | Slot registry: every spec field declares its evidence tiers per mode (`reproduce` / `de_novo`), most trusted first. The table that shows how little is left to a model | Keep |
| `msflow_spec/resolve.py` | Tier walker `resolve_slots(slots, providers, mode)` → `Resolution(path, value, tier, flag)`; a provider may return `(value, "review")` | Keep |
| `msflow_spec/spec_gen_vocab.py` | Exports `SKILL_BACKED_ANALYSES`, `ALL_ANALYSES` — the seam MSFlow's conformance test imports instead of the private `_ANALYSIS_VOCAB` | Keep |
| `templates/proteomics-general.yaml` | The one analysis profile (v1): six stages, `diagnostics` (data.* contract), `policy.decisions` (differential method, normalization, imputation, enrichment branches), guardrails | Keep |
| `templates/msflow-experiment.v0.2.template.yaml` | Full annotated v0.2 spec schema | Keep |
| `templates/msflow-experiment.minimal.yaml` | Minimal valid spec | Keep |
| `examples/1.sdrf.tsv` | Sample SDRF (Homo sapiens, Trypsin, CAM/Acetyl/Oxidation, LFQ) used by tests and the UI | Keep |
| `tests/test_vocab.py`, `test_sdrf_quant.py`, `test_manifest.py`, `test_resolve.py`, `test_profile.py`, `test_de_novo.py`, `test_spec_gen_integration.py` | The suite the design §8 called for: vocabulary incl. illegal plex, SDRF plex counting, manifest grouping, tier selection per mode, profile, de-novo spec, end-to-end | Keep |
| `tests/test_pdf.py`, `test_pdf_backend.py`, `tests/fixtures/content_list.json` | MinerU block parsing, section index by heading, in-process vs CLI backend; fixture is a tiny `content_list.json` | Keep |
| `tests/test_llm_auth.py`, `test_llm_prompts.py`, `test_spec_sections.py`, `test_score.py` | Untracked at snapshot: Bearer header, prompt contents/keys, which paper parts each prompt reads, scorer behaviour | Keep |
| `docs/superpowers/specs/2026-08-18-msflow-spec-engine-design.md` | **The founding design**: problem, two modes, one profile, vocabulary, slot tiers, wiring into MSFlow (`prepare_chat` seam), coverage map, conformance, rollout, test plan, open questions. Still the best explanation of *why* | Read first |
| `docs/superpowers/plans/2026-08-19-msflow-spec-library.md` | Implementation plan for the library (done) | Reference |
| `docs/superpowers/plans/2026-08-19-msflow-wiring.md` | Implementation plan for wiring into MSFlow (done) | Reference |
| `docs/superpowers/specs/2026-11-12-paper-model-search-parameters-design.md` | **Approved design** for Paper_model integration (not built) — contract, `fetch`/`to_spec_fields`, precedence, `search_parameters` block, provenance lines | Read before stage 2 |
| `docs/superpowers/plans/2026-11-18-paper-model-search-parameters.md` | Task-by-task TDD plan for the above (Tasks 1–6, tests named per behaviour) | Execute |
| `docs/superpowers/2026-12-09-paper-model-progress.md` | Handoff note for that feature: status table, decisions, facts worth not rediscovering | Read before stage 2 |

Not copied: `.mineru_cache/`, `output/`, `uploads/`, `build/`, `dist/`, `*.egg-info`, `.git`.

---

## `2_search_params_model/` — Paper_model, inference side only (from `G:\UIC_PHD\Paper_model`)

| File | What it is | Verdict |
|---|---|---|
| `serve.py` | Stdlib HTTP service. Loads the model once, GPU lock, disk cache per adapter. Endpoints `/health`, `/extract/{PXD}`, `POST /extract`, `/project/{PXD}`, `/workflow/{PXD}`, `/fasta/{PXD}`. `--no-model` for a GPU-less run. **Default port 8000 collides with MSFlow backend — use `--port 8010`** | Keep (as a separate service) |
| `extract.py` | The extraction pipeline: protocol (fine-tuned model, evidence-checked, mods repaired against `mod_parser`) → api (PRIDE structured fields) → sdrf → defaults. Output record: per field `extracted_value, evidence, extraction_status, api_value, sdrf_value, effective_value, source, agree, disagree_with`. Also `search_mode` (folds PRM/SRM → DDA — why acquisition must not be taken from here) | Keep |
| `fragpipe_export.py` | Record → FragPipe 24 `.workflow` (MSFragger + MSBooster + Percolator); base template chosen by acquisition/label (DIA_SpecLib_Quant, TMT10/16, iTRAQ4, SILAC3, LFQ-MBR), tolerances/enzyme/mods/plex written on top. **Closest existing thing to a real search node** | Keep |
| `fragpipe_templates/*.workflow` | The FragPipe built-in workflows the exporter starts from | Keep |
| `species.py` | Which species the project *searched* (search-database sentence > studied species; reagent species ignored). Vocabulary `schema/species_vocab.tsv` (PRIDE organisms + NCBI taxids + common names + cell lines + UP ids) | Keep |
| `mod_parser.py`, `unimod.py` | Modification sentences → Unimod entries (`name, unimod, site, position`) | Keep |
| `evaluate.py` | Scores extraction against labels (training-side, included for the metrics definitions) | Reference |
| `schema/default_template.json` | The backfill defaults (Trypsin/2, 20 ppm/10 ppm, CAM+Ox+Acetyl, DDA, LFQ, 7–50 aa, 200–2000 m/z, FDR 1%). **These are "default", not extractions** | Keep |
| `schema/extraction_template.json`, `model_template.json`, `apply_defaults.py` | Record shape the model fills, and how defaults are applied | Keep |
| `webapp/index.html` | The service's one-page UI (type a PXD, see parameters, download workflow) | Reference |
| `example_record/PXD043814.json` | A **real cached record** for the test paper's PXD. Use as the test fixture the plan's Task 1 asks for (`tests/fixtures/paper_model_PXD043814.json`) | Keep |
| `.gitignore` | Shows what the original repo excluded (runs, data, models) | Reference |

Not copied: `runs/` (adapters, caches — `runs/granite-species-v6/best` is *the* adapter),
`models/`, `data/`, `figures/`, `review_app/`, all `train*.py`, `build_*.py`, `*_labels.py`,
`download_sdrf.py`, `count_sdrf.py`, `make_review_set.py`, `export_contradicted.py`, logs.

---

## `3_dag_construction/` — MSFlow backend (from `MSFlow_copy_Chris_dev_wired/backend`, branch `dev`)

| File | What it is | Verdict |
|---|---|---|
| `CLAUDE.md` | The project instructions written for this backend: architecture, spec pipeline, endpoints, env vars, gotchas, conventions. Accurate as of the snapshot | Read first |
| `docker-compose.yml`, `docker-compose.debug.yml` | Four containers (frontend, backend, executor, MinIO); backend and executor share one image, differ by entrypoint; volumes `mineru-models`, `pdf-cache` | Reference |
| `.pre-commit-config.yaml` | ruff, mypy, eslint, prettier hooks | Reference |
| `backend/main.py` | Lifespan: `init_db → repo → SessionManager → load_skills → configure(routes)`. `load_dotenv()` here, which is why env reads elsewhere are per-call | Reference |
| `backend/pyproject.toml`, `uv.lock` | Deps: fastapi, pydantic-ai, minio, sqlalchemy+aiosqlite, pyyaml, `msflow-spec @ vendor/…whl`. ruff target py310, requires-python ≥3.12 | Reference |
| `backend/Dockerfile` | python:3.13-slim + uv; app venv; **separate `/opt/mineru` venv** with CPU torch + `mineru[pipeline]` + `six`; env `MSFLOW_MINERU_CMD`, `HF_HOME`, `MSFLOW_PDF_CACHE` | Keep (the MinerU half) |
| `backend/.env.example` | Every env var with comments (no secrets) | Keep |
| `backend/vendor/msflow_spec-0.1.0-py3-none-any.whl` | The vendored engine build at snapshot time | Drop in restart (use a path dep) |
| `backend/scripts/vendor-spec.sh` | Rebuilds the wheel from the sibling repo and prints the lock-upgrade command | Drop in restart |
| **`backend/agent/spec_context.py`** | Session → spec → prompt block. `classify_files` (PDF/SDRF = evidence, rest = raw), `_engine_model()` (MSFLOW_LLM_* → engine), `build_session_spec` / `_async`, `spec_prompt` (the injected instruction) | Keep |
| **`backend/agent/conformance.py`** | `ANALYSIS_ACCEPTS` coverage map, `SEARCH_SKILLS`, `Finding`, `check(spec, workflow)`, `repair_prompt(findings)` | Keep |
| **`backend/agent/workflow_agent.py`** | `WorkflowBuilder` (snapshot vs validated build), `ChatDeps`, `DAG_TEMPERATURE`/`_dag_settings`, `create_chat_agent` with tools `set_workflow_metadata, add_node, add_edge, finish_workflow` (`edit_workflow` commented out), `build_edit_prompt`, `_spec_context` (build+persist spec, fallback to file list), `prepare_chat`, `_check_against_spec` (log-only), `_persist_after_run`, SSE generators `streaming_generator` / `non_streaming_generator` | Keep the tool-call design; SSE plumbing is Reference |
| `backend/agent/prompts.py` | `SYSTEM_PROMPT` (rules: registry-only skills, compose creatively, require files, I/O compatibility, one tool at a time, markdown `#file:`/`#skill:` links) and `EDIT_CONTEXT_TEMPLATE` | Keep |
| `backend/agent/registry/skill_registry.py` | Parses `*/SKILL.md` front matter → `SkillDefinition`; `load_from_directory`, `load_from_minio`, `to_prompt_description`, `get`, `list_all` | Keep |
| `backend/agent/registry/skill_source.py` | `load_skills(registry, storage, skills_dir, version)`: local dir wins, else GitHub→MinIO; **raises on empty registry** | Keep |
| `backend/agent/registry/skills_sync.py` | GitHub release (`chrisagrams/msflow-skills`, optional `GITHUB_TOKEN`) → zip → MinIO skills bucket, versioned | Reference |
| `backend/agent/models/skill.py` | `SkillParameter(name, type, description, values, default, required)`, `SkillDefinition(name, description, inputs, outputs, parameters)` | Keep |
| `backend/agent/models/messages.py`, `session.py` | `ChatRequest(messages, session_id, workflow, selected_node_id, …)`, `ChatMessage` with parts (text / tool call), `Session` | Reference |
| `backend/agent/session/manager.py` | Session façade over the DB repository (files, workflow, title, message history) | Reference |
| **`backend/models/workflow.py`** | `NodeSpec`/`EdgeSpec` (LLM tool input), `WorkflowNode(id, title, description, status, config{skill_name, parameters}, skill_ref)`, `WorkflowEdge`, `Workflow` with the DAG validator (edge refs, cycle, source/sink/hanging) + `validate_skills(registry)`, `WorkflowPatch` | Keep |
| **`backend/executor/runner.py`** | `WorkflowRunner`: download skills version + session files, `_topological_sort` (Kahn), `_build_system_prompt` (full SKILL.md per skill + script path), agent loop with `UsageLimits(100)`, thought/tool-call events, upload results | Keep the shape; rewrite the prompt |
| `backend/executor/agent.py` | `create_executor_agent(system_prompt, settings)` with tools `run_command, write_file, read_file, install_packages, list_files, update_node_status`; `ExecutorDeps(work_dir, emitter)` | Keep |
| `backend/executor/tools.py` | Async implementations (`asyncio.create_subprocess_shell`, 120 s timeout; aiofiles; `uv pip install`) | Keep |
| `backend/executor/emitter.py`, `settings.py`, `main.py` | Typed event buffer; `EXECUTOR_` pydantic-settings (`model_name`, thinking); FastAPI app exposing `POST /execute` as SSE | Reference |
| `backend/utils/events.py` | Every SSE event as a Pydantic model with `sse_format()`: chat `text, reasoning, workflow, workflow_patch, session_title, tool_call, tool_result, error, done`; execution `node_status, thought, tool_call, tool_result, log, results, execution_error, done` | Keep |
| `backend/utils/model_resolution.py` | `resolve_model()` (litellm provider; `openai:` → `openai-responses:`), `thinking_settings()` per provider | Keep |
| `backend/api/routes.py` | All endpoints (sessions CRUD, upload, files, execution-state, spec, results, chat/stream, execute proxy to executor, workflow/validate, skills, models). Deps injected by module-level `configure()` | Reference |
| `backend/db/engine.py`, `models.py`, `repository.py` | Async SQLAlchemy, four tables (sessions, files, chat messages, message history), repository | Reference |
| `backend/storage/minio_client.py`, `skill_storage.py` | Sessions bucket (upload/download/list, `upload_results`), skills bucket (versioned packages) | Reference |
| `backend/tests/test_spec_inputs.py` | A PDF is identified, downloaded, and handed to the engine as a path; SDRF read; raw files classified. MinerU never invoked | Keep |
| `backend/tests/test_spec_context.py` | Files + intent → de-novo spec with the filenames and intent; SDRF → design; `spec_prompt` content | Keep |
| `backend/tests/test_conformance.py` | Coverage map covers every `SKILL_BACKED_ANALYSES`; missing search/analysis nodes produce the right codes; `repair_prompt` text | Keep |
| `backend/tests/test_prepare_chat.py` | Wiring: `create_chat_agent` receives the spec as `extra_context`; `spec.yaml` reaches storage; failure falls back to file list | Keep |
| `backend/tests/test_skill_loading.py` | `SKILLS_DIR` loads; empty registry raises | Keep |
| `backend/.dockerignore` | — | Reference |

Not copied: `frontend/` (to be reworked — `…\MSFlow_copy_Chris_dev_wired\frontend`), `.venv`,
caches, `.env` (live key), `msflow.db`, `.github/` CI, `.agents/skills/ai-elements` (Vercel
ai-elements docs for the old UI).

---

## `4_skills/` — the six MS skills (from `MSFlow_copy/msskills`)

Each skill = `SKILL.md` (YAML front matter: `name, description, inputs, outputs,
parameters[{name,type,values,default,description}]` + prose the executor reads in full) +
`scripts/` (argparse CLIs) (+ `references/` method notes the analysis scripts cite).

| Path | What it is | Verdict |
|---|---|---|
| `skills.json` | `{"version": "0.0.1", "skills": [...]}` — the set a release ships | Keep |
| `validate.py` | Structural check (front matter parses, name = dir, param types, scripts exist, skills.json in sync) + "every param the harness sets is declared" (`HARNESS_PARAMS` refers to the *old* `MSFlow_copy` harness — update or drop that half) | Keep (first half) |
| `raw-to-mzml/` | `SKILL.md` (vendor enum, peak picking, centroiding, compression), `scripts/conversion.py` | **Replace** — placeholder |
| `download-fasta/` | `SKILL.md` (source uniprot/ncbi/url, organism or UP id, isoforms, reviewed_only, contaminants), `scripts/download_fasta.py` | Keep |
| `add-reverse-decoys/` | `SKILL.md` (decoy prefix, force), `scripts/add_decoys.py` | Keep |
| `mzml-database-search/` | `SKILL.md` (dda/dia, enzyme enum, missed cleavages, fixed/variable mods as `"Name (site)"` strings, tolerances, FDR), `scripts/search_engine.py` | **Replace** — placeholder; the SKILL.md parameter contract is what the spec's `search_parameters` should map onto |
| `proteomics-analysis/` | `SKILL.md` (`analysis_type` enum: zero_filling, log2_transform, correlation, deg, statistical_test, pathway_enrichment), scripts for each + `file_utils.py` (I/O, naming), `column_detection.py` (sample columns), `_plot_helpers.py`; `references/*.md` method notes; `scripts/example_usage.md` | Keep |
| `proteomics-plotting/` | `SKILL.md` (`plot_type` enum), scripts: `barplot_protein_identification, correlation_heatmap, correlation_scatter, correlation_pairs, deg_volcano_plot, deg_heatmap, venn_diagram, umap_visualization, pathway_dot_plot`; `references/*.md` | Keep |

Not copied: `__pycache__`. The GitHub release `chrisagrams/msflow-skills` is the published
form of this directory.

---

## `test_papers/`

| File | What it is |
|---|---|
| `test_1.pdf` | Molecules 2023, 28, 5724 — furoxans / SILAC / MaxQuant, PXD043814. Proteomics is one of five Results subsections; the rest is pharmacology (a deliberately hard paper) |
| `test_1.answer.yaml` | Hand-made answer key: title, DOI, accession, organism (human — trap: rat SMCs also used), SILAC label-swap design, methods (Q-Exactive, DDA, MaxQuant 1.3.0.5, Trypsin/P, 2 MC, CAM, Ox/Acetyl, 7 ppm / 0.5 Da, 1% FDR), analyses `required: deg, venn, ppi_network` / `arguable: pathway_enrichment, id_summary` / `absent: pca, umap, clustering, correlation, abundance_comparison`, claims |

The shape of `*.answer.yaml` is what `score.py` reads. Every new test paper needs one.
