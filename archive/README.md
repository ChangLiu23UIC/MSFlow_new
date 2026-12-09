# MSFlow — handoff archive (start here)

Snapshot taken **2026-12-09** from four working directories on this machine. It exists so
the next agent can restart the project in a fresh repo without re-deriving what was built,
what was decided, and what is still missing.

Read in this order: this file → `STATE.md` (what works, what is half-done, decisions) →
`FILE_GUIDE.md` (what every copied file is) → the code in the numbered folders.

## The vision, in four stages

The product takes a published proteomics paper and **reproduces its result end-to-end**,
then lets the user extend the analysis. Each stage below is one folder here.

```
  paper.pdf ──► (1) MinerU text ──► spec engine ──► spec.yaml ◄── (2) PXD ──► Paper_model
                                                        │              (search parameters,
                                                        │               species, FASTA)
                                                        ▼
                                  (3) chat agent builds a DAG of SKILL NODES from the spec
                                        raw-to-mzml → download-fasta → add-reverse-decoys
                                        → mzml-database-search → proteomics-analysis
                                        → proteomics-plotting (volcano, heatmap, PCA, Venn…)
                                                        │
                                                        ▼
                                  (3b) executor agent runs each node's script (4) and
                                       uploads the figures / tables as results
```

| Stage | Owner's description | Folder | Status (details in `STATE.md`) |
|---|---|---|---|
| 1 | Take a PDF, read it with MinerU's **CPU `pipeline` backend**, derive a structured experiment spec | `1_pdf_to_spec/` | **Working.** PDF → typed blocks → spec v0.2 YAML, cached by content hash |
| 1.2 | Re-run the paper's search by pulling its data from **PRIDE** (the PXD it cites) and doing the downstream analysis | — | **Not built.** No skill downloads PRIDE raw files; the search and conversion skills are placeholders (see STATE §Gaps) |
| 2 | Send the PXD through **our fine-tuned model** to get the **search parameters** | `2_search_params_model/` | **Model + HTTP service working** (standalone). Wiring it into the spec engine is designed and planned, **not implemented** |
| 2.2 | Put everything known into one **YAML** for DAG construction | `1_pdf_to_spec/` (the spec) | **Working** for what stages 1 and SDRF supply; the Paper_model block is designed, not emitted yet |
| 3 | Build a **flow diagram where each node is a skill**, extensible, some nodes wrapping external software (MSFragger, DIA-NN…), others statistical (heatmap, volcano, PCA…) | `3_dag_construction/` + `4_skills/` | **Working** as an agent-with-tool-calls pipeline, with a conformance check (log-only). Executor runs the DAG. UI exists but is to be reworked (not archived) |
| 4 | Archive the essentials + explain each file | this folder | Done |

## What is in each folder

```
archive/
├── README.md                 this file
├── STATE.md                  current state, decisions already made, gaps, gotchas
├── FILE_GUIDE.md             per-file explanation of everything below
├── KICKOFF_PROMPT.md         the first message to paste to the agent restarting the project
├── 1_pdf_to_spec/            the spec engine  (copy of G:\UIC_PHD\MSFlow\yaml_workflow_gen, working tree)
├── 2_search_params_model/    Paper_model API + schema + one real record (code only — NO weights)
├── 3_dag_construction/       MSFlow backend  (copy of ...\MSFlow_copy_Chris_dev_wired\backend, branch dev, working tree)
│   ├── backend/              FastAPI chat agent, executor agent, skill registry, conformance, tests
│   ├── CLAUDE.md             the project instructions that described this backend
│   └── docker-compose*.yml   how the four containers were wired (backend/executor/MinIO/frontend)
├── 4_skills/                 the six MS skills (copy of G:\UIC_PHD\MSFlow\MSFlow_copy\msskills)
└── test_papers/              test_1.pdf + hand-made answer key used to score the spec engine
```

Sizes: ~6 MB total; 4.2 MB of that is `test_papers/test_1.pdf`.

## What was deliberately NOT copied, and where it lives

| Thing | Why not copied | Where it is |
|---|---|---|
| Frontend (React/Vite, canvas, SSE hooks) | Owner intends to rework the UI | `G:\UIC_PHD\MSFlow\MSFlow_copy_Chris_dev_wired\frontend` |
| Paper_model weights, training data, runs | GBs; GPU-only; not source | `G:\UIC_PHD\Paper_model\runs\granite-species-v6\best` (LoRA), `models/`, `data/` |
| Paper_model training scripts | Training is finished; only inference matters here | `G:\UIC_PHD\Paper_model\{train.py,train_lora.py,build_labels.py,text_labels.py,…}` |
| MinerU model weights + PDF cache | Re-downloaded on first use (~1–2 GB), cache rebuilds in ~1 min/paper | `yaml_workflow_gen\.mineru_cache`, Docker volumes `mineru-models`, `pdf-cache` |
| `backend/.env` | Contains a live OpenRouter key | Copy `3_dag_construction/backend/.env.example` and fill it in |
| `.venv`, `__pycache__`, `.git` of every repo | Rebuild with `uv sync` / `pip install -r requirements.txt` | — |
| `MSFlow_copy/specs/` (the older "harness" with `plan.py`, `check.py`) | Donor code already ported into `3_dag_construction/backend/agent/conformance.py` | `G:\UIC_PHD\MSFlow\MSFlow_copy\specs` |

## Running the pieces today (as they stand in the archive)

**Spec engine alone** (stage 1 + 2.2):
```powershell
cd archive\1_pdf_to_spec
python -m venv .venv; .\.venv\Scripts\Activate.ps1
pip install -r requirements.txt            # pyyaml, requests, fastapi…; add  pip install "mineru[pipeline]>=3.4,<4" six  for PDFs
$env:MSFLOW_LLM_API_KEY = "<openrouter key>"      # optional; unset = model-free skeleton spec
python -m pytest tests -q
python score.py ..\test_papers --model recursive/flint-v1.0:free    # 8 model calls per paper
uvicorn app:app --port 8200                # the authoring UI, http://localhost:8200
```

**Paper_model service** (stage 2) — needs the original repo and a GPU:
```powershell
cd G:\UIC_PHD\Paper_model
.venv-win\Scripts\python serve.py --port 8010      # ~1 min to load; GET /health → "model": true
curl http://127.0.0.1:8010/extract/PXD043814
```
(`--no-model` runs the protocol parser + PRIDE API + defaults with no GPU — useful for wiring tests.)

**MSFlow backend** (stage 3) — see `3_dag_construction/CLAUDE.md` "Quick Start". Needs MinIO
(`docker compose up minio`), an API key for `MODEL_NAME`, `ANTHROPIC_API_KEY` for the
executor, and either `SKILLS_DIR=<path to 4_skills>` or network access to the
`chrisagrams/msflow-skills` GitHub release. `SKILLS_DIR` pointed at `archive/4_skills` is the
deterministic, offline choice.

## Three repos, one product — the dependency between them

```
yaml_workflow_gen  ──(uv build --wheel; vendored)──►  backend/vendor/msflow_spec-0.1.0-py3-none-any.whl
                                                        imported by backend/agent/spec_context.py
Paper_model        ──(HTTP, MSFLOW_PAPER_MODEL_URL)──►  yaml_workflow_gen/msflow_spec/paper_model.py   (planned, not written)
msskills           ──(GitHub release → MinIO, or SKILLS_DIR)──►  backend skill registry + executor
```

In the restart, collapse this: one repo, the spec engine as a package inside it, the skills as
a directory inside it, Paper_model as an HTTP dependency (it must stay a separate process —
it needs a GPU and its own torch stack).
