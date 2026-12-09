# YAML Workflow Generator

A small web app that turns a **paper PDF** (and, ideally, its **SDRF**) into a
**structured MSFlow experiment spec (YAML)** — the **agent (a model on your local
llama.cpp server) reads the paper** and determines the open-ended fields.

It is **agent-led**: the model names the organism, instrument, software, methods,
experiment type, analyses, and candidate claims — there are no regex/keyword tables
trying to enumerate every organism or instrument. Deterministic still are the
*structural* facts that aren't open vocabularies: the Crossref title, the PXD
accession (+ PRIDE species match), and the SDRF / group-list design.

```
┌─ Paper PDF  ┐                         deterministic: SDRF parse, Crossref title,
│             ├──►  spec_gen  ──► YAML   DOI/PXD regex + PRIDE species match
└─ SDRF .tsv ─┘        │                 agent (llama.cpp): organism, methods, type,
                  llama.cpp /v1           analyses, claims, objective — reads the paper
```

> A model is required to fill the paper-derived fields. With no model loaded the app
> still runs but emits only a **skeleton** (title, accession, SDRF design); organism,
> methods, analyses and claims are left blank (flagged in the provenance panel).

## Install

```powershell
cd G:\UIC_PHD\MSFlow\yaml_workflow_gen
python -m venv .venv ; .\.venv\Scripts\Activate.ps1
pip install -r requirements.txt
```

## 1. Start your local model (llama.cpp)

The app talks to a llama.cpp server's OpenAI-compatible API. Start one (bind to
`0.0.0.0`, set an `--alias` so the model has a clean name):

```powershell
llama-server -hf Qwen/Qwen2.5-7B-Instruct-GGUF:Q4_K_M --alias qwen2.5-7b `
  --host 0.0.0.0 --port 8080 --jinja -c 8192
# or your existing model, e.g.:
# llama-server -hf unsloth/gemma-4-E4B-it-GGUF:Q8_0 --alias gemma-4b --port 8080 --jinja
```

Check it: `Invoke-RestMethod http://localhost:8080/v1/models`

> No model? The app still runs but emits only a skeleton (title, accession, SDRF
> design); the agent-derived fields (organism, methods, analyses, claims) are left
> blank and flagged in the provenance panel. Load a model for a complete spec.

## 2. Start the app

```powershell
uvicorn app:app --reload --port 8200
```
Open **http://localhost:8200**

## How to use

1. **Choose a Paper PDF** (e.g. `..\MSFlow_copy\5_Papers\1 of 5.pdf`).
2. **Choose the SDRF** (optional but recommended — e.g. `examples\1.sdrf.tsv`).
   The SDRF makes organism, groups, and comparisons exact with no model needed.
3. (Optional) paste a **DOI** for a clean Crossref title (auto-detected otherwise).
4. Set the **llama.cpp server** URL and click **↻** to load its models, then pick one.
5. Click **Generate YAML**. The spec appears on the right; the **provenance** tab shows
   where every field came from (SDRF / Crossref / PDF / model).
6. **Copy** or **Download .yaml**.

Use **Structured spec template → View** to see the full schema and the analysis-policy
profiles your YAML follows.

## No SDRF? (paper-only, or files + groups)

The SDRF is **optional**. The app supports any of these:

| You have | What to do | Result |
|---|---|---|
| PDF **+ SDRF** | upload both | exact organism, groups, comparisons (best) |
| **PDF only** | upload the PDF | correct metadata; `groups` left `_TODO` (DEG not runnable until you add groups) |
| **File names + groups** (no SDRF) | type/upload them in **Groups / file list** | DEG-ready groups + comparisons, no SDRF |
| just **file names** | paste them (one per line) in that box | groups **inferred** (control/treatment by keyword, else by leading token) |

**Groups box format** (one group per line; commas or spaces between files):
```
control:   WT_rep1.raw, WT_rep2.raw, WT_rep3.raw
treatment: KO_rep1.raw, KO_rep2.raw, KO_rep3.raw
```
or paste a YAML with a `group_samples:` / `groups:` mapping, or just a bare list of
filenames (the app guesses the grouping). This is the path for **"I only have file
names and want a DEG spec."** `experimental_design.source` will say `group_list` (or
`sdrf` / `none`) so you always know where the design came from.

## What you get

A v0.2 MSFlow experiment spec — purpose-driven (declares intent + a profile policy,
not hard-coded methods):

```yaml
spec_version: "0.2"
profile: proteomics-lfq-dda@1        # analysis policy (test selection, normalization…)
meta: { title, doi, repository: { accession } }
objective: { purpose: reproduce, question: <model> }
inputs:    { raw_data, sdrf, fasta: { organism } }
experimental_design: { groups, comparisons, instrument, replicates }   # from SDRF
analysis_plan: { source, steps: [deg, pathway…], differential_expression: {…} }
verification: { mode: reproduce_robust, claims: [...] }                 # claims from model
```

## Directory

```
yaml_workflow_gen/
  app.py            FastAPI app (routes: /, /api/models, /api/generate, /api/template…)
  spec_gen.py       core: PDF+SDRF -> spec dict (deterministic + model)
  sdrf.py           deterministic SDRF parser
  llm.py            llama.cpp OpenAI-compatible client
  static/index.html the web UI (no build step)
  templates/        the structured-spec template + minimal + the 3 analysis profiles
  examples/         a sample SDRF (1.sdrf.tsv) to try
  uploads/ output/  (gitignored) temp uploads + generated YAMLs
  requirements.txt  README.md
```

## Notes

- **SDRF is the source of truth.** When present, design + methods fields come from it and
  override the agent. Without it, the agent reads the paper for organism/methods/analyses
  and groups are left `TODO` (paper-only) until you bind files.
- **The agent determines the open-ended fields** — organism, instrument, software, methods,
  experiment type, analyses, claims. Claims are marked `expect: unknown` / `VERIFY`; confirm
  them before trusting a reproduction. A model is required for a complete spec.
- **Templates/profiles** are copied from the MSFlow `specs/`. Keep them in sync if the
  upstream schema changes.
- Generated files are saved to `output/<id>.yaml` and also downloadable from the UI.
