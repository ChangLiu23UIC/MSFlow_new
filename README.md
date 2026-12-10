# MSFlow

Reproduce a proteomics paper from its PDF, then extend the analysis by chat.

## What works today

1. **Read the PDF** with MinerU (`pipeline` backend) into markdown, cached by content hash.
2. **Find the dataset**: the PXD accession the paper names most often.
3. **Get the search settings** for that PXD from the Paper_model service (fine-tuned Granite).

4. **Work out the analyses** (`msflow/analyses.py`): Gemma 4 E4B reads the parts of the
   paper about data analysis and the figure captions, and fills in `processing`,
   `design.conditions`, `design.comparisons` and `analyses` in the spec. Code checks the
   answer: an analysis is kept only if the paper uses the words for it. Each figure
   legend is then read on its own, panel by panel: what plot it is, and whether it shows
   the mass spectrometry data or something else (RNA data, western blots, cell assays).
   Only the mass spectrometry panels become analyses; the others are listed on the page
   as skipped. It is a small model, so check what it found (left side of the page,
   "After the search" and "Figure panels"). Command line:
   `python -m msflow.analyses data/pdf_cache/<hash>-pipeline/doc/auto/doc.md`.
5. **Build the workflow graph** from the paper spec (`msflow/dag.py`): Gemma calls four
   checked tools to add skills and connect them. On the page the graph is drawn as it
   grows; click a step to see its parameters. The Spec tab is editable: change the
   spec, press **Rebuild workflow**, and the edit is saved and the graph built again.
   From the command line:
   `python -m msflow.dag templates/paper-spec.PXD043814.yaml --runs 10`.
   On the sample spec 8 of 10 builds passed the graph checks (2026-12-09); the parameter
   values it fills in are not yet reliable.
6. **Run the workflow** (`msflow/execute.py`): press **Run workflow**. Each step runs its
   skill's script in a folder of its own under `data/runs/<paper>/`, in order. The file
   paths the model wrote are ignored: outputs go in the step's folder and inputs come
   from the steps that feed it (the step's panel says which file went where). A failed
   step stops only the steps that depend on it. Click a step to see its files, pictures,
   command and log. From the command line: `python -m msflow.execute workflow.json run_folder`.
   - Files of your own (raw files, a protein table) go in `data/runs/<paper>/inputs/`;
     a first step reads from there.
   - A step whose skill has no working script cannot run. Put its output files in its
     folder and run again: the run carries on from there.
   - Checked on 2026-12-10 with real scripts on made-up data (log2, differential test,
     volcano, heatmap) and one real Thermo raw file converted by msconvert. Not yet run
     on a whole paper: the database search, quantification and download steps have no
     working script.

Not read from the paper yet: the acquisition method, the sample files and which sample
belongs to which condition (so the sample names in a differential test are made up),
and the numbers to check a reproduction against. Chat is not built yet either.

## Where the programs are

Copy `tools.example.yaml` to `tools.yaml` and fill in where MSFragger, MSBooster,
Philosopher, msconvert and the rest are installed. `tools.yaml` is not committed.
A skill script gets each path from the environment (`msconvert` is
`MSFLOW_TOOL_MSCONVERT`), and `GET /api/tools` says which were found. Today only
`raw-to-mzml` uses one (msconvert).

## Run it

Three processes. Paper_model needs the GPU and its own environment, so it stays separate.

```powershell
# 1. Paper_model (about a minute to load)
cd G:\UIC_PHD\Paper_model
.venv-win\Scripts\python serve.py --port 8010

# 2. Gemma for the analyses and the workflow graph (llama.cpp; the first run downloads about 8 GB)
$env:LLAMA_CACHE = "G:\UIC_PHD\Paper_model\models\gguf"
E:\llama-b9101-bin-win-cuda-13.1-x64\llama-server.exe -hf ggml-org/gemma-4-E4B-it-GGUF `
  --no-mmproj --jinja --reasoning off -c 24576 -np 1 -ngl 99 --host 127.0.0.1 --port 8020

# 3. MSFlow
cd G:\UIC_PHD\MSFlow_New
python -m uvicorn msflow.app:app --port 8100
```

Open http://127.0.0.1:8100.

MSFlow needs `fastapi uvicorn python-multipart requests` and a `mineru` executable
(`pip install "mineru[pipeline]>=3.4,<4" six`).

| Variable | Meaning | Default |
|---|---|---|
| `MSFLOW_PAPER_MODEL_URL` | Paper_model base URL | `http://127.0.0.1:8010` |
| `MSFLOW_MINERU_CMD` | MinerU executable, if not on PATH | `mineru` on PATH |
| `MSFLOW_DAG_URL` | OpenAI-style endpoint of the model that reads the analyses and builds the graph | `http://127.0.0.1:8020/v1` |
| `MSFLOW_DAG_MODEL` | Model name sent to that endpoint | `gemma-4-E4B-it` |
| `MSFLOW_DAG_API_KEY` | Only for a hosted model | none |
| `MSFLOW_SKILLS` | Folder of skills | `skills/` |
| `MSFLOW_DATA` | Uploads, the PDF cache and workflow runs | `data/` |
| `MSFLOW_TOOLS` | The file of program paths | `tools.yaml` |

## Layout

```
msflow/      pdf.py (step 1), paper.py (step 2), search_params.py (step 3),
             jobs.py (runs the steps), app.py (web API),
             skills.py (reads skills/), dag.py (builds the workflow graph),
             execute.py (runs it)
tools.example.yaml   where the outside programs are; copy to tools.yaml
skills/      one folder per skill: SKILL.md plus scripts/
frontend/    the page (one file, no build step)
tests/       python -m pytest tests -q
mockup/      clickable picture of the intended full flow; not connected to anything
archive/     the previous attempt, read-only reference
data/        uploads and caches; safe to delete
```
