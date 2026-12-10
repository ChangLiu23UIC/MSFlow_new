# MSFlow

Reproduce a proteomics paper from its PDF, then extend the analysis by chat.

## What works today

1. **Read the PDF** with MinerU (`pipeline` backend) into markdown, cached by content hash.
2. **Find the dataset**: the PXD accession the paper names most often.
3. **Get the search settings** for that PXD from the Paper_model service (fine-tuned Granite).

4. **Build the workflow graph** from the paper spec (`msflow/dag.py`): Gemma 4 E4B calls
   four checked tools to add skills and connect them. On the page this runs by itself
   after step 3 and the graph is drawn as it grows; click a step to see its parameters.
   The Spec tab is editable: change the spec, press **Rebuild workflow**, and the edit is
   saved and the graph built again. From the command line:
   `python -m msflow.dag templates/paper-spec.PXD043814.yaml --runs 10`.
   On the sample spec 8 of 10 builds passed the graph checks (2026-12-09); the parameter
   values it fills in are not yet reliable.

Working out the analyses from the paper is not built yet, so an uploaded paper's spec
has no `analyses` and its graph stops after the database search until you add them in
the Spec tab (see `templates/paper-spec.PXD043814.yaml` for the format). Running the
graph and chat are not built yet either.

## Run it

Three processes. Paper_model needs the GPU and its own environment, so it stays separate.

```powershell
# 1. Paper_model (about a minute to load)
cd G:\UIC_PHD\Paper_model
.venv-win\Scripts\python serve.py --port 8010

# 2. Gemma for the workflow graph (llama.cpp; the first run downloads about 8 GB)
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
| `MSFLOW_DAG_URL` | OpenAI-style endpoint of the model that builds the graph | `http://127.0.0.1:8020/v1` |
| `MSFLOW_DAG_MODEL` | Model name sent to that endpoint | `gemma-4-E4B-it` |
| `MSFLOW_DAG_API_KEY` | Only for a hosted model | none |
| `MSFLOW_SKILLS` | Folder of skills | `skills/` |
| `MSFLOW_DATA` | Uploads and the PDF cache | `data/` |

## Layout

```
msflow/      pdf.py (step 1), paper.py (step 2), search_params.py (step 3),
             jobs.py (runs the steps), app.py (web API),
             skills.py (reads skills/), dag.py (builds the workflow graph)
skills/      one folder per skill: SKILL.md plus scripts/
frontend/    the page (one file, no build step)
tests/       python -m pytest tests -q
mockup/      clickable picture of the intended full flow; not connected to anything
archive/     the previous attempt, read-only reference
data/        uploads and caches; safe to delete
```
