# MSFlow

Reproduce a proteomics paper from its PDF, then extend the analysis by chat.

## What works today

1. **Read the PDF** with MinerU (`pipeline` backend) into markdown, cached by content hash.
2. **Find the dataset**: the PXD accession the paper names most often.
3. **Get the search settings** for that PXD from the Paper_model service (fine-tuned Granite).

Working out the analyses, drawing the workflow, running it and chat are not built yet.

## Run it

Two processes. Paper_model needs the GPU and its own environment, so it stays separate.

```powershell
# 1. Paper_model (about a minute to load)
cd G:\UIC_PHD\Paper_model
.venv-win\Scripts\python serve.py --port 8010

# 2. MSFlow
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
| `MSFLOW_DATA` | Uploads and the PDF cache | `data/` |

## Layout

```
msflow/      pdf.py (step 1), paper.py (step 2), search_params.py (step 3),
             jobs.py (runs the steps), app.py (web API)
frontend/    the page (one file, no build step)
tests/       python -m pytest tests -q
mockup/      clickable picture of the intended full flow; not connected to anything
archive/     the previous attempt, read-only reference
data/        uploads and caches; safe to delete
```
