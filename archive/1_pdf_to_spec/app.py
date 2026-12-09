"""yaml_workflow_gen — web app: upload a paper (+ optional SDRF) and generate an
MSFlow experiment spec (YAML) using a model from your local llama.cpp server.

Run:  uvicorn app:app --reload --port 8200
Then open http://localhost:8200
"""

from __future__ import annotations

import os
import uuid
from pathlib import Path

from fastapi import FastAPI, File, Form, HTTPException, UploadFile
from fastapi.responses import FileResponse, HTMLResponse, JSONResponse
from fastapi.staticfiles import StaticFiles

import llm
import spec_gen

HERE = Path(__file__).parent
UPLOADS = HERE / "uploads"
OUTPUT = HERE / "output"
UPLOADS.mkdir(exist_ok=True)
OUTPUT.mkdir(exist_ok=True)

app = FastAPI(title="YAML Workflow Generator")


@app.get("/", response_class=HTMLResponse)
def index():
    return (HERE / "static" / "index.html").read_text(encoding="utf-8")


@app.get("/api/models")
def models(base: str = llm.DEFAULT_BASE):
    """List models exposed by the llama.cpp server at `base`."""
    return {"base": base, "models": llm.list_models(base)}


@app.post("/api/generate")
async def generate(
    pdf: UploadFile | None = File(default=None),
    sdrf: UploadFile | None = File(default=None),
    groups_file: UploadFile | None = File(default=None),
    groups: str = Form(default=""),
    intent: str = Form(default=""),
    filenames: str = Form(default=""),
    doi: str = Form(default=""),
    model: str = Form(default=""),
    llm_base: str = Form(default=llm.DEFAULT_BASE),
):
    # Every input is OPTIONAL on its own; we need at least ONE source. De-novo mode is
    # satisfied by a stated intent plus raw filenames — no PDF, no SDRF.
    if (pdf is None and sdrf is None and not groups.strip()
            and groups_file is None and not filenames.strip()):
        raise HTTPException(
            400, "Provide a PDF, an SDRF, a group/file list, or raw filenames.")

    sid = uuid.uuid4().hex[:12]
    pdf_path = None
    if pdf is not None:
        pdf_path = str(UPLOADS / f"{sid}_{Path(pdf.filename).name}")
        Path(pdf_path).write_bytes(await pdf.read())

    sdrf_text = sdrf_name = None
    if sdrf is not None:
        sdrf_text = (await sdrf.read()).decode("utf-8-sig", errors="ignore")
        sdrf_name = Path(sdrf.filename).name

    groups_text = groups
    if groups_file is not None:
        groups_text = (groups_text + "\n" + (await groups_file.read()).decode("utf-8", errors="ignore")).strip()

    try:
        spec, prov = spec_gen.build_spec(
            pdf_path=pdf_path, sdrf_text=sdrf_text, sdrf_name=sdrf_name,
            groups_text=groups_text or None, doi=doi.strip() or None,
            intent=intent.strip() or None,
            filenames=[f.strip() for f in filenames.splitlines() if f.strip()] or None,
            model=model.strip() or None, llm_base=llm_base.strip() or None, spec_id=sid,
        )
    except Exception as exc:  # noqa: BLE001
        raise HTTPException(500, f"Generation failed: {exc}") from exc

    yaml_text = spec_gen.to_yaml(spec)
    out_name = f"{sid}.yaml"
    (OUTPUT / out_name).write_text(yaml_text, encoding="utf-8")

    return JSONResponse({"yaml": yaml_text, "provenance": prov, "filename": out_name})


TEMPLATES = HERE / "templates"


@app.get("/api/templates")
def templates_list():
    """List the bundled structured-spec templates + profiles."""
    return {"templates": sorted(p.name for p in TEMPLATES.glob("*.yaml"))}


@app.get("/api/template/{name}", response_class=HTMLResponse)
def template(name: str):
    path = TEMPLATES / Path(name).name
    if not path.exists():
        raise HTTPException(404, "Template not found")
    return f"<pre style='white-space:pre;font:13px ui-monospace,monospace;padding:20px;color:#e6e8ee;background:#0f1117'>{_esc(path.read_text(encoding='utf-8'))}</pre>"


def _esc(s: str) -> str:
    return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


@app.get("/api/download/{name}")
def download(name: str):
    path = OUTPUT / Path(name).name
    if not path.exists():
        raise HTTPException(404, "Not found")
    return FileResponse(path, media_type="application/x-yaml", filename=path.name)


# serve any extra static assets
app.mount("/static", StaticFiles(directory=HERE / "static"), name="static")


if __name__ == "__main__":
    import uvicorn
    uvicorn.run("app:app", host="0.0.0.0", port=int(os.getenv("PORT", "8200")), reload=True)
