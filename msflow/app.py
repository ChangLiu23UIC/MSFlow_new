"""The web app: upload a PDF, poll the job, read back what each step found.

    uvicorn msflow.app:app --port 8100
"""

from __future__ import annotations

import hashlib
import re
import threading
from pathlib import Path

import requests
from fastapi import FastAPI, HTTPException, UploadFile
from fastapi.responses import FileResponse, PlainTextResponse
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel

from . import config, paper
from .jobs import Job, Runner


class Accession(BaseModel):
    accession: str


class RunRequest(BaseModel):
    review_id: str
    confirmed: bool = False
    folder: str = ""


class Rebuild(BaseModel):
    spec: str | None = None   # the edited spec (YAML); None builds from the saved one


def create_app(runner: Runner | None = None) -> FastAPI:
    app = FastAPI(title="MSFlow")
    runner = runner or Runner()
    launch_lock = threading.Lock()

    def job_or_404(job_id: str) -> Job:
        job = runner.jobs.get(job_id)
        if not job:
            raise HTTPException(404, "No such paper. The server may have restarted; upload it again.")
        return job

    def store(data: bytes) -> Path:
        """Uploads are kept by content hash, so the same PDF is one file and one cache entry."""
        if not data.startswith(b"%PDF"):
            raise HTTPException(400, "That file is not a PDF.")
        uploads = config.data_dir() / "uploads"
        uploads.mkdir(parents=True, exist_ok=True)
        path = uploads / f"{hashlib.sha256(data).hexdigest()[:16]}.pdf"
        path.write_bytes(data)
        return path

    @app.post("/api/papers")
    async def upload(file: UploadFile) -> dict:
        return runner.start(file.filename or "paper.pdf", store(await file.read())).snapshot()

    @app.post("/api/papers/sample")
    def sample() -> dict:
        if not config.SAMPLE_PDF.exists():
            raise HTTPException(404, f"The sample paper is missing: {config.SAMPLE_PDF}")
        return runner.start(config.SAMPLE_PDF.name, store(config.SAMPLE_PDF.read_bytes())).snapshot()

    @app.get("/api/papers/{job_id}")
    def status(job_id: str) -> dict:
        return job_or_404(job_id).snapshot()

    @app.get("/api/papers/{job_id}/markdown", response_class=PlainTextResponse)
    def markdown(job_id: str) -> str:
        return job_or_404(job_id).markdown

    @app.get("/api/papers/{job_id}/spec", response_class=PlainTextResponse)
    def spec_yaml(job_id: str) -> str:
        job = job_or_404(job_id)
        if not job.spec_yaml:
            raise HTTPException(404, "The spec is written once the steps finish.")
        return job.spec_yaml

    @app.post("/api/papers/{job_id}/accession")
    def set_accession(job_id: str, body: Accession) -> dict:
        job = job_or_404(job_id)
        if (job.snapshot()["run"] or {}).get("status") == "running":
            raise HTTPException(409, "Stop the run before changing datasets.")
        accession = body.accession.strip().upper()
        if not paper.is_accession(accession):
            raise HTTPException(400, "A PXD accession is PXD followed by six digits.")
        if job.snapshot()["status"] == "running":
            raise HTTPException(409, "Still working on this paper.")
        runner.restart_from_accession(job, accession)
        return job.snapshot()

    @app.post("/api/papers/{job_id}/workflow")
    def rebuild(job_id: str, body: Rebuild) -> dict:
        """Build the workflow again, from the edited spec if one is sent."""
        job = job_or_404(job_id)
        if job.snapshot()["status"] == "running":
            raise HTTPException(409, "Still working on this paper.")
        if ((job.snapshot()["run"] or {}).get("status")) == "running":
            raise HTTPException(409, "The workflow is running. Stop it before rebuilding.")
        if not job.spec_yaml:
            raise HTTPException(409, "There is no spec to build from yet.")
        if body.spec is not None:
            try:
                job.replace_spec(body.spec)
            except ValueError as e:
                raise HTTPException(400, str(e))
        runner.rebuild(job)
        return job.snapshot()

    @app.post("/api/papers/{job_id}/run")
    def run_workflow(job_id: str, body: RunRequest) -> dict:
        """Run the workflow that is drawn: each step runs its skill's script in its own folder."""
        job = job_or_404(job_id)
        with launch_lock:
            return launch(job, body)

    def launch(job: Job, body: RunRequest) -> dict:
        state = job.snapshot()
        if not body.confirmed or body.review_id != state.get("review_id") or not (state.get("build") or {}).get("ok"):
            raise HTTPException(409, "Review and confirm the latest completed workflow first.")
        if state["status"] == "running":
            raise HTTPException(409, "The workflow is still being built.")
        if not (state["workflow"] or {}).get("nodes"):
            raise HTTPException(409, "There is no workflow to run yet.")
        if (state["run"] or {}).get("status") == "running":
            raise HTTPException(409, "The workflow is already running.")
        folder = body.folder.strip()
        if folder and (not re.fullmatch(r"[\w-][\w .-]{0,79}", folder) or folder.endswith(".")
                       or re.fullmatch(r"(?i)(con|prn|aux|nul|com\d|lpt\d)(\..*)?", folder)):
            raise HTTPException(400, "Use a single folder name under the configured run directory.")
        target = job.run_root / folder / job.pdf_path.stem
        if target.resolve() != target or job.run_root not in target.resolve().parents:
            raise HTTPException(400, "Choose a folder without links outside the run directory.")
        if any(other.run_dir() == target and (other.snapshot()["run"] or {}).get("status") == "running"
               for other in list(runner.jobs.values())):
            raise HTTPException(409, "A workflow is already using this folder.")
        job.run_folder = folder
        job.update(run_folder=folder)
        runner.execute(job)
        return job.snapshot()

    @app.post("/api/papers/{job_id}/run/stop")
    def stop_run(job_id: str) -> dict:
        job = job_or_404(job_id)
        job.stop_run.set()
        return job.snapshot()

    @app.get("/api/papers/{job_id}/run/file")
    def run_file(job_id: str, path: str) -> FileResponse:
        """A file a step wrote. `path` is relative to the run folder and may not leave it."""
        root = job_or_404(job_id).run_dir().resolve()
        target = (root / path).resolve()
        if root not in target.parents or not target.is_file():
            raise HTTPException(404, "No such file in this run.")
        # A step's output is made from data nobody has vetted. Pictures may be shown; anything
        # else is downloaded, and nothing served here may run script as this page.
        picture = target.suffix.lower() in (".png", ".jpg", ".jpeg", ".svg")
        return FileResponse(target, content_disposition_type="inline" if picture else "attachment", filename=target.name,
                            headers={"X-Content-Type-Options": "nosniff", "Content-Security-Policy": "sandbox; default-src 'none'; style-src 'unsafe-inline'"})

    @app.get("/api/tools")
    def tools() -> dict:
        """Where the outside programs are, from tools.yaml, and whether each one was found."""
        return config.tools()

    @app.get("/api/health")
    def health() -> dict:
        url = config.paper_model_url()
        try:
            up = requests.get(f"{url}/health", timeout=2).json()
        except (requests.RequestException, ValueError):
            up = None
        try:
            dag_up = requests.get(f"{config.dag_url()}/models", timeout=2).ok
        except requests.RequestException:
            dag_up = False
        return {"paper_model_url": url, "paper_model": up,
                "dag_url": config.dag_url(), "dag_model": config.dag_model(), "dag_model_up": dag_up}

    @app.get("/")
    def index() -> FileResponse:
        return FileResponse(config.FRONTEND / "index.html")

    app.mount("/", StaticFiles(directory=config.FRONTEND), name="frontend")
    return app


app = create_app()
