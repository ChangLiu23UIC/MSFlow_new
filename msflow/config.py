"""Where things live. Environment variables are read per call so tests can change them."""

from __future__ import annotations

import os
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
FRONTEND = ROOT / "frontend"
SAMPLE_PDF = ROOT / "archive" / "test_papers" / "test_1.pdf"


def data_dir() -> Path:
    """Uploads and caches. Not source; safe to delete."""
    return Path(os.getenv("MSFLOW_DATA") or ROOT / "data")


def runs_dir() -> Path:
    return Path(os.getenv("MSFLOW_RUNS_DIR") or data_dir() / "runs").resolve()


def skills_dir() -> Path:
    return Path(os.getenv("MSFLOW_SKILLS") or ROOT / "skills")


def dag_url() -> str:
    """OpenAI-style endpoint of the model that builds the workflow (llama.cpp serving Gemma)."""
    return (os.getenv("MSFLOW_DAG_URL") or "http://127.0.0.1:8020/v1").rstrip("/")


def dag_model() -> str:
    return os.getenv("MSFLOW_DAG_MODEL") or "gemma-4-E4B-it"


def dag_api_key() -> str | None:
    """Only for a hosted model; llama.cpp needs none."""
    return os.getenv("MSFLOW_DAG_API_KEY") or None


def paper_model_url() -> str:
    """Base URL of the Paper_model service (the fine-tuned Granite, a separate process).

    8010, not the service's own default of 8000, so it never collides with a web app.
    """
    return (os.getenv("MSFLOW_PAPER_MODEL_URL") or "http://127.0.0.1:8010").rstrip("/")


def tools_path() -> Path:
    """The file that says where the outside programs (MSFragger, msconvert, ...) are installed."""
    return Path(os.getenv("MSFLOW_TOOLS") or ROOT / "tools.yaml")


def tools() -> dict:
    """The programs and settings from tools.yaml, with whether each program is where it says.

    {"file": str, "exists": bool, "programs": {name: {"path": str, "found": bool}}, "settings": {...}}
    A missing file is not an error: only steps that need an outside program care.
    """
    import sys

    import yaml

    path = tools_path()
    try:
        data = yaml.safe_load(path.read_text(encoding="utf-8")) or {}
    except (OSError, yaml.YAMLError):
        data = {}
    if not isinstance(data, dict):
        data = {}
    listed = data.get("programs") if isinstance(data.get("programs"), dict) else {}
    programs = {str(name): str(where or "").strip() for name, where in listed.items()}
    if not programs.get("python"):
        programs["python"] = sys.executable
    settings = data.get("settings") if isinstance(data.get("settings"), dict) else {}
    return {
        "file": str(path), "exists": path.is_file(),
        "programs": {n: {"path": p, "found": bool(p) and Path(p).is_file()} for n, p in programs.items()},
        "settings": settings,
    }
