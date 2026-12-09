import logging
import os

import httpx
from fastapi import APIRouter, HTTPException, UploadFile
from fastapi.responses import Response, StreamingResponse

from agent.models.messages import (
    AvailableModel,
    ChatRequest,
    ExecuteRequest,
    ExecutionStateSave,
    ModelsResponse,
    SessionUpdate,
)
from agent.registry.skill_registry import SkillRegistry
from agent.session.manager import SessionManager
from agent.workflow_agent import (
    non_streaming_generator,
    streaming_generator,
)
from models.workflow import Workflow
from storage.minio_client import StorageService
from utils.events import ExecutionErrorEvent

logger = logging.getLogger(__name__)

router = APIRouter()

# These will be set during app startup
_skill_registry: SkillRegistry | None = None
_model_name: str = "openai:gpt-4o"
_storage: StorageService | None = None
_session_manager: SessionManager | None = None


def configure(
    skill_registry: SkillRegistry,
    model_name: str = "openai:gpt-4o",
    storage: StorageService | None = None,
    session_manager: SessionManager | None = None,
):
    global _skill_registry, _model_name, _storage, _session_manager
    _skill_registry = skill_registry
    _model_name = model_name
    _storage = storage
    _session_manager = session_manager


# ── Skills ────────────────────────────────────────────────────────────


@router.get("/skills")
async def list_skills():
    """List all available skills."""
    if not _skill_registry:
        raise HTTPException(
            status_code=500,
            detail="Skill registry not initialized",
        )
    return [skill.model_dump() for skill in _skill_registry.list_all()]


@router.get("/skills/{name}")
async def get_skill(name: str):
    """Get a specific skill definition."""
    if not _skill_registry:
        raise HTTPException(
            status_code=500,
            detail="Skill registry not initialized",
        )
    skill = _skill_registry.get(name)
    if not skill:
        raise HTTPException(
            status_code=404,
            detail=f"Skill '{name}' not found",
        )
    return skill.model_dump()


# ── Models ────────────────────────────────────────────────────────────


def _fallback_models(chat_default: str, executor_default: str) -> list[AvailableModel]:
    """Build a minimal static model list from the env defaults.

    Used when LiteLLM isn't configured or its /v1/models call fails, so the
    UI still has something to render.
    """
    seen: dict[str, AvailableModel] = {}
    for raw in (chat_default, executor_default):
        if not raw or raw in seen:
            continue
        if ":" in raw:
            provider, label = raw.split(":", 1)
        else:
            provider, label = "unknown", raw
        seen[raw] = AvailableModel(id=raw, label=label, provider=provider)
    return list(seen.values())


async def _fetch_litellm_models(
    api_base: str, api_key: str | None
) -> list[AvailableModel]:
    """Hit LiteLLM's OpenAI-compatible /v1/models and normalize the response."""
    url = f"{api_base.rstrip('/')}/v1/models"
    headers: dict[str, str] = {}
    if api_key:
        headers["Authorization"] = f"Bearer {api_key}"

    async with httpx.AsyncClient(timeout=10.0) as client:
        resp = await client.get(url, headers=headers)
        resp.raise_for_status()
        body = resp.json()

    data = body.get("data", []) if isinstance(body, dict) else []
    models: list[AvailableModel] = []
    for entry in data:
        if not isinstance(entry, dict):
            continue
        raw_id = entry.get("id")
        if not isinstance(raw_id, str) or not raw_id:
            continue
        provider = entry.get("owned_by") or "litellm"
        models.append(
            AvailableModel(
                id=f"litellm:{raw_id}",
                label=raw_id,
                provider=str(provider),
            )
        )
    return models


@router.get("/models", response_model=ModelsResponse)
async def list_models() -> ModelsResponse:
    """List models available for chat and executor selection."""
    chat_default = _model_name
    executor_default = os.getenv(
        "EXECUTOR_MODEL_NAME", "anthropic:claude-sonnet-4-20250514"
    )

    litellm_base = os.getenv("LITELLM_API_BASE")
    litellm_key = os.getenv("LITELLM_API_KEY")

    models: list[AvailableModel] = []
    if litellm_base:
        try:
            models = await _fetch_litellm_models(litellm_base, litellm_key)
        except Exception as exc:
            logger.warning("LiteLLM /v1/models fetch failed: %s", exc)

    if not models:
        models = _fallback_models(chat_default, executor_default)

    return ModelsResponse(
        models=models,
        default_chat_model=chat_default,
        default_executor_model=executor_default,
    )


# ── Sessions ──────────────────────────────────────────────────────────


@router.post("/sessions")
async def create_session():
    """Create a new session."""
    if not _session_manager:
        raise HTTPException(
            status_code=500,
            detail="Session manager not initialized",
        )
    session = await _session_manager.create_session()
    return {"session_id": session.id}


@router.get("/sessions/{session_id}/files")
async def list_session_files(session_id: str):
    """List files in a session."""
    if not _session_manager or not _storage:
        raise HTTPException(
            status_code=500,
            detail="Services not initialized",
        )
    session = await _session_manager.get_session(session_id)
    if not session:
        raise HTTPException(status_code=404, detail="Session not found")
    files = _storage.list_files(session_id)
    return {"files": files}


# ── File Upload ───────────────────────────────────────────────────────


@router.post("/sessions/{session_id}/upload")
async def upload_file(session_id: str, file: UploadFile):
    """Upload a file to a session."""
    if not _session_manager or not _storage:
        raise HTTPException(
            status_code=500,
            detail="Services not initialized",
        )
    session = await _session_manager.get_session(session_id)
    if not session:
        raise HTTPException(status_code=404, detail="Session not found")

    data = await file.read()
    content_type = file.content_type or "application/octet-stream"
    filename = file.filename or "untitled"

    _storage.upload_file(session_id, filename, data, content_type)
    await _session_manager.add_file(session_id, filename)

    return {
        "filename": filename,
        "size": len(data),
        "content_type": content_type,
        "session_id": session_id,
    }


# ── Session History ───────────────────────────────────────────────────


@router.get("/sessions")
async def list_sessions(limit: int = 50, offset: int = 0):
    """List all sessions, most recently updated first."""
    if not _session_manager:
        raise HTTPException(status_code=500, detail="Session manager not initialized")
    sessions = await _session_manager.list_sessions(limit, offset)
    return {"sessions": [s.model_dump() for s in sessions]}


@router.get("/sessions/{session_id}")
async def get_session_detail(session_id: str):
    """Get full session state for restoring a session."""
    if not _session_manager:
        raise HTTPException(status_code=500, detail="Session manager not initialized")

    session = await _session_manager.get_session(session_id)
    if not session:
        raise HTTPException(status_code=404, detail="Session not found")

    messages = await _session_manager.get_chat_messages(session_id)
    execution = await _session_manager.get_execution_state(session_id)

    return {
        "session": session.model_dump(),
        "messages": [m.model_dump(by_alias=True) for m in messages],
        "execution": execution.model_dump() if execution else None,
    }


@router.delete("/sessions/{session_id}")
async def delete_session(session_id: str):
    """Delete a session and all associated data."""
    if not _session_manager:
        raise HTTPException(status_code=500, detail="Session manager not initialized")
    await _session_manager.delete_session(session_id)
    return {"ok": True}


@router.patch("/sessions/{session_id}")
async def update_session(session_id: str, body: SessionUpdate):
    """Update session metadata (e.g. title)."""
    if not _session_manager:
        raise HTTPException(status_code=500, detail="Session manager not initialized")
    if body.title is not None:
        await _session_manager.update_title(session_id, body.title)
    return {"ok": True}


@router.post("/sessions/{session_id}/execution-state")
async def save_execution_state(session_id: str, body: ExecutionStateSave):
    """Save final execution status and results."""
    if not _session_manager:
        raise HTTPException(status_code=500, detail="Session manager not initialized")
    await _session_manager.save_execution_state(
        session_id, body.status, body.results, body.steps, body.node_statuses
    )
    return {"ok": True}


# ── Chat Streaming ──────────────────────────────────────────────────


@router.post("/chat/stream")
async def chat_stream(request: ChatRequest):
    """Stream chat responses via SSE."""
    if not _skill_registry:
        raise HTTPException(
            status_code=500,
            detail="Skill registry not initialized",
        )

    stream_llm = os.getenv("STREAM_LLM", "false").lower() == "true"
    model_name = request.model_name or _model_name

    if stream_llm:
        gen = streaming_generator(
            request, _skill_registry, model_name, _session_manager, _storage
        )
    else:
        gen = non_streaming_generator(
            request, _skill_registry, model_name, _session_manager, _storage
        )

    return StreamingResponse(
        gen,
        media_type="text/event-stream",
        headers={
            "Cache-Control": "no-cache",
            "Connection": "keep-alive",
            "X-Accel-Buffering": "no",
        },
    )


# ── Execution Proxy ──────────────────────────────────────────────────


@router.post("/sessions/{session_id}/execute")
async def execute_workflow(
    session_id: str,
    request: ExecuteRequest | None = None,
):
    """Proxy execution request to the executor service."""
    if not _session_manager:
        raise HTTPException(
            status_code=500,
            detail="Services not initialized",
        )

    session = await _session_manager.get_session(session_id)
    if not session:
        raise HTTPException(status_code=404, detail="Session not found")
    if not session.workflow:
        raise HTTPException(
            status_code=400,
            detail="No workflow in this session",
        )

    executor_url = os.getenv("EXECUTOR_URL", "http://executor:8001")

    payload: dict = {
        "workflow": session.workflow,
        "session_id": session_id,
        "skills_version": (_skill_registry.skills_version if _skill_registry else ""),
    }
    if request and request.model_name:
        payload["model_name"] = request.model_name

    async def proxy_sse():
        async with (
            httpx.AsyncClient(timeout=None) as client,
            client.stream(
                "POST",
                f"{executor_url}/execute",
                json=payload,
                headers={"Accept": "text/event-stream"},
            ) as resp,
        ):
            if resp.status_code != 200:
                body = await resp.aread()
                yield ExecutionErrorEvent(
                    message=f"Executor error: {body.decode()}",
                ).sse_format()
                return
            async for chunk in resp.aiter_bytes():
                yield chunk

    return StreamingResponse(
        proxy_sse(),
        media_type="text/event-stream",
        headers={
            "Cache-Control": "no-cache",
            "Connection": "keep-alive",
            "X-Accel-Buffering": "no",
        },
    )


# ── Result Download ──────────────────────────────────────────────────


@router.get("/sessions/{session_id}/results/{filename}")
async def download_result(session_id: str, filename: str):
    """Download a result file from a session."""
    if not _storage:
        raise HTTPException(status_code=500, detail="Storage not initialized")

    try:
        object_name = f"{session_id}/results/{filename}"
        data = _storage.client.get_object(_storage.bucket, object_name)
        content = data.read()
        data.close()
        data.release_conn()

        content_type = "application/octet-stream"
        if filename.endswith(".csv"):
            content_type = "text/csv"
        elif filename.endswith(".txt"):
            content_type = "text/plain"
        elif filename.endswith(".md"):
            content_type = "text/markdown"
        elif filename.endswith(".png"):
            content_type = "image/png"
        elif filename.endswith(".svg"):
            content_type = "image/svg+xml"

        return Response(
            content=content,
            media_type=content_type,
            headers={
                "Content-Disposition": (f'attachment; filename="{filename}"'),
            },
        )
    except Exception as err:
        raise HTTPException(
            status_code=404,
            detail="Result file not found",
        ) from err


# ── Experiment Spec ──────────────────────────────────────────────────


@router.get("/sessions/{session_id}/spec")
async def get_session_spec(session_id: str):
    """Return the experiment spec emitted for this session (YAML).

    404 until a spec has been emitted — that is, until the session has files and the
    user has said what they want done with them.
    """
    if not _storage:
        raise HTTPException(status_code=500, detail="Storage not initialized")
    try:
        content = _storage.download_file(session_id, "spec.yaml")
    except Exception as err:
        raise HTTPException(
            status_code=404, detail="No spec emitted for this session yet"
        ) from err
    return Response(
        content=content,
        media_type="application/x-yaml",
        headers={"Content-Disposition": 'inline; filename="spec.yaml"'},
    )


# ── Workflow Validation ──────────────────────────────────────────────


@router.post("/workflow/validate")
async def validate_workflow(workflow: Workflow):
    """Validate a workflow's type compatibility."""
    if not _skill_registry:
        raise HTTPException(
            status_code=500,
            detail="Skill registry not initialized",
        )

    errors = workflow.validate_skills(_skill_registry)
    return {
        "valid": len(errors) == 0,
        "errors": errors,
    }
