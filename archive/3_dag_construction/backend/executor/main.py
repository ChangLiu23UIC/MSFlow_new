import logging

from fastapi import FastAPI
from fastapi.responses import StreamingResponse
from pydantic import BaseModel

from executor.runner import WorkflowRunner
from executor.settings import Settings
from models.workflow import Workflow
from storage.minio_client import StorageService
from storage.skill_storage import SkillStorageService

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)

app = FastAPI(title="MSFlow Executor", version="0.1.0")
settings = Settings()
storage = StorageService()
skill_storage = SkillStorageService()


class ExecutionRequest(BaseModel):
    workflow: Workflow
    session_id: str
    skills_version: str
    model_name: str | None = None  # optional per-request override


@app.post("/execute")
async def execute(request: ExecutionRequest):
    """Execute a workflow, streaming SSE events."""

    request_settings = (
        settings.model_copy(update={"model_name": request.model_name})
        if request.model_name
        else settings
    )

    async def event_stream():
        runner = WorkflowRunner(
            workflow=request.workflow,
            session_id=request.session_id,
            skills_version=request.skills_version,
            settings=request_settings,
            storage=storage,
            skill_storage=skill_storage,
        )

        async for event in runner.run():
            yield event.sse_format()

    return StreamingResponse(
        event_stream(),
        media_type="text/event-stream",
        headers={
            "Cache-Control": "no-cache",
            "Connection": "keep-alive",
            "X-Accel-Buffering": "no",
        },
    )


@app.get("/health")
async def health():
    return {"status": "ok"}
