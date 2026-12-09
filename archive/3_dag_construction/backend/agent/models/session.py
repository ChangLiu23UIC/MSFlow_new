from datetime import datetime  # noqa: TC003 — Pydantic needs runtime access

from pydantic import BaseModel


class Session(BaseModel):
    id: str
    title: str | None = None
    created_at: datetime
    updated_at: datetime | None = None
    files: list[str] = []
    workflow: dict | None = None


class SessionSummary(BaseModel):
    id: str
    title: str | None
    created_at: datetime
    updated_at: datetime | None
    has_workflow: bool
