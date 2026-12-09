from __future__ import annotations

import uuid
from datetime import datetime, timezone
from typing import TYPE_CHECKING

from agent.models.session import Session, SessionSummary

if TYPE_CHECKING:
    from pydantic_ai.messages import ModelMessage

    from agent.models.messages import ChatMessage, ExecutionResult, ExecutionStateSave
    from db.repository import SessionRepository
    from models.workflow import Workflow


class SessionManager:
    def __init__(self, repository: SessionRepository) -> None:
        self._repo = repository

    async def create_session(self) -> Session:
        session_id = uuid.uuid4().hex[:12]
        now = datetime.now(tz=timezone.utc)
        row = await self._repo.create_session(session_id, now)
        return Session(
            id=row.id,
            title=row.title,
            created_at=row.created_at,
            updated_at=row.updated_at,
            files=row.files or [],
            workflow=row.workflow,
        )

    async def get_session(self, session_id: str) -> Session | None:
        row = await self._repo.get_session(session_id)
        if not row:
            return None
        return Session(
            id=row.id,
            title=row.title,
            created_at=row.created_at,
            updated_at=row.updated_at,
            files=row.files or [],
            workflow=row.workflow,
        )

    async def list_sessions(
        self, limit: int = 50, offset: int = 0
    ) -> list[SessionSummary]:
        rows = await self._repo.list_sessions(limit, offset)
        return [
            SessionSummary(
                id=r.id,
                title=r.title,
                created_at=r.created_at,
                updated_at=r.updated_at,
                has_workflow=r.workflow is not None,
            )
            for r in rows
        ]

    async def update_workflow(self, session_id: str, workflow: Workflow) -> None:
        await self._repo.update_workflow(session_id, workflow)

    async def add_file(self, session_id: str, filename: str) -> None:
        await self._repo.add_file(session_id, filename)

    async def update_title(self, session_id: str, title: str) -> None:
        await self._repo.update_title(session_id, title)

    async def delete_session(self, session_id: str) -> None:
        await self._repo.delete_session(session_id)

    # ── Chat messages (UI-facing) ───────────────────────────────────

    async def add_chat_message(self, session_id: str, message: ChatMessage) -> None:
        await self._repo.add_message(session_id, message)

    async def get_chat_messages(self, session_id: str) -> list[ChatMessage]:
        return await self._repo.get_messages(session_id)

    # ── pydantic-ai message history ─────────────────────────────────

    async def save_message_history(self, session_id: str, history_json: bytes) -> None:
        await self._repo.save_message_history(session_id, history_json)

    async def get_message_history(self, session_id: str) -> list[ModelMessage] | None:
        return await self._repo.get_message_history(session_id)

    # ── Execution state ─────────────────────────────────────────────

    async def save_execution_state(
        self,
        session_id: str,
        status: str,
        results: list[ExecutionResult] | None = None,
        steps: list[dict] | None = None,
        node_statuses: dict[str, str] | None = None,
    ) -> None:
        await self._repo.save_execution_state(
            session_id, status, results, steps, node_statuses
        )

    async def get_execution_state(self, session_id: str) -> ExecutionStateSave | None:
        return await self._repo.get_execution_state(session_id)
