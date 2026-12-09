from __future__ import annotations

from datetime import datetime, timezone
from typing import TYPE_CHECKING

from pydantic_ai.messages import ModelMessage, ModelMessagesTypeAdapter
from sqlalchemy import delete, func, select

from agent.models.messages import ChatMessage, ExecutionResult, ExecutionStateSave

if TYPE_CHECKING:
    from sqlalchemy.ext.asyncio import AsyncSession, async_sessionmaker

    from models.workflow import Workflow

from db.models import (
    ExecutionStateRow,
    MessageHistoryRow,
    MessageRow,
    SessionRow,
)


class SessionRepository:
    def __init__(self, session_factory: async_sessionmaker[AsyncSession]) -> None:
        self._session_factory = session_factory

    # ── Session CRUD ────────────────────────────────────────────────

    async def create_session(self, session_id: str, created_at: datetime) -> SessionRow:
        async with self._session_factory() as db:
            row = SessionRow(id=session_id, created_at=created_at, files=[])
            db.add(row)
            await db.commit()
            await db.refresh(row)
            return row

    async def get_session(self, session_id: str) -> SessionRow | None:
        async with self._session_factory() as db:
            return await db.get(SessionRow, session_id)

    async def list_sessions(self, limit: int = 50, offset: int = 0) -> list[SessionRow]:
        async with self._session_factory() as db:
            # Only return sessions that have at least one message
            has_messages = (
                select(MessageRow.session_id)
                .where(MessageRow.session_id == SessionRow.id)
                .correlate(SessionRow)
                .exists()
            )
            stmt = (
                select(SessionRow)
                .where(has_messages)
                .order_by(SessionRow.updated_at.desc())
                .limit(limit)
                .offset(offset)
            )
            result = await db.execute(stmt)
            return list(result.scalars().all())

    async def update_title(self, session_id: str, title: str) -> None:
        async with self._session_factory() as db:
            row = await db.get(SessionRow, session_id)
            if row:
                row.title = title
                await db.commit()

    async def update_workflow(self, session_id: str, workflow: Workflow) -> None:
        async with self._session_factory() as db:
            row = await db.get(SessionRow, session_id)
            if row:
                row.workflow = workflow.model_dump()
                row.updated_at = datetime.now(timezone.utc)
                await db.commit()

    async def add_file(self, session_id: str, filename: str) -> None:
        async with self._session_factory() as db:
            row = await db.get(SessionRow, session_id)
            if row and filename not in (row.files or []):
                row.files = [*(row.files or []), filename]
                await db.commit()

    async def delete_session(self, session_id: str) -> None:
        async with self._session_factory() as db:
            await db.execute(delete(SessionRow).where(SessionRow.id == session_id))
            await db.commit()

    # ── Chat Messages (UI-facing) ───────────────────────────────────

    async def add_message(self, session_id: str, message: ChatMessage) -> None:
        parts_json = None
        if message.parts:
            parts_json = [p.model_dump(by_alias=True) for p in message.parts]

        async with self._session_factory() as db:
            count_stmt = (
                select(func.count())
                .select_from(MessageRow)
                .where(MessageRow.session_id == session_id)
            )
            result = await db.execute(count_stmt)
            sort_order = result.scalar() or 0

            row = MessageRow(
                session_id=session_id,
                role=message.role,
                content=message.content,
                selected_node_id=message.selected_node_id,
                parts_json=parts_json,
                sort_order=sort_order,
            )
            db.add(row)
            await db.commit()

    async def get_messages(self, session_id: str) -> list[ChatMessage]:
        async with self._session_factory() as db:
            stmt = (
                select(MessageRow)
                .where(MessageRow.session_id == session_id)
                .order_by(MessageRow.sort_order)
            )
            result = await db.execute(stmt)
            return [
                ChatMessage(
                    role=r.role,
                    content=r.content,
                    selected_node_id=r.selected_node_id,
                    parts=r.parts_json,
                )
                for r in result.scalars().all()
            ]

    # ── LLM Message History (pydantic-ai native) ───────────────────

    async def save_message_history(self, session_id: str, messages_json: bytes) -> None:
        async with self._session_factory() as db:
            row = await db.scalar(
                select(MessageHistoryRow).where(
                    MessageHistoryRow.session_id == session_id
                )
            )
            if row:
                row.messages_json = messages_json.decode("utf-8")
                row.updated_at = datetime.now(timezone.utc)
            else:
                db.add(
                    MessageHistoryRow(
                        session_id=session_id,
                        messages_json=messages_json.decode("utf-8"),
                    )
                )
            await db.commit()

    async def get_message_history(self, session_id: str) -> list[ModelMessage] | None:
        async with self._session_factory() as db:
            row = await db.scalar(
                select(MessageHistoryRow).where(
                    MessageHistoryRow.session_id == session_id
                )
            )
            if row and row.messages_json:
                return ModelMessagesTypeAdapter.validate_json(
                    row.messages_json.encode("utf-8"),
                )
            return None

    # ── Execution State ─────────────────────────────────────────────

    async def save_execution_state(
        self,
        session_id: str,
        status: str,
        results: list[ExecutionResult] | None = None,
        steps: list[dict] | None = None,
        node_statuses: dict[str, str] | None = None,
    ) -> None:
        results_json = [r.model_dump() for r in results] if results else None
        async with self._session_factory() as db:
            row = await db.scalar(
                select(ExecutionStateRow).where(
                    ExecutionStateRow.session_id == session_id
                )
            )
            if row:
                row.status = status
                row.results_json = results_json
                row.steps_json = steps
                row.node_statuses_json = node_statuses
                row.updated_at = datetime.now(timezone.utc)
            else:
                db.add(
                    ExecutionStateRow(
                        session_id=session_id,
                        status=status,
                        results_json=results_json,
                        steps_json=steps,
                        node_statuses_json=node_statuses,
                    )
                )
            await db.commit()

    async def get_execution_state(self, session_id: str) -> ExecutionStateSave | None:
        async with self._session_factory() as db:
            row = await db.scalar(
                select(ExecutionStateRow).where(
                    ExecutionStateRow.session_id == session_id
                )
            )
            if not row:
                return None
            results = None
            if row.results_json:
                results = [ExecutionResult(**r) for r in row.results_json]
            return ExecutionStateSave(
                status=row.status,
                results=results,
                steps=row.steps_json,
                node_statuses=row.node_statuses_json,
            )
