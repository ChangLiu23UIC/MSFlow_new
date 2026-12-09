"""Typed SSE event models shared across chat and execution agents."""

from __future__ import annotations

from enum import Enum
from typing import Literal

from pydantic import BaseModel

from models.workflow import (  # noqa: TC001 (runtime Pydantic fields)
    Workflow,
    WorkflowPatch,
)

# ── Event type enum ────────────────────────────────────────────────


class EventType(str, Enum):
    """All SSE event types used by chat and execution streams."""

    # Shared
    TOOL_CALL = "tool_call"
    TOOL_RESULT = "tool_result"
    DONE = "done"

    # Chat-specific
    TEXT = "text"
    REASONING = "reasoning"
    WORKFLOW = "workflow"
    WORKFLOW_PATCH = "workflow_patch"
    ERROR = "error"
    SESSION_TITLE = "session_title"

    # Execution-specific
    LOG = "log"
    THOUGHT = "thought"
    NODE_STATUS = "node_status"
    EXECUTION_ERROR = "execution_error"
    RESULTS = "results"


# ── Base event ─────────────────────────────────────────────────────


class BaseEvent(BaseModel):
    """Base class for all SSE events. Subclasses set a fixed type."""

    type: EventType

    def sse_format(self) -> str:
        """Serialize this event as an SSE string."""
        return (
            f"event: {self.type.value}\n"
            f"data: {self.model_dump_json(exclude={'type'})}\n\n"
        )


# ── Shared events ─────────────────────────────────────────────────


class ToolCallEvent(BaseEvent):
    type: Literal[EventType.TOOL_CALL] = EventType.TOOL_CALL
    id: str
    name: str
    input: dict | str


class ToolResultEvent(BaseEvent):
    type: Literal[EventType.TOOL_RESULT] = EventType.TOOL_RESULT
    id: str
    output: str
    is_error: bool
    name: str | None = None


class DoneEvent(BaseEvent):
    type: Literal[EventType.DONE] = EventType.DONE


# ── Chat events ────────────────────────────────────────────────────


class TextEvent(BaseEvent):
    type: Literal[EventType.TEXT] = EventType.TEXT
    content: str


class ReasoningEvent(BaseEvent):
    type: Literal[EventType.REASONING] = EventType.REASONING
    content: str


class WorkflowEvent(BaseEvent):
    type: Literal[EventType.WORKFLOW] = EventType.WORKFLOW
    workflow: Workflow

    def sse_format(self) -> str:
        return f"event: {self.type.value}\ndata: {self.workflow.model_dump_json()}\n\n"


class WorkflowPatchEvent(BaseEvent):
    type: Literal[EventType.WORKFLOW_PATCH] = EventType.WORKFLOW_PATCH
    patch: WorkflowPatch

    def sse_format(self) -> str:
        return f"event: {self.type.value}\ndata: {self.patch.model_dump_json()}\n\n"


class ErrorEvent(BaseEvent):
    type: Literal[EventType.ERROR] = EventType.ERROR
    message: str


class SessionTitleEvent(BaseEvent):
    type: Literal[EventType.SESSION_TITLE] = EventType.SESSION_TITLE
    title: str


# ── Execution events ──────────────────────────────────────────────


class LogEvent(BaseEvent):
    type: Literal[EventType.LOG] = EventType.LOG
    node_id: str
    text: str


class ThoughtEvent(BaseEvent):
    type: Literal[EventType.THOUGHT] = EventType.THOUGHT
    text: str


class NodeStatusEvent(BaseEvent):
    type: Literal[EventType.NODE_STATUS] = EventType.NODE_STATUS
    node_id: str
    status: Literal["running", "completed", "failed"]


class ResultFile(BaseModel):
    filename: str
    size: int
    node_id: str


class ResultsEvent(BaseEvent):
    type: Literal[EventType.RESULTS] = EventType.RESULTS
    files: list[ResultFile]


class ExecutionErrorEvent(BaseEvent):
    type: Literal[EventType.EXECUTION_ERROR] = EventType.EXECUTION_ERROR
    message: str


# ── Typed unions ───────────────────────────────────────────────────

ChatEvent = (
    TextEvent
    | ReasoningEvent
    | WorkflowEvent
    | WorkflowPatchEvent
    | ToolCallEvent
    | ToolResultEvent
    | ErrorEvent
    | DoneEvent
)

ExecutionEvent = (
    LogEvent
    | ThoughtEvent
    | ToolCallEvent
    | ToolResultEvent
    | NodeStatusEvent
    | ExecutionErrorEvent
    | ResultsEvent
    | DoneEvent
)
