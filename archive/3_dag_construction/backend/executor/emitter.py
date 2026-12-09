"""Event emitter for collecting and draining execution events."""

from __future__ import annotations

from typing import Literal

from utils.events import (
    BaseEvent,
    DoneEvent,
    ExecutionErrorEvent,
    LogEvent,
    NodeStatusEvent,
    ResultFile,
    ResultsEvent,
    ThoughtEvent,
    ToolCallEvent,
    ToolResultEvent,
)


class EventEmitter:
    """Collects typed execution events for batch draining."""

    def __init__(self) -> None:
        self._events: list[BaseEvent] = []

    def emit(self, event: BaseEvent) -> None:
        self._events.append(event)

    def drain(self) -> list[BaseEvent]:
        events = self._events[:]
        self._events.clear()
        return events

    def log(self, *, node_id: str, text: str) -> None:
        self.emit(LogEvent(node_id=node_id, text=text))

    def thought(self, text: str) -> None:
        self.emit(ThoughtEvent(text=text))

    def tool_call(self, *, call_id: str, name: str, call_input: dict | str) -> None:
        self.emit(ToolCallEvent(id=call_id, name=name, input=call_input))

    def tool_result(self, *, call_id: str, output: str, is_error: bool) -> None:
        self.emit(ToolResultEvent(id=call_id, output=output, is_error=is_error))

    def node_status(
        self,
        node_id: str,
        status: Literal["running", "completed", "failed"],
    ) -> None:
        self.emit(NodeStatusEvent(node_id=node_id, status=status))

    def execution_error(self, message: str) -> None:
        self.emit(ExecutionErrorEvent(message=message))

    def results(self, files: list[ResultFile]) -> None:
        self.emit(ResultsEvent(files=files))

    def done(self) -> None:
        self.emit(DoneEvent())
