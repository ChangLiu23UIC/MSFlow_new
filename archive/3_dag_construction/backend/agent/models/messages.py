from typing import Annotated, Literal

from pydantic import BaseModel, ConfigDict, Field


class TextPart(BaseModel):
    type: Literal["text"] = "text"
    content: str


class ChatToolCall(BaseModel):
    id: str
    name: str
    status: str  # "running" | "completed" | "error"
    input: dict | None = None
    output: str | None = None
    is_error: bool | None = None


class ToolCallPart(BaseModel):
    model_config = ConfigDict(populate_by_name=True)

    type: Literal["tool_call"] = "tool_call"
    tool_call: ChatToolCall = Field(
        validation_alias="toolCall",
        serialization_alias="toolCall",
    )


MessagePart = Annotated[TextPart | ToolCallPart, Field(discriminator="type")]


class ChatMessage(BaseModel):
    role: str  # "user" | "assistant" | "system"
    content: str
    selected_node_id: str | None = None  # context from UI selection
    parts: list[MessagePart] | None = None


class ChatRequest(BaseModel):
    messages: list[ChatMessage]
    workflow: dict | None = None  # current workflow state, if any
    selected_node_id: str | None = None
    session_id: str | None = None
    model_name: str | None = None  # override backend default (e.g. "litellm:gpt-4o")


class StreamChunk(BaseModel):
    type: str  # "text" | "reasoning" | "workflow" | "workflow_patch" | "error"
    content: str | dict


class AvailableModel(BaseModel):
    """A single model that the user can select in the UI."""

    id: str  # ready to hand to resolve_model, e.g. "litellm:gpt-4o"
    label: str  # human-readable, e.g. "gpt-4o"
    provider: str  # e.g. "openai", "anthropic" (from LiteLLM's `owned_by`)


class ModelsResponse(BaseModel):
    """Response shape for GET /api/models."""

    models: list[AvailableModel]
    default_chat_model: str
    default_executor_model: str


class ExecuteRequest(BaseModel):
    """Optional body for POST /api/sessions/{id}/execute."""

    model_name: str | None = None  # override executor default


class ExecutionResult(BaseModel):
    """A single result file produced by workflow execution."""

    filename: str
    size: int
    node_id: str


class SessionUpdate(BaseModel):
    """PATCH request body for updating session metadata."""

    title: str | None = None


class ExecutionStateSave(BaseModel):
    """POST request body for saving execution state."""

    status: str
    results: list[ExecutionResult] | None = None
    steps: list[dict] | None = None
    node_statuses: dict[str, str] | None = None
