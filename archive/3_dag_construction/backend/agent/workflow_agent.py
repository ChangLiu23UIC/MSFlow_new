import json
import logging
import os
import traceback
from dataclasses import dataclass, field
from typing import Any

import yaml
from pydantic import ValidationError
from pydantic_ai import (
    Agent,
    FunctionToolCallEvent,
    FunctionToolResultEvent,
    PartDeltaEvent,
    PartStartEvent,
    RunContext,
    TextPart,
    TextPartDelta,
    ThinkingPart,
    ThinkingPartDelta,
)
from pydantic_ai.agent import AgentRun, CallToolsNode
from pydantic_ai.messages import ModelResponse, ToolReturnPart
from pydantic_ai.settings import ModelSettings

from agent.conformance import check, repair_prompt
from agent.models.messages import (
    ChatMessage,
    ChatRequest,
    ChatToolCall,
    ToolCallPart,
)
from agent.models.messages import TextPart as MsgTextPart
from agent.prompts import EDIT_CONTEXT_TEMPLATE, SYSTEM_PROMPT
from agent.registry.skill_registry import SkillRegistry
from agent.session.manager import SessionManager
from agent.spec_context import build_session_spec_async, spec_prompt
from models.workflow import (
    EdgeSpec,
    NodeSpec,
    Workflow,
    WorkflowEdge,
    WorkflowNode,
    WorkflowNodeConfig,
    WorkflowPatch,
)
from storage.minio_client import StorageService
from utils.events import (
    DoneEvent,
    ErrorEvent,
    ReasoningEvent,
    SessionTitleEvent,
    TextEvent,
    ToolCallEvent,
    ToolResultEvent,
    WorkflowEvent,
    WorkflowPatchEvent,
)
from utils.model_resolution import resolve_model, thinking_settings


@dataclass
class WorkflowBuilder:
    """Accumulates nodes one at a time, assembles final Workflow."""

    nodes: list[NodeSpec] = field(default_factory=list)
    edges: list[EdgeSpec] = field(default_factory=list)
    title: str = ""
    description: str = ""
    workflow_id: str = field(default_factory=lambda: os.urandom(6).hex())

    def _to_workflow_nodes(self) -> list[WorkflowNode]:
        return [
            WorkflowNode(
                id=n.id,
                title=n.title,
                description=n.description,
                skill_ref=n.skill,
                config=WorkflowNodeConfig(
                    skill_name=n.skill,
                    parameters=n.parameters,
                ),
            )
            for n in self.nodes
        ]

    def build_snapshot(self) -> Workflow:
        """Snapshot with current nodes + edges. Skips DAG validation."""
        wf_edges = [
            WorkflowEdge(source=e.source, target=e.target, label=e.label)
            for e in self.edges
        ]
        return Workflow.model_construct(
            id=self.workflow_id,
            title=self.title,
            description=self.description,
            nodes=self._to_workflow_nodes(),
            edges=wf_edges,
        )

    def build(self) -> Workflow:
        """Assemble the complete Workflow from accumulated nodes and edges."""
        wf_edges = [
            WorkflowEdge(
                source=e.source,
                target=e.target,
                label=e.label,
            )
            for e in self.edges
        ]
        return Workflow(
            id=self.workflow_id,
            title=self.title,
            description=self.description,
            nodes=self._to_workflow_nodes(),
            edges=wf_edges,
        )


@dataclass
class ChatDeps:
    """Dependencies passed through the agent run."""

    captured_workflow: Workflow | None = field(default=None)
    pending_snapshots: list[Workflow] = field(default_factory=list)
    captured_patch: WorkflowPatch | None = field(default=None)
    builder: WorkflowBuilder = field(default_factory=WorkflowBuilder)
    message_parts: list = field(default_factory=list)


# The DAG is built through validated tool calls: the model picks nodes and wiring, not
# prose. A low temperature makes repeated builds of the same spec agree with each other.
DAG_TEMPERATURE = 0.1


def _dag_settings(model_name: str) -> ModelSettings | None:
    """Thinking/reasoning settings for this model, plus a pinned low temperature.

    Anthropic's API rejects any temperature other than 1 while extended thinking is
    enabled, so those models keep their thinking config untouched rather than being
    handed a setting that would fail the request.
    """
    base = thinking_settings(model_name)
    if base and "anthropic_thinking" in base:
        return base
    return {**(base or {}), "temperature": DAG_TEMPERATURE}


def create_chat_agent(
    skill_registry: SkillRegistry,
    model_name: str = "openai:gpt-4o",
    extra_context: str = "",
) -> tuple[Agent[ChatDeps, str], ModelSettings | None]:
    """Create a chat agent with multi-step workflow generation."""
    skills_description = skill_registry.to_prompt_description()
    instructions = SYSTEM_PROMPT.format(skills_description=skills_description)
    if extra_context:
        instructions += extra_context

    resolved = resolve_model(
        model_name,
        litellm_api_key=os.getenv("LITELLM_API_KEY"),
        litellm_api_base=os.getenv("LITELLM_API_BASE"),
    )
    agent: Agent[ChatDeps, str] = Agent(
        model=resolved,
        instructions=instructions,
        output_type=str,
        deps_type=ChatDeps,
        retries=3,
    )

    @agent.tool
    async def set_workflow_metadata(
        ctx: RunContext[ChatDeps],
        title: str,
        description: str,
    ) -> str:
        """Set the workflow title and description. Call this first."""
        ctx.deps.builder.title = title
        ctx.deps.builder.description = description
        ctx.deps.pending_snapshots.append(ctx.deps.builder.build_snapshot())
        return f"Workflow metadata set: '{title}'. Now call add_node for each step."

    @agent.tool
    async def add_node(
        ctx: RunContext[ChatDeps],
        node: NodeSpec,
    ) -> str:
        """Add a single node to the workflow. Call once per step.

        The node needs: id (short kebab-case), skill (from registry),
        title, description, and parameters dict.
        """
        skill = skill_registry.get(node.skill)
        if not skill:
            return f"Error: unknown skill '{node.skill}'. Fix and call add_node again."

        errors: list[str] = []
        for p in skill.parameters:
            if p.required and p.name not in node.parameters and p.default is None:
                errors.append(f"Missing required param '{p.name}'")
        if errors:
            return "Errors: " + "; ".join(errors) + ". Fix and call add_node again."

        ctx.deps.builder.nodes.append(node)
        ctx.deps.pending_snapshots.append(ctx.deps.builder.build_snapshot())
        existing = [n.id for n in ctx.deps.builder.nodes]
        return f"Added node '{node.id}'. Nodes so far: {existing}."

    @agent.tool
    async def add_edge(
        ctx: RunContext[ChatDeps],
        source: str,
        target: str,
        label: str = "",
    ) -> str:
        """Add a single edge connecting two nodes. Call once per connection.

        Args:
            source: source node id
            target: target node id
            label: file type flowing between nodes (e.g. "*.csv"), optional
        """
        if source == target:
            return f"Error: source and target must be different nodes (got '{source}')."
        node_ids = {n.id for n in ctx.deps.builder.nodes}
        if source not in node_ids:
            return f"Error: source '{source}' not found in nodes."
        if target not in node_ids:
            return f"Error: target '{target}' not found in nodes."
        ctx.deps.builder.edges.append(
            EdgeSpec(source=source, target=target, label=label or None)
        )
        ctx.deps.pending_snapshots.append(ctx.deps.builder.build_snapshot())
        count = len(ctx.deps.builder.edges)
        return f"Edge {source} → {target} added ({count} total)."

    @agent.tool
    async def finish_workflow(
        ctx: RunContext[ChatDeps],
    ) -> str:
        """Finalize the workflow. Call after all add_node and add_edge calls."""
        if not ctx.deps.builder.nodes:
            return "Error: add at least one node first."
        if not ctx.deps.builder.edges:
            return "Error: add at least one edge first."
        try:
            workflow = ctx.deps.builder.build()
            ctx.deps.captured_workflow = workflow
            return (
                f"Workflow '{workflow.title}' created with "
                f"{len(workflow.nodes)} nodes and {len(workflow.edges)} edges."
            )
        except ValidationError as e:
            return (
                f"DAG validation failed: {e}. Fix edges and call finish_workflow again."
            )

    # @agent.tool
    # async def edit_workflow(
    #     ctx: RunContext[ChatDeps],
    #     patch: WorkflowPatch,
    # ) -> str:
    #     """Edit an existing workflow. Only include changes needed."""
    #     ctx.deps.captured_patch = patch
    #     changes = []
    #     if patch.updated_nodes:
    #         changes.append(f"{len(patch.updated_nodes)} updated")
    #     if patch.added_nodes:
    #         changes.append(f"{len(patch.added_nodes)} added")
    #     if patch.removed_node_ids:
    #         changes.append(f"{len(patch.removed_node_ids)} removed")
    #     return f"Patch applied: {', '.join(changes) or 'no changes'}."

    return agent, _dag_settings(model_name)


def build_edit_prompt(
    user_message: str,
    workflow: dict,
    selected_node_id: str | None = None,
) -> str:
    """Build a prompt for editing an existing workflow."""
    if selected_node_id:
        return EDIT_CONTEXT_TEMPLATE.format(
            node_id=selected_node_id,
            workflow_json=json.dumps(workflow, indent=2),
            user_message=user_message,
        )
    return (
        f"Current workflow:\n{json.dumps(workflow, indent=2)}\n\n"
        f"User's request: {user_message}\n\n"
        "Use the `edit_workflow` tool to apply the requested changes."
    )


# ── SSE Helpers ─────────────────────────────────────────────────────

logger = logging.getLogger("msflow.chat")


def _handle_stream_event(event: object) -> list[str]:
    """Convert a pydantic-ai stream event to SSE strings."""
    results: list[str] = []

    if isinstance(event, PartStartEvent):
        part = event.part
        if isinstance(part, ThinkingPart) and part.content:
            results.append(ReasoningEvent(content=part.content).sse_format())
        elif isinstance(part, TextPart) and part.content:
            results.append(TextEvent(content=part.content).sse_format())
    elif isinstance(event, PartDeltaEvent):
        delta = event.delta
        if isinstance(delta, ThinkingPartDelta) and delta.content_delta:
            results.append(ReasoningEvent(content=delta.content_delta).sse_format())
        elif isinstance(delta, TextPartDelta) and delta.content_delta:
            results.append(TextEvent(content=delta.content_delta).sse_format())

    return results


async def _handle_tool_results(
    deps: ChatDeps,
    session_id: str | None,
    session_manager: SessionManager | None,
) -> list[str]:
    """Emit SSE events for final workflow / patch captures."""
    results: list[str] = []

    if deps.captured_workflow:
        results.append(WorkflowEvent(workflow=deps.captured_workflow).sse_format())
        if session_id and session_manager:
            await session_manager.update_workflow(session_id, deps.captured_workflow)
            # Use the workflow title as the session title
            wf_title = deps.captured_workflow.title
            if wf_title:
                await session_manager.update_title(session_id, wf_title)
                results.append(SessionTitleEvent(title=wf_title).sse_format())
        deps.captured_workflow = None

    if deps.captured_patch:
        results.append(WorkflowPatchEvent(patch=deps.captured_patch).sse_format())
        deps.captured_patch = None

    return results


# ── Chat Generators ─────────────────────────────────────────────────


async def _spec_context(
    session_id: str,
    files: list[str],
    user_message: str,
    storage: StorageService | None,
) -> str:
    """Build the spec, persist it, and return the prompt block.

    A spec is an improvement, not a precondition: any failure falls back to the plain
    file list so chat keeps working.
    """
    file_list = "\n".join(f"  - {f}" for f in files)
    fallback = (
        f"\n\n## Uploaded Files\nThe user has uploaded the following files to this "
        f"session:\n{file_list}\nUse these exact filenames in node parameters."
    )
    try:
        yaml_text, prov = await build_session_spec_async(
            session_id, files, user_message, storage
        )
        if not yaml_text:
            return fallback

        if storage is not None:
            storage.upload_file(
                session_id,
                "spec.yaml",
                yaml_text.encode("utf-8"),
                "application/x-yaml",
            )
        logger.info(
            "spec built for session %s (%d provenance notes)", session_id, len(prov)
        )
        return fallback + spec_prompt(yaml_text)
    except Exception:
        logger.exception(
            "spec build failed for session %s - using file list only", session_id
        )
        return fallback


async def prepare_chat(
    request: ChatRequest,
    skill_registry: SkillRegistry,
    model_name: str,
    session_manager: SessionManager | None,
    storage: StorageService | None = None,
) -> (
    tuple[
        Agent[ChatDeps, str],
        ModelSettings | None,
        ChatDeps,
        str,
        list | None,
    ]
    | None
):
    """Extract user message, build context, create agent.

    Returns (agent, settings, deps, prompt, message_history) or None
    if no user message found.
    """
    user_message = ""
    for msg in reversed(request.messages):
        if msg.role == "user":
            user_message = msg.content
            break

    if not user_message:
        return None

    file_context = ""
    message_history = None
    if request.session_id and session_manager:
        session = await session_manager.get_session(request.session_id)
        if session and session.files:
            file_context = await _spec_context(
                request.session_id, session.files, user_message, storage
            )

        # Load stored pydantic-ai message history for multi-turn context
        message_history = await session_manager.get_message_history(
            request.session_id,
        )

    agent, settings = create_chat_agent(skill_registry, model_name, file_context)
    deps = ChatDeps()

    if request.workflow is not None:
        prompt = build_edit_prompt(
            user_message,
            request.workflow,
            request.selected_node_id,
        )
    else:
        prompt = user_message

    return agent, settings, deps, prompt, message_history


def _check_against_spec(
    session_id: str | None,
    snapshot,
    storage: StorageService | None,
) -> None:
    """Log whether the built workflow satisfies this session's spec.

    Findings are recorded, not acted on: feeding the repair prompt back to the model
    is a separate decision (how many attempts, and whether a failure blocks execution)
    that has not been made yet. Sessions with no spec are skipped silently.
    """
    if not session_id or storage is None or snapshot is None:
        return
    try:
        spec = yaml.safe_load(storage.download_file(session_id, "spec.yaml").decode())
    except Exception:
        return                      # no spec for this session — nothing to check
    try:
        findings = check(spec, snapshot.model_dump())
        for f in findings:
            logger.info("conformance %s %s: %s", f.level, f.code, f.message)
        if repair_prompt(findings):
            logger.warning(
                "workflow does not satisfy spec for session %s (%d error(s))",
                session_id,
                sum(1 for f in findings if f.level == "error"),
            )
    except Exception:
        logger.exception("conformance check failed for session %s", session_id)


async def _persist_after_run(
    run,
    request: ChatRequest,
    session_manager: SessionManager | None,
    user_prompt: str,
    assistant_text: str,
    parts: list | None = None,
) -> list[str]:
    """Persist message history and chat messages after an agent run.

    Returns a list of SSE strings (e.g. session_title event).
    """
    results: list[str] = []
    if not request.session_id or not session_manager:
        return results

    sid = request.session_id

    # Save pydantic-ai native message history for multi-turn context
    try:
        await session_manager.save_message_history(sid, run.all_messages_json())
    except Exception:
        logger.exception("Failed to save message history for session %s", sid)

    # Save UI-facing chat messages
    try:
        await session_manager.add_chat_message(
            sid,
            ChatMessage(
                role="user",
                content=user_prompt,
                selected_node_id=request.selected_node_id,
            ),
        )
        await session_manager.add_chat_message(
            sid,
            ChatMessage(
                role="assistant",
                content=assistant_text,
                parts=parts if parts else None,
            ),
        )
    except Exception:
        logger.exception("Failed to save chat messages for session %s", sid)

    # Fallback title from first user message (if no workflow title was set)
    try:
        session = await session_manager.get_session(sid)
        if session and not session.title:
            title = user_prompt[:60].strip()
            if len(user_prompt) > 60:
                title += "..."
            await session_manager.update_title(sid, title)
            results.append(SessionTitleEvent(title=title).sse_format())
    except Exception:
        logger.exception("Failed to set session title for session %s", sid)

    return results


async def _handle_tool_node(
    node: CallToolsNode[ChatDeps, Any],
    run: AgentRun[ChatDeps, Any],
    deps: ChatDeps,
    session_id: str | None,
    session_manager: SessionManager | None,
):
    """Handle a CallToolsNode, yielding SSE events."""
    async with node.stream(run.ctx) as stream:
        async for ev in stream:
            if isinstance(ev, FunctionToolCallEvent):
                args = ev.part.args
                if isinstance(args, str):
                    args = json.loads(args)
                deps.message_parts.append(
                    ToolCallPart(
                        tool_call=ChatToolCall(
                            id=ev.tool_call_id,
                            name=ev.part.tool_name,
                            status="running",
                            input=args or {},
                        )
                    )
                )
                yield ToolCallEvent(
                    id=ev.tool_call_id,
                    name=ev.part.tool_name,
                    input=args or {},
                ).sse_format()
            elif isinstance(ev, FunctionToolResultEvent):
                for snap in deps.pending_snapshots:
                    yield WorkflowEvent(workflow=snap).sse_format()
                deps.pending_snapshots.clear()
                is_error = not isinstance(ev.result, ToolReturnPart)
                output = str(ev.result.content)
                for part in reversed(deps.message_parts):
                    if (
                        isinstance(part, ToolCallPart)
                        and part.tool_call.id == ev.tool_call_id
                    ):
                        part.tool_call.status = "error" if is_error else "completed"
                        part.tool_call.output = output
                        part.tool_call.is_error = is_error
                        break
                yield ToolResultEvent(
                    id=ev.tool_call_id,
                    output=output,
                    is_error=is_error,
                    name=ev.result.tool_name,
                ).sse_format()
    for s in await _handle_tool_results(deps, session_id, session_manager):
        yield s


async def streaming_generator(
    request: ChatRequest,
    skill_registry: SkillRegistry,
    model_name: str,
    session_manager: SessionManager | None,
    storage: StorageService | None = None,
):
    """Event generator that streams LLM token deltas."""
    try:
        prepared = await prepare_chat(
            request, skill_registry, model_name, session_manager, storage
        )
        if prepared is None:
            yield ErrorEvent(message="No user message found").sse_format()
            return
        agent, settings, deps, prompt, message_history = prepared

        assistant_text = ""

        async with agent.iter(
            prompt,
            deps=deps,
            model_settings=settings,
            message_history=message_history,
        ) as run:
            async for node in run:
                if Agent.is_model_request_node(node):
                    async with node.stream(run.ctx) as stream:
                        async for ev in stream:
                            for sse in _handle_stream_event(ev):
                                yield sse
                                # Capture text for persistence
                                if isinstance(ev, PartStartEvent) and isinstance(
                                    ev.part, TextPart
                                ):
                                    assistant_text += ev.part.content
                                    deps.message_parts.append(
                                        MsgTextPart(content=ev.part.content)
                                    )
                                elif isinstance(ev, PartDeltaEvent) and isinstance(
                                    ev.delta, TextPartDelta
                                ):
                                    assistant_text += ev.delta.content_delta
                                    if deps.message_parts and isinstance(
                                        deps.message_parts[-1], MsgTextPart
                                    ):
                                        deps.message_parts[
                                            -1
                                        ].content += ev.delta.content_delta
                                    else:
                                        deps.message_parts.append(
                                            MsgTextPart(content=ev.delta.content_delta)
                                        )
                    response = stream.get()
                    logger.info("ModelResponse: %s", response)
                elif Agent.is_call_tools_node(node):
                    async for sse in _handle_tool_node(
                        node, run, deps, request.session_id, session_manager
                    ):
                        yield sse

        # Ensure workflow is persisted even if finish_workflow() wasn't called,
        # since snapshots are streamed to the frontend incrementally.
        if request.session_id and session_manager and deps.builder.nodes:
            snapshot = deps.builder.build_snapshot()
            await session_manager.update_workflow(request.session_id, snapshot)
            if snapshot.title:
                await session_manager.update_title(request.session_id, snapshot.title)

        _check_against_spec(request.session_id, deps.captured_workflow, storage)

        # Persist conversation and session title
        for sse in await _persist_after_run(
            run, request, session_manager, prompt, assistant_text, deps.message_parts
        ):
            yield sse

        yield DoneEvent().sse_format()

    except Exception as e:
        traceback.print_exc()
        yield ErrorEvent(message=str(e)).sse_format()


async def non_streaming_generator(
    request: ChatRequest,
    skill_registry: SkillRegistry,
    model_name: str,
    session_manager: SessionManager | None,
    storage: StorageService | None = None,
):
    """Event generator that waits for full LLM response."""
    try:
        prepared = await prepare_chat(
            request, skill_registry, model_name, session_manager, storage
        )
        if prepared is None:
            yield ErrorEvent(message="No user message found").sse_format()
            return
        agent, settings, deps, prompt, message_history = prepared

        assistant_text = ""

        async with agent.iter(
            prompt,
            deps=deps,
            model_settings=settings,
            message_history=message_history,
        ) as run:
            async for node in run:
                if Agent.is_model_request_node(node):
                    await node.run(run.ctx)
                    history = run.ctx.state.message_history
                    response = next(
                        (m for m in reversed(history) if isinstance(m, ModelResponse)),
                        None,
                    )
                    if response:
                        for part in response.parts:
                            if isinstance(part, TextPart):
                                yield TextEvent(content=part.content).sse_format()
                                assistant_text += part.content
                                deps.message_parts.append(
                                    MsgTextPart(content=part.content)
                                )
                            elif isinstance(part, ThinkingPart):
                                yield ReasoningEvent(
                                    content=part.content,
                                ).sse_format()
                    logger.info("ModelResponse: %s", response)
                elif Agent.is_call_tools_node(node):
                    async for sse in _handle_tool_node(
                        node, run, deps, request.session_id, session_manager
                    ):
                        yield sse

        # Ensure workflow is persisted even if finish_workflow() wasn't called,
        # since snapshots are streamed to the frontend incrementally.
        if request.session_id and session_manager and deps.builder.nodes:
            snapshot = deps.builder.build_snapshot()
            await session_manager.update_workflow(request.session_id, snapshot)
            if snapshot.title:
                await session_manager.update_title(request.session_id, snapshot.title)

        _check_against_spec(request.session_id, deps.captured_workflow, storage)

        # Persist conversation and session title
        for sse in await _persist_after_run(
            run, request, session_manager, prompt, assistant_text, deps.message_parts
        ):
            yield sse

        yield DoneEvent().sse_format()

    except Exception as e:
        traceback.print_exc()
        yield ErrorEvent(message=str(e)).sse_format()
