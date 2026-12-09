"""Workflow executor using pydantic-ai as the orchestrating agent."""

from __future__ import annotations

import asyncio
import contextlib
import json
import logging
import shutil
import tempfile
from collections import deque
from pathlib import Path
from typing import TYPE_CHECKING

from pydantic_ai import (
    Agent,
    FunctionToolCallEvent,
    FunctionToolResultEvent,
    PartDeltaEvent,
    PartStartEvent,
    RetryPromptPart,
    TextPart,
    TextPartDelta,
    ThinkingPart,
    ThinkingPartDelta,
    UsageLimitExceeded,
    UsageLimits,
)

from executor.agent import ExecutorDeps, create_executor_agent
from executor.emitter import EventEmitter
from utils.events import ResultFile

if TYPE_CHECKING:
    from collections.abc import AsyncIterator

    from executor.settings import Settings
    from models.workflow import Workflow, WorkflowEdge, WorkflowNode
    from storage.minio_client import StorageService
    from storage.skill_storage import SkillStorageService
    from utils.events import BaseEvent

logger = logging.getLogger(__name__)


# ── Filesystem helpers (no MinIO dependency) ──────────────────────────


def read_skill_docs(skills_dir: Path | None, skill_name: str) -> str:
    """Read the SKILL.md for a given skill."""
    if skills_dir is None:
        return f"(Skills not downloaded for '{skill_name}')"
    skill_md = skills_dir / skill_name / "SKILL.md"
    if skill_md.exists():
        return skill_md.read_text()
    return f"(No documentation found for skill '{skill_name}')"


def get_script_path(skills_dir: Path | None, skill_name: str) -> Path | None:
    """Find the main script for a skill."""
    if skills_dir is None:
        return None
    scripts_dir = skills_dir / skill_name / "scripts"
    if not scripts_dir.exists():
        return None
    for ext in ("*.py", "*.sh"):
        scripts = list(scripts_dir.glob(ext))
        if scripts:
            return scripts[0]
    return None


def _topological_sort(
    nodes: list[WorkflowNode], edges: list[WorkflowEdge]
) -> list[str]:
    """Return node IDs in topological execution order."""
    adjacency: dict[str, list[str]] = {n.id: [] for n in nodes}
    in_degree: dict[str, int] = {n.id: 0 for n in nodes}

    for edge in edges:
        src, tgt = edge.source, edge.target
        if src in adjacency:
            adjacency[src].append(tgt)
            in_degree[tgt] = in_degree.get(tgt, 0) + 1

    queue = deque(nid for nid, deg in in_degree.items() if deg == 0)
    order: list[str] = []

    while queue:
        nid = queue.popleft()
        order.append(nid)
        for neighbor in adjacency.get(nid, []):
            in_degree[neighbor] -= 1
            if in_degree[neighbor] == 0:
                queue.append(neighbor)

    return order


class WorkflowRunner:
    def __init__(
        self,
        workflow: Workflow,
        session_id: str,
        skills_version: str,
        settings: Settings,
        storage: StorageService,
        skill_storage: SkillStorageService,
    ):
        self.workflow = workflow
        self.session_id = session_id
        self.skills_version = skills_version
        self.settings = settings
        self.storage = storage
        self.skill_storage = skill_storage

        self.work_dir = tempfile.mkdtemp(prefix="msflow-")
        self.skills_dir: Path | None = None
        self.emitter = EventEmitter()

    def _build_system_prompt(self, downloaded_files: list[str]) -> str:
        """Build the system prompt with workflow + skill context."""
        execution_order = _topological_sort(self.workflow.nodes, self.workflow.edges)

        node_map = {n.id: n for n in self.workflow.nodes}

        skill_docs_parts = []
        seen_skills = set()
        for nid in execution_order:
            node = node_map[nid]
            skill_name = node.skill_ref
            if skill_name and skill_name not in seen_skills:
                seen_skills.add(skill_name)
                doc = read_skill_docs(self.skills_dir, skill_name)
                script_path = get_script_path(self.skills_dir, skill_name)
                script_info = f"\nScript path: {script_path}" if script_path else ""
                skill_docs_parts.append(
                    f"### Skill: {skill_name}{script_info}\n\n{doc}"
                )

        skill_docs = "\n\n---\n\n".join(skill_docs_parts)

        files_info = (
            "\n".join(f"  - {f}" for f in downloaded_files)
            if downloaded_files
            else "  (none)"
        )

        skills_dir = self.skills_dir or "(skills not available)"

        return f"""\
You are a workflow executor agent. Your job is to execute a data processing \
workflow by running skill scripts in the correct order.

## Working Directory
All files are in: {self.work_dir}

## Downloaded Files (from user upload)
{files_info}

## Workflow Definition
{self.workflow.model_dump_json(indent=2)}

## Execution Order (topological)
{json.dumps(execution_order)}

## Skill Documentation & Scripts
{skill_docs}

## Instructions

1. Execute each node in the topological order above.
2. Before starting a node, YOU MUST call `update_node_status(node_id, "running")`.
3. Run the skill's Python script with the appropriate parameters using `run_command`.
   - For the first node (usually load-csv), point `--file_path` to the uploaded file \
in the working directory.
   - For subsequent nodes, pipe or redirect the output of the previous node as input.
   - Save each node's output to a file named
     `{{node_id}}_output.csv` (or appropriate extension).
4. After a node completes successfully, YOU MUST call
   `update_node_status(node_id, "completed")`.
5. If a node fails, YOU MUST call `update_node_status(node_id, "failed")`
   and try to diagnose the error.
6. Use `install_packages` if a required package is missing.
7. After all nodes complete, provide a brief summary of the execution results.

Important: Use the actual script paths under {skills_dir}/{{skill-name}}/scripts/. \
Pass parameters as command-line arguments matching the argparse definitions.
"""

    async def run(self) -> AsyncIterator[BaseEvent]:
        """Execute the workflow and yield SSE events."""
        self.emitter.log(node_id="system", text="Starting workflow execution...")
        for event in self.emitter.drain():
            yield event

        # Download skills from MinIO
        try:
            self.skills_dir = Path(tempfile.mkdtemp(prefix="msflow-skills-"))
            await asyncio.to_thread(
                self.skill_storage.download_version,
                self.skills_version,
                self.skills_dir,
            )
            self.emitter.log(
                node_id="system",
                text=f"Downloaded skills ({self.skills_version})",
            )
        except Exception as e:
            logger.error(f"Failed to download skills: {e}")
            self.emitter.log(
                node_id="system",
                text=f"Warning: could not download skills: {e}",
            )
        for event in self.emitter.drain():
            yield event

        # Download session files
        downloaded = await asyncio.to_thread(
            self.storage.download_session_files,
            self.session_id,
            self.work_dir,
        )
        self.emitter.log(
            node_id="system",
            text=(
                f"Downloaded {len(downloaded)} file(s): "
                f"{', '.join(downloaded) if downloaded else 'none'}"
            ),
        )
        for event in self.emitter.drain():
            yield event

        # Build agent
        system_prompt = self._build_system_prompt(downloaded)
        agent, model_settings = create_executor_agent(system_prompt, self.settings)

        deps = ExecutorDeps(work_dir=self.work_dir, emitter=self.emitter)

        try:
            async with agent.iter(
                "Execute the workflow now. Process each node in order.",
                deps=deps,
                model_settings=model_settings,
                usage_limits=UsageLimits(request_limit=100),
            ) as run:
                async for node in run:
                    if Agent.is_model_request_node(node):
                        async with node.stream(run.ctx) as stream:
                            accumulated_text = ""
                            async for ev in stream:
                                if isinstance(ev, PartStartEvent):
                                    if (
                                        isinstance(ev.part, TextPart | ThinkingPart)
                                        and ev.part.content
                                    ):
                                        accumulated_text += ev.part.content
                                elif (
                                    isinstance(ev, PartDeltaEvent)
                                    and isinstance(
                                        ev.delta,
                                        TextPartDelta | ThinkingPartDelta,
                                    )
                                    and ev.delta.content_delta
                                ):
                                    accumulated_text += ev.delta.content_delta
                            if accumulated_text.strip():
                                self.emitter.thought(accumulated_text.strip())
                            for event in self.emitter.drain():
                                yield event

                    elif Agent.is_call_tools_node(node):
                        async with node.stream(run.ctx) as tool_stream:
                            async for tool_ev in tool_stream:
                                if isinstance(tool_ev, FunctionToolCallEvent):
                                    is_status = (
                                        tool_ev.part.tool_name == "update_node_status"
                                    )
                                    if not is_status:
                                        args = tool_ev.part.args or {}
                                        if isinstance(args, str):
                                            with contextlib.suppress(
                                                json.JSONDecodeError
                                            ):
                                                args = json.loads(args)
                                        self.emitter.tool_call(
                                            call_id=tool_ev.tool_call_id,
                                            name=tool_ev.part.tool_name,
                                            call_input=args,
                                        )
                                    for event in self.emitter.drain():
                                        yield event

                                elif isinstance(tool_ev, FunctionToolResultEvent):
                                    is_status = (
                                        tool_ev.result.tool_name == "update_node_status"
                                    )
                                    if not is_status:
                                        is_error = isinstance(
                                            tool_ev.result, RetryPromptPart
                                        ) or (
                                            isinstance(tool_ev.result.content, str)
                                            and tool_ev.result.content.startswith(
                                                "ERROR:"
                                            )
                                        )
                                        output = (
                                            tool_ev.result.model_response_str()
                                            if hasattr(
                                                tool_ev.result,
                                                "model_response_str",
                                            )
                                            else str(tool_ev.result.content)
                                        )
                                        self.emitter.tool_result(
                                            call_id=tool_ev.tool_call_id,
                                            output=output,
                                            is_error=is_error,
                                        )
                                    for event in self.emitter.drain():
                                        yield event

        except UsageLimitExceeded:
            self.emitter.log(
                node_id="system",
                text="Reached maximum turn limit (50 requests).",
            )
            for event in self.emitter.drain():
                yield event

        except Exception as e:
            logger.error(f"Execution error: {e}")
            self.emitter.execution_error(f"Execution failed: {e}")
            for event in self.emitter.drain():
                yield event
            return

        finally:
            if self.skills_dir and self.skills_dir.exists():
                shutil.rmtree(self.skills_dir, ignore_errors=True)

        # Upload output files back to MinIO
        raw_results = await asyncio.to_thread(
            self.storage.upload_results, self.session_id, self.work_dir
        )
        if raw_results:
            self.emitter.results(
                [ResultFile(**r) for r in raw_results],
            )
        for event in self.emitter.drain():
            yield event

        self.emitter.done()
        for event in self.emitter.drain():
            yield event
