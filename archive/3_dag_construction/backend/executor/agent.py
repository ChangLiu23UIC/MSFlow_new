"""Executor agent factory and dependencies."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import TYPE_CHECKING, Literal

from pydantic_ai import Agent, RunContext

from executor.emitter import EventEmitter
from executor.tools import (
    _install_packages,
    _list_files,
    _read_file,
    _run_command,
    _write_file,
)

if TYPE_CHECKING:
    from pydantic_ai.settings import ModelSettings

    from executor.settings import Settings


@dataclass
class ExecutorDeps:
    """Dependencies passed to tool functions via RunContext."""

    work_dir: str
    emitter: EventEmitter = field(default_factory=EventEmitter)


def create_executor_agent(
    system_prompt: str,
    settings: Settings,
) -> tuple[Agent[ExecutorDeps, str], ModelSettings | None]:
    """Create the executor agent with all workflow tools."""
    agent: Agent[ExecutorDeps, str] = Agent(
        model=settings.resolve_model(),
        instructions=system_prompt,
        output_type=str,
        deps_type=ExecutorDeps,
        retries=3,
    )

    @agent.tool
    async def run_command(ctx: RunContext[ExecutorDeps], command: str) -> str:
        """Execute a shell command in the working directory.

        Use this to run skill scripts. Returns stdout and stderr.
        """
        return await _run_command(ctx.deps.work_dir, command)

    @agent.tool
    async def write_file(ctx: RunContext[ExecutorDeps], path: str, content: str) -> str:
        """Write content to a file in the working directory."""
        return await _write_file(ctx.deps.work_dir, path, content)

    @agent.tool
    async def read_file(ctx: RunContext[ExecutorDeps], path: str) -> str:
        """Read the contents of a file in the working directory."""
        return await _read_file(ctx.deps.work_dir, path)

    @agent.tool
    async def install_packages(
        ctx: RunContext[ExecutorDeps], packages: list[str]
    ) -> str:
        """Install Python packages using uv."""
        return await _install_packages(packages)

    @agent.tool
    async def list_files(ctx: RunContext[ExecutorDeps], directory: str = ".") -> str:
        """List files in a directory."""
        return await _list_files(ctx.deps.work_dir, directory)

    @agent.tool
    async def update_node_status(
        ctx: RunContext[ExecutorDeps],
        node_id: str,
        status: Literal["running", "completed", "failed"],
    ) -> str:
        """Report progress on a workflow node.

        Call this before and after executing each node.
        """
        ctx.deps.emitter.node_status(node_id, status)
        return f"Node '{node_id}' status updated to '{status}'"

    return agent, settings.thinking_settings()
