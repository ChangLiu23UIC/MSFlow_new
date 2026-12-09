"""Async tool implementations for the executor agent."""

from __future__ import annotations

import asyncio
import os

import aiofiles
import aiofiles.os


async def _run_command(work_dir: str, command: str) -> str:
    """Execute a shell command in the working directory."""
    try:
        proc = await asyncio.create_subprocess_shell(
            command,
            stdout=asyncio.subprocess.PIPE,
            stderr=asyncio.subprocess.PIPE,
            cwd=work_dir,
        )
        try:
            stdout, stderr = await asyncio.wait_for(proc.communicate(), timeout=120)
        except asyncio.TimeoutError:
            proc.kill()
            await proc.wait()
            return "ERROR: Command timed out after 120 seconds"

        output = ""
        if stdout:
            output += stdout.decode()
        if stderr:
            output += f"\nSTDERR:\n{stderr.decode()}"
        if proc.returncode != 0:
            output += f"\nExit code: {proc.returncode}"

        if len(output) > 10000:
            output = output[:5000] + "\n...(truncated)...\n" + output[-2000:]

        return output or "(no output)"
    except asyncio.TimeoutError:
        return "ERROR: Command timed out after 120 seconds"
    except Exception as e:
        return f"ERROR: {e}"


async def _write_file(work_dir: str, path: str, content: str) -> str:
    """Write content to a file in the working directory."""
    fpath = os.path.join(work_dir, path)
    os.makedirs(os.path.dirname(fpath), exist_ok=True)
    async with aiofiles.open(fpath, "w") as f:
        await f.write(content)
    return f"File written: {path}"


async def _read_file(work_dir: str, path: str) -> str:
    """Read the contents of a file in the working directory."""
    fpath = os.path.join(work_dir, path)
    try:
        async with aiofiles.open(fpath) as f:
            content = await f.read()
        if len(content) > 10000:
            content = content[:5000] + "\n...(truncated)...\n" + content[-2000:]
        return content
    except FileNotFoundError:
        return f"ERROR: File not found: {path}"


async def _install_packages(packages: list[str]) -> str:
    """Install Python packages using uv."""
    cmd = f"uv pip install {' '.join(packages)}"
    try:
        proc = await asyncio.create_subprocess_shell(
            cmd,
            stdout=asyncio.subprocess.PIPE,
            stderr=asyncio.subprocess.PIPE,
        )
        try:
            stdout, stderr = await asyncio.wait_for(proc.communicate(), timeout=120)
        except asyncio.TimeoutError:
            proc.kill()
            await proc.wait()
            return "ERROR: Package install timed out after 120 seconds"
        return (stdout or b"").decode() + (stderr or b"").decode()
    except Exception as e:
        return f"ERROR: {e}"


async def _list_files(work_dir: str, directory: str) -> str:
    """List files in a directory."""
    full_path = os.path.join(work_dir, directory)
    try:
        files = await aiofiles.os.listdir(full_path)
        return "\n".join(files) if files else "(empty directory)"
    except Exception as e:
        return f"ERROR: {e}"
