"""Where skills come from, and the guarantee that they came from somewhere.

Two sources: a local directory (SKILLS_DIR — no network, no MinIO, deterministic for
tests) and a GitHub release synced into MinIO. Local wins when set.

Previously both paths were wrapped in `except: logger.warning(...)`, so a failed sync
left the app serving an EMPTY registry — every add_node call then failed as "unknown
skill" and the agent produced confident nonsense. Loading no skills is now fatal.
"""

from __future__ import annotations

import logging
from pathlib import Path
from typing import TYPE_CHECKING

from agent.registry.skills_sync import sync_skills

if TYPE_CHECKING:
    from collections.abc import Callable

    from agent.registry.skill_registry import SkillRegistry
    from storage.skill_storage import SkillStorageService

logger = logging.getLogger(__name__)


def load_skills(
    skill_registry: SkillRegistry,
    skill_storage: SkillStorageService | None,
    skills_dir: str | None,
    version: str | None,
    sync: Callable[..., str] = sync_skills,
) -> str:
    """Populate the registry. Returns a source label. Raises if nothing loaded."""
    source = ""
    cause: Exception | None = None
    try:
        if skills_dir:
            path = Path(skills_dir)
            skill_registry.load_from_directory(path)
            source = f"local:{path}"
            logger.info("Loaded skills from %s", source)
        elif skill_storage is not None:
            resolved = sync(skill_storage, version)
            skill_registry.load_from_minio(skill_storage, resolved)
            source = resolved
            logger.info("Loaded skills from GitHub release %s", source)
    except Exception as err:  # noqa: BLE001 - re-raised below with actionable guidance
        # A network or MinIO failure is reported as the same actionable error as an
        # empty directory: the operator's next move is identical either way. The
        # original exception stays chained so the cause is never lost.
        logger.exception("Skill loading failed")
        cause = err

    if not skill_registry.list_all():
        raise RuntimeError(
            "no skills loaded — set SKILLS_DIR to a directory of */SKILL.md, or make "
            "the GitHub release sync and MinIO reachable. Refusing to start with an "
            "empty registry."
        ) from cause
    return source
