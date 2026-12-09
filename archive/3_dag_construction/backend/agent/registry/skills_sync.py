from __future__ import annotations

import io
import json
import logging
import os
import pathlib
import tempfile
import zipfile
from typing import TYPE_CHECKING
from urllib.request import Request, urlopen

if TYPE_CHECKING:
    from storage.skill_storage import SkillStorageService

logger = logging.getLogger(__name__)

SKILLS_REPO = "chrisagrams/msflow-skills"


def _github_request(url: str) -> Request:
    """Build a request with auth header if GITHUB_TOKEN is set."""
    headers = {"Accept": "application/vnd.github.v3+json"}
    token = os.getenv("GITHUB_TOKEN")
    if token:
        headers["Authorization"] = f"Bearer {token}"
    return Request(url, headers=headers)


def sync_skills(skill_storage: SkillStorageService, version: str | None = None) -> str:
    """Sync skills from a GitHub release into MinIO.

    Returns the resolved version tag.  Skips the GitHub download if
    the version already exists in the MinIO skills bucket.
    """
    # Resolve latest version if not specified
    if not version:
        req = _github_request(
            f"https://api.github.com/repos/{SKILLS_REPO}/releases/latest"
        )
        with urlopen(req) as resp:
            version = json.loads(resp.read())["tag_name"]

    # Skip if already stored in MinIO
    if skill_storage.version_exists(version):
        logger.info("Skills %s already in MinIO, skipping download", version)
        return version

    logger.info("Downloading skills %s from GitHub...", version)
    req = _github_request(
        f"https://api.github.com/repos/{SKILLS_REPO}/zipball/{version}"
    )
    with urlopen(req) as resp:
        zip_bytes = io.BytesIO(resp.read())

    # Extract to a temp directory and upload to MinIO
    with tempfile.TemporaryDirectory() as tmp:
        tmp_path = pathlib.Path(tmp)
        with zipfile.ZipFile(zip_bytes) as zf:
            top_dir = zf.namelist()[0].split("/")[0]
            for member in zf.namelist():
                rel = member[len(top_dir) + 1 :]
                if not rel or rel.startswith(".git"):
                    continue
                target = tmp_path / rel
                if member.endswith("/"):
                    target.mkdir(parents=True, exist_ok=True)
                else:
                    target.parent.mkdir(parents=True, exist_ok=True)
                    target.write_bytes(zf.read(member))

        skills_dir = tmp_path / "msskills"
        if not skills_dir.is_dir():
            raise FileNotFoundError(
                f"Expected 'msskills/' directory in release {version}"
            )
        skill_storage.upload_skill_tree(version, skills_dir)

    logger.info("Skills %s synced to MinIO", version)
    return version
