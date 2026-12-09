from __future__ import annotations

import logging
import os
from typing import TYPE_CHECKING

from minio import Minio

if TYPE_CHECKING:
    from pathlib import Path

logger = logging.getLogger(__name__)


class SkillStorageService:
    """MinIO storage for versioned skill packages."""

    def __init__(
        self,
        endpoint: str | None = None,
        access_key: str | None = None,
        secret_key: str | None = None,
        bucket: str | None = None,
        secure: bool = False,
    ):
        self.endpoint = (
            endpoint
            if endpoint is not None
            else os.getenv("MINIO_ENDPOINT", "localhost:9000")
        )
        self.access_key = (
            access_key
            if access_key is not None
            else os.getenv("MINIO_ACCESS_KEY", "msflow")
        )
        self.secret_key = (
            secret_key
            if secret_key is not None
            else os.getenv("MINIO_SECRET_KEY", "msflow123")
        )
        self.bucket = (
            bucket
            if bucket is not None
            else os.getenv("MINIO_SKILLS_BUCKET", "msflow-skills")
        )
        self.client = Minio(
            self.endpoint,
            access_key=self.access_key,
            secret_key=self.secret_key,
            secure=secure,
        )

    def ensure_bucket(self) -> None:
        if not self.client.bucket_exists(self.bucket):
            self.client.make_bucket(self.bucket)

    def version_exists(self, version: str) -> bool:
        """Check whether any objects exist under the given version prefix."""
        prefix = f"{version}/"
        for _ in self.client.list_objects(self.bucket, prefix=prefix):
            return True
        return False

    def upload_skill_tree(self, version: str, local_dir: Path) -> None:
        """Recursively upload a local directory to ``{version}/...``."""
        for path in local_dir.rglob("*"):
            if not path.is_file():
                continue
            rel = path.relative_to(local_dir)
            object_name = f"{version}/{rel}"
            self.client.fput_object(self.bucket, object_name, str(path))
        logger.info("Uploaded skills %s to MinIO bucket %s", version, self.bucket)

    def download_version(self, version: str, dest_dir: Path) -> None:
        """Download all objects under ``{version}/`` to a local directory."""
        prefix = f"{version}/"
        for obj in self.client.list_objects(self.bucket, prefix=prefix, recursive=True):
            if obj.object_name is None:
                continue
            rel_path = obj.object_name.removeprefix(prefix)
            if not rel_path:
                continue
            local_path = dest_dir / rel_path
            local_path.parent.mkdir(parents=True, exist_ok=True)
            self.client.fget_object(self.bucket, obj.object_name, str(local_path))
        logger.info("Downloaded skills %s to %s", version, dest_dir)

    def list_versions(self) -> list[str]:
        """Return all version prefixes in the bucket."""
        versions = []
        for obj in self.client.list_objects(self.bucket, recursive=False):
            if obj.is_dir and obj.object_name:
                versions.append(obj.object_name.rstrip("/"))
        return sorted(versions)
