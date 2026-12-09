from __future__ import annotations

import io
import logging
import os

from minio import Minio

logger = logging.getLogger(__name__)


class StorageService:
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
            else os.getenv("MINIO_BUCKET", "msflow-sessions")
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

    def upload_file(
        self,
        session_id: str,
        filename: str,
        data: bytes,
        content_type: str = "application/octet-stream",
    ) -> str:
        object_name = f"{session_id}/{filename}"
        self.client.put_object(
            self.bucket,
            object_name,
            io.BytesIO(data),
            length=len(data),
            content_type=content_type,
        )
        return object_name

    def download_file(self, session_id: str, filename: str) -> bytes:
        object_name = f"{session_id}/{filename}"
        response = self.client.get_object(self.bucket, object_name)
        try:
            return response.read()
        finally:
            response.close()
            response.release_conn()

    def list_files(self, session_id: str) -> list[str]:
        prefix = f"{session_id}/"
        objects = self.client.list_objects(self.bucket, prefix=prefix)
        return [
            obj.object_name.removeprefix(prefix)
            for obj in objects
            if obj.object_name is not None
        ]

    def download_to_path(self, session_id: str, filename: str, local_path: str) -> None:
        object_name = f"{session_id}/{filename}"
        self.client.fget_object(self.bucket, object_name, local_path)

    def download_session_files(self, session_id: str, work_dir: str) -> list[str]:
        """Download all files from a session's MinIO folder to work_dir."""
        prefix = f"{session_id}/"
        downloaded: list[str] = []
        try:
            for obj in self.client.list_objects(self.bucket, prefix=prefix):
                if obj.object_name is None:
                    continue
                filename = obj.object_name.removeprefix(prefix)
                if not filename or filename.startswith("results/"):
                    continue
                local_path = os.path.join(work_dir, filename)
                self.client.fget_object(self.bucket, obj.object_name, local_path)
                downloaded.append(filename)
        except Exception as e:
            logger.error(f"Failed to download session files: {e}")
        return downloaded

    def upload_results(self, session_id: str, work_dir: str) -> list[dict]:
        """Upload output files from work_dir back to MinIO."""
        results: list[dict] = []
        output_prefix = f"{session_id}/results/"
        try:
            for entry in os.scandir(work_dir):
                if not entry.is_file():
                    continue
                name = entry.name
                if "_output" in name or name.endswith((".png", ".svg", ".txt", ".md")):
                    size = entry.stat().st_size
                    object_name = f"{output_prefix}{name}"
                    self.client.fput_object(self.bucket, object_name, entry.path)
                    node_id = (
                        name.split("_output")[0] if "_output" in name else "output"
                    )
                    results.append({"filename": name, "size": size, "node_id": node_id})
        except Exception as e:
            logger.error(f"Failed to upload results: {e}")
        return results
