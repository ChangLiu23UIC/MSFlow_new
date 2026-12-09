"""Executor configuration via environment variables."""

from __future__ import annotations

from typing import TYPE_CHECKING

from pydantic_settings import BaseSettings, SettingsConfigDict

from utils.model_resolution import (
    resolve_model as _resolve_model,
)
from utils.model_resolution import (
    thinking_settings as _thinking_settings,
)

if TYPE_CHECKING:
    from pydantic_ai.models import Model
    from pydantic_ai.settings import ModelSettings


class Settings(BaseSettings):
    model_name: str = "anthropic:claude-sonnet-4-20250514"
    litellm_api_key: str | None = None
    litellm_api_base: str | None = None

    model_config = SettingsConfigDict(
        env_prefix="EXECUTOR_", env_file=".env", extra="ignore"
    )

    def resolve_model(self) -> str | Model:
        """Resolve the configured model name to a pydantic-ai model."""
        return _resolve_model(
            self.model_name, self.litellm_api_key, self.litellm_api_base
        )

    def thinking_settings(self) -> ModelSettings | None:
        """Return model settings that enable thinking/reasoning."""
        return _thinking_settings(self.model_name)


settings = Settings()
