"""Shared model resolution and thinking settings for pydantic-ai agents."""

from __future__ import annotations

from typing import TYPE_CHECKING

from pydantic_ai.models.anthropic import AnthropicModelSettings
from pydantic_ai.models.openai import OpenAIChatModel, OpenAIResponsesModelSettings
from pydantic_ai.providers.litellm import LiteLLMProvider

if TYPE_CHECKING:
    from pydantic_ai.models import Model
    from pydantic_ai.settings import ModelSettings


def resolve_model(
    model_name: str,
    litellm_api_key: str | None = None,
    litellm_api_base: str | None = None,
) -> str | Model:
    """Resolve a model name string to a pydantic-ai model."""
    if model_name.startswith("litellm:"):
        return OpenAIChatModel(
            model_name.removeprefix("litellm:"),
            provider=LiteLLMProvider(
                api_key=litellm_api_key,
                api_base=litellm_api_base,
            ),
        )
    if model_name.startswith("openai:"):
        return model_name.replace("openai:", "openai-responses:", 1)
    return model_name


def thinking_settings(model_name: str) -> ModelSettings | None:
    """Return model settings that enable thinking/reasoning."""
    if model_name.startswith("anthropic:"):
        return AnthropicModelSettings(
            anthropic_thinking={"type": "enabled", "budget_tokens": 8000},
        )
    if model_name.startswith(("openai:", "openai-responses:")):
        return OpenAIResponsesModelSettings(
            openai_reasoning_summary="detailed",
        )
    return None
