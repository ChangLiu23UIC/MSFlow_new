"""Wiring tests for prepare_chat.

These assert on OUR contract — what `create_chat_agent` is handed and what reaches
storage — rather than on pydantic-ai internals. `agent._instructions` is a private
list whose shape is free to change between releases; `extra_context` is ours.
"""

from dataclasses import dataclass, field

import pytest

from agent.models.messages import ChatMessage, ChatRequest
from agent.registry.skill_registry import SkillRegistry
from agent.workflow_agent import create_chat_agent, prepare_chat

INTENT = "Compare KO against WT and find enriched pathways"
FILES = ["WT_rep1.raw", "WT_rep2.raw", "KO_rep1.raw", "KO_rep2.raw"]


@dataclass
class FakeSession:
    files: list[str]


@dataclass
class FakeSessionManager:
    session: FakeSession

    async def get_session(self, session_id):
        return self.session

    async def get_message_history(self, session_id):
        return None


@dataclass
class FakeStorage:
    uploaded: dict = field(default_factory=dict)

    def upload_file(self, session_id, filename, data, content_type):
        self.uploaded[(session_id, filename)] = data

    def download_file(self, session_id, filename):
        raise FileNotFoundError(filename)


def _request():
    return ChatRequest(messages=[ChatMessage(role="user", content=INTENT)],
                       session_id="sess-1")


@pytest.fixture
def spy(monkeypatch):
    """Capture the extra_context handed to create_chat_agent."""
    seen = {}

    def fake_create(skill_registry, model_name="openai:gpt-4o", extra_context=""):
        seen["extra_context"] = extra_context
        return object(), {"temperature": 0.1}

    monkeypatch.setattr("agent.workflow_agent.create_chat_agent", fake_create)
    return seen


@pytest.mark.asyncio
async def test_the_spec_is_injected_into_the_agent_context(spy):
    await prepare_chat(_request(), SkillRegistry(), "openai:gpt-4o",
                       FakeSessionManager(FakeSession(FILES)), FakeStorage())
    assert "## Experiment Spec" in spy["extra_context"]
    assert "mode: de_novo" in spy["extra_context"]


@pytest.mark.asyncio
async def test_the_uploaded_file_list_is_still_provided(spy):
    await prepare_chat(_request(), SkillRegistry(), "openai:gpt-4o",
                       FakeSessionManager(FakeSession(FILES)), FakeStorage())
    assert "WT_rep1.raw" in spy["extra_context"]


@pytest.mark.asyncio
async def test_the_spec_is_persisted_to_the_session(spy):
    storage = FakeStorage()
    await prepare_chat(_request(), SkillRegistry(), "openai:gpt-4o",
                       FakeSessionManager(FakeSession(FILES)), storage)
    assert ("sess-1", "spec.yaml") in storage.uploaded


@pytest.mark.asyncio
async def test_a_session_with_no_files_still_prepares_without_a_spec(spy):
    await prepare_chat(_request(), SkillRegistry(), "openai:gpt-4o",
                       FakeSessionManager(FakeSession([])), FakeStorage())
    assert "## Experiment Spec" not in spy["extra_context"]


@pytest.mark.asyncio
async def test_spec_failure_falls_back_to_the_file_list(spy):
    """A spec is an improvement, not a precondition for answering."""

    class Broken(FakeStorage):
        def upload_file(self, *a, **kw):
            raise OSError("minio down")

    prepared = await prepare_chat(_request(), SkillRegistry(), "openai:gpt-4o",
                                  FakeSessionManager(FakeSession(FILES)), Broken())
    assert prepared is not None
    assert "WT_rep1.raw" in spy["extra_context"]


@pytest.mark.asyncio
async def test_prepare_chat_works_without_storage(spy):
    """Storage is optional; the spec is still built, just not persisted."""
    prepared = await prepare_chat(_request(), SkillRegistry(), "openai:gpt-4o",
                                  FakeSessionManager(FakeSession(FILES)), None)
    assert prepared is not None
    assert "## Experiment Spec" in spy["extra_context"]


def test_temperature_is_pinned_low_rather_than_provider_default(monkeypatch):
    """The DAG is built through validated tool calls — it needs choices, not prose."""
    monkeypatch.setenv("OPENAI_API_KEY", "dummy-for-construction")
    _agent, settings = create_chat_agent(SkillRegistry(), "openai:gpt-4o")
    assert settings is not None
    assert settings["temperature"] <= 0.2
