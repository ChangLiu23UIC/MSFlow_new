"""Reaching a hosted OpenAI-compatible endpoint (OpenRouter) as well as a local one.

A local llama.cpp server takes no credentials; a hosted endpoint rejects a request
without them. The key comes from MSFLOW_LLM_API_KEY so it never travels through
build_spec's arguments, and a rejected call must say why instead of looking like a
paper with nothing in it.
"""

import logging

import requests

import llm

BASE = "https://openrouter.ai/api/v1"
MODEL = "vendor/some-model"


class _Reply:
    """A chat-completion response, shaped like the real payload."""

    def __init__(self, status=200, content="deg, pathway_enrichment",
                 finish_reason="stop", reasoning=None):
        self.status_code = status
        self.text = '{"error": {"message": "No auth credentials found"}}'
        self._content = content
        self._finish = finish_reason
        self._reasoning = reasoning

    def raise_for_status(self):
        if self.status_code >= 400:
            raise requests.HTTPError(f"{self.status_code} Client Error", response=self)

    def json(self):
        message = {"role": "assistant", "content": self._content}
        if self._reasoning is not None:
            message["reasoning"] = self._reasoning
        return {
            "id": "gen-1",
            "object": "chat.completion",
            "model": MODEL,
            "choices": [{"index": 0, "finish_reason": self._finish, "message": message}],
            "usage": {"prompt_tokens": 10, "completion_tokens": 4, "total_tokens": 14},
        }


def _capture_post(monkeypatch, reply):
    sent = {}

    def fake_post(url, **kwargs):
        sent["url"] = url
        sent["headers"] = kwargs.get("headers") or {}
        sent["body"] = kwargs.get("json") or {}
        return reply

    monkeypatch.setattr(requests, "post", fake_post)
    return sent


def test_a_configured_key_is_sent_as_a_bearer_token(monkeypatch):
    monkeypatch.setenv("MSFLOW_LLM_API_KEY", "sk-or-test-123")
    sent = _capture_post(monkeypatch, _Reply())

    out = llm.chat(BASE, MODEL, "system", "user")

    assert sent["headers"].get("Authorization") == "Bearer sk-or-test-123"
    assert out == "deg, pathway_enrichment"


def test_no_key_sends_no_authorization_header(monkeypatch):
    """A local llama.cpp server must keep working with nothing configured."""
    monkeypatch.delenv("MSFLOW_LLM_API_KEY", raising=False)
    sent = _capture_post(monkeypatch, _Reply())

    out = llm.chat("http://localhost:8080/v1", MODEL, "system", "user")

    assert "Authorization" not in sent["headers"]
    assert out == "deg, pathway_enrichment"


def test_the_answer_budget_leaves_room_for_a_reasoning_model_to_think(monkeypatch):
    """Probed free models spent 700-1200 tokens thinking before a 10-token answer.

    With max_tokens=80 (the analyses call) every one of them hit the limit mid-thought
    and returned no content at all. The cap sent must be the caller's answer cap PLUS
    an allowance for that reasoning.
    """
    monkeypatch.delenv("MSFLOW_LLM_API_KEY", raising=False)
    sent = _capture_post(monkeypatch, _Reply())

    llm.chat(BASE, MODEL, "system", "user", max_tokens=80)

    assert sent["body"]["max_tokens"] >= 80 + 1500


def test_an_answer_eaten_by_reasoning_is_logged_not_silent(monkeypatch, caplog):
    """finish_reason=length with no content: say so, instead of crashing on None."""
    monkeypatch.delenv("MSFLOW_LLM_API_KEY", raising=False)
    _capture_post(monkeypatch, _Reply(content=None, finish_reason="length",
                                      reasoning="Let me think about which analyses..."))

    with caplog.at_level(logging.WARNING, logger="llm"):
        out = llm.chat(BASE, MODEL, "system", "user", max_tokens=80)

    assert out is None
    assert any("length" in r.getMessage() for r in caplog.records), \
        "the finish reason is the clue that the budget was too small"


def test_an_answer_eaten_by_reasoning_is_retried_once_with_a_bigger_budget(monkeypatch):
    """On a 12k-character section the same model answered in 30 s one run and thought
    through its whole 8,000-token allowance the next. One retry with twice the room
    turns that coin flip into an answer; a second failure is still reported, not looped."""
    monkeypatch.delenv("MSFLOW_LLM_API_KEY", raising=False)
    replies = [_Reply(content=None, finish_reason="length", reasoning="hmm..."),
               _Reply(content="deg, venn")]
    budgets = []

    def fake_post(url, **kwargs):
        budgets.append(kwargs["json"]["max_tokens"])
        return replies.pop(0)

    monkeypatch.setattr(requests, "post", fake_post)

    out = llm.chat(BASE, MODEL, "system", "user", max_tokens=80)

    assert out == "deg, venn"
    assert len(budgets) == 2
    assert budgets[1] - 80 >= 2 * (budgets[0] - 80), "the thinking allowance doubles"


def test_two_eaten_answers_give_up(monkeypatch):
    monkeypatch.delenv("MSFLOW_LLM_API_KEY", raising=False)
    calls = []

    def fake_post(url, **kwargs):
        calls.append(1)
        return _Reply(content=None, finish_reason="length", reasoning="hmm...")

    monkeypatch.setattr(requests, "post", fake_post)
    assert llm.chat(BASE, MODEL, "system", "user", max_tokens=80) is None
    assert len(calls) == 2


def test_a_rejected_call_is_logged_with_its_status(monkeypatch, caplog):
    """A bad key must not be indistinguishable from an empty answer."""
    monkeypatch.setenv("MSFLOW_LLM_API_KEY", "sk-or-wrong")
    _capture_post(monkeypatch, _Reply(status=401))

    with caplog.at_level(logging.WARNING, logger="llm"):
        out = llm.chat(BASE, MODEL, "system", "user")

    assert out is None, "a failed call still degrades to a blank field"
    assert any("401" in r.getMessage() for r in caplog.records)
    assert not any("sk-or-wrong" in r.getMessage() for r in caplog.records)
