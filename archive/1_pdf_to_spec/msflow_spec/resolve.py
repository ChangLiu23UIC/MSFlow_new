"""Tier walker. First tier that answers wins; everything is recorded."""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass


@dataclass
class Resolution:
    path: str
    value: object
    tier: str | None
    flag: str | None


def resolve_slots(slots, providers: dict[str, Callable[[str], object]],
                  mode: str) -> list[Resolution]:
    """Walk each slot's tiers for `mode`, in order, until one returns non-None.

    A provider returns either a value, or a (value, flag) tuple to attach a flag such
    as "review". A tier with no registered provider is skipped, not an error — that is
    how a caller opts out of, say, network lookups.
    """
    out: list[Resolution] = []
    for slot in slots:
        resolved = Resolution(path=slot.path, value=None, tier=None, flag=None)
        for tier in slot.tiers.get(mode, ()):
            provider = providers.get(tier)
            if provider is None:
                continue
            answer = provider(slot.path)
            if answer is None:
                continue
            value, flag = answer if isinstance(answer, tuple) else (answer, None)
            if value is None:
                continue
            resolved = Resolution(path=slot.path, value=value, tier=tier, flag=flag)
            break
        out.append(resolved)
    return out


def provenance(resolutions: list[Resolution]) -> list[str]:
    """One human-readable line per slot, for the UI's provenance panel."""
    lines = []
    for r in resolutions:
        if r.tier is None:
            lines.append(f"{r.path}: unresolved -> null")
        elif r.flag:
            lines.append(f"{r.path}: {r.tier} -> {r.value} [{r.flag.upper()}]")
        else:
            lines.append(f"{r.path}: {r.tier} -> {r.value}")
    return lines
