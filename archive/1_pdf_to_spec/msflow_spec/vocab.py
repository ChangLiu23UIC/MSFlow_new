"""Closed vocabularies — the single source of truth for the spec's enums.

Quantification carries the plex in the value itself (`iTRAQ-8plex`), so one
constrained enum answer configures a downstream reporter-ion node with no string
parsing. Acquisition is a SEPARATE axis: conflating the two is what routed DIA data
to a DDA-only profile.
"""

from __future__ import annotations

import re

# Plexed members are the target values. Bare families are legal but UNDERSPECIFIED —
# emitted only when the plex could not be determined, always alongside a review flag.
QUANT = [
    "LFQ", "SILAC",
    "iTRAQ-4plex", "iTRAQ-8plex",
    "TMT-6plex", "TMT-10plex", "TMT-11plex", "TMT-16plex", "TMT-18plex",
    "TMT", "iTRAQ",
]
UNDERSPECIFIED = {"TMT", "iTRAQ"}

ACQUISITION = ["DDA", "DIA", "PRM", "SRM"]

LEGAL_PLEX = {"TMT": {2, 6, 10, 11, 16, 18}, "iTRAQ": {4, 8}}
LABEL_FREE = {"LFQ", "SILAC"}


def is_underspecified(value: str | None) -> bool:
    return value in UNDERSPECIFIED


def normalize_quant(family: str | None, n_channels: int | None) -> tuple[str | None, str | None]:
    """(family, channel count) -> (vocabulary value, flag).

    An illegal channel count NEVER snaps to the nearest legal plex — a wrong plex
    misconfigures the reporter-ion search downstream, so we abstain to the family and
    flag it for review.
    """
    if not family:
        return None, None
    fam = {"lfq": "LFQ", "silac": "SILAC", "tmt": "TMT", "itraq": "iTRAQ"}.get(
        family.strip().lower()
    )
    if fam is None:
        return None, None
    if fam in LABEL_FREE:
        return fam, None
    if n_channels in LEGAL_PLEX[fam]:
        return f"{fam}-{n_channels}plex", None
    return fam, "review"


_PLEX_RE = re.compile(r"(?i)\b(TMT|iTRAQ)\s*-?\s*(\d{1,2})\s*-?\s*plex\b")
_TMTPRO_RE = re.compile(r"(?i)\bTMT\s*pro\b")
_LABEL_FREE_RE = re.compile(r"(?i)\blabel[\s-]?free\b|\bLFQ\b")
_SILAC_RE = re.compile(r"(?i)\bSILAC\b")


def quant_from_text(text: str) -> tuple[str | None, str | None]:
    """Deterministic regex tier: read the labelling strategy out of prose."""
    if not text:
        return None, None
    m = _PLEX_RE.search(text)
    if m:
        fam = "TMT" if m.group(1).lower() == "tmt" else "iTRAQ"
        return normalize_quant(fam, int(m.group(2)))
    if _TMTPRO_RE.search(text):
        return "TMT", "review"          # TMTpro is 16 or 18 — ambiguous, do not guess
    if _SILAC_RE.search(text):
        return "SILAC", None
    if _LABEL_FREE_RE.search(text):
        return "LFQ", None
    return None, None
