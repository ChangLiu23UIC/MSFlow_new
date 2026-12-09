"""Filenames -> evidence. The de-novo counterpart to the SDRF parser.

Takes a MANIFEST (names only) and never file bytes: raw files are gigabytes and live
in MSFlow's object storage. Everything here is a hint, recorded as such in provenance.
"""

from __future__ import annotations

import re
from collections import Counter

from msflow_spec.sdrf import _plex_from_file

# Short tokens (wt, ko, mut) need a SEPARATOR boundary, not \b: underscores are word
# characters, so r"\bwt\b" never matches "WT_rep1" — the same trap _plex_from_file
# documents in sdrf.py. Anything else would silently fall through to leading-token
# grouping and produce groups named "WT" and "KO" instead of control/treatment.
_L = r"(?<![A-Za-z0-9])"
_R = r"(?![A-Za-z0-9])"
_CTRL_KW = re.compile(
    rf"(?i)(control|ctrl|{_L}wt{_R}|dmso|vehicle|untreated|mock|naive|igg|igm)")
_TRT_KW = re.compile(
    rf"(?i)(treated|treat|{_L}ko{_R}|mutant|{_L}mut{_R}|drug|stim|case|disease|patient)")


def _stem(filename: str) -> str:
    return filename.rsplit(".", 1)[0] if "." in filename else filename


def _infer_groups(files: list[str]) -> tuple[dict[str, list[str]], str]:
    stems = [_stem(f) for f in files]
    ctrl = [s for s in stems if _CTRL_KW.search(s)]
    trt = [s for s in stems if _TRT_KW.search(s) and s not in ctrl]
    if ctrl and trt:
        return {"control": ctrl, "treatment": trt}, "keyword"

    by_token: dict[str, list[str]] = {}
    for s in stems:
        token = re.split(r"[_\-. ]", s)[0]
        by_token.setdefault(token, []).append(s)
    if len(by_token) >= 2:
        return by_token, "leading_token"
    return {}, "none"


def read_manifest(filenames: list[str]) -> dict:
    files = [f for f in filenames if f and f.strip()]
    notes: list[str] = []

    exts = Counter(f.rsplit(".", 1)[-1].lower() for f in files if "." in f)
    fmt = exts.most_common(1)[0][0] if exts else None
    raw_format = {"mzml": "mzML"}.get(fmt, fmt) if fmt else None

    plexes = {p for p in (_plex_from_file(f) for f in files) if p}
    plex_hint = len(plexes) or None
    if plex_hint:
        notes.append(f"manifest: {plex_hint} plex/batch token(s) in filenames: {sorted(plexes)}")

    groups, how = _infer_groups(files) if files else ({}, "none")
    if groups:
        notes.append(f"manifest: groups inferred by {how} ({len(groups)} groups)")
    elif files:
        notes.append("manifest: no grouping could be inferred from filenames")

    return {"files": files, "raw_format": raw_format, "plex_hint": plex_hint,
            "groups": groups, "notes": notes}
