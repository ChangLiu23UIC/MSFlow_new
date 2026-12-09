"""Step 3: PXD -> search settings, from the Paper_model service.

`fetch` talks HTTP; `summarize` is pure and turns a Paper_model record into the rows the
page shows. Every value keeps the source Paper_model gave it: `protocol` (the fine-tuned
model read it in the PRIDE protocol text), `api` (PRIDE's structured fields), `sdrf`,
or `default` / `fixed` (not found anywhere; a backfilled value, not an extraction).
"""

from __future__ import annotations

import requests

from . import config

SOURCE_NAMES = {"protocol": "PRIDE protocol", "api": "PRIDE", "sdrf": "SDRF",
                "default": "default", "fixed": "fixed"}


class PaperModelError(RuntimeError):
    """Something a person can act on: service down, or the PXD could not be extracted."""


def fetch(accession: str, timeout: float = 600) -> dict:
    """The Paper_model record for one PXD. Slow the first time (the model reads the
    protocol on the GPU), instant afterwards (the service caches per accession)."""
    url = f"{config.paper_model_url()}/extract/{accession}"
    try:
        response = requests.get(url, timeout=timeout)
    except requests.ConnectionError as e:
        raise PaperModelError(
            f"The Paper_model service is not answering at {config.paper_model_url()}. "
            "Start it, then try again."
        ) from e
    except requests.Timeout as e:
        raise PaperModelError(f"Paper_model took longer than {timeout:.0f} s for {accession}.") from e
    try:
        record = response.json()
    except ValueError as e:
        raise PaperModelError(f"Paper_model returned something that is not JSON (HTTP {response.status_code}).") from e
    if response.status_code != 200 or "error" in record:
        raise PaperModelError(f"Paper_model could not extract {accession}: {record.get('error', response.status_code)}")
    return record


def _num(x) -> str:
    return f"{x:g}" if isinstance(x, (int, float)) and not isinstance(x, bool) else str(x)


def _mods(mods) -> str:
    return ", ".join(f"{m['name']} ({m.get('site') or m.get('position')})" for m in mods or []) or "none"


def _fdr(v) -> str:
    levels = {k: v[k] for k in ("psm", "peptide", "protein") if v.get(k) is not None}
    if len(set(levels.values())) == 1:
        return f"{_num(next(iter(levels.values())) * 100)}%"
    return ", ".join(f"{k} {_num(x * 100)}%" for k, x in levels.items())


def _label(v) -> str:
    return f"{v['type']}, {v['plex']}-plex" if v.get("plex") else str(v["type"])


# label, Paper_model field, the subfields the row is made of, how to print them
_ROWS = [
    ("Enzyme", "enzyme", ("name",), lambda v: str(v["name"])),
    ("Missed cleavages", "enzyme", ("missed_cleavages",), lambda v: _num(v["missed_cleavages"])),
    ("Precursor tolerance", "precursor_tolerance", ("value", "unit"), lambda v: f"{_num(v['value'])} {v['unit']}"),
    ("Fragment tolerance", "fragment_tolerance", ("value", "unit"), lambda v: f"{_num(v['value'])} {v['unit']}"),
    ("Fixed modifications", "modifications", ("fixed",), lambda v: _mods(v["fixed"])),
    ("Variable modifications", "modifications", ("variable",), lambda v: _mods(v["variable"])),
    ("Max variable mods", "modifications", ("max_variable_mods",), lambda v: _num(v["max_variable_mods"])),
    ("Acquisition", "acquisition_method", ("value",), lambda v: str(v["value"])),
    ("Label", "label", ("type",), _label),
    ("Shortest peptide", "peptide_length", ("min",), lambda v: _num(v["min"])),
    ("Longest peptide", "peptide_length", ("max",), lambda v: _num(v["max"])),
    ("m/z range", "mz_range", ("min", "max"), lambda v: f"{_num(v['min'])} to {_num(v['max'])}"),
    ("FDR", "fdr", ("psm", "peptide", "protein"), _fdr),
]


def _present(value, keys) -> bool:
    return isinstance(value, dict) and all(value.get(k) is not None for k in keys)


def _row(label, param, keys, show) -> dict | None:
    value = param.get("effective_value")
    if not _present(value, keys):
        return None
    shown = show(value)
    source = param.get("source") or {}
    sources = list(dict.fromkeys(SOURCE_NAMES.get(source.get(k), source.get(k)) for k in keys if source.get(k)))
    notes = []
    for other in param.get("disagree_with") or []:
        alt = param.get(f"{other}_value")
        if not _present(alt, keys):
            continue
        try:
            alt_shown = show(alt)
        except (KeyError, TypeError):
            continue
        if alt_shown != shown:
            notes.append(f"{SOURCE_NAMES.get(other, other)} says {alt_shown}")
    return {"label": label, "value": shown, "sources": sources, "note": "; ".join(notes)}


def summarize(record: dict) -> dict:
    """A Paper_model record as what the page shows: species (+ where it came from and who
    disagrees) and one row per search setting. A row whose field is missing or oddly
    shaped is left out rather than failing the whole summary."""
    params = record.get("parameters") or {}
    rows = []
    for label, field, keys, show in _ROWS:
        try:
            row = _row(label, params.get(field) or {}, keys, show)
        except (KeyError, TypeError, AttributeError):
            row = None
        if row:
            rows.append(row)

    sp = params.get("species") or {}
    names = (sp.get("effective_value") or {}).get("names") or []
    notes = []
    for other in sp.get("disagree_with") or []:
        alt = (sp.get(f"{other}_value") or {}).get("names") or []
        if alt and alt != names:
            notes.append(f"{SOURCE_NAMES.get(other, other)} says {', '.join(alt)}. "
                         f"Using {', '.join(names)}.")
    src = (sp.get("source") or {}).get("names")
    return {
        "species": names,
        "species_source": SOURCE_NAMES.get(src, src),
        "species_notes": notes,
        "rows": rows,
        "from_cache": bool(record.get("from_cache")),
    }
