"""Deterministic SDRF (Sample-Data Relationship Format) parser — NO LLM.

When an SDRF is provided it is the AUTHORITATIVE source of experimental design:
organism, groups, comparisons, data files, instrument, enzyme, modifications.
Reading it directly makes the spec correct regardless of model size.
"""

from __future__ import annotations

import csv
import io
import re
from collections import Counter, defaultdict

from msflow_spec.vocab import normalize_quant


def _clean_ontology(value: str) -> str:
    """'AC=MS:1001251;NT=Trypsin' -> 'Trypsin'."""
    if not value:
        return value
    for part in value.split(";"):
        part = part.strip()
        if part.upper().startswith("NT="):
            return part[3:].strip()
    return value.strip()


def _read_table(text: str):
    rows = list(csv.reader(io.StringIO(text), delimiter="\t"))
    rows = [r for r in rows if any(c.strip() for c in r)]
    if not rows:
        return [], []
    header = rows[0]
    if header and (not header[0].strip() or header[0].strip().isdigit()):
        header = header[1:]
        rows = [r[1:] for r in rows]
    # Disambiguate duplicate column names (SDRF repeats modification parameters).
    seen: dict[str, int] = {}
    uniq: list[str] = []
    for h in (h.strip() for h in header):
        if h in seen:
            seen[h] += 1
            uniq.append(f"{h}#{seen[h]}")
        else:
            seen[h] = 0
            uniq.append(h)
    body = [dict(zip(uniq, (c.strip() for c in r))) for r in rows[1:]]
    return uniq, body


def _col(header, *needles):
    for h in header:
        if all(n in h.lower() for n in needles):
            return h
    return None


def _vals(body, col):
    if not col:
        return []
    return sorted({r.get(col, "").strip() for r in body if r.get(col, "").strip()})


def parse_sdrf_text(text: str) -> dict:
    """Parse SDRF text → design dict. {'is_sdrf': False} if not an SDRF."""
    header, body = _read_table(text)
    out: dict = {
        "is_sdrf": any("characteristics[" in h.lower() for h in header),
        "n_samples": len(body),
    }
    if not body:
        return out

    org = _vals(body, _col(header, "characteristics[organism]") or _col(header, "organism"))
    out["organism"] = org[0] if len(org) == 1 else (org or None)

    inst = [_clean_ontology(x) for x in
            _vals(body, _col(header, "comment[instrument]") or _col(header, "instrument"))]
    out["instrument"] = inst[0] if len(inst) == 1 else (inst or None)

    label_col = _col(header, "comment[label]") or _col(header, "label")
    labels = " ".join(_vals(body, label_col)).lower()
    family = (
        "TMT" if "tmt" in labels else
        "iTRAQ" if "itraq" in labels else
        "SILAC" if "silac" in labels else
        "LFQ" if ("label free" in labels or "label-free" in labels or "lfq" in labels) else None
    )

    # Channels are counted PER PLEX: two 10-plex batches are a 10-plex experiment, not
    # a 20-plex one. _plex_from_file recovers the batch token from the data-file name.
    n_channels = None
    if family in ("TMT", "iTRAQ"):
        fcol_early = _col(header, "comment[data file]") or _col(header, "data file")
        per_plex: dict[str | None, set[str]] = {}
        for r in body:
            lab = r.get(label_col, "").strip() if label_col else ""
            if not lab:
                continue
            plex = _plex_from_file(r.get(fcol_early, "").strip()) if fcol_early else None
            per_plex.setdefault(plex, set()).add(lab)
        n_channels = max((len(v) for v in per_plex.values()), default=0) or None

    out["n_label_channels"] = n_channels
    out["quant_strategy"], out["quant_flag"] = normalize_quant(family, n_channels)

    fcol = _col(header, "comment[data file]") or _col(header, "data file")
    files = [r.get(fcol, "").strip() for r in body if r.get(fcol, "").strip()] if fcol else []
    out["data_files"] = sorted(set(files))
    exts = Counter(f.rsplit(".", 1)[-1].lower() for f in files if "." in f)
    fmt = exts.most_common(1)[0][0] if exts else None
    out["raw_format"] = {"mzml": "mzML"}.get(fmt, fmt) if fmt else None

    enz = _vals(body, _col(header, "cleavage agent"))
    out["enzyme"] = _clean_ontology(enz[0]) if enz else None

    fixed, variable = [], []
    for c in [h for h in header if "modification parameters" in h.lower()]:
        for v in _vals(body, c):
            name = next((p.strip()[3:] for p in v.split(";") if p.strip().upper().startswith("NT=")), None)
            if not name:
                continue
            (fixed if "mt=fixed" in v.lower() else variable).append(name)
    out["fixed_mods"] = sorted(set(fixed)) or None
    out["variable_mods"] = sorted(set(variable)) or None

    def _ndist(col):
        if not col:
            return None
        return len({r.get(col, "").strip() for r in body if r.get(col, "").strip()}) or None

    out["n_biological"] = _ndist(_col(header, "biological replicate")
                                 or _col(header, "characteristics[replicate]"))
    out["n_technical"] = _ndist(_col(header, "technical replicate"))

    factor_cols = [h for h in header if h.lower().startswith("factor value[")]
    gcol = factor_cols[0] if factor_cols else _pick_group_col(header, body)
    out["group_column"] = gcol
    out["groups"] = _groups(body, gcol) if gcol else {}
    quant = out["quant_strategy"] or ""
    isobaric = quant.startswith(("TMT", "iTRAQ"))
    out["quant_layout"] = "isobaric" if isobaric else "label_free"
    out["group_samples"] = (
        _group_samples(body, gcol, fcol, label_col, isobaric) if (gcol and fcol) else {})
    return out


def _pick_group_col(header, body):
    for needle in ("characteristics[phenotype]", "characteristics[genotype]",
                   "characteristics[disease]", "characteristics[compound]",
                   "characteristics[treatment]"):
        c = _col(header, needle)
        if c:
            n = len({r.get(c, "").strip() for r in body if r.get(c, "").strip()})
            if 2 <= n <= max(2, len(body) // 2 + 1):
                return c
    return None


# Values that are not real biological groups (e.g. TMT reference/pooled channels).
_NOISE = {"not applicable", "not available", "not_applicable", "na", "n/a", "none specified"}


def _norm(value: str) -> str:
    return re.sub(r"[^0-9A-Za-z]+", "_", value).strip("_") or "group"


def _plex_from_file(fname: str) -> str | None:
    """Extract a plex/batch token from a data-file name, e.g. '…_TMT1_…' -> 'TMT1'.
    No \\b — underscores are word chars, so 'LCMS_Andi_1_-_TMT1_-_Frac1' needs a plain match."""
    m = re.search(r"(?i)(TMT|iTRAQ|plex|set|batch)[\s_\-]?0*(\d+)", fname or "")
    return f"{m.group(1).upper()}{m.group(2)}" if m else None


def _groups(body, col):
    buckets = defaultdict(int)
    for r in body:
        v = r.get(col, "").strip()
        if v and v.lower() not in _NOISE:
            buckets[v] += 1
    return {_norm(v): {"match": {col: v}} for v in sorted(buckets)}


def _group_samples(body, gcol, fcol, label_col, isobaric):
    """LFQ: group -> data-file stems (file == sample).
    TMT/iTRAQ: group -> reporter channels 'PLEX:label' (each file holds ALL groups
    multiplexed, so the sample is a channel within a plex, not the file)."""
    out: dict[str, list[str]] = {}
    for r in body:
        gv = r.get(gcol, "").strip()
        if not gv or gv.lower() in _NOISE:
            continue
        name = _norm(gv)
        if isobaric and label_col:
            label = r.get(label_col, "").strip()
            plex = _plex_from_file(r.get(fcol, "").strip())
            sid = f"{plex}:{label}" if plex else (label or None)
        else:
            fv = r.get(fcol, "").strip()
            sid = re.sub(r"\.[^.]+$", "", fv) if fv else None
        if sid:
            out.setdefault(name, [])
            if sid not in out[name]:
                out[name].append(sid)
    return out


def comparisons_from_groups(groups: dict) -> list:
    """All pairwise contrasts (so the headline e.g. full_KO vs Mosaic_KO is included),
    with the control-like group as the reference (second)."""
    import itertools
    names = [n for n in groups if n.lower() not in _NOISE]
    if len(names) < 2:
        return []

    def is_ctrl(n):
        return bool(re.search(r"(?i)control|ctrl|\bwt\b|dmso|igg|igm|vehicle|naive|untreated", n))

    comps = []
    for a, b in itertools.combinations(names, 2):
        test, ref = (b, a) if (is_ctrl(a) and not is_ctrl(b)) else (a, b)
        comps.append({"id": f"{test}_vs_{ref}", "contrast": [test, ref],
                      "goal": "differential_abundance", "paired": "auto"})
    return comps
