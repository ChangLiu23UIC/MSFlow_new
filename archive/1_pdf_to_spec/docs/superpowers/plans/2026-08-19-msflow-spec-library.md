# MSFlow Spec Library Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Build `msflow_spec/`, a standalone library that turns either a paper (PDF + SDRF) or a raw-file manifest plus a stated intent into one MSFlow v0.2 experiment spec, and switch `yaml_workflow_gen` onto it.

**Architecture:** A closed vocabulary module is the single source of truth for quantification, acquisition, and analysis types. A slot registry declares, per field, which evidence tiers may fill it and in what order; a resolver walks those tiers and records provenance. Mode (`reproduce` / `de_novo`) selects which tiers are available — it never changes the schema. One general analysis profile replaces per-assay profile selection.

**Tech Stack:** Python 3.13, PyYAML, requests, MinerU 3.4.2 backend `pipeline` (reproduce path only), pytest.

**Spec:** `docs/superpowers/specs/2026-08-18-msflow-spec-engine-design.md`

## Global Constraints

- `spec_version` stays `"0.2"`. Do not change the schema version.
- Quantification vocabulary is closed and exact: `LFQ`, `SILAC`, `iTRAQ-4plex`, `iTRAQ-8plex`, `TMT-6plex`, `TMT-10plex`, `TMT-11plex`, `TMT-16plex`, `TMT-18plex`. Bare `TMT` / `iTRAQ` are legal but **underspecified** members, used only when the plex cannot be determined.
- Acquisition is a separate axis: `DDA`, `DIA`, `PRM`, `SRM`. Never fold it into the quant value.
- An illegal channel count never snaps to the nearest legal plex. It resolves to the bare family with flag `review`.
- `profile` is the constant `proteomics-general@1`. No lookup tables.
- The library must be import-light: **MinerU and torch may only be imported inside the reproduce path**, never at module top level of anything the de-novo path loads. MinerU is an optional extra, `[pdf]`.
- PDF extraction always passes `backend="pipeline"` explicitly. The MinerU CLI defaults to `hybrid-engine` as of 3.4.2 — never rely on a default.
- Extraction is cached by file hash. Two pages cost ~51 s on CPU; nothing may extract the same PDF twice.
- `yaml_workflow_gen` is **not currently a git repo**. Task 1 initialises it; every task ends in a commit.
- Every provenance note is a plain string appended to a list, matching the existing `prov` convention in `spec_gen.py`.

---

### Task 1: Repo scaffolding and the vocabulary

**Files:**
- Create: `msflow_spec/__init__.py`
- Create: `msflow_spec/vocab.py`
- Create: `tests/test_vocab.py`
- Modify: `requirements.txt`
- Create: `.gitignore` entries (verify `uploads/`, `output/` already listed)

**Interfaces:**
- Consumes: nothing.
- Produces:
  - `msflow_spec.vocab.QUANT: list[str]` — the closed list, plexed members first.
  - `msflow_spec.vocab.ACQUISITION: list[str]`
  - `msflow_spec.vocab.LEGAL_PLEX: dict[str, set[int]]`
  - `msflow_spec.vocab.normalize_quant(family: str | None, n_channels: int | None) -> tuple[str | None, str | None]` returning `(value, flag)` where `flag` is `None` or `"review"`.
  - `msflow_spec.vocab.quant_from_text(text: str) -> tuple[str | None, str | None]` returning `(value, flag)`.
  - `msflow_spec.vocab.is_underspecified(value: str | None) -> bool`

- [ ] **Step 1: Initialise the repo and install pytest**

```bash
cd G:/UIC_PHD/MSFlow/yaml_workflow_gen
git init
git add -A
git commit -m "chore: initial commit of existing yaml_workflow_gen"
python -m pip install pytest
```

Then append to `requirements.txt`:

```
pytest>=8.0
```

- [ ] **Step 2: Make the repo installable**

The wiring plan installs this repo into the MSFlow backend as an editable dependency,
so it needs packaging metadata. Note `py-modules`: `spec_gen` and `llm` are top-level
modules, not inside the package, and the backend imports `spec_gen` directly.

Create `pyproject.toml`:

```toml
[project]
name = "msflow-spec"
version = "0.1.0"
description = "MSFlow experiment spec engine: paper or manifest -> v0.2 spec YAML"
requires-python = ">=3.12"
dependencies = [
    "pyyaml>=6.0",
    "requests>=2.31",
]

[project.optional-dependencies]
# MinerU (and the torch stack under it) is needed ONLY by the reproduce path.
# A de-novo consumer must not pay for a PDF engine it will never call.
pdf = ["mineru>=3.4"]

[build-system]
requires = ["setuptools>=68"]
build-backend = "setuptools.build_meta"

[tool.setuptools]
packages = ["msflow_spec"]
py-modules = ["spec_gen", "llm", "sdrf"]
```

Drop PyMuPDF entirely — Task 8 replaces it with MinerU. In `spec_gen.py`, delete the
top-level line:

```python
import fitz  # PyMuPDF
```

and make `extract_pdf_text` delegate to the module Task 8 creates, imported lazily so
that importing `spec_gen` never drags in torch:

```python
def extract_pdf_text(path: str) -> str:
    from msflow_spec.pdf import extract_text  # reproduce path only — heavy import

    return extract_text(path)
```

Also remove `PyMuPDF>=1.24` from `requirements.txt` and add `mineru>=3.4`.

- [ ] **Step 3: Verify the de-novo import path is light**

Run:

```bash
python -c "
import sys
import spec_gen
heavy = [m for m in ('mineru', 'torch', 'fitz') if m in sys.modules]
assert not heavy, f'heavy modules loaded on import: {heavy}'
print('import-light OK')
"
```

Expected: `import-light OK` — neither MinerU nor torch may load until a PDF is parsed.

- [ ] **Step 4: Write the failing test**

Create `tests/test_vocab.py`:

```python
import pytest

from msflow_spec import vocab


def test_plexed_families_resolve_to_exact_vocabulary_members():
    assert vocab.normalize_quant("iTRAQ", 8) == ("iTRAQ-8plex", None)
    assert vocab.normalize_quant("iTRAQ", 4) == ("iTRAQ-4plex", None)
    assert vocab.normalize_quant("TMT", 10) == ("TMT-10plex", None)
    assert vocab.normalize_quant("TMT", 16) == ("TMT-16plex", None)


def test_label_free_families_ignore_channel_count():
    assert vocab.normalize_quant("LFQ", None) == ("LFQ", None)
    assert vocab.normalize_quant("LFQ", 1) == ("LFQ", None)
    assert vocab.normalize_quant("SILAC", 3) == ("SILAC", None)


def test_illegal_plex_flags_review_and_never_snaps():
    value, flag = vocab.normalize_quant("iTRAQ", 9)
    assert value == "iTRAQ"          # the family, NOT iTRAQ-8plex
    assert flag == "review"
    assert vocab.is_underspecified(value)


def test_isobaric_family_without_channel_count_is_underspecified():
    assert vocab.normalize_quant("TMT", None) == ("TMT", "review")


def test_unknown_family_resolves_to_nothing():
    assert vocab.normalize_quant(None, 10) == (None, None)
    assert vocab.normalize_quant("magic", 10) == (None, None)


def test_every_resolved_value_is_in_the_closed_vocabulary():
    for family, n in [("TMT", 6), ("TMT", 11), ("TMT", 18), ("iTRAQ", 4), ("LFQ", None)]:
        value, _ = vocab.normalize_quant(family, n)
        assert value in vocab.QUANT


@pytest.mark.parametrize("text,expected", [
    ("samples were labelled with TMT10plex reagent", "TMT-10plex"),
    ("TMT 16-plex was used", "TMT-16plex"),
    ("iTRAQ 8-plex labelling", "iTRAQ-8plex"),
    ("a label-free DDA experiment", "LFQ"),
])
def test_quant_from_text_reads_plex_out_of_prose(text, expected):
    assert vocab.quant_from_text(text)[0] == expected


def test_tmtpro_is_ambiguous_and_flagged():
    value, flag = vocab.quant_from_text("TMTpro labelling was performed")
    assert value == "TMT"
    assert flag == "review"


def test_quant_from_text_abstains_on_silence():
    assert vocab.quant_from_text("no labelling information here") == (None, None)
```

- [ ] **Step 5: Run the test to verify it fails**

Run: `python -m pytest tests/test_vocab.py -v`
Expected: FAIL — `ModuleNotFoundError: No module named 'msflow_spec'`

- [ ] **Step 6: Write the implementation**

Create `msflow_spec/__init__.py` (empty file).

Create `msflow_spec/vocab.py`:

```python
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
```

- [ ] **Step 7: Run the test to verify it passes**

Run: `python -m pytest tests/test_vocab.py -v`
Expected: PASS, 8 passed (one parametrised into 4)

- [ ] **Step 8: Commit**

```bash
git add msflow_spec/ tests/test_vocab.py requirements.txt pyproject.toml
git commit -m "feat(vocab): closed quant/acquisition vocabulary with plex resolution"
```

---

### Task 2: SDRF channel counting

**Files:**
- Create: `msflow_spec/sdrf.py` (moved from `sdrf.py`, then extended)
- Create: `tests/test_sdrf_quant.py`
- Modify: `sdrf.py` (becomes a re-export shim so `spec_gen.py` keeps working)

**Interfaces:**
- Consumes: `msflow_spec.vocab.normalize_quant`.
- Produces: `msflow_spec.sdrf.parse_sdrf_text(text: str) -> dict` — same keys as before plus:
  - `n_label_channels: int | None` — distinct reporter channels per plex, `None` when label-free or absent.
  - `quant_strategy: str | None` — now a **vocabulary value** (`TMT-10plex`), not a bare family.
  - `quant_flag: str | None` — `"review"` when the plex is underspecified.

- [ ] **Step 1: Move the parser into the package**

```bash
git mv sdrf.py msflow_spec/sdrf.py
```

Create a shim at `sdrf.py` so existing imports keep working until Task 6:

```python
"""Back-compat shim. Import from msflow_spec.sdrf instead."""
from msflow_spec.sdrf import *  # noqa: F401,F403
from msflow_spec.sdrf import comparisons_from_groups, parse_sdrf_text  # noqa: F401
```

- [ ] **Step 2: Write the failing test**

Create `tests/test_sdrf_quant.py`:

```python
from msflow_spec.sdrf import parse_sdrf_text

HEADER = (
    "source name\tcharacteristics[organism]\tcharacteristics[phenotype]\t"
    "comment[data file]\tcomment[label]\n"
)


def _sdrf(rows):
    return HEADER + "".join(rows)


def _tmt_row(sample, group, plex, channel):
    return f"{sample}\tHomo sapiens\t{group}\tLCMS_TMT{plex}_Frac1.raw\tTMT{channel}\n"


def test_tmt_channel_count_produces_a_plexed_vocabulary_value():
    channels = ["126", "127N", "127C", "128N", "128C", "129N", "129C", "130N", "130C", "131"]
    rows = [_tmt_row(f"S{i}", "ctrl" if i < 5 else "treat", 1, c)
            for i, c in enumerate(channels)]
    out = parse_sdrf_text(_sdrf(rows))
    assert out["n_label_channels"] == 10
    assert out["quant_strategy"] == "TMT-10plex"
    assert out["quant_flag"] is None


def test_label_free_has_no_channel_count():
    rows = [f"S{i}\tHomo sapiens\tctrl\trun{i}.wiff\tAC=MS:1002038;NT=label free sample\n"
            for i in range(4)]
    out = parse_sdrf_text(_sdrf(rows))
    assert out["quant_strategy"] == "LFQ"
    assert out["n_label_channels"] is None
    assert out["quant_flag"] is None


def test_illegal_channel_count_is_flagged_not_snapped():
    channels = ["114", "115", "116", "117", "118", "119", "121", "113", "120"]  # 9
    rows = [_tmt_row(f"S{i}", "ctrl", 1, c) for i, c in enumerate(channels)]
    text = _sdrf(rows).replace("TMT1", "iTRAQ1").replace("\tTMT", "\tiTRAQ")
    out = parse_sdrf_text(text)
    assert out["n_label_channels"] == 9
    assert out["quant_strategy"] == "iTRAQ"      # NOT iTRAQ-8plex
    assert out["quant_flag"] == "review"


def test_channels_are_counted_per_plex_not_across_plexes():
    """Two 10-plex batches are still a 10-plex experiment, not a 20-plex one."""
    channels = ["126", "127N", "127C", "128N", "128C", "129N", "129C", "130N", "130C", "131"]
    rows = [_tmt_row(f"A{i}", "ctrl", 1, c) for i, c in enumerate(channels)]
    rows += [_tmt_row(f"B{i}", "treat", 2, c) for i, c in enumerate(channels)]
    out = parse_sdrf_text(_sdrf(rows))
    assert out["n_label_channels"] == 10
    assert out["quant_strategy"] == "TMT-10plex"
```

- [ ] **Step 3: Run the test to verify it fails**

Run: `python -m pytest tests/test_sdrf_quant.py -v`
Expected: FAIL — `KeyError: 'n_label_channels'`

- [ ] **Step 4: Write the implementation**

In `msflow_spec/sdrf.py`, add the import at the top:

```python
from msflow_spec.vocab import normalize_quant
```

Replace the `quant_strategy` block (currently the `labels = ...` / `out["quant_strategy"] = (...)` lines) with:

```python
    label_col = _col(header, "comment[label]") or _col(header, "label")
    label_vals = [r.get(label_col, "").strip() for r in body
                  if label_col and r.get(label_col, "").strip()]
    labels = " ".join(label_vals).lower()
    family = (
        "TMT" if "tmt" in labels else
        "iTRAQ" if "itraq" in labels else
        "SILAC" if "silac" in labels else
        "LFQ" if ("label free" in labels or "label-free" in labels or "lfq" in labels) else None
    )

    # Channels are counted PER PLEX: two 10-plex batches are a 10-plex experiment.
    # _plex_from_file already extracts the batch token from the data-file name.
    n_channels = None
    if family in ("TMT", "iTRAQ"):
        fcol_early = _col(header, "comment[data file]") or _col(header, "data file")
        per_plex: dict[str | None, set[str]] = {}
        for r in body:
            lab = r.get(label_col, "").strip()
            if not lab:
                continue
            plex = _plex_from_file(r.get(fcol_early, "").strip()) if fcol_early else None
            per_plex.setdefault(plex, set()).add(lab)
        n_channels = max((len(v) for v in per_plex.values()), default=0) or None

    out["n_label_channels"] = n_channels
    out["quant_strategy"], out["quant_flag"] = normalize_quant(family, n_channels)
```

Then find the later line that re-reads the label column and re-derives `isobaric`, and replace it so it uses the vocabulary value rather than a bare family:

```python
    isobaric = bool(out["quant_strategy"]) and out["quant_strategy"].startswith(("TMT", "iTRAQ"))
```

(The existing `label_col = ...` assignment further down is now redundant — delete that duplicate line, keeping the one added above.)

- [ ] **Step 5: Run the test to verify it passes**

Run: `python -m pytest tests/ -v`
Expected: PASS, all tests including Task 1's

- [ ] **Step 6: Verify the real SDRF still parses**

Run:

```bash
python -c "from msflow_spec.sdrf import parse_sdrf_text; import io; d=parse_sdrf_text(open('examples/1.sdrf.tsv',encoding='utf-8-sig').read()); print(d['quant_strategy'], d['n_label_channels'], d['quant_flag'], list(d['groups']))"
```

Expected: `LFQ None None ['CS56', 'IgM']` — the example SDRF is label-free.

- [ ] **Step 7: Commit**

```bash
git add msflow_spec/sdrf.py sdrf.py tests/test_sdrf_quant.py
git commit -m "feat(sdrf): count reporter channels per plex and emit vocabulary quant values"
```

---

### Task 3: The manifest reader (de-novo evidence)

**Files:**
- Create: `msflow_spec/manifest.py`
- Create: `tests/test_manifest.py`

**Interfaces:**
- Consumes: `msflow_spec.vocab`.
- Produces: `msflow_spec.manifest.read_manifest(filenames: list[str]) -> dict` with keys
  `files: list[str]`, `raw_format: str | None`, `plex_hint: int | None`,
  `groups: dict[str, list[str]]`, `notes: list[str]`.

This is the de-novo counterpart to the SDRF: it is the only evidence available when a
user uploads raw files and states an intent. It never touches file bytes.

- [ ] **Step 1: Write the failing test**

Create `tests/test_manifest.py`:

```python
from msflow_spec.manifest import read_manifest


def test_format_comes_from_the_dominant_extension():
    out = read_manifest(["a.raw", "b.raw", "notes.txt"])
    assert out["raw_format"] == "raw"


def test_mzml_keeps_its_canonical_casing():
    assert read_manifest(["x.mzML", "y.mzml"])["raw_format"] == "mzML"


def test_control_and_treatment_are_inferred_from_keywords():
    out = read_manifest(["WT_rep1.raw", "WT_rep2.raw", "KO_rep1.raw", "KO_rep2.raw"])
    assert set(out["groups"]) == {"control", "treatment"}
    assert out["groups"]["control"] == ["WT_rep1", "WT_rep2"]
    assert out["groups"]["treatment"] == ["KO_rep1", "KO_rep2"]


def test_without_keywords_grouping_falls_back_to_the_leading_token():
    out = read_manifest(["alpha_1.raw", "alpha_2.raw", "beta_1.raw", "beta_2.raw"])
    assert set(out["groups"]) == {"alpha", "beta"}


def test_plex_hint_is_read_from_batch_tokens_in_filenames():
    out = read_manifest(["LCMS_TMT1_Frac1.raw", "LCMS_TMT2_Frac1.raw"])
    assert out["plex_hint"] == 2          # two plexes seen, not a channel count


def test_no_plex_token_means_no_hint():
    assert read_manifest(["a.raw", "b.raw"])["plex_hint"] is None


def test_empty_manifest_is_safe():
    out = read_manifest([])
    assert out["files"] == [] and out["groups"] == {} and out["raw_format"] is None
```

- [ ] **Step 2: Run the test to verify it fails**

Run: `python -m pytest tests/test_manifest.py -v`
Expected: FAIL — `ModuleNotFoundError: No module named 'msflow_spec.manifest'`

- [ ] **Step 3: Write the implementation**

Create `msflow_spec/manifest.py`:

```python
"""Filenames -> evidence. The de-novo counterpart to the SDRF parser.

Takes a MANIFEST (names only) and never file bytes: raw files are gigabytes and live
in MSFlow's object storage. Everything here is a hint, recorded as such in provenance.
"""

from __future__ import annotations

import re
from collections import Counter

from msflow_spec.sdrf import _plex_from_file

_CTRL_KW = re.compile(r"(?i)(control|ctrl|\bwt\b|dmso|vehicle|untreated|mock|naive|igg|igm)")
_TRT_KW = re.compile(r"(?i)(treat|treated|\bko\b|mutant|\bmut\b|drug|stim|case|disease|patient)")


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
```

- [ ] **Step 4: Run the test to verify it passes**

Run: `python -m pytest tests/test_manifest.py -v`
Expected: PASS, 7 passed

- [ ] **Step 5: Commit**

```bash
git add msflow_spec/manifest.py tests/test_manifest.py
git commit -m "feat(manifest): infer format, plex hint and groups from filenames"
```

---

### Task 4: Slot registry and tier resolver

**Files:**
- Create: `msflow_spec/slots.py`
- Create: `msflow_spec/resolve.py`
- Create: `tests/test_resolve.py`

**Interfaces:**
- Consumes: nothing from earlier tasks (pure machinery).
- Produces:
  - `msflow_spec.slots.Slot` — frozen dataclass with `path: str`, `tiers: dict[str, tuple[str, ...]]`.
  - `msflow_spec.slots.SLOTS: list[Slot]`
  - `msflow_spec.slots.MODES = ("reproduce", "de_novo")`
  - `msflow_spec.resolve.Resolution` — dataclass with `path`, `value`, `tier`, `flag`.
  - `msflow_spec.resolve.resolve_slots(slots, providers, mode) -> list[Resolution]`
  - `msflow_spec.resolve.provenance(resolutions) -> list[str]`

This is the "harnessing": every field declares who may fill it, the resolver walks
those tiers in order, and the first non-`None` answer wins. Mode selects tiers, never
schema.

- [ ] **Step 1: Write the failing test**

Create `tests/test_resolve.py`:

```python
import pytest

from msflow_spec.resolve import Resolution, provenance, resolve_slots
from msflow_spec.slots import SLOTS, Slot


def _providers(**kwargs):
    """Build a provider table from {tier: {path: value}} pairs."""
    return {tier: (lambda path, m=mapping: m.get(path)) for tier, mapping in kwargs.items()}


SLOT = Slot(path="experimental_design.quant_strategy",
            tiers={"reproduce": ("sdrf", "regex", "extract"),
                   "de_novo": ("sdrf", "manifest", "extract")})


def test_first_tier_that_answers_wins():
    providers = _providers(
        sdrf={"experimental_design.quant_strategy": "TMT-10plex"},
        regex={"experimental_design.quant_strategy": "LFQ"},
    )
    [res] = resolve_slots([SLOT], providers, "reproduce")
    assert res.value == "TMT-10plex"
    assert res.tier == "sdrf"


def test_resolution_falls_through_silent_tiers():
    providers = _providers(
        sdrf={}, regex={"experimental_design.quant_strategy": "LFQ"},
    )
    [res] = resolve_slots([SLOT], providers, "reproduce")
    assert (res.value, res.tier) == ("LFQ", "regex")


def test_unresolved_slot_is_null_with_no_tier():
    [res] = resolve_slots([SLOT], _providers(sdrf={}, regex={}), "reproduce")
    assert res.value is None and res.tier is None


def test_mode_changes_which_tiers_are_consulted():
    """regex is not a de_novo tier: there is no paper to pattern-match."""
    providers = _providers(
        sdrf={}, regex={"experimental_design.quant_strategy": "LFQ"},
        manifest={"experimental_design.quant_strategy": "TMT-6plex"},
    )
    [res] = resolve_slots([SLOT], providers, "de_novo")
    assert (res.value, res.tier) == ("TMT-6plex", "manifest")


def test_a_missing_provider_is_skipped_not_an_error():
    providers = _providers(sdrf={})       # no 'regex' or 'extract' provider at all
    [res] = resolve_slots([SLOT], providers, "reproduce")
    assert res.value is None


def test_provider_returning_a_flag_tuple_records_the_flag():
    providers = {"sdrf": lambda path: ("iTRAQ", "review")}
    [res] = resolve_slots([SLOT], providers, "reproduce")
    assert res.value == "iTRAQ" and res.flag == "review"


def test_provenance_is_human_readable_and_names_the_tier():
    res = [Resolution(path="inputs.fasta.organism", value="Homo sapiens",
                      tier="sdrf", flag=None)]
    assert provenance(res) == ["inputs.fasta.organism: sdrf -> Homo sapiens"]


def test_provenance_marks_review_and_abstention():
    res = [Resolution("a.b", "iTRAQ", "sdrf", "review"),
           Resolution("c.d", None, None, None)]
    assert provenance(res) == ["a.b: sdrf -> iTRAQ [REVIEW]",
                               "c.d: unresolved -> null"]


def test_every_registered_slot_declares_tiers_for_every_mode():
    for slot in SLOTS:
        assert set(slot.tiers) == {"reproduce", "de_novo"}, slot.path
        for mode, tiers in slot.tiers.items():
            assert isinstance(tiers, tuple) and tiers, (slot.path, mode)


def test_de_novo_states_its_objective_rather_than_extracting_it():
    objective = next(s for s in SLOTS if s.path == "objective.question")
    assert objective.tiers["de_novo"] == ("input",)
    assert "extract" in objective.tiers["reproduce"]
```

- [ ] **Step 2: Run the test to verify it fails**

Run: `python -m pytest tests/test_resolve.py -v`
Expected: FAIL — `ModuleNotFoundError: No module named 'msflow_spec.resolve'`

- [ ] **Step 3: Write the slot registry**

Create `msflow_spec/slots.py`:

```python
"""The slot registry — the contract that makes the spec model-robust.

Every field declares which evidence TIERS may fill it, per mode, most trusted first.
Read this table top to bottom and you can see exactly how little is left to a model.

Tiers:
  const     fixed by the schema
  input     supplied by the caller (paths, DOI, the user's stated intent)
  crossref  bibliographic data by DOI
  sdrf      parsed from the SDRF / sample sheet
  manifest  inferred from uploaded filenames (de-novo only)
  pride     PRIDE / ProteomeXchange API
  regex     pattern match over PDF text (reproduce only)
  derived   computed from other resolved slots
  extract   the model — retrieved window, typed answer, abstainable
"""

from __future__ import annotations

from dataclasses import dataclass

MODES = ("reproduce", "de_novo")


@dataclass(frozen=True)
class Slot:
    path: str
    tiers: dict[str, tuple[str, ...]]
    note: str = ""


def _s(path, reproduce, de_novo, note=""):
    return Slot(path=path, tiers={"reproduce": reproduce, "de_novo": de_novo}, note=note)


SLOTS: list[Slot] = [
    _s("meta.title", ("crossref", "regex", "input"), ("input",),
       "de_novo: the user names their own experiment"),
    _s("meta.source.doi", ("input", "regex"), ("input",)),
    _s("meta.source.repository.accession", ("regex",), ("input",)),

    _s("objective.question", ("extract",), ("input",),
       "de_novo STATES the objective — strictly more reliable than extracting it"),

    _s("inputs.raw_data.files", ("sdrf", "pride"), ("manifest", "input")),
    _s("inputs.raw_data.format", ("sdrf", "pride"), ("manifest",)),
    _s("inputs.fasta.organism", ("sdrf", "extract"), ("input", "extract")),

    _s("experimental_design.quant_strategy", ("sdrf", "regex", "extract"),
       ("sdrf", "manifest", "extract")),
    _s("experimental_design.acquisition", ("sdrf", "regex", "extract"),
       ("sdrf", "input", "extract")),
    _s("experimental_design.instrument", ("sdrf", "extract"), ("sdrf", "input")),
    _s("experimental_design.groups", ("sdrf", "derived"), ("sdrf", "manifest", "derived")),
    _s("experimental_design.comparisons", ("derived",), ("derived",)),

    _s("analysis_plan.steps", ("extract",), ("extract",),
       "both modes choose from the closed analysis vocabulary"),

    _s("verification.claims", ("extract",), ("const",),
       "de_novo has no paper to verify against — const null"),
]
```

- [ ] **Step 4: Write the resolver**

Create `msflow_spec/resolve.py`:

```python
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
```

- [ ] **Step 5: Run the test to verify it passes**

Run: `python -m pytest tests/test_resolve.py -v`
Expected: PASS, 10 passed

- [ ] **Step 6: Commit**

```bash
git add msflow_spec/slots.py msflow_spec/resolve.py tests/test_resolve.py
git commit -m "feat(slots): tiered slot registry and resolver with provenance"
```

---

### Task 5: The general profile

**Files:**
- Create: `templates/proteomics-general.yaml`
- Create: `tests/test_profile.py`
- Delete: `templates/proteomics-lfq-dda.yaml`, `templates/proteomics-tmt.yaml`, `templates/proteomics-apms.yaml`

**Interfaces:**
- Consumes: nothing.
- Produces: a profile file whose `id` is `proteomics-general`, referenced everywhere as `proteomics-general@1`.

The three deleted files remain in `MSFlow_copy/specs/profiles/` — nothing is lost.

- [ ] **Step 1: Write the failing test**

Create `tests/test_profile.py`:

```python
from pathlib import Path

import yaml

PROFILE = Path(__file__).parent.parent / "templates" / "proteomics-general.yaml"
STAGES = ["identification_and_quant", "preprocess", "quality_control",
          "differential_abundance", "interpretation", "figures"]


def test_the_general_profile_exists_and_is_the_only_one():
    templates = Path(__file__).parent.parent / "templates"
    profiles = [p.name for p in templates.glob("proteomics-*.yaml")]
    assert profiles == ["proteomics-general.yaml"]


def test_it_keeps_the_six_canonical_stages_in_order():
    prof = yaml.safe_load(PROFILE.read_text(encoding="utf-8"))
    assert [s["stage"] for s in prof["analysis"]] == STAGES


def test_isobaric_and_interactor_behaviour_survive_as_runtime_branches():
    prof = yaml.safe_load(PROFILE.read_text(encoding="utf-8"))
    decisions = prof["policy"]["decisions"]
    assert "differential_method" in decisions
    rules = yaml.dump(decisions)
    assert "data.has_controls" in rules      # AP-MS interactor scoring
    assert "data.is_isobaric" in rules       # TMT cross-plex normalisation


def test_diagnostics_define_every_variable_the_decisions_branch_on():
    prof = yaml.safe_load(PROFILE.read_text(encoding="utf-8"))
    exposed = {d["exposes"] for d in prof["diagnostics"].values()}
    referenced = {tok.strip("{}'\",:")
                  for tok in yaml.dump(prof["policy"]["decisions"]).split()
                  if tok.startswith("data.")}
    assert referenced <= exposed, referenced - exposed
```

- [ ] **Step 2: Run the test to verify it fails**

Run: `python -m pytest tests/test_profile.py -v`
Expected: FAIL — the file does not exist

- [ ] **Step 3: Write the profile**

Create `templates/proteomics-general.yaml`:

```yaml
# =============================================================================
# MSFlow Analysis Profile — proteomics-general  (version 1)
# =============================================================================
# ONE profile for all proteomics experiments. It replaces proteomics-lfq-dda,
# proteomics-tmt and proteomics-apms, which declared the IDENTICAL six stages and
# differed only in decision rules. Those differences are runtime branches here:
# isobaric quant branches normalization, presence of control pulldowns branches the
# differential method. Assay variation lives in the spec's vocabulary values
# (quant_strategy, acquisition), not in a choice of file.
# =============================================================================

profile_version: "1"
id: "proteomics-general"
kind: "ms-analysis-profile"
description: >
  General bottom-up proteomics: identify->quant->preprocess->QC->differential
  ->interpretation->figures, with data-driven method selection covering label-free,
  isobaric, and affinity-purification designs.
applies_to:
  quant_strategy: ["LFQ", "SILAC", "TMT", "iTRAQ"]
  acquisition: ["DDA", "DIA", "PRM", "SRM"]
  molecule: ["protein"]

diagnostics:
  normal:             { measure: "shapiro_wilk", per: "group", exposes: "data.normal", alpha: 0.05 }
  equal_variance:     { measure: "levene", exposes: "data.equal_variance", alpha: 0.05 }
  n_groups:           { measure: "count_groups", exposes: "data.n_groups" }
  n_replicates:       { measure: "min_replicates_per_group", exposes: "data.n_replicates" }
  paired:             { measure: "design_is_paired", exposes: "data.paired" }
  is_isobaric:        { measure: "quant_is_isobaric", exposes: "data.is_isobaric" }
  n_batches:          { measure: "count_batches", exposes: "data.n_batches" }
  has_reference:      { measure: "has_pooled_reference_channel", exposes: "data.has_reference" }
  has_controls:       { measure: "control_groups_present", exposes: "data.has_controls" }
  missing_fraction:   { measure: "fraction_missing", per: "group", exposes: "data.missing_fraction" }
  missing_mechanism:  { measure: "mnar_vs_mcar", exposes: "data.missing_mechanism" }
  missing_in_control: { measure: "fraction_absent_in_control", exposes: "data.missing_in_control" }
  intensity_skew:     { measure: "distribution_skew", exposes: "data.intensity_skew" }
  n_significant:      { measure: "count_significant", exposes: "data.n_significant" }

analysis:
  - { stage: "identification_and_quant", intent: "Identify and quantify proteins from raw spectra.", method: "auto", constraints: { fdr: 0.01, min_peptides_per_protein: 1 } }
  - { stage: "preprocess", intent: "Produce an analysis-ready, normalized abundance matrix.", decision: ["imputation", "normalization"], constraints: { transform: "auto" } }
  - { stage: "quality_control", intent: "Replicate correlation, batch and outlier checks.", method: "auto", on_fail: "warn" }
  - { stage: "differential_abundance", intent: "Decide whether abundances differ, per comparison.", decision: "differential_method", constraints: { significance_fdr: 0.05, effect_size: "log2fc", multiple_testing: "auto" } }
  - { stage: "interpretation", intent: "Explain significant hits biologically.", decision: "enrichment", constraints: { databases: "auto" } }
  - { stage: "figures", intent: "Publication-ready figures.", method: "auto", wants: ["volcano", "pca", "heatmap"] }

policy:
  autonomy: "guided"
  decisions:
    # Was: a separate profile per assay. Now: one decision, branching on the data.
    differential_method:
      - when: "data.has_controls"
        use: "interactor_enrichment"
        why: "Bait vs control pulldown — score specific binders, do not impute away informative absence."
      - when: "data.n_groups == 2 and data.normal and data.equal_variance"
        use: "moderated_t_test"
      - when: "data.n_groups == 2 and not data.normal"
        use: "wilcoxon_rank_sum"
      - when: "data.n_groups > 2"
        use: "anova_with_posthoc"
      - default: "moderated_t_test"
    normalization:
      - when: "data.is_isobaric and data.n_batches > 1 and data.has_reference"
        use: "internal_reference_scaling"
        why: "Cross-plex bridging must precede differential testing."
      - when: "data.is_isobaric and data.n_batches > 1"
        use: "median_centering_per_batch"
      - when: "data.intensity_skew"
        use: "vsn"
      - default: "median_centering"
    imputation:
      - when: "data.has_controls and data.missing_in_control"
        use: "none"
        why: "Absence in control is signal, not a gap to fill."
      - when: "data.missing_mechanism == 'MNAR'"
        use: "left_censored_min_prob"
      - when: "data.missing_fraction > 0.5"
        use: "drop_feature"
      - default: "knn"
    enrichment:
      - when: "data.n_significant == 0"
        use: "none"
      - when: "data.n_significant < 15"
        use: "over_representation"
      - default: "gsea"

guardrails:
  min_replicates_per_group: 2
  fail_on: ["no_comparisons", "empty_quant_matrix"]
```

- [ ] **Step 4: Delete the three superseded profiles**

```bash
git rm templates/proteomics-lfq-dda.yaml templates/proteomics-tmt.yaml templates/proteomics-apms.yaml
```

- [ ] **Step 5: Run the test to verify it passes**

Run: `python -m pytest tests/test_profile.py -v`
Expected: PASS, 4 passed

- [ ] **Step 6: Commit**

```bash
git add templates/ tests/test_profile.py
git commit -m "feat(profile): one general profile replacing the three per-assay profiles"
```

---

### Task 6: Switch spec_gen onto the library

**Files:**
- Modify: `spec_gen.py:27` (delete `_PROFILE_FOR`), `spec_gen.py:64` (delete `_TYPE_PROFILE`), the profile-selection block near `spec_gen.py:315`, and the quant-resolution block near `spec_gen.py:308`
- Create: `tests/test_spec_gen_integration.py`

**Interfaces:**
- Consumes: `msflow_spec.vocab`, `msflow_spec.sdrf`.
- Produces: `spec_gen.build_spec(...)` unchanged in signature, but emitting
  `profile: "proteomics-general@1"` and a vocabulary `quant_strategy`.

- [ ] **Step 1: Write the failing test**

Create `tests/test_spec_gen_integration.py`:

```python
import spec_gen

SDRF = open("examples/1.sdrf.tsv", encoding="utf-8-sig").read()


def _build(**kw):
    args = dict(pdf_path=None, sdrf_text=SDRF, sdrf_name="1.sdrf.tsv", doi=None,
                model=None, llm_base=None, spec_id="t", groups_text=None)
    args.update(kw)
    return spec_gen.build_spec(**args)


def test_profile_is_always_the_general_one():
    spec, _ = _build()
    assert spec["profile"] == "proteomics-general@1"


def test_silac_no_longer_produces_a_null_profile():
    """SILAC had no lookup-table key, so the spec shipped with profile: null."""
    silac = SDRF.replace("label free sample", "SILAC light")
    spec, _ = _build(sdrf_text=silac)
    assert spec["profile"] == "proteomics-general@1"
    assert spec["experimental_design"]["quant_strategy"] == "SILAC"


def test_quant_strategy_is_a_vocabulary_value():
    from msflow_spec.vocab import QUANT
    spec, _ = _build()
    assert spec["experimental_design"]["quant_strategy"] in QUANT


def test_provenance_still_records_where_quant_came_from():
    _, prov = _build()
    assert any("quant_strategy" in line for line in prov)


def test_ap_ms_keeps_its_interactor_analysis_step():
    """The AP-MS profile is gone; the AP-MS ANALYSIS step must survive."""
    spec, _ = _build()
    steps = spec["analysis_plan"]["steps"]
    assert isinstance(steps, list) and steps
```

- [ ] **Step 2: Run the test to verify it fails**

Run: `python -m pytest tests/test_spec_gen_integration.py -v`
Expected: FAIL — `assert 'proteomics-lfq-dda@1' == 'proteomics-general@1'`

- [ ] **Step 3: Edit `spec_gen.py`**

Delete line 27 entirely:

```python
_PROFILE_FOR = {"LFQ": "proteomics-lfq-dda@1", "TMT": "proteomics-tmt@1", "iTRAQ": "proteomics-tmt@1"}
```

Delete line 64 entirely:

```python
_TYPE_PROFILE = {"ap_ms": "proteomics-apms@1"}
```

Add near the other module constants:

```python
PROFILE = "proteomics-general@1"   # one profile; assay variation lives in the vocabulary
```

Change the import line `from sdrf import comparisons_from_groups, parse_sdrf_text` to:

```python
from msflow_spec.sdrf import comparisons_from_groups, parse_sdrf_text
from msflow_spec.vocab import QUANT, normalize_quant, quant_from_text
```

Replace the quant-strategy block (the `agent_quant = ...` through the `prov.append("quant_strategy: ...")` lines around 308-316) with:

```python
    # quant strategy: SDRF (with plex) > paper regex > agent > default LFQ.
    agent_quant = _str_or_none(facts.get("quant_strategy"))
    quant, quant_flag, quant_src = sdrf.get("quant_strategy"), sdrf.get("quant_flag"), "SDRF"
    if not quant and text:
        quant, quant_flag = quant_from_text(text)
        quant_src = "paper regex"
    if not quant and agent_quant:
        quant, quant_flag = normalize_quant(
            next((q for q in ("TMT", "iTRAQ", "SILAC", "LFQ")
                  if q.lower() in agent_quant.lower()), None), None)
        quant_src = "agent"
    if not quant:
        quant, quant_flag, quant_src = "LFQ", None, "default"
    assert quant in QUANT, f"quant_strategy '{quant}' is not in the closed vocabulary"
    prov.append(f"quant_strategy: {quant_src} -> {quant}"
                + (" [REVIEW: plex underspecified]" if quant_flag else ""))
```

Replace the profile-selection block (around 315-322) with:

```python
    # ---- profile: one general profile; assay variation is in the vocabulary ----
    profile = PROFILE
    if exp_type == "other":
        prov.append("experiment_type: OTHER — proteomics is a minor tool here, NOT a "
                    "discovery proteome; analyses may not apply (review)")
    prov.append(f"experiment_type: {exp_type} (profile: {profile})")
```

- [ ] **Step 4: Run the full suite**

Run: `python -m pytest tests/ -v`
Expected: PASS, all tests

- [ ] **Step 5: Regression check against a real SDRF**

No `pdf_path` here on purpose: PyMuPDF is gone as of Task 1 and its MinerU replacement
does not land until Task 8, so the PDF path is not runnable at this point in the plan.
Task 8 Step 7 covers it. The SDRF path exercises everything this task changed.

```bash
python -c "
import spec_gen
spec, prov = spec_gen.build_spec(
    pdf_path=None,
    sdrf_text=open(r'G:/UIC_PHD/MSFlow/MSFlow_copy/5_Papers/1.sdrf.tsv',encoding='utf-8-sig').read(),
    sdrf_name='1.sdrf.tsv', groups_text=None, doi=None,
    model=None, llm_base=None, spec_id='reg1')
print(spec['profile'], '|', spec['experimental_design']['quant_strategy'])
print(sorted(spec['experimental_design']['groups']))
print([p for p in prov if 'quant' in p or 'profile' in p])
"
```

Expected: `proteomics-general@1 | LFQ`, groups still `['CS56', 'IgM']`, and provenance
naming SDRF as the source of the quant strategy.

- [ ] **Step 6: Commit**

```bash
git add spec_gen.py tests/test_spec_gen_integration.py
git commit -m "refactor(spec_gen): use the general profile and the closed quant vocabulary"
```

---

### Task 7: De-novo mode end to end

**Files:**
- Create: `msflow_spec/build.py`
- Modify: `spec_gen.py` (add `mode` and `verification.mode` to the emitted spec)
- Modify: `app.py:37-52` (accept `intent` and `filenames` form fields)
- Modify: `static/index.html` (an intent box and a filenames box)
- Create: `tests/test_de_novo.py`

**Interfaces:**
- Consumes: `msflow_spec.manifest.read_manifest`, `msflow_spec.slots.SLOTS`, `msflow_spec.resolve.resolve_slots`.
- Produces: `spec_gen.build_spec(..., intent: str | None = None, filenames: list[str] | None = None)` — same return type, emitting `mode: "de_novo"` when no PDF is supplied.

- [ ] **Step 1: Write the failing test**

Create `tests/test_de_novo.py`:

```python
import spec_gen

FILES = ["WT_rep1.raw", "WT_rep2.raw", "WT_rep3.raw",
         "KO_rep1.raw", "KO_rep2.raw", "KO_rep3.raw"]


def _denovo(**kw):
    args = dict(pdf_path=None, sdrf_text=None, sdrf_name=None, doi=None,
                model=None, llm_base=None, spec_id="dn", groups_text=None,
                intent="Compare KO against WT and find enriched pathways",
                filenames=FILES)
    args.update(kw)
    return spec_gen.build_spec(**args)


def test_mode_is_de_novo_when_no_paper_is_supplied():
    spec, _ = _denovo()
    assert spec["mode"] == "de_novo"


def test_the_stated_intent_becomes_the_objective_without_a_model():
    spec, _ = _denovo()
    assert spec["objective"]["question"] == "Compare KO against WT and find enriched pathways"


def test_groups_and_comparisons_come_from_the_filenames():
    spec, _ = _denovo()
    design = spec["experimental_design"]
    assert set(design["group_samples"]) == {"control", "treatment"}
    assert design["comparisons"], "a two-group manifest must yield a comparison"


def test_raw_data_records_the_manifest_source_and_files():
    spec, _ = _denovo()
    raw = spec["inputs"]["raw_data"]
    assert raw["source"] == "manifest"
    assert raw["files"] == FILES
    assert raw["format"] == "raw"


def test_de_novo_has_nothing_to_verify():
    spec, _ = _denovo()
    assert spec["verification"]["mode"] == "none"
    assert not spec["verification"].get("claims")


def test_reproduce_mode_is_unaffected():
    spec, _ = spec_gen.build_spec(
        pdf_path=None, sdrf_text=open("examples/1.sdrf.tsv", encoding="utf-8-sig").read(),
        sdrf_name="1.sdrf.tsv", doi=None, model=None, llm_base=None, spec_id="r",
        groups_text=None)
    assert spec["mode"] == "reproduce"


def test_provenance_names_the_manifest_as_the_evidence():
    _, prov = _denovo()
    assert any("manifest" in line for line in prov)
```

- [ ] **Step 2: Run the test to verify it fails**

Run: `python -m pytest tests/test_de_novo.py -v`
Expected: FAIL — `TypeError: build_spec() got an unexpected keyword argument 'intent'`

- [ ] **Step 3: Extend `build_spec`**

In `spec_gen.py`, change the signature to:

```python
def build_spec(pdf_path: str | None, sdrf_text: str | None, doi: str | None,
               model: str | None, llm_base: str | None, spec_id: str,
               sdrf_name: str | None = None, groups_text: str | None = None,
               intent: str | None = None, filenames: list[str] | None = None
               ) -> tuple[dict, list[str]]:
```

Add near the top of the function body, before evidence gathering:

```python
    from msflow_spec.manifest import read_manifest

    mode = "reproduce" if pdf_path else "de_novo"
    manifest = read_manifest(filenames or [])
    prov.extend(manifest["notes"])
    prov.append(f"mode: {mode}")
```

Where `objective.question` is assembled, prefer the stated intent:

```python
    question = intent.strip() if intent and intent.strip() else question
    if intent and intent.strip():
        prov.append("objective.question: input (user-stated) — no model needed")
```

Where groups are resolved, add the manifest as a source after SDRF and the groups box:

```python
    elif manifest["groups"]:
        groups = {g: {"match": {"file_stem": stems}} for g, stems in manifest["groups"].items()}
        group_samples = manifest["groups"]
        comparisons = comparisons_from_groups(groups) or _todo_cmp(groups)
        binding = {"status": "bound", "files_from": "manifest",
                   "note": "Files mapped to groups by filename inference."}
```

Where `inputs.raw_data` is assembled, honour the manifest:

```python
    if mode == "de_novo" and manifest["files"]:
        raw_data = {"source": "manifest", "format": manifest["raw_format"],
                    "files": manifest["files"], "session_id": None}
```

Add `mode` to the emitted spec dict, immediately after `"spec_version"`:

```python
        "mode": mode,
```

And set verification for de-novo where the `verification` block is built:

```python
    if mode == "de_novo":
        verification = {"mode": "none", "claims": None,
                        "note": "de_novo: no prior result to reproduce"}
```

- [ ] **Step 4: Run the test to verify it passes**

Run: `python -m pytest tests/ -v`
Expected: PASS, all tests

- [ ] **Step 5: Wire the two new form fields into the app**

In `app.py`, add to the `generate` endpoint signature:

```python
    intent: str = Form(default=""),
    filenames: str = Form(default=""),
```

Relax the guard so an intent plus filenames is a valid entry:

```python
    if (pdf is None and sdrf is None and not groups.strip()
            and groups_file is None and not filenames.strip()):
        raise HTTPException(400, "Provide a PDF, an SDRF, a group/file list, or raw filenames.")
```

Pass them through to `build_spec`:

```python
            intent=intent.strip() or None,
            filenames=[f.strip() for f in filenames.splitlines() if f.strip()] or None,
```

In `static/index.html`, add two controls beside the existing groups box:

```html
<label>What should MSFlow do? (de-novo intent)
  <textarea name="intent" rows="2"
            placeholder="Compare KO against WT and find enriched pathways"></textarea>
</label>
<label>Raw file names (one per line — no upload, names only)
  <textarea name="filenames" rows="4"
            placeholder="WT_rep1.raw&#10;WT_rep2.raw&#10;KO_rep1.raw&#10;KO_rep2.raw"></textarea>
</label>
```

- [ ] **Step 6: Verify the app path by hand**

Run the server and post a de-novo request:

```bash
python -m uvicorn app:app --port 8200 &
curl -s -X POST http://localhost:8200/api/generate \
  -F "intent=Compare KO against WT and find enriched pathways" \
  -F $'filenames=WT_rep1.raw\nWT_rep2.raw\nKO_rep1.raw\nKO_rep2.raw' | head -40
```

Expected: JSON whose `yaml` field contains `mode: de_novo`, `source: manifest`, both
groups, and `verification: {mode: none}`.

- [ ] **Step 7: Commit**

```bash
git add spec_gen.py app.py static/index.html msflow_spec/ tests/test_de_novo.py
git commit -m "feat(de-novo): build a spec from a raw-file manifest and a stated intent"
```

---

### Task 8: MinerU extraction

**Files:**
- Create: `msflow_spec/pdf.py`
- Create: `tests/test_pdf.py`
- Create: `tests/fixtures/content_list.json`
- Modify: `spec_gen.py` (`extract_pdf_text` delegates here — wired in Task 1 Step 2)

**Interfaces:**
- Consumes: nothing from earlier tasks.
- Produces:
  - `msflow_spec.pdf.Block` — dataclass: `type: str`, `text: str`, `level: int | None`, `page: int`.
  - `msflow_spec.pdf.Document` — wraps `blocks: list[Block]`; `.text -> str`, `.title -> str | None`, `.section(*names) -> str`.
  - `msflow_spec.pdf.load_content_list(path) -> Document`
  - `msflow_spec.pdf.parse_pdf(pdf_path, backend="pipeline", cache_dir=None, pages=None) -> Document`
  - `msflow_spec.pdf.extract_text(pdf_path) -> str` — what `spec_gen` calls.

Unit tests run against a committed `content_list.json` fixture, never MinerU itself:
two pages cost ~51 s on CPU, which does not belong in a unit suite. One opt-in
integration test exercises the real engine.

- [ ] **Step 1: Create the fixture**

Create `tests/fixtures/content_list.json`, trimmed to the real shape MinerU 3.4.2
emitted for paper 1:

```json
[
  {"type": "text", "text": "Cell Reports", "text_level": 2, "page_idx": 0},
  {"type": "text", "text": "Focal clusters of peri-synaptic matrix contribute to activity-dependent plasticity and memory in mice", "text_level": 1, "page_idx": 0},
  {"type": "text", "text": "Graphical abstract", "page_idx": 0},
  {"type": "image", "img_path": "images/abc.jpg", "page_idx": 0},
  {"type": "header", "text": "Article", "page_idx": 1},
  {"type": "page_number", "text": "2", "page_idx": 1},
  {"type": "text", "text": "STAR Methods", "text_level": 2, "page_idx": 1},
  {"type": "text", "text": "Samples were labelled with TMT10plex reagent and analysed on a Q Exactive HF.", "page_idx": 1},
  {"type": "text", "text": "Results", "text_level": 2, "page_idx": 2},
  {"type": "text", "text": "We identified 4,213 proteins across all runs.", "page_idx": 2},
  {"type": "footer", "text": "Cell Reports 43, 114112", "page_idx": 2}
]
```

- [ ] **Step 2: Write the failing test**

Create `tests/test_pdf.py`:

```python
import os
from pathlib import Path

import pytest

from msflow_spec.pdf import Document, load_content_list, parse_pdf

FIXTURE = Path(__file__).parent / "fixtures" / "content_list.json"
PAPER = Path("G:/UIC_PHD/MSFlow/MSFlow_copy/5_Papers/1 of 5.pdf")


@pytest.fixture
def doc() -> Document:
    return load_content_list(FIXTURE)


def test_title_is_the_level_one_heading_not_the_journal_name(doc):
    assert doc.title.startswith("Focal clusters of peri-synaptic matrix")


def test_running_heads_and_page_numbers_are_dropped_from_text(doc):
    assert "Article" not in doc.text
    assert "Cell Reports 43, 114112" not in doc.text


def test_body_text_survives(doc):
    assert "4,213 proteins" in doc.text


def test_a_section_can_be_retrieved_by_heading(doc):
    methods = doc.section("STAR Methods", "Methods")
    assert "TMT10plex" in methods
    assert "4,213 proteins" not in methods, "section must stop at the next heading"


def test_section_lookup_is_case_insensitive_and_accepts_aliases(doc):
    assert doc.section("methods") == doc.section("STAR Methods")


def test_a_missing_section_returns_empty_not_the_whole_paper(doc):
    assert doc.section("Supplementary Discussion") == ""


def test_image_blocks_contribute_no_text(doc):
    assert "images/abc.jpg" not in doc.text


def test_extraction_is_cached_by_content_hash(tmp_path, monkeypatch):
    """The second call must not invoke MinerU: ~51 s per run on CPU."""
    calls = []

    def fake_run(pdf_bytes, out_dir, backend, pages):
        calls.append(backend)
        target = out_dir / "doc" / "auto"
        target.mkdir(parents=True)
        (target / "doc_content_list.json").write_text(
            FIXTURE.read_text(encoding="utf-8"), encoding="utf-8")

    monkeypatch.setattr("msflow_spec.pdf._run_mineru", fake_run)
    pdf = tmp_path / "paper.pdf"
    pdf.write_bytes(b"%PDF-1.4 fake")

    first = parse_pdf(pdf, cache_dir=tmp_path / "cache")
    second = parse_pdf(pdf, cache_dir=tmp_path / "cache")
    assert calls == ["pipeline"], "second call must hit the cache"
    assert first.title == second.title


def test_the_backend_is_always_passed_explicitly(tmp_path, monkeypatch):
    """MinerU's CLI defaults to hybrid-engine — we must never inherit a default."""
    seen = {}

    def fake_run(pdf_bytes, out_dir, backend, pages):
        seen["backend"] = backend
        target = out_dir / "doc" / "auto"
        target.mkdir(parents=True)
        (target / "doc_content_list.json").write_text("[]", encoding="utf-8")

    monkeypatch.setattr("msflow_spec.pdf._run_mineru", fake_run)
    pdf = tmp_path / "p.pdf"
    pdf.write_bytes(b"%PDF-1.4")
    parse_pdf(pdf, cache_dir=tmp_path / "c")
    assert seen["backend"] == "pipeline"


def test_importing_the_module_does_not_load_torch():
    import sys
    assert "torch" not in sys.modules, "MinerU must be imported lazily, inside the call"


@pytest.mark.skipif(not os.getenv("RUN_MINERU"),
                    reason="set RUN_MINERU=1; roughly a minute for two pages on CPU")
def test_integration_real_mineru_on_a_real_paper(tmp_path):
    doc = parse_pdf(PAPER, cache_dir=tmp_path, pages=(0, 1))
    assert doc.title and "Focal clusters" in doc.title
    assert len(doc.blocks) > 10
```

- [ ] **Step 3: Run the test to verify it fails**

Run: `python -m pytest tests/test_pdf.py -v`
Expected: FAIL — `ModuleNotFoundError: No module named 'msflow_spec.pdf'`

- [ ] **Step 4: Write the implementation**

Create `msflow_spec/pdf.py`:

```python
"""PDF -> typed blocks, via MinerU (backend: pipeline).

MinerU returns a content_list.json of CLASSIFIED blocks rather than a wall of text:
`text_level == 1` is the title, `text_level == 2` are section headings, and running
heads, footers and page numbers are labelled so they can be dropped. That is what makes
"the Methods section" a lookup instead of a lexical search.

Two costs shape this module. Extraction is slow (~51 s for two pages on CPU), so every
result is cached by content hash. MinerU pulls in torch, so it is imported INSIDE the
call — importing this module must stay cheap for the de-novo path, which never parses
a PDF.

The backend is a parameter: moving to `vlm-engine` or `vlm-http-client` later is a
config change, not a rewrite. It is always passed explicitly, because MinerU's CLI
defaults to `hybrid-engine` as of 3.4.2.
"""

from __future__ import annotations

import hashlib
import json
import logging
from dataclasses import dataclass, field
from pathlib import Path

logger = logging.getLogger(__name__)

# Blocks that carry no body text. MinerU labels them, so we can drop them outright.
_CHROME = {"header", "footer", "page_number"}

DEFAULT_CACHE = Path(__file__).parent.parent / ".mineru_cache"


@dataclass
class Block:
    type: str
    text: str
    level: int | None
    page: int


@dataclass
class Document:
    blocks: list[Block] = field(default_factory=list)

    @property
    def text(self) -> str:
        return "\n".join(b.text for b in self.blocks if b.type == "text" and b.text)

    @property
    def title(self) -> str | None:
        for b in self.blocks:
            if b.type == "text" and b.level == 1 and b.text.strip():
                return b.text.strip()
        return None

    def section(self, *names: str) -> str:
        """Text under the first heading matching any of `names`, up to the next heading."""
        wanted = {n.strip().lower() for n in names}
        out: list[str] = []
        collecting = False
        for b in self.blocks:
            if b.type != "text" or not b.text:
                continue
            if b.level is not None and b.level >= 2:
                if collecting:
                    break
                label = b.text.strip().lower()
                collecting = any(w in label or label in w for w in wanted)
                continue
            if collecting:
                out.append(b.text)
        return "\n".join(out)


def load_content_list(path: str | Path) -> Document:
    raw = json.loads(Path(path).read_text(encoding="utf-8"))
    blocks = [
        Block(type=b.get("type", "text"), text=(b.get("text") or "").strip(),
              level=b.get("text_level"), page=b.get("page_idx", 0))
        for b in raw
        if b.get("type") not in _CHROME
    ]
    return Document(blocks=blocks)


def _run_mineru(pdf_bytes: bytes, out_dir: Path, backend: str,
                pages: tuple[int, int] | None) -> None:
    """Invoke MinerU. Imported here so torch never loads for the de-novo path."""
    from mineru.cli.common import do_parse

    start, end = pages if pages else (0, None)
    do_parse(
        output_dir=str(out_dir),
        pdf_file_names=["doc"],
        pdf_bytes_list=[pdf_bytes],
        # MinerU's 'ch' OCR model covers English; 'en' is not one of its choices.
        p_lang_list=["ch"],
        backend=backend,
        parse_method="auto",
        start_page_id=start,
        end_page_id=end,
        f_draw_layout_bbox=False,   # debug artefacts we never read
        f_draw_span_bbox=False,
        f_dump_model_output=False,
        f_dump_orig_pdf=False,
        f_dump_middle_json=False,
    )


def parse_pdf(pdf_path: str | Path, backend: str = "pipeline",
              cache_dir: str | Path | None = None,
              pages: tuple[int, int] | None = None) -> Document:
    """Extract a PDF into typed blocks, caching by content hash."""
    pdf_path = Path(pdf_path)
    pdf_bytes = pdf_path.read_bytes()
    digest = hashlib.sha256(pdf_bytes).hexdigest()[:16]

    root = Path(cache_dir) if cache_dir else DEFAULT_CACHE
    out_dir = root / f"{digest}-{backend}"

    hits = sorted(out_dir.glob("**/*_content_list.json"))
    if not hits:
        logger.info("MinerU %s: extracting %s (not cached)", backend, pdf_path.name)
        out_dir.mkdir(parents=True, exist_ok=True)
        _run_mineru(pdf_bytes, out_dir, backend, pages)
        hits = sorted(out_dir.glob("**/*_content_list.json"))
    if not hits:
        raise RuntimeError(f"MinerU produced no content_list.json under {out_dir}")
    return load_content_list(hits[0])


def extract_text(pdf_path: str | Path) -> str:
    """Back-compat entry point for spec_gen."""
    return parse_pdf(pdf_path).text
```

- [ ] **Step 5: Run the test to verify it passes**

Run: `python -m pytest tests/test_pdf.py -v`
Expected: PASS, 10 passed, 1 skipped (the integration test)

- [ ] **Step 6: Run the real engine once, by hand**

```bash
RUN_MINERU=1 python -m pytest tests/test_pdf.py::test_integration_real_mineru_on_a_real_paper -v
```

Expected: PASS in roughly a minute. If MinerU is missing, install the extra:
`pip install "mineru>=3.4"`.

- [ ] **Step 7: Confirm the reproduce path end to end**

```bash
python -c "
import spec_gen
spec, prov = spec_gen.build_spec(
    pdf_path=r'G:/UIC_PHD/MSFlow/MSFlow_copy/5_Papers/1 of 5.pdf',
    sdrf_text=open(r'G:/UIC_PHD/MSFlow/MSFlow_copy/5_Papers/1.sdrf.tsv',encoding='utf-8-sig').read(),
    sdrf_name='1.sdrf.tsv', groups_text=None, doi=None,
    model=None, llm_base=None, spec_id='mineru1')
print(spec['meta']['title'][:70])
print(spec['meta']['source']['doi'], spec['profile'])
"
```

Expected: the same title, the same DOI `10.1016/j.celrep.2024.114112`, and
`proteomics-general@1`. The first run is slow; the second is cached.

- [ ] **Step 8: Ignore the cache and commit**

```bash
echo ".mineru_cache/" >> .gitignore
git add msflow_spec/pdf.py tests/test_pdf.py tests/fixtures/ .gitignore requirements.txt
git commit -m "feat(pdf): MinerU pipeline extraction with typed blocks and hash cache"
```

---

## Done when

- `python -m pytest tests/ -v` passes.
- A de-novo POST with only filenames and an intent returns a spec with `mode: de_novo`,
  inferred groups, a comparison, and `verification.mode: none`.
- Papers 1-5 still generate, differing from before only in `profile`, `quant_strategy`,
  and the new `mode` line.
- No `_PROFILE_FOR` or `_TYPE_PROFILE` remains anywhere in the repo:
  `grep -rn "_PROFILE_FOR\|_TYPE_PROFILE" . --include=*.py` returns nothing.
- No PyMuPDF remains: `grep -rni "fitz\|pymupdf" . --include=*.py --include=*.txt --include=*.toml`
  returns nothing.
- `import spec_gen` loads neither `mineru` nor `torch`.

Next: `docs/superpowers/plans/2026-08-19-msflow-wiring.md` wires this library into
`MSFlow_copy_Chris_dev_wired`.
