# Paper_model Search Parameters Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** When `build_spec` knows a PXD accession, fetch that project's search parameters and species from the Paper_model HTTP service and put them in the spec; stop asking the OpenRouter model for search parameters.

**Architecture:** One new module `msflow_spec/paper_model.py` (an HTTP `fetch` that never raises, and a pure `to_spec_fields` that splits Paper_model's record into an `extracted` view and a `complete` view). `spec_gen.build_spec` consults it after `_pick_accession`, fills the existing method fields from the `extracted` view (Paper_model > SDRF > nothing), overrides the organism, and writes a new top-level `search_parameters` block from the `complete` view. `llm._METHOD_KEYS` loses the search-parameter keys.

**Tech Stack:** Python ≥3.12, `requests`, `pyyaml`, pytest (`monkeypatch`). No new dependencies.

**Spec:** `docs/superpowers/specs/2026-11-12-paper-model-search-parameters-design.md` (same repo).

Work happens in the `yaml_workflow_gen` repo (`G:\UIC_PHD\MSFlow\yaml_workflow_gen`). Run tests from its root: `python -m pytest tests -q`. Task 6 alone touches the MSFlow repo (`G:\UIC_PHD\MSFlow\MSFlow_copy_Chris_dev_wired`).

## Global Constraints

- Dependencies stay `pyyaml>=6.0`, `requests>=2.31`. Nothing added to `pyproject.toml`.
- Env var name: `MSFLOW_PAPER_MODEL_URL`. Unset or empty = feature off, no network call.
- `fetch` never raises; any failure → `None`. `build_spec` never fails because of Paper_model.
- Tests never hit the network: `requests.get` is monkeypatched or the env var is unset (`monkeypatch.delenv("MSFLOW_PAPER_MODEL_URL", raising=False)` in every `build_spec` test that must not call out).
- Paper_model sources `protocol`, `api`, `sdrf` count as **extracted**; `default` and `fixed` do not. `fixed` is reported as `default` in provenance.
- Spec field shapes `score.py` reads are unchanged: `verification.original_method.{search_engine,enzyme,missed_cleavages,fdr,precursor_tolerance,fragment_tolerance}` as strings (`"Trypsin/P"`, `"2"`, `"1%"`, `"7 ppm"`, `"0.5 Da"`), `inputs.fasta.organism` a string, `experimental_design.{acquisition,quant_strategy}`.
- Paper_model is consulted only when `mode == "reproduce"` and an accession was found.
- `experimental_design.acquisition` keeps coming from the OpenRouter model (Paper_model's acquisition is a search mode that folds PRM/SRM into DDA).
- Follow repo style: plain functions, provenance strings appended to `prov`, no classes.
- No `GET /health` call: the `search_parameters` block has no `adapter` key (the design left this to the builder; one HTTP call per build is enough).
- Commits in `yaml_workflow_gen` use the repo's `type(scope): subject` style (e.g. `feat(spec): …`).

## Review Focus

Inputs the spec implies but that are easy to break; each has a test pinned in the owning task.

1. A Paper_model record whose every field is `default`/`fixed` (silent PRIDE protocol): `original_method` must stay as the SDRF left it, not fill with Trypsin/20 ppm/1% — Task 2 (`test_all_default_record_extracts_nothing`), Task 3 (`test_default_values_never_beat_sdrf`).
2. Service reachable but the accession is unknown to it (HTTP 502 `{"error": …}`) or an `MSV` accession (HTTP 400): `fetch` → `None`, spec builds with SDRF-only values and a provenance line naming the failure — Task 1 (`test_error_record_is_none`, `test_http_error_is_none`), Task 3 (`test_unreachable_service_leaves_sdrf_values`).
3. The SDRF organism disagrees with Paper_model species (the `PXD043814` fixture: SDRF rat, Paper_model human): Paper_model wins and provenance says `REVIEW` — Task 4 (`test_paper_model_species_beats_sdrf_organism`).
4. Several species, alphabetical order from Paper_model (`["Homo sapiens", "Mus musculus"]`) with current organism mouse: pick `Mus musculus` — Task 4 (`test_multi_species_prefers_current_organism`).
5. A TMT label with an extracted `type` but default `plex`, paper text says "TMT 10-plex": result `TMT-10plex`, no review flag — Task 3 (`test_paper_model_label_type_takes_plex_from_paper_regex`).

---

### Task 1: `paper_model.fetch` — the HTTP call that never raises

**Files:**
- Create: `msflow_spec/paper_model.py`
- Create: `tests/test_paper_model.py`

**Interfaces:**
- Produces: `fetch(accession: str, base: str | None = None, timeout: float = 120.0) -> dict | None` in `msflow_spec/paper_model.py`. `base` defaults to `os.getenv("MSFLOW_PAPER_MODEL_URL")`; falsy → `None` with no call. GET `{base.rstrip('/')}/extract/{accession}`. Returns the parsed JSON dict only when status is 200 and `"error"` is not a key; otherwise `None`. Logs a `WARNING` on the logger `msflow_spec.paper_model` naming the failure (status or exception type) and never the URL's query/credentials (there are none, but keep the habit).
- Produces: `EXTRACTED_SOURCES = ("protocol", "api", "sdrf")` module constant (Task 2 uses it).

- [ ] **Step 1: Write the failing tests**

```python
# tests/test_paper_model.py
"""Search parameters and species from the Paper_model service (design doc 2026-11-12)."""
import json
import logging
from pathlib import Path

import requests

from msflow_spec import paper_model

BASE = "http://127.0.0.1:8010"
FIXTURE = json.loads((Path(__file__).parent / "fixtures" / "paper_model_PXD043814.json")
                     .read_text(encoding="utf-8"))


class _Resp:
    def __init__(self, status=200, body=None):
        self.status_code = status
        self._body = body if body is not None else FIXTURE

    def json(self):
        return self._body


def _capture_get(monkeypatch, resp):
    seen = {}

    def fake_get(url, **kw):
        seen["url"], seen["timeout"] = url, kw.get("timeout")
        if isinstance(resp, Exception):
            raise resp
        return resp

    monkeypatch.setattr(requests, "get", fake_get)
    return seen


def test_unset_url_means_off_and_no_call(monkeypatch):
    monkeypatch.delenv("MSFLOW_PAPER_MODEL_URL", raising=False)
    seen = _capture_get(monkeypatch, _Resp())
    assert paper_model.fetch("PXD043814") is None
    assert seen == {}


def test_fetch_hits_extract_endpoint_and_returns_the_record(monkeypatch):
    monkeypatch.setenv("MSFLOW_PAPER_MODEL_URL", BASE + "/")
    seen = _capture_get(monkeypatch, _Resp())
    rec = paper_model.fetch("PXD043814", timeout=7)
    assert seen["url"] == BASE + "/extract/PXD043814"
    assert seen["timeout"] == 7
    assert rec["accession"] == "PXD043814"


def test_explicit_base_wins_over_env(monkeypatch):
    monkeypatch.setenv("MSFLOW_PAPER_MODEL_URL", "http://wrong:1")
    seen = _capture_get(monkeypatch, _Resp())
    paper_model.fetch("PXD043814", base=BASE)
    assert seen["url"].startswith(BASE)


def test_error_record_is_none(monkeypatch, caplog):
    monkeypatch.setenv("MSFLOW_PAPER_MODEL_URL", BASE)
    _capture_get(monkeypatch, _Resp(502, {"accession": "PXD000001", "error": "KeyError: 'x'"}))
    with caplog.at_level(logging.WARNING, logger="msflow_spec.paper_model"):
        assert paper_model.fetch("PXD000001") is None
    assert any("502" in r.getMessage() for r in caplog.records)


def test_http_error_is_none(monkeypatch):
    monkeypatch.setenv("MSFLOW_PAPER_MODEL_URL", BASE)
    _capture_get(monkeypatch, _Resp(400, {"error": "not a PXD accession: MSV000012345"}))
    assert paper_model.fetch("MSV000012345") is None


def test_connection_failure_is_none_not_raised(monkeypatch):
    monkeypatch.setenv("MSFLOW_PAPER_MODEL_URL", BASE)
    _capture_get(monkeypatch, requests.ConnectionError("refused"))
    assert paper_model.fetch("PXD043814") is None
```

- [ ] **Step 2: Copy the fixture**

Copy `G:\UIC_PHD\Paper_model\runs\serve_cache\granite-species-v6\PXD043814.json` to `tests/fixtures/paper_model_PXD043814.json` unchanged.

- [ ] **Step 3: Run the tests to verify they fail**

Run: `python -m pytest tests/test_paper_model.py -q`
Expected: FAIL with `ModuleNotFoundError: No module named 'msflow_spec.paper_model'`

- [ ] **Step 4: Implement `fetch` in `msflow_spec/paper_model.py`**

Module docstring: what Paper_model is (the fine-tuned granite service in the sibling `Paper_model` repo, `serve.py`), the env var, and the extracted-vs-default rule. Define `logger = logging.getLogger(__name__)`, `EXTRACTED_SOURCES`, and `fetch` per the Interfaces block. Use `requests.get(url, timeout=timeout)`; treat `status_code != 200`, a JSON decode failure, a non-dict body, or `"error" in body` as failure.

- [ ] **Step 5: Run the tests to verify they pass**

Run: `python -m pytest tests/test_paper_model.py -q`
Expected: 6 passed

- [ ] **Step 6: Commit**

```bash
git add msflow_spec/paper_model.py tests/test_paper_model.py tests/fixtures/paper_model_PXD043814.json
git commit -m "feat(spec): fetch search parameters from the Paper_model service"
```

---

### Task 2: `paper_model.to_spec_fields` — flatten a record into `extracted` and `complete`

**Files:**
- Modify: `msflow_spec/paper_model.py`
- Modify: `tests/test_paper_model.py`

**Interfaces:**
- Consumes: `EXTRACTED_SOURCES` (Task 1).
- Produces: `to_spec_fields(record: dict) -> dict` with exactly these keys:
  - `"extracted"`: dict of flat fields whose source is in `EXTRACTED_SOURCES`, per subfield (see table). Absent key = not extracted.
  - `"complete"`: the same flat fields for every parameter, defaults included.
  - `"modifications"`: `{"fixed": [...], "variable": [...], "max_variable_mods": int|None}` — `effective_value` of `parameters.modifications`, verbatim.
  - `"provenance"`: `{flat_field: "protocol"|"api"|"sdrf"|"default"}`; `"fixed"` reported as `"default"`; for a dict-valued source the first present in the order `protocol`, `sdrf`, `api`, `default`.
  - `"species"`: `list[str]` (`parameters.species.effective_value.names`, `[]` if none) and `"fasta"`: `list[{"species", "url"}]` (from `parameters.species.fasta`, other keys dropped). Species is **not** source-filtered: Paper_model has no species default, so a name present is always an extraction (`api` or `protocol`).

  Flat fields and shapes (the `extracted` view includes a key only when that subfield's own source is extracted):

  | flat key | from `parameters.<p>.effective_value` | shape |
  |---|---|---|
  | `enzyme` | `enzyme.name` | str |
  | `missed_cleavages` | `enzyme.missed_cleavages` | str, e.g. `"2"` |
  | `fixed_mods` / `variable_mods` | `modifications.fixed/.variable` | `list[str]`, each `f"{name} ({site or position})"` → `"Carbamidomethyl (C)"`, `"Acetyl (Protein N-term)"` |
  | `max_variable_mods` | `modifications.max_variable_mods` | int |
  | `fdr` | `fdr.psm` | str percent: `0.01` → `"1%"`, `0.05` → `"5%"` (`f"{v*100:g}%"`) |
  | `precursor_tolerance` / `fragment_tolerance` | `{value, unit}` | str `f"{value:g} {unit}"` → `"7 ppm"`, `"0.5 Da"`; extracted only if **both** `value` and `unit` sources are extracted |
  | `acquisition` | `acquisition_method.value` | str upper-cased |
  | `label_type` / `label_plex` | `label.type` / `label.plex` | str / int |
  | `peptide_length` | `peptide_length` | `{"min": int|None, "max": int|None}` — in `extracted`, only the extracted subfields |
  | `mz_range` | `mz_range` | `{"min", "max"}` as above |

- [ ] **Step 1: Write the failing tests** (append to `tests/test_paper_model.py`)

```python
def test_fixture_extracted_view_has_the_protocol_values():
    out = paper_model.to_spec_fields(FIXTURE)
    ex = out["extracted"]
    assert ex["enzyme"] == "Trypsin/P"
    assert ex["missed_cleavages"] == "2"
    assert ex["precursor_tolerance"] == "7 ppm"
    assert ex["fragment_tolerance"] == "0.5 Da"
    assert ex["fixed_mods"] == ["Carbamidomethyl (C)"]
    assert ex["variable_mods"] == ["Oxidation (M)", "Acetyl (Protein N-term)"]
    assert ex["acquisition"] == "DDA"
    assert ex["label_type"] == "SILAC" and ex["label_plex"] == 2
    assert ex["mz_range"] == {"min": 300.0, "max": 2000.0}


def test_fixture_defaults_are_excluded_from_extracted_but_present_in_complete():
    out = paper_model.to_spec_fields(FIXTURE)
    assert "fdr" not in out["extracted"]                      # fixed 1%, never extracted
    assert "max_variable_mods" not in out["extracted"]        # source: default
    assert out["extracted"]["peptide_length"] == {"min": 6}  # max was a default
    assert out["complete"]["fdr"] == "1%"
    assert out["complete"]["max_variable_mods"] == 3
    assert out["complete"]["peptide_length"] == {"min": 6, "max": 50}


def test_fixture_provenance_and_species():
    out = paper_model.to_spec_fields(FIXTURE)
    assert out["provenance"]["enzyme"] == "protocol"
    assert out["provenance"]["fdr"] == "default"              # 'fixed' reported as default
    assert out["provenance"]["max_variable_mods"] == "default"
    assert out["species"] == ["Homo sapiens"]
    assert out["fasta"] == [{"species": "Homo sapiens",
                             "url": "https://rest.uniprot.org/uniprotkb/stream?format=fasta&query=proteome%3AUP000005640"}]
    assert out["modifications"]["variable"][1]["unimod"] == "UNIMOD:1"


def _all_default_record():
    """What Paper_model returns for a PXD whose protocol says nothing."""
    d = lambda v, keys: {"effective_value": v, "source": {k: "default" for k in keys}}
    return {"accession": "PXD000001", "parameters": {
        "precursor_tolerance": d({"value": 20, "unit": "ppm"}, ("value", "unit")),
        "fragment_tolerance": d({"value": 10, "unit": "ppm"}, ("value", "unit")),
        "modifications": d({"fixed": [{"name": "Carbamidomethyl", "unimod": "UNIMOD:4", "site": "C", "position": "Anywhere"}],
                            "variable": [], "max_variable_mods": 3}, ("fixed", "variable", "max_variable_mods")),
        "acquisition_method": d({"value": "DDA"}, ("value",)),
        "label": d({"type": "LFQ", "plex": None}, ("type", "plex")),
        "enzyme": d({"name": "Trypsin", "missed_cleavages": 2}, ("name", "missed_cleavages")),
        "fdr": {"effective_value": {"psm": 0.01, "peptide": 0.01, "protein": 0.01},
                "source": {"psm": "fixed", "peptide": "fixed", "protein": "fixed"}},
        "peptide_length": d({"min": 7, "max": 50}, ("min", "max")),
        "mz_range": d({"min": 200, "max": 2000}, ("min", "max")),
        "species": {"effective_value": {"names": None}, "source": {"names": "default"}, "fasta": []},
    }}


def test_all_default_record_extracts_nothing():
    out = paper_model.to_spec_fields(_all_default_record())
    assert out["extracted"] == {}
    assert out["species"] == [] and out["fasta"] == []
    assert out["complete"]["enzyme"] == "Trypsin"
    assert set(out["provenance"].values()) == {"default"}


def test_mixed_tolerance_source_is_not_extracted():
    rec = _all_default_record()
    rec["parameters"]["precursor_tolerance"]["source"] = {"value": "protocol", "unit": "default"}
    out = paper_model.to_spec_fields(rec)
    assert "precursor_tolerance" not in out["extracted"]
    assert out["provenance"]["precursor_tolerance"] == "protocol"


def test_string_source_is_accepted():
    """Older records may carry a bare string source."""
    rec = _all_default_record()
    rec["parameters"]["acquisition_method"] = {"effective_value": {"value": "dia"}, "source": "api"}
    out = paper_model.to_spec_fields(rec)
    assert out["extracted"]["acquisition"] == "DIA"
    assert out["provenance"]["acquisition"] == "api"
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `python -m pytest tests/test_paper_model.py -q`
Expected: the 6 Task-1 tests pass; the new ones FAIL with `AttributeError: module 'msflow_spec.paper_model' has no attribute 'to_spec_fields'`

- [ ] **Step 3: Implement `to_spec_fields` in `msflow_spec/paper_model.py`**

Suggested internals (names are the builder's): a `_source(param, subkey) -> str` that handles both the string and dict forms and maps `fixed` → `default`; a `_rank(sources: list[str]) -> str` for the provenance order `protocol > sdrf > api > default`; a `_mod_label(mod) -> str`. Build `complete` first from every `effective_value`, then `extracted` by filtering each flat key on its subfield source(s). Guard for a missing `parameters` key or a `None` `effective_value` → that flat key is simply absent from both views.

- [ ] **Step 4: Run the tests to verify they pass**

Run: `python -m pytest tests/test_paper_model.py -q`
Expected: 12 passed

- [ ] **Step 5: Commit**

```bash
git add msflow_spec/paper_model.py tests/test_paper_model.py
git commit -m "feat(spec): split a Paper_model record into extracted and complete views"
```

---

### Task 3: `build_spec` fills search fields from Paper_model; OpenRouter stops extracting them

**Files:**
- Modify: `spec_gen.py:22-25` (imports), `spec_gen.py:322-326` (signature), `spec_gen.py:385-426` (accession + methods block), `spec_gen.py:409-424` (quant chain), `spec_gen.py:584-598` (`original_method`), `spec_gen.py:526-608` (new top-level block), `spec_gen.py:349-351` (the "NO model" line)
- Modify: `llm.py:124-141`
- Create: `tests/test_spec_paper_model.py`

**Interfaces:**
- Consumes: `paper_model.fetch`, `paper_model.to_spec_fields` (Tasks 1–2).
- Produces: `build_spec(..., paper_model_timeout: float = 120.0)` — new keyword-only-by-position-at-the-end argument, default 120. Spec gains top-level `search_parameters` (after `verification`, before `outputs`) **only when Paper_model answered**:

```python
{"source": "Paper_model", "accession": accession,
 "species": pmf["species"], "fasta": pmf["fasta"],
 "values": pmf["complete"], "modifications": pmf["modifications"],
 "provenance": pmf["provenance"]}
```

  Provenance lines (exact prefixes, tests match on them):
  - `search_parameters: Paper_model {base} → {n} field(s) (protocol: a, api: b, sdrf: c, default: d)` where `n = len(pmf["extracted"])` and the counts come from `pmf["provenance"]`
  - `search_parameters: Paper_model unreachable/failed — search fields from SDRF only`
  - `search_parameters: Paper_model off (MSFLOW_PAPER_MODEL_URL unset) — search fields from SDRF only`
  - `search_parameters: no accession — Paper_model not consulted`
  - `search_parameters: de_novo — Paper_model not consulted`
- Produces: `llm._METHOD_KEYS == ["instrument", "search_engine", "acquisition", "fractionation", "quant_method"]`.

- [ ] **Step 1: Write the failing tests**

```python
# tests/test_spec_paper_model.py
"""build_spec takes search parameters and species from Paper_model (design 2026-11-12)."""
import copy
import json
from pathlib import Path

import llm
import spec_gen
from msflow_spec import paper_model

SDRF = open("examples/1.sdrf.tsv", encoding="utf-8-sig").read()
FIXTURE = json.loads((Path(__file__).parent / "fixtures" / "paper_model_PXD043814.json")
                     .read_text(encoding="utf-8"))
# A paper that mentions the fixture's PXD: no PDF is parsed, so inject text via a stub.
PAPER_TEXT = "Methods. Data are available via ProteomeXchange with identifier PXD043814."


class _Paper:
    def __init__(self, text):
        self.text = text

    def top_sections(self):
        return {}


def _stub_paper(monkeypatch, text=PAPER_TEXT):
    monkeypatch.setattr(spec_gen, "read_paper", lambda p: _Paper(text))
    monkeypatch.setattr(spec_gen, "_crossref_title", lambda doi: None)
    monkeypatch.setattr(spec_gen, "_pride_species", lambda acc: None)


def _stub_fetch(monkeypatch, record):
    calls = []

    def fake_fetch(acc, base=None, timeout=120.0):
        calls.append(acc)
        return copy.deepcopy(record) if record is not None else None

    monkeypatch.setattr(paper_model, "fetch", fake_fetch)
    return calls


def _build(**kw):
    args = dict(pdf_path="paper.pdf", sdrf_text=SDRF, sdrf_name="1.sdrf.tsv", doi=None,
                model=None, llm_base=None, spec_id="t")
    args.update(kw)
    return spec_gen.build_spec(**args)


def test_paper_model_values_fill_original_method(monkeypatch):
    monkeypatch.setenv("MSFLOW_PAPER_MODEL_URL", "http://pm:8010")
    _stub_paper(monkeypatch)
    calls = _stub_fetch(monkeypatch, FIXTURE)
    spec, prov = _build()
    assert calls == ["PXD043814"]
    om = spec["verification"]["original_method"]
    assert om["enzyme"] == "Trypsin/P"
    assert om["missed_cleavages"] == "2"
    assert om["precursor_tolerance"] == "7 ppm"
    assert om["fragment_tolerance"] == "0.5 Da"
    assert om["fixed_mods"] == ["Carbamidomethyl (C)"]
    assert om["fdr"] is None, "fdr is 'fixed' in Paper_model — a default, not an extraction"
    assert any(l.startswith("search_parameters: Paper_model http://pm:8010 → ") for l in prov)


def test_search_parameters_block_carries_the_complete_set(monkeypatch):
    monkeypatch.setenv("MSFLOW_PAPER_MODEL_URL", "http://pm:8010")
    _stub_paper(monkeypatch)
    _stub_fetch(monkeypatch, FIXTURE)
    spec, _ = _build()
    sp = spec["search_parameters"]
    assert sp["source"] == "Paper_model" and sp["accession"] == "PXD043814"
    assert sp["values"]["fdr"] == "1%" and sp["provenance"]["fdr"] == "default"
    assert sp["modifications"]["fixed"][0]["unimod"] == "UNIMOD:4"
    assert sp["fasta"][0]["species"] == "Homo sapiens"
    keys = list(spec)
    assert keys.index("verification") < keys.index("search_parameters") < keys.index("outputs")


def test_default_values_never_beat_sdrf(monkeypatch):
    """Silent protocol: Paper_model returns template defaults; the SDRF's enzyme stays."""
    monkeypatch.setenv("MSFLOW_PAPER_MODEL_URL", "http://pm:8010")
    _stub_paper(monkeypatch)
    rec = copy.deepcopy(FIXTURE)
    for p in rec["parameters"].values():
        src = p.get("source")
        p["source"] = {k: "default" for k in src} if isinstance(src, dict) else "default"
    _stub_fetch(monkeypatch, rec)
    lysc = SDRF.replace("Trypsin", "Lys-C")                  # differs from Paper_model's Trypsin default
    spec, _ = _build(sdrf_text=lysc)
    om = spec["verification"]["original_method"]
    assert om["enzyme"] == "Lys-C"
    assert om["precursor_tolerance"] is None                 # the 20 ppm default is not an extraction
    assert "search_parameters" in spec                       # the block still records the defaults
    assert spec["search_parameters"]["values"]["enzyme"] == "Trypsin"


def test_unreachable_service_leaves_sdrf_values(monkeypatch):
    monkeypatch.setenv("MSFLOW_PAPER_MODEL_URL", "http://pm:8010")
    _stub_paper(monkeypatch)
    _stub_fetch(monkeypatch, None)
    spec, prov = _build()
    assert "search_parameters" not in spec
    assert spec["verification"]["original_method"]["enzyme"] == spec_gen.parse_sdrf_text(SDRF)["enzyme"]
    assert "search_parameters: Paper_model unreachable/failed — search fields from SDRF only" in prov


def test_off_when_url_unset(monkeypatch):
    monkeypatch.delenv("MSFLOW_PAPER_MODEL_URL", raising=False)
    _stub_paper(monkeypatch)
    calls = _stub_fetch(monkeypatch, FIXTURE)
    spec, prov = _build()
    assert calls == [], "no accession lookup when the feature is off"
    assert "search_parameters: Paper_model off (MSFLOW_PAPER_MODEL_URL unset) — search fields from SDRF only" in prov


def test_no_accession_means_not_consulted(monkeypatch):
    monkeypatch.setenv("MSFLOW_PAPER_MODEL_URL", "http://pm:8010")
    _stub_paper(monkeypatch, text="Methods. No repository identifier here.")
    calls = _stub_fetch(monkeypatch, FIXTURE)
    _, prov = _build(sdrf_text=None, sdrf_name=None)
    assert calls == []
    assert "search_parameters: no accession — Paper_model not consulted" in prov


def test_de_novo_is_not_consulted(monkeypatch):
    monkeypatch.setenv("MSFLOW_PAPER_MODEL_URL", "http://pm:8010")
    calls = _stub_fetch(monkeypatch, FIXTURE)
    spec, prov = _build(pdf_path=None, sdrf_text=None, sdrf_name=None,
                        intent="compare A vs B", groups_text="A: a1.raw\nB: b1.raw")
    assert spec["mode"] == "de_novo"
    assert calls == []
    assert "search_parameters: de_novo — Paper_model not consulted" in prov


def test_paper_model_label_type_takes_plex_from_paper_regex(monkeypatch):
    monkeypatch.setenv("MSFLOW_PAPER_MODEL_URL", "http://pm:8010")
    _stub_paper(monkeypatch, text=PAPER_TEXT + " Peptides were labelled with TMT 10-plex reagents.")
    rec = copy.deepcopy(FIXTURE)
    rec["parameters"]["label"]["effective_value"] = {"type": "TMT", "plex": None}
    rec["parameters"]["label"]["source"] = {"type": "protocol", "plex": "default"}
    _stub_fetch(monkeypatch, rec)
    spec, prov = _build(sdrf_text=None, sdrf_name=None)      # no SDRF: it would carry its own quant
    assert spec["experimental_design"]["quant_strategy"] == "TMT-10plex"
    assert not any("REVIEW: plex underspecified" in l for l in prov)


def test_paper_model_label_with_plex_is_used_whole(monkeypatch):
    monkeypatch.setenv("MSFLOW_PAPER_MODEL_URL", "http://pm:8010")
    _stub_paper(monkeypatch)
    rec = copy.deepcopy(FIXTURE)
    rec["parameters"]["label"]["effective_value"] = {"type": "TMT", "plex": 16}
    rec["parameters"]["label"]["source"] = {"type": "protocol", "plex": "protocol"}
    _stub_fetch(monkeypatch, rec)
    spec, prov = _build(sdrf_text=None, sdrf_name=None)
    assert spec["experimental_design"]["quant_strategy"] == "TMT-16plex"
    assert any(l.startswith("quant_strategy: Paper_model → TMT-16plex") for l in prov)


def test_openrouter_is_no_longer_asked_for_search_parameters():
    for k in ("enzyme", "fixed_mods", "variable_mods", "fdr", "precursor_tolerance",
              "fragment_tolerance", "missed_cleavages", "quant_strategy"):
        assert k not in llm._METHOD_KEYS
    assert "acquisition" in llm._METHOD_KEYS and "instrument" in llm._METHOD_KEYS


def test_openrouter_methods_answer_cannot_fill_a_search_field(monkeypatch):
    """Even if the model volunteers an enzyme, it is ignored."""
    monkeypatch.delenv("MSFLOW_PAPER_MODEL_URL", raising=False)
    _stub_paper(monkeypatch, text="Methods. No repository identifier here.")
    monkeypatch.setattr(llm, "extract_methods", lambda *a, **k: {"instrument": "Q Exactive", "enzyme": "Lys-C",
                                                                 "fixed_mods": ["x"], "fdr": "5%"})
    for name in ("extract_organism", "extract_objective", "summarize", "extract_groups"):
        monkeypatch.setattr(llm, name, lambda *a, **k: None)
    monkeypatch.setattr(llm, "classify_experiment", lambda *a, **k: "discovery")
    monkeypatch.setattr(llm, "extract_claims", lambda *a, **k: [])
    monkeypatch.setattr(llm, "extract_analyses", lambda *a, **k: ["deg"])
    spec, _ = _build(sdrf_text=None, sdrf_name=None, model="m", llm_base="http://x")
    om = spec["verification"]["original_method"]
    assert spec["experimental_design"]["instrument"] == "Q Exactive"
    assert om["enzyme"] is None and om["fixed_mods"] is None and om["fdr"] is None
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `python -m pytest tests/test_spec_paper_model.py -q`
Expected: FAIL — `KeyError: 'search_parameters'`, provenance lines missing, `_METHOD_KEYS` still has `enzyme`.

- [ ] **Step 3: Shrink `llm._METHOD_KEYS` and its prompt (`llm.py:124-141`)**

Set `_METHOD_KEYS = ["instrument", "search_engine", "acquisition", "fractionation", "quant_method"]`. In the system prompt drop the sentence `quant_strategy is one of 'LFQ', 'TMT', 'iTRAQ', 'SILAC'. fixed_mods/variable_mods are lists of modification names.`; keep the `acquisition` sentence. Lower `max_tokens` to 160. Update the docstring: search parameters now come from Paper_model (`msflow_spec/paper_model.py`), this call covers only what that service does not report.

- [ ] **Step 4: Wire Paper_model into `build_spec` (`spec_gen.py`)**

1. `from msflow_spec import paper_model` with the other `msflow_spec` imports; add `paper_model_timeout: float = 120.0` as the last parameter of `build_spec` (`spec_gen.py:322-326`).
2. After the accession provenance lines (`spec_gen.py:389-395`):

```python
pmf: dict = {}
pm_base = (os.getenv("MSFLOW_PAPER_MODEL_URL") or "").strip()
if mode == "de_novo":
    prov.append("search_parameters: de_novo — Paper_model not consulted")
elif not accession:
    prov.append("search_parameters: no accession — Paper_model not consulted")
elif not pm_base:
    prov.append("search_parameters: Paper_model off (MSFLOW_PAPER_MODEL_URL unset) — search fields from SDRF only")
else:
    rec = paper_model.fetch(accession, pm_base, timeout=paper_model_timeout)
    if rec is None:
        prov.append("search_parameters: Paper_model unreachable/failed — search fields from SDRF only")
    else:
        pmf = paper_model.to_spec_fields(rec)
        # count line per the Interfaces block
```

   (`import os` is needed; `mode` is computed at `spec_gen.py:346`, before this point.)
3. Methods block (`spec_gen.py:398-407`): `ex = pmf.get("extracted", {})`; `enzyme = ex.get("enzyme") or sdrf.get("enzyme")`, same for `fixed_mods`, `variable_mods`; `detail[k] = ex.get(k)` for `fdr`, `precursor_tolerance`, `fragment_tolerance`, `missed_cleavages`; `fractionation` and `quant_method` keep coming from `facts`. `instrument`, `search_engine`, `acquisition` are unchanged (still `facts`).
4. Quant chain (`spec_gen.py:409-424`): insert between the SDRF step and the paper-regex step:

```python
if not quant and ex.get("label_type"):
    fam = ex["label_type"]
    plex = ex.get("label_plex")
    if plex is None and text:
        rq, rf = quant_from_text(text)
        if rq and rq.split("-")[0].lower() == fam.lower():
            quant, quant_flag = rq, rf
    if not quant:
        quant, quant_flag = normalize_quant(fam, plex)
    quant_src = "Paper_model"
```

   (`normalize_quant` returns `(None, None)` for a family outside LFQ/SILAC/TMT/iTRAQ, so the chain falls through to the regex as before.)
5. `original_method` (`spec_gen.py:586-598`): no key changes; the variables above now carry Paper_model values. Add `"max_variable_mods": ex.get("max_variable_mods")` after `variable_mods`.
6. Insert the `search_parameters` block from the Interfaces block between `"verification"` and `"outputs"` in the spec dict, as `None`, then after the dict is built: `if pmf: spec["search_parameters"] = {...}` else `del spec["search_parameters"]`. (Key order matters for the YAML and the test.)
7. The "NO model" provenance line (`spec_gen.py:350-351`) becomes `agent: NO model — paper-derived fields (organism, instrument/software, analyses, claims) left blank; only structural fields (title, accession, design, search parameters) filled`.

- [ ] **Step 5: Run the whole suite**

Run: `python -m pytest tests -q`
Expected: all pass, including `tests/test_spec_gen_integration.py` and `tests/test_de_novo.py` (they run with the env var unset in CI; if the local shell exports `MSFLOW_PAPER_MODEL_URL`, add `monkeypatch.delenv` to a `conftest.py` autouse fixture — builder's call, note it in the commit).

- [ ] **Step 6: Commit**

```bash
git add spec_gen.py llm.py tests/test_spec_paper_model.py
git commit -m "feat(spec): take search parameters from Paper_model, not the OpenRouter model"
```

---

### Task 4: Species from Paper_model overrides the organism

**Files:**
- Modify: `spec_gen.py` (after the Paper_model fetch added in Task 3, before the methods block)
- Modify: `tests/test_spec_paper_model.py`

**Interfaces:**
- Consumes: `pmf["species"]` (list[str]) from Task 2; `organism` and its source (`sdrf` or agent) from `spec_gen.py:359-383`.
- Produces: a helper `_pick_species(names: list[str], organism: str | None) -> str | None` in `spec_gen.py`: `None` for an empty list; the first name that substring-matches `organism` case-insensitively in either direction (`"human"` in `"homo sapiens (human)"`, or the name in the organism); else `names[0]`. `inputs.fasta.organism` becomes the picked species. Provenance lines:
  - `organism: Paper_model → {sp} (was: agent → {old})` / `(was: unknown)`
  - `organism: Paper_model → {sp} (SDRF said {old} — REVIEW)` when the SDRF named a different organism
  - `organism: Paper_model → {sp} (agrees with SDRF)` when they match

- [ ] **Step 1: Write the failing tests** (append to `tests/test_spec_paper_model.py`)

```python
def test_paper_model_species_beats_sdrf_organism(monkeypatch):
    """The fixture: PRIDE species human, the deposition's SDRF said rat. Human wins, flagged."""
    monkeypatch.setenv("MSFLOW_PAPER_MODEL_URL", "http://pm:8010")
    _stub_paper(monkeypatch)
    _stub_fetch(monkeypatch, FIXTURE)
    rat = SDRF.replace("Homo sapiens", "Rattus norvegicus")   # examples/1.sdrf.tsv is human
    assert spec_gen.parse_sdrf_text(rat)["organism"] == "Rattus norvegicus", "precondition"
    spec, prov = _build(sdrf_text=rat)
    assert spec["inputs"]["fasta"]["organism"] == "Homo sapiens"
    assert "organism: Paper_model → Homo sapiens (SDRF said Rattus norvegicus — REVIEW)" in prov


def test_paper_model_species_agreeing_with_sdrf_is_noted(monkeypatch):
    monkeypatch.setenv("MSFLOW_PAPER_MODEL_URL", "http://pm:8010")
    _stub_paper(monkeypatch)
    _stub_fetch(monkeypatch, FIXTURE)
    spec, prov = _build()                                      # SDRF organism: Homo sapiens
    assert spec["inputs"]["fasta"]["organism"] == "Homo sapiens"
    assert "organism: Paper_model → Homo sapiens (agrees with SDRF)" in prov


def test_multi_species_prefers_current_organism():
    assert spec_gen._pick_species(["Homo sapiens", "Mus musculus"], "mouse") == "Mus musculus"
    assert spec_gen._pick_species(["Homo sapiens", "Mus musculus"], "Mus musculus") == "Mus musculus"
    assert spec_gen._pick_species(["Homo sapiens", "Mus musculus"], None) == "Homo sapiens"
    assert spec_gen._pick_species([], "mouse") is None


def test_no_species_leaves_organism_alone(monkeypatch):
    monkeypatch.setenv("MSFLOW_PAPER_MODEL_URL", "http://pm:8010")
    _stub_paper(monkeypatch)
    rec = copy.deepcopy(FIXTURE)
    rec["parameters"]["species"]["effective_value"] = {"names": None}
    rec["parameters"]["species"]["source"] = {"names": "default"}
    rec["parameters"]["species"]["fasta"] = []
    _stub_fetch(monkeypatch, rec)
    spec, prov = _build()
    assert spec["inputs"]["fasta"]["organism"] == spec_gen.parse_sdrf_text(SDRF)["organism"]
    assert not any(l.startswith("organism: Paper_model") for l in prov)
```

Note for the first test: `_pick_species` must not match the SDRF rat against `["Homo sapiens"]` — a single-name list returns that name regardless of the organism, which is the intended override.

- [ ] **Step 2: Run the tests to verify they fail**

Run: `python -m pytest tests/test_spec_paper_model.py -q -k "species or organism"`
Expected: FAIL — `AttributeError: _pick_species`; organism still the SDRF's.

- [ ] **Step 3: Implement `_pick_species` and the override in `spec_gen.py`**

Place `_pick_species` next to `_pick_accession`. In `build_spec`, right after `pmf` is set (Task 3 step 4.2), when `pmf.get("species")`: remember `organism_src` (`"sdrf"` if `sdrf.get("organism")` else `"agent"`), compute `sp = _pick_species(pmf["species"], organism)`, append the matching provenance line (match = the same substring test, case-insensitive), set `organism = sp`. The accession was already picked with the old organism — do not re-pick.

- [ ] **Step 4: Run the whole suite**

Run: `python -m pytest tests -q`
Expected: all pass

- [ ] **Step 5: Commit**

```bash
git add spec_gen.py tests/test_spec_paper_model.py
git commit -m "feat(spec): Paper_model species overrides the organism, SDRF disagreement flagged"
```

---

### Task 5: Scoring check and engine docs

**Files:**
- Modify: `README.md:123-134` (Notes) and the `What you get` YAML sketch at `README.md:97-106`
- Modify: `spec_gen.py:633-636` (`to_yaml` header comment)
- No change expected: `score.py`

- [ ] **Step 1: Score before/after on the papers Paper_model can serve**

From `yaml_workflow_gen` with the Paper_model service running (`cd G:\UIC_PHD\Paper_model && .venv-win\Scripts\python serve.py --port 8010`; it needs the GPU and loads for ~1 min; `curl http://127.0.0.1:8010/health` must show `"model": true`):

Run (PYTHONPATH per the memory note, so the source shadows the installed wheel):
`set PYTHONPATH=G:\UIC_PHD\MSFlow\yaml_workflow_gen` then
`python score.py ..\Test_papers --model <free openrouter model>` once with `MSFLOW_PAPER_MODEL_URL` unset and once with `MSFLOW_PAPER_MODEL_URL=http://127.0.0.1:8010`.
Expected: for `test_1` (PXD043814) the method hits for `enzyme`, `missed_cleavages`, `precursor_tolerance`, `fragment_tolerance` are hits with Paper_model on; `fdr` is a miss (by design: fixed, not extracted); `organism` is a hit (`Homo sapiens`). Record both totals in the commit message. If `score.py` needs a shorter timeout, pass `paper_model_timeout=30` in its `build_spec` call (`score.py:142`) — that is the only permitted `score.py` edit.

- [ ] **Step 2: Document the feature**

`README.md` Notes: replace the first bullet's "design + methods fields come from it" with "design fields come from it"; add a bullet **Search parameters come from Paper_model** — the service (`../Paper_model/serve.py`, start command with `--port 8010`), the env var `MSFLOW_PAPER_MODEL_URL` (unset = off), what lands where (`verification.original_method` extracted values only; `search_parameters` the complete set with provenance; `inputs.fasta.organism` from its species, which beats the SDRF), and that a failure leaves the SDRF values. Add `search_parameters: { source, species, fasta, values, modifications, provenance }` to the `What you get` sketch. In `to_yaml`'s header comment, append a line `# search_parameters come from the Paper_model service when a PXD was found.`

- [ ] **Step 3: Run the suite once more**

Run: `python -m pytest tests -q`
Expected: all pass

- [ ] **Step 4: Commit**

```bash
git add README.md spec_gen.py score.py
git commit -m "docs(spec): describe the Paper_model search-parameter source; score before/after"
```

---

### Task 6: MSFlow side — env var, docs, re-vendor the wheel

Repo: `G:\UIC_PHD\MSFlow\MSFlow_copy_Chris_dev_wired` (branch `dev`). Run from `backend/` with `uv`.

**Files:**
- Modify: `backend/.env.example:20-24`
- Modify: `.claude/CLAUDE.md` (env table + Spec Pipeline section)
- Modify: `backend/vendor/msflow_spec-0.1.0-py3-none-any.whl`, `backend/uv.lock` (generated)
- Test: `backend/tests/test_spec_inputs.py` (existing; must still pass)

**Interfaces:**
- Consumes: the engine's `MSFLOW_PAPER_MODEL_URL` behaviour (Task 3). `spec_context.py` injects `spec_gen.to_yaml(spec)` whole, so the `search_parameters` block reaches the chat prompt with no backend code change.

- [ ] **Step 1: `.env.example`**

Below the `MSFLOW_LLM_*` lines add:

```
# Paper_model: search parameters + species for the paper's PXD, from the fine-tuned
# service in ../Paper_model (python serve.py --port 8010). Unset = off.
# From inside Docker the host is http://host.docker.internal:8010
# MSFLOW_PAPER_MODEL_URL=http://127.0.0.1:8010
```

- [ ] **Step 2: `CLAUDE.md`**

Env table row: `| MSFLOW_PAPER_MODEL_URL | — | Paper_model service (`../Paper_model/serve.py`). **Unset = off**; search parameters then come from the SDRF only |`. In "The Spec Pipeline", after step 2 add one sentence: when the spec names a PXD, the engine asks Paper_model for the search parameters and species and writes them to `search_parameters` (complete, with provenance) and `verification.original_method` (extracted values only); the OpenRouter model no longer extracts search parameters.

- [ ] **Step 3: Re-vendor the wheel**

Run in Git Bash from `backend/`: `bash scripts/vendor-spec.sh && uv lock --upgrade-package msflow-spec && uv sync --reinstall-package msflow-spec`
Expected: `vendored: .../msflow_spec-0.1.0-py3-none-any.whl`, lock updated, sync succeeds.
Verify: `uv run python -c "from msflow_spec import paper_model; print(paper_model.fetch.__doc__[:40])"` prints the docstring start.

- [ ] **Step 4: Backend checks**

Run: `uv run pytest -q && uv run mypy . && uv run ruff check`
Expected: all pass (no backend source changed; this proves the wheel still imports).

- [ ] **Step 5: Commit (MSFlow repo)**

```bash
git add backend/.env.example .claude/CLAUDE.md backend/vendor/msflow_spec-0.1.0-py3-none-any.whl backend/uv.lock
git commit -m "feat(spec): vendor the engine with Paper_model search parameters; document MSFLOW_PAPER_MODEL_URL"
```

Note: the working tree already has unrelated uncommitted changes (`spec_context.py`, `test_spec_inputs.py`, `vendor-spec.sh`, …). Stage only the files above; do not sweep them in.
