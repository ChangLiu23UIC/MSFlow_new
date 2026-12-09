# Search parameters from Paper_model (design)

Date: 2026-11-12. Repo: `yaml_workflow_gen` (the `msflow-spec` engine). Consumer: MSFlow
backend (`backend/agent/spec_context.py`), which vendors this engine as a wheel.

## Intent

When `spec_gen.build_spec` has resolved a PRIDE accession (`PXD......`), ask the
**Paper_model** service (`G:\UIC_PHD\Paper_model\serve.py` — granite-4.2-3b + the
`granite-species-v6` LoRA adapter, fine-tuned on PRIDE protocol text) for that project's
search parameters and species, and put *those* into the spec. The general OpenRouter
model is no longer asked for search parameters: it is not fine-tuned for that and its
answers were the weakest part of the spec.

This must be an **easy, self-contained feature**: one new module, one HTTP call, one
env var, graceful off/failed states. No change to the Paper_model repo.

## Goals

- Search parameters in the spec come from Paper_model whenever an accession is known
  and the service answers.
- The species Paper_model returns (with UniProt proteome URLs) becomes the spec's FASTA
  organism.
- The OpenRouter `extract_methods` call stops asking for search-parameter keys.
- `score.py`'s method-field scoring keeps working unchanged (same spec paths, same
  value shapes).

## Non-goals

- Changing how the accession is found or picked (`_PXD_RE`, `_pick_accession`).
- Changing the analysis-methods / analysis-plan extraction ("that's for another task").
- Running or containerising Paper_model from MSFlow's `docker compose`. The service is
  started by hand on the host GPU.
- Writing a FragPipe workflow. Paper_model's `/workflow/<PXD>` exists; using it is a
  later feature.

## Anti-goals

- A spec build that **fails or blocks** because Paper_model is down, slow or unset. The
  engine's rule stands: spec building is an improvement, not a precondition.
- Search values silently invented by a general-purpose LLM reappearing under a new key.
- Dropping the provenance Paper_model gives (`protocol` / `api` / `sdrf` / `default`).
  A default is not an extraction and the spec must say so.

## The Paper_model contract (as it exists today)

`GET {base}/extract/{PXD}` → one JSON record. Relevant shape:

```
{"accession": "PXD043814", "text_extracted": true,
 "parameters": {
   "precursor_tolerance": {"effective_value": {"value": 7, "unit": "ppm"}, "source": {...}, ...},
   "fragment_tolerance":  {"effective_value": {"value": 0.5, "unit": "Da"}, ...},
   "modifications": {"effective_value": {"fixed": [{"name": "Carbamidomethyl", "unimod": "UNIMOD:4",
                                                    "site": "C", "position": "Anywhere"}],
                                         "variable": [...], "max_variable_mods": 3}, ...},
   "acquisition_method": {"effective_value": "DDA", ...},
   "label":   {"effective_value": {"type": "SILAC", "plex": null}, ...},
   "enzyme":  {"effective_value": {"name": "Trypsin", "missed_cleavages": 2}, ...},
   "fdr":     {"effective_value": {"psm": 0.01, "peptide": 0.01, "protein": 0.01}, ...},
   "peptide_length": {"effective_value": {"min": 7, "max": 50}, ...},
   "mz_range":       {"effective_value": {"min": 200, "max": 2000}, ...},
   "species": {"effective_value": {"names": ["Homo sapiens"]}, "fasta": [{"species": ..., "url": ...}], ...}
 },
 "timing": {...}, "from_cache": true}
```

Every parameter carries `effective_value` and `source`. `source` is a string or a dict
of per-subfield strings; each is one of `protocol`, `api`, `sdrf`, `fixed`/`default`.
Errors: `{"accession": ..., "error": "..."}` with HTTP 502; malformed accession → 400.
The service also exposes `GET /health`. Results are cached on disk per adapter, so a
repeated accession is instant; a cold one takes the model's inference time (seconds to
a minute on GPU). CORS is open; no auth.

## Design

### New module: `msflow_spec/paper_model.py`

```
def fetch(accession: str, base: str | None = None, timeout: float = 120) -> dict | None
```

- `base` defaults to `os.getenv("MSFLOW_PAPER_MODEL_URL")`; empty/unset → return `None`
  without a network call (feature off).
- `GET {base}/extract/{accession}` with `requests`, the given timeout. Any exception,
  non-200 status, or a record with `"error"` → return `None`. Never raise.
- Returns the record dict otherwise.

```
def to_spec_fields(record: dict) -> dict
```

Pure function (no I/O; the unit-testable part). Flattens `effective_value`s into the
flat keys the spec already uses, plus the new ones:

| spec field | from | shape |
|---|---|---|
| `enzyme` | `enzyme.name` | str |
| `missed_cleavages` | `enzyme.missed_cleavages` | int |
| `fixed_mods` / `variable_mods` | `modifications.fixed/.variable` | list of `"Name (site)"` strings, e.g. `"Carbamidomethyl (C)"`, `"Acetyl (Protein N-term)"` |
| `max_variable_mods` | `modifications.max_variable_mods` | int |
| `fdr` | `fdr.psm` | str `"1%"` (0.01 → `"1%"`), so `score._same_fact` matches answer keys written as `1%` |
| `precursor_tolerance` / `fragment_tolerance` | `{value, unit}` | str `"7 ppm"`, `"0.5 Da"` |
| `acquisition` | `acquisition_method` | str, upper-cased, same closed set as today (DDA/DIA/PRM/SRM/MRM) |
| `label` | `label` | `{"type": ..., "plex": ...}` |
| `peptide_length` | `peptide_length` | `{"min", "max"}` |
| `mz_range` | `mz_range` | `{"min", "max"}` |
| `species` | `species.names` | list of str |
| `fasta` | `species.fasta` | list of `{"species", "url"}` |

and a `sources` dict: field → Paper_model source string (for a dict-valued source, the
most "extracted" one present in order `protocol` > `sdrf` > `api` > `default`).
Also returns `modifications_unimod`: the raw fixed/variable lists as Paper_model gave
them (Unimod id, site, position), because the executor's search node wants exact
Unimod entries, not display strings.

Missing/null `effective_value` → the key is absent (not `None`), so callers can use
`.get` with their own fallback.

**Defaults are not extractions (my call, from the anti-goal).** Paper_model backfills
every field from `schema/default_template.json` (Trypsin/2, 20 ppm/10 ppm, CAM + Ox +
Acetyl, DDA, LFQ, 7–50, 200–2000) and `fdr` is *always* `fixed` 1%. So
`to_spec_fields` returns **two** views:

- `extracted`: only values whose source is `protocol`, `api` or `sdrf`. For a value
  whose source is a per-subfield dict (`enzyme`, `label`, `peptide_length`, `fdr`,
  `modifications`), keep only the extracted subfields — e.g. `label: {type: TMT}` with
  no `plex` when the plex came from the default; an `enzyme.name` from the protocol with
  a default `missed_cleavages` yields `enzyme` but no `missed_cleavages`.
- `complete`: every field, defaults included — the full, runnable search configuration.

Only `extracted` feeds `verification.original_method`, `experimental_design` and
`inputs.fasta`; it is what competes with the SDRF and what `score.py` scores. `complete`
goes verbatim into the `search_parameters.values` block, where `provenance` marks each
field `protocol | api | sdrf | default` (`fixed` is reported as `default`). A default
therefore never beats a user's SDRF value and never scores as a hit.

### Changes in `spec_gen.py`

In `build_spec`, right after the `accession` provenance lines:

```
pm = paper_model.fetch(accession) if accession else None
pmf = paper_model.to_spec_fields(pm) if pm else {}
```

Then the methods block becomes **Paper_model > SDRF > nothing** for search fields:

```
enzyme        = pmf.get("enzyme")        or sdrf.get("enzyme")
fixed_mods    = pmf.get("fixed_mods")    or sdrf.get("fixed_mods")
variable_mods = pmf.get("variable_mods") or sdrf.get("variable_mods")
acquisition   = pmf.get("acquisition")   or <SDRF-derived if any, else None>
detail[k]     = pmf.get(k)  for fdr, precursor_tolerance, fragment_tolerance, missed_cleavages
```

(all `pmf` reads above are from the `extracted` view.)

`facts` (OpenRouter) no longer supplies any of these. It still supplies `instrument`,
`search_engine`, `acquisition`, `fractionation`, `quant_method`.

**Acquisition stays with OpenRouter/SDRF (my call).** Paper_model's
`acquisition_method` is a *search mode*: `extract.py:search_mode` maps PRM/SRM → DDA
("searched as DDA") and defaults to DDA. The spec's `experimental_design.acquisition` is
a routing axis (DIA/PRM route to different profiles — see `vocab.py`), so it must not be
collapsed. Paper_model's acquisition appears only in the `search_parameters` block.
`acquisition` therefore remains in `llm._METHOD_KEYS` and in its prompt sentence.

**Quant strategy (my call on the subfield rule).** Paper_model `label` enters the
existing chain **after SDRF** and **before the paper regex**, per subfield: `type` comes
from Paper_model when extracted; `plex` comes from Paper_model when extracted, otherwise
the paper regex (`vocab.quant_from_text` does parse "TMT 10-plex") may still supply it,
otherwise the existing `quant_flag` "plex underspecified" review flag applies. A default
`LFQ` never enters the chain; it falls through to the existing `"default"` step.

**Mode guard (my call).** Paper_model is consulted only in `reproduce` mode. In
`de_novo` the data is the caller's own; a PXD mentioned in their SDRF must not import a
foreign project's search parameters or species. Provenance:
`search_parameters: de_novo — Paper_model not consulted`.

Organism: `extract_organism` (OpenRouter) and the SDRF organism are **kept** because
`_pick_accession` needs an organism *before* the accession is known. After Paper_model
answers with an extracted species list:

- With several species (Paper_model sorts them alphabetically, so `[0]` is meaningless),
  pick the one that substring-matches the current organism, else the first (my call);
  all of them are listed in `search_parameters.species`.
- If the organism came from the **OpenRouter agent** (or is unknown), the Paper_model
  species replaces it: `organism: Paper_model → Homo sapiens (was: agent → human)`.
- If the organism came from the **SDRF** and disagrees with Paper_model, Paper_model
  still wins (owner's decision: "keep the species we get from the model, not SDRF —
  SDRF could be wrong"). Provenance records the disagreement so it is visible:
  `organism: Paper_model → Homo sapiens (SDRF said Mus musculus — REVIEW)`.
- If Paper_model extracted no species, the organism is left as it was.

New spec block, sibling of `verification`, written only when Paper_model answered:

```yaml
search_parameters:
  source: Paper_model
  adapter: <from GET /health "adapter", or null if that call is skipped>   # builder's call
  accession: PXD043814
  species: [Homo sapiens]
  fasta:
    - {species: Homo sapiens, url: https://rest.uniprot.org/...}
  values:        # the flattened fields above, incl. label, peptide_length, mz_range, max_variable_mods
  modifications: # the Unimod-resolved fixed/variable lists, verbatim from Paper_model
  provenance:    # field -> protocol | api | sdrf | default
```

`verification.original_method.*` keeps its current keys and string shapes (that is what
`score.py` reads); it is simply filled from `pmf` first.

Provenance lines (`prov`):
- `search_parameters: Paper_model <base> → N fields (protocol: a, api: b, sdrf: c, default: d)`
- `search_parameters: Paper_model unreachable/failed (<reason>) — search fields from SDRF only`
- `search_parameters: Paper_model off (MSFLOW_PAPER_MODEL_URL unset) — search fields from SDRF only`
- `search_parameters: no accession — Paper_model not consulted`

The existing `agent: NO model —` line stops listing "methods" among the blanked fields,
since methods no longer depend on the OpenRouter model.

### Changes in `llm.py`

`_METHOD_KEYS` shrinks to `["instrument", "search_engine", "fractionation", "quant_method"]`
and the system prompt's sentences about `acquisition`, `quant_strategy` and the mods
lists are removed. `max_tokens` can drop accordingly (builder's call).

`extract_methods` keeps its name and signature so `tests/test_llm_prompts.py` and the
call site change minimally.

### `score.py`

No code change expected. The method paths it reads (`verification.original_method.*`)
and the loose comparison `_same_fact` are unchanged. The builder verifies that the
string shapes produced by `to_spec_fields` (`"7 ppm"`, `"1%"`, `"Trypsin"`) score as
hits against `../Test_papers/*.answer.yaml`, and reports the before/after method-hit
counts for the papers whose PXDs Paper_model can serve. **Expect** `enzyme` to score
`Trypsin` vs an answer key of `Trypsin/P` as a hit under `_same_fact`'s leading-word
rule; if it does not, the answer key is the thing to review, not the extractor.

### Documentation

- `README.md` (engine): a short "Search parameters" section — the env var, how to start
  the service (`python serve.py --port 8010` from the Paper_model directory, in its
  `.venv-win`), and that unset = off.
- MSFlow: `backend/.env.example` gains `MSFLOW_PAPER_MODEL_URL=` with a comment that from
  inside Docker the host is `http://host.docker.internal:8010`; `.claude/CLAUDE.md` env
  table gets one row and the Spec Pipeline section one sentence. Then the vendoring
  dance from CLAUDE.md's Gotchas (`vendor-spec.sh`, `uv lock --upgrade-package
  msflow-spec && uv sync --reinstall-package msflow-spec`).

## Constraints

- The engine's declared dependencies are `pyyaml` and `requests` only. Use `requests`;
  add nothing.
- `build_spec` is synchronous and MSFlow already runs it in a thread
  (`build_session_spec_async`); a 120 s timeout is acceptable there but must be a
  parameter so tests and `score.py` can shorten it.
- Tests must not hit the network: `fetch` is mocked, or `MSFLOW_PAPER_MODEL_URL` is left
  unset. A recorded record for `PXD043814` from
  `G:\UIC_PHD\Paper_model\runs\serve_cache\granite-species-v6\PXD043814.json` goes into
  `tests/fixtures/` for `to_spec_fields`.
- Port: Paper_model's `serve.py` defaults to 8000, which is MSFlow's backend port when
  run locally. Documentation uses 8010; the code does not care.
- Follow the repo's existing style (plain functions, provenance strings, no new
  classes).

## Left to the builder

- Whether to call `GET /health` once per build to record the adapter name, or leave
  `adapter: null`.
- Exact `max_tokens` for the shrunk `extract_methods` prompt.
- Whether `mz_range`/`peptide_length` also appear in `verification.original_method`
  (they are not scored; the new block has them regardless).
- Test layout: one `tests/test_paper_model.py` covering `to_spec_fields` on the fixture,
  the off/failed paths of `fetch` (mocked), and the precedence in `build_spec` (Paper
  model > SDRF; OpenRouter never fills a search field).

## Calls I made after the builder check (owner: check these while reading)

1. Default/`fixed`-sourced Paper_model values fill only `search_parameters.values`
   (with `default` provenance), never `original_method`, `experimental_design` or
   `inputs.fasta` — so a default never beats the SDRF and never scores.
2. `acquisition` keeps coming from SDRF/OpenRouter; Paper_model's is a search mode that
   folds PRM/SRM into DDA.
3. Quant `type`/`plex` are resolved per subfield; the paper regex can still supply a
   plex Paper_model did not extract.
4. Paper_model is skipped in `de_novo` mode.
5. With several species, prefer the one matching the current organism over `[0]`.

## Open questions resolved in conversation

- Precedence: Paper_model always wins over SDRF and paper for search parameters
  ("Use the one from Paper_model") **and for species** ("SDRF could be wrong").
- OpenRouter: no longer extracts search parameters at all.
- Scope: a small feature in `yaml_workflow_gen`, not a new MSFlow service.
